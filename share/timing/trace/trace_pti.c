#define _POSIX_C_SOURCE 200809L
#include "trace_gpu.h"
#include <inttypes.h>
#include <stdio.h>
#include <string.h>

#ifdef E3SM_TRACE_PTI_GPU
#include <pti/pti_callback.h>
#include <dlfcn.h>
#include <pthread.h>
#include <stdlib.h>

/* PTI has process-wide buffer and clock callbacks with no unregister API.
 * Keep their backing storage and the DSO alive after tracing is disabled.
 * Collector references are detached and drained before its storage is freed. */
enum { PTI_BUFFER_COUNT = 128, PTI_BUFFER_BYTES = 64 * 1024, PTI_SNAPSHOT_COUNT = 8192 };
typedef struct { trace_context context; int next; } pti_snapshot;
static struct {
  void *library;
  pti_version (*version)(void);
  pti_result (*buffers)(pti_fptr_buffer_requested, pti_fptr_buffer_completed);
  pti_result (*timestamp)(pti_fptr_get_timestamp);
  pti_result (*enable)(pti_view_kind);
  pti_result (*disable)(pti_view_kind);
  pti_result (*flush)(void);
  pti_result (*next)(uint8_t *, size_t, pti_view_record_base **);
  pti_result (*subscribe)(pti_callback_subscriber_handle *, pti_callback_function, void *);
  pti_result (*unsubscribe)(pti_callback_subscriber_handle);
  pti_result (*domain)(pti_callback_subscriber_handle, pti_callback_domain, uint32_t, uint32_t);
  pti_result (*disable_domains)(pti_callback_subscriber_handle);
} api;
static pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t idle = PTHREAD_COND_INITIALIZER;
static trace_gpu_state *current;
static unsigned char *pool;
static unsigned char used[PTI_BUFFER_COUNT];
static int in_flight, enabled_views, last_result, first_result, loaded;
static const char *load_status = "not-loaded";
static char runtime_version[64];
static pti_callback_subscriber_handle subscriber;
static pti_snapshot *snapshots;
static int free_snapshot, active_snapshots;
static const pti_view_kind views[] = {PTI_VIEW_DEVICE_GPU_KERNEL,
  PTI_VIEW_DEVICE_GPU_MEM_COPY, PTI_VIEW_DEVICE_GPU_MEM_FILL, PTI_VIEW_DEVICE_GPU_MEM_COPY_P2P};

static trace_gpu_state *acquire(void)
{
  trace_gpu_state *state;
  pthread_mutex_lock(&lock);
  state = current;
  if (state) ++in_flight;
  pthread_mutex_unlock(&lock);
  return state;
}

static void release(void)
{
  pthread_mutex_lock(&lock);
  if (--in_flight == 0) pthread_cond_broadcast(&idle);
  pthread_mutex_unlock(&lock);
}

static int check(trace_gpu_state *state, pti_result result)
{
  if (result == PTI_SUCCESS) return 1;
  pthread_mutex_lock(&lock);
  last_result = (int)result;
  if (!first_result) first_result = last_result;
  pthread_mutex_unlock(&lock);
  trace_gpu_error(state, 0);
  return 0;
}

static uint64_t timestamp(void)
{
  int64_t now;
  if (trace_clock_now(&now) != TRACE_SUCCESS) {
    trace_gpu_state *state = acquire();
    if (state) { trace_gpu_error(state, 0); release(); }
    return 0;
  }
  return (uint64_t)now;
}

static void requested(unsigned char **buffer, size_t *bytes)
{
  int index;
  trace_gpu_state *state;
  *buffer = NULL;
  *bytes = 0;
  pthread_mutex_lock(&lock);
  for (index = 0; pool && index < PTI_BUFFER_COUNT; ++index)
    if (!used[index]) {
      used[index] = 1;
      *buffer = pool + (size_t)index * PTI_BUFFER_BYTES;
      *bytes = PTI_BUFFER_BYTES;
      break;
    }
  pthread_mutex_unlock(&lock);
  if (*buffer) return;
  state = acquire();
  if (state) { trace_gpu_error(state, 1); release(); }
}

static void uuid(char target[33], const uint8_t source[PTI_MAX_DEVICE_UUID_SIZE])
{
  static const char hex[] = "0123456789abcdef";
  int index, nonzero = 0;
  for (index = 0; index < PTI_MAX_DEVICE_UUID_SIZE; ++index) {
    target[2 * index] = hex[source[index] >> 4];
    target[2 * index + 1] = hex[source[index] & 15];
    nonzero |= source[index];
  }
  target[32] = 0;
  if (!nonzero) target[0] = 0;
}

static int name(char *target, const char *source, size_t capacity)
{
  size_t length, kept;
  if (!source) source = "unknown";
  length = strlen(source);
  kept = length < capacity ? length : capacity - 1;
  if (kept < length)
    while (kept && ((unsigned char)source[kept] & 0xc0) == 0x80) --kept;
  memcpy(target, source, kept);
  target[kept] = 0;
  return kept < length;
}

static int64_t time_ns(uint64_t value)
{
  return value <= INT64_MAX ? (int64_t)value : -1;
}

static void record(trace_gpu_state *state, pti_view_record_base *base)
{
  trace_gpu_activity activity = {0};
#define IDENTITY(r, id, type) do { \
  activity.operation_id = (r)->id; activity.kind = type; \
  activity.correlation_id = (r)->_correlation_id; \
  activity.queue = (uint64_t)(uintptr_t)(r)->_queue_handle; \
  if ((r)->_queue_handle) activity.queue_domain = 1; \
  else if ((r)->_sycl_queue_id != PTI_INVALID_QUEUE_ID) { \
    activity.queue = (r)->_sycl_queue_id; activity.queue_domain = 2; \
  } \
  activity.os_thread_id = (r)->_thread_id; \
  activity.append = time_ns((r)->_append_timestamp); \
  activity.start = time_ns((r)->_start_timestamp); \
  activity.end = time_ns((r)->_end_timestamp); \
  activity.name_truncated = name(activity.name, (r)->_name, sizeof(activity.name)); \
} while (0)
#define DEVICE(r) do { \
  uuid(activity.device_uuid, (r)->_device_uuid); \
  memcpy(activity.pci_address, (r)->_pci_address, PTI_MAX_PCI_ADDRESS_SIZE); \
} while (0)
  switch (base->_view_kind) {
  case PTI_VIEW_DEVICE_GPU_KERNEL: {
    pti_view_record_kernel *r = (pti_view_record_kernel *)base;
    IDENTITY(r, _kernel_id, TRACE_GPU_KERNEL); DEVICE(r);
    break;
  }
  case PTI_VIEW_DEVICE_GPU_MEM_COPY: {
    pti_view_record_memory_copy *r = (pti_view_record_memory_copy *)base;
    IDENTITY(r, _mem_op_id, TRACE_GPU_COPY); DEVICE(r);
    activity.bytes = r->_bytes;
    activity.memory_type = (int)r->_memcpy_type;
    break;
  }
  case PTI_VIEW_DEVICE_GPU_MEM_FILL: {
    pti_view_record_memory_fill *r = (pti_view_record_memory_fill *)base;
    IDENTITY(r, _mem_op_id, TRACE_GPU_FILL); DEVICE(r);
    activity.bytes = r->_bytes;
    activity.memory_type = (int)r->_mem_type;
    break;
  }
  case PTI_VIEW_DEVICE_GPU_MEM_COPY_P2P: {
    pti_view_record_memory_copy_p2p *r = (pti_view_record_memory_copy_p2p *)base;
    IDENTITY(r, _mem_op_id, TRACE_GPU_COPY);
    uuid(activity.device_uuid, r->_src_uuid);
    uuid(activity.peer_uuid, r->_dst_uuid);
    memcpy(activity.pci_address, r->_src_pci_address, PTI_MAX_PCI_ADDRESS_SIZE);
    memcpy(activity.peer_pci_address, r->_dst_pci_address, PTI_MAX_PCI_ADDRESS_SIZE);
    activity.bytes = r->_bytes;
    activity.memory_type = (int)r->_memcpy_type;
    break;
  }
  default:
    trace_gpu_error(state, 0);
    return;
  }
#undef IDENTITY
#undef DEVICE
  trace_gpu_complete(state, &activity);
}

static size_t record_size(pti_view_kind kind)
{
  switch (kind) {
  case PTI_VIEW_DEVICE_GPU_KERNEL: return sizeof(pti_view_record_kernel);
  case PTI_VIEW_DEVICE_GPU_MEM_COPY: return sizeof(pti_view_record_memory_copy);
  case PTI_VIEW_DEVICE_GPU_MEM_FILL: return sizeof(pti_view_record_memory_fill);
  case PTI_VIEW_DEVICE_GPU_MEM_COPY_P2P: return sizeof(pti_view_record_memory_copy_p2p);
  default: return 0;
  }
}

static void completed(unsigned char *buffer, size_t bytes, size_t valid)
{
  pti_view_record_base *base = NULL;
  pti_result status = PTI_STATUS_END_OF_BUFFER;
  trace_gpu_state *state = acquire();
  int index, owned = 0;
  size_t previous_offset = SIZE_MAX;
  pthread_mutex_lock(&lock);
  for (index = 0; pool && index < PTI_BUFFER_COUNT; ++index)
    if (buffer == pool + (size_t)index * PTI_BUFFER_BYTES && used[index]) {
      owned = bytes == PTI_BUFFER_BYTES;
      break;
    }
  pthread_mutex_unlock(&lock);
  if (state) {
    if (!owned || valid > bytes) trace_gpu_error(state, 0);
    else if (valid) {
      while ((status = api.next(buffer, valid, &base)) == PTI_SUCCESS) {
        uintptr_t offset = (uintptr_t)base - (uintptr_t)buffer;
        if (offset > valid || (previous_offset != SIZE_MAX && offset <= previous_offset) ||
            valid - offset < sizeof(*base) ||
            !record_size(base->_view_kind) || record_size(base->_view_kind) > valid - offset) {
          trace_gpu_error(state, 0);
          break;
        }
        previous_offset = offset;
        record(state, base);
      }
      if (status != PTI_SUCCESS && status != PTI_STATUS_END_OF_BUFFER) check(state, status);
    }
    release();
  }
  pthread_mutex_lock(&lock);
  for (index = 0; pool && index < PTI_BUFFER_COUNT; ++index)
    if (buffer == pool + (size_t)index * PTI_BUFFER_BYTES) {
      used[index] = 0;
      break;
    }
  pthread_mutex_unlock(&lock);
}

static void launch(pti_callback_domain domain, pti_api_group_id group, uint32_t id,
                   pti_backend_ctx_t backend, void *data, void *user, void **instance)
{
  pti_callback_gpu_op_data *operation = data;
  trace_gpu_state *state = acquire();
  trace_context context = {0};
  uint32_t index;
  (void)group; (void)id; (void)backend; (void)user;
  if (!state) return;
  if (domain != PTI_CB_DOMAIN_DRIVER_GPU_OPERATION_APPENDED || !operation || !instance) {
    trace_gpu_error(state, 0);
  } else if (operation->_phase == PTI_CB_PHASE_API_ENTER) {
    int slot;
    *instance = NULL;
    pthread_mutex_lock(&lock);
    slot = free_snapshot;
    if (slot >= 0) { free_snapshot = snapshots[slot].next; ++active_snapshots; }
    pthread_mutex_unlock(&lock);
    if (slot < 0) trace_gpu_error(state, 1);
    else {
      trace_context_snapshot(&snapshots[slot].context);
      *instance = &snapshots[slot];
    }
  } else if (operation->_phase == PTI_CB_PHASE_API_EXIT) {
    if (*instance) {
      pti_snapshot *snapshot = *instance;
      context = snapshot->context;
      pthread_mutex_lock(&lock);
      snapshot->next = free_snapshot;
      free_snapshot = (int)(snapshot - snapshots);
      --active_snapshots;
      pthread_mutex_unlock(&lock);
    } else {
      context.flags = TRACE_CONTEXT_UNKNOWN;
      trace_gpu_error(state, 0);
    }
    if (!operation->_return_code) {
      if (operation->_operation_count && !operation->_operation_details) trace_gpu_error(state, 0);
      else for (index = 0; index < operation->_operation_count; ++index) {
        pti_gpu_op_details *detail = &operation->_operation_details[index];
        if (detail->_operation_kind == PTI_GPU_OPERATION_KIND_KERNEL ||
            detail->_operation_kind == PTI_GPU_OPERATION_KIND_MEMORY)
          trace_gpu_launch(state, detail->_operation_id,
                           detail->_operation_kind == PTI_GPU_OPERATION_KIND_KERNEL ? TRACE_GPU_KERNEL : TRACE_GPU_COPY,
                           operation->_correlation_id, &context);
      }
    }
  }
  release();
}

static int load(void)
{
  void *symbol;
  pti_version version;
  if (loaded) return TRACE_SUCCESS;
  if (!api.library) api.library = dlopen(E3SM_TRACE_PTI_LIBRARY, RTLD_NOW | RTLD_LOCAL);
  if (!api.library) { load_status = "library-not-found"; return TRACE_STATE; }
#define LOAD(field, symbol_name) do { \
  symbol = dlsym(api.library, symbol_name); \
  if (!symbol) { load_status = "missing-symbol"; return TRACE_STATE; } \
  _Static_assert(sizeof(api.field) == sizeof(symbol), "POSIX function pointer size"); \
  memcpy(&api.field, &symbol, sizeof(symbol)); \
} while (0)
  LOAD(version, "ptiVersion");
  version = api.version();
  snprintf(runtime_version, sizeof(runtime_version), "%u.%u.%u", version._major, version._minor, version._patch);
  if (version._major != 0 || version._minor != 17 || version._patch != 0) {
    load_status = "unsupported-runtime-version";
    return TRACE_STATE;
  }
  LOAD(buffers, "ptiViewSetCallbacks"); LOAD(timestamp, "ptiViewSetTimestampCallback");
  LOAD(enable, "ptiViewEnable"); LOAD(disable, "ptiViewDisable");
  LOAD(flush, "ptiFlushAllViews"); LOAD(next, "ptiViewGetNextRecord");
  LOAD(subscribe, "ptiCallbackSubscribe"); LOAD(unsubscribe, "ptiCallbackUnsubscribe");
  LOAD(domain, "ptiCallbackEnableDomain"); LOAD(disable_domains, "ptiCallbackDisableAllDomains");
#undef LOAD
  loaded = 1;
  load_status = "ready";
  return TRACE_SUCCESS;
}

int trace_pti_available(void) { return load() == TRACE_SUCCESS; }

int trace_pti_start(trace_gpu_state *state)
{
  int index;
  if (load() != TRACE_SUCCESS) return TRACE_STATE;
  pthread_mutex_lock(&lock);
  if (current || active_snapshots) { pthread_mutex_unlock(&lock); return TRACE_STATE; }
  if (!pool) pool = calloc(PTI_BUFFER_COUNT, PTI_BUFFER_BYTES);
  if (!snapshots) {
    snapshots = calloc(PTI_SNAPSHOT_COUNT, sizeof(pti_snapshot));
    if (snapshots) {
      for (index = 0; index < PTI_SNAPSHOT_COUNT; ++index) snapshots[index].next = index + 1;
      snapshots[PTI_SNAPSHOT_COUNT - 1].next = -1;
    }
  }
  if (!pool || !snapshots) { pthread_mutex_unlock(&lock); return TRACE_MEMORY; }
  current = state;
  last_result = 0;
  first_result = 0;
  pthread_mutex_unlock(&lock);
  if (!check(state, api.timestamp(timestamp)) || !check(state, api.buffers(requested, completed)) ||
      !check(state, api.subscribe(&subscriber, launch, NULL)) ||
      !check(state, api.domain(subscriber, PTI_CB_DOMAIN_DRIVER_GPU_OPERATION_APPENDED, 1, 1))) goto failed;
  for (index = 0; index < 4; ++index) {
    if (!check(state, api.enable(views[index]))) goto failed;
    enabled_views |= 1 << index;
  }
  return TRACE_SUCCESS;
failed:
  trace_pti_stop(state);
  return TRACE_INVALID;
}

void trace_pti_stop(trace_gpu_state *state)
{
  int index;
  check(state, api.flush());
  for (index = 0; index < 4; ++index)
    if (enabled_views & (1 << index)) check(state, api.disable(views[index]));
  enabled_views = 0;
  check(state, api.flush());
  if (subscriber) {
    check(state, api.disable_domains(subscriber));
    check(state, api.unsubscribe(subscriber));
    subscriber = NULL;
  }
  pthread_mutex_lock(&lock);
  current = NULL;
  while (in_flight) pthread_cond_wait(&idle, &lock);
  if (active_snapshots) trace_gpu_error(state, 0);
  pthread_mutex_unlock(&lock);
}

void trace_pti_manifest(void *output)
{
  fprintf(output, ",\"pti_api_version\":\"0.17.0\",\"callback_api\":\"experimental\","
          "\"delivery_buffer_capacity\":%d,\"delivery_buffer_bytes\":%d,"
          "\"launch_snapshot_capacity\":%d,\"launch_snapshot_bytes\":%zu,"
          "\"outstanding_launch_callbacks\":%d,"
          "\"delivery_storage_retained_until_process_exit\":true,\"first_pti_result\":%d,\"last_pti_result\":%d,"
          "\"loader_status\":\"%s\",\"pti_runtime_version\":%s%s%s,"
          "\"vendor_internal_storage_bytes\":null",
          PTI_BUFFER_COUNT, pool ? PTI_BUFFER_COUNT * PTI_BUFFER_BYTES : 0,
          PTI_SNAPSHOT_COUNT, snapshots ? PTI_SNAPSHOT_COUNT * sizeof(pti_snapshot) : 0,
          active_snapshots, first_result, last_result,
          load_status, runtime_version[0] ? "\"" : "", runtime_version[0] ? runtime_version : "null",
          runtime_version[0] ? "\"" : "");
}
#else
int trace_pti_available(void) { return 0; }
int trace_pti_start(trace_gpu_state *state) { (void)state; return TRACE_STATE; }
void trace_pti_stop(trace_gpu_state *state) { (void)state; }
void trace_pti_manifest(void *output)
{
  fputs(",\"pti_api_version\":null,\"delivery_buffer_bytes\":0,\"vendor_internal_storage_bytes\":null", output);
}
#endif
