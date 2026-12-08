/* Compile this provider against the actual PTI headers. It exercises callback
 * contracts and delayed delivery, without claiming to emulate a GPU driver. */
#define _GNU_SOURCE
#include <pti/pti_callback.h>
#include <stdlib.h>
#include <string.h>
#include <sys/syscall.h>
#include <unistd.h>

static pti_fptr_buffer_requested request;
static pti_fptr_buffer_completed complete;
static pti_fptr_get_timestamp clock_callback;
static pti_callback_function callback;
static int calls, inside_callback;
static uint64_t append;
static uint32_t thread;

static void call(void) { if (inside_callback) abort(); ++calls; }
pti_version ptiVersion(void)
{
  call();
  return (pti_version){0, getenv("E3SM_PTI_TEST_BAD_VERSION") ? 18 : 17, 0};
}
pti_result ptiViewSetCallbacks(pti_fptr_buffer_requested r, pti_fptr_buffer_completed c)
{ call(); request = r; complete = c; return PTI_SUCCESS; }
pti_result ptiViewSetTimestampCallback(pti_fptr_get_timestamp c)
{ call(); clock_callback = c; return PTI_SUCCESS; }
pti_result ptiViewEnable(pti_view_kind kind)
{ (void)kind; call(); return getenv("E3SM_PTI_TEST_FAIL_ENABLE") ? PTI_ERROR_DRIVER : PTI_SUCCESS; }
pti_result ptiViewDisable(pti_view_kind kind) { (void)kind; call(); return PTI_SUCCESS; }
pti_result ptiFlushAllViews(void)
{ call(); return getenv("E3SM_PTI_TEST_FAIL_FLUSH") ? PTI_ERROR_DRIVER : PTI_SUCCESS; }
pti_result ptiViewGetNextRecord(uint8_t *buffer, size_t bytes, pti_view_record_base **base)
{
  (void)bytes; call();
  if (*base) return PTI_STATUS_END_OF_BUFFER;
  *base = (pti_view_record_base *)buffer;
  return PTI_SUCCESS;
}
pti_result ptiCallbackSubscribe(pti_callback_subscriber_handle *handle, pti_callback_function c, void *user)
{ (void)user; call(); callback = c; *handle = (pti_callback_subscriber_handle)&callback; return PTI_SUCCESS; }
pti_result ptiCallbackUnsubscribe(pti_callback_subscriber_handle handle)
{ (void)handle; call(); callback = NULL; return PTI_SUCCESS; }
pti_result ptiCallbackEnableDomain(pti_callback_subscriber_handle handle, pti_callback_domain domain,
                                  uint32_t enter, uint32_t exit)
{ (void)handle; (void)domain; (void)enter; (void)exit; call(); return PTI_SUCCESS; }
pti_result ptiCallbackDisableAllDomains(pti_callback_subscriber_handle handle)
{ (void)handle; call(); return PTI_SUCCESS; }

int e3sm_pti_test_calls(void) { return calls; }
void e3sm_pti_test_launch(uint64_t id, int kind, uint32_t correlation)
{
  pti_gpu_op_details detail;
  pti_callback_gpu_op_data operation;
  void *instance = NULL;
  memset(&detail, 0, sizeof(detail));
  memset(&operation, 0, sizeof(operation));
  append = clock_callback();
  thread = (uint32_t)syscall(SYS_gettid);
  detail._operation_id = id;
  detail._operation_kind = kind == 1 ? PTI_GPU_OPERATION_KIND_KERNEL : PTI_GPU_OPERATION_KIND_MEMORY;
  operation._domain = PTI_CB_DOMAIN_DRIVER_GPU_OPERATION_APPENDED;
  operation._phase = PTI_CB_PHASE_API_ENTER;
  operation._correlation_id = correlation;
  inside_callback = 1;
  callback(operation._domain, PTI_API_GROUP_LEVELZERO, 1, NULL, &operation, NULL, &instance);
  operation._phase = PTI_CB_PHASE_API_EXIT;
  operation._operation_count = 1;
  operation._operation_details = &detail;
  callback(operation._domain, PTI_API_GROUP_LEVELZERO, 1, NULL, &operation, NULL, &instance);
  inside_callback = 0;
}

void e3sm_pti_test_deliver(uint64_t id, int kind, uint32_t correlation)
{
  unsigned char *buffer;
  size_t bytes, size;
  uint64_t start = clock_callback();
  char long_name[512];
  memset(long_name, 'A', sizeof(long_name));
  long_name[254] = (char)0xce; long_name[255] = (char)0xb1; long_name[511] = 0;
  request(&buffer, &bytes);
  if (!buffer) return;
  memset(buffer, 0, bytes);
#define COMMON(r, member, view) do { \
  (r)->_view_kind._view_kind = view; (r)->member = id; \
  (r)->_correlation_id = correlation; (r)->_queue_handle = (void *)42; \
  (r)->_thread_id = thread; (r)->_name = "fake kernel or transfer"; \
  if (getenv("E3SM_PTI_TEST_LONG_NAME")) (r)->_name = long_name; \
  (r)->_append_timestamp = append ? append : start; \
  (r)->_start_timestamp = start; (r)->_end_timestamp = start + 1; \
} while (0)
#define DEVICE(r) do { (r)->_device_uuid[0] = 1; memcpy((r)->_pci_address, "0000:01:00.0", 13); } while (0)
  if (kind == 1) {
    pti_view_record_kernel *r = (pti_view_record_kernel *)buffer;
    COMMON(r, _kernel_id, PTI_VIEW_DEVICE_GPU_KERNEL); DEVICE(r); size = sizeof(*r);
  } else if (kind == 2) {
    pti_view_record_memory_copy *r = (pti_view_record_memory_copy *)buffer;
    COMMON(r, _mem_op_id, PTI_VIEW_DEVICE_GPU_MEM_COPY); DEVICE(r); r->_bytes = 64; size = sizeof(*r);
  } else if (kind == 3) {
    pti_view_record_memory_fill *r = (pti_view_record_memory_fill *)buffer;
    COMMON(r, _mem_op_id, PTI_VIEW_DEVICE_GPU_MEM_FILL); DEVICE(r); r->_bytes = 64; size = sizeof(*r);
  } else {
    pti_view_record_memory_copy_p2p *r = (pti_view_record_memory_copy_p2p *)buffer;
    COMMON(r, _mem_op_id, PTI_VIEW_DEVICE_GPU_MEM_COPY_P2P);
    r->_src_uuid[0] = 1; r->_dst_uuid[0] = 2; r->_bytes = 64;
    memcpy(r->_src_pci_address, "0000:01:00.0", 13);
    memcpy(r->_dst_pci_address, "0000:02:00.0", 13); size = sizeof(*r);
  }
#undef COMMON
#undef DEVICE
  complete(buffer, bytes, kind == 5 ? sizeof(pti_view_record_base) : size);
}

void e3sm_pti_test_exhaust_buffers(void)
{
  unsigned char *buffers[129];
  size_t sizes[129];
  int index;
  for (index = 0; index < 129; ++index) request(&buffers[index], &sizes[index]);
  for (index = 0; index < 129; ++index) if (buffers[index]) complete(buffers[index], sizes[index], 0);
}
