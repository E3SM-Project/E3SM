#define _GNU_SOURCE
#include "trace_private.h"
#ifdef E3SM_TRACE_GPTL
#include "gptl.h"
static void observe_gptl(GPTLobserver_event, const void *, const char *, int, void *);
#endif

#include <ctype.h>
#include <errno.h>
#include <fnmatch.h>
#include <limits.h>
#include <inttypes.h>
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>
#ifdef __linux__
#include <sys/syscall.h>
#endif

static trace_collector collector;
static pthread_mutex_t registration_lock = PTHREAD_MUTEX_INITIALIZER;
static pthread_mutex_t context_lock = PTHREAD_MUTEX_INITIALIZER;
static atomic_int enabled;
static int initialized;
static uint64_t generation;
static _Thread_local uint64_t local_generation;
static _Thread_local trace_thread *local_thread;

/* Diagnostic formatting runs only on a context failure with explicit opt-in.
 * Names are escaped so even multiline timers produce one log line. */
static void debug_append(char *buffer, size_t capacity, size_t *used, const char *format, ...)
{
  va_list arguments;
  int length;
  if (*used >= capacity - 1) return;
  va_start(arguments, format);
  length = vsnprintf(buffer + *used, capacity - *used, format, arguments);
  va_end(arguments);
  if (length > 0)
    *used += (size_t)length < capacity - *used ? (size_t)length : capacity - *used - 1;
}

static void debug_name(char *buffer, size_t capacity, size_t *used, int name_id)
{
  const unsigned char *name = (const unsigned char *)"<unknown>";
  if (name_id > 0 && name_id <= atomic_load(&collector.name_count))
    name = (const unsigned char *)collector.names[name_id - 1];
  debug_append(buffer, capacity, used, "\"");
  for (; *name; ++name) {
    if (*name == '"' || *name == '\\')
      debug_append(buffer, capacity, used, "\\%c", *name);
    else if (*name < 32)
      debug_append(buffer, capacity, used, "\\u%04x", (unsigned int)*name);
    else
      debug_append(buffer, capacity, used, "%c", *name);
  }
  debug_append(buffer, capacity, used, "\"");
}

static void debug_context_error(const trace_thread *thread, const char *reason,
                                int name_id, int64_t span_id)
{
  enum { report_limit = 16, frame_limit = 8 };
  char message[16384];
  size_t used = 0;
  int report = atomic_load(&collector.debug_context_reports);
  int first = thread->depth > frame_limit ? thread->depth - frame_limit : 0;
  while (report < report_limit) {
    if (atomic_compare_exchange_weak(&collector.debug_context_reports, &report, report + 1)) break;
  }
  if (report >= report_limit) return;
  if (!name_id && span_id)
    for (int index = 0; index < thread->depth; ++index)
      if (thread->stack[index].begin.span == span_id) {
        name_id = thread->stack[index].begin.name;
        break;
      }
  debug_append(message, sizeof(message), &used,
               "E3SM_TRACE_CONTEXT {\"world_rank\":%d,\"driver_instance\":%d,\"thread_id\":%d,"
               "\"report\":%d,\"limit_reached\":%s,\"reason\":\"%s\",\"phase\":%d,"
               "\"step\":%" PRId64 ",\"expected_span_id\":%" PRId64 ",\"expected_name\":",
               collector.process.world_rank, collector.process.driver_instance, thread->id,
               report + 1, report + 1 == report_limit ? "true" : "false", reason,
               atomic_load(&collector.phase), (int64_t)atomic_load(&collector.step), span_id);
  debug_name(message, sizeof(message), &used, name_id);
  debug_append(message, sizeof(message), &used, ",\"depth\":%d,\"omitted_frames\":%d,\"stack\":[",
               thread->depth, first);
  for (int index = first; index < thread->depth; ++index) {
    const trace_frame *frame = &thread->stack[index];
    const trace_record *r = &frame->begin;
    debug_append(message, sizeof(message), &used, "%s{\"span_id\":%" PRId64 ",\"name\":",
                 index == first ? "" : ",", r->span);
    debug_name(message, sizeof(message), &used, r->name);
    debug_append(message, sizeof(message), &used,
                 ",\"kind\":\"%s\",\"phase\":%d,\"step\":%" PRId64 ",\"component_id\":%d,"
                 "\"component_instance\":%d,\"parent_id\":%" PRId64 ",\"flags\":%d,"
                 "\"selected\":%d,\"recorded\":%d,\"gptl_thread_id\":%d}",
                 frame->gptl_timer ? "gptl" : frame->callback ? "callback" : frame->uses_context ? "job" : "driver",
                 r->phase, r->step, r->component, r->instance, r->parent, r->flags,
                 frame->selected, frame->recorded, r->gptl_thread);
  }
  debug_append(message, sizeof(message), &used, "]}\n");
  /* One stdio call keeps diagnostics from producer threads together. */
  fputs(message, stderr);
}

static void record_context_error(trace_thread *thread, const char *reason, int name_id, int64_t span_id)
{
  ++thread->statistics.context_errors;
  if (collector.debug_context) debug_context_error(thread, reason, name_id, span_id);
}

static int valid_string(const char *value, size_t capacity)
{
  return memchr(value, '\0', capacity) != NULL;
}

static int valid_utf8(const char *value, size_t length)
{
  size_t index = 0;
  while (index < length) {
    unsigned char first = (unsigned char)value[index++];
    unsigned int codepoint;
    unsigned int minimum;
    int remaining;
    if (first < 128)
      continue;
    if (first >= 194 && first <= 223) {
      codepoint = first & 31;
      minimum = 128;
      remaining = 1;
    } else if (first >= 224 && first <= 239) {
      codepoint = first & 15;
      minimum = 2048;
      remaining = 2;
    } else if (first >= 240 && first <= 244) {
      codepoint = first & 7;
      minimum = 65536;
      remaining = 3;
    } else {
      return 0;
    }
    while (remaining--) {
      unsigned char continuation;
      if (index == length)
        return 0;
      continuation = (unsigned char)value[index++];
      if ((continuation & 192) != 128)
        return 0;
      codepoint = (codepoint << 6) | (continuation & 63);
    }
    if (codepoint < minimum || codepoint > 1114111 || (codepoint >= 55296 && codepoint <= 57343))
      return 0;
  }
  return 1;
}

void trace_config_default(trace_config *config)
{
  if (!config)
    return;
  memset(config, 0, sizeof(*config));
  config->max_threads = 1;
  config->step_start = 1;
  config->step_count = 5;
  config->buffer_bytes = 64 * 1024 * 1024;
  config->cpu_buffer_bytes = 8 * 1024 * 1024;
  config->gpu_buffer_bytes = 64 * 1024 * 1024;
  strcpy(config->output_dir, "timing/trace");
  strcpy(config->components, "*");
  strcpy(config->ranks, "*");
  strcpy(config->nodes, "*");
}

static int next_pattern(const char **cursor, char *pattern, size_t capacity)
{
  const char *start = *cursor;
  const char *end;
  size_t length;
  while (*start == ' ')
    ++start;
  end = strchr(start, ',');
  if (!end)
    end = start + strlen(start);
  *cursor = *end ? end + 1 : end;
  while (end > start && end[-1] == ' ')
    --end;
  length = (size_t)(end - start);
  if (!length || length >= capacity)
    return TRACE_INVALID;
  memcpy(pattern, start, length);
  pattern[length] = '\0';
  return TRACE_SUCCESS;
}

static int rank_pattern(const char *pattern, int rank, int *matches)
{
  char *end;
  long first;
  long last;
  *matches = 0;
  if (!strcmp(pattern, "*")) {
    *matches = 1;
    return TRACE_SUCCESS;
  }
  if (!isdigit((unsigned char)pattern[0]))
    return TRACE_INVALID;
  errno = 0;
  first = strtol(pattern, &end, 10);
  if (errno || first > INT_MAX)
    return TRACE_INVALID;
  last = first;
  if (*end == '-') {
    const char *start = end + 1;
    if (!isdigit((unsigned char)*start))
      return TRACE_INVALID;
    last = strtol(start, &end, 10);
    if (errno || last > INT_MAX || last < first)
      return TRACE_INVALID;
  }
  if (*end)
    return TRACE_INVALID;
  *matches = rank >= first && rank <= last;
  return TRACE_SUCCESS;
}

static int filter_matches(const char *filter, const char *value)
{
  const char *cursor = filter;
  char pattern[TRACE_FILTER_LENGTH];
  do {
    if (next_pattern(&cursor, pattern, sizeof(pattern)) != TRACE_SUCCESS)
      return 0;
    if (fnmatch(pattern, value, 0) == 0)
      return 1;
  } while (*cursor);
  return 0;
}

static int rank_selected(const char *filter, int rank)
{
  const char *cursor = filter;
  char pattern[TRACE_FILTER_LENGTH];
  int matches;
  do {
    if (next_pattern(&cursor, pattern, sizeof(pattern)) != TRACE_SUCCESS ||
        rank_pattern(pattern, rank, &matches) != TRACE_SUCCESS)
      return 0;
    if (matches)
      return 1;
  } while (*cursor);
  return 0;
}

int trace_validate_config(const trace_config *config)
{
  const char *filters[3];
  int filter_index;
  if (!config)
    return TRACE_INVALID;
  if (!config->enabled)
    return TRACE_SUCCESS;
  if (config->enabled != 1 || config->capture_init < 0 || config->capture_init > 1 ||
      config->capture_final < 0 || config->capture_final > 1 || config->max_threads < 1 ||
      config->max_threads > 65536 || config->step_start < 1 || config->step_count < 0 ||
      config->step_count > INT64_MAX - config->step_start || config->detail_limit < -1 ||
      config->clock_check_final < 0 || config->clock_check_final > 1 ||
      config->cpu_sample_ms < 0 || (config->cpu_sample_ms &&
      (config->cpu_buffer_bytes < (int64_t)sizeof(trace_cpu_record) ||
       (uint64_t)config->cpu_buffer_bytes > SIZE_MAX)) ||
      config->gpu_backend < 0 || config->gpu_backend > 1 || (config->gpu_backend &&
      (config->gpu_buffer_bytes < (int64_t)sizeof(trace_gpu_record) ||
       (uint64_t)config->gpu_buffer_bytes > SIZE_MAX)) ||
      config->buffer_bytes < (int64_t)sizeof(trace_record) * config->max_threads ||
      (uint64_t)config->buffer_bytes > SIZE_MAX ||
      !valid_string(config->output_dir, sizeof(config->output_dir)) || !config->output_dir[0] ||
      !valid_string(config->components, sizeof(config->components)) ||
      !valid_string(config->ranks, sizeof(config->ranks)) ||
      !valid_string(config->nodes, sizeof(config->nodes)))
    return TRACE_INVALID;
  if (!valid_utf8(config->output_dir, strlen(config->output_dir)))
    return TRACE_INVALID;
  filters[0] = config->components;
  filters[1] = config->ranks;
  filters[2] = config->nodes;
  for (filter_index = 0; filter_index < 3; ++filter_index) {
    const char *cursor = filters[filter_index];
    char pattern[TRACE_FILTER_LENGTH];
    int matches;
    if (!valid_utf8(filters[filter_index], strlen(filters[filter_index])))
      return TRACE_INVALID;
    if (!*cursor || cursor[strlen(cursor) - 1] == ',')
      return TRACE_INVALID;
    do {
      if (next_pattern(&cursor, pattern, sizeof(pattern)) != TRACE_SUCCESS)
        return TRACE_INVALID;
      if (filter_index == 1 && rank_pattern(pattern, 0, &matches) != TRACE_SUCCESS)
        return TRACE_INVALID;
    } while (*cursor);
  }
  return TRACE_SUCCESS;
}

static void release_storage(void)
{
  trace_gpu_release(&collector);
  free(collector.records);
  free(collector.threads);
  free(collector.names);
  free(collector.components);
  free(collector.communicators);
  free(collector.cpu.records);
  free(collector.cpu.threads);
  collector.cpu.records = NULL;
  collector.cpu.threads = NULL;
  collector.records = NULL;
  collector.threads = NULL;
  collector.names = NULL;
  collector.components = NULL;
  collector.communicators = NULL;
}

int trace_initialize(const trace_config *config, const trace_process *process)
{
  size_t per_thread;
  int status;
  int thread_index;
  size_t run_index;
  if (initialized)
    return TRACE_STATE;
  status = trace_validate_config(config);
  if (status != TRACE_SUCCESS)
    return status;
  memset(&collector, 0, sizeof(collector));
  collector.generation = ++generation;
  collector.clock_reference_world_rank = -1;
  atomic_init(&collector.next_span, 1);
  atomic_init(&collector.step, 0);
  atomic_init(&collector.phase, TRACE_PHASE_INIT);
  atomic_init(&collector.model_date, 0);
  atomic_init(&collector.model_seconds, 0);
  atomic_init(&collector.thread_limit_hits, 0);
  atomic_init(&collector.name_limit_hits, 0);
  atomic_init(&collector.metadata_limit_hits, 0);
  atomic_init(&collector.clock_errors, 0);
  atomic_init(&collector.aggregate_timers, 0);
  atomic_init(&collector.debug_context_reports, 0);
  atomic_init(&collector.name_count, 0);
  atomic_init(&collector.cpu.window, 0);
  atomic_init(&collector.cpu.dropped_records, 0);
  atomic_init(&collector.cpu.errors, 0);
  atomic_init(&collector.cpu.thread_limit_hits, 0);
  if (!config->enabled) {
    initialized = 1;
    return TRACE_SUCCESS;
  }
  if (!process || process->world_rank < 0 || process->driver_rank < 0 ||
      process->driver_instance < 1 || !valid_string(process->run_id, sizeof(process->run_id)) ||
      !process->run_id[0])
    return TRACE_INVALID;
  for (run_index = 0; process->run_id[run_index]; ++run_index)
    if (!(process->run_id[run_index] >= 'a' && process->run_id[run_index] <= 'z') &&
        !(process->run_id[run_index] >= 'A' && process->run_id[run_index] <= 'Z') &&
        !(process->run_id[run_index] >= '0' && process->run_id[run_index] <= '9') &&
        process->run_id[run_index] != '_' && process->run_id[run_index] != '-')
      return TRACE_INVALID;
  collector.config = *config;
  collector.process = *process;
  {
    const char *debug = getenv("E3SM_TRACE_DEBUG_CONTEXT");
    collector.debug_context = debug && strcmp(debug, "1") == 0;
  }
  if (gethostname(collector.hostname, sizeof(collector.hostname)) != 0)
    return TRACE_IO;
  collector.hostname[sizeof(collector.hostname) - 1] = '\0';
  if (!valid_utf8(collector.hostname, strlen(collector.hostname)))
    return TRACE_INVALID;
  collector.selected = rank_selected(config->ranks, process->world_rank) &&
                       filter_matches(config->nodes, collector.hostname);
  status = trace_clock_now(&collector.origin);
  if (status != TRACE_SUCCESS || trace_clock_resolution(&collector.resolution) != TRACE_SUCCESS)
    return TRACE_CLOCK;
  /* Excluded ranks still describe component identity and group membership.
   * Metadata is bounded independently of selected event storage. */
  collector.names = calloc(TRACE_NAME_CAPACITY, TRACE_NAME_LENGTH);
  collector.components = calloc(TRACE_METADATA_CAPACITY, sizeof(trace_component_metadata));
  collector.communicators = calloc(TRACE_METADATA_CAPACITY, sizeof(trace_communicator_metadata));
  if (!collector.names || !collector.components || !collector.communicators) {
    release_storage();
    return TRACE_MEMORY;
  }
  collector.metadata_bytes = (int64_t)sizeof(trace_collector) +
    TRACE_NAME_CAPACITY * TRACE_NAME_LENGTH +
    TRACE_METADATA_CAPACITY * (sizeof(trace_component_metadata) + sizeof(trace_communicator_metadata));
  if (collector.selected) {
    per_thread = (size_t)(config->buffer_bytes / sizeof(trace_record)) / config->max_threads;
    collector.record_count = per_thread * config->max_threads;
    collector.records = calloc(collector.record_count, sizeof(trace_record));
    collector.threads = calloc((size_t)config->max_threads, sizeof(trace_thread));
    if (!collector.records || !collector.threads) {
      release_storage();
      return TRACE_MEMORY;
    }
    collector.metadata_bytes += (int64_t)config->max_threads * sizeof(trace_thread);
    for (thread_index = 0; thread_index < config->max_threads; ++thread_index) {
      collector.threads[thread_index].records = collector.records + per_thread * thread_index;
      collector.threads[thread_index].capacity = per_thread;
      collector.threads[thread_index].id = thread_index + 1;
    }
  }
  collector.final_statistics.event_bytes = (int64_t)(collector.record_count * sizeof(trace_record));
  collector.final_statistics.metadata_bytes = collector.metadata_bytes;
#ifdef E3SM_TRACE_GPTL
  if (collector.selected && config->detail_limit != 0) {
    if (GPTLobserver_register(observe_gptl, &collector) != 0) {
      release_storage();
      return TRACE_STATE;
    }
    collector.gptl_observer_attached = 1;
  }
#else
  if (config->detail_limit != 0) {
    release_storage();
    return TRACE_INVALID;
  }
#endif
  status = trace_writer_open(&collector);
  if (status != TRACE_SUCCESS) {
#ifdef E3SM_TRACE_GPTL
    if (collector.gptl_observer_attached)
      GPTLobserver_unregister(observe_gptl, &collector);
#endif
    release_storage();
    return status;
  }
  initialized = 1;
  atomic_store(&enabled, 1);
  trace_cpu_window(&collector, collector.config.capture_init);
  trace_cpu_start(&collector);
  trace_gpu_start(&collector);
  if (collector.debug_context)
    fprintf(stderr, "E3SM_TRACE_DEBUG_CONTEXT enabled world_rank=%d driver_instance=%d report_limit=16\n",
            collector.process.world_rank, collector.process.driver_instance);
  return TRACE_SUCCESS;
}

int trace_is_enabled(void)
{
  return atomic_load_explicit(&enabled, memory_order_acquire);
}

int trace_set_clock_calibration(int phase, int reference_world_rank, int driver_size,
                                const trace_clock_sample *sample)
{
  trace_clock_sample *stored;
  int *recorded;
  int64_t half;
  if (!trace_is_enabled()) return TRACE_SUCCESS;
  if (!sample || (phase != TRACE_PHASE_INIT && phase != TRACE_PHASE_FINAL) ||
      reference_world_rank < 0 || driver_size <= collector.process.driver_rank ||
      (collector.process.driver_rank == 0 && reference_world_rank != collector.process.world_rank) ||
      sample->local_ns < 0 || sample->reference_ns < 0 || sample->uncertainty_ns < 0 ||
      sample->roundtrip_ns < 0 || sample->samples < 0 || sample->samples > TRACE_CLOCK_EXCHANGES)
    return TRACE_INVALID;
  half = sample->roundtrip_ns / 2 + sample->roundtrip_ns % 2;
  if (sample->samples && (sample->uncertainty_ns < half ||
      (collector.process.driver_rank == 0 && sample->local_ns != sample->reference_ns)))
    return TRACE_INVALID;
  if (phase == TRACE_PHASE_FINAL &&
      (!collector.config.clock_check_final || !collector.clock_startup_recorded))
    return TRACE_STATE;
  if (collector.clock_startup_recorded &&
      (collector.clock_reference_world_rank != reference_world_rank || collector.clock_driver_size != driver_size))
    return TRACE_INVALID;
  stored = phase == TRACE_PHASE_INIT ? &collector.clock_startup : &collector.clock_final;
  recorded = phase == TRACE_PHASE_INIT ? &collector.clock_startup_recorded : &collector.clock_final_recorded;
  if (*recorded) {
    if (stored->local_ns != sample->local_ns || stored->reference_ns != sample->reference_ns ||
        stored->uncertainty_ns != sample->uncertainty_ns || stored->roundtrip_ns != sample->roundtrip_ns ||
        stored->samples != sample->samples)
      return TRACE_INVALID;
    return sample->samples ? TRACE_SUCCESS : TRACE_CLOCK;
  }
  collector.clock_reference_world_rank = reference_world_rank;
  collector.clock_driver_size = driver_size;
  *stored = *sample;
  *recorded = 1;
  if (!sample->samples) {
    atomic_fetch_add(&collector.clock_errors, 1);
    return TRACE_CLOCK;
  }
  return TRACE_SUCCESS;
}

static trace_thread *get_thread(void)
{
  if (local_generation == collector.generation && local_thread)
    return local_thread;
  pthread_mutex_lock(&registration_lock);
  if (collector.thread_count == collector.config.max_threads) {
    atomic_fetch_add(&collector.thread_limit_hits, 1);
    pthread_mutex_unlock(&registration_lock);
    return NULL;
  }
  local_thread = &collector.threads[collector.thread_count++];
  local_thread->owner = pthread_self();
#ifdef __linux__
  local_thread->os_id = (int64_t)syscall(SYS_gettid);
#else
  local_thread->os_id = 0;
#endif
  trace_cpu_observe(&local_thread->cpu, collector.origin);
  local_thread->os_start_ticks = -1;
  local_thread->accounting_id = -1;
  if (collector.config.cpu_sample_ms) {
    trace_cpu_stat identity;
    if (trace_cpu_read_stat("/proc/thread-self/stat", &identity) == TRACE_SUCCESS) {
      local_thread->os_start_ticks = identity.start_ticks;
      local_thread->accounting_id = identity.os_id;
    }
  }
  local_generation = collector.generation;
  pthread_mutex_unlock(&registration_lock);
  return local_thread;
}

int trace_register_name(const char *name, int length, int *name_id)
{
  int name_index;
  if (!name_id)
    return TRACE_INVALID;
  *name_id = 0;
  if (!trace_is_enabled())
    return TRACE_SUCCESS;
  if (!name || length < 1 || length >= TRACE_NAME_LENGTH || memchr(name, '\0', (size_t)length) ||
      !valid_utf8(name, (size_t)length))
    return TRACE_INVALID;
  pthread_mutex_lock(&registration_lock);
  for (name_index = 0; name_index < collector.name_count; ++name_index)
    if ((int)strlen(collector.names[name_index]) == length &&
        memcmp(collector.names[name_index], name, (size_t)length) == 0) {
      *name_id = name_index + 1;
      pthread_mutex_unlock(&registration_lock);
      return TRACE_SUCCESS;
    }
  if (collector.name_count == TRACE_NAME_CAPACITY) {
    atomic_fetch_add(&collector.name_limit_hits, 1);
    pthread_mutex_unlock(&registration_lock);
    return TRACE_LIMIT;
  }
  memcpy(collector.names[collector.name_count], name, (size_t)length);
  *name_id = ++collector.name_count;
  pthread_mutex_unlock(&registration_lock);
  return TRACE_SUCCESS;
}

int trace_register_component(int component_id, int implementation_id,
                             int instance, int communicator_id)
{
  int index;
  trace_component_metadata *metadata;
  if (!trace_is_enabled())
    return TRACE_SUCCESS;
  if (component_id < 1 || component_id > collector.name_count ||
      implementation_id < 1 || implementation_id > collector.name_count ||
      instance < 1 || communicator_id < 1)
    return TRACE_INVALID;
  for (index = 0; index < collector.component_count; ++index) {
    metadata = &collector.components[index];
    if (metadata->component == component_id && metadata->instance == instance)
      return metadata->implementation == implementation_id && metadata->communicator == communicator_id
        ? TRACE_SUCCESS : TRACE_INVALID;
  }
  if (collector.component_count == TRACE_METADATA_CAPACITY) {
    atomic_fetch_add(&collector.metadata_limit_hits, 1);
    return TRACE_LIMIT;
  }
  metadata = &collector.components[collector.component_count++];
  metadata->component = component_id;
  metadata->implementation = implementation_id;
  metadata->instance = instance;
  metadata->communicator = communicator_id;
  return TRACE_SUCCESS;
}

int trace_register_communicator(int communicator_id, int local_rank, int size, int nthreads)
{
  int index;
  trace_communicator_metadata *metadata;
  if (!trace_is_enabled())
    return TRACE_SUCCESS;
  if (communicator_id < 1 || local_rank < -1 || size < 0 || local_rank >= size || nthreads < 1)
    return TRACE_INVALID;
  for (index = 0; index < collector.communicator_count; ++index) {
    metadata = &collector.communicators[index];
    if (metadata->id == communicator_id)
      return metadata->local_rank == local_rank && metadata->size == size && metadata->nthreads == nthreads
        ? TRACE_SUCCESS : TRACE_INVALID;
  }
  if (collector.communicator_count == TRACE_METADATA_CAPACITY) {
    atomic_fetch_add(&collector.metadata_limit_hits, 1);
    return TRACE_LIMIT;
  }
  metadata = &collector.communicators[collector.communicator_count++];
  metadata->id = communicator_id;
  metadata->local_rank = local_rank;
  metadata->size = size;
  metadata->nthreads = nthreads;
  return TRACE_SUCCESS;
}

static int capture_active(int phase, int64_t step)
{
  if (phase == TRACE_PHASE_INIT)
    return collector.config.capture_init;
  if (phase == TRACE_PHASE_FINAL)
    return collector.config.capture_final;
  return step >= collector.config.step_start &&
         step - collector.config.step_start < collector.config.step_count;
}

int trace_gpu_context_selected(const trace_context *context)
{
  char component[TRACE_NAME_LENGTH + 32];
  int phase = context->phase ? context->phase : atomic_load(&collector.phase);
  int64_t step = context->phase ? context->step : atomic_load(&collector.step);
  if (!capture_active(phase, step)) return 0;
  if (!context->component_id || (context->flags & (TRACE_CONTEXT_UNKNOWN | TRACE_CONTEXT_AMBIGUOUS)))
    return filter_matches(collector.config.components, "unknown");
  if (context->component_id < 0 || context->component_id > atomic_load(&collector.name_count)) return 0;
  snprintf(component, sizeof(component), "%s:%d", collector.names[context->component_id - 1],
           context->component_instance);
  return filter_matches(collector.config.components, component) ||
    filter_matches(collector.config.components, collector.names[context->component_id - 1]);
}

static int append_record(trace_thread *thread, const trace_record *record)
{
  if (thread->count == thread->capacity) {
    ++thread->statistics.dropped_records;
    return TRACE_LIMIT;
  }
  thread->records[thread->count++] = *record;
  return TRACE_SUCCESS;
}

static void assign_parent(trace_thread *thread, int depth, trace_record *record)
{
  int frame_index;
  record->parent = 0;
  record->flags &= ~(TRACE_FILTERED_ANCESTRY | TRACE_UNAVAILABLE_ANCESTRY);
  for (frame_index = depth - 1; frame_index >= 0; --frame_index) {
    trace_frame *ancestor = &thread->stack[frame_index];
    if (ancestor->recorded) {
      record->parent = ancestor->begin.span;
      return;
    }
    record->flags |= ancestor->selected ? TRACE_UNAVAILABLE_ANCESTRY : TRACE_FILTERED_ANCESTRY;
    if (ancestor->uses_context) {
      record->parent = ancestor->begin.parent;
      record->flags |= ancestor->begin.flags & (TRACE_FILTERED_ANCESTRY | TRACE_UNAVAILABLE_ANCESTRY);
      return;
    }
  }
}

static void snapshot_frame(trace_thread *thread, int index, trace_context *context)
{
  trace_frame *frame = &thread->stack[index];
  trace_record record = frame->begin;
  if (!frame->recorded && !frame->uses_context)
    assign_parent(thread, index, &record);
  memset(context, 0, sizeof(*context));
  context->generation = (int64_t)collector.generation;
  context->parent_id = frame->recorded ? record.span : record.parent;
  context->flags = record.flags & ~(TRACE_CLIPPED_START | TRACE_CLIPPED_END);
  if (!frame->recorded)
    context->flags |= frame->selected ? TRACE_UNAVAILABLE_ANCESTRY : TRACE_FILTERED_ANCESTRY;
  context->component_id = record.component;
  context->component_instance = record.instance;
  context->communicator_id = record.communicator;
  context->phase = record.phase;
  context->invocation = record.invocation;
  context->step = record.step;
  context->model_date = record.model_date;
  context->model_seconds = record.model_seconds;
}

static void publish_callback(trace_thread *thread, int index)
{
  trace_context context;
  snapshot_frame(thread, index, &context);
  pthread_mutex_lock(&context_lock);
  ++thread->callback_depth;
  ++collector.active_callbacks;
  thread->callback_context = context;
  if (collector.active_callbacks == 1)
    collector.current_callback = context;
  pthread_mutex_unlock(&context_lock);
}

static void remove_callback(trace_thread *thread)
{
  trace_context remaining = {0};
  int index;
  for (index = thread->depth - 1; index >= 0; --index)
    if (thread->stack[index].callback) {
      snapshot_frame(thread, index, &remaining);
      break;
    }
  pthread_mutex_lock(&context_lock);
  --thread->callback_depth;
  --collector.active_callbacks;
  thread->callback_context = remaining;
  if (collector.active_callbacks == 1) {
    /* Usually callbacks are serial. Scan only when concurrent/nested scopes
     * collapse back to one. Registration does not modify these fields. */
    for (index = 0; index < collector.config.max_threads; ++index)
      if (collector.threads[index].callback_depth) {
        collector.current_callback = collector.threads[index].callback_context;
        break;
      }
  }
  pthread_mutex_unlock(&context_lock);
}

int trace_context_snapshot(trace_context *context)
{
  if (!context)
    return TRACE_INVALID;
  memset(context, 0, sizeof(*context));
  if (!trace_is_enabled() || !collector.selected)
    return TRACE_SUCCESS;
  if (local_generation == collector.generation && local_thread && local_thread->depth) {
    snapshot_frame(local_thread, local_thread->depth - 1, context);
  } else {
    pthread_mutex_lock(&context_lock);
    if (collector.active_callbacks == 1) {
      *context = collector.current_callback;
      context->flags |= TRACE_CONTEXT_INHERITED;
    } else {
      context->generation = (int64_t)collector.generation;
      context->flags = TRACE_CONTEXT_UNKNOWN;
      if (collector.active_callbacks > 1) context->flags |= TRACE_CONTEXT_AMBIGUOUS;
      context->phase = atomic_load(&collector.phase);
    }
    pthread_mutex_unlock(&context_lock);
  }
  /* A queued job's nested timers retain its launch attribution. A fresh
   * snapshot from a driver callback uses the current coupling clock. */
  if (!(local_generation == collector.generation && local_thread && local_thread->depth &&
        local_thread->stack[local_thread->depth - 1].uses_context &&
        (!local_thread->stack[local_thread->depth - 1].gptl_timer ||
         local_thread->stack[local_thread->depth - 1].preserves_clock))) {
    context->step = atomic_load(&collector.step);
    context->model_date = atomic_load(&collector.model_date);
    context->model_seconds = atomic_load(&collector.model_seconds);
    if (local_generation == collector.generation && local_thread && local_thread->depth &&
        local_thread->stack[local_thread->depth - 1].gptl_timer)
      context->phase = atomic_load(&collector.phase);
  }
  return TRACE_SUCCESS;
}

static int span_begin(int name_id, int component_id, int component_instance,
                      int communicator_id, int phase, int invocation,
                      const trace_context *context, int callback,
                      const void *gptl_timer, int gptl_thread, int64_t *span_id)
{
  trace_thread *thread;
  trace_frame *frame;
  char component[TRACE_NAME_LENGTH + 32];
  int64_t timestamp;
  int status = TRACE_SUCCESS;
  if (!span_id)
    return TRACE_INVALID;
  *span_id = 0;
  if (!trace_is_enabled() || !collector.selected)
    return TRACE_SUCCESS;
  if (name_id < 1 || name_id > collector.name_count || component_id < 0 ||
      component_id > collector.name_count || component_instance < 0 || communicator_id < 0 ||
      phase < TRACE_PHASE_INIT || phase > TRACE_PHASE_FINAL || invocation < 0)
    return TRACE_INVALID;
  if (callback && (component_id == 0 || component_instance == 0)) return TRACE_INVALID;
  thread = get_thread();
  if (!thread)
    return TRACE_LIMIT;
  if (thread->depth == TRACE_CONTEXT_DEPTH) {
    record_context_error(thread, "context depth limit", name_id, 0);
    return TRACE_LIMIT;
  }
  if (trace_clock_now(&timestamp) != TRACE_SUCCESS) {
    atomic_fetch_add(&collector.clock_errors, 1);
    return TRACE_CLOCK;
  }
  frame = &thread->stack[thread->depth];
  memset(frame, 0, sizeof(*frame));
  frame->begin.timestamp = timestamp - collector.origin;
  frame->begin.span = atomic_fetch_add(&collector.next_span, 1);
  frame->begin.parent = thread->depth ? thread->stack[thread->depth - 1].begin.span : 0;
  frame->begin.name = name_id;
  frame->begin.component = component_id;
  frame->begin.instance = component_instance;
  frame->begin.communicator = communicator_id;
  frame->begin.phase = phase;
  frame->begin.invocation = invocation;
  frame->begin.step = atomic_load(&collector.step);
  frame->begin.model_date = atomic_load(&collector.model_date);
  frame->begin.model_seconds = atomic_load(&collector.model_seconds);
  frame->begin.kind = TRACE_BEGIN;
  frame->callback = callback;
  frame->uses_context = context != NULL;
  frame->gptl_timer = gptl_timer;
  if (gptl_timer && thread->depth) {
    trace_frame *parent = &thread->stack[thread->depth - 1];
    frame->preserves_clock = parent->gptl_timer ? parent->preserves_clock : parent->uses_context;
  }
  frame->begin.gptl = gptl_timer != NULL;
  frame->begin.gptl_thread = gptl_thread;
  if (context) {
    frame->begin.parent = context->parent_id;
    frame->begin.step = context->step;
    frame->begin.model_date = context->model_date;
    frame->begin.model_seconds = context->model_seconds;
    frame->begin.flags = context->flags;
  }
  if (context && (context->flags & TRACE_CONTEXT_UNKNOWN)) {
    frame->selected = filter_matches(collector.config.components, "unknown");
  } else if (component_id) {
    snprintf(component, sizeof(component), "%s:%d", collector.names[component_id - 1], component_instance);
    frame->selected = filter_matches(collector.config.components, component) ||
                      filter_matches(collector.config.components, collector.names[component_id - 1]);
  } else {
    frame->selected = filter_matches(collector.config.components, "cpl");
  }
  if (gptl_timer && collector.config.detail_limit > 0) {
    int index = thread->depth - 1;
    int level = 1;
    while (index >= 0 && thread->stack[index--].gptl_timer) ++level;
    if (level > collector.config.detail_limit) frame->selected = 0;
  }
  frame->overlapped = frame->selected && capture_active(phase, frame->begin.step);
  if (frame->overlapped) {
    if (!context) assign_parent(thread, thread->depth, &frame->begin);
    status = append_record(thread, &frame->begin);
    frame->recorded = status == TRACE_SUCCESS;
  }
  ++thread->depth;
  if (callback) publish_callback(thread, thread->depth - 1);
  *span_id = frame->begin.span;
  return status;
}

int trace_span_begin(int name_id, int component_id, int instance,
                     int communicator_id, int phase, int invocation, int64_t *span_id)
{
  return span_begin(name_id, component_id, instance, communicator_id, phase, invocation, NULL, 0, NULL, -1, span_id);
}

int trace_callback_begin(int name_id, int component_id, int instance,
                         int communicator_id, int phase, int invocation, int64_t *span_id)
{
  return span_begin(name_id, component_id, instance, communicator_id, phase, invocation, NULL, 1, NULL, -1, span_id);
}

int trace_span_begin_context(int name_id, const trace_context *context, int64_t *span_id)
{
  trace_context inherited;
  if (!span_id) return TRACE_INVALID;
  *span_id = 0;
  if (!trace_is_enabled() || !collector.selected) return TRACE_SUCCESS;
  if (!context) {
    trace_context_snapshot(&inherited);
  } else {
    inherited = *context;
    inherited.flags |= TRACE_CONTEXT_EXPLICIT;
  }
  if (inherited.generation != (int64_t)collector.generation || inherited.parent_id < 0 ||
      inherited.step < 0 || inherited.model_date < 0 || inherited.model_seconds < 0 ||
      inherited.model_seconds >= 86400 ||
      inherited.component_id < 0 || inherited.component_id > collector.name_count ||
      inherited.component_instance < 0 || inherited.communicator_id < 0 || inherited.invocation < 0 ||
      inherited.phase < TRACE_PHASE_INIT || inherited.phase > TRACE_PHASE_FINAL ||
      ((inherited.flags & TRACE_CONTEXT_UNKNOWN) &&
       (inherited.component_id != 0 || inherited.component_instance != 0 || inherited.communicator_id != 0)) ||
      (inherited.flags & ~(TRACE_FILTERED_ANCESTRY | TRACE_UNAVAILABLE_ANCESTRY |
                           TRACE_CONTEXT_UNKNOWN | TRACE_CONTEXT_AMBIGUOUS |
                           TRACE_CONTEXT_INHERITED | TRACE_CONTEXT_EXPLICIT)) ||
      ((inherited.flags & TRACE_CONTEXT_AMBIGUOUS) && !(inherited.flags & TRACE_CONTEXT_UNKNOWN))) {
    trace_thread *thread = get_thread();
    if (thread) record_context_error(thread, "invalid propagated context", name_id, inherited.parent_id);
    return TRACE_INVALID;
  }
  return span_begin(name_id, inherited.component_id, inherited.component_instance,
                    inherited.communicator_id, inherited.phase, inherited.invocation,
                    &inherited, 0, NULL, -1, span_id);
}

static int finish_frame(trace_thread *thread, const trace_frame *frame)
{
  trace_record end;
  int64_t timestamp;
  int status = TRACE_SUCCESS;
  if (trace_clock_now(&timestamp) != TRACE_SUCCESS) {
    atomic_fetch_add(&collector.clock_errors, 1);
    return TRACE_CLOCK;
  }
  end = frame->begin;
  end.timestamp = timestamp - collector.origin;
  end.kind = TRACE_END;
  if (frame->recorded) {
    if (!capture_active(frame->begin.phase, atomic_load(&collector.step)))
      end.flags |= TRACE_CLIPPED_END;
    status = append_record(thread, &end);
    if (status != TRACE_SUCCESS)
      ++thread->statistics.incomplete_spans;
  }
  return status;
}

int trace_span_end(int64_t span_id)
{
  trace_thread *thread;
  trace_frame *frame;
  if (!span_id || !trace_is_enabled() || !collector.selected)
    return TRACE_SUCCESS;
  thread = get_thread();
  if (!thread)
    return TRACE_LIMIT;
  if (!thread->depth || thread->stack[thread->depth - 1].begin.span != span_id) {
    record_context_error(thread, "span end nesting mismatch", 0, span_id);
    return TRACE_STATE;
  }
  frame = &thread->stack[--thread->depth];
  if (frame->callback) remove_callback(thread);
  return finish_frame(thread, frame);
}

int trace_set_step(int64_t step, int model_date, int model_seconds)
{
  int64_t previous;
  trace_record record;
  trace_thread *thread;
  int status = TRACE_SUCCESS;
  int thread_index;
  if (!trace_is_enabled())
    return TRACE_SUCCESS;
  if (step < 0 || model_date < 0 || model_seconds < 0 || model_seconds >= 86400)
    return TRACE_INVALID;
  previous = atomic_load(&collector.step);
  atomic_store(&collector.model_date, model_date);
  atomic_store(&collector.model_seconds, model_seconds);
  atomic_store(&collector.step, step);
  if (step > 0) atomic_store(&collector.phase, TRACE_PHASE_RUN);
  trace_cpu_window(&collector, capture_active(atomic_load(&collector.phase), step));
  trace_gpu_window(&collector, capture_active(atomic_load(&collector.phase), step));
  if (collector.selected && (capture_active(TRACE_PHASE_RUN, previous) || capture_active(TRACE_PHASE_RUN, step))) {
    thread = get_thread();
    if (!thread)
      return TRACE_LIMIT;
    memset(&record, 0, sizeof(record));
    if (trace_clock_now(&record.timestamp) != TRACE_SUCCESS) {
      atomic_fetch_add(&collector.clock_errors, 1);
      return TRACE_CLOCK;
    }
    record.timestamp -= collector.origin;
    record.kind = TRACE_STEP;
    record.step = step;
    record.model_date = model_date;
    record.model_seconds = model_seconds;
    status = append_record(thread, &record);
  }
  if (collector.selected && capture_active(TRACE_PHASE_RUN, step)) {
    for (thread_index = 0; thread_index < collector.thread_count; ++thread_index) {
      int frame_index;
      thread = &collector.threads[thread_index];
      for (frame_index = 0; frame_index < thread->depth; ++frame_index) {
        trace_frame *frame = &thread->stack[frame_index];
        if (!frame->selected || frame->overlapped || frame->begin.phase != TRACE_PHASE_RUN)
          continue;
        frame->overlapped = 1;
        frame->begin.flags |= TRACE_CLIPPED_START;
        if (!frame->uses_context) assign_parent(thread, frame_index, &frame->begin);
        frame->recorded = append_record(thread, &frame->begin) == TRACE_SUCCESS;
        if (!frame->recorded)
          status = TRACE_LIMIT;
      }
      /* Refresh published parent availability when a window admits a callback.
       * Step updates are quiescent, so no producer can be mutating its stack. */
      pthread_mutex_lock(&context_lock);
      for (frame_index = thread->depth - 1; frame_index >= 0; --frame_index)
        if (thread->stack[frame_index].callback) {
          snapshot_frame(thread, frame_index, &thread->callback_context);
          if (collector.active_callbacks == 1) collector.current_callback = thread->callback_context;
          break;
        }
      pthread_mutex_unlock(&context_lock);
    }
  }
  return status;
}

int trace_set_phase(int phase)
{
  if (!trace_is_enabled()) return TRACE_SUCCESS;
  if (phase < TRACE_PHASE_INIT || phase > TRACE_PHASE_FINAL) return TRACE_INVALID;
  atomic_store(&collector.phase, phase);
  trace_cpu_window(&collector, capture_active(phase, atomic_load(&collector.step)));
  trace_gpu_window(&collector, capture_active(phase, atomic_load(&collector.step)));
  return TRACE_SUCCESS;
}

#ifdef E3SM_TRACE_GPTL
/* Discard interrupted intervals without fabricating end timestamps. Driver
 * scopes survive GPTL reset/finalize; these operations require quiescence. */
static void abandon_gptl(trace_thread *thread, const char *reason)
{
  int source, destination = 0;
  int lost_parent = 0;
  for (source = 0; source < thread->depth; ++source)
    if (thread->stack[source].gptl_timer) {
      record_context_error(thread, reason, thread->stack[source].begin.name, thread->stack[source].begin.span);
      break;
    }
  for (source = 0; source < thread->depth; ++source) {
    trace_frame *frame = &thread->stack[source];
    if (frame->gptl_timer) {
      if (frame->recorded) ++thread->statistics.incomplete_spans;
      lost_parent = 1;
      continue;
    }
    if (lost_parent) frame->begin.flags |= TRACE_UNAVAILABLE_ANCESTRY;
    thread->stack[destination++] = *frame;
  }
  thread->depth = destination;
  pthread_mutex_lock(&context_lock);
  for (source = thread->depth - 1; source >= 0; --source)
    if (thread->stack[source].callback) {
      snapshot_frame(thread, source, &thread->callback_context);
      if (collector.active_callbacks == 1) collector.current_callback = thread->callback_context;
      break;
    }
  pthread_mutex_unlock(&context_lock);
}

static void observe_gptl(GPTLobserver_event event, const void *timer,
                         const char *name, int gptl_thread, void *data)
{
  trace_thread *thread;
  int index, name_id, status;
  int64_t token;
  trace_context context;
  (void)data;
  if (!trace_is_enabled() || !collector.selected) return;
  if (event == GPTL_OBSERVER_RESET || event == GPTL_OBSERVER_FINALIZE) {
    for (index = 0; index < collector.thread_count; ++index)
      abandon_gptl(&collector.threads[index], event == GPTL_OBSERVER_RESET ? "GPTL reset with open timers" :
                   "GPTL finalize with open timers");
    return;
  }
  if (event == GPTL_OBSERVER_AGGREGATE) {
    atomic_fetch_add(&collector.aggregate_timers, 1);
    return;
  }
  if (event == GPTL_OBSERVER_STOP_ERROR) {
    thread = get_thread();
    if (thread) record_context_error(thread, "GPTL stop failure", 0, 0);
    return;
  }
  if (event == GPTL_OBSERVER_BEGIN) {
    status = trace_register_name(name, (int)strlen(name), &name_id);
    if (status != TRACE_SUCCESS) {
      if (status < 0 && (thread = get_thread())) record_context_error(thread, "GPTL name registration failure", 0, 0);
      return;
    }
    trace_context_snapshot(&context);
    span_begin(name_id, context.component_id, context.component_instance,
               context.communicator_id, context.phase, context.invocation,
               &context, 0, timer, gptl_thread, &token);
    return;
  }
  /* An end can belong to a timer started before observer registration, or a
   * begin rejected at a bounded storage limit. It has no recoverable interval. */
  if (local_generation != collector.generation || !local_thread) return;
  thread = local_thread;
  for (index = thread->depth - 1; index >= 0; --index)
    if (thread->stack[index].gptl_timer == timer) break;
  if (index < 0) return;
  /* GPTL accepts overlapping timers: their stop order need not reverse start
   * order. End only the matching interval; other timers and driver/job scopes
   * remain live with their immutable launch context and original parent IDs. */
  finish_frame(thread, &thread->stack[index]);
  if (index + 1 < thread->depth)
    memmove(&thread->stack[index], &thread->stack[index + 1],
            (size_t)(thread->depth - index - 1) * sizeof(trace_frame));
  --thread->depth;
}
#endif

static void collect_statistics(trace_statistics *statistics)
{
  int thread_index;
  memset(statistics, 0, sizeof(*statistics));
  statistics->event_bytes = (int64_t)(collector.record_count * sizeof(trace_record));
  statistics->metadata_bytes = collector.metadata_bytes;
  statistics->thread_limit_hits = atomic_load(&collector.thread_limit_hits);
  statistics->name_limit_hits = atomic_load(&collector.name_limit_hits);
  statistics->metadata_limit_hits = atomic_load(&collector.metadata_limit_hits);
  statistics->clock_errors = atomic_load(&collector.clock_errors);
  statistics->aggregate_timers = atomic_load(&collector.aggregate_timers);
  statistics->cpu_dropped_records = atomic_load(&collector.cpu.dropped_records);
  statistics->cpu_errors = atomic_load(&collector.cpu.errors);
  statistics->cpu_thread_limit_hits = atomic_load(&collector.cpu.thread_limit_hits);
  statistics->cpu_event_bytes = collector.cpu.records ?
    (int64_t)(collector.cpu.capacity * sizeof(trace_cpu_record)) : 0;
  trace_gpu_statistics(&collector, statistics);
  for (thread_index = 0; thread_index < collector.thread_count; ++thread_index) {
    trace_thread *thread = &collector.threads[thread_index];
    statistics->records += (int64_t)thread->count;
    statistics->dropped_records += thread->statistics.dropped_records;
    statistics->context_errors += thread->statistics.context_errors;
    statistics->incomplete_spans += thread->statistics.incomplete_spans;
  }
}

int trace_get_statistics(trace_statistics *statistics)
{
  if (!statistics)
    return TRACE_INVALID;
  if (trace_is_enabled())
    collect_statistics(statistics);
  else
    *statistics = collector.final_statistics;
  return TRACE_SUCCESS;
}

int trace_finalize(void)
{
  int status;
  int thread_index;
  if (!initialized)
    return TRACE_SUCCESS;
#ifdef E3SM_TRACE_GPTL
  if (collector.gptl_observer_attached)
    GPTLobserver_unregister(observe_gptl, &collector);
#endif
  atomic_store(&enabled, 0);
  trace_cpu_window(&collector, 0);
  trace_cpu_stop(&collector);
  trace_gpu_stop(&collector);
  initialized = 0;
  if (!collector.config.enabled)
    return TRACE_SUCCESS;
  if (collector.config.clock_check_final && !collector.clock_final_recorded)
    atomic_fetch_add(&collector.clock_errors, 1);
  status = trace_clock_now(&collector.finish);
  if (status != TRACE_SUCCESS) {
    atomic_fetch_add(&collector.clock_errors, 1);
    collector.finish = collector.origin;
  }
  for (thread_index = 0; thread_index < collector.thread_count; ++thread_index) {
    trace_thread *thread = &collector.threads[thread_index];
    int frame_index;
    for (frame_index = 0; frame_index < thread->depth; ++frame_index)
      if (thread->stack[frame_index].recorded)
        ++thread->statistics.incomplete_spans;
  }
  collect_statistics(&collector.final_statistics);
  if (trace_writer_finish(&collector) != TRACE_SUCCESS)
    status = TRACE_IO;
  release_storage();
  return status;
}

const char *trace_status_string(int status)
{
  switch (status) {
  case TRACE_SUCCESS: return "success";
  case TRACE_LIMIT: return "capture storage or context limit reached";
  case TRACE_INVALID: return "invalid trace configuration or event";
  case TRACE_STATE: return "invalid collector lifecycle or span nesting";
  case TRACE_MEMORY: return "trace allocation failed";
  case TRACE_IO: return "trace output failed";
  case TRACE_CLOCK: return "monotonic clock or calibration unavailable";
  default: return "unknown trace status";
  }
}
