#define _POSIX_C_SOURCE 200809L
#include "trace_private.h"

#include <inttypes.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
  uint64_t operation, correlation;
  trace_context context;
  int kind, selected, next;
} gpu_launch;

struct trace_gpu_state {
  trace_collector *collector;
  pthread_mutex_t lock;
  trace_gpu_record *records;
  gpu_launch *launches;
  int *buckets;
  size_t capacity, count;
  int free_slot, window_count, active;
  int64_t windows[TRACE_GPU_WINDOW_CAPACITY][2];
  const char *status;
  atomic_llong dropped, errors, correlation_errors, buffer_limit_hits;
};

static unsigned bucket(uint64_t operation, int kind)
{
  if (kind == TRACE_GPU_FILL) kind = TRACE_GPU_COPY;
  uint64_t value = operation ^ ((uint64_t)kind << 61);
  value ^= value >> 30;
  value *= UINT64_C(0xbf58476d1ce4e5b9);
  value ^= value >> 27;
  return (unsigned)(value & (2 * TRACE_GPU_PENDING_CAPACITY - 1));
}

void trace_gpu_error(trace_gpu_state *state, int buffer_limit)
{
  if (!state) return;
  atomic_fetch_add(buffer_limit ? &state->buffer_limit_hits : &state->errors, 1);
}

void trace_gpu_window(void *value, int active)
{
  trace_collector *collector = value;
  trace_gpu_state *state = collector->gpu;
  int64_t now;
  if (!state) return;
  pthread_mutex_lock(&state->lock);
  if (state->active != active) {
    if (trace_clock_now(&now) != TRACE_SUCCESS) {
      trace_gpu_error(state, 0);
    } else if (active) {
      if (state->window_count == TRACE_GPU_WINDOW_CAPACITY) {
        trace_gpu_error(state, 1);
      } else {
        state->windows[state->window_count][0] = now;
        state->windows[state->window_count++][1] = INT64_MAX;
      }
    } else if (state->window_count) {
      state->windows[state->window_count - 1][1] = now;
    }
    state->active = active;
  }
  pthread_mutex_unlock(&state->lock);
}

void trace_gpu_launch(trace_gpu_state *state, uint64_t operation, int kind,
                      uint64_t correlation, const trace_context *context)
{
  unsigned hash = bucket(operation, kind);
  int slot;
  int selected = trace_gpu_context_selected(context);
  if (kind == TRACE_GPU_FILL) kind = TRACE_GPU_COPY;
  pthread_mutex_lock(&state->lock);
  for (slot = state->buckets[hash]; slot >= 0; slot = state->launches[slot].next)
    if (state->launches[slot].operation == operation && state->launches[slot].kind == kind) break;
  if (slot >= 0) {
    /* Reused identifiers cannot justify choosing one launch's ownership. */
    if (selected || state->launches[slot].selected)
      atomic_fetch_add(&state->correlation_errors, 1);
    state->launches[slot].context.flags |= TRACE_CONTEXT_UNKNOWN | TRACE_CONTEXT_AMBIGUOUS;
    state->launches[slot].context.component_id = 0;
    state->launches[slot].context.component_instance = 0;
    state->launches[slot].context.communicator_id = 0;
    state->launches[slot].context.parent_id = 0;
    state->launches[slot].selected |= selected;
  } else if (state->free_slot < 0) {
    trace_gpu_error(state, 1);
  } else {
    slot = state->free_slot;
    state->free_slot = state->launches[slot].next;
    state->launches[slot] = (gpu_launch){operation, correlation, *context, kind, selected, state->buckets[hash]};
    state->buckets[hash] = slot;
  }
  pthread_mutex_unlock(&state->lock);
}

void trace_gpu_complete(trace_gpu_state *state, const trace_gpu_activity *activity)
{
  trace_gpu_record record = {*activity, {0}, 0};
  int slot, selected = 0, index;
  unsigned hash = bucket(activity->operation_id, activity->kind);
  int *link;
  int kind = activity->kind == TRACE_GPU_FILL ? TRACE_GPU_COPY : activity->kind;
  if (activity->append > 0 && activity->append < state->collector->origin) return;
  pthread_mutex_lock(&state->lock);
  link = &state->buckets[hash];
  while (*link >= 0) {
    gpu_launch *launch = &state->launches[*link];
    if (launch->operation == activity->operation_id && launch->kind == kind) break;
    link = &launch->next;
  }
  slot = *link;
  if (slot >= 0) {
    gpu_launch *launch = &state->launches[slot];
    selected = launch->selected;
    record.launch = launch->context;
    record.correlated = launch->correlation == activity->correlation_id;
    *link = launch->next;
    launch->next = state->free_slot;
    state->free_slot = slot;
  } else {
    /* Delivery may precede launch notification or correlation may be lost.
     * Retain only operations whose append time is in an observed window;
     * never infer component ownership from the delivery thread. */
    for (index = 0; index < state->window_count; ++index)
      selected |= activity->append >= state->windows[index][0] && activity->append < state->windows[index][1];
  }
  if (selected) {
    if (!record.correlated) {
      memset(&record.launch, 0, sizeof(record.launch));
      record.launch.flags = TRACE_CONTEXT_UNKNOWN;
      atomic_fetch_add(&state->correlation_errors, 1);
    }
    if (activity->start <= 0 || activity->end < activity->start ||
        activity->start < state->collector->origin ||
        (!activity->device_uuid[0] && !activity->pci_address[0])) {
      trace_gpu_error(state, 0);
    } else if (state->count == state->capacity) {
      atomic_fetch_add(&state->dropped, 1);
    } else {
      state->records[state->count++] = record;
    }
  }
  pthread_mutex_unlock(&state->lock);
}

void trace_gpu_start(void *value)
{
  trace_collector *collector = value;
  trace_gpu_state *state;
  int index;
  if (!collector->config.gpu_backend || !collector->selected) return;
  state = calloc(1, sizeof(*state));
  if (!state) {
    /* Store failure in the collector's always-present statistics. */
    collector->gpu_init_error = 1;
    return;
  }
  collector->gpu = state;
  state->collector = collector;
  state->status = "starting";
  if (pthread_mutex_init(&state->lock, NULL) != 0) {
    free(state);
    collector->gpu = NULL;
    collector->gpu_init_error = 1;
    return;
  }
  atomic_init(&state->dropped, 0);
  atomic_init(&state->errors, 0);
  atomic_init(&state->correlation_errors, 0);
  atomic_init(&state->buffer_limit_hits, 0);
  if (!trace_pti_available()) {
    state->status = "unavailable";
    trace_gpu_error(state, 0);
    return;
  }
  state->capacity = (size_t)collector->config.gpu_buffer_bytes / sizeof(trace_gpu_record);
  state->records = calloc(state->capacity, sizeof(trace_gpu_record));
  state->launches = calloc(TRACE_GPU_PENDING_CAPACITY, sizeof(gpu_launch));
  state->buckets = malloc(2 * TRACE_GPU_PENDING_CAPACITY * sizeof(int));
  if (!state->records || !state->launches || !state->buckets) {
    free(state->records); free(state->launches); free(state->buckets);
    state->records = NULL; state->launches = NULL; state->buckets = NULL;
    state->status = "failed";
    trace_gpu_error(state, 0);
    return;
  }
  for (index = 0; index < 2 * TRACE_GPU_PENDING_CAPACITY; ++index) state->buckets[index] = -1;
  for (index = 0; index < TRACE_GPU_PENDING_CAPACITY; ++index) state->launches[index].next = index + 1;
  state->launches[TRACE_GPU_PENDING_CAPACITY - 1].next = -1;
  trace_gpu_window(collector, collector->config.capture_init);
  index = trace_pti_start(state);
  state->status = index == TRACE_SUCCESS ? "enabled" : index == TRACE_STATE ? "unavailable" : "failed";
  if (index != TRACE_SUCCESS) trace_gpu_error(state, 0);
}

void trace_gpu_stop(void *value)
{
  trace_collector *collector = value;
  if (!collector->gpu) return;
  trace_gpu_window(collector, 0);
  if (!strcmp(collector->gpu->status, "enabled")) trace_pti_stop(collector->gpu);
}

void trace_gpu_release(void *value)
{
  trace_collector *collector = value;
  trace_gpu_state *state = collector->gpu;
  if (!state) return;
  free(state->records);
  free(state->launches);
  free(state->buckets);
  pthread_mutex_destroy(&state->lock);
  free(state);
  collector->gpu = NULL;
}

const char *trace_gpu_status(void *value)
{
  trace_collector *collector = value;
  if (collector->gpu) return collector->gpu->status;
  if (!collector->config.gpu_backend) return "disabled";
  if (!collector->selected) return "excluded";
  return collector->gpu_init_error ? "failed" : "starting";
}

void trace_gpu_statistics(void *value, trace_statistics *statistics)
{
  trace_collector *collector = value;
  trace_gpu_state *state = collector->gpu;
  int index;
  if (!state) {
    statistics->gpu_errors = collector->gpu_init_error;
    return;
  }
  pthread_mutex_lock(&state->lock);
  statistics->gpu_records = (int64_t)state->count;
  statistics->gpu_event_bytes = state->records ? (int64_t)(state->capacity * sizeof(trace_gpu_record)) : 0;
  statistics->gpu_metadata_bytes = sizeof(*state) +
    (state->launches ? TRACE_GPU_PENDING_CAPACITY * sizeof(gpu_launch) : 0) +
    (state->buckets ? 2 * TRACE_GPU_PENDING_CAPACITY * sizeof(int) : 0);
  statistics->gpu_dropped_records = atomic_load(&state->dropped);
  statistics->gpu_errors = atomic_load(&state->errors);
  statistics->gpu_correlation_errors = atomic_load(&state->correlation_errors);
  statistics->gpu_buffer_limit_hits = atomic_load(&state->buffer_limit_hits);
  if (state->buckets && state->launches)
    for (index = 0; index < 2 * TRACE_GPU_PENDING_CAPACITY; ++index) {
      int slot;
      for (slot = state->buckets[index]; slot >= 0; slot = state->launches[slot].next)
        statistics->gpu_pending += state->launches[slot].selected;
    }
  pthread_mutex_unlock(&state->lock);
}

static void string(FILE *output, const char *text)
{
  const unsigned char *cursor = (const unsigned char *)text;
  fputc('"', output);
  for (; *cursor; ++cursor) {
    if (*cursor == '"' || *cursor == '\\') fputc('\\', output);
    if (*cursor < 32) fprintf(output, "\\u%04x", (unsigned)*cursor);
    else fputc(*cursor, output);
  }
  fputc('"', output);
}

void trace_gpu_manifest(void *value, void *file)
{
  trace_collector *collector = value;
  FILE *output = file;
  fputs(",\"gpu_collection\":{\"backend\":\"pti\",\"clock_mapping\":\"pti-host-timestamp-callback\","
        "\"device_clock_uncertainty_ns\":null,\"window_policy\":\"selected-launches\","
        "\"tracing_scope\":\"collector-lifetime\",\"pending_capacity\":65536,"
        "\"window_capacity\":8,\"status\":", output);
  string(output, trace_gpu_status(collector));
  trace_pti_manifest(output);
  fputc('}', output);
}

void trace_gpu_write(void *value, void *file)
{
  trace_collector *collector = value;
  trace_gpu_state *state = collector->gpu;
  FILE *output = file;
  size_t index;
  if (!state) return;
  for (index = 0; index < state->count; ++index) {
    trace_gpu_record *r = &state->records[index];
    trace_gpu_activity *a = &r->activity;
    trace_context *c = &r->launch;
    fprintf(output, "{\"kind\":\"gpu_activity\",\"backend\":\"pti\",\"activity\":\"%s\",\"name\":",
            a->kind == TRACE_GPU_KERNEL ? "kernel" : a->kind == TRACE_GPU_COPY ? "copy" : "fill");
    string(output, a->name);
    fprintf(output, ",\"name_truncated\":%s", a->name_truncated ? "true" : "false");
    fprintf(output, ",\"operation_id\":\"%" PRIu64 "\",\"correlation_id\":\"%" PRIu64 "\","
            "\"queue_id\":\"%" PRIu64 "\",\"os_thread_id\":%" PRIu64 ",\"bytes\":\"%" PRIu64 "\","
            "\"memory_type\":%d,\"timestamp_ns\":%" PRId64 ",\"end_ns\":%" PRId64 ",\"append_ns\":",
            a->operation_id, a->correlation_id, a->queue, a->os_thread_id, a->bytes, a->memory_type,
            a->start - collector->origin, a->end - collector->origin);
    if (a->append > 0) fprintf(output, "%" PRId64, a->append - collector->origin);
    else fputs("null", output);
    fprintf(output, ",\"queue_domain\":\"%s\"", a->queue_domain == 1 ? "backend-handle" :
            a->queue_domain == 2 ? "sycl" : "unknown");
    fputs(",\"device_uuid\":", output); string(output, a->device_uuid);
    fputs(",\"pci_address\":", output); string(output, a->pci_address);
    fputs(",\"peer_uuid\":", output); string(output, a->peer_uuid);
    fputs(",\"peer_pci_address\":", output); string(output, a->peer_pci_address);
    fprintf(output, ",\"correlated\":%s,\"parent_id\":%" PRId64 ",\"component_id\":%d,"
            "\"component_instance\":%d,\"communicator_id\":%d,\"phase\":%d,\"invocation\":%d,"
            "\"step\":%" PRId64 ",\"model_date\":%d,\"model_seconds\":%d,\"flags\":%d}\n",
            r->correlated ? "true" : "false", c->parent_id, c->component_id, c->component_instance,
            c->communicator_id, c->phase, c->invocation, c->step, c->model_date, c->model_seconds, c->flags);
  }
}
