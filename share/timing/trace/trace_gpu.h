#ifndef E3SM_TRACE_GPU_H
#define E3SM_TRACE_GPU_H

#include "trace.h"
#include <stddef.h>
#include <stdint.h>

/* Private, vendor-neutral activity interface. Timestamps are absolute host
 * monotonic nanoseconds after the vendor's device-to-host conversion. */
enum { TRACE_GPU_KERNEL = 1, TRACE_GPU_COPY = 2, TRACE_GPU_FILL = 3 };
enum { TRACE_GPU_PENDING_CAPACITY = 65536, TRACE_GPU_WINDOW_CAPACITY = 8 };

typedef struct {
  uint64_t operation_id, correlation_id, queue;
  int queue_domain; /* 0: unavailable; 1: backend handle; 2: SYCL queue ID. */
  int kind;
  int64_t append, start, end;
  uint64_t bytes;
  int memory_type;
  char name[TRACE_NAME_LENGTH];
  int name_truncated;
  char device_uuid[33], pci_address[17];
  char peer_uuid[33], peer_pci_address[17];
  uint64_t os_thread_id;
} trace_gpu_activity;

typedef struct {
  trace_gpu_activity activity;
  trace_context launch;
  int correlated;
} trace_gpu_record;

typedef struct trace_gpu_state trace_gpu_state;

/* These functions operate only on an explicitly requested backend. No vendor
 * APIs, workers, or GPU storage are used by the disabled path. */
void trace_gpu_start(void *collector);
void trace_gpu_stop(void *collector);
void trace_gpu_release(void *collector);
void trace_gpu_window(void *collector, int active);
void trace_gpu_statistics(void *collector, trace_statistics *statistics);
const char *trace_gpu_status(void *collector);
void trace_gpu_write(void *collector, void *output);
void trace_gpu_manifest(void *collector, void *output);

void trace_gpu_launch(trace_gpu_state *state, uint64_t operation, int kind,
                      uint64_t correlation, const trace_context *context);
void trace_gpu_complete(trace_gpu_state *state, const trace_gpu_activity *activity);
void trace_gpu_error(trace_gpu_state *state, int buffer_limit);

int trace_gpu_context_selected(const trace_context *context);
int trace_pti_start(trace_gpu_state *state);
int trace_pti_available(void);
void trace_pti_stop(trace_gpu_state *state);
void trace_pti_manifest(void *output);

#endif
