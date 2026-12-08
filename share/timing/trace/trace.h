#ifndef E3SM_TRACE_H
#define E3SM_TRACE_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

enum {
  TRACE_SUCCESS = 0,
  TRACE_INVALID = -1,
  TRACE_STATE = -2,
  TRACE_MEMORY = -3,
  TRACE_IO = -4,
  TRACE_CLOCK = -5,
  TRACE_LIMIT = 1,
  TRACE_SCHEMA_VERSION = 1,
  TRACE_NAME_LENGTH = 256,
  TRACE_PATH_LENGTH = 1024,
  TRACE_FILTER_LENGTH = 512,
  TRACE_CONTEXT_DEPTH = 128,
  TRACE_NAME_CAPACITY = 4096,
  TRACE_METADATA_CAPACITY = 4096,
  TRACE_CONTEXT_UNKNOWN = 16,
  TRACE_CONTEXT_AMBIGUOUS = 32,
  TRACE_CONTEXT_INHERITED = 64,
  TRACE_CONTEXT_EXPLICIT = 128,
  TRACE_PHASE_INIT = 1,
  TRACE_PHASE_RUN = 2,
  TRACE_PHASE_FINAL = 3
};

enum { TRACE_CLOCK_EXCHANGES = 5 };

/* Absolute host-monotonic timestamps. Add reference_ns-local_ns to a local
 * timestamp to estimate its position on the reference clock. Uncertainty is
 * valid at this measurement; two endpoints do not imply linear clock drift. */
typedef struct {
  int64_t local_ns;
  int64_t reference_ns;
  int64_t uncertainty_ns;
  int64_t roundtrip_ns;
  int samples; /* Successful measurements; zero records calibration failure. */
} trace_clock_sample;

typedef struct {
  int enabled;
  int capture_init;
  int capture_final;
  int max_threads;
  int detail_limit; /* 0: driver spans only; -1: all GPTL; positive: nested levels */
  int clock_check_final; /* Optional final clock exchanges; disabled by default. */
  int cpu_sample_ms; /* Zero disables the Linux process-thread sampler. */
  int gpu_backend; /* 0: none; 1: Intel PTI. Reserved adapters remain unavailable. */
  int64_t step_start;
  int64_t step_count;
  int64_t buffer_bytes;
  int64_t cpu_buffer_bytes; /* Separate sample-record budget; allocated only on request. */
  int64_t gpu_buffer_bytes; /* Separate normalized GPU activity budget. */
  char output_dir[TRACE_PATH_LENGTH];
  char components[TRACE_FILTER_LENGTH];
  char ranks[TRACE_FILTER_LENGTH];
  char nodes[TRACE_FILTER_LENGTH];
} trace_config;

typedef struct {
  int world_rank;
  int driver_rank;
  int driver_instance;
  char run_id[TRACE_NAME_LENGTH];
} trace_process;

typedef struct {
  int64_t generation;
  int64_t parent_id;
  int64_t step;
  int component_id;
  int component_instance;
  int communicator_id;
  int phase;
  int invocation;
  int model_date;
  int model_seconds;
  int flags;
} trace_context;

typedef struct {
  int64_t records;
  int64_t dropped_records;
  int64_t context_errors;
  int64_t incomplete_spans;
  int64_t thread_limit_hits;
  int64_t name_limit_hits;
  int64_t clock_errors;
  int64_t event_bytes;
  int64_t metadata_bytes;
  int64_t metadata_limit_hits;
  int64_t aggregate_timers; /* Observed aggregate submissions without intervals */
  int64_t cpu_dropped_records;
  int64_t cpu_errors;
  int64_t cpu_thread_limit_hits;
  int64_t cpu_event_bytes;
  int64_t gpu_records, gpu_dropped_records, gpu_errors, gpu_correlation_errors;
  int64_t gpu_pending, gpu_buffer_limit_hits, gpu_event_bytes, gpu_metadata_bytes;
} trace_statistics;

void trace_config_default(trace_config *config);
int trace_validate_config(const trace_config *config);
int trace_initialize(const trace_config *config, const trace_process *process);
int trace_finalize(void);
int trace_is_enabled(void);
int trace_register_name(const char *name, int length, int *name_id);
/* Register immutable metadata at quiescent driver startup. Names are interned
 * first. local_rank=-1 records a nonmember; size=0 records an empty group.
 * Repeated identical registration succeeds; conflicting identity is invalid. */
int trace_register_component(int component_id, int implementation_id,
                             int instance, int communicator_id);
int trace_register_communicator(int communicator_id, int local_rank,
                                int size, int nthreads);
int trace_span_begin(int name_id, int component_id, int component_instance,
                     int communicator_id, int phase, int invocation,
                     int64_t *span_id);
int trace_span_end(int64_t span_id);
/* Callback scopes publish component context for other threads. End them with
 * trace_span_end on their originating thread, just like ordinary spans. */
int trace_callback_begin(int name_id, int component_id, int component_instance,
                         int communicator_id, int phase, int invocation,
                         int64_t *span_id);
/* Snapshot local nesting first, otherwise exactly one active callback.
 * No active callback or multiple callbacks produces an explicitly unknown
 * context. Snapshots are process-local and invalid after reinitialization. */
int trace_context_snapshot(trace_context *context);
/* NULL context selects automatic inheritance. A supplied snapshot preserves
 * launch identity even after callback completion. Neither API creates workers. */
int trace_span_begin_context(int name_id, const trace_context *context, int64_t *span_id);
int trace_set_step(int64_t step, int model_date, int model_seconds);
int trace_set_phase(int phase);
int trace_get_statistics(trace_statistics *statistics);
/* Clock reads and sample arithmetic are independent of collector lifecycle.
 * resolution_ns passed to estimate includes both clocks' resolutions. */
int trace_clock_now(int64_t *timestamp);
int trace_clock_resolution(int64_t *resolution);
int trace_clock_estimate(int64_t reference_send_ns, int64_t local_ns,
                         int64_t reference_receive_ns, int64_t resolution_ns,
                         trace_clock_sample *sample);
/* Quiescent control operation. phase is INIT or FINAL. Zero successful
 * samples marks capture incomplete, without interrupting model execution. */
int trace_set_clock_calibration(int phase, int reference_world_rank, int driver_size,
                                const trace_clock_sample *sample);
const char *trace_status_string(int status);

#ifdef __cplusplus
}
#endif

#endif
