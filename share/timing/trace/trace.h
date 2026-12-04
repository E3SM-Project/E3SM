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
  TRACE_PHASE_INIT = 1,
  TRACE_PHASE_RUN = 2,
  TRACE_PHASE_FINAL = 3
};

typedef struct {
  int enabled;
  int capture_init;
  int capture_final;
  int max_threads;
  int64_t step_start;
  int64_t step_count;
  int64_t buffer_bytes;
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
int trace_set_step(int64_t step, int model_date, int model_seconds);
int trace_get_statistics(trace_statistics *statistics);
const char *trace_status_string(int status);

#ifdef __cplusplus
}
#endif

#endif
