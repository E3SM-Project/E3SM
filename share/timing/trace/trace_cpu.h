#ifndef E3SM_TRACE_CPU_H
#define E3SM_TRACE_CPU_H

#include <stdint.h>

/* Registration snapshots are bounded independently of event storage. A large
 * affinity mask is reported as truncated, never as the complete permission set. */
enum { TRACE_CPU_AFFINITY_CAPACITY = 1024,
       TRACE_CPU_UNAVAILABLE = 0, TRACE_CPU_AVAILABLE = 1, TRACE_CPU_TRUNCATED = 2 };

typedef struct {
  int64_t observation_start;
  int64_t observation_end;
  int logical_cpu;
  int core;
  int socket;
  int numa;
  int affinity_status;
  int affinity_count;
  int affinity[TRACE_CPU_AFFINITY_CAPACITY];
  int omp_thread;
  int omp_team_size;
  int omp_level;
} trace_cpu_metadata;

/* Linux task identity includes start_ticks so an OS TID reused after exit does
 * not join unrelated accounting lifetimes. CPU time remains in kernel ticks. */
typedef struct {
  int64_t os_id;
  int64_t start_ticks;
  int64_t user_ticks;
  int64_t system_ticks;
  int last_cpu;
} trace_cpu_stat;

int trace_cpu_parse_stat(const char *text, trace_cpu_stat *stat);
int trace_cpu_read_stat(const char *path, trace_cpu_stat *stat);

const char *trace_cpu_platform(void);
void trace_cpu_observe(trace_cpu_metadata *metadata, int64_t origin);
/* Private helper also used with filesystem fixtures; no runtime path override. */
void trace_cpu_topology(const char *cpu_root, int cpu, int *core, int *socket, int *numa);

#endif
