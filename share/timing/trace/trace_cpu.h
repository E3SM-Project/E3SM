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

const char *trace_cpu_platform(void);
void trace_cpu_observe(trace_cpu_metadata *metadata, int64_t origin);
/* Private helper also used with filesystem fixtures; no runtime path override. */
void trace_cpu_topology(const char *cpu_root, int cpu, int *core, int *socket, int *numa);

#endif
