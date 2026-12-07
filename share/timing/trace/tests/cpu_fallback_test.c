#include "trace.h"
#include "../trace_cpu.h"
#include <assert.h>
#include <string.h>

int main(void)
{
  trace_cpu_metadata cpu;
  int core, socket, numa;
  trace_cpu_observe(&cpu, 0);
  assert(!strcmp(trace_cpu_platform(), "unavailable"));
  assert(cpu.logical_cpu == -1 && cpu.core == -1 && cpu.socket == -1 && cpu.numa == -1);
  assert(cpu.affinity_status == TRACE_CPU_UNAVAILABLE && cpu.affinity_count == 0);
  assert(cpu.omp_thread == -1 && cpu.omp_team_size == -1 && cpu.omp_level == -1);
  assert(cpu.observation_start >= 0 && cpu.observation_end >= cpu.observation_start);
  trace_cpu_topology("/unavailable", 0, &core, &socket, &numa);
  assert(core == -1 && socket == -1 && numa == -1);
  return 0;
}
