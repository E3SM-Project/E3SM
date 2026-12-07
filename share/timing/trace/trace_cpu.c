#define _GNU_SOURCE
#include "trace_cpu.h"
#include "trace.h"

#include <limits.h>
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#if defined(__linux__) && !defined(E3SM_TRACE_CPU_PORTABLE_ONLY)
#include <dirent.h>
#include <sched.h>
#endif
#ifdef _OPENMP
#include <omp.h>
#endif

const char *trace_cpu_platform(void)
{
#if defined(__linux__) && !defined(E3SM_TRACE_CPU_PORTABLE_ONLY)
  return "linux";
#else
  return "unavailable";
#endif
}

#if defined(__linux__) && !defined(E3SM_TRACE_CPU_PORTABLE_ONLY)
static int read_id(const char *path)
{
  FILE *file = fopen(path, "r");
  char buffer[64];
  char *end;
  long value;
  if (!file) return -1;
  if (!fgets(buffer, sizeof(buffer), file)) {
    fclose(file);
    return -1;
  }
  int complete = strchr(buffer, '\n') != NULL || feof(file);
  fclose(file);
  errno = 0;
  value = strtol(buffer, &end, 10);
  if (end == buffer || errno || !complete || value < 0 || value > INT_MAX) return -1;
  while (*end == ' ' || *end == '\t' || *end == '\r' || *end == '\n') ++end;
  return *end ? -1 : (int)value;
}
#endif

void trace_cpu_topology(const char *cpu_root, int cpu, int *core, int *socket, int *numa)
{
  *core = *socket = *numa = -1;
#if defined(__linux__) && !defined(E3SM_TRACE_CPU_PORTABLE_ONLY)
  char path[TRACE_PATH_LENGTH];
  int length;
  DIR *directory;
  struct dirent *entry;
  if (cpu < 0) return;
  length = snprintf(path, sizeof(path), "%s/cpu%d/topology/core_id", cpu_root, cpu);
  if (length < 0 || (size_t)length >= sizeof(path)) return;
  *core = read_id(path);
  length = snprintf(path, sizeof(path), "%s/cpu%d/topology/physical_package_id", cpu_root, cpu);
  if (length < 0 || (size_t)length >= sizeof(path)) return;
  *socket = read_id(path);
  length = snprintf(path, sizeof(path), "%s/cpu%d", cpu_root, cpu);
  if (length < 0 || (size_t)length >= sizeof(path)) return;
  directory = opendir(path);
  if (!directory) return;
  while ((entry = readdir(directory))) {
    char *end;
    long node;
    if (strncmp(entry->d_name, "node", 4) || entry->d_name[4] < '0' || entry->d_name[4] > '9') continue;
    errno = 0;
    node = strtol(entry->d_name + 4, &end, 10);
    if (errno || *end || node < 0 || node > INT_MAX) continue;
    /* Multiple conflicting entries cannot establish one NUMA identity. */
    if (*numa >= 0 && *numa != node) {
      *numa = -1;
      break;
    }
    *numa = (int)node;
  }
  closedir(directory);
#else
  (void)cpu_root;
  (void)cpu;
#endif
}

void trace_cpu_observe(trace_cpu_metadata *metadata, int64_t origin)
{
  int64_t now;
  memset(metadata, 0, sizeof(*metadata));
  metadata->observation_start = metadata->observation_end = -1;
  metadata->logical_cpu = metadata->core = metadata->socket = metadata->numa = -1;
  metadata->omp_thread = metadata->omp_team_size = metadata->omp_level = -1;
  if (trace_clock_now(&now) == TRACE_SUCCESS && now >= origin)
    metadata->observation_start = now - origin;
#ifdef _OPENMP
  metadata->omp_thread = omp_get_thread_num();
  metadata->omp_team_size = omp_get_num_threads();
  metadata->omp_level = omp_get_level();
#endif
#if defined(__linux__) && !defined(E3SM_TRACE_CPU_PORTABLE_ONLY)
  /* Eight native masks support CPU IDs beyond CPU_SETSIZE without allocation.
   * EINVAL (including a larger kernel mask) leaves affinity unavailable. */
  cpu_set_t mask[8];
  CPU_ZERO_S(sizeof(mask), mask);
  metadata->logical_cpu = sched_getcpu();
  if (sched_getaffinity(0, sizeof(mask), mask) == 0) {
    metadata->affinity_status = TRACE_CPU_AVAILABLE;
    for (size_t cpu = 0; cpu < sizeof(mask) * CHAR_BIT; ++cpu) {
      if (!CPU_ISSET_S(cpu, sizeof(mask), mask)) continue;
      if (metadata->affinity_count < TRACE_CPU_AFFINITY_CAPACITY)
        metadata->affinity[metadata->affinity_count] = (int)cpu;
      else
        metadata->affinity_status = TRACE_CPU_TRUNCATED;
      ++metadata->affinity_count;
    }
  }
  trace_cpu_topology("/sys/devices/system/cpu", metadata->logical_cpu,
                     &metadata->core, &metadata->socket, &metadata->numa);
#endif
  if (trace_clock_now(&now) == TRACE_SUCCESS && now >= origin)
    metadata->observation_end = now - origin;
}
