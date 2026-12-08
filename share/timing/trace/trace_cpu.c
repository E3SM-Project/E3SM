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
#include <fcntl.h>
#include <unistd.h>
#endif
#ifdef _OPENMP
#include <omp.h>
#endif

int trace_cpu_parse_stat(const char *text, trace_cpu_stat *stat)
{
  char *end;
  const char *cursor;
  const char *close = strrchr(text, ')');
  memset(stat, 0, sizeof(*stat));
  stat->last_cpu = -1;
  errno = 0;
  long long tid = strtoll(text, &end, 10);
  if (errno || tid < 1 || end == text || *end != ' ' || end[1] != '(' || !close || close <= end + 1)
    return TRACE_INVALID;
  stat->os_id = tid;
  cursor = close + 1;
  /* comm may contain spaces, parentheses, or newlines. Fields after its last
   * closing parenthesis have no such ambiguity. Never parse comm as tokens. */
  for (int field = 3; field <= 39; ++field) {
    while (*cursor == ' ') ++cursor;
    if (!*cursor || *cursor == '\n') return TRACE_INVALID;
    const char *next = strchr(cursor, ' ');
    if (!next) next = cursor + strlen(cursor);
    if (field == 14 || field == 15 || field == 22 || field == 39) {
      errno = 0;
      long long value = strtoll(cursor, &end, 10);
      if (errno || end == cursor || (end != next && !(*end == '\n' && end + 1 == next)) || value < 0)
        return TRACE_INVALID;
      if (field == 14) stat->user_ticks = value;
      if (field == 15) stat->system_ticks = value;
      if (field == 22) stat->start_ticks = value;
      if (field == 39) {
        if (value > INT_MAX) return TRACE_INVALID;
        stat->last_cpu = (int)value;
      }
    }
    cursor = next;
  }
  return TRACE_SUCCESS;
}

int trace_cpu_read_stat(const char *path, trace_cpu_stat *stat)
{
#if defined(__linux__) && !defined(E3SM_TRACE_CPU_PORTABLE_ONLY)
  char text[4096];
  size_t used = 0;
  int file = open(path, O_RDONLY | O_CLOEXEC);
  if (file < 0) return TRACE_IO;
  while (used < sizeof(text) - 1) {
    ssize_t count = read(file, text + used, sizeof(text) - 1 - used);
    if (count < 0 && errno == EINTR) continue;
    if (count < 0) { close(file); return TRACE_IO; }
    if (!count) break;
    used += (size_t)count;
  }
  close(file);
  if (used == sizeof(text) - 1) return TRACE_LIMIT;
  text[used] = '\0';
  return trace_cpu_parse_stat(text, stat);
#else
  (void)path;
  (void)stat;
  return TRACE_STATE;
#endif
}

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
