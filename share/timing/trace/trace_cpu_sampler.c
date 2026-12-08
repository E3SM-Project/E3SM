#define _GNU_SOURCE
#include "trace_private.h"
#include <errno.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#if defined(__linux__) && !defined(E3SM_TRACE_CPU_PORTABLE_ONLY)
#include <dirent.h>
#include <sys/syscall.h>
#include <unistd.h>

static void scan_tasks(trace_collector *collector, int64_t sampler_tid)
{
  trace_cpu_sampler *cpu = &collector->cpu;
  int64_t window = atomic_load(&cpu->window);
  if (!(window & 1)) return;
  DIR *directory = opendir("/proc/self/task");
  if (!directory) { atomic_fetch_add(&cpu->errors, 1); return; }
  struct dirent *entry;
  int64_t scan = ++cpu->scans;
  while ((entry = readdir(directory))) {
    char *end;
    char path[128];
    trace_cpu_stat stat;
    trace_cpu_record record = {0};
    errno = 0;
    long tid = strtol(entry->d_name, &end, 10);
    if (errno || *end || tid < 1) continue;
    snprintf(path, sizeof(path), "/proc/self/task/%ld/stat", tid);
    if (trace_clock_now(&record.read_start) != TRACE_SUCCESS) { atomic_fetch_add(&cpu->errors, 1); continue; }
    int status = trace_cpu_read_stat(path, &stat);
    int read_error = errno;
    if (trace_clock_now(&record.read_end) != TRACE_SUCCESS) { atomic_fetch_add(&cpu->errors, 1); continue; }
    if (status != TRACE_SUCCESS) {
      if (status != TRACE_IO || (read_error != ENOENT && read_error != ESRCH)) atomic_fetch_add(&cpu->errors, 1);
      continue;
    }
    if (stat.os_id != tid || record.read_end < record.read_start || record.read_start < collector->origin) {
      atomic_fetch_add(&cpu->errors, 1);
      continue;
    }
    int index;
    for (index = 0; index < cpu->thread_count; ++index)
      if (cpu->threads[index].identity.os_id == stat.os_id &&
          cpu->threads[index].identity.start_ticks == stat.start_ticks) break;
    if (index == cpu->thread_count) {
      if (index == TRACE_CPU_THREAD_CAPACITY) { atomic_fetch_add(&cpu->thread_limit_hits, 1); continue; }
      cpu->threads[index].identity = stat;
      cpu->threads[index].sampler = tid == sampler_tid;
      ++cpu->thread_count;
    }
    cpu->threads[index].last_scan = scan;
    cpu->threads[index].exit_observed = 0;
    record.read_start -= collector->origin;
    record.read_end -= collector->origin;
    record.user_ticks = stat.user_ticks;
    record.system_ticks = stat.system_ticks;
    record.last_cpu = stat.last_cpu;
    record.window = window;
    record.scan = scan;
    record.sample_thread = index + 1;
    /* A scan straddling a selection transition cannot establish accounting
     * coverage. Retained endpoints never join across different window IDs. */
    if (atomic_load(&cpu->window) != window) continue;
    if (cpu->count < cpu->capacity) cpu->records[cpu->count++] = record;
    else atomic_fetch_add(&cpu->dropped_records, 1);
  }
  closedir(directory);
  for (int i = 0; i < cpu->thread_count; ++i)
    if (cpu->threads[i].last_scan != scan) cpu->threads[i].exit_observed = 1;
}

static void *sample_worker(void *argument)
{
  trace_collector *collector = argument;
  trace_cpu_sampler *cpu = &collector->cpu;
  trace_cpu_stat self;
  if (trace_cpu_read_stat("/proc/thread-self/stat", &self) != TRACE_SUCCESS) {
    atomic_fetch_add(&cpu->errors, 1);
    return NULL;
  }
  int64_t tid = self.os_id;
  for (;;) {
    pthread_mutex_lock(&cpu->lock);
    int stopped = cpu->stop;
    pthread_mutex_unlock(&cpu->lock);
    if (stopped) break;
    scan_tasks(collector, tid);
    struct timespec deadline;
    if (clock_gettime(CLOCK_MONOTONIC, &deadline)) { atomic_fetch_add(&cpu->errors, 1); break; }
    deadline.tv_sec += collector->config.cpu_sample_ms / 1000;
    deadline.tv_nsec += (long)(collector->config.cpu_sample_ms % 1000) * 1000000;
    if (deadline.tv_nsec >= 1000000000) { ++deadline.tv_sec; deadline.tv_nsec -= 1000000000; }
    pthread_mutex_lock(&cpu->lock);
    while (!cpu->stop) {
      int status = pthread_cond_timedwait(&cpu->wake, &cpu->lock, &deadline);
      if (status == ETIMEDOUT) break;
      if (status) { atomic_fetch_add(&cpu->errors, 1); cpu->stop = 1; }
    }
    stopped = cpu->stop;
    pthread_mutex_unlock(&cpu->lock);
    if (stopped) break;
  }
  return NULL;
}
#endif

void trace_cpu_window(trace_collector *collector, int active)
{
  if (!collector->config.cpu_sample_ms) return;
  int64_t previous = atomic_load(&collector->cpu.window);
  if ((previous & 1) != !!active)
    atomic_store(&collector->cpu.window, (previous & ~INT64_C(1)) + 2 + !!active);
}

void trace_cpu_start(trace_collector *collector)
{
  trace_cpu_sampler *cpu = &collector->cpu;
  cpu->status = "disabled";
  if (!collector->config.cpu_sample_ms) return;
  if (!collector->selected) { cpu->status = "excluded"; return; }
  cpu->status = "unavailable";
#if defined(__linux__) && !defined(E3SM_TRACE_CPU_PORTABLE_ONLY)
  trace_cpu_stat probe;
  cpu->tick_hz = sysconf(_SC_CLK_TCK);
  if (cpu->tick_hz <= 0 || trace_cpu_read_stat("/proc/thread-self/stat", &probe) != TRACE_SUCCESS) {
    atomic_fetch_add(&cpu->errors, 1);
    return;
  }
  cpu->status = "failed";
  cpu->capacity = (size_t)(collector->config.cpu_buffer_bytes / sizeof(trace_cpu_record));
  cpu->records = calloc(cpu->capacity, sizeof(trace_cpu_record));
  cpu->threads = calloc(TRACE_CPU_THREAD_CAPACITY, sizeof(trace_cpu_thread));
  if (!cpu->records || !cpu->threads) {
    free(cpu->records); free(cpu->threads);
    cpu->records = NULL; cpu->threads = NULL;
    atomic_fetch_add(&cpu->errors, 1); return;
  }
  collector->metadata_bytes += TRACE_CPU_THREAD_CAPACITY * sizeof(trace_cpu_thread);
  pthread_attr_t attributes;
  pthread_condattr_t condition_attributes;
  int lock_ready = 0, condition_ready = 0;
  if (pthread_attr_init(&attributes)) { atomic_fetch_add(&cpu->errors, 1); return; }
  if (pthread_condattr_init(&condition_attributes)) {
    pthread_attr_destroy(&attributes); atomic_fetch_add(&cpu->errors, 1); return;
  }
  int status = pthread_attr_setstacksize(&attributes, TRACE_CPU_STACK_BYTES);
  if (!status) status = pthread_condattr_setclock(&condition_attributes, CLOCK_MONOTONIC);
  if (!status) { status = pthread_mutex_init(&cpu->lock, NULL); lock_ready = !status; }
  if (!status) { status = pthread_cond_init(&cpu->wake, &condition_attributes); condition_ready = !status; }
  if (!status) status = pthread_create(&cpu->worker, &attributes, sample_worker, collector);
  pthread_condattr_destroy(&condition_attributes);
  pthread_attr_destroy(&attributes);
  if (status) {
    if (condition_ready) pthread_cond_destroy(&cpu->wake);
    if (lock_ready) pthread_mutex_destroy(&cpu->lock);
    atomic_fetch_add(&cpu->errors, 1);
    return;
  }
  cpu->started = 1;
  cpu->stack_bytes = TRACE_CPU_STACK_BYTES;
  cpu->status = "enabled";
  collector->metadata_bytes += TRACE_CPU_STACK_BYTES;
#else
  atomic_fetch_add(&cpu->errors, 1);
#endif
}

void trace_cpu_stop(trace_collector *collector)
{
  trace_cpu_sampler *cpu = &collector->cpu;
  if (!cpu->started) return;
  pthread_mutex_lock(&cpu->lock);
  cpu->stop = 1;
  pthread_cond_signal(&cpu->wake);
  pthread_mutex_unlock(&cpu->lock);
  pthread_join(cpu->worker, NULL);
  pthread_cond_destroy(&cpu->wake);
  pthread_mutex_destroy(&cpu->lock);
  cpu->started = 0;
}
