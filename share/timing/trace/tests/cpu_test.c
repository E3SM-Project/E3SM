#define _GNU_SOURCE
#include "trace.h"
#include "../trace_cpu.h"

#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#if defined(__linux__)
#include <sched.h>
#endif
#ifdef _OPENMP
#include <omp.h>
#endif

#define REQUIRE(expression) do { if (!(expression)) { \
  fprintf(stderr, "Failed at line %d: %s\n", __LINE__, #expression); exit(1); } } while (0)

static int region;

static void *worker(void *argument)
{
  int cpu = *(int *)argument;
  int64_t span;
#ifdef __linux__
  if (cpu >= 0) {
    cpu_set_t mask[8];
    CPU_ZERO_S(sizeof(mask), mask);
    CPU_SET_S(cpu, sizeof(mask), mask);
    REQUIRE(sched_setaffinity(0, sizeof(mask), mask) == 0);
  }
#else
  (void)cpu;
#endif
  REQUIRE(trace_span_begin_context(region, NULL, &span) == TRACE_SUCCESS);
  REQUIRE(trace_span_end(span) == TRACE_SUCCESS);
  return NULL;
}

int main(int argc, char **argv)
{
  REQUIRE(argc == 3);
  if (!strcmp(argv[1], "stat")) {
    trace_cpu_stat stat;
    int status = trace_cpu_read_stat(argv[2], &stat);
    printf("%d", status);
    if (status == TRACE_SUCCESS)
      printf(" %lld %lld %lld %lld %d", (long long)stat.os_id, (long long)stat.start_ticks,
             (long long)stat.user_ticks, (long long)stat.system_ticks, stat.last_cpu);
    printf("\n");
    return 0;
  }
  if (!strcmp(argv[1], "topology")) {
    int core, socket, numa;
    trace_cpu_topology(argv[2], 7, &core, &socket, &numa);
    printf("%d %d %d\n", core, socket, numa);
    return 0;
  }
  trace_config config;
  trace_process process = {0};
  trace_clock_sample calibration = {0};
  trace_cpu_metadata before;
  int64_t root;
  int cpu = -1;
  int alternate = -1;
  int component;
  trace_config_default(&config);
  config.enabled = 1;
  config.max_threads = 8;
  config.buffer_bytes = 1024 * 1024;
  REQUIRE(strlen(argv[2]) < sizeof(config.output_dir));
  strcpy(config.output_dir, argv[2]);
  strcpy(process.run_id, "cpu");
  process.driver_instance = 1;
  REQUIRE(trace_initialize(&config, &process) == TRACE_SUCCESS);
  REQUIRE(trace_clock_now(&calibration.local_ns) == TRACE_SUCCESS);
  calibration.reference_ns = calibration.local_ns;
  calibration.samples = 1;
  REQUIRE(trace_set_clock_calibration(TRACE_PHASE_INIT, 0, 1, &calibration) == TRACE_SUCCESS);
  REQUIRE(trace_register_name("cpu-work", 8, &region) == TRACE_SUCCESS);
  REQUIRE(trace_register_name("atm", 3, &component) == TRACE_SUCCESS);
  REQUIRE(trace_register_component(component, component, 1, 1) == TRACE_SUCCESS);
  REQUIRE(trace_register_communicator(1, 0, 1, 2) == TRACE_SUCCESS);
  REQUIRE(trace_set_step(1, 20000101, 0) == TRACE_SUCCESS);
  REQUIRE(trace_callback_begin(region, component, 1, 1, TRACE_PHASE_RUN, 1, &root) == TRACE_SUCCESS);
  trace_cpu_observe(&before, 0);
  if (before.affinity_count) {
    cpu = before.affinity[0];
    int last = before.affinity_count < TRACE_CPU_AFFINITY_CAPACITY ?
               before.affinity_count - 1 : TRACE_CPU_AFFINITY_CAPACITY - 1;
    alternate = before.affinity[last];
  }
  /* Sequential lifetimes can reuse pthread IDs; collector IDs must remain distinct.
   * Only workers change affinity, leaving the launching thread's mask intact. */
  for (int i = 0; i < 3; ++i) {
    pthread_t thread;
    int target = i == 1 ? alternate : cpu;
    REQUIRE(pthread_create(&thread, NULL, worker, &target) == 0);
    REQUIRE(pthread_join(thread, NULL) == 0);
  }
#ifdef _OPENMP
  omp_set_dynamic(0);
#pragma omp parallel num_threads(2)
  {
    int64_t span;
    REQUIRE(trace_span_begin_context(region, NULL, &span) == TRACE_SUCCESS);
    REQUIRE(trace_span_end(span) == TRACE_SUCCESS);
  }
#endif
  REQUIRE(trace_span_end(root) == TRACE_SUCCESS);
  REQUIRE(trace_finalize() == TRACE_SUCCESS);
  return 0;
}
