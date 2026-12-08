#define _GNU_SOURCE
#include "trace.h"
#include "../trace_private.h"
#include <pthread.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#ifdef __linux__
#include <sys/syscall.h>
#include <unistd.h>
#endif

#define REQUIRE(expression) do { if (!(expression)) { \
  fprintf(stderr, "Failed at line %d: %s\n", __LINE__, #expression); exit(1); } } while (0)

static int region;
static atomic_int ready;
static atomic_int release;

static void pause_ms(int ms)
{
  struct timespec delay = {ms / 1000, (ms % 1000) * 1000000L};
  while (nanosleep(&delay, &delay)) {}
}

static int64_t thread_time(void)
{
  struct timespec now;
  REQUIRE(clock_gettime(CLOCK_THREAD_CPUTIME_ID, &now) == 0);
  return (int64_t)now.tv_sec * 1000000000 + now.tv_nsec;
}

static void *worker(void *argument)
{
  int type = *(int *)argument;
  int64_t span = 0;
  long tid = 0;
#ifdef __linux__
  tid = syscall(SYS_gettid);
#endif
  trace_cpu_stat identity;
  if (trace_cpu_read_stat("/proc/thread-self/stat", &identity) == TRACE_SUCCESS) tid = identity.os_id;
  printf("THREAD %d %ld\n", type, tid);
  atomic_fetch_add(&ready, 1);
  while (!atomic_load(&release)) pause_ms(1);
  if (type == 2) REQUIRE(trace_span_begin_context(region, NULL, &span) == TRACE_SUCCESS);
  pause_ms(80); /* Ensure a retained baseline before busy work. */
  if (type) {
    int64_t start = thread_time();
    volatile double sum = 1;
    while (thread_time() - start < (type == 1 ? 200000000 : 100000000))
      for (int i = 0; i < 10000; ++i) sum = sum * 0.999999 + 0.000001;
  }
  pause_ms(300);
  if (span) REQUIRE(trace_span_end(span) == TRACE_SUCCESS);
  return NULL;
}

int main(int argc, char **argv)
{
  REQUIRE(argc == 3);
  trace_config config;
  trace_process process = {0};
  trace_clock_sample calibration = {0};
  trace_statistics stats;
  int component;
  int64_t root;
  trace_config_default(&config);
  config.enabled = 1;
  config.cpu_sample_ms = 20;
  config.max_threads = 4;
  config.buffer_bytes = 1024 * 1024;
  REQUIRE(strlen(argv[2]) < sizeof(config.output_dir));
  strcpy(config.output_dir, argv[2]);
  strcpy(process.run_id, "cpu_sample");
  process.driver_instance = 1;
  if (!strcmp(argv[1], "disabled")) config.cpu_sample_ms = 0;
  if (!strcmp(argv[1], "trace_disabled")) config.enabled = 0;
  if (!strcmp(argv[1], "excluded")) strcpy(config.ranks, "1");
  if (!strcmp(argv[1], "overflow")) config.cpu_buffer_bytes = sizeof(trace_cpu_record);
  if (!strcmp(argv[1], "windows")) {
    config.capture_init = config.capture_final = 1;
    config.step_count = 0;
  }
  REQUIRE(trace_initialize(&config, &process) == TRACE_SUCCESS);
  if (!strcmp(argv[1], "trace_disabled")) { REQUIRE(trace_finalize() == TRACE_SUCCESS); return 0; }
  REQUIRE(trace_clock_now(&calibration.local_ns) == TRACE_SUCCESS);
  calibration.reference_ns = calibration.local_ns;
  calibration.samples = 1;
  REQUIRE(trace_set_clock_calibration(TRACE_PHASE_INIT, 0, 1, &calibration) == TRACE_SUCCESS);
  REQUIRE(trace_register_name("sample-work", 11, &region) == TRACE_SUCCESS);
  REQUIRE(trace_register_name("atm", 3, &component) == TRACE_SUCCESS);
  REQUIRE(trace_register_component(component, component, 1, 1) == TRACE_SUCCESS);
  REQUIRE(trace_register_communicator(1, 0, 1, 1) == TRACE_SUCCESS);
  if (strcmp(argv[1], "windows")) REQUIRE(trace_set_step(1, 20000101, 0) == TRACE_SUCCESS);
  REQUIRE(trace_callback_begin(region, component, 1, 1,
                              !strcmp(argv[1], "windows") ? TRACE_PHASE_INIT : TRACE_PHASE_RUN, 1, &root) == TRACE_SUCCESS);
  pthread_t threads[3];
  int types[3] = {0, 1, 2};
  for (int i = 0; i < 3; ++i) REQUIRE(pthread_create(&threads[i], NULL, worker, &types[i]) == 0);
  while (atomic_load(&ready) != 3) pause_ms(1);
  atomic_store(&release, 1);
  if (!strcmp(argv[1], "windows")) {
    pause_ms(180);
    REQUIRE(trace_set_phase(TRACE_PHASE_RUN) == TRACE_SUCCESS);
    pause_ms(180);
    REQUIRE(trace_set_phase(TRACE_PHASE_FINAL) == TRACE_SUCCESS);
  }
  for (int i = 0; i < 3; ++i) REQUIRE(pthread_join(threads[i], NULL) == 0);
  pause_ms(80); /* Observe exited workers without fabricating their exit time. */
  REQUIRE(trace_span_end(root) == TRACE_SUCCESS);
  if (strcmp(argv[1], "windows")) REQUIRE(trace_set_step(6, 20000101, 1800) == TRACE_SUCCESS);
  REQUIRE(trace_finalize() == TRACE_SUCCESS);
  REQUIRE(trace_finalize() == TRACE_SUCCESS);
  REQUIRE(trace_get_statistics(&stats) == TRACE_SUCCESS);
  REQUIRE(stats.event_bytes <= config.buffer_bytes && stats.cpu_event_bytes <= config.cpu_buffer_bytes);
  return 0;
}
