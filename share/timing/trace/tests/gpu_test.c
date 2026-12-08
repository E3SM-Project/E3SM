#define _POSIX_C_SOURCE 200809L
#include "trace_gpu.h"
#include <assert.h>
#include <inttypes.h>
#include <pthread.h>
#include <stdio.h>
#include <string.h>
#ifdef E3SM_GPU_TEST_PROVIDER
#include <dlfcn.h>
#endif

static void (*launch_gpu)(uint64_t, int, uint32_t);
static void (*deliver_gpu)(uint64_t, int, uint32_t);
static void *worker(void *unused)
{ (void)unused; launch_gpu(1, 1, 5); return NULL; }

int main(int argc, char **argv)
{
  trace_config config;
  trace_process process = {0, 0, 1, "gpu_test"};
  trace_clock_sample clock;
  trace_statistics statistics;
  int component, name;
  int64_t span, now;
  const char *mode;
  assert(argc >= 3);
  mode = argv[2];
  trace_config_default(&config);
  config.enabled = 1;
  config.gpu_backend = strcmp(mode, "disabled") != 0;
  config.step_count = 1;
  config.max_threads = 2;
  snprintf(config.output_dir, sizeof(config.output_dir), "%s", argv[1]);
  if (!strcmp(mode, "excluded")) strcpy(config.ranks, "2");
  if (!strcmp(mode, "overflow")) config.gpu_buffer_bytes = sizeof(trace_gpu_record);
  assert(trace_initialize(&config, &process) == TRACE_SUCCESS);
  assert(trace_clock_now(&now) == TRACE_SUCCESS);
  clock = (trace_clock_sample){now, now, 0, 0, 1};
  assert(trace_set_clock_calibration(TRACE_PHASE_INIT, 0, 1, &clock) == TRACE_SUCCESS);
  assert(trace_register_name("atm", 3, &component) == TRACE_SUCCESS);
  assert(trace_register_name("atm.run", 7, &name) == TRACE_SUCCESS);
  assert(trace_set_step(1, 20000101, 3600) == TRACE_SUCCESS);
  assert(trace_callback_begin(name, component, 1, 1, TRACE_PHASE_RUN, 1, &span) == TRACE_SUCCESS);
#ifdef E3SM_GPU_TEST_PROVIDER
  {
    void *library = dlopen(argv[3], RTLD_NOW | RTLD_LOCAL);
    void *symbol;
    void (*exhaust)(void);
    int (*calls)(void);
    int index;
    assert(library);
    symbol = dlsym(library, "e3sm_pti_test_launch"); memcpy(&launch_gpu, &symbol, sizeof(symbol));
    symbol = dlsym(library, "e3sm_pti_test_deliver"); memcpy(&deliver_gpu, &symbol, sizeof(symbol));
    symbol = dlsym(library, "e3sm_pti_test_exhaust_buffers"); memcpy(&exhaust, &symbol, sizeof(symbol));
    symbol = dlsym(library, "e3sm_pti_test_calls"); memcpy(&calls, &symbol, sizeof(symbol));
    assert(launch_gpu && deliver_gpu && exhaust && calls);
    if (!strcmp(mode, "disabled") || !strcmp(mode, "excluded")) assert(calls() == 0);
    else if (!strcmp(mode, "worker")) {
      pthread_t thread;
      assert(pthread_create(&thread, NULL, worker, NULL) == 0);
      assert(pthread_join(thread, NULL) == 0);
    } else if (!strcmp(mode, "pending_limit")) {
      for (index = 0; index <= TRACE_GPU_PENDING_CAPACITY; ++index) launch_gpu((uint64_t)index + 1, 1, 5);
    } else if (!strcmp(mode, "buffers")) exhaust();
    else if (!strcmp(mode, "unknown")) deliver_gpu(1, 1, 5);
    else if (!strcmp(mode, "normal") || !strcmp(mode, "overflow") || !strcmp(mode, "pending") ||
             !strcmp(mode, "duplicate") || !strcmp(mode, "mismatch")) {
      launch_gpu(1, 1, 5);
      if (!strcmp(mode, "overflow")) launch_gpu(2, 1, 6);
      if (!strcmp(mode, "duplicate")) launch_gpu(1, 1, 5);
    }
    else if (!strcmp(mode, "transfers")) {
      for (index = 2; index <= 4; ++index) launch_gpu((uint64_t)index, index, (uint32_t)index);
    }
  }
#else
  (void)worker; (void)deliver_gpu;
#endif
  assert(trace_span_end(span) == TRACE_SUCCESS);
  assert(trace_set_step(2, 20000101, 7200) == TRACE_SUCCESS);
#ifdef E3SM_GPU_TEST_PROVIDER
  if (!strcmp(mode, "normal") || !strcmp(mode, "worker") || !strcmp(mode, "overflow")) deliver_gpu(1, 1, 5);
  if (!strcmp(mode, "duplicate")) deliver_gpu(1, 1, 5);
  if (!strcmp(mode, "mismatch")) deliver_gpu(1, 1, 6);
  if (!strcmp(mode, "malformed")) deliver_gpu(1, 5, 5);
  if (!strcmp(mode, "outside")) { launch_gpu(1, 1, 5); deliver_gpu(1, 1, 5); }
  if (!strcmp(mode, "overflow")) {
    deliver_gpu(2, 1, 6);
  }
  if (!strcmp(mode, "transfers")) {
    int index;
    for (index = 2; index <= 4; ++index) deliver_gpu((uint64_t)index, index, (uint32_t)index);
  }
#endif
  assert(trace_finalize() == TRACE_SUCCESS);
  assert(trace_get_statistics(&statistics) == TRACE_SUCCESS);
  printf("gpu_records=%" PRId64 " gpu_errors=%" PRId64 " gpu_pending=%" PRId64 "\n",
         statistics.gpu_records, statistics.gpu_errors, statistics.gpu_pending);
  return 0;
}
