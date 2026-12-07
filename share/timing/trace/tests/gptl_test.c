#include "trace.h"
#include "gptl.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

extern int GPTLstart_instr(void *);
extern int GPTLstop_instr(void *);
#define CHECK(call) do { if ((call) != 0) { fprintf(stderr, "failed: %s\n", #call); return 2; } } while (0)

static int observer_calls;
static void observer(GPTLobserver_event event, const void *timer, const char *name, int thread, void *data)
{
  (void)timer; (void)name; (void)thread; (void)data;
  ++observer_calls;
  if (event == GPTL_OBSERVER_BEGIN) {
    /* Deliberately violate the callback contract to exercise recursion guard. */
    GPTLstart("observer_internal");
    GPTLstop("observer_internal");
  }
}

static int basic(void)
{
  void *handle = NULL;
  int count, on, regions;
  double wall, user, system;
  CHECK(GPTLprefix_set("atm/"));
  CHECK(GPTLstart("parent"));
  CHECK(GPTLstart("parent"));
  CHECK(GPTLstartf("child trailing", 5));
  CHECK(GPTLstopf("child ignored", 5));
  CHECK(GPTLstart_handle("prefixed_handle", &handle));
  if (handle != NULL) return 2;
  CHECK(GPTLstop_handle("prefixed_handle", &handle));
  CHECK(GPTLstartf_handle("fortran_handle ignored", 14, &handle));
  CHECK(GPTLstopf_handle("fortran_handle ignored", 14, &handle));
  CHECK(GPTLstart_instr((void *)0x1234));
  CHECK(GPTLstop_instr((void *)0x1234));
  CHECK(GPTLstop("parent"));
  CHECK(GPTLstop("parent"));
  CHECK(GPTLstartstop_vals("aggregate", 2.0, 3));
  CHECK(GPTLstartstop_vals("aggregate", 1.25, 1));
  CHECK(GPTLstartstop_valsf("aggregate_f trailing", 11, 4.5, 2));
  CHECK(GPTLquery("aggregate", 0, &count, &on, &wall, &user, &system, NULL, 0));
  printf("AGGREGATE %d %d %.2f\n", count, on, wall);
  CHECK(GPTLquery("parent", 0, &count, &on, &wall, &user, &system, NULL, 0));
  printf("PARENT %d %d\n", count, on);
  CHECK(GPTLprefix_set("new/"));
  CHECK(GPTLstart("child"));
  CHECK(GPTLstop("child"));
  CHECK(GPTLprefix_unset());
  handle = NULL;
  for (int i = 0; i < 2; ++i) {
    CHECK(GPTLstart_handle("cached", &handle));
    CHECK(GPTLstop_handle("cached", &handle));
  }
  handle = NULL;
  CHECK(GPTLstartf_handle("cached_f ignored", 8, &handle));
  CHECK(GPTLstopf_handle("cached_f ignored", 8, &handle));
  CHECK(GPTLdisable());
  CHECK(GPTLstart("disabled"));
  CHECK(GPTLstop("disabled"));
  CHECK(GPTLenable());
  CHECK(GPTLget_nregions(0, &regions));
  printf("REGIONS %d\n", regions);
  return 0;
}

int main(int argc, char **argv)
{
  trace_config config;
  trace_process process = {0, 0, 1, "gptl"};
  int component, region;
  int64_t callback;
  const char *mode;
  if (argc != 4) return 2;
  mode = argv[1];
#ifdef _OPENMP
  omp_set_dynamic(0);
  omp_set_num_threads(2);
#endif
  CHECK(GPTLsetoption(GPTLoverhead, 0));
  if (!strcmp(mode, "gptl_depth")) CHECK(GPTLsetoption(GPTLdepthlimit, 2));
  CHECK(GPTLinitialize());
  if (!strcmp(mode, "conflict")) {
    trace_config_default(&config);
    config.enabled = 1;
    config.detail_limit = -1;
    strcpy(config.output_dir, argv[2]);
    CHECK(GPTLobserver_register(observer, NULL));
    if (trace_initialize(&config, &process) != TRACE_STATE || trace_is_enabled()) return 2;
    CHECK(GPTLstart("existing_observer")); CHECK(GPTLstop("existing_observer"));
    if (observer_calls != 2) return 2;
    CHECK(GPTLobserver_unregister(observer, NULL));
    CHECK(GPTLfinalize());
    return 0;
  }
  if (!strcmp(mode, "registration")) {
    CHECK(GPTLobserver_register(observer, NULL));
    CHECK(GPTLobserver_register(observer, NULL));
    if (GPTLobserver_register(observer, &config) == 0) return 2;
    if (GPTLobserver_unregister(observer, &config) == 0) return 2;
    CHECK(GPTLstart("outer"));
    CHECK(GPTLstop("outer"));
    if (observer_calls != 2) return 2;
    CHECK(GPTLobserver_unregister(observer, NULL));
    CHECK(GPTLstart("after_unregister"));
    CHECK(GPTLstop("after_unregister"));
    if (observer_calls != 2) return 2;
    CHECK(GPTLfinalize());
    return 0;
  }
  CHECK(GPTLstart("before_capture"));
  trace_config_default(&config);
  config.enabled = strcmp(mode, "disabled") != 0;
  config.detail_limit = atoi(argv[3]);
  config.max_threads = 4;
  config.capture_init = 1;
  if (!strcmp(mode, "overflow")) config.buffer_bytes = 512;
  strcpy(config.output_dir, argv[2]);
  CHECK(trace_initialize(&config, &process));
  if (!strcmp(mode, "overlap_export")) {
    trace_clock_sample sample = {0};
    CHECK(trace_clock_now(&sample.local_ns));
    sample.reference_ns = sample.local_ns;
    sample.samples = 1;
    CHECK(trace_set_clock_calibration(TRACE_PHASE_INIT, 0, 1, &sample));
  }
  CHECK(trace_register_name("atm", 3, &component));
  CHECK(trace_register_name("atm:run", 7, &region));
  CHECK(trace_set_step(1, 20000101, 0));
  /* Overflow intentionally keeps running after collector status=TRACE_LIMIT. */
  trace_callback_begin(region, component, 1, 1, TRACE_PHASE_RUN, 1, &callback);
  if (!strcmp(mode, "deferred")) {
    trace_context context;
    int64_t job;
    CHECK(trace_context_snapshot(&context));
    CHECK(trace_span_end(callback));
    callback = 0;
    CHECK(trace_set_step(2, 20000101, 60));
    CHECK(trace_span_begin_context(region, &context, &job));
    CHECK(GPTLstart("job_parent"));
    CHECK(trace_set_step(3, 20000101, 120));
    CHECK(GPTLstart("job_child")); CHECK(GPTLstop("job_child"));
    CHECK(GPTLstop("job_parent"));
    CHECK(trace_span_end(job));
  } else if (!strcmp(mode, "filtered_context")) {
    int64_t job;
    CHECK(GPTLstart("visible")); CHECK(GPTLstart("filtered"));
    CHECK(trace_span_begin_context(region, NULL, &job));
    CHECK(trace_span_end(job));
    CHECK(GPTLstop("filtered")); CHECK(GPTLstop("visible"));
  } else if (!strcmp(mode, "context_limit")) {
    char name[32];
    int64_t scopes[16];
    /* Fill collector-only scopes first so GPTL stays within its own limit. */
    for (int i = 0; i < 16; ++i)
      CHECK(trace_span_begin(region, component, 1, 1, TRACE_PHASE_RUN, 1, &scopes[i]));
    for (int i = 0; i < 120; ++i) {
      snprintf(name, sizeof(name), "timer_%d", i);
      CHECK(GPTLstart(name));
    }
    for (int i = 119; i >= 0; --i) {
      snprintf(name, sizeof(name), "timer_%d", i);
      CHECK(GPTLstop(name));
    }
    for (int i = 15; i >= 0; --i) CHECK(trace_span_end(scopes[i]));
  } else if (!strcmp(mode, "diagnostic_limit")) {
    int name;
    int64_t inner;
    const char *label = "quoted\"\\timer\n\001";
    CHECK(trace_register_name(label, (int)strlen(label), &name));
    CHECK(trace_span_begin(name, component, 1, 1, TRACE_PHASE_RUN, 1, &inner));
    for (int i = 0; i < 40; ++i)
      if (trace_span_end(callback) != TRACE_STATE) return 2;
    CHECK(trace_span_end(inner));
  } else if (!strcmp(mode, "diagnostic_threaded")) {
#ifdef _OPENMP
    int failed = 0;
#pragma omp parallel reduction(|:failed)
    {
      int64_t job;
      if (trace_span_begin_context(region, NULL, &job) != TRACE_SUCCESS) failed = 1;
      for (int i = 0; i < 40; ++i)
        if (trace_span_end(INT64_MAX) != TRACE_STATE) failed = 1;
      if (trace_span_end(job) != TRACE_SUCCESS) failed = 1;
    }
    if (failed) return 2;
#else
    printf("THREADS_UNAVAILABLE\n");
#endif
  } else if (!strcmp(mode, "stop_errors")) {
    void *handle = NULL;
    if (GPTLstop("missing") == 0 || GPTLstopf("missing", 7) == 0 ||
        GPTLstop_handle("missing", &handle) == 0 ||
        GPTLstopf_handle("missing", 7, &handle) == 0 ||
        GPTLstop_instr((void *)0x9999) == 0) return 2;
    CHECK(GPTLstart("stopped")); CHECK(GPTLstop("stopped"));
    if (GPTLstop("stopped") == 0 || GPTLstopf("stopped", 7) == 0 ||
        GPTLstop_handle("stopped", &handle) == 0 ||
        GPTLstopf_handle("stopped", 7, &handle) == 0) return 2;
    CHECK(GPTLstart_instr((void *)0x9999)); CHECK(GPTLstop_instr((void *)0x9999));
    if (GPTLstop_instr((void *)0x9999) == 0) return 2;
  } else if (!strcmp(mode, "overlap") || !strcmp(mode, "overlap_export")) {
    CHECK(GPTLstart("outer")); CHECK(GPTLstart("inner"));
    CHECK(GPTLstop("outer"));
    CHECK(GPTLstart("after_outer")); CHECK(GPTLstop("after_outer"));
    CHECK(GPTLstop("inner"));
    CHECK(GPTLstart("recovered")); CHECK(GPTLstop("recovered"));
    int count, on;
    double wall, user, system;
    CHECK(GPTLquery("outer", 0, &count, &on, &wall, &user, &system, NULL, 0));
    printf("OUTER %d %d\n", count, on);
    CHECK(GPTLquery("inner", 0, &count, &on, &wall, &user, &system, NULL, 0));
    printf("INNER %d %d\n", count, on);
  } else if (!strcmp(mode, "overlap_scope")) {
    int64_t job;
    CHECK(GPTLstart("outer"));
    CHECK(trace_span_begin_context(region, NULL, &job));
    CHECK(GPTLstart("inner"));
    CHECK(GPTLstop("outer"));
    CHECK(GPTLstart("after_outer")); CHECK(GPTLstop("after_outer"));
    CHECK(GPTLstop("inner"));
    CHECK(trace_span_end(job));
    CHECK(GPTLstart("recovered")); CHECK(GPTLstop("recovered"));
  } else if (!strcmp(mode, "overlap_window")) {
    CHECK(trace_set_step(0, 20000101, 0));
    CHECK(GPTLstart("outer")); CHECK(GPTLstart("inner"));
    CHECK(GPTLstop("outer"));
    CHECK(trace_set_step(1, 20000101, 1));
    CHECK(GPTLstart("after_outer")); CHECK(GPTLstop("after_outer"));
    CHECK(GPTLstop("inner"));
  } else if (!strcmp(mode, "overlap_outside")) {
    CHECK(trace_set_step(6, 20000101, 6));
    CHECK(GPTLstart("outer")); CHECK(GPTLstart("inner"));
    CHECK(GPTLstop("outer")); CHECK(GPTLstop("inner"));
  } else if (!strcmp(mode, "reset") || !strcmp(mode, "finalize")) {
    CHECK(GPTLstart("interrupted"));
    if (!strcmp(mode, "reset")) CHECK(GPTLreset());
    else { CHECK(GPTLfinalize()); CHECK(GPTLinitialize()); }
    CHECK(GPTLstart("recovered")); CHECK(GPTLstop("recovered"));
  } else if (!strcmp(mode, "threaded")) {
#ifdef _OPENMP
#pragma omp parallel
    {
      GPTLstart("worker"); GPTLstart("worker_child");
      GPTLstop("worker_child"); GPTLstop("worker");
    }
#else
    printf("THREADS_UNAVAILABLE\n");
#endif
  } else if (!strcmp(mode, "window")) {
    /* This API is quiescent, including the ordinary thread's open GPTL scope. */
    CHECK(trace_set_step(0, 20000101, 0));
    CHECK(GPTLstart("cross_window"));
    CHECK(trace_set_step(1, 20000101, 1));
    CHECK(GPTLstart("window_child")); CHECK(GPTLstop("window_child"));
    CHECK(GPTLstop("cross_window"));
  } else {
    CHECK(basic());
  }
  trace_span_end(callback);
  if (strcmp(mode, "reset") && strcmp(mode, "finalize")) CHECK(GPTLstop("before_capture"));
  CHECK(trace_finalize());
  CHECK(GPTLstart("after_capture")); CHECK(GPTLstop("after_capture"));
  CHECK(GPTLfinalize());
  return 0;
}
