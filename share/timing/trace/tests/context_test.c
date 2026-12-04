#include "trace.h"
#include "../trace_private.h"
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define REQUIRE(expression) do { if (!(expression)) { \
  fprintf(stderr, "Failed at line %d: %s\n", __LINE__, #expression); exit(1); } } while (0)

static int region, atm, ocn;
static int64_t callback;

typedef struct {
  const trace_context *explicit_context;
  int component, flags, forbidden_flags;
  int64_t parent, step;
} expectation;

static void *probe(void *argument)
{
  expectation *expected = argument;
  trace_context snapshot;
  int64_t token;
  int status;
  if (expected->explicit_context) snapshot = *expected->explicit_context;
  else REQUIRE(trace_context_snapshot(&snapshot) == TRACE_SUCCESS);
  REQUIRE(snapshot.component_id == expected->component);
  REQUIRE(snapshot.parent_id == expected->parent);
  REQUIRE(snapshot.step == expected->step);
  REQUIRE((snapshot.flags & expected->flags) == expected->flags);
  REQUIRE(!(snapshot.flags & expected->forbidden_flags));
  status = trace_span_begin_context(region, expected->explicit_context, &token);
  REQUIRE(status == TRACE_SUCCESS || status == TRACE_LIMIT);
  if (expected->explicit_context) {
    int64_t nested;
    REQUIRE(trace_context_snapshot(&snapshot) == TRACE_SUCCESS);
    REQUIRE(snapshot.step == expected->step && snapshot.component_id == expected->component);
    REQUIRE(trace_span_begin_context(region, NULL, &nested) == TRACE_SUCCESS);
    REQUIRE(trace_span_end(nested) == TRACE_SUCCESS);
  }
  status = trace_span_end(token);
  REQUIRE(status == TRACE_SUCCESS || status == TRACE_LIMIT);
  return NULL;
}

static void run_probe(expectation expected)
{
  pthread_t worker;
  REQUIRE(pthread_create(&worker, NULL, probe, &expected) == 0);
  REQUIRE(pthread_join(worker, NULL) == 0);
}

static pthread_mutex_t gate_lock = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t gate_condition = PTHREAD_COND_INITIALIZER;
static int ready, released;

static void *concurrent_callback(void *unused)
{
  int64_t token;
  (void)unused;
  REQUIRE(trace_callback_begin(region, ocn, 1, 8, TRACE_PHASE_RUN, 1, &token) == TRACE_SUCCESS);
  pthread_mutex_lock(&gate_lock);
  ready = 1;
  pthread_cond_broadcast(&gate_condition);
  while (!released) pthread_cond_wait(&gate_condition, &gate_lock);
  pthread_mutex_unlock(&gate_lock);
  REQUIRE(trace_span_end(token) == TRACE_SUCCESS);
  return NULL;
}

static void register_names(void)
{
  REQUIRE(trace_register_name("detail", 6, &region) == TRACE_SUCCESS);
  REQUIRE(trace_register_name("atm", 3, &atm) == TRACE_SUCCESS);
  REQUIRE(trace_register_name("ocn", 3, &ocn) == TRACE_SUCCESS);
}

int main(int argc, char **argv)
{
  trace_config config;
  trace_process process = {0};
  trace_context snapshot;
  trace_statistics statistics;
  const char *scenario;
  int status;
  REQUIRE(argc == 3);
  scenario = argv[1];
  trace_config_default(&config);
  config.enabled = strcmp(scenario, "disabled") != 0;
  config.max_threads = 8;
  config.buffer_bytes = 1024 * 1024;
  REQUIRE(strlen(argv[2]) < sizeof(config.output_dir));
  strcpy(config.output_dir, argv[2]);
  strcpy(process.run_id, scenario);
  process.driver_instance = 1;
  if (!strcmp(scenario, "filtered")) strcpy(config.components, "ocn");
  if (!strcmp(scenario, "legacy_parent")) strcpy(config.components, "atm");
  if (!strcmp(scenario, "unknown_filter")) strcpy(config.components, "cpl");
  if (!strcmp(scenario, "overflow")) config.buffer_bytes = 8 * sizeof(trace_record);
  REQUIRE(trace_initialize(&config, &process) == TRACE_SUCCESS);
  if (!config.enabled) {
    REQUIRE(trace_context_snapshot(&snapshot) == TRACE_SUCCESS);
    REQUIRE(snapshot.generation == 0 && snapshot.flags == 0);
    REQUIRE(trace_callback_begin(-1, -1, -1, -1, -1, -1, &callback) == TRACE_SUCCESS);
    REQUIRE(callback == 0);
    REQUIRE(trace_span_begin_context(-1, NULL, &callback) == TRACE_SUCCESS);
    REQUIRE(callback == 0);
    REQUIRE(trace_span_begin_context(-1, &snapshot, &callback) == TRACE_SUCCESS);
    REQUIRE(trace_set_phase(-1) == TRACE_SUCCESS);
    REQUIRE(trace_finalize() == TRACE_SUCCESS);
    return 0;
  }
  register_names();
  REQUIRE(trace_context_snapshot(NULL) == TRACE_INVALID);
  if (strcmp(scenario, "boundary")) REQUIRE(trace_set_step(1, 20000101, 60) == TRACE_SUCCESS);

  if (!strcmp(scenario, "legacy_parent")) {
    int64_t unknown, known, child;
    REQUIRE(trace_span_begin_context(region, NULL, &unknown) == TRACE_SUCCESS);
    REQUIRE(trace_span_begin(region, atm, 1, 7, TRACE_PHASE_RUN, 0, &known) == TRACE_SUCCESS);
    REQUIRE(trace_context_snapshot(&snapshot) == TRACE_SUCCESS);
    REQUIRE(snapshot.component_id == atm && !(snapshot.flags & TRACE_CONTEXT_UNKNOWN));
    REQUIRE(trace_span_begin_context(region, NULL, &child) == TRACE_SUCCESS);
    REQUIRE(trace_span_end(child) == TRACE_SUCCESS);
    REQUIRE(trace_span_end(known) == TRACE_SUCCESS);
    REQUIRE(trace_span_end(unknown) == TRACE_SUCCESS);
    REQUIRE(trace_finalize() == TRACE_SUCCESS);
    return 0;
  }

  if (!strcmp(scenario, "unknown_filter")) {
    run_probe((expectation){NULL, 0, TRACE_CONTEXT_UNKNOWN, TRACE_CONTEXT_AMBIGUOUS, 0, 1});
    REQUIRE(trace_finalize() == TRACE_SUCCESS);
    return 0;
  }
  status = trace_callback_begin(region, atm, 2, 7, TRACE_PHASE_RUN, 3, &callback);
  REQUIRE(status == TRACE_SUCCESS || (!strcmp(scenario, "overflow") && status == TRACE_LIMIT));
  if (!strcmp(scenario, "boundary")) REQUIRE(trace_set_step(1, 20000101, 60) == TRACE_SUCCESS);
  REQUIRE(trace_context_snapshot(&snapshot) == TRACE_SUCCESS);
  REQUIRE(snapshot.component_id == atm && snapshot.component_instance == 2);
  REQUIRE(snapshot.communicator_id == 7 && snapshot.invocation == 3);
  REQUIRE(snapshot.step == 1 && snapshot.model_date == 20000101 && snapshot.model_seconds == 60);
  REQUIRE(!(snapshot.flags & (TRACE_CONTEXT_UNKNOWN | TRACE_CONTEXT_AMBIGUOUS)));

  if (!strcmp(scenario, "ambiguous")) {
    pthread_t other;
    REQUIRE(pthread_create(&other, NULL, concurrent_callback, NULL) == 0);
    pthread_mutex_lock(&gate_lock);
    while (!ready) pthread_cond_wait(&gate_condition, &gate_lock);
    pthread_mutex_unlock(&gate_lock);
    REQUIRE(trace_context_snapshot(&snapshot) == TRACE_SUCCESS);
    REQUIRE(snapshot.component_id == atm); /* Own nesting wins over rank ambiguity. */
    run_probe((expectation){NULL, 0, TRACE_CONTEXT_UNKNOWN | TRACE_CONTEXT_AMBIGUOUS, 0, 0, 1});
    pthread_mutex_lock(&gate_lock);
    released = 1;
    pthread_cond_broadcast(&gate_condition);
    pthread_mutex_unlock(&gate_lock);
    REQUIRE(pthread_join(other, NULL) == 0);
    run_probe((expectation){NULL, atm, TRACE_CONTEXT_INHERITED, TRACE_CONTEXT_UNKNOWN, callback, 1});
  } else if (!strcmp(scenario, "nested")) {
    int64_t inner;
    REQUIRE(trace_callback_begin(region, ocn, 1, 8, TRACE_PHASE_RUN, 1, &inner) == TRACE_SUCCESS);
    REQUIRE(trace_context_snapshot(&snapshot) == TRACE_SUCCESS);
    REQUIRE(snapshot.component_id == ocn && snapshot.parent_id == inner);
    run_probe((expectation){NULL, 0, TRACE_CONTEXT_UNKNOWN | TRACE_CONTEXT_AMBIGUOUS, 0, 0, 1});
    REQUIRE(trace_span_end(inner) == TRACE_SUCCESS);
    run_probe((expectation){NULL, atm, TRACE_CONTEXT_INHERITED, TRACE_CONTEXT_UNKNOWN, callback, 1});
  } else if (!strcmp(scenario, "filtered") || !strcmp(scenario, "overflow")) {
    int ancestry = !strcmp(scenario, "filtered") ? 4 : 8;
    REQUIRE(snapshot.parent_id == 0 && (snapshot.flags & ancestry));
    run_probe((expectation){NULL, atm, TRACE_CONTEXT_INHERITED | ancestry, TRACE_CONTEXT_UNKNOWN, 0, 1});
  } else if (!strcmp(scenario, "explicit")) {
    int64_t other;
    REQUIRE(trace_span_end(callback) == TRACE_SUCCESS);
    REQUIRE(trace_set_step(2, 20000101, 120) == TRACE_SUCCESS);
    REQUIRE(trace_callback_begin(region, ocn, 1, 8, TRACE_PHASE_RUN, 1, &other) == TRACE_SUCCESS);
    run_probe((expectation){&snapshot, atm, 0, TRACE_CONTEXT_UNKNOWN, callback, 1});
    REQUIRE(trace_span_end(other) == TRACE_SUCCESS);
    REQUIRE(trace_finalize() == TRACE_SUCCESS);
    return 0;
  } else if (!strcmp(scenario, "stale")) {
    int64_t token;
    REQUIRE(trace_span_end(callback) == TRACE_SUCCESS);
    REQUIRE(trace_finalize() == TRACE_SUCCESS);
    strcpy(process.run_id, "stale_second");
    REQUIRE(trace_initialize(&config, &process) == TRACE_SUCCESS);
    register_names();
    REQUIRE(trace_span_begin_context(region, &snapshot, &token) == TRACE_INVALID);
    REQUIRE(token == 0);
    REQUIRE(trace_context_snapshot(&snapshot) == TRACE_SUCCESS);
    REQUIRE(snapshot.flags == TRACE_CONTEXT_UNKNOWN && snapshot.parent_id == 0);
    REQUIRE(trace_finalize() == TRACE_SUCCESS);
    REQUIRE(trace_get_statistics(&statistics) == TRACE_SUCCESS);
    REQUIRE(statistics.context_errors == 1);
    return 0;
  } else {
    run_probe((expectation){NULL, atm, TRACE_CONTEXT_INHERITED, TRACE_CONTEXT_UNKNOWN | 1, callback, 1});
  }
  status = trace_span_end(callback);
  REQUIRE(status == TRACE_SUCCESS || (!strcmp(scenario, "overflow") && status == TRACE_LIMIT));
  if (!strcmp(scenario, "inherit"))
    run_probe((expectation){NULL, 0, TRACE_CONTEXT_UNKNOWN, TRACE_CONTEXT_AMBIGUOUS, 0, 1});
  REQUIRE(trace_finalize() == TRACE_SUCCESS);
  return 0;
}
