#include "trace.h"
#include "../trace_private.h"

#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define REQUIRE(expression) do { if (!(expression)) { \
  fprintf(stderr, "Failed at line %d: %s\n", __LINE__, #expression); exit(1); } } while (0)

static int region_id;
static int component_id;

static void *worker(void *argument)
{
  int64_t outer;
  int64_t inner;
  int repeat;
  int duplicate;
  (void)argument;
  REQUIRE(trace_register_name("work", 4, &duplicate) == TRACE_SUCCESS);
  REQUIRE(duplicate == region_id);
  if (argument) {
    REQUIRE(trace_span_begin(region_id, component_id, 1, 7, TRACE_PHASE_RUN, 0, &outer) == TRACE_LIMIT);
    REQUIRE(outer == 0);
    return NULL;
  }
  for (repeat = 0; repeat < 20; ++repeat) {
    REQUIRE(trace_span_begin(region_id, component_id, 1, 7, TRACE_PHASE_RUN, repeat, &outer) == TRACE_SUCCESS);
    REQUIRE(trace_span_begin(region_id, component_id, 1, 7, TRACE_PHASE_RUN, repeat, &inner) == TRACE_SUCCESS);
    REQUIRE(trace_span_end(inner) == TRACE_SUCCESS);
    REQUIRE(trace_span_end(outer) == TRACE_SUCCESS);
  }
  return NULL;
}

int main(int argument_count, char **arguments)
{
  trace_config config;
  trace_process process = {0};
  trace_statistics statistics;
  int64_t outer;
  int64_t inner;
  const char *scenario;
  int status;
  REQUIRE(argument_count == 3);
  scenario = arguments[1];
  trace_config_default(&config);
  config.enabled = 1;
  config.buffer_bytes = 1024 * 1024;
  REQUIRE(strlen(arguments[2]) < sizeof(config.output_dir));
  strcpy(config.output_dir, arguments[2]);
  strcpy(process.run_id, scenario);
  process.driver_instance = 1;
  if (!strcmp(scenario, "disabled")) {
    config.enabled = 0;
    config.buffer_bytes = -1;
    config.max_threads = -1;
    REQUIRE(trace_initialize(&config, NULL) == TRACE_SUCCESS);
    REQUIRE(!trace_is_enabled());
    REQUIRE(trace_set_step(-10, -1, -1) == TRACE_SUCCESS);
    REQUIRE(trace_span_begin(-1, -1, -1, -1, -1, -1, &outer) == TRACE_SUCCESS);
    REQUIRE(outer == 0);
    REQUIRE(trace_span_end(outer) == TRACE_SUCCESS);
    REQUIRE(trace_register_component(-1, -1, -1, -1) == TRACE_SUCCESS);
    REQUIRE(trace_register_communicator(-1, -1, -1, -1) == TRACE_SUCCESS);
    REQUIRE(trace_initialize(&config, NULL) == TRACE_STATE);
    REQUIRE(trace_finalize() == TRACE_SUCCESS);
    REQUIRE(trace_finalize() == TRACE_SUCCESS);
    REQUIRE(trace_get_statistics(&statistics) == TRACE_SUCCESS);
    REQUIRE(statistics.event_bytes == 0 && statistics.metadata_bytes == 0);
    return 0;
  }
  if (!strcmp(scenario, "invalid")) {
    config.step_start = 0;
    REQUIRE(trace_initialize(&config, &process) == TRACE_INVALID);
    config.step_start = INT64_MAX;
    REQUIRE(trace_validate_config(&config) == TRACE_INVALID);
    config.step_start = 1;
    strcpy(config.ranks, "1--2");
    REQUIRE(trace_initialize(&config, &process) == TRACE_INVALID);
    strcpy(config.ranks, "*");
    config.components[0] = '\0';
    REQUIRE(trace_validate_config(&config) == TRACE_INVALID);
    strcpy(config.components, "*");
    config.nodes[0] = (char)255;
    config.nodes[1] = '\0';
    REQUIRE(trace_validate_config(&config) == TRACE_INVALID);
    strcpy(config.nodes, "*");
    strcpy(process.run_id, "../invalid");
    REQUIRE(trace_initialize(&config, &process) == TRACE_INVALID);
    REQUIRE(!trace_is_enabled());
    return 0;
  }
  if (!strcmp(scenario, "output_error")) {
    REQUIRE(trace_initialize(&config, &process) == TRACE_IO);
    REQUIRE(!trace_is_enabled());
    return 0;
  }
  if (!strcmp(scenario, "retry")) {
    char path[TRACE_PATH_LENGTH];
    char contents[32] = {0};
    FILE *existing;
    REQUIRE(trace_initialize(&config, &process) == TRACE_IO);
    REQUIRE(snprintf(path, sizeof(path), "%s/retry.driver1.rank000000.jsonl", arguments[2]) > 0);
    existing = fopen(path, "r");
    REQUIRE(existing != NULL);
    REQUIRE(fgets(contents, sizeof(contents), existing) != NULL);
    REQUIRE(fclose(existing) == 0);
    REQUIRE(!strcmp(contents, "existing shard"));
    REQUIRE(remove(path) == 0);
  }
  if (!strcmp(scenario, "threaded"))
    config.max_threads = 9;
  if (!strcmp(scenario, "overflow"))
    config.buffer_bytes = 4 * sizeof(trace_record);
  if (!strcmp(scenario, "excluded") || !strcmp(scenario, "metadata_excluded"))
    strcpy(config.ranks, "1-5, 7");
  if (!strcmp(scenario, "filtered") || !strcmp(scenario, "filtered_parent"))
    strcpy(config.components, "ocn:2");
  if (!strcmp(scenario, "init_final")) {
    config.capture_init = 1;
    config.capture_final = 1;
    config.step_count = 0;
  }
  REQUIRE(trace_initialize(&config, &process) == TRACE_SUCCESS);
  REQUIRE(trace_initialize(&config, &process) == TRACE_STATE);
  REQUIRE(trace_register_name("work", 4, &region_id) == TRACE_SUCCESS);
  REQUIRE(trace_register_name("atm", 3, &component_id) == TRACE_SUCCESS);
  if (!strcmp(scenario, "metadata") || !strcmp(scenario, "metadata_excluded")) {
    int implementation;
    REQUIRE(trace_register_name("eamxx", 5, &implementation) == TRACE_SUCCESS);
    REQUIRE(trace_register_component(component_id, implementation, 1, 7) == TRACE_SUCCESS);
    REQUIRE(trace_register_component(component_id, implementation, 1, 7) == TRACE_SUCCESS);
    REQUIRE(trace_register_component(component_id, implementation, 2, 8) == TRACE_SUCCESS);
    REQUIRE(trace_register_component(component_id, implementation, 1, 8) == TRACE_INVALID);
    REQUIRE(trace_register_component(0, implementation, 1, 7) == TRACE_INVALID);
    REQUIRE(trace_register_component(component_id, 0, 1, 7) == TRACE_INVALID);
    REQUIRE(trace_register_communicator(7, 0, 2, 4) == TRACE_SUCCESS);
    REQUIRE(trace_register_communicator(7, 0, 2, 4) == TRACE_SUCCESS);
    REQUIRE(trace_register_communicator(8, -1, 1, 2) == TRACE_SUCCESS);
    REQUIRE(trace_register_communicator(9, -1, 0, 1) == TRACE_SUCCESS);
    REQUIRE(trace_register_communicator(7, 1, 2, 4) == TRACE_INVALID);
    REQUIRE(trace_register_communicator(10, 2, 2, 4) == TRACE_INVALID);
    REQUIRE(trace_register_communicator(10, 0, 2, 0) == TRACE_INVALID);
  }
  if (!strcmp(scenario, "utf8")) {
    int name_id;
    REQUIRE(trace_register_name("caf\xc3\xa9", 5, &name_id) == TRACE_SUCCESS);
    REQUIRE(trace_register_name("\xff", 1, &name_id) == TRACE_INVALID);
    REQUIRE(trace_register_name("\xe0\x80\x80", 3, &name_id) == TRACE_INVALID);
    REQUIRE(trace_register_name("\xed\xa0\x80", 3, &name_id) == TRACE_INVALID);
    REQUIRE(trace_register_name("\xf4\x90\x80\x80", 4, &name_id) == TRACE_INVALID);
    REQUIRE(trace_register_name("\xc3", 1, &name_id) == TRACE_INVALID);
  }
  if (!strcmp(scenario, "partial") || !strcmp(scenario, "whole_window") ||
      !strcmp(scenario, "open_window")) {
    REQUIRE(trace_span_begin(region_id, component_id, 1, 7, TRACE_PHASE_RUN, 0, &outer) == TRACE_SUCCESS);
    REQUIRE(trace_set_step(1, 20000101, 0) == TRACE_SUCCESS);
    if (!strcmp(scenario, "partial")) {
      REQUIRE(trace_span_end(outer) == TRACE_SUCCESS);
      REQUIRE(trace_span_begin(region_id, component_id, 1, 7, TRACE_PHASE_RUN, 0, &outer) == TRACE_SUCCESS);
    }
    REQUIRE(trace_set_step(6, 20000101, 1800) == TRACE_SUCCESS);
    if (strcmp(scenario, "open_window"))
      REQUIRE(trace_span_end(outer) == TRACE_SUCCESS);
  } else if (!strcmp(scenario, "filtered_parent")) {
    int ocean;
    REQUIRE(trace_register_name("ocn", 3, &ocean) == TRACE_SUCCESS);
    REQUIRE(trace_set_step(1, 20000101, 0) == TRACE_SUCCESS);
    REQUIRE(trace_span_begin(region_id, component_id, 1, 7, TRACE_PHASE_RUN, 0, &outer) == TRACE_SUCCESS);
    REQUIRE(trace_span_begin(region_id, ocean, 2, 8, TRACE_PHASE_RUN, 0, &inner) == TRACE_SUCCESS);
    REQUIRE(trace_span_end(inner) == TRACE_SUCCESS);
    REQUIRE(trace_span_end(outer) == TRACE_SUCCESS);
  } else if (!strcmp(scenario, "threaded")) {
    pthread_t threads[8];
    int thread_index;
    REQUIRE(trace_set_step(1, 20000101, 0) == TRACE_SUCCESS);
    for (thread_index = 0; thread_index < 8; ++thread_index)
      REQUIRE(pthread_create(&threads[thread_index], NULL, worker, NULL) == 0);
    for (thread_index = 0; thread_index < 8; ++thread_index)
      REQUIRE(pthread_join(threads[thread_index], NULL) == 0);
  } else if (!strcmp(scenario, "thread_limit")) {
    pthread_t thread;
    REQUIRE(trace_set_step(1, 20000101, 0) == TRACE_SUCCESS);
    REQUIRE(pthread_create(&thread, NULL, worker, &config) == 0);
    REQUIRE(pthread_join(thread, NULL) == 0);
  } else if (!strcmp(scenario, "name_limit")) {
    char name[32];
    int name_index;
    int name_id;
    for (name_index = 2; name_index < TRACE_NAME_CAPACITY; ++name_index) {
      int length = snprintf(name, sizeof(name), "region%d", name_index);
      REQUIRE(trace_register_name(name, length, &name_id) == TRACE_SUCCESS);
    }
    REQUIRE(trace_register_name("last", 4, &name_id) == TRACE_LIMIT);
    REQUIRE(name_id == 0);
  } else if (!strcmp(scenario, "metadata_limit")) {
    int index;
    for (index = 1; index <= TRACE_METADATA_CAPACITY; ++index) {
      REQUIRE(trace_register_component(component_id, component_id, index, index) == TRACE_SUCCESS);
      REQUIRE(trace_register_communicator(index, 0, 1, 1) == TRACE_SUCCESS);
    }
    REQUIRE(trace_register_component(component_id, component_id, index, index) == TRACE_LIMIT);
    REQUIRE(trace_register_communicator(index, 0, 1, 1) == TRACE_LIMIT);
  } else if (!strcmp(scenario, "context_limit")) {
    int64_t spans[TRACE_CONTEXT_DEPTH];
    int span_index;
    REQUIRE(trace_set_step(1, 20000101, 0) == TRACE_SUCCESS);
    for (span_index = 0; span_index < TRACE_CONTEXT_DEPTH; ++span_index)
      REQUIRE(trace_span_begin(region_id, component_id, 1, 7, TRACE_PHASE_RUN, 0,
                               &spans[span_index]) == TRACE_SUCCESS);
    REQUIRE(trace_span_begin(region_id, component_id, 1, 7, TRACE_PHASE_RUN, 0, &outer) == TRACE_LIMIT);
    REQUIRE(outer == 0);
    for (span_index = TRACE_CONTEXT_DEPTH - 1; span_index >= 0; --span_index)
      REQUIRE(trace_span_end(spans[span_index]) == TRACE_SUCCESS);
  } else if (!strcmp(scenario, "init_final")) {
    REQUIRE(trace_span_begin(region_id, component_id, 1, 7, TRACE_PHASE_INIT, 0, &outer) == TRACE_SUCCESS);
    REQUIRE(trace_span_end(outer) == TRACE_SUCCESS);
    REQUIRE(trace_span_begin(region_id, component_id, 1, 7, TRACE_PHASE_FINAL, 0, &outer) == TRACE_SUCCESS);
    REQUIRE(trace_span_end(outer) == TRACE_SUCCESS);
  } else {
    REQUIRE(trace_set_step(1, 20000101, 0) == TRACE_SUCCESS);
    REQUIRE(trace_register_name("quoted\"name\\line\n", 17, &region_id) == TRACE_SUCCESS);
    REQUIRE(trace_span_begin(region_id, component_id, 1, 7, TRACE_PHASE_RUN, 0, &outer) == TRACE_SUCCESS);
    REQUIRE(trace_span_begin(region_id, component_id, 1, 7, TRACE_PHASE_RUN, 0, &inner) == TRACE_SUCCESS);
    if (!strcmp(scenario, "interrupted"))
      _Exit(0);
    if (!strcmp(scenario, "mismatch"))
      REQUIRE(trace_span_end(outer) == TRACE_STATE);
    status = trace_span_end(inner);
    REQUIRE(status == TRACE_SUCCESS || (!strcmp(scenario, "overflow") && status == TRACE_LIMIT));
    if (strcmp(scenario, "unclosed")) {
      status = trace_span_end(outer);
      REQUIRE(status == TRACE_SUCCESS || (!strcmp(scenario, "overflow") && status == TRACE_LIMIT));
    }
  }
  REQUIRE(trace_finalize() == TRACE_SUCCESS);
  REQUIRE(trace_finalize() == TRACE_SUCCESS);
  REQUIRE(trace_get_statistics(&statistics) == TRACE_SUCCESS);
  REQUIRE(statistics.event_bytes <= config.buffer_bytes);
  if (!strcmp(scenario, "overflow"))
    REQUIRE(statistics.dropped_records == 1 && statistics.incomplete_spans == 1);
  if (!strcmp(scenario, "threaded"))
    REQUIRE(statistics.records == 641);
  if (!strcmp(scenario, "basic"))
    REQUIRE(trace_initialize(&config, &process) == TRACE_IO);
  if (!strcmp(scenario, "reinitialize")) {
    strcpy(process.run_id, "reinitialized");
    REQUIRE(trace_initialize(&config, &process) == TRACE_SUCCESS);
    REQUIRE(trace_register_name("work", 4, &region_id) == TRACE_SUCCESS);
    REQUIRE(trace_set_step(1, 20000101, 0) == TRACE_SUCCESS);
    REQUIRE(trace_span_begin(region_id, 0, 0, 0, TRACE_PHASE_RUN, 0, &outer) == TRACE_SUCCESS);
    REQUIRE(trace_span_end(outer) == TRACE_SUCCESS);
    REQUIRE(trace_finalize() == TRACE_SUCCESS);
  }
  return 0;
}
