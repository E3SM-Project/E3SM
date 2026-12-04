#include "trace.h"
#include <limits.h>
#include <stdio.h>
#include <string.h>

#define REQUIRE(test) do { if (!(test)) { fprintf(stderr, "failed: %s\n", #test); return 2; } } while (0)

static int arithmetic(void)
{
  trace_clock_sample sample;
  int64_t first, second, resolution;
  REQUIRE(trace_clock_now(&first) == TRACE_SUCCESS);
  REQUIRE(trace_clock_now(&second) == TRACE_SUCCESS && second >= first);
  REQUIRE(trace_clock_resolution(&resolution) == TRACE_SUCCESS && resolution >= 0);
  REQUIRE(trace_clock_now(NULL) == TRACE_INVALID);
  REQUIRE(trace_clock_resolution(NULL) == TRACE_INVALID);
  REQUIRE(trace_clock_estimate(100, 1000, 120, 2, &sample) == TRACE_SUCCESS);
  REQUIRE(sample.reference_ns == 110 && sample.local_ns == 1000);
  REQUIRE(sample.uncertainty_ns == 12 && sample.roundtrip_ns == 20 && sample.samples == 1);
  /* Asymmetric delay still brackets the true offset; no symmetry assumption. */
  REQUIRE(trace_clock_estimate(100, 110, 500, 1, &sample) == TRACE_SUCCESS);
  REQUIRE(sample.reference_ns - sample.local_ns - sample.uncertainty_ns <= 0);
  REQUIRE(sample.reference_ns - sample.local_ns + sample.uncertainty_ns >= 0);
  REQUIRE(trace_clock_estimate(1, 0, 4, 0, &sample) == TRACE_SUCCESS);
  REQUIRE(sample.reference_ns == 2 && sample.uncertainty_ns == 2);
  REQUIRE(trace_clock_estimate(INT64_MAX-5, 0, INT64_MAX, 0, &sample) == TRACE_SUCCESS);
  REQUIRE(sample.reference_ns == INT64_MAX-3 && sample.uncertainty_ns == 3);
  REQUIRE(trace_clock_estimate(0, INT64_MAX, 0, 0, &sample) == TRACE_SUCCESS);
  REQUIRE(sample.reference_ns - sample.local_ns == -INT64_MAX);
  REQUIRE(trace_clock_estimate(0, 0, 1, INT64_MAX, &sample) == TRACE_INVALID && sample.samples == 0);
  REQUIRE(trace_clock_estimate(-1, 0, 1, 0, &sample) == TRACE_INVALID);
  REQUIRE(trace_clock_estimate(0, -1, 1, 0, &sample) == TRACE_INVALID);
  REQUIRE(trace_clock_estimate(2, 0, 1, 0, &sample) == TRACE_INVALID);
  REQUIRE(trace_clock_estimate(0, 0, 1, -1, &sample) == TRACE_INVALID);
  REQUIRE(trace_clock_estimate(0, 0, 1, 0, NULL) == TRACE_INVALID);
  return 0;
}

int main(int argc, char **argv)
{
  trace_config config;
  trace_process process = {7, 1, 1, "clock"};
  trace_clock_sample startup = {1000, 110, 12, 20, 5};
  trace_clock_sample final = {2000, 1115, 17, 30, 5};
  trace_clock_sample failed = {0};
  trace_statistics statistics;
  int name;
  int64_t span;
  const char *mode;
  REQUIRE(argc == 3);
  REQUIRE(arithmetic() == 0);
  mode = argv[1];
  trace_config_default(&config);
  config.enabled = strcmp(mode, "disabled") != 0;
  config.clock_check_final = 1;
  strcpy(config.output_dir, argv[2]);
  if (!strcmp(mode, "excluded")) strcpy(config.ranks, "0");
  if (!strcmp(mode, "invalid")) {
    config.clock_check_final = 2;
    REQUIRE(trace_validate_config(&config) == TRACE_INVALID);
    return 0;
  }
  REQUIRE(trace_initialize(&config, &process) == TRACE_SUCCESS);
  if (!strcmp(mode, "disabled")) {
    REQUIRE(trace_set_clock_calibration(0, -1, -1, NULL) == TRACE_SUCCESS);
    REQUIRE(trace_finalize() == TRACE_SUCCESS);
    return 0;
  }
  REQUIRE(trace_set_clock_calibration(TRACE_PHASE_FINAL, 3, 2, &final) == TRACE_STATE);
  REQUIRE(trace_set_clock_calibration(TRACE_PHASE_RUN, 3, 2, &startup) == TRACE_INVALID);
  REQUIRE(trace_set_clock_calibration(TRACE_PHASE_INIT, 3, 1, &startup) == TRACE_INVALID);
  if (!strcmp(mode, "failed")) {
    REQUIRE(trace_set_clock_calibration(TRACE_PHASE_INIT, 3, 2, &failed) == TRACE_CLOCK);
    REQUIRE(trace_set_clock_calibration(TRACE_PHASE_INIT, 3, 2, &failed) == TRACE_CLOCK);
  } else {
    REQUIRE(trace_set_clock_calibration(TRACE_PHASE_INIT, 3, 2, &startup) == TRACE_SUCCESS);
    REQUIRE(trace_set_clock_calibration(TRACE_PHASE_INIT, 3, 2, &startup) == TRACE_SUCCESS);
    REQUIRE(trace_set_clock_calibration(TRACE_PHASE_INIT, 3, 2, &final) == TRACE_INVALID);
  }
  REQUIRE(trace_set_clock_calibration(TRACE_PHASE_FINAL, 4, 2, &final) == TRACE_INVALID);
  if (!strcmp(mode, "final_failed")) {
    REQUIRE(trace_set_clock_calibration(TRACE_PHASE_FINAL, 3, 2, &failed) == TRACE_CLOCK);
  } else if (!strcmp(mode, "paired") || !strcmp(mode, "excluded") || !strcmp(mode, "failed")) {
    REQUIRE(trace_set_clock_calibration(TRACE_PHASE_FINAL, 3, 2, &final) == TRACE_SUCCESS);
  }
  REQUIRE(trace_register_name("work", 4, &name) == TRACE_SUCCESS);
  REQUIRE(trace_set_step(1, 20000101, 0) == TRACE_SUCCESS);
  REQUIRE(trace_span_begin(name, 0, 0, 0, TRACE_PHASE_RUN, 0, &span) == TRACE_SUCCESS);
  REQUIRE(trace_span_end(span) == TRACE_SUCCESS);
  REQUIRE(trace_finalize() == TRACE_SUCCESS);
  REQUIRE(trace_get_statistics(&statistics) == TRACE_SUCCESS);
  REQUIRE(statistics.clock_errors == ((!strcmp(mode, "failed") || !strcmp(mode, "final_failed") ||
                                       !strcmp(mode, "missing_final")) ? 1 : 0));
  return 0;
}
