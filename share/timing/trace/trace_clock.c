#define _POSIX_C_SOURCE 200809L
#include "trace.h"

#include <limits.h>
#include <string.h>
#include <time.h>

int trace_clock_now(int64_t *timestamp)
{
  struct timespec value;
  if (!timestamp) return TRACE_INVALID;
  *timestamp = 0;
  if (clock_gettime(CLOCK_MONOTONIC, &value) != 0 || value.tv_sec < 0 ||
      value.tv_sec > (INT64_MAX - value.tv_nsec) / INT64_C(1000000000))
    return TRACE_CLOCK;
  *timestamp = (int64_t)value.tv_sec * INT64_C(1000000000) + value.tv_nsec;
  return TRACE_SUCCESS;
}

int trace_clock_resolution(int64_t *resolution)
{
  struct timespec value;
  if (!resolution) return TRACE_INVALID;
  *resolution = 0;
  if (clock_getres(CLOCK_MONOTONIC, &value) != 0 || value.tv_sec < 0 ||
      value.tv_sec > (INT64_MAX - value.tv_nsec) / INT64_C(1000000000))
    return TRACE_CLOCK;
  *resolution = (int64_t)value.tv_sec * INT64_C(1000000000) + value.tv_nsec;
  return TRACE_SUCCESS;
}

int trace_clock_estimate(int64_t send_ns, int64_t local_ns, int64_t receive_ns,
                         int64_t resolution_ns, trace_clock_sample *sample)
{
  int64_t roundtrip, half;
  if (!sample) return TRACE_INVALID;
  memset(sample, 0, sizeof(*sample));
  if (send_ns < 0 || local_ns < 0 || receive_ns < send_ns || resolution_ns < 0)
    return TRACE_INVALID;
  roundtrip = receive_ns - send_ns;
  half = roundtrip / 2 + roundtrip % 2;
  if (resolution_ns > INT64_MAX - half) return TRACE_INVALID;
  sample->local_ns = local_ns;
  sample->reference_ns = send_ns + roundtrip / 2;
  sample->uncertainty_ns = half + resolution_ns;
  sample->roundtrip_ns = roundtrip;
  sample->samples = 1;
  return TRACE_SUCCESS;
}
