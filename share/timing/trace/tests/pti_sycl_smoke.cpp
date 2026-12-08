// Manual Intel GPU validation. Synchronization belongs to this test only.
#include "trace.h"
#include <sycl/sycl.hpp>
#include <cstdio>
#include <stdexcept>
#include <thread>
#include <vector>

class E3SMTraceATMSmoke;
class E3SMTraceOCNSmoke;

static void check(int status)
{
  if (status != TRACE_SUCCESS) throw std::runtime_error(trace_status_string(status));
}

int main(int argc, char **argv)
{
  if (argc != 2) {
    std::fprintf(stderr, "Usage: trace_pti_sycl_smoke NEW_OUTPUT_DIRECTORY\n");
    return 2;
  }
  try {
    trace_config config;
    trace_process process = {0, 0, 1, "pti_sycl_smoke"};
    trace_config_default(&config);
    config.enabled = 1;
    config.gpu_backend = 1;
    config.step_count = 1;
    config.max_threads = 2;
    if (std::snprintf(config.output_dir, sizeof(config.output_dir), "%s", argv[1]) >=
        static_cast<int>(sizeof(config.output_dir))) throw std::runtime_error("Output directory too long");
    check(trace_initialize(&config, &process));
    int64_t now;
    check(trace_clock_now(&now));
    trace_clock_sample clock = {now, now, 0, 0, 1};
    check(trace_set_clock_calibration(TRACE_PHASE_INIT, 0, 1, &clock));
    int atm, ocn, atm_run, ocn_run;
    check(trace_register_name("atm", 3, &atm));
    check(trace_register_name("ocn", 3, &ocn));
    check(trace_register_name("atm.run", 7, &atm_run));
    check(trace_register_name("ocn.run", 7, &ocn_run));

    sycl::queue first(sycl::gpu_selector_v, sycl::property::queue::in_order{});
    sycl::queue second(first.get_context(), first.get_device(), sycl::property::queue::in_order{});
    constexpr size_t count = 1 << 20;
    unsigned *a = sycl::malloc_device<unsigned>(count, first);
    unsigned *b = sycl::malloc_device<unsigned>(count, second);
    if (!a || !b) throw std::runtime_error("GPU allocation failed");
    std::vector<unsigned> host_a(count), host_b(count);
    check(trace_set_step(1, 20000101, 3600));
    int64_t span;
    std::exception_ptr worker_error;
    check(trace_callback_begin(atm_run, atm, 1, 1, TRACE_PHASE_RUN, 1, &span));
    std::thread worker([&] {
      try {
        first.fill(a, 1u, count);
        first.parallel_for<E3SMTraceATMSmoke>(sycl::range<1>(count), [=](sycl::id<1> i) {
          unsigned value = static_cast<unsigned>(i[0]) + a[i];
          for (int j = 0; j < 128; ++j) value = value * 1664525u + 1013904223u;
          a[i] = value;
        });
        first.memcpy(host_a.data(), a, count * sizeof(unsigned));
      } catch (...) { worker_error = std::current_exception(); }
    });
    worker.join();
    if (worker_error) std::rethrow_exception(worker_error);
    check(trace_span_end(span));
    check(trace_callback_begin(ocn_run, ocn, 1, 2, TRACE_PHASE_RUN, 1, &span));
    second.fill(b, 2u, count);
    second.parallel_for<E3SMTraceOCNSmoke>(sycl::range<1>(count), [=](sycl::id<1> i) {
      unsigned value = static_cast<unsigned>(i[0]) + b[i];
      for (int j = 0; j < 128; ++j) value = value * 1664525u + 1013904223u;
      b[i] = value;
    });
    second.memcpy(host_b.data(), b, count * sizeof(unsigned));
    check(trace_span_end(span));
    check(trace_set_step(2, 20000101, 7200));
    first.wait_and_throw();
    second.wait_and_throw();
    for (size_t index : {size_t(0), count / 2, count - 1}) {
      unsigned expected_a = static_cast<unsigned>(index) + 1u;
      unsigned expected_b = static_cast<unsigned>(index) + 2u;
      for (int j = 0; j < 128; ++j) {
        expected_a = expected_a * 1664525u + 1013904223u;
        expected_b = expected_b * 1664525u + 1013904223u;
      }
      if (host_a[index] != expected_a || host_b[index] != expected_b)
        throw std::runtime_error("GPU kernel/copy result mismatch");
    }
    sycl::free(a, first);
    sycl::free(b, second);
    check(trace_finalize());
    trace_statistics statistics;
    check(trace_get_statistics(&statistics));
    if (statistics.gpu_errors || statistics.gpu_correlation_errors || statistics.gpu_dropped_records ||
        statistics.gpu_pending || statistics.gpu_buffer_limit_hits || statistics.gpu_records < 6)
      throw std::runtime_error("GPU capture incomplete or fewer than six operations; inspect manifest");
    std::printf("GPU smoke capture: %lld operations; inspect kernel/transfer lanes and component attribution\n",
                static_cast<long long>(statistics.gpu_records));
    return 0;
  } catch (const std::exception &error) {
    std::fprintf(stderr, "GPU smoke test: %s\n", error.what());
    trace_finalize();
    return 1;
  }
}
