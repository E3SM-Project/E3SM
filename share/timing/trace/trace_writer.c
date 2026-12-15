#define _POSIX_C_SOURCE 200809L
#include "trace_private.h"

#include <errno.h>
#include <fcntl.h>
#include <inttypes.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

static int make_directory(const char *path)
{
  char partial[TRACE_PATH_LENGTH];
  char *cursor;
  struct stat information;
  strcpy(partial, path);
  for (cursor = partial + 1; ; ++cursor) {
    char saved = *cursor;
    if (saved != '/' && saved != '\0')
      continue;
    *cursor = '\0';
    if (mkdir(partial, 0775) != 0 && errno != EEXIST)
      return TRACE_IO;
    if (stat(partial, &information) != 0 || !S_ISDIR(information.st_mode))
      return TRACE_IO;
    *cursor = saved;
    if (!saved)
      return TRACE_SUCCESS;
  }
}

static void write_string(FILE *output, const char *value)
{
  const unsigned char *cursor = (const unsigned char *)value;
  fputc('"', output);
  for (; *cursor; ++cursor) {
    if (*cursor == '"' || *cursor == '\\') {
      fputc('\\', output);
      fputc(*cursor, output);
    } else if (*cursor < 32) {
      fprintf(output, "\\u%04x", (unsigned int)*cursor);
    } else {
      fputc(*cursor, output);
    }
  }
  fputc('"', output);
}

static FILE *open_exclusive(const char *path)
{
  int descriptor = open(path, O_WRONLY | O_CREAT | O_EXCL, 0664);
  FILE *output;
  if (descriptor < 0)
    return NULL;
  output = fdopen(descriptor, "w");
  if (!output) {
    close(descriptor);
    unlink(path);
  }
  return output;
}

static int output_close(FILE *output)
{
  int failed = ferror(output);
  if (fclose(output) != 0)
    failed = 1;
  return failed ? TRACE_IO : TRACE_SUCCESS;
}

static void write_clock_sample(FILE *output, const trace_clock_sample *sample, int recorded)
{
  if (!recorded) {
    fputs("null", output);
    return;
  }
  fprintf(output, "{\"status\":\"%s\",\"local_ns\":%" PRId64 ",\"reference_ns\":%" PRId64
          ",\"offset_ns\":%" PRId64 ",\"uncertainty_ns\":%" PRId64
          ",\"roundtrip_ns\":%" PRId64 ",\"samples\":%d}",
          sample->samples ? "ok" : "failed", sample->local_ns, sample->reference_ns,
          sample->reference_ns - sample->local_ns, sample->uncertainty_ns, sample->roundtrip_ns, sample->samples);
}

static void write_clock(FILE *output, const trace_collector *collector)
{
  int calibrated = collector->clock_startup_recorded && collector->clock_startup.samples > 0;
  int drift_checked = calibrated && collector->clock_final_recorded && collector->clock_final.samples > 0;
  fprintf(output, ",\"clock\":{\"domain\":\"host-monotonic\",\"units\":\"ns\","
          "\"origin_ns\":%" PRId64 ",\"resolution_ns\":%" PRId64 ",\"cross_rank_calibrated\":%s,"
          "\"method\":\"%s\",\"reference_world_rank\":%d,\"driver_size\":%d,"
          "\"exchanges_per_peer\":%d,\"final_check_requested\":%s,\"drift_checked\":%s,\"startup\":",
          collector->origin, collector->resolution, calibrated ? "true" : "false",
          collector->process.driver_rank == 0 ? "identity" : "root-roundtrip-midpoint",
          collector->clock_reference_world_rank, collector->clock_driver_size, TRACE_CLOCK_EXCHANGES,
          collector->config.clock_check_final ? "true" : "false", drift_checked ? "true" : "false");
  write_clock_sample(output, &collector->clock_startup, collector->clock_startup_recorded);
  fputs(",\"final\":", output);
  write_clock_sample(output, &collector->clock_final, collector->clock_final_recorded);
  fputc('}', output);
}

int trace_writer_manifest(trace_collector *collector, int finished)
{
  char temporary[TRACE_PATH_LENGTH];
  int index;
  FILE *output;
  const trace_statistics *statistics = &collector->final_statistics;
  int complete = finished && !statistics->dropped_records && !statistics->context_errors &&
    !statistics->incomplete_spans && !statistics->thread_limit_hits &&
    !statistics->name_limit_hits && !statistics->metadata_limit_hits && !statistics->clock_errors &&
    !statistics->cpu_dropped_records && !statistics->cpu_errors && !statistics->cpu_thread_limit_hits &&
    !statistics->gpu_dropped_records && !statistics->gpu_errors && !statistics->gpu_correlation_errors &&
    !statistics->gpu_pending && !statistics->gpu_buffer_limit_hits;
  int length = snprintf(temporary, sizeof(temporary), "%s.tmp", collector->manifest_path);
  if (length < 0 || (size_t)length >= sizeof(temporary))
    return TRACE_IO;
  output = open_exclusive(finished ? temporary : collector->manifest_path);
  if (!output)
    return TRACE_IO;
  if (!finished)
    collector->manifest_created = 1;
  fprintf(output, "{\"schema\":\"e3sm-resource-trace\",\"version\":%d,\"run_id\":", TRACE_SCHEMA_VERSION);
  write_string(output, collector->process.run_id);
  fprintf(output, ",\"world_rank\":%d,\"driver_rank\":%d,\"driver_instance\":%d,\"hostname\":",
          collector->process.world_rank, collector->process.driver_rank, collector->process.driver_instance);
  write_string(output, collector->hostname);
  fprintf(output, ",\"selected\":%s,\"finished\":%s,\"complete\":%s,\"shard\":",
          collector->selected ? "true" : "false", finished ? "true" : "false", complete ? "true" : "false");
  if (collector->selected) {
    const char *basename = strrchr(collector->shard_path, '/');
    write_string(output, basename ? basename + 1 : collector->shard_path);
  } else {
    fputs("null", output);
  }
  fputs(",\"components\":[", output);
  for (index = 0; index < collector->component_count; ++index) {
    const trace_component_metadata *metadata = &collector->components[index];
    if (index) fputc(',', output);
    fprintf(output, "{\"component_id\":%d,\"slot\":", metadata->component);
    write_string(output, collector->names[metadata->component - 1]);
    fputs(",\"implementation\":", output);
    write_string(output, collector->names[metadata->implementation - 1]);
    fprintf(output, ",\"component_instance\":%d,\"communicator_id\":%d}",
            metadata->instance, metadata->communicator);
  }
  fputs("],\"communicators\":[", output);
  for (index = 0; index < collector->communicator_count; ++index) {
    const trace_communicator_metadata *metadata = &collector->communicators[index];
    if (index) fputc(',', output);
    fprintf(output, "{\"communicator_id\":%d,\"local_rank\":%d,\"size\":%d,\"nthreads\":%d}",
            metadata->id, metadata->local_rank, metadata->size, metadata->nthreads);
  }
  fputc(']', output);
  write_clock(output, collector);
  trace_gpu_manifest(collector, output);
  fputs(",\"cpu_metadata\":{\"platform_support\":", output);
  write_string(output, trace_cpu_platform());
  fprintf(output, ",\"collection\":\"thread-registration\",\"thread_coverage\":\"trace-registered threads\","
          "\"topology_scope\":\"observed logical CPU\",\"affinity_capacity\":%d}", TRACE_CPU_AFFINITY_CAPACITY);
  fprintf(output, ",\"cpu_sampling\":{\"tick_hz\":%" PRId64 ",\"records\":%zu,\"scans\":%" PRId64 ","
          "\"thread_capacity\":%d,\"stack_bytes\":%d,\"identity_domain\":\"procfs\","
          "\"coverage\":\"discovered process-thread lifetimes\"}",
          collector->cpu.tick_hz > 0 ? collector->cpu.tick_hz : 0, collector->cpu.count, collector->cpu.scans,
          TRACE_CPU_THREAD_CAPACITY, collector->cpu.stack_bytes);
  fprintf(output, ",\"configuration\":{\"step_start\":%" PRId64 ",\"step_count\":%" PRId64 ","
          "\"capture_init\":%s,\"capture_final\":%s,\"max_threads\":%d,"
          "\"clock_check_final\":%s,\"detail_limit\":%d,\"buffer_bytes\":%" PRId64 ",\"components\":",
          collector->config.step_start,
          collector->config.step_count, collector->config.capture_init ? "true" : "false",
          collector->config.capture_final ? "true" : "false", collector->config.max_threads,
          collector->config.clock_check_final ? "true" : "false",
          collector->config.detail_limit, collector->config.buffer_bytes);
  write_string(output, collector->config.components);
  fputs(",\"ranks\":", output);
  write_string(output, collector->config.ranks);
  fputs(",\"nodes\":", output);
  write_string(output, collector->config.nodes);
  fprintf(output, ",\"gpu_backend\":\"%s\",\"gpu_buffer_bytes\":%" PRId64,
          collector->config.gpu_backend ? "pti" : "none", collector->config.gpu_buffer_bytes);
  fprintf(output, ",\"cpu_sample_ms\":%d,\"cpu_buffer_bytes\":%" PRId64 ",\"output_dir\":",
          collector->config.cpu_sample_ms, collector->config.cpu_buffer_bytes);
  write_string(output, collector->config.output_dir);
  fprintf(output, "},\"backends\":{\"gptl_observer\":\"%s\",\"cpu_sampler\":\"%s\","
          "\"pti\":\"%s\",\"cupti\":\"unavailable\",\"rocprofiler\":\"unavailable\"},\"statistics\":{"
          "\"records\":%" PRId64 ",\"dropped_records\":%" PRId64 ",\"context_errors\":%" PRId64 ","
          "\"incomplete_spans\":%" PRId64 ",\"thread_limit_hits\":%" PRId64 ","
          "\"name_limit_hits\":%" PRId64 ",\"clock_errors\":%" PRId64 ","
          "\"event_bytes\":%" PRId64 ",\"metadata_bytes\":%" PRId64 ","
          "\"metadata_limit_hits\":%" PRId64 ",\"aggregate_timers\":%" PRId64 ","
          "\"cpu_dropped_records\":%" PRId64 ",\"cpu_errors\":%" PRId64 ","
          "\"cpu_thread_limit_hits\":%" PRId64 ",\"cpu_event_bytes\":%" PRId64 ","
          "\"gpu_records\":%" PRId64 ",\"gpu_dropped_records\":%" PRId64 ",\"gpu_errors\":%" PRId64 ","
          "\"gpu_correlation_errors\":%" PRId64 ",\"gpu_pending\":%" PRId64 ",\"gpu_buffer_limit_hits\":%" PRId64 ","
          "\"gpu_event_bytes\":%" PRId64 ",\"gpu_metadata_bytes\":%" PRId64 "}}\n",
#ifdef E3SM_TRACE_GPTL
          collector->gptl_observer_attached ? "enabled" : "disabled",
#else
          "unavailable",
#endif
          collector->cpu.status ? collector->cpu.status :
          (collector->config.cpu_sample_ms ? "starting" : "disabled"),
          trace_gpu_status(collector),
          statistics->records, statistics->dropped_records, statistics->context_errors,
          statistics->incomplete_spans, statistics->thread_limit_hits, statistics->name_limit_hits,
          statistics->clock_errors, statistics->event_bytes, statistics->metadata_bytes,
          statistics->metadata_limit_hits, statistics->aggregate_timers,
          statistics->cpu_dropped_records, statistics->cpu_errors,
          statistics->cpu_thread_limit_hits, statistics->cpu_event_bytes,
          statistics->gpu_records, statistics->gpu_dropped_records, statistics->gpu_errors,
          statistics->gpu_correlation_errors, statistics->gpu_pending, statistics->gpu_buffer_limit_hits,
          statistics->gpu_event_bytes, statistics->gpu_metadata_bytes);
  if (output_close(output) != TRACE_SUCCESS)
    return TRACE_IO;
  if (finished && rename(temporary, collector->manifest_path) != 0)
    return TRACE_IO;
  return TRACE_SUCCESS;
}

int trace_writer_open(trace_collector *collector)
{
  int length;
  int status;
  length = snprintf(collector->manifest_path, sizeof(collector->manifest_path),
                    "%s/%s.driver%d.rank%06d.manifest.json", collector->config.output_dir,
                    collector->process.run_id, collector->process.driver_instance, collector->process.world_rank);
  if (length < 0 || (size_t)length >= sizeof(collector->manifest_path))
    return TRACE_IO;
  length = snprintf(collector->shard_path, sizeof(collector->shard_path),
                    "%s/%s.driver%d.rank%06d.jsonl", collector->config.output_dir,
                    collector->process.run_id, collector->process.driver_instance, collector->process.world_rank);
  if (length < 0 || (size_t)length >= sizeof(collector->shard_path))
    return TRACE_IO;
  status = make_directory(collector->config.output_dir);
  if (status != TRACE_SUCCESS)
    return status;
  status = trace_writer_manifest(collector, 0);
  if (status != TRACE_SUCCESS)
    goto failed;
  if (!collector->selected)
    return TRACE_SUCCESS;
  collector->output = open_exclusive(collector->shard_path);
  if (!collector->output)
    goto failed;
  collector->shard_created = 1;
  fprintf(collector->output, "{\"kind\":\"capture_start\",\"version\":%d,\"timestamp_ns\":0}\n",
          TRACE_SCHEMA_VERSION);
  if (fflush(collector->output) != 0 || ferror(collector->output)) {
    goto failed;
  }
  return TRACE_SUCCESS;

failed:
  if (collector->output) {
    output_close(collector->output);
    collector->output = NULL;
  }
  if (collector->shard_created)
    unlink(collector->shard_path);
  if (collector->manifest_created)
    unlink(collector->manifest_path);
  return TRACE_IO;
}

static void write_record(FILE *output, const trace_record *record, int thread_id)
{
  fprintf(output, "{\"kind\":\"%s\",\"timestamp_ns\":%" PRId64 ",\"span_id\":%" PRId64 ","
          "\"parent_id\":%" PRId64 ",\"thread_id\":%d,\"name_id\":%d,\"component_id\":%d,"
          "\"component_instance\":%d,\"communicator_id\":%d,\"phase\":%d,\"invocation\":%d,"
          "\"region_kind\":\"%s\",\"gptl_thread_id\":%d,\"step\":%" PRId64 ",\"model_date\":%d,\"model_seconds\":%d,\"flags\":%d}\n",
          record->kind == TRACE_BEGIN ? "span_begin" : record->kind == TRACE_END ? "span_end" : "step",
          record->timestamp,
          record->span, record->parent, thread_id, record->name, record->component,
          record->instance, record->communicator, record->phase, record->invocation,
          record->gptl ? "gptl" : "driver", record->gptl_thread,
          record->step, record->model_date, record->model_seconds, record->flags);
}

static void write_optional_id(FILE *output, int64_t value)
{
  if (value < 0) fputs("null", output);
  else fprintf(output, "%" PRId64, value);
}

static void write_thread(FILE *output, const trace_thread *thread)
{
  const trace_cpu_metadata *cpu = &thread->cpu;
  fprintf(output, "{\"kind\":\"thread\",\"thread_id\":%d,\"os_thread_id\":%" PRId64
          ",\"os_start_ticks\":", thread->id, thread->os_id);
  write_optional_id(output, thread->os_start_ticks);
  fputs(",\"accounting_thread_id\":", output);
  write_optional_id(output, thread->accounting_id);
  fputs(",\"placement\":{\"observation_start_ns\":", output);
  write_optional_id(output, cpu->observation_start);
  fputs(",\"observation_end_ns\":", output);
  write_optional_id(output, cpu->observation_end);
  fputs(",\"logical_cpu\":", output);
  write_optional_id(output, cpu->logical_cpu);
  fputs(",\"core_id\":", output);
  write_optional_id(output, cpu->core);
  fputs(",\"socket_id\":", output);
  write_optional_id(output, cpu->socket);
  fputs(",\"numa_node\":", output);
  write_optional_id(output, cpu->numa);
  fprintf(output, ",\"affinity_status\":\"%s\",\"affinity_total_cpus\":",
          cpu->affinity_status == TRACE_CPU_AVAILABLE ? "available" :
          cpu->affinity_status == TRACE_CPU_TRUNCATED ? "truncated" : "unavailable");
  write_optional_id(output, cpu->affinity_status ? cpu->affinity_count : -1);
  fputs(",\"affinity_cpus\":", output);
  if (!cpu->affinity_status) fputs("null", output);
  else {
    fputc('[', output);
    for (int i = 0; i < cpu->affinity_count && i < TRACE_CPU_AFFINITY_CAPACITY; ++i)
      fprintf(output, "%s%d", i ? "," : "", cpu->affinity[i]);
    fputc(']', output);
  }
  fputs("},\"openmp\":{\"thread_id\":", output);
  write_optional_id(output, cpu->omp_thread);
  fputs(",\"team_size\":", output);
  write_optional_id(output, cpu->omp_team_size);
  fputs(",\"level\":", output);
  write_optional_id(output, cpu->omp_level);
  fputs("}}\n", output);
}

static void write_cpu(FILE *output, const trace_collector *collector)
{
  const trace_cpu_sampler *cpu = &collector->cpu;
  for (int i = 0; i < cpu->thread_count; ++i) {
    const trace_cpu_thread *thread = &cpu->threads[i];
    int host = 0;
    for (int j = 0; j < collector->thread_count; ++j)
      if (collector->threads[j].accounting_id == thread->identity.os_id &&
          collector->threads[j].os_start_ticks == thread->identity.start_ticks)
        host = collector->threads[j].id;
    fprintf(output, "{\"kind\":\"cpu_thread\",\"sample_thread_id\":%d,\"os_thread_id\":%" PRId64
            ",\"os_start_ticks\":%" PRId64 ",\"host_thread_id\":", i + 1,
            thread->identity.os_id, thread->identity.start_ticks);
    write_optional_id(output, host ? host : -1);
    fprintf(output, ",\"sampler\":%s,\"not_seen_in_last_scan\":%s}\n",
            thread->sampler ? "true" : "false", thread->exit_observed ? "true" : "false");
  }
  for (size_t i = 0; i < cpu->count; ++i) {
    const trace_cpu_record *r = &cpu->records[i];
    fprintf(output, "{\"kind\":\"cpu_sample\",\"sample_thread_id\":%d,\"timestamp_ns\":%" PRId64
            ",\"read_start_ns\":%" PRId64 ",\"read_end_ns\":%" PRId64
            ",\"user_ticks\":%" PRId64 ",\"system_ticks\":%" PRId64
            ",\"last_cpu\":%d,\"sampling_window\":%" PRId64 ",\"scan_id\":%" PRId64 "}\n",
            r->sample_thread, r->read_end, r->read_start, r->read_end,
            r->user_ticks, r->system_ticks, r->last_cpu, r->window, r->scan);
  }
}

int trace_writer_finish(trace_collector *collector)
{
  int name_index;
  int thread_index;
  int status;
  FILE *output = collector->output;
  if (output) {
    for (name_index = 0; name_index < collector->name_count; ++name_index) {
      fprintf(output, "{\"kind\":\"name\",\"name_id\":%d,\"value\":", name_index + 1);
      write_string(output, collector->names[name_index]);
      fputs("}\n", output);
    }
    for (thread_index = 0; thread_index < collector->thread_count; ++thread_index) {
      trace_thread *thread = &collector->threads[thread_index];
      size_t record_index;
      write_thread(output, thread);
      for (record_index = 0; record_index < thread->count; ++record_index)
        write_record(output, &thread->records[record_index], thread->id);
    }
    write_cpu(output, collector);
    trace_gpu_write(collector, output);
    fprintf(output, "{\"kind\":\"capture_end\",\"timestamp_ns\":%" PRId64 ","
            "\"dropped_records\":%" PRId64 ",\"incomplete_spans\":%" PRId64 ","
            "\"context_errors\":%" PRId64 "}\n", collector->finish - collector->origin,
            collector->final_statistics.dropped_records, collector->final_statistics.incomplete_spans,
            collector->final_statistics.context_errors);
    status = output_close(output);
    collector->output = NULL;
    if (status != TRACE_SUCCESS)
      return status;
  }
  return trace_writer_manifest(collector, 1);
}
