#ifndef E3SM_TRACE_PRIVATE_H
#define E3SM_TRACE_PRIVATE_H

#include "trace.h"
#include "trace_cpu.h"
#include "trace_gpu.h"
#include <pthread.h>
#include <stdatomic.h>
#include <stdio.h>

enum { TRACE_BEGIN = 1, TRACE_END = 2, TRACE_STEP = 3,
       TRACE_CLIPPED_START = 1, TRACE_CLIPPED_END = 2,
       TRACE_FILTERED_ANCESTRY = 4, TRACE_UNAVAILABLE_ANCESTRY = 8 };

typedef struct {
  int64_t timestamp;
  int64_t span;
  int64_t parent;
  int64_t step;
  int name;
  int component;
  int instance;
  int communicator;
  int phase;
  int invocation;
  int model_date;
  int model_seconds;
  int kind;
  int flags;
  int gptl;
  int gptl_thread;
} trace_record;

typedef struct {
  trace_record begin;
  int recorded;
  int selected;
  int overlapped;
  int callback;
  int uses_context;
  const void *gptl_timer;
  int preserves_clock;
} trace_frame;

typedef struct {
  trace_record *records;
  size_t count;
  size_t capacity;
  int id;
  int64_t os_id;
  trace_cpu_metadata cpu;
  int64_t os_start_ticks; /* -1 unless requested sampling can identify this lifetime. */
  int64_t accounting_id; /* procfs TID can differ from gettid() in a PID namespace. */
  pthread_t owner;
  int depth;
  trace_frame stack[TRACE_CONTEXT_DEPTH];
  trace_statistics statistics;
  /* Accessed only under context_lock; never inspect another thread's stack. */
  int callback_depth;
  trace_context callback_context;
} trace_thread;

typedef struct {
  int component;
  int implementation;
  int instance;
  int communicator;
} trace_component_metadata;

typedef struct {
  int id;
  int local_rank;
  int size;
  int nthreads;
} trace_communicator_metadata;

enum { TRACE_CPU_THREAD_CAPACITY = 4096, TRACE_CPU_STACK_BYTES = 256 * 1024 };
typedef struct {
  int64_t read_start;
  int64_t read_end;
  int64_t user_ticks;
  int64_t system_ticks;
  int64_t window;
  int64_t scan;
  int sample_thread;
  int last_cpu;
} trace_cpu_record;

typedef struct {
  trace_cpu_stat identity;
  int64_t last_scan;
  int sampler;
  int exit_observed;
} trace_cpu_thread;

typedef struct {
  trace_cpu_record *records;
  trace_cpu_thread *threads;
  size_t count, capacity;
  int thread_count;
  int64_t scans;
  int64_t tick_hz;
  const char *status;
  pthread_t worker;
  pthread_mutex_t lock;
  pthread_cond_t wake;
  int started;
  int stack_bytes;
  int stop;
  atomic_llong window;
  atomic_llong dropped_records;
  atomic_llong errors;
  atomic_llong thread_limit_hits;
} trace_cpu_sampler;

typedef struct {
  trace_config config;
  trace_process process;
  char hostname[TRACE_NAME_LENGTH];
  char (*names)[TRACE_NAME_LENGTH];
  atomic_int name_count;
  trace_component_metadata *components;
  trace_communicator_metadata *communicators;
  int component_count;
  int communicator_count;
  trace_thread *threads;
  int thread_count;
  int active_callbacks;
  trace_context current_callback;
  trace_record *records;
  size_t record_count;
  int64_t origin;
  int64_t resolution;
  int64_t finish;
  int64_t metadata_bytes;
  int selected;
  uint64_t generation;
  atomic_llong next_span;
  atomic_llong step;
  atomic_int phase;
  atomic_int model_date;
  atomic_int model_seconds;
  atomic_llong thread_limit_hits;
  atomic_llong name_limit_hits;
  atomic_llong metadata_limit_hits;
  atomic_llong clock_errors;
  atomic_llong aggregate_timers;
  int debug_context;
  atomic_int debug_context_reports;
  int gptl_observer_attached;
  int clock_reference_world_rank;
  int clock_driver_size;
  int clock_startup_recorded;
  int clock_final_recorded;
  trace_clock_sample clock_startup;
  trace_clock_sample clock_final;
  FILE *output;
  int manifest_created;
  int shard_created;
  char shard_path[TRACE_PATH_LENGTH];
  char manifest_path[TRACE_PATH_LENGTH];
  trace_statistics final_statistics;
  trace_cpu_sampler cpu;
  trace_gpu_state *gpu;
  int gpu_init_error;
} trace_collector;

int trace_writer_open(trace_collector *collector);
int trace_writer_finish(trace_collector *collector);
int trace_writer_manifest(trace_collector *collector, int finished);
void trace_cpu_start(trace_collector *collector);
void trace_cpu_stop(trace_collector *collector);
void trace_cpu_window(trace_collector *collector, int active);

#endif
