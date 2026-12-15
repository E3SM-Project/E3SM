# Component Resource Tracing

Component resource tracing will capture when E3SM components execute, how their
execution overlaps, and what CPU and GPU activity can be observed during those
intervals. Existing GPTL summaries will continue to report aggregate timing.

## Implementation status

The bounded collector, JSONL writer, C interface, Fortran bindings, namelist
controls, and driver callback instrumentation are implemented. Both drivers also
record coupler run phases, component exchange work, implementation identities,
and local communicator membership. Callback context publication and worker
snapshot/propagation APIs, opt-in GPTL observer hooks, and startup clock
calibration are implemented. Offline merge, inclusive timing tables, and Chrome
Trace Event JSON export are available. Thread registration now records CPU
placement metadata (checkpoint 5a). Opt-in Linux scheduled CPU-time sampling,
viewer counters, and a CPU accounting summary are implemented (checkpoint 5b).
An opt-in Intel PTI GPU 0.17.0 adapter and GPU viewer lanes are implemented;
Intel GPU hardware validation is pending. AMD and NVIDIA adapters remain
unimplemented.

The initial implementation targets coupled MCT and MOAB runs using
repository-built GPTL. Standalone tracing and support for unmodified preinstalled
GPTL are deferred. Component callback spans are the first timing deliverable;
actual GPU kernel and transfer intervals use optional vendor activity backends. The build facts below describe the current source
tree. A two-rank MOAB F2010-SCREAMv1 case built and ran successfully with Intel
oneAPI 2025.2. Its initial callback capture contained five coupling steps and
19 paired spans per rank, with no reported collector loss. The user subsequently
reported successful coupled rebuilds/runs through checkpoint 2b (coupler phases,
metadata, and worker context), checkpoint 3 (GPTL detail), and checkpoint 4a
(clock calibration). MCT coupled validation remains pending.

## Portable output

The primary capture format is versioned JSON Lines (`.jsonl`). Each participating
rank writes buffered records to its own shard. A manifest identifies the shards,
run and driver instances, resource metadata, clock calibration, configuration,
and capture completeness.

Offline processing merges new calibrated captures and produces inclusive timing
tables without a viewer installation. The optional exporter writes Chrome Trace
Event JSON for Perfetto or other compatible viewers on an analysis machine.
E3SM execution has no dependency on Perfetto. Broader resource summaries,
including `summary.json`, follow in checkpoint 7. A future compact format can
retain the same logical schema if JSON serialization or file size becomes limiting.

gprof can provide complementary function-level CPU profiling. Its aggregate
profile does not provide the cross-rank timeline or asynchronous GPU activity
needed to determine component overlap and resource gaps.

### CPU placement metadata

With `trace_enable = .true.`, each selected rank records one placement snapshot
when a host thread first enters the collector. This requires no additional
namelist setting. Disabled tracing performs no CPU metadata queries. There is
no sampler or periodic topology polling in checkpoint 5a.

The `thread` record in a raw shard contains the collector and OS thread IDs,
plus `placement` and `openmp` objects. Offline merge preserves these objects in
`thread_metadata`; viewer export writes them as `e3sm_thread_metadata` on the
original host-thread track. For example, inspect the raw metadata without a
viewer:

```bash
python3 - /path/to/trace/RUN.driver1.rank000000.jsonl <<'PY'
import json
import sys
with open(sys.argv[1]) as shard:
    for line in shard:
        record = json.loads(line)
        if record['kind'] == 'thread':
            print(json.dumps(record, indent=2))
PY
```

| Field | Meaning |
| --- | --- |
| `placement.observation_start_ns`, `observation_end_ns` | Bounds of the registration query in the host clock domain |
| `placement.logical_cpu` | Linux logical CPU observed during that query |
| `placement.core_id`, `socket_id`, `numa_node` | Available sysfs topology IDs for that observed logical CPU |
| `placement.affinity_cpus` | Sorted logical CPUs on which this thread is permitted to run |
| `placement.affinity_status` | `available`, `truncated`, or `unavailable` |
| `placement.affinity_total_cpus` | Number of permitted CPUs returned by the affinity query, or null |
| `openmp.thread_id`, `team_size`, `level` | OpenMP team-local identity and nesting level at registration, or null when not compiled with OpenMP |

Raw observation bounds are integer nanoseconds relative to the rank's clock
origin. Merge maps them to its calibrated reference clock, and viewer metadata
retains those normalized nanoseconds. Unknown IDs and failed queries are null.
The manifest's `cpu_metadata` object declares platform support, registration
coverage, topology scope, and the affinity-list capacity.

Affinity describes permission. The logical CPU is one placement observation;
these fields do not establish continuous execution on a core. Threads can
migrate or change affinity after registration, and a thread can enter a
different OpenMP team later. Core IDs are scoped to their socket and hostname;
NUMA IDs are scoped to the hostname. Topology describes only the observed CPU,
not every CPU in the affinity list. Host-thread tracks retain their original IDs.

Linux uses `sched_getcpu`, `sched_getaffinity`, and available
`/sys/devices/system/cpu` metadata. The bounded query supports masks up to eight
native `cpu_set_t` sizes (8192 logical CPU IDs with the usual Linux headers),
and stores at most 1024 permitted IDs per thread. Larger lists carry
`affinity_status: truncated` and their original count. A kernel mask exceeding
the query capacity leaves affinity unavailable. Missing sysfs interfaces leave
only the affected topology fields null. Other platforms report
`platform_support: unavailable` and null Linux placement fields; OS thread IDs
and OpenMP metadata remain subject to their existing availability.

Collection uses the existing bounded thread slots; it adds no event records or
background threads. Metadata storage is included in `metadata_bytes`. System
queries and sysfs reads occur only during first registration. Later span calls
use the existing event path. Threads that exit retain their snapshot and ID;
new lifetimes consume distinct slots even when OS or pthread IDs are reused.
Only trace-registered threads are covered by registration snapshots. The sampler
below discovers other process threads independently. A complete
span capture can still have unavailable or truncated placement information.

Checkpoint 5a tests cover single-CPU worker affinity, different placements across
sequential worker lifetimes, inherited callback ancestry, OpenMP team identity,
missing/invalid topology files, and a compiled portable fallback. Export tests
preserve unavailable/truncated capabilities and check cross-rank mapping of
observation bounds. The ten GNU isolated and fourteen Intel Classic 2021.6
shared-timing suites passed, with the new CPU fixture rerun after corrections.
GNU exercises OpenMP registration; the Intel build is configured without
OpenMP. Strict GNU compilation checks also passed. Coupled-case placement
validation and overhead measurements remain pending.

### Scheduled CPU-time sampling

Sampling is disabled by default, including when span tracing is enabled. To
capture scheduled CPU accounting, add these settings to `user_nl_cpl`:

```fortran
trace_enable = .true.
trace_cpu_sample_ms = 100
trace_cpu_buffer_bytes = 8388608
```

Rebuild the updated shared timing library and driver with `./case.build`, then
run the case with `./case.submit`. The existing step, initialization/finalization,
rank, and node selections apply. A positive interval starts one sampler on each
selected rank. Zero creates no sampler and performs no task-accounting queries.
GPTL detail remains independently controlled by `trace_detail_limit`.

The Linux sampler reads `/proc/self/task/*/stat` during selected windows. It
discovers process threads whether or not they enter GPTL or the collector.
Each accounting lifetime uses a procfs thread ID and its start-time ticks; a
reused ID with a different start time receives a new sample-thread ID. Collector
thread metadata retains the syscall OS ID and records `accounting_thread_id`
and `os_start_ticks` when sampling can identify it. Procfs IDs can differ from
syscall IDs in a PID namespace. Matching uses the procfs lifetime, preserving
both identity domains. The sampler identifies its own lifetime the same way.

CPU samples preserve cumulative user and system accounting ticks, the kernel's
`tick_hz`, and monotonic read bounds. This measures scheduled CPU time, including
user and system execution. Elapsed component spans can also include waiting.
Requested intervals can be shorter than the accounting resolution, and actual
polls can be delayed by scheduling or the time needed to read all threads. A
100 ms interval is a useful first capture; the manifest reports actual scans
and retained records. `last_cpu` is the last assigned logical CPU reported by
procfs, rather than a continuous record of execution on that CPU. Registration
affinity/topology snapshots remain separate.

Export the new capture or write a CPU accounting summary with ordinary Python:

```bash
python3 share/timing/trace/trace_export.py /path/to/trace -o timeline-cpu.json
python3 share/timing/trace/trace_cpu_summary.py /path/to/trace -o cpu_summary.json
```

Both accept `--run-id`, `--driver-instance`, and `--temp-dir`, and refuse to
overwrite an existing output file. `cpu_summary.json` uses schema
`e3sm-cpu-summary`, version 1. The broader resource `summary.json` remains
checkpoint 7 work. Merge preserves normalized CPU observations and their
lifetime metadata; the existing inclusive timing table continues to summarize
elapsed spans.

Viewer export adds CPU accounting tracks, separate from host spans and crossing
GPTL display tracks. `e3sm_cpu_track` metadata links each track to its sample
lifetime, optional collector thread, and sampler flag. **Scheduled CPU %**
counters show the average scheduled time over the preceding paired observation
interval, with detailed **CPU accounting interval** markers. Baselines and gaps
produce markers without inventing a counter value. Counter curves display
sparse interval averages; they do not establish continuous core activity or
exact sleep/wake times. Quantization can briefly produce values above 100%.

The analysis pairs consecutive retained scans of the same lifetime and sampling
window. It does not interpolate across missing observations or proportionally
clip CPU accounting at a window boundary. Component attribution requires a
registered thread and a component context containing the entire read guard.
Overlapping different component contexts produce `mixed`; unregistered threads,
missing contexts, filtered component coverage, or capture loss produce `unknown`.
An unknown-context GPTL ancestor does not override a trustworthy component
scope it fully encloses. Uncertain scopes nested inside or partially overlapping
that component scope still prevent attribution, even when they enclose a
known child timer.
Explicit driver scopes can contribute `cpl` accounting. Component attribution
is an estimate limited by accounting quantization and read uncertainty.

Each rank's summary contains thread metadata, retained sample and paired
interval counts, baseline/gap counts, and metrics grouped by attribution.
Metrics report `scheduled_cpu_ticks`, `tick_hz`, integer `scheduled_cpu_ns`,
display `scheduled_cpu_seconds`, `sampled_elapsed_ns`, interval counts, and
conservative sums of quantization/read uncertainties. Ticks are retained for
exact accounting; nanoseconds use integer conversion and seconds use floating
point. Per-rank component totals sum measured thread accounting and exclude
the sampler, whose metrics remain visible on its own thread. Summed elapsed
coverage across threads is thread-nanoseconds, not a rank's wall-clock duration.
Missing metrics mean accounting was not established, rather than zero CPU use.

The sample-record budget defaults to a separate 8 MiB per selected rank,
rounded down to whole records. It preserves the existing span-buffer capacity.
Sampler metadata is bounded to 4096 discovered lifetimes per rank, including
the sampler, and its requested stack size is 256 KiB. `cpu_event_bytes` reports
allocated sample storage; sampler metadata and requested stack storage are
included in `metadata_bytes`. These figures do not measure total process
memory or thread-library caches. Overflow drops new samples without flushing
or changing model synchronization. `cpu_dropped_records`, `cpu_errors`, and
`cpu_thread_limit_hits` remain visible outside discardable sample storage and
make the final manifest incomplete. An unavailable or failed requested backend
also reports an error; ordinary span collection continues.

Only threads observed at polls are covered. Entirely unseen short-lived threads,
the period before a lifetime's first observation, and its window/exit tails
remain unmeasured. `not_seen_in_last_scan` reports that a lifetime was not read
in the last selected scan; it does not provide an exact exit time. No task scans
occur outside selected windows. Finalization stops and joins the sampler before
writing its records, without MPI calls or device fences.

Checkpoint 5b passed all twelve GNU isolated and sixteen Intel Classic 2021.6
shared-timing CTest suites. Tests exercise busy and sleeping workers, unregistered
thread discovery, sampler identification, PID-namespace matching, separate
windows, overflow, disabled/excluded/unavailable collection, and deterministic
CPU attribution/precision checks. Both driver namelist paths and the C/Fortran
configuration layout passed their checks. A subsequent two-rank coupled CPU
capture on Dane completed without loss: each rank retained 740 observations,
and corrected offline analysis recovered atmosphere attribution. Real-viewer
validation, broader multi-rank configuration distribution, and overhead signoff
remain pending.

### Intel GPU activity tracing (initial Aurora backend)

Intel PTI GPU 0.17.0 is the initial Intel backend. Aurora's supplied module
pairs this release with oneAPI 2026.1.0. The adapter targets the experimental
synchronous GPU-operation callback API in that release. Both headers and the
runtime library must report exactly 0.17.0. Other releases need an explicit
compatibility review. AMD support for Tuolumne/Frontier and NVIDIA support for
Perlmutter follow separately.

GPU profiling defaults to disabled at build time and in the namelist. Loading a
PTI module alone does not enable profiling. New Aurora `intelgpu`/`mpich` cases
have an opt-in `E3SM_TRACE_PTI_GPU` setting, defaulting to `FALSE`. In the case
directory, set it before `case.setup` and the first build:

```bash
./xmlchange E3SM_TRACE_PTI_GPU=TRUE
./case.setup
./case.build
```

Aurora's machine configuration then selects `oneapi/release/2026.1.0`,
`mpich/prd/5.0.0.aurora_test.87e2045`, and `pti-gpu/0.17.0` for builds and runs.
It supplies `E3SM_TRACE_PTI_GPU=ON` to enable the adapter and sets
`ZE_ENABLE_TRACING_LAYER=1` in CIME's launched environment. No manual module
load, CMake edit, or exported tracing variable is needed for these cases.
Ordinary cases retain oneAPI 2025.3.1 and MPI `.51a9474`, build with the adapter
disabled, and unset the Level Zero tracing variable.

The case setting prepares the build/run environment; the namelist settings below
still activate collection and choose capture windows. The tracing layer remains
enabled for this profiling case even if collection is disabled in the namelist.
For an ordinary run without that layer, use a case with the case setting `FALSE`.

This setting changes the compiler/MPI stack, so use independent executable and
shared-library build directories for profiling cases. Changing an already-built
case requires rebuilding all shared libraries and the model, rather than only
rebuilding GPTL or a component. CIME detects changes to the locked `env_build.xml`;
the GPTL build also rejects a shared cache built with the opposite PTI setting.
Machine settings and macros are copied into cases: existing cases do not acquire
new source configuration automatically.

For unmanaged builds on other Intel systems, load `pti-gpu/0.17.0` in a matching
compiler environment and enable the adapter explicitly in the case's
`cmake_macros/universal.cmake`:

```cmake
set(GPTL_ENABLE_PTI_GPU ON CACHE BOOL "Build Intel GPU trace adapter" FORCE)
```

The build discovers `pti/pti_callback.h` and `libpti_view` using `PTI_GPU_ROOT`
and normal CMake search paths. `PTI_GPU_INCLUDE_DIR` and `PTI_GPU_LIBRARY` can
supply explicit paths. The adapter loads the configured library dynamically
only when profiling is requested; ordinary runs do not load PTI. The model's
component-trace link setup supplies the platform's dynamic-loader dependency.
For a fresh shared-timing build, `E3SM_TRACE_PTI_GPU=ON` can initialize the
CMake option instead; existing cache values take precedence over that environment
variable. A missing library, incompatible version, or driver error is reported
as unavailable/failed GPU collection, with ordinary host spans still collected.

Set these controls in `user_nl_cpl`:

```fortran
trace_enable = .true.
trace_gpu_backend = 'pti'
trace_gpu_buffer_bytes = 67108864
```

For unmanaged builds, set `ZE_ENABLE_TRACING_LAYER=1` in the launched process
environment before MPI or SYCL initializes Level Zero. Ensure the PTI module
and its runtime dependencies remain available in that environment. No new
machine defaults or SCORPIO changes are introduced. `trace_gpu_backend='none'`
creates no GPU buffers and makes no PTI calls.

When requested on selected ranks, PTI stays enabled from collector startup
through shutdown. All GPU launches incur tracing/correlation work, including
outside capture windows. The adapter retains activity associated with launches
in the selected initialization, run-step, or finalization windows and component
filters. Closing a window does not disable PTI or erase pending launch context.
Asynchronous activity is not clipped to the host callback or capture-window end.
If launch identity is unavailable, an operation appended in an observed capture
window can be retained with unknown ownership; the delivery thread never supplies
component attribution. This also exposes delivery that precedes launch
notification instead of inventing a context.

Launch snapshots preserve component, instance, communicator, step/model time,
invocation, flags, and the nearest retained span token. Worker launches inherit
an unambiguous active callback when no local timer context exists. Multiple
active callbacks remain unknown/ambiguous. The initial adapter correlates append
notifications with kernel/memory operation IDs and correlation IDs. Command-list
replay, mutable lists, and graph behavior need hardware validation; the PTI
header marks the separate dispatch domain unimplemented. Unmatched operations
and selected launches still pending at shutdown are reported explicitly.

The adapter records kernel execution, memory copies, memory fills, and peer
copies. It registers the collector's monotonic timestamp callback with PTI,
which performs device-to-host timestamp conversion. PTI's device conversion
uncertainty is not exposed by these headers and is recorded as `null`, never
zero. Cross-rank calibration is subsequently applied by the offline reader.
Tiny apparent overlaps/order differences cannot establish execution order when
device-clock mapping uncertainty is unknown. Missing/invalid execution timestamps
are errors, not zero-duration fabricated activity.

Each selected rank has a separate 64 MiB normalized activity budget, rounded
down to whole records. `gpu_event_bytes` reports that allocation. The pending
launch registry has 65536 slots; its hash table and state are included in
`gpu_metadata_bytes`. PTI receives at most 128 delivery buffers of 64 KiB each
(8 MiB), reported separately in `gpu_collection.delivery_buffer_bytes`. A pool
of 8192 concurrent launch snapshots is allocated only for requested profiling
and reported in `gpu_collection.launch_snapshot_bytes`; open launch callbacks
at shutdown are errors. PTI's
own internal allocations are not measured or bounded by these figures. Because
PTI has no unregister API for its process-wide clock/buffer callbacks, the
delivery/snapshot pools and loaded library remain alive until process exit; collector
references are detached and in-flight callbacks drained before collector memory
is released. Buffer-request exhaustion is reported and returns an empty buffer
to PTI; the vendor library's response to that condition still needs hardware
validation. Activity overflow drops new GPU records without consuming span or
CPU-sample storage.

`gpu_dropped_records`, `gpu_errors`, `gpu_correlation_errors`, `gpu_pending`, and
`gpu_buffer_limit_hits` make the capture incomplete. `gpu_records` counts retained
GPU operations separately from host records. GPU-specific loss does not erase
otherwise valid CPU component attribution; capture-wide/context loss still does.
`gpu_collection` also reports loader status, runtime version, and the first/last
PTI error codes to distinguish version, symbol, and driver failures. Shutdown
flushes PTI records and disables its views/subscriber. The adapter adds
no MPI collectives or explicit device synchronization to model execution.
PTI instrumentation overhead and vendor flushing behavior require measurement.

The normal `trace_export.py` command now emits GPU activity lanes. Devices sharing
hostname/vendor/PCI address share a viewer process; reported UUIDs are retained
for distinguishing device views. Without PCI information, the UUID identifies
a reported device, with physical/tile hierarchy explicitly unavailable. Queue
handles are process-local, so each track also includes its originating rank
and identity domain. A missing backend handle falls back to an available SYCL
queue ID; otherwise the queue is explicitly unknown.
Overlapping intervals get separate lanes. Peer copies appear once on their
source-device track, retaining the destination identity to avoid double counting.
Unsigned 64-bit operation, correlation, queue, and byte fields are decimal
strings, preserving their identity in JavaScript viewers. Kernel/API display
names retain at most 255 bytes without cutting UTF-8 sequences;
`name_truncated=true` identifies shortened labels. Truncated names must not be
used as unique kernel identities. Component context and operation IDs remain
separate from these labels.

#### Manual Aurora GPU smoke test

This test requires an allocated Aurora GPU node. It creates two SYCL queues,
launches work under atmosphere/ocean contexts (including an unregistered worker),
and verifies kernel/copy results. Its explicit waits are confined to the test.
It is not run automatically by CTest. From the source root, choose a writable
build directory outside the source tree and run:

```bash
module load pti-gpu/0.17.0
cmake -S share/timing/trace/tests -B /path/to/pti-smoke-build \
  -DCMAKE_C_COMPILER=icx -DCMAKE_Fortran_COMPILER=ifx \
  -DCMAKE_CXX_COMPILER=icpx -DGPTL_ENABLE_PTI_GPU=ON \
  -DGPTL_BUILD_PTI_SMOKE=ON
cmake --build /path/to/pti-smoke-build -j 8
ZE_ENABLE_TRACING_LAYER=1 /path/to/pti-smoke-build/trace_pti_sycl_smoke \
  /path/to/new-smoke-trace
python3 share/timing/trace/trace_export.py /path/to/new-smoke-trace \
  -o /path/to/new-smoke-timeline.json
```

Check `backends.pti="enabled"`, `complete=true`, at least six GPU operations,
and zero GPU loss/pending counters. Inspect real kernel/transfer intervals,
atmosphere/ocean attribution, worker inheritance, and separate queue tracks.
Actual overlap depends on scheduling and must not be assumed. Then validate
an existing coupled case and compare identical runs with profiling disabled
and enabled for runtime, memory, output size, and record loss. Multi-rank shared
devices, transfers, graph/replay behavior, and deliberate overflow remain
additional hardware validation tasks.

Local checks compile a deterministic provider against the supplied PTI headers
and exercise delayed delivery, worker inheritance, copy/fill/peer records,
unknown correlation, disabled/excluded paths, backend failures, and bounded
storage. `PTI_GPU_TEST_INCLUDE_DIR=/path/to/include` enables this CTest check
without installing a GPU driver or copying vendor headers into the repository.
These checks do not establish real GPU timing, driver compatibility, or overhead.

### Merge, summarize, and visualize a capture

Use Python 3.6 or newer with its standard-library `sqlite3` module. These commands
run offline on the model system or on an analysis machine with a copy of the
trace directory. No model rebuild, MPI launcher, or installed viewer is required:

```bash
python3 share/timing/trace/trace_merge.py summary /path/to/trace -o timings.tsv
python3 share/timing/trace/trace_merge.py merge /path/to/trace -o merged.jsonl
python3 share/timing/trace/trace_export.py /path/to/trace -o timeline.json
```

The exporter shows progress automatically when stderr is a terminal. It reports
capture loading, host/CPU/GPU track preparation, publication, and a progress bar
for writing normalized timeline records. Percentages apply to the current phase,
not the entire export; phases without a known total show elapsed time. Manifest
discovery and reading also show the number read and the average rate in manifests
per second, so a large capture's progress is visible before its total is known.
Counts include every manifest inspected in the directory, including other runs.
Regular updates are limited to once per second, with immediate phase/rank changes.
Counts are collected during processing without an extra scan of the trace.
Progress goes to stderr and does not change the JSON or capture-quality warnings.

Use `--no-progress` to disable the display, or `--progress` to force progress
messages when stderr is redirected to a log:

```bash
python3 share/timing/trace/trace_export.py /path/to/trace -o timeline.json --no-progress
```

Open `timeline.json` in a Chrome Trace Event compatible viewer. For example,
visit [ui.perfetto.dev](https://ui.perfetto.dev) on an analysis machine, choose
**Open trace file**, and select the exported file. Expand the rank and host-thread
tracks and zoom into the recorded steps. Component callbacks and GPTL timers
appear as named intervals with their component, phase, invocation, model time,
and parent span IDs available in event arguments. GPTL detail requires the
capture's opt-in `trace_detail_limit` setting; export cannot recover unrecorded
timers. The **Capture quality and clock** track displays calibration and loss
markers. Actual GPU kernel/transfer intervals require an enabled vendor backend;
the Intel implementation is described above.

GPTL timers involved in crossing intervals use separate display tracks labeled
`Host thread N / GPTL TIMER / lane L`. Other timers and driver spans keep their
normal host-thread layout. Crossings are detected on each host thread after
capture-window clipping using an indexed sweep in the temporary database. All
captured invocations of an affected timer share its display track where their
lifetimes permit; simultaneous intervals with the same name use additional
lanes. Nested intervals with equal start times place the longer interval first.

The `e3sm_gptl_track` metadata identifies each display lane's original collector
and OS thread IDs, timer name/ID, and lane number. Viewer track IDs are distinct
from host-thread IDs; event arguments preserve the original `thread_id`,
span/parent IDs, timestamps, durations, and component context. Lane count does
not measure CPU parallelism. Parent IDs describe launch ancestry even when a
timer outlives its parent. Merged JSONL and inclusive timing tables retain their
existing format and results. This layout change is an offline exporter update.

If the directory contains several runs or driver instances, specify both selectors:

```bash
python3 share/timing/trace/trace_export.py /path/to/trace \
  --run-id LID_YOUR_RUN --driver-instance 1 -o timeline.json
```

The merge and summary commands accept the same selectors. An ambiguous selection
lists available run/instance identities and exits with an error. Each command
handles one driver clock domain; separate driver communicators cannot be aligned
using their independent startup calibrations. Keep all manifests for that domain,
including excluded ranks and the reference rank, beside the selected shards.

Processing streams JSONL into a temporary SQLite database to pair endpoints,
resolve metadata, and order events. It uses a 4 MiB database page cache and
disk-backed sorting; Python does not retain the full capture or all open spans.
Disk usage grows with capture size and can exceed the input size. Supply
`--temp-dir /path/to/scratch` to place the database on suitable scratch storage.
Output files must be new: the commands refuse to overwrite files and publish
file output only after successful processing. Without `-o`, merge and summary
write to standard output. Primary captures remain unchanged.

`timings.tsv` reports span counts, incomplete counts, and inclusive integer
nanoseconds grouped by world rank, component slot/instance, exact timer name,
driver/GPTL region kind, and phase (1 init, 2 run, 3 final). String columns use
JSON quoting so tabs, newlines, and quotation marks cannot split table rows.
Convert `inclusive_ns` to seconds by dividing by 1,000,000,000. Nested timers and
recursive invocations overlap; summing rows does not give exclusive time or CPU
utilization. Missing endpoints and unresolved clipping boundaries contribute
incomplete counts but no invented duration. Broader overlap and resource metrics
remain checkpoint 7 work.

`merged.jsonl` begins with a version-1 `e3sm-resource-trace-merged` header, followed
by rank manifests and host-thread metadata, then time-ordered normalized events,
and a `merge_end` quality count. Events retain observed endpoints, span/parent
identities, context flags, and component/timer names. Paired spans have
`timestamp_ns` and `duration_ns`; incomplete spans have null duration. Times use
the startup offset and a common zero equal to the minimum mapped origin among
the supplied rank manifests. `reference_origin_ns` records that zero in the
reference clock domain. Integer arithmetic precedes all unit conversion. Viewer
`ts` and `dur` numbers use exact decimal microseconds; viewers may apply their
own floating-point precision limits. Raw integer nanoseconds remain in arguments
and in merged JSONL.

Run-phase spans are clipped to recorded `step_start` and
`step_start + step_count` boundaries where available. Flags 1/2 identify endpoints
outside the window. A fully observed span outside those boundaries has an empty
intersection: zero duration and `outside_window: true`, with observed endpoints
preserved. If a required boundary is missing, the observed endpoints
remain available and the span is marked incomplete. Init/final phase crossings
without a recorded boundary are likewise incomplete. Future GPU activity must
use independent physical-device and stream/queue tracks, identified by backend,
device, and stream/queue rather than host-thread IDs; it must preserve launch
context and clip to the capture window without clipping to enclosing host spans.
The current reader rejects unknown record kinds so a future backend cannot be
silently discarded by an older exporter.

Missing rank manifests, missing shards, unfinished captures, collector loss,
unpaired spans, an unavailable final capture-clock timestamp, and unavailable
requested final calibration produce warnings on
standard error and visible quality markers. Markers describe reported loss, not
its exact occurrence time. Successful output still exits zero when these gaps
are reported; inspect the warnings and `merge_end.complete` before analysis.
Malformed records, duplicate IDs, unsupported versions/units, inconsistent clock
domains, truncated JSONL lines, and failed startup calibration exit with status 2.
No compatibility option for earlier uncalibrated development captures is provided.

Clock uncertainty applies at startup calibration, not as a guaranteed whole-run
error bound. Optional final samples retain their uncertainty and endpoint drift
in rank metadata; the exporter does not interpolate clock drift. Overlap shorter
than the participating clocks' uncertainty cannot establish execution ordering.

Offline tests cover controlled two-rank overlap, nesting and thread identity,
clipping and missing boundaries, excluded reference ranks, selection, clock/loss
markers, malformed inputs, integer precision, and bounded Python memory on a
larger shard. All eight GNU isolated CTest suites pass. Driver integration tests
merge/export compiled runtime output with GPTL detail and coupler phases using
both GNU serial MPI and Intel Classic/MVAPICH2 builds. A checkpoint-4b synthetic
10,000-span benchmark on dane1 processed a 6.3 MB shard in about 0.65 seconds and
wrote 6.1 MB of viewer JSON in about 0.17 seconds, using a 13.3 MB temporary
database. These offline measurements do not establish runtime capture overhead
or performance at scale. Visual importer checks on a real calibrated coupled
capture and performance measurements at scale remain to be completed.

Viewer track tests verify separate crossing-timer lanes, normal nested and
touching intervals, stable tracks across invocations, repeated export, original
host metadata, and exact timing/context preservation. A compiled GPTL adapter
test also exports actual crossing records. The three Intel exporter CTest suites
pass with this layout; the existing larger-shard test still checks bounded
Python memory during export.

### Diagnosing context errors

The exporter reports the collector's `context_errors` count and
`complete: false` without changing the primary capture. A context error can arise
from a span nesting mismatch, invalid propagated context, exhausted context
depth, GPTL stop/name-registration failure, or GPTL reset/finalize with open
timers. Counts alone do not identify affected timers; errors can also involve
context omitted by capture-window or timer-depth selection.

To diagnose a run, rebuild the case with the updated shared timing library and
enable the environment switch for one rerun from the case directory:

```bash
./case.build
export E3SM_TRACE_DEBUG_CONTEXT=1
./case.submit
```

Keep tracing enabled and retain the existing capture settings. The switch is
read at collector initialization and must reach the launched MPI ranks. Each
enabled rank prints `E3SM_TRACE_DEBUG_CONTEXT enabled` on standard error; look for
these lines in `e3sm.log` to verify propagation through the launcher or batch
environment. Values other than the exact string `1` leave diagnostics disabled.
Disabled tracing never enables diagnostics. After the diagnostic run, use
`unset E3SM_TRACE_DEBUG_CONTEXT` in the submission environment.

On each context failure, the collector can emit a single JSON diagnostic line
prefixed `E3SM_TRACE_CONTEXT`. It includes world rank, driver instance, collector
thread, current phase/step, reason, expected span/name where available, and the
last eight stack entries before recovery. Entries record span/parent IDs, timer
name, component instance, phase/step, flags, GPTL thread ID, and whether the frame
was selected and recorded. Timer names are escaped to keep each report on one
line. The stack includes unexported context; `omitted_frames` describes truncation
to the last eight entries. Missing timer identities are labeled `<unknown>`.

Output is capped at 16 error reports per rank per collector initialization,
shared across producer threads. The final permitted report has
`limit_reached: true`; later errors still increment the ordinary loss counter.
Diagnostics remain off by default. Enabled diagnostic output adds work only at
startup and on error paths, and does not change span ordering, error recovery,
GPTL accounting, or capture-completeness rules. Compare the reports with the
model log before choosing a fix; paired exported spans alone cannot establish
that unrecorded timer context was correct.

Diagnostic tests verify silent defaults and disabled capture, named nesting and
lifecycle failures, escaping, stack truncation, unchanged loss counts, and the
shared report limit across OpenMP producer threads. GNU and Intel GPTL suites
pass with these checks.

The EAMxx driver checks whether cleanup is needed before starting its
`EAMxx::finalize` timer. Repeated finalization, including the destructor's cleanup
call, therefore leaves existing timer state unchanged. The `ad_finalize_noop`
unit test exercises that behavior. The tracing adapter also preserves GPTL
intervals with crossing stop order; SCORPIO source and its submodule revision
remain unchanged.

## Build ownership

### Coupled MCT and MOAB builds

Both drivers use the shared timing library built from `share/timing/`:

1. `cime_config/config_files.xml` maps the `gptl` support library to
   `share/build/buildlib.gptl`, overriding the CIME default script.
2. `share/build/buildlib.gptl` configures `share/timing/CMakeLists.txt` and installs
   the `gptl` target, `gptl.h`, `perf_mod.mod`, and `perf_utils.mod` into the case's
   shared installation.
3. `share/build/buildlib.spio` points SCORPIO at that installation using
   `GPTL_PATH`. SCORPIO checks for both GPTL's C interface and `perf_mod.mod`;
   it builds its bundled copy if either required interface is unavailable.
4. `components/cmake/modules/FindPIO.cmake` finds the installed GPTL library and
   includes it in the `spio` interface target.
5. `components/cmake/modules/FindCsmShare.cmake` links `csm_share` with `spio`.
   The component build consequently reaches the installed timing library
   through the shared support targets.

The scripts `driver-mct/cime_config/buildlib_cmake` and
`driver-moab/cime_config/buildlib_cmake` select `driver-mct/main/` and
`driver-moab/main/`, respectively. They do not build a private GPTL library. The
shared timing target is compiled with `HAVE_MPI` except for `mpi-serial`, and with
`THREADED_OMP` when `compile_threaded` is enabled.

This is the source-level ownership path. Actual library selection must still be
checked in a case's configure output and final link command, particularly when
external libraries or machine-specific settings are involved.

### Component timer paths

| Component/path | Coupled timer entry point | Ownership and capture implication |
| --- | --- | --- |
| MCT and MOAB driver | `perf_mod` in `share/timing/` | Driver owns process timing lifecycle; central spans can cover all callbacks |
| EAMxx | `GPTLstart` and `GPTLstop` in `eamxx_timing.cpp` | Its CIME `gptl` interface target links `spio`; the atmosphere driver preserves external GPTL lifecycle ownership |
| Omega | `Pacer::start` and `Pacer::stop` | Omega reuses the case `spio`/`gptl` targets; Pacer calls GPTL and uses integrated mode |
| ELM | `t_startf` and `t_stopf` | Existing regions reach shared GPTL through `perf_mod` |
| MOSART | `t_startf` and `t_stopf` | Existing regions reach shared GPTL through `perf_mod` |
| MPAS sea ice and other coupled MPAS cores | `mpas_timer_start` and `mpas_timer_stop` | Framework CMake enables `MPAS_PERF_MOD_TIMERS`, routing regions through `perf_mod` |

Relevant source paths are:

- `components/eamxx/cmake/tpls/Scorpio.cmake`
- `components/eamxx/src/share/util/eamxx_timing.cpp`
- `components/eamxx/src/control/atmosphere_driver.cpp`
- `components/omega/external/CMakeLists.txt`
- `components/omega/src/drivers/coupled/omega_cxx2f_interface.cpp`
- `share/pacer/Pacer.cpp`
- `components/elm/src/main/elm_driver.F90`
- `components/mosart/src/cpl/rof_comp_mct.F90`
- `components/mpas-framework/src/CMakeLists.txt`
- `components/mpas-framework/src/framework/mpas_timer.F`

Top-level component spans depend on driver callback instrumentation. Internal
detail depends on actual enabled timer regions and their GPTL depth/detail
settings; the presence of a timer wrapper does not establish full coverage.

### Standalone and preinstalled libraries

EAMxx standalone adds SCORPIO as a subdirectory. SCORPIO can build
`externals/scorpio/src/gptl/` when external GPTL discovery fails. Editing
`share/timing/gptl.c` does not modify that bundled library. Standalone external
GPTL discovery also needs checking: the EAMxx wrapper expects a target named
`gptl` after adding SCORPIO.

Omega standalone similarly adds SCORPIO if no `pioc` target exists. If SCORPIO
creates `gptl`, Omega reuses it; otherwise its fallback attempts to add
`share/timing/`. Its OpenMP adjustment for the bundled library is separate from
the coupled shared-timing build. Pacer standalone initializes and finalizes
GPTL itself.

MPAS standalone can use its native timer implementation or select another
timer backend through its Makefile. These paths are distinct from the coupled
`MPAS_PERF_MOD_TIMERS` configuration.

Setting `GPTL_ROOT` causes `share/build/buildlib.gptl` to return before building
the repository timing library. An unmodified preinstalled GPTL will not contain
the new observer API or collector interfaces. The initial tracing implementation
requires repository-built GPTL; it will not add a separate collector or a reduced
capture mode for an unmodified preinstalled library. Build integration must
diagnose an incompatible tracing configuration before attempting to link it.
Existing configurations with tracing disabled must remain usable.

Standalone integration is deferred for the initial implementation. The collector
interface can later be reused with explicit standalone lifecycle ownership and
observer support in the library actually selected by each build.

Other GPTL copies exist in CIME and SCORPIO Classic. Their presence in the source
tree does not mean they provide symbols in the coupled executable. Submodule
changes must be treated as separate integration work rather than copying hooks
into every copy of GPTL.

## Collector contract

### Ownership and language boundary

There must be one collector owner per operating-system process. Its implementation
and Fortran module will be built and installed with the repository `gptl` target
from `share/timing/trace/`. Components and timer wrappers submit events to that
owner; they do not create independent collectors or finalize driver-owned capture.
The build layout must enforce this rule for both static and shared libraries.

The core interface will be C, with a Fortran module using `ISO_C_BINDING` and
direct C calls available to C++ backends. The interface accepts explicit string
lengths and fixed-width integer fields. It must not expose C++ containers or
assume a Fortran MPI communicator is an integer-compatible C `MPI_Comm`.

The driver supplies communicator metadata. Raw communicator handles and memory
addresses are not portable output identities. Registration associates a logical
communicator ID with membership and local-rank metadata. If MPI operations are
needed in C, communicator conversion must use the implementation's MPI conversion
API rather than a cast.

### Interface responsibilities

The installed `trace.h` and `trace_mod` module define the implemented interfaces.
Thread registration is automatic on the first span or captured step event.
Snapshot and context-aware span interfaces are implemented. Activity submission
interfaces below are future work; GPTL observer registration is implemented.

| Operation | Responsibility |
| --- | --- |
| `trace_initialize` | Accept validated configuration and process/run identity; establish bounded storage and capture state |
| `trace_finalize` | Stop producers, drain available records, write completion status, and release collector resources |
| `trace_register_name` | Intern a region or component type name and return a process-local ID |
| `trace_register_component` | Associate a slot/instance with its implementation name and logical communicator |
| `trace_register_communicator` | Record local membership, group size, and requested thread count for a logical communicator |
| Automatic thread registration | Assign a collector-local thread ID and record available OS thread identity; OpenMP/placement metadata follows later |
| `trace_set_step` | Update invocation-relative coupling step, model date/time, and window state |
| `trace_span_begin` / `trace_span_end` | Record callback or phase intervals using a stable span token and parent context |
| `trace_callback_begin` | Begin a component callback span and publish its context for worker inheritance |
| `trace_context_snapshot` | Preserve immutable launch context for later asynchronous activity attribution |
| `trace_span_begin_context` | Begin a host span from local/rank inheritance or a supplied launch snapshot |
| `trace_set_phase` | Set the lifecycle phase for unknown context outside local nesting |
| `trace_submit_activity` | Accept backend-timestamped CPU/GPU records, clock-domain identity, and correlation context |
| GPTL observer registration | Attach one collector observer without changing GPTL summary accounting |

Disabled capture has a cheap event path and produces no trace files. Invalid
capture configuration and output errors return negative status codes when tracing
is enabled; the driver integration will stop the run on those errors. Event or
metadata storage limits return `TRACE_LIMIT` and preserve loss statistics so the
model can continue. Extra capture validation is skipped when capture is disabled.

### Record identity and timestamps

The logical record contract includes:

- A schema version and record kind.
- A run/invocation identity and driver instance ID.
- World rank, driver-local rank, and logical communicator identity where relevant.
- A collector-local thread ID, with separate OS/OpenMP metadata where available.
- Component type, implementation name, and component instance identity.
- Span identity, parent context, phase, and invocation index.
- Invocation-relative coupling step and model date/time; component-local substeps
  remain separate metadata.
- Integer monotonic timestamps with declared units, clock origin, and domain.
- Resource identity, correlation IDs, and capture/attribution quality flags.

IDs that are allocated locally are scoped by process/run identity in output.
World rank must remain distinct from the driver-local rank: the drivers split
communicators for multiple driver instances and use `cpl_inst_tag` for output.
The existing component fields `ntype`, `name`, `suffix`, and array instance index
identify driver slots. Implementation names such as EAMxx and Omega require
configuration metadata rather than inference from a one-letter prefix.

Local monotonic timestamps do not establish a shared clock across nodes.
Cross-rank calibration must record offsets and uncertainty; GPU clocks must
be mapped to that host domain. Overlap conclusions must respect those limits.

### Thread and asynchronous context

Host timer nesting belongs to the thread that executes each timer call. A
component callback establishes a component context usable by its worker threads.
Concurrent component contexts require explicit propagation or an unknown marker;
the collector must not guess ownership from whichever span is most recent.

GPU launch attribution copies component and timer context at launch time and
retains it through asynchronous delivery. A GPU kernel may outlive its host
callback or cross a capture-window boundary. Device tracks identify physical
devices and distinguish queues/streams, including when multiple ranks share a
device.

## Driver lifecycle integration

Both `driver-mct/main/cime_comp_mod.F90` and
`driver-moab/main/cime_comp_mod.F90` have the following integration boundaries:

1. `cime_pre_init1` establishes world/driver communicators and driver identity.
2. `cime_pre_init2` initializes GPTL through `t_initf`. Trace configuration and
   collector initialization must occur before component initialization callbacks.
   Capture startup must still work when GPTL summary timing is disabled.
3. `component_init_pre` populates component identity, membership, and thread-count
   fields. Register those fields before tracing callbacks.
4. `component_init_cc`, `component_run`, and `component_final` invoke callbacks
   inside instance and participating-rank guards. Place callback spans immediately
   around those calls. Existing driver run timers can include barriers, field
   conversion, or checks; preserve those as separate driver work.
5. The `cime_run` loop updates the coupling clock and invokes component run phases.
   Update capture-window and model-time metadata there without changing ordering.
6. `component_exch` and the driver's send/receive, mapping, flux, history, and
   restart paths provide coupler phase boundaries.
7. `cime_final` invokes component finalization, finalizes shared I/O, closes driver
   timers, prints GPTL summaries, and calls `t_finalizef`. Finish trace producers
   and output before timing/MPI teardown. The exact placement of draining relative
   to summary printing must account for finalization detail and overhead.
8. `cime_driver.F90` calls `ESMF_Finalize` after `cime_final` returns.

The drivers reconstruct some startup summary times using
`t_startstop_valsf`. Those values do not recover historical start/stop events.
Tracing must identify aggregate-only measurements and startup before collector
initialization as unavailable timeline detail. It must also suppress artificial
helper spans created while GPTL inserts aggregate values.

EAMxx's atmosphere finalization checks `m_gptl_externally_handled` before printing
or destroying timers. Omega initializes Pacer in `PACER_INTEGRATED` mode and does
not call Pacer finalization in its coupled callback. Those ownership behaviors
must be preserved when introducing the collector.

## Capture completeness and interpretation

Elapsed component spans, scheduled CPU time, and real GPU activity are separate
measurements. Host spans can include waiting or launching work; they do not
establish CPU utilization or the duration of GPU execution.

All storage must be bounded, including name tables, thread contexts, correlation
tables, and vendor activity buffers. Loss counters and final capture status need
storage independent of discardable event buffers. Window clipping, unregistered
threads, unavailable backends, missing shards, and uncertain attribution must
remain distinguishable from observed inactivity.

No synchronization may be added merely to align event collection. Sampler and
vendor callback threads must not call MPI without a separately justified thread
support contract. Final draining must not force a device-wide fence to manufacture
complete intervals.

## Validation boundaries

This audit establishes source-level integration points and the initial build
scope. Later validation must confirm the installed headers/modules, actual GPTL
library selected by the linker, one collector instance, and unchanged model
results on supported machines.

Collector tests can exercise bounded records, nesting, filtering, and partial
capture without a coupled case. Coupled build/run validation requires a supported
machine and a user-specified case name. CPU/GPU support must be reported as
validated only after testing the corresponding hardware and backend.

The collector and startup configuration have been checked with GNU builds of
shared GPTL using MPI, serial MPI, and OpenMP, including an installed-module
consumer. The interactive-node startup suite passed all nine tests, including
two-rank configuration distribution and startup with GPTL summaries disabled.
The initial MOAB coupled callback capture has also been validated as described
above. Scheduled CPU sampling has been checked with a coupled CPU capture.
The Intel GPU adapter has passed all 15 standalone suites with GNU, both with
the adapter disabled and enabled, and all 19 shared-timing suites with Intel
Classic. Deterministic PTI provider tests use the official 0.17.0 headers;
actual Intel GPU execution, the SYCL smoke test, coupled GPU capture, and
profiling overhead still require validation on Aurora.

The component callback wrapper has passed local synthetic tests with MPI,
serial MPI, and OpenMP. Build probes verify the selected collector's C symbols
and Fortran modules, and reject a library without collector symbols or modules.
The wrapper's new two-rank tests for disjoint component ranks and multiple driver
communicators are pending an interactive-node run.

## Capturing existing GPTL timers

Checkpoint 3 adds opt-in timer intervals to the existing driver/component spans.
In the existing case's `user_nl_cpl`, add:

```fortran
trace_enable = .true.
trace_step_start = 1
trace_step_count = 5
trace_detail_limit = 2
profile_disable = .false.
```

Run `./case.build` (a full rebuild because shared timing changed), followed by
`./case.submit`. Namelist changes alone do not require rebuilding after the new
library is installed. In the new JSONL shards, resolve `name_id` through the
`name` records and look for spans with `region_kind: "gptl"`. The offline
exporter follows in checkpoint 4.

`trace_detail_limit` is independent of GPTL summary settings:

| Value | Captured detail |
| --- | --- |
| `0` (default) | Existing driver/component spans only; no collector GPTL observer |
| Positive integer | That many nested GPTL levels beneath the nearest driver/component or explicit context scope |
| `-1` | All available GPTL levels, subject to bounded collector storage |

A new driver/component scope starts its own depth count even if it is nested
inside an enclosing GPTL timer. Filtering suppresses records but retains context
frames so subsequent work keeps component identity and reports omitted ancestry.
Names are the prefix-expanded, length-limited names used by GPTL itself. C,
length-delimited Fortran, cached-handle, and automatic instrumentation entry
points are covered without duplicate events from handle delegation. Automatic
address timers retain GPTL's hexadecimal function-address names for later symbol
resolution. Raw timer addresses are not written as trace identifiers.

Recursive calls to one timer generate a single interval, from its outermost
start to its final stop. GPTL's existing call and recursion counts are preserved.
Trace timestamps use the collector's monotonic clock: begin is observed after
GPTL starts its summary clock/counters, and end is observed on entry to its
shared stop-accounting routine. These are host timer intervals, including waits
and launch work; they are not GPU execution intervals or scheduled CPU time.
Observer work adds profiling overhead, but does not change GPTL's accounting
rules, summary controls, or timer call ordering.

`profile_disable`, `profile_detail_limit`, GPTL disable/enable calls, and GPTL's
own depth limit can suppress timer operations before the observer sees them.
The trace setting does not override those controls. An attached observer with
`profile_disable=.true.` still produces driver spans, but the disabled summary
wrappers provide no GPTL intervals. Regions never instrumented with GPTL cannot
appear. Names selected for inclusion/exclusion are not yet a runtime control.

`GPTLstartstop_vals` and its Fortran variant submit aggregate values without
historical endpoints. Their synthetic initialization helpers are suppressed.
The manifest's `statistics.aggregate_timers` counts observed aggregate
submissions while the observer is attached; these are a timeline limitation,
not lost measured intervals. Timers started before collector initialization and
work after collector finalization are likewise outside observer coverage.

Span records add `region_kind` (`driver` or `gptl`) and `gptl_thread_id` (GPTL's
zero-based thread index, or -1 for driver spans). Existing collector `thread_id`
is still the trace lane identifier. Process-local `name_id` gives stable named
region identity; `span_id` identifies each invocation. The version-1 schema
retains its existing fields with these additive fields. Manifest backend state
`gptl_observer` is `enabled`, `disabled`, or `unavailable`; enabled means attached,
not proof that every component supplies timer detail.

### Observer lifecycle and capture errors

`GPTLobserver_register(callback, data)` installs one process observer while
producers are quiescent. Registering the identical callback/data pair is
idempotent; a conflicting observer fails. `GPTLobserver_unregister` checks
ownership. Registration is independent of GPTL initialization/finalization, so
collector startup works when GPTL summary initialization is disabled. The
collector attaches only for selected ranks with nonzero detail and detaches
before final output. A registration conflict is a fatal enabled-startup error
through the existing driver handler; it creates no new capture files.

Callbacks receive an opaque timer identity, expanded name, event, and GPTL
thread index. Identity is valid only until GPTL finalization. Callbacks must not
invoke instrumented GPTL operations; a per-thread guard suppresses nested
notifications. The observer uses the bounded collector stack and name table;
it performs no file I/O, allocation, MPI calls, or model synchronization on the
timer path. The disabled path checks the observer pointer without accessing
collector context. With detail enabled, bookkeeping continues outside the
selected step window to preserve enclosing context at window admission.

Workers inherit the existing unambiguous callback policy. Nested timers inside
explicitly propagated deferred work retain its launch component and model clock.
Ordinary enclosing GPTL timers refresh child attribution at coupling-step and
lifecycle changes. Missing/already-stopped timers preserve GPTL's errors and add
collector context errors. GPTL timers may overlap and stop in a different order
from the reverse of their starts. The adapter writes the matching timer's
observed endpoint and removes only that frame from its bounded active stack.
Other timers and driver/job scopes remain open; their launch context and original
parent IDs are unchanged. A parent ID records ancestry at launch, not a promise
that the parent's interval contains the child's entire lifetime. New child
timers inherit from the remaining active context. Explicit driver/job span ends
still require proper nesting; unsupported stops, lost records, and interrupted
intervals retain their ordinary error/loss reporting. GPTL reset or premature
finalization abandons outstanding timer intervals and
keeps driver capture alive. These conditions, buffer loss, and context limits
remain visible in manifest completeness and loss counters. Reset/finalization,
observer registration, and collector step changes require producer quiescence.

Adapter regression tests cover crossing timer endpoints, later child attribution,
live propagated job scopes, filtered detail, capture-window admission, and stops
outside the captured window. They also compare GPTL call counts and running
state with detail capture disabled. The seven GNU isolated and eleven Intel
shared-timing CTest suites passed at the adapter checkpoint. A subsequent
two-rank MOAB F2010-SCREAMv1 rebuild/run produced a complete five-step capture
with 838 paired spans per rank and zero context errors, incomplete spans,
dropped records, or clock errors. Opt-in context diagnostics reached both ranks
and emitted no errors. This validates the EAMxx and adapter fixes in that case;
MCT coupled validation remains pending.

EAMxx and Pacer already call the covered shared GPTL entry points in coupled
builds; no wrapper changes are needed. Their actual coupled timer coverage still
requires a real-case check. Separate GPTL copies used in standalone builds are
unchanged and remain outside this delivery's support scope.

Checkpoint 3 validation passed all eight Intel Classic 2021.6 shared-timing
CTest suites and all five GNU isolated suites. The GNU build exercises OpenMP
worker timers; that individual test is skipped in the Intel build configured
without OpenMP. Tests cover prefix expansion, C/Fortran/handle/address entry
points, outermost recursion, unchanged summary counts and aggregate values,
observer conflicts/recursion guards, disabled summaries/capture, deferred jobs,
filtered ancestry, step-window admission, context/buffer limits, mismatched
stops, and interrupted timer lifecycles. Collector, writer, and new C test
sources also compile with `-Wall -Wextra -Werror`. Full coupled GPTL-detail
coverage and overhead measurements remain pending.

## Aligning clocks across MPI ranks

Checkpoint 4a calibrates enabled captures against driver-communicator rank zero.
This aligns host-monotonic clocks across ranks; it does not change or measure the
simulation's model date/time. All ranks in that driver communicator participate,
including ranks excluded from event capture by rank or node filters.

Startup calibration is automatic with `trace_enable = .true.`. To repeat the
measurement after component work finishes, set in `user_nl_cpl`:

```fortran
trace_clock_check_final = .true.
```

The final check defaults to false. With tracing disabled, neither calibration
nor clock-communicator setup occurs. With tracing enabled and the final check
false, all calibration communication and communicator cleanup occur at startup;
there is no calibration communication at model finalization. When the final
check is true, producers must be quiescent before the final exchanges, as they
must already be before collector finalization. Rebuild the existing case with
`./case.build` before testing this shared-timing change, then use `./case.submit`.

### Calibration method and uncertainty

The common MCT/MOAB driver wrapper duplicates its startup communicator to isolate
calibration messages from model traffic. Rank zero measures five round trips per
peer, in driver-rank order. Each peer reads the same `CLOCK_MONOTONIC` clock used
for its trace records after receiving a request. Rank zero brackets that read
with its send/receive timestamps. The estimate uses the midpoint of the reference
interval; uncertainty is half the round-trip duration rounded up, plus both
clocks' reported resolutions. This bound allows asymmetric communication and
scheduling delays. The sample with the smallest uncertainty is retained, along
with the number of successful samples. Reference rank zero has identity mapping:
zero offset, zero mapping uncertainty, and one local sample.

Each peer needs constant calibration storage. Startup work grows linearly with
the number of driver ranks (five exchanges per peer). No model-loop barriers,
GPU fences, or clock synchronization are introduced; the mapping is metadata.
Large-rank-count overhead still needs measurement. MPI communication failure
uses the existing fatal driver handler because peers cannot safely continue a
broken exchange. Failed clock reads or measurement arithmetic complete the
protocol and record failed calibration and `clock_errors`; the model continues
and the manifest is incomplete. A requested final check with no recorded sample
also makes the capture incomplete.

The clock section in each final manifest adds:

| Field | Meaning |
| --- | --- |
| `reference_world_rank`, `driver_size` | World rank of driver rank zero, and number of driver ranks |
| `method` | `identity` for the reference; `root-roundtrip-midpoint` for peers |
| `exchanges_per_peer` | Fixed bound of five requests/replies per peer |
| `startup`, `final` | Calibration sample, or null if no measurement was recorded |
| `cross_rank_calibrated` | Startup sample succeeded on this rank |
| `final_check_requested`, `drift_checked` | Whether final exchanges were requested, and whether both endpoints succeeded |

Each sample contains `status` (`ok` or `failed`), absolute `local_ns` and
`reference_ns`, signed `offset_ns`, `uncertainty_ns`, `roundtrip_ns`, and
successful `samples`. A failed sample has zero successful samples; its numeric
values do not define an alignment. These are additive version-1 manifest fields.
The unfinished startup manifest is created before calibration, so an interrupted
capture can retain null samples and `cross_rank_calibrated: false`. Buffered
records and final calibration metadata become available at successful output
finalization.

Local event timestamps remain integer nanoseconds relative to the rank's own
`origin_ns`. The startup mapping for offline processing is:

```text
reference_absolute_ns = origin_ns + timestamp_ns + startup.offset_ns
```

The reference rank's manifest supplies the reference origin if the output needs
a common relative zero. Its metadata remains available when it has no event
shard. Calibration scope is one run and driver instance; separate driver
communicators have separate reference domains and cannot be compared without
another calibration between those domains.

Uncertainty describes the calibration instant, not a guaranteed error bound for
an entire long run. With no final check, drift is unmeasured. A successful final
check supplies another offset and uncertainty: the change in offset measures
endpoint drift relative to the reference clock. It does not establish linear
drift or bound changes between measurements. Offline interpretation must retain
these limits, especially for overlap shorter than clock uncertainty.

The C APIs `trace_clock_now`, `trace_clock_resolution`, and
`trace_clock_estimate` provide collector-independent clock reads and checked
integer arithmetic. `trace_set_clock_calibration` stores one immutable startup
sample and optional final sample while producers are quiescent. Repeated
identical registration is accepted; conflicting identity or sample data is
rejected. C/Fortran build probes check these APIs and the new configuration field
against the selected timing library.

The disabled driver fallback also accepts `trace_detail_limit` and
`trace_clock_check_final` in generated namelists. This fixes a checkpoint 3 gap:
preinstalled GPTL with tracing disabled must still accept the new settings;
enabling capture with that library continues to require rebuilding shared GPTL.

Clock arithmetic and metadata tests pass with Intel Classic 2021.6 and GNU,
including asymmetric-delay bounds, integer limits, failed/missing measurements,
unchanged event timestamps, and excluded ranks. All nine Intel shared-timing
CTest suites and six GNU isolated suites pass; the latest driver and build-probe
changes were rechecked with Intel. All nine GNU serial-MPI suites also pass.
When `PIO_MPI_SERIAL_LIBRARY` is selected, the build automatically defines
`E3SM_TRACE_SERIAL_MPI` for the trace provider and driver. The wrapper handles
null and empty groups as local rank -1, size 0, and nonempty serial groups as
local rank 0, size 1. This avoids group-query routines missing from the bundled
serial MPI without changing the external library. Full MPI builds retain their
group queries. Two-rank protocol checks are available in `test_driver.py` for an
interactive node. Cross-node accuracy and large-rank-count overhead remain
pending; the user reported a successful coupled build/run with checkpoint 4a.

Checkpoint 4b provides offline merge/export for new calibrated captures;
compatibility with earlier development captures and an `--allow-uncalibrated`
option are not part of the requested scope.

## Using the collector interface

Collector configuration can be supplied through the C or Fortran API.
Both coupled drivers now generate `trace_inparm`, and repository-built
`perf_mod` reads and distributes it during startup. Both drivers now initialize
the collector and wrap component initialization, run, and finalization callbacks.
The shared wrapper has synthetic test coverage and the initial MOAB callback
capture has coupled validation. Coupler phases and implementation/membership
metadata and worker context are implemented checkpoint 2b subtasks, with a
user-reported successful coupled run. GPTL hooks are implemented checkpoint 3
work, also with a user-reported successful coupled run. Clock calibration is
implemented checkpoint 4a work, with a user-reported successful coupled run;
broader layout/instance testing remains pending. Offline merge and viewer export
are implemented checkpoint 4b work.
`trace_config_default` provides these values:

| Field | Default |
| --- | --- |
| `enabled` | 0 |
| `step_start`, `step_count` | 1, 5 |
| `capture_init`, `capture_final` | 0, 0 |
| `buffer_bytes` | 67108864 bytes per process |
| `max_threads` | 1; caller supplies the participating thread limit |
| `detail_limit` | 0; driver/component spans only |
| `clock_check_final` | 0; no final clock exchanges |
| `cpu_sample_ms` | 0; no scheduled-time sampler |
| `cpu_buffer_bytes` | 8388608; allocated only for requested sampling on selected ranks |
| `gpu_backend` | 0 (`none`); 1 selects the optional Intel PTI adapter |
| `gpu_buffer_bytes` | 67108864; separate normalized activity budget for requested GPU profiling |
| `output_dir` | `timing/trace`; caller can substitute the case timing directory |
| `components`, `ranks`, `nodes` | `*` |

### Namelist settings

Set these controls in the case's `user_nl_cpl`, without a namelist group wrapper:

```fortran
trace_enable = .true.
trace_step_start = 1
trace_step_count = 5
trace_capture_init = .false.
trace_capture_final = .false.
trace_buffer_bytes = 67108864
trace_detail_limit = 0
trace_clock_check_final = .false.
trace_cpu_sample_ms = 0
trace_cpu_buffer_bytes = 8388608
trace_gpu_backend = 'none'
trace_gpu_buffer_bytes = 67108864
trace_components = '*'
trace_ranks = '*'
trace_nodes = '*'
```

The generated `drv_in` contains a separate `trace_inparm` group. The default
`trace_output_dir` is the `trace` subdirectory of the configured `timing_dir`.
An explicit `trace_output_dir` in `user_nl_cpl` takes precedence, including
relative paths (resolved against the run working directory).

`trace_enable` defaults to false. Startup reads the settings on communicator
rank zero and distributes the enable flag and read status. Enabled capture also
distributes the remaining settings and validates its step window, buffer budget,
directory, and filters. Disabled settings skip trace range validation and
produce no trace output or additional trace logging. Namelist syntax must still
be valid. A missing input file or missing group retains disabled defaults, as
with the existing profiling input path.

`profile_disable` controls GPTL summaries independently. It does not bypass
trace configuration or enabled validation. The existing `t_initf` `MaxThreads`
argument supplies the collector's thread capacity; no separate thread control
is exposed yet. Initialization and finalization capture default to false.
Step numbers start at one for each executable invocation; a count of zero
disables run-step capture while still allowing initialization/finalization.
Paths and filters accept at most 1023 and 511 UTF-8 bytes, respectively.

Namelist generation rejects enabled tracing when `GPTL_ROOT` selects a
preinstalled timing library. Unset it and rebuild with repository-owned shared
GPTL before enabling capture. Disabled configurations continue to support the
existing preinstalled-library path.

The installed `trace_config_mod` exposes `trace_read_config` and
`trace_get_config`. Reading returns status and an error message to its caller;
`t_initf` uses the existing fatal startup handler on failure. It performs this
read before the GPTL summary-disable return. The driver retrieves the saved
configuration and initializes the collector with world rank, driver identity,
and run identity. Configuration reading itself does not
allocate event buffers, access collector clocks, or initialize output files.

### Component callback capture

The common `share/timing/driver/driver_trace_mod.F90` wrapper is compiled once
into the selected driver. It uses the collector in shared GPTL. Model build
configuration checks both the C symbols and the installed Fortran interfaces
against the selected GPTL library. When those interfaces are unavailable, the
wrapper supports disabled runs and rejects requested tracing during startup.
It does not import collector modules in that fallback configuration.

Enabled startup occurs in `cime_pre_init2`, immediately after `t_initf`, before
component callbacks. Run identity uses the driver communicator root's `LID`,
with a `LID_` prefix and filename-safe escaping: punctuation and underscores
become an underscore followed by the byte's hexadecimal value. For example,
`test._run` becomes `LID_test_2E_5Frun`. This encoding preserves distinct input
IDs. An overlong encoded ID is an error. Without `LID`, the root generates a
`direct_` ID using date/time, a system-clock count, and its process ID, then
distributes it within the driver communicator. Separate driver instances in a
direct launch can therefore have different fallback IDs. Existing capture files
are never overwritten; reuse of an ID with matching rank/driver paths fails.

The callback spans use component slot names (`atm`, `lnd`, `ocn`, etc.), the
instance index, and the logical component communicator ID. Regions are named
`atm.init`, `atm.run.phase0`, `atm.run.phase1`, and `atm.final`, with equivalent
names for the other slots. The run phase suffix preserves the driver's phase
0/1 distinction; it is separate from the record's init/run/final capture phase.
Invocation counters distinguish multiple callbacks per component in a coupling
step and reset at the next step.

Spans directly surround the callback, inside the existing instance and
participating-rank guards. Existing barriers, conversions, field checks, GPTL
timers, and callback ordering remain in place. Those surrounding operations
are outside the component callback span. Stub/data/absent component behavior
follows the original callback guards; no new callbacks are introduced.

The driver seeds model date/time after clock initialization. Each coupling-loop
clock advance increments the invocation-relative trace step and updates model
date and seconds-of-day. A terminal step marker follows the last completed loop
iteration; it marks the end boundary rather than an executed extra step.
Finalization callbacks precede trace output, which finishes before GPTL and MPI
teardown. Buffer overflow continues model execution and reports incomplete
capture through the manifest and log. Requested startup/output failures use the
driver's fatal error path.

These are elapsed host callback spans. They can include CPU work, internal waits,
and GPU launches. They do not measure scheduled CPU time or asynchronous GPU
execution. The context APIs below support worker spans submitted to the collector;
existing GPTL worker timers will start using them when observer hooks are added.
Implementation identities come from case metadata, as described below; the slot
name alone does not establish the implementation.

### Worker context and explicit propagation

Both drivers now start component callbacks with `trace_callback_begin` through
the common wrapper. A callback publishes its component/instance, communicator,
phase, invocation, and exported parent identity for workers on the same rank.
Its span ends on the originating thread using the existing `trace_span_end`.
Coupler phase spans use the ordinary span API and do not claim component callback
ownership for unrelated workers.

`trace_context_snapshot` first uses the calling thread's own span nesting.
Without local nesting, it inherits exactly one active callback on the rank.
Zero active callbacks yield unknown ownership; two or more yield ambiguous,
unknown ownership. This includes nested callbacks: the originating thread has
its own precise nesting, while another worker cannot choose between the active
callbacks. Once only one remains, automatic worker inheritance resumes.

Published contexts are copied under a collector mutex; workers never inspect
another thread's mutable timer stack. Storage is bounded by the existing thread
and nesting limits, with per-thread published context included in
`metadata_bytes`. No new workers, model barriers, MPI calls, or GPU fences are
created. Disabled capture skips publication and returns empty snapshots.

For synchronous host detail, `trace_span_begin_context` can inherit automatically.
For queued work that runs after its originating callback, take a snapshot at
submission and copy it into the job's owned storage. Supply that snapshot when
the job starts. It preserves the original component, parent, invocation, and
model-step attribution even if another component is running by then. Nested
context-aware timers within the job retain that original step as well:

```c
trace_context launch;
trace_context_snapshot(&launch);
/* Copy launch into the submitted job; do not retain a pointer to this local. */
/* In the worker, using the job's copied context: */
int64_t token;
trace_span_begin_context(region_id, &job.launch, &token);
/* Perform the worker's host work. */
trace_span_end(token);
```

The C API accepts a null context pointer for automatic inheritance. The Fortran
wrapper uses `trace_span_begin_context(region_id, token, context)` for explicit
propagation, or omits the optional context argument to inherit automatically.
Callers must check returned status codes. Each worker ends its own span token
on the same thread; the parent callback token is a logical attribution link and
must not be ended by a worker. An explicitly propagated child's time interval
can extend beyond, or start after, its parent callback interval.

Snapshots are process-local values and remain usable through callback completion
within the same collector invocation. They carry a generation identity and are
rejected after collector reinitialization, with a visible context error. All
producers must finish before collector finalization. Snapshot propagation is
not GPU activity capture; device backends will need their own activity delivery
and clock handling later.

Context-aware spans use these additional flag values:

| Value | Meaning |
| --- | --- |
| 16 | Component ownership unknown |
| 32 | Multiple active callbacks caused ambiguity; also sets 16 |
| 64 | Context inherited from a rank-level callback |
| 128 | Explicit snapshot supplied to the span API |

Unknown ownership uses component/instance/communicator zero, with flag 16, and
matches the `unknown` component filter rather than `cpl`. Use `*` to retain both.
Ambiguity is an attribution limitation, not automatically event loss; readers
must examine flags even when `complete` is true. A filtered or unavailable parent
retains flags 4 or 8 and the nearest exported ancestor where available. Snapshots
remain immutable and do not invent or retrospectively repair missing parent IDs.

The worker-context tests pass with pthreads using Intel Classic and GNU. They
exercise automatic inheritance, local nesting, simultaneous/nested callbacks,
recovery from ambiguity, explicit propagation after callback completion while
another component is active, filtering, window admission, overflow, stale
snapshots, and disabled capture. The Fortran bindings and driver wrapper also
pass context tests. All seven Intel shared-GPTL CTest suites and four GNU isolated
suites passed at that checkpoint; the user subsequently reported a successful
coupled rebuild/run through checkpoint 2b.

### Implementation identity and membership

When tracing is enabled, each driver's case generator appends a case-owned
`trace_metadata` namelist to `drv_in`. Its `trace_component_models` array contains
the exact `COMP_*` values in this order: ATM, LND, ROF, OCN, ICE, GLC, WAV, ESP,
IAC, CPL. For example, an atmosphere implementation can be `eamxx`, while the
slot remains `atm`. Stub and data implementation names are retained as configured.
This metadata is generated automatically; it is not a new `user_nl_cpl` control.

The driver root reads and broadcasts these names at enabled trace startup.
Missing groups, missing array entries, and blank values become `unknown`, so
older or hand-written inputs remain usable. Malformed enabled metadata is fatal;
disabled tracing skips both generation and reading of the metadata group.

Final per-rank manifests contain two additional arrays:

| Array | Fields |
| --- | --- |
| `components` | `component_id`, `slot`, `implementation`, `component_instance`, `communicator_id` |
| `communicators` | `communicator_id`, `local_rank`, `size`, `nthreads` |

Component/name IDs remain process-local. Communicator IDs are logical driver IDs,
scoped by run and driver instance. `local_rank` is zero-based, or -1 for a
nonmember. `size` is the actual MPI group size; zero identifies an empty group.
`nthreads` is the configured driver thread count, not observed CPU utilization.
The driver registers its global and coupler groups plus the component, joined
coupler/component, and all-instance exchange groups for each component slot.
Queries use existing MPI groups and add no MPI collectives or communicator
creation. Existing callback participation guards still determine actual spans.

To reconstruct an ordered communicator membership list, group manifests by
run ID, driver instance, and logical communicator ID, then pair each nonnegative
`local_rank` with that manifest's `world_rank`. Missing manifests leave incomplete
membership coverage. Deliberately excluded ranks retain both metadata arrays
while allocating no event buffer and writing no JSONL shard. Older version-1
captures without these optional arrays have unavailable membership/implementation
metadata; readers must not infer it from slot names or raw MPI handles.

Metadata registration is a quiescent startup operation. Identical repeated
registrations are accepted; conflicting identities are rejected. Each rank has
bounded tables of 4096 component instances, 4096 communicators, and 4096 interned
names. `metadata_bytes` includes their allocated storage. Metadata table overflow
continues model work, increments `metadata_limit_hits`, and marks capture
incomplete; name table overflow continues to use `name_limit_hits`.

After rebuilding and running the case, inspect the new metadata with:

```bash
jq '{world_rank, components, communicators, statistics}' /path/to/trace/*.manifest.json
```

This subtask passed all five shared-GPTL CTest suites with Intel Classic 2021.6,
including tests for case-generated names, missing metadata, excluded ranks,
nonmembers, repeated/conflicting registrations, and metadata capacity loss.
The isolated collector also built with GNU and `-Wall -Wextra -Werror` and passed
its collector and namelist suites. Two-rank metadata distribution and membership
tests are available in `test_driver.py` when an MPI launcher is supplied; those
tests and the coupled metadata capture still require interactive-node validation.

### Coupler phase spans

Both drivers record existing run-phase boundaries for component preparation and
postprocessing, atmosphere/ocean mapping and fluxes, albedos, land/glacier
averaging, fractions, budgets, history, and restart work. These spans retain
existing names such as `CPL:ATMPREP`, `CPL:OCNPRE1`, `CPL:HISTORY`, and
`CPL:RESTART`. They begin after the corresponding driver timer starts and end
before it stops. Explicit barriers outside those boundaries are excluded; any
waits inside the phase contribute to its wall time. The history phase includes
the routine's checks even when no history output is due.

MCT and MOAB exchanges add `CPL:exchange.SLOT.FLOW` spans with nested
`CPL:map_exchange.SLOT.FLOW` and `CPL:infodata_exchange.SLOT.FLOW` spans.
Here `x2c` means coupler-to-component and `c2x` means component-to-coupler,
following the existing driver convention. Mapping and metadata spans run inside
their original participation guards. MOAB additionally records
`CPL:moab_send.SLOT.FLOW` and `CPL:moab_receive.SLOT.FLOW` around actual tag
transfers, on ranks with valid source or destination application IDs.

All these spans belong to coupler work: `component_id` and
`component_instance` are zero, and `communicator_id` is the driver's logical
coupler or exchange communicator ID. They match the `cpl` filter rather than
the destination component filter. `invocation` is zero for coupler phases;
unique span IDs distinguish repeated calls. Nested durations are inclusive, so
summing parent and child durations double-counts their overlap.

The wrapper selects initialization before the first run step, run during the
coupling loop, and finalization on entry to finalization work. Coupler spans
obey the same step window and init/final controls as callbacks. Disabled capture
skips name registration and event recording. No new model barriers, GPU fences,
MPI collectives, or changes to GPTL accounting are introduced.

To test the added coverage, rebuild the existing case with `./case.build`, keep
`trace_enable = .true.` in `user_nl_cpl`, and submit another short run. Inspect
the new run's manifests for `finished: true`, `complete: true`, and zero loss
counters. Check paired `CPL:` regions in the shards alongside the unchanged
component callback regions. An atmosphere-only component filter intentionally
omits the coupler regions; use `trace_components = '*'` or include `cpl` to
capture them. Offline export preserves their parent IDs and host-thread tracks.

The shared GPTL library and enabled/disabled driver wrappers built with Intel
Classic 2021.6 for this subtask. All five CTest suites passed, including added
checks for nested coupler spans, initialization/finalization and run-window
selection, component filtering, and disabled capture. A source comparison
verified that existing model statements and participation guards were preserved.
This validation does not replace a coupled rebuild/run of the added phases.

The `trace_driver_source` test additionally compiles reduced tracing declarations
and calls in their original order from both drivers. It guards against placing
local token declarations after executable statements, including routines whose
`FORMAT` statements appear at the end. Intel and GNU checks pass after correcting
the history token declaration; the check reproduces the error in the preceding
source. Full driver compilation still requires the coupled build dependencies.

### Component selection

Component filters are comma-separated patterns matching a registered component
type, such as `atm`, or a type/instance pair, such as `ocn:2`. Coupler spans with
component ID zero match `cpl`. Component and node patterns support POSIX shell
wildcards. Rank filters accept `*`, nonnegative world-rank numbers, and inclusive
ranges, for example `0,4-7`. Filters describe capture selection, not utilization.

The driver owns these calls in the following order:

1. Populate configuration and `trace_process`, then call `trace_initialize`.
   The process descriptor supplies world rank, driver-local rank, driver instance,
   and a run ID containing letters, digits, underscores, or hyphens. Use a new run
   ID for a new invocation; existing output files are never overwritten.
2. Register region and component type names using `trace_register_name` and retain
   the returned IDs. Names are length-delimited and limited to 255 bytes. The
   collector holds at most 4096 distinct names per process.
3. Call `trace_set_step` at coupling-loop boundaries. Steps are relative to the
   invocation. Model date and seconds-of-day are separate fields.
4. Call `trace_span_begin` with region/component IDs, instance, logical
   communicator ID, phase, and invocation index. End the returned token on the
   same thread using `trace_span_end`. Token zero is a no-op.
5. After producers have stopped, call `trace_finalize`. Statistics remain
   available through `trace_get_statistics` after finalization.

Use `TRACE_PHASE_INIT`, `TRACE_PHASE_RUN`, and `TRACE_PHASE_FINAL` to select
initialization, run-window, and finalization policy. Region and component IDs,
span tokens, and thread identities are scoped to one collector initialization.
The Fortran `trace_set_string` helper copies strings into the interoperable
configuration/process arrays and returns an error instead of truncating them.

Initialization, step changes, finalization, and statistics queries are control
operations performed while producers are quiescent. Event collection supports
concurrent host threads; it does not create background workers or make MPI calls.
Repeated initialization returns `TRACE_STATE`; repeated finalization succeeds.
The caller must not finalize while another thread submits an event.

### Storage and overflow

Event storage is allocated once at initialization and divided equally among the
configured thread slots. Its actual allocation is rounded down to whole records
and does not exceed `buffer_bytes`. An inactive thread slot does not donate its
capacity to another slot. Context depth is bounded at 128 spans per thread.
Registration, name storage, and context stacks are separately bounded and their
collector-owned storage is reported as `metadata_bytes`. This figure is not a
measurement of total process memory usage.

The thread limit includes the control thread and all producer thread lifetimes
registered during the capture. Thread slots are not reused within an
initialization; a new thread consumes a new slot even after an earlier thread
exits. Exceeding that bound records a thread-limit gap rather than merging
unrelated thread identities.

Normal span calls do not allocate memory or write files. New thread/name
registration uses a mutex; first thread registration also queries CPU placement
and reads available sysfs topology. Registered threads append to their own buffers.
Overflow drops new records rather than blocking model execution or flushing
from the event path. A dropped stop, unclosed captured span, invalid nesting,
thread/name limit, or clock failure makes the manifest incomplete.

Buffers are written during finalization. An interrupted process can therefore
lose all buffered intervals. The initial manifest remains `finished: false`,
so the remaining files cannot be interpreted as a complete capture.

Failed initialization removes only files it created, preserving preexisting
output. Initialization can be retried after resolving the error. Once initialized,
the unfinished manifest is retained if capture is interrupted or final output
fails.

### JSONL and manifest schema

Each enabled rank writes a manifest named
`RUN.driverINSTANCE.rankWORLD.manifest.json`. Selected ranks also write the
corresponding `.jsonl` shard. `WORLD` is the world rank padded with leading zeros
to six digits: rank 0 writes `RUN.driver1.rank000000.jsonl` and
`RUN.driver1.rank000000.manifest.json`; rank 24575 uses `rank024575`.
Ranks above 999999 retain all digits. The numeric `world_rank` metadata is
unchanged, and the reader uses the manifest's `shard` field to locate the JSONL
file. An excluded rank writes a manifest with
`selected: false` and `shard: null`, recording the deliberate coverage exclusion.
The manifest version is 1 and its schema name is `e3sm-resource-trace`.

The manifest records configuration, process identity, local clock origin and
resolution, backend availability, storage sizes, and capture statistics.
`finished` means final output succeeded; `complete` means no known collector loss
or context errors occurred within the requested selection. It does not imply
CPU/GPU utilization coverage or cross-rank clock calibration. Final status is
written through a temporary file and atomic rename after the shard closes.

The shard is UTF-8 JSONL with one JSON object per line:

| Record kind | Contents |
| --- | --- |
| `capture_start` | Schema version and local timestamp zero |
| `name` | Process-local `name_id` and its string value |
| `thread` | Collector/OS IDs, registration placement/OpenMP metadata, and available accounting lifetime identity |
| `cpu_thread` | Sample-thread ID, procfs thread ID/start ticks, optional collector thread, sampler flag, and last-scan observation status |
| `cpu_sample` | Read bounds, cumulative user/system ticks, last assigned CPU, sampling-window ID, and scan ID |
| `gpu_activity` | Kernel/copy/fill execution bounds, append time, device/peer identities, queue and operation IDs, byte count, and immutable launch context |
| `step` | Timestamp, coupling step, model date, and seconds-of-day |
| `span_begin`, `span_end` | Timestamp, span/parent IDs, thread, region/component IDs, instance, communicator, phase, invocation, step/model time, flags, `region_kind`, and `gptl_thread_id` |
| `capture_end` | Final timestamp and loss/context counters |

Timestamps are integer nanoseconds relative to the process's monotonic clock
origin. Records are grouped by thread rather than globally timestamp-sorted;
metadata must be interpreted before resolving names. Each end record retains
its beginning's step and identity fields. Span tokens remain paired across a
capture boundary: flag bit 1 marks a span whose start precedes the run window,
and bit 2 marks a span whose end follows the run window. Endpoints retain their
observed times; `step` records supply boundaries for later clipping/analysis.
Open spans that cover an entire window are retained when that window begins.
Parent IDs point to the nearest exported ancestor. Bit 4 identifies ancestry
omitted by component or timer-depth filtering; bit 8 identifies unavailable
ancestry due to window selection or capture loss. Missing start/stop records are capture loss,
not invented intervals.

Readers must report a missing shard, unfinished manifest, unsupported version,
or truncated final JSONL line explicitly. The offline commands above implement
these checks; broader resource metrics follow in checkpoint 7.

### Running collector tests

The isolated tests need C11 and Fortran compilers, POSIX threads, CMake, and Python.
They do not create a CIME case or require model input data:

```bash
cmake -S share/timing/trace/tests -B /tmp/e3sm-trace-tests
cmake --build /tmp/e3sm-trace-tests --parallel 4
ctest --test-dir /tmp/e3sm-trace-tests --output-on-failure
```

To exercise the tests against the shared timing target, configure that library
through its normal build path with `GPTL_BUILD_TRACE_TESTS=ON`. Installation adds
`trace.h`, `trace_mod.mod`, and `trace_config_mod.mod` alongside the existing GPTL interfaces. Installed
consumers need the POSIX thread link dependency; the E3SM `spio` import includes
it when the installed trace header is present.

### Startup configuration tests on an interactive node

These tests build the shared timing library and small test executables, without
creating a CIME case or running model components. The example below requires
GNU MPI compiler modules (`mpicc`, `mpifort`), CMake, and Python. Run it from the
E3SM source directory on a node where the allocation supports two MPI ranks:

```bash
trace_source_dir="$PWD"
trace_test_dir=$(mktemp -d /tmp/e3sm-trace-startup.XXXXXX)

cat > "$trace_test_dir/Macros.cmake" <<'EOF'
set(CMAKE_C_COMPILER mpicc)
set(CMAKE_Fortran_COMPILER mpifort)
set(CMAKE_CXX_COMPILER g++)
set(CMAKE_Fortran_FLAGS "-fallow-argument-mismatch -fcheck=all")
set(CPPDEFS "-DFORTRANUNDERSCORE")
EOF

cmake -S share/timing -B "$trace_test_dir/build" \
  -DCASEROOT="$trace_test_dir" \
  -DGPTL_DIR="$trace_source_dir/share/timing" \
  -DINSTALL_SHAREDPATH="$trace_test_dir/install" \
  -DMPILIB=mpich -Dcompile_threaded=OFF \
  -DGPTL_BUILD_TRACE_TESTS=ON
cmake --build "$trace_test_dir/build" --parallel 4
ctest --test-dir "$trace_test_dir/build" --output-on-failure

python3 share/timing/trace/tests/test_config.py \
  "$trace_test_dir/build/trace/tests/trace_config_test" \
  "$(command -v mpiexec)"
```

Use `srun` instead of `mpiexec` when required by the allocation. The optional
launcher argument must name a launcher that accepts `-n 2`; the test submits
four short two-rank executions. It checks enabled and disabled distribution,
distribution of namelist read errors, and startup with GPTL summaries disabled.
Only rank zero has the input-file path, so a successful test establishes that
non-root ranks received their configuration rather than reading it themselves.

The final command should report `OK` with no skipped tests.
CTest runs the same configuration tests with the multi-rank test skipped, plus
the collector, driver wrapper, build detection, and both drivers' namelist-generation
checks. Configuration tests create temporary input files and verify that reading
settings alone creates no trace output. Driver-wrapper tests create synthetic
JSONL spans and verify their pairing, phases, window selection, instance filtering,
run IDs, overflow handling, and the disabled fallback.

After building, run the driver-wrapper suite with two ranks on an interactive
node using the same launcher convention:

```bash
python3 share/timing/trace/tests/test_driver.py \
  "$trace_test_dir/build/trace/tests/trace_driver_test_enabled" \
  "$trace_test_dir/build/trace/tests/trace_driver_test_disabled" \
  "$(command -v mpiexec)"
```

This suite should report `OK` without skipped tests. It also
checks disjoint component rank sets and split driver communicators, preserving
world rank separately from driver-local rank. Clock tests cover two-rank startup
calibration, optional final measurements, a reordered communicator whose
reference world rank is nonzero, and an excluded reference rank. It does not run the coupled model
or validate a GPU backend. Synthetic output is held in temporary directories and
removed by the tests. The separate `trace_export_driver` suite verifies offline
merge/export of the compiled driver's captures without running a coupled model.

If MVAPICH reports a hardware-topology cache error during `MPI_Init`, retry with
`MV2_BCAST_HWLOC_TOPOLOGY=0` in the test environment. This affects the MPI test
processes only; it is not an E3SM tracing setting.
