# Component Resource Tracing

Component resource tracing will capture when E3SM components execute, how their
execution overlaps, and what CPU and GPU activity can be observed during those
intervals. Existing GPTL summaries will continue to report aggregate timing.

## Implementation status

This page documents the build audit and integration contract for a feature under
development. The collector, runtime controls, exporters, and resource backends
have not been implemented. API names below describe the intended interface and
are not available functions yet.

The initial implementation targets coupled MCT and MOAB runs using
repository-built GPTL. Standalone tracing and support for unmodified preinstalled
GPTL are deferred. Component callback spans are the first timing deliverable;
actual GPU kernel and transfer intervals will be added by the vendor activity
backends in a later stage. The build facts below describe the current source
tree; they have not been verified against a newly built executable.

## Portable output

The primary capture format is versioned JSON Lines (`.jsonl`). Each participating
rank writes buffered records to its own shard. A manifest identifies the shards,
run and driver instances, resource metadata, clock calibration, configuration,
and capture completeness.

Offline processing will merge the shards and generate `summary.json` without a
viewer installation. An optional exporter will write Chrome Trace Event JSON
for Perfetto or other compatible viewers on an analysis machine. E3SM execution
will have no dependency on Perfetto. A future compact format can retain the same
logical schema if JSON serialization or file size becomes limiting.

gprof can provide complementary function-level CPU profiling. Its aggregate
profile does not provide the cross-rank timeline or asynchronous GPU activity
needed to determine component overlap and resource gaps.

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

The following names specify responsibilities; exact signatures will be defined
with the collector implementation.

| Proposed operation | Responsibility |
| --- | --- |
| `trace_initialize` | Accept validated configuration and process/run identity; establish bounded storage and capture state |
| `trace_finalize` | Stop producers, drain available records, write completion status, and release collector resources |
| `trace_register_thread` | Assign a collector-local thread ID and record available OS/OpenMP/placement metadata |
| `trace_register_component` | Associate type, implementation, instance, and communicator metadata |
| `trace_set_step` | Update invocation-relative coupling step, model date/time, and window state |
| `trace_span_begin` / `trace_span_end` | Record callback or phase intervals using a stable span token and parent context |
| `trace_context_snapshot` | Preserve immutable launch context for later asynchronous activity attribution |
| `trace_submit_activity` | Accept backend-timestamped CPU/GPU records, clock-domain identity, and correlation context |
| GPTL observer registration | Attach one collector observer without changing GPTL summary accounting |

Disabled capture must have a cheap event path and produce no trace files.
Initialization/finalization ownership errors, buffer loss, and invalid span
tokens must be diagnosable. Configuration and write failures require an explicit
policy before implementation; callbacks must not silently convert capture failure
into apparent resource idleness.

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
