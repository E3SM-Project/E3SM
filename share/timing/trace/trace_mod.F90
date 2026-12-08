module trace_mod
  use, intrinsic :: iso_c_binding
  implicit none
  private

  integer(c_int), parameter, public :: trace_success = 0, trace_limit = 1
  integer(c_int), parameter, public :: trace_phase_init = 1, trace_phase_run = 2, trace_phase_final = 3
  integer(c_int), parameter, public :: trace_context_unknown=16, trace_context_ambiguous=32
  integer(c_int), parameter, public :: trace_context_inherited=64, trace_context_explicit=128
  integer, parameter, public :: trace_name_length = 256, trace_path_length = 1024, trace_filter_length = 512

  type, bind(C), public :: trace_config
    integer(c_int) :: enabled, capture_init, capture_final, max_threads, detail_limit, clock_check_final, cpu_sample_ms
    integer(c_int) :: gpu_backend
    integer(c_int64_t) :: step_start, step_count, buffer_bytes, cpu_buffer_bytes, gpu_buffer_bytes
    character(kind=c_char) :: output_dir(trace_path_length)
    character(kind=c_char) :: components(trace_filter_length), ranks(trace_filter_length), nodes(trace_filter_length)
  end type

  integer(c_int), parameter, public :: trace_clock_exchanges = 5
  type, bind(C), public :: trace_clock_sample
    integer(c_int64_t) :: local_ns, reference_ns, uncertainty_ns, roundtrip_ns
    integer(c_int) :: samples
  end type

  type, bind(C), public :: trace_process
    integer(c_int) :: world_rank, driver_rank, driver_instance
    character(kind=c_char) :: run_id(trace_name_length)
  end type

  type, bind(C), public :: trace_statistics
    integer(c_int64_t) :: records, dropped_records, context_errors, incomplete_spans
    integer(c_int64_t) :: thread_limit_hits, name_limit_hits, clock_errors, event_bytes, metadata_bytes
    integer(c_int64_t) :: metadata_limit_hits, aggregate_timers
    integer(c_int64_t) :: cpu_dropped_records, cpu_errors, cpu_thread_limit_hits, cpu_event_bytes
    integer(c_int64_t) :: gpu_records, gpu_dropped_records, gpu_errors, gpu_correlation_errors
    integer(c_int64_t) :: gpu_pending, gpu_buffer_limit_hits, gpu_event_bytes, gpu_metadata_bytes
  end type

  type, bind(C), public :: trace_context
    integer(c_int64_t) :: generation, parent_id, step
    integer(c_int) :: component_id, component_instance, communicator_id, phase, invocation
    integer(c_int) :: model_date, model_seconds, flags
  end type

  public :: trace_config_default, trace_validate_config, trace_initialize, trace_finalize
  public :: trace_clock_now, trace_clock_resolution, trace_clock_estimate, trace_set_clock_calibration
  public :: trace_set_step, trace_is_enabled, trace_get_statistics
  public :: trace_register_name, trace_span_begin, trace_span_end, trace_set_string
  public :: trace_register_component, trace_register_communicator
  public :: trace_callback_begin, trace_context_snapshot, trace_span_begin_context, trace_set_phase

  interface
    function trace_clock_now(timestamp) result(status) bind(C, name='trace_clock_now')
      import c_int, c_int64_t
      integer(c_int64_t), intent(out) :: timestamp
      integer(c_int) :: status
    end function

    function trace_clock_resolution(resolution) result(status) bind(C, name='trace_clock_resolution')
      import c_int, c_int64_t
      integer(c_int64_t), intent(out) :: resolution
      integer(c_int) :: status
    end function

    function trace_clock_estimate(send_ns, local_ns, receive_ns, resolution_ns, sample) &
        result(status) bind(C, name='trace_clock_estimate')
      import c_int, c_int64_t, trace_clock_sample
      integer(c_int64_t), value :: send_ns, local_ns, receive_ns, resolution_ns
      type(trace_clock_sample), intent(out) :: sample
      integer(c_int) :: status
    end function

    function trace_set_clock_calibration(phase, reference_world_rank, driver_size, sample) &
        result(status) bind(C, name='trace_set_clock_calibration')
      import c_int, trace_clock_sample
      integer(c_int), value :: phase, reference_world_rank, driver_size
      type(trace_clock_sample), intent(in) :: sample
      integer(c_int) :: status
    end function
    subroutine trace_config_default(config) bind(C, name='trace_config_default')
      import trace_config
      type(trace_config), intent(out) :: config
    end subroutine

    function trace_validate_config(config) result(status) bind(C, name='trace_validate_config')
      import trace_config, c_int
      type(trace_config), intent(in) :: config
      integer(c_int) :: status
    end function

    function trace_initialize(config, process) result(status) bind(C, name='trace_initialize')
      import trace_config, trace_process, c_int
      type(trace_config), intent(in) :: config
      type(trace_process), intent(in) :: process
      integer(c_int) :: status
    end function

    function trace_finalize() result(status) bind(C, name='trace_finalize')
      import c_int
      integer(c_int) :: status
    end function

    function trace_is_enabled() result(enabled) bind(C, name='trace_is_enabled')
      import c_int
      integer(c_int) :: enabled
    end function

    function trace_set_step(step, model_date, model_seconds) result(status) bind(C, name='trace_set_step')
      import c_int, c_int64_t
      integer(c_int64_t), value :: step
      integer(c_int), value :: model_date, model_seconds
      integer(c_int) :: status
    end function

    function trace_set_phase(phase) result(status) bind(C, name='trace_set_phase')
      import c_int
      integer(c_int), value :: phase
      integer(c_int) :: status
    end function

    function trace_context_snapshot(context) result(status) bind(C, name='trace_context_snapshot')
      import c_int, trace_context
      type(trace_context), intent(out) :: context
      integer(c_int) :: status
    end function

    function trace_span_begin_context_c(name_id, context, span_id) &
        result(status) bind(C, name='trace_span_begin_context')
      import c_int, c_int64_t, c_ptr
      integer(c_int), value :: name_id
      type(c_ptr), value :: context
      integer(c_int64_t), intent(out) :: span_id
      integer(c_int) :: status
    end function

    function trace_callback_begin(name_id, component_id, instance, communicator_id, phase, invocation, span_id) &
        result(status) bind(C, name='trace_callback_begin')
      import c_int, c_int64_t
      integer(c_int), value :: name_id, component_id, instance, communicator_id, phase, invocation
      integer(c_int64_t), intent(out) :: span_id
      integer(c_int) :: status
    end function

    function trace_register_name_c(name, length, name_id) result(status) bind(C, name='trace_register_name')
      import c_char, c_int
      character(kind=c_char), intent(in) :: name(*)
      integer(c_int), value :: length
      integer(c_int), intent(out) :: name_id
      integer(c_int) :: status
    end function

    function trace_register_component(component_id, implementation_id, instance, communicator_id) &
        result(status) bind(C, name='trace_register_component')
      import c_int
      integer(c_int), value :: component_id, implementation_id, instance, communicator_id
      integer(c_int) :: status
    end function

    function trace_register_communicator(communicator_id, local_rank, size, nthreads) &
        result(status) bind(C, name='trace_register_communicator')
      import c_int
      integer(c_int), value :: communicator_id, local_rank, size, nthreads
      integer(c_int) :: status
    end function

    function trace_span_begin(name_id, component_id, instance, communicator_id, phase, invocation, span_id) &
        result(status) bind(C, name='trace_span_begin')
      import c_int, c_int64_t
      integer(c_int), value :: name_id, component_id, instance, communicator_id, phase, invocation
      integer(c_int64_t), intent(out) :: span_id
      integer(c_int) :: status
    end function

    function trace_span_end(span_id) result(status) bind(C, name='trace_span_end')
      import c_int, c_int64_t
      integer(c_int64_t), value :: span_id
      integer(c_int) :: status
    end function

    function trace_get_statistics(statistics) result(status) bind(C, name='trace_get_statistics')
      import trace_statistics, c_int
      type(trace_statistics), intent(out) :: statistics
      integer(c_int) :: status
    end function
  end interface

contains

  function trace_span_begin_context(name_id, span_id, context) result(status)
    integer(c_int), intent(in) :: name_id
    integer(c_int64_t), intent(out) :: span_id
    type(trace_context), target, optional, intent(in) :: context
    integer(c_int) :: status
    type(c_ptr) :: pointer
    pointer = c_null_ptr
    if (present(context)) pointer = c_loc(context)
    status = trace_span_begin_context_c(name_id, pointer, span_id)
  end function

  function trace_register_name(name, name_id) result(status)
    character(len=*), intent(in) :: name
    integer(c_int), intent(out) :: name_id
    integer(c_int) :: status
    status = trace_register_name_c(name, int(len_trim(name), c_int), name_id)
  end function

  function trace_set_string(destination, source) result(status)
    character(kind=c_char), intent(out) :: destination(:)
    character(len=*), intent(in) :: source
    integer(c_int) :: status
    integer :: character_index
    destination = c_null_char
    status = -1
    if (len_trim(source) >= size(destination)) return
    do character_index = 1, len_trim(source)
      destination(character_index) = source(character_index:character_index)
    end do
    status = trace_success
  end function

end module trace_mod
