module trace_mod
  use, intrinsic :: iso_c_binding
  implicit none
  private

  integer(c_int), parameter, public :: trace_success = 0, trace_limit = 1
  integer(c_int), parameter, public :: trace_phase_init = 1, trace_phase_run = 2, trace_phase_final = 3
  integer, parameter, public :: trace_name_length = 256, trace_path_length = 1024, trace_filter_length = 512

  type, bind(C), public :: trace_config
    integer(c_int) :: enabled, capture_init, capture_final, max_threads
    integer(c_int64_t) :: step_start, step_count, buffer_bytes
    character(kind=c_char) :: output_dir(trace_path_length)
    character(kind=c_char) :: components(trace_filter_length), ranks(trace_filter_length), nodes(trace_filter_length)
  end type

  type, bind(C), public :: trace_process
    integer(c_int) :: world_rank, driver_rank, driver_instance
    character(kind=c_char) :: run_id(trace_name_length)
  end type

  type, bind(C), public :: trace_statistics
    integer(c_int64_t) :: records, dropped_records, context_errors, incomplete_spans
    integer(c_int64_t) :: thread_limit_hits, name_limit_hits, clock_errors, event_bytes, metadata_bytes
    integer(c_int64_t) :: metadata_limit_hits
  end type

  public :: trace_config_default, trace_validate_config, trace_initialize, trace_finalize
  public :: trace_set_step, trace_is_enabled, trace_get_statistics
  public :: trace_register_name, trace_span_begin, trace_span_end, trace_set_string
  public :: trace_register_component, trace_register_communicator

  interface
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
