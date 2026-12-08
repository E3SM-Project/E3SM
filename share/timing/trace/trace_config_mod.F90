! Startup configuration only. The driver owns collector initialization/finalization.
module trace_config_mod
  use, intrinsic :: iso_c_binding, only: c_int64_t
  use mpi
  use perf_utils, only: find_group_name
  use trace_mod, only: trace_config, trace_config_default, trace_validate_config, &
                       trace_set_string, trace_success, trace_path_length, trace_filter_length
  implicit none
  private
  public :: trace_read_config, trace_get_config

  type(trace_config), save :: startup_config
  logical, save :: config_read = .false.

contains

  subroutine trace_get_config(config)
    type(trace_config), intent(out) :: config
    if (.not. config_read) call trace_config_default(startup_config)
    config = startup_config
  end subroutine

  ! Called on the startup control thread. If supplied, communicator rank zero reads
  ! the file and distributes settings; no MPI calls occur on event producer paths.
  subroutine trace_read_config(filename, max_threads, status, message, communicator)
    character(len=*), intent(in) :: filename
    integer, intent(in) :: max_threads
    integer, intent(out) :: status
    character(len=*), intent(out) :: message
    integer, optional, intent(in) :: communicator
    logical :: trace_enable, trace_capture_init, trace_capture_final, trace_clock_check_final
    integer(c_int64_t) :: trace_step_start, trace_step_count, trace_buffer_bytes, trace_cpu_buffer_bytes
    integer(c_int64_t) :: trace_gpu_buffer_bytes
    character(len=33) :: trace_gpu_backend
    ! An extra character detects values exceeding the null-terminated API limits.
    character(len=trace_path_length) :: trace_output_dir
    character(len=trace_filter_length) :: trace_components, trace_ranks, trace_nodes
    integer :: rank, unit, io_status, ierr, trace_detail_limit, trace_cpu_sample_ms
    character(len=256) :: read_message
    namelist /trace_inparm/ trace_enable, trace_output_dir, trace_step_start, trace_step_count, &
         trace_capture_init, trace_capture_final, trace_components, trace_ranks, trace_nodes, trace_buffer_bytes, &
         trace_detail_limit, trace_clock_check_final, trace_cpu_sample_ms, trace_cpu_buffer_bytes, &
         trace_gpu_backend, trace_gpu_buffer_bytes

    call trace_config_default(startup_config)
    config_read = .true.
    trace_enable = .false.
    trace_capture_init = .false.
    trace_capture_final = .false.
    trace_clock_check_final = .false.
    trace_step_start = startup_config%step_start
    trace_step_count = startup_config%step_count
    trace_buffer_bytes = startup_config%buffer_bytes
    trace_cpu_buffer_bytes = startup_config%cpu_buffer_bytes
    trace_cpu_sample_ms = startup_config%cpu_sample_ms
    trace_gpu_backend = 'none'
    trace_gpu_buffer_bytes = startup_config%gpu_buffer_bytes
    trace_detail_limit = startup_config%detail_limit
    trace_output_dir = 'timing/trace'
    trace_components = '*'
    trace_ranks = '*'
    trace_nodes = '*'
    rank = 0
    status = trace_success
    message = ''
    if (present(communicator)) then
      call MPI_Comm_rank(communicator, rank, ierr)
      if (ierr /= MPI_SUCCESS) then
        status = -1
        message = 'trace_inparm: unable to query startup communicator'
        return
      endif
    endif

    if (rank == 0) then
      open(newunit=unit, file=trim(filename), status='old', action='read', iostat=io_status)
      ! Match perf_mod's existing behavior when the input file is absent.
      if (io_status == 0) then
        call find_group_name(unit, 'trace_inparm', status=io_status)
        if (io_status == 0) then
          read(unit, nml=trace_inparm, iostat=io_status, iomsg=read_message)
          if (io_status /= 0) then
            status = -1
            message = 'trace_inparm: namelist read failed: '//trim(read_message)
          endif
        endif
        close(unit)
      endif
    endif

    if (present(communicator)) then
      call MPI_Bcast(status, 1, MPI_INTEGER, 0, communicator, ierr)
      if (ierr /= MPI_SUCCESS) goto 900
      call MPI_Bcast(message, len(message), MPI_CHARACTER, 0, communicator, ierr)
      if (ierr /= MPI_SUCCESS) goto 900
      if (status /= trace_success) return
      call MPI_Bcast(trace_enable, 1, MPI_LOGICAL, 0, communicator, ierr)
      if (ierr /= MPI_SUCCESS) goto 900
    endif
    if (status /= trace_success .or. .not. trace_enable) return

    if (present(communicator)) then
      call MPI_Bcast(trace_capture_init, 1, MPI_LOGICAL, 0, communicator, ierr)
      if (ierr /= MPI_SUCCESS) goto 900
      call MPI_Bcast(trace_capture_final, 1, MPI_LOGICAL, 0, communicator, ierr)
      if (ierr /= MPI_SUCCESS) goto 900
      call MPI_Bcast(trace_step_start, 1, MPI_INTEGER8, 0, communicator, ierr)
      if (ierr /= MPI_SUCCESS) goto 900
      call MPI_Bcast(trace_step_count, 1, MPI_INTEGER8, 0, communicator, ierr)
      if (ierr /= MPI_SUCCESS) goto 900
      call MPI_Bcast(trace_clock_check_final, 1, MPI_LOGICAL, 0, communicator, ierr)
      if (ierr /= MPI_SUCCESS) goto 900
      call MPI_Bcast(trace_detail_limit, 1, MPI_INTEGER, 0, communicator, ierr)
      if (ierr /= MPI_SUCCESS) goto 900
      call MPI_Bcast(trace_buffer_bytes, 1, MPI_INTEGER8, 0, communicator, ierr)
      if (ierr /= MPI_SUCCESS) goto 900
      call MPI_Bcast(trace_cpu_buffer_bytes, 1, MPI_INTEGER8, 0, communicator, ierr)
      if (ierr /= MPI_SUCCESS) goto 900
      call MPI_Bcast(trace_cpu_sample_ms, 1, MPI_INTEGER, 0, communicator, ierr)
      if (ierr /= MPI_SUCCESS) goto 900
      call MPI_Bcast(trace_gpu_backend, len(trace_gpu_backend), MPI_CHARACTER, 0, communicator, ierr)
      if (ierr /= MPI_SUCCESS) goto 900
      call MPI_Bcast(trace_gpu_buffer_bytes, 1, MPI_INTEGER8, 0, communicator, ierr)
      if (ierr /= MPI_SUCCESS) goto 900
      call MPI_Bcast(trace_output_dir, len(trace_output_dir), MPI_CHARACTER, 0, communicator, ierr)
      if (ierr /= MPI_SUCCESS) goto 900
      call MPI_Bcast(trace_components, len(trace_components), MPI_CHARACTER, 0, communicator, ierr)
      if (ierr /= MPI_SUCCESS) goto 900
      call MPI_Bcast(trace_ranks, len(trace_ranks), MPI_CHARACTER, 0, communicator, ierr)
      if (ierr /= MPI_SUCCESS) goto 900
      call MPI_Bcast(trace_nodes, len(trace_nodes), MPI_CHARACTER, 0, communicator, ierr)
      if (ierr /= MPI_SUCCESS) goto 900
    endif

    startup_config%enabled = 1
    startup_config%capture_init = merge(1, 0, trace_capture_init)
    startup_config%capture_final = merge(1, 0, trace_capture_final)
    startup_config%max_threads = max_threads
    startup_config%step_start = trace_step_start
    startup_config%step_count = trace_step_count
    startup_config%buffer_bytes = trace_buffer_bytes
    startup_config%cpu_buffer_bytes = trace_cpu_buffer_bytes
    startup_config%cpu_sample_ms = trace_cpu_sample_ms
    startup_config%gpu_buffer_bytes = trace_gpu_buffer_bytes
    select case (trim(trace_gpu_backend))
    case ('none')
      startup_config%gpu_backend = 0
    case ('pti')
      startup_config%gpu_backend = 1
    case default
      status = -1
      message = 'trace_inparm: trace_gpu_backend must be none or pti'
      return
    end select
    startup_config%detail_limit = trace_detail_limit
    startup_config%clock_check_final = merge(1, 0, trace_clock_check_final)
    status = trace_set_string(startup_config%output_dir, trace_output_dir)
    if (status /= trace_success) then
      message = 'trace_inparm: trace_output_dir exceeds 1023 bytes'
      return
    endif
    status = trace_set_string(startup_config%components, trace_components)
    if (status == trace_success) status = trace_set_string(startup_config%ranks, trace_ranks)
    if (status == trace_success) status = trace_set_string(startup_config%nodes, trace_nodes)
    if (status /= trace_success) then
      message = 'trace_inparm: a component, rank, or node filter exceeds 511 bytes'
      return
    endif
    status = trace_validate_config(startup_config)
    if (status /= trace_success) then
      message = 'trace_inparm: invalid step window, thread/detail limit, sampling interval/budget, directory, or filters'
    endif
    return

900 status = -1
    message = 'trace_inparm: startup configuration broadcast failed'
  end subroutine

end module trace_config_mod
