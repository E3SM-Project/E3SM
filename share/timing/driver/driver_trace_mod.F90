! Common host-callback tracing for the MCT and MOAB drivers.
! Compile without E3SM_HAVE_COMPONENT_TRACE for the preinstalled-GPTL fallback.
module driver_trace_mod
  use, intrinsic :: iso_c_binding, only: c_int, c_int64_t
  use mpi
  use shr_sys_mod, only: shr_sys_abort
  use shr_mpi_mod, only: shr_mpi_bcast
  use shr_nl_mod, only: find_group_name => shr_nl_find_group_name
#ifdef E3SM_HAVE_COMPONENT_TRACE
  use trace_mod
  use trace_config_mod, only: trace_get_config
#endif
  implicit none
  private
  public :: driver_trace_initialize, driver_trace_finalize, driver_trace_step
  public :: driver_trace_clock
  public :: driver_trace_enabled
  public :: driver_trace_register, driver_trace_begin, driver_trace_end
  public :: driver_trace_phase_begin, driver_trace_set_phase
  public :: driver_trace_register_communicator
  public :: driver_trace_component, driver_trace_init, driver_trace_run, driver_trace_final

  integer, parameter :: driver_trace_init=1, driver_trace_run=2, driver_trace_final=3
  type driver_trace_component
    integer(c_int) :: component=0, regions(4)=0, instance=0, communicator=0, invocation=0
    integer(c_int64_t) :: last_step=-1
  end type
  logical, save :: active=.false.
  integer(c_int64_t), save :: current_step=0
  integer, save :: current_phase=driver_trace_init
  integer, save :: output_unit=6
#ifdef E3SM_HAVE_COMPONENT_TRACE
  integer, save :: clock_communicator = MPI_COMM_NULL
  logical, save :: final_clock_check = .false.
  character(len=256), save :: component_models(10)='unknown'
  character(len=3), parameter :: component_slots(10) = &
       [character(len=3) :: 'atm', 'lnd', 'rof', 'ocn', 'ice', 'glc', 'wav', 'esp', 'iac', 'cpl']
#endif

contains

  logical function driver_trace_enabled()
    driver_trace_enabled = active
  end function

  subroutine driver_trace_initialize(filename, communicator, driver_instance, logunit)
    character(len=*), intent(in) :: filename
    integer, intent(in) :: communicator, driver_instance, logunit
#ifdef E3SM_HAVE_COMPONENT_TRACE
    type(trace_config) :: config
    type(trace_process) :: process
    integer :: rank, ierr, status, length, env_status, char_index, position
    integer :: date_values(8)
    integer(c_int64_t) :: ticks
    character(len=256) :: lid, run_id
    character(len=2) :: encoded
    interface
      function getpid() bind(C, name='getpid') result(pid)
        import c_int
        integer(c_int) :: pid
      end function
    end interface

    call trace_get_config(config)
    if (config%enabled == 0) return
    if (active) call shr_sys_abort('driver trace: collector already initialized')
    output_unit = logunit
    call MPI_Comm_rank(communicator, rank, ierr)
    if (ierr /= MPI_SUCCESS) call shr_sys_abort('driver trace: invalid startup communicator')
    call read_component_models(filename, communicator, rank)
    run_id = ''
    status = 0
    if (rank == 0) then
      call get_environment_variable('LID', lid, length=length, status=env_status)
      if (env_status == 0 .and. length > 0) then
        ! Escape underscores and other punctuation to keep filename encoding
        ! injective while meeting the collector's ASCII run-ID contract.
        run_id = 'LID_'
        position = 5
        do char_index = 1, length
          if (index('abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789-', lid(char_index:char_index)) > 0) then
            if (position > len(run_id)-1) exit
            run_id(position:position) = lid(char_index:char_index)
            position = position + 1
          else
            if (position+2 > len(run_id)-1) exit
            write(encoded, '(z2.2)') iachar(lid(char_index:char_index))
            run_id(position:position+2) = '_'//encoded
            position = position + 3
          endif
        enddo
        if (char_index <= length) status = -1
      else if (env_status == -1) then
        status = -1
      else
        call date_and_time(values=date_values)
        call system_clock(count=ticks)
        write(run_id, '(a,i4.4,5i2.2,a,i3.3,a,i0,a,i0)') 'direct_', &
             date_values(1:3), date_values(5:7), '_', date_values(8), '_', ticks, '_', getpid()
      endif
    endif
    call shr_mpi_bcast(status, communicator)
    if (status /= 0) call shr_sys_abort('driver trace: LID exceeds the encoded run-ID capacity')
    call shr_mpi_bcast(run_id, communicator)
    call MPI_Comm_rank(MPI_COMM_WORLD, process%world_rank, ierr)
    if (ierr /= MPI_SUCCESS) call shr_sys_abort('driver trace: world-rank query failed')
    process%driver_rank = rank
    process%driver_instance = driver_instance
    status = trace_set_string(process%run_id, run_id)
    if (status /= 0) call shr_sys_abort('driver trace: invalid run ID')
    status = trace_initialize(config, process)
    if (status /= 0) then
      write(output_unit, *) 'driver trace initialization failed; status ', status, ' run ', trim(run_id)
      call shr_sys_abort('driver trace: unable to initialize requested capture')
    endif
    current_step = 0
    current_phase = driver_trace_init
    active = .true.
    final_clock_check = config%clock_check_final /= 0
    ! A private communicator isolates calibration tags from model traffic.
    call MPI_Comm_dup(communicator, clock_communicator, ierr)
    call check_clock_mpi(ierr)
    call calibrate_clock(driver_trace_init)
    if (.not. final_clock_check) then
      call MPI_Comm_free(clock_communicator, ierr)
      call check_clock_mpi(ierr)
    endif
    if (rank == 0) write(output_unit, *) 'Component trace capture: ', trim(run_id)
#else
    call require_disabled(filename, communicator)
#endif
  end subroutine

  subroutine driver_trace_register(component, name, instance, communicator)
    type(driver_trace_component), intent(out) :: component
    character(len=*), intent(in) :: name
    integer, intent(in) :: instance, communicator
#ifdef E3SM_HAVE_COMPONENT_TRACE
    integer :: status, region, slot
    integer(c_int) :: implementation
    character(len=256) :: model
    character(len=12), parameter :: suffixes(4) = &
         [character(len=12) :: '.init', '.run.phase0', '.run.phase1', '.final']
#endif
    component = driver_trace_component()
    if (.not. active) return
    component%instance = instance
    component%communicator = communicator
#ifdef E3SM_HAVE_COMPONENT_TRACE
    status = trace_register_name(trim(name), component%component)
    if (status < 0) call shr_sys_abort('driver trace: invalid component name')
    do region = 1, 4
      status = trace_register_name(trim(name)//trim(suffixes(region)), component%regions(region))
      if (status < 0) call shr_sys_abort('driver trace: invalid callback region name')
    enddo
    model = 'unknown'
    do slot = 1, size(component_slots)
      if (name == component_slots(slot)) model = component_models(slot)
    enddo
    status = trace_register_name(trim(model), implementation)
    if (status < 0) call shr_sys_abort('driver trace: invalid implementation name')
    if (component%component == 0 .or. implementation == 0) return
    status = trace_register_component(component%component, implementation, &
         int(instance,c_int), int(communicator,c_int))
    if (status < 0) call shr_sys_abort('driver trace: conflicting component metadata')
#endif
  end subroutine

  subroutine driver_trace_register_communicator(id, group, nthreads)
    integer, intent(in) :: id, group, nthreads
#ifdef E3SM_HAVE_COMPONENT_TRACE
    integer :: local_rank, group_size, status
#ifndef E3SM_TRACE_SERIAL_MPI
    integer :: ierr
#endif
    if (.not. active) return
    if (group == MPI_GROUP_NULL) then
      local_rank = -1
      group_size = 0
#ifdef E3SM_TRACE_SERIAL_MPI
    else if (group == MPI_GROUP_EMPTY) then
      local_rank = -1
      group_size = 0
    else
      ! The bundled serial MPI has no group-rank/size queries. Its only
      ! nonempty group contains the single process, at local rank zero.
      local_rank = 0
      group_size = 1
#else
    else
      ! Existing driver groups are valid on nonmembers too. These are local
      ! MPI operations; no new communicator creation or collective is needed.
      call MPI_Group_rank(group, local_rank, ierr)
      if (ierr /= MPI_SUCCESS) call shr_sys_abort('driver trace: group rank query failed')
      if (local_rank == MPI_UNDEFINED) local_rank = -1
      call MPI_Group_size(group, group_size, ierr)
      if (ierr /= MPI_SUCCESS) call shr_sys_abort('driver trace: group size query failed')
#endif
    endif
    status = trace_register_communicator(int(id,c_int), int(local_rank,c_int), &
         int(group_size,c_int), int(nthreads,c_int))
    if (status < 0) call shr_sys_abort('driver trace: conflicting communicator metadata')
#endif
  end subroutine

#ifdef E3SM_HAVE_COMPONENT_TRACE
  subroutine check_clock_mpi(status)
    integer, intent(in) :: status
    ! A failed exchange cannot safely leave peers waiting for protocol messages.
    if (status /= MPI_SUCCESS) call shr_sys_abort('driver trace: clock calibration communication failed')
  end subroutine

  subroutine calibrate_clock(phase)
    integer, intent(in) :: phase
    integer, parameter :: request_tag=101, response_tag=102, result_tag=103
    integer :: rank, ranks, reference, peer, trial, ierr, valid_samples
    integer(c_int) :: resolution_status, start_status, end_status, status
    integer(c_int64_t) :: resolution, sent, received, request(1), response(3), result(5)
    type(trace_clock_sample) :: best, candidate

    call MPI_Comm_rank(clock_communicator, rank, ierr)
    call check_clock_mpi(ierr)
    call MPI_Comm_size(clock_communicator, ranks, ierr)
    call check_clock_mpi(ierr)
    reference = 0
    if (rank == 0) then
      call MPI_Comm_rank(MPI_COMM_WORLD, reference, ierr)
      call check_clock_mpi(ierr)
    endif
    call MPI_Bcast(reference, 1, MPI_INTEGER, 0, clock_communicator, ierr)
    call check_clock_mpi(ierr)
    resolution_status = trace_clock_resolution(resolution)
    best = trace_clock_sample(0_c_int64_t, 0_c_int64_t, 0_c_int64_t, 0_c_int64_t, 0_c_int)

    if (rank == 0) then
      status = trace_clock_now(sent)
      if (status == trace_success .and. resolution_status == trace_success) then
        best%local_ns = sent
        best%reference_ns = sent
        best%samples = 1
      endif
      status = trace_set_clock_calibration(int(phase,c_int), int(reference,c_int), int(ranks,c_int), best)
      if (status == -1 .or. status == -2) call shr_sys_abort('driver trace: invalid clock calibration metadata')
      do peer = 1, ranks-1
        best = trace_clock_sample(0_c_int64_t, 0_c_int64_t, 0_c_int64_t, 0_c_int64_t, 0_c_int)
        valid_samples = 0
        do trial = 1, trace_clock_exchanges
          start_status = trace_clock_now(sent)
          request(1) = trial
          call MPI_Send(request, 1, MPI_INTEGER8, peer, request_tag, clock_communicator, ierr)
          call check_clock_mpi(ierr)
          call MPI_Recv(response, 3, MPI_INTEGER8, peer, response_tag, clock_communicator, MPI_STATUS_IGNORE, ierr)
          call check_clock_mpi(ierr)
          end_status = trace_clock_now(received)
          if (start_status /= trace_success .or. end_status /= trace_success .or. &
              resolution_status /= trace_success .or. response(3) /= trace_success) cycle
          if (response(2) < 0 .or. response(2) > huge(resolution)-resolution) cycle
          status = trace_clock_estimate(sent, response(1), received, resolution+response(2), candidate)
          if (status /= trace_success) cycle
          valid_samples = valid_samples + 1
          if (best%samples == 0 .or. candidate%uncertainty_ns < best%uncertainty_ns) best = candidate
        enddo
        result = [best%local_ns, best%reference_ns, best%uncertainty_ns, best%roundtrip_ns, &
                  int(valid_samples,c_int64_t)]
        call MPI_Send(result, 5, MPI_INTEGER8, peer, result_tag, clock_communicator, ierr)
        call check_clock_mpi(ierr)
      enddo
    else
      do trial = 1, trace_clock_exchanges
        call MPI_Recv(request, 1, MPI_INTEGER8, 0, request_tag, clock_communicator, MPI_STATUS_IGNORE, ierr)
        call check_clock_mpi(ierr)
        status = trace_clock_now(response(1))
        response(2) = resolution
        response(3) = merge(status, resolution_status, status /= trace_success)
        call MPI_Send(response, 3, MPI_INTEGER8, 0, response_tag, clock_communicator, ierr)
        call check_clock_mpi(ierr)
      enddo
      call MPI_Recv(result, 5, MPI_INTEGER8, 0, result_tag, clock_communicator, MPI_STATUS_IGNORE, ierr)
      call check_clock_mpi(ierr)
      best = trace_clock_sample(result(1), result(2), result(3), result(4), int(result(5),c_int))
      status = trace_set_clock_calibration(int(phase,c_int), int(reference,c_int), int(ranks,c_int), best)
      if (status == -1 .or. status == -2) call shr_sys_abort('driver trace: invalid clock calibration metadata')
    endif
    ! Clock read/measurement loss is retained in each rank's collector metadata
    ! and statistics; all protocol messages complete before model work resumes.
  end subroutine

  subroutine read_component_models(filename, communicator, rank)
    character(len=*), intent(in) :: filename
    integer, intent(in) :: communicator, rank
    character(len=1024) :: trace_component_models(10)
    integer :: unit, status, ierr, slot
    namelist /trace_metadata/ trace_component_models

    trace_component_models = 'unknown'
    status = 0
    if (rank == 0) then
      open(newunit=unit, file=trim(filename), status='old', action='read', iostat=status)
      if (status == 0) then
        call find_group_name(unit, 'trace_metadata', ierr)
        if (ierr == 0) read(unit, nml=trace_metadata, iostat=status)
        close(unit)
      endif
      do slot = 1, size(component_models)
        if (len_trim(trace_component_models(slot)) > 255) status = -1
        if (len_trim(trace_component_models(slot)) == 0) trace_component_models(slot) = 'unknown'
      enddo
    endif
    call shr_mpi_bcast(status, communicator)
    if (status /= 0) call shr_sys_abort('driver trace: trace_metadata read failed')
    do slot = 1, size(component_models)
      call shr_mpi_bcast(trace_component_models(slot), communicator)
      component_models(slot) = trace_component_models(slot)
    enddo
  end subroutine
#endif

  subroutine driver_trace_step(model_date, model_seconds)
    integer, intent(in) :: model_date, model_seconds
    if (.not. active) return
    current_step = current_step + 1
    current_phase = driver_trace_run
    call driver_trace_clock(model_date, model_seconds)
  end subroutine

  subroutine driver_trace_clock(model_date, model_seconds)
    integer, intent(in) :: model_date, model_seconds
#ifdef E3SM_HAVE_COMPONENT_TRACE
    integer :: status
    if (.not. active) return
    ! Step changes are control operations, outside component callbacks.
    status = trace_set_step(current_step, model_date, model_seconds)
    if (status == -1 .or. status == -2) call shr_sys_abort('driver trace: invalid step metadata or collector state')
#endif
  end subroutine

  subroutine driver_trace_set_phase(phase)
    integer, intent(in) :: phase
#ifdef E3SM_HAVE_COMPONENT_TRACE
    integer :: status
#endif
    if (.not. active) return
    if (phase < driver_trace_init .or. phase > driver_trace_final) then
      call shr_sys_abort('driver trace: invalid lifecycle phase')
    endif
    current_phase = phase
#ifdef E3SM_HAVE_COMPONENT_TRACE
    status = trace_set_phase(int(phase,c_int))
#endif
  end subroutine

  subroutine driver_trace_phase_begin(name, communicator, token)
    character(len=*), intent(in) :: name
    integer, intent(in) :: communicator
    integer(c_int64_t), intent(out) :: token
#ifdef E3SM_HAVE_COMPONENT_TRACE
    integer(c_int) :: region
    integer :: status
#endif
    token = 0
    if (.not. active) return
#ifdef E3SM_HAVE_COMPONENT_TRACE
    ! Names are interned in the collector's bounded table. Coupler spans use
    ! component zero (the cpl filter), never the destination component slot.
    status = trace_register_name(trim(name), region)
    if (status < 0) call shr_sys_abort('driver trace: invalid coupler region name')
    if (region == 0) return
    status = trace_span_begin(region, 0_c_int, 0_c_int, int(communicator,c_int), &
         int(current_phase,c_int), 0_c_int, token)
#endif
  end subroutine

  subroutine driver_trace_begin(component, phase, token, callback_phase)
    type(driver_trace_component), intent(inout) :: component
    integer, intent(in) :: phase
    integer(c_int64_t), intent(out) :: token
    integer, optional, intent(in) :: callback_phase
#ifdef E3SM_HAVE_COMPONENT_TRACE
    integer :: region, status
#endif
    token = 0
    if (.not. active) return
#ifdef E3SM_HAVE_COMPONENT_TRACE
    if (component%last_step /= current_step) then
      component%last_step = current_step
      component%invocation = 0
    endif
    if (component%invocation == huge(component%invocation)) then
      call shr_sys_abort('driver trace: invocation counter overflow')
    endif
    component%invocation = component%invocation + 1
    select case(phase)
    case(driver_trace_init)
      region = 1
    case(driver_trace_run)
      region = 3
      if (present(callback_phase)) region = 2 + callback_phase
      if (region < 2 .or. region > 3) call shr_sys_abort('driver trace: invalid callback phase')
    case(driver_trace_final)
      region = 4
    case default
      call shr_sys_abort('driver trace: invalid capture phase')
    end select
    if (component%component == 0 .or. component%regions(region) == 0) return
    status = trace_callback_begin(component%regions(region), component%component, component%instance, &
         component%communicator, int(phase,c_int), component%invocation, token)
    ! The collector records loss and context/clock errors. Event failures must
    ! not interrupt model work; final statistics report incomplete capture.
#endif
  end subroutine

  subroutine driver_trace_end(token)
    integer(c_int64_t), intent(in) :: token
#ifdef E3SM_HAVE_COMPONENT_TRACE
    integer :: status
    if (.not. active) return
    status = trace_span_end(token)
#endif
  end subroutine

  subroutine driver_trace_finalize()
#ifdef E3SM_HAVE_COMPONENT_TRACE
    type(trace_statistics) :: statistics
    integer :: status
    if (.not. active) return
    if (final_clock_check) then
      call calibrate_clock(driver_trace_final)
      call MPI_Comm_free(clock_communicator, status)
      call check_clock_mpi(status)
    endif
    status = trace_finalize()
    active = .false.
    if (status /= 0) call shr_sys_abort('driver trace: requested capture output failed')
    status = trace_get_statistics(statistics)
    if (statistics%dropped_records /= 0 .or. statistics%context_errors /= 0 .or. &
        statistics%incomplete_spans /= 0 .or. statistics%thread_limit_hits /= 0 .or. &
        statistics%name_limit_hits /= 0 .or. statistics%metadata_limit_hits /= 0 .or. statistics%clock_errors /= 0 .or. &
        statistics%cpu_dropped_records /= 0 .or. statistics%cpu_errors /= 0 .or. &
        statistics%cpu_thread_limit_hits /= 0 .or. statistics%gpu_errors /= 0 .or. &
        statistics%gpu_dropped_records /= 0 .or. statistics%gpu_correlation_errors /= 0 .or. &
        statistics%gpu_pending /= 0 .or. statistics%gpu_buffer_limit_hits /= 0) then
      write(output_unit, *) 'Component trace capture incomplete: ', statistics
    endif
#endif
  end subroutine

#ifndef E3SM_HAVE_COMPONENT_TRACE
  subroutine require_disabled(filename, communicator)
    character(len=*), intent(in) :: filename
    integer, intent(in) :: communicator
    ! Read only startup settings; this fallback imports no collector interfaces.
    logical :: trace_enable=.false., trace_capture_init, trace_capture_final, trace_clock_check_final
    integer(c_int64_t) :: trace_step_start, trace_step_count, trace_buffer_bytes, trace_cpu_buffer_bytes
    integer(c_int64_t) :: trace_gpu_buffer_bytes
    character(len=33) :: trace_gpu_backend
    character(len=1024) :: trace_output_dir
    character(len=512) :: trace_components, trace_ranks, trace_nodes
    integer :: rank, ierr, unit, status, trace_detail_limit, trace_cpu_sample_ms
    namelist /trace_inparm/ trace_enable, trace_capture_init, trace_capture_final, &
         trace_step_start, trace_step_count, trace_buffer_bytes, trace_output_dir, &
         trace_components, trace_ranks, trace_nodes, trace_detail_limit, trace_clock_check_final, &
         trace_cpu_sample_ms, trace_cpu_buffer_bytes, trace_gpu_backend, trace_gpu_buffer_bytes
    trace_enable = .false.
    status = 0
    call MPI_Comm_rank(communicator, rank, ierr)
    if (ierr /= MPI_SUCCESS) call shr_sys_abort('driver trace: invalid startup communicator')
    if (rank == 0) then
      open(newunit=unit, file=trim(filename), status='old', action='read', iostat=ierr)
      if (ierr == 0) then
        call find_group_name(unit, 'trace_inparm', ierr)
        if (ierr == 0) read(unit, nml=trace_inparm, iostat=status)
        close(unit)
      endif
    endif
    call shr_mpi_bcast(status, communicator)
    if (status /= 0) call shr_sys_abort('driver trace: trace_inparm read failed')
    call shr_mpi_bcast(trace_enable, communicator)
    if (trace_enable) call shr_sys_abort('driver trace: capture requires repository-built shared GPTL; rebuild the case')
  end subroutine
#endif

end module driver_trace_mod
