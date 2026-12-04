program driver_test
  use, intrinsic :: iso_c_binding, only: c_int, c_int64_t, c_ptr, c_null_ptr, c_double
  use mpi
  use perf_mod, only: t_initf, t_finalizef, t_startf, t_stopf
  use driver_trace_mod
  implicit none
  type(driver_trace_component) :: atm1, atm2, ocn
  integer :: rank, ierr, instance, step, communicator, local_rank
  integer :: group, atm_group, ocn_group, group_size, empty_group
  integer(c_int64_t) :: token, phase_token, nested_token
  character(len=2048) :: filename
  character(len=16) :: argument, mode
  interface
    function check_driver_worker_context(component, parent) bind(C) result(status)
      import c_int, c_int64_t
      integer(c_int), value :: component
      integer(c_int64_t), value :: parent
      integer(c_int) :: status
    end function
  end interface

  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
  call get_command_argument(1, filename)
  call get_command_argument(2, argument)
  call get_command_argument(3, mode)
  read(argument, *) instance
  communicator = MPI_COMM_WORLD
  if (trim(mode) == 'reordered') then
    call MPI_Comm_split(MPI_COMM_WORLD, 0, -rank, communicator, ierr)
  endif
  if (trim(mode) == 'split') then
    call MPI_Comm_split(MPI_COMM_WORLD, rank, 0, communicator, ierr)
    instance = rank + 1
  endif
  call MPI_Comm_rank(communicator, local_rank, ierr)
  if (local_rank /= 0) filename = 'non-root-does-not-read-input'
  call t_initf(trim(filename), mpicom=communicator, MasterTask=(local_rank==0), &
               MaxThreads=1, LogPrint=.false.)
  call driver_trace_initialize(trim(filename), communicator, instance, 6)
  if (trim(mode) == 'repeat') call driver_trace_initialize(trim(filename), communicator, instance, 6)
  call driver_trace_register(atm1, 'atm', 1, 11)
  call driver_trace_register(atm2, 'atm', 2, 12)
  call driver_trace_register(ocn, 'ocn', 1, 13)
  call MPI_Comm_group(communicator, group, ierr)
  call MPI_Comm_size(communicator, group_size, ierr)
  call MPI_Group_incl(group, 1, [0], atm_group, ierr)
  call MPI_Group_incl(group, 1, [group_size-1], ocn_group, ierr)
  call driver_trace_register_communicator(11, atm_group, 1)
  call driver_trace_register_communicator(12, atm_group, 1)
  call driver_trace_register_communicator(13, ocn_group, 2)
  if (trim(mode) == 'groups') then
    call MPI_Group_incl(group, 0, [0], empty_group, ierr)
    call driver_trace_register_communicator(14, empty_group, 3)
    call driver_trace_register_communicator(15, MPI_GROUP_NULL, 4)
    call MPI_Group_free(empty_group, ierr)
  endif
  if (trim(mode) == 'conflict') call driver_trace_register_communicator(11, MPI_GROUP_NULL, 1)
  call MPI_Group_free(atm_group, ierr)
  call MPI_Group_free(ocn_group, ierr)
  call MPI_Group_free(group, ierr)
  call driver_trace_clock(20000101, 0)
  if (trim(mode) == 'phases') then
    call driver_trace_phase_begin('CPL:test_init', 7, phase_token)
    call driver_trace_end(phase_token)
  endif

  call driver_trace_begin(atm1, driver_trace_init, token)
  call driver_trace_end(token)
  call driver_trace_begin(atm2, driver_trace_init, token)
  call driver_trace_end(token)
  call driver_trace_begin(ocn, driver_trace_init, token)
  call driver_trace_end(token)
  do step = 1, 4
    call driver_trace_step(20000101, step*60)
    if (trim(mode) == 'phases') then
      call driver_trace_phase_begin('CPL:test_exchange', 7, phase_token)
      call driver_trace_phase_begin('CPL:test_mapping', 8, nested_token)
      call driver_trace_end(nested_token)
      call driver_trace_end(phase_token)
    endif
    ! Mimic participating-rank guards: atmosphere and ocean use disjoint ranks.
    if (rank == 0) then
      call driver_trace_begin(atm1, driver_trace_run, token, callback_phase=0)
      if (trim(mode) == 'gptl' .or. trim(mode) == 'gptl-disabled') call exercise_gptl()
      if (trim(mode) == 'context' .and. driver_trace_enabled()) then
        if (check_driver_worker_context(atm1%component, token) /= 0) stop 1
      endif
      call driver_trace_end(token)
      call driver_trace_begin(atm1, driver_trace_run, token, callback_phase=1)
      call driver_trace_end(token)
      call driver_trace_begin(atm2, driver_trace_run, token)
      call driver_trace_end(token)
    else
      call driver_trace_begin(ocn, driver_trace_run, token)
      call driver_trace_end(token)
    endif
  enddo
  ! Terminal step marker, after the final loop and before finalization work.
  call driver_trace_step(20000101, 240)
  call driver_trace_set_phase(driver_trace_final)
  if (trim(mode) == 'phases') then
    call driver_trace_phase_begin('CPL:test_final', 7, phase_token)
    call driver_trace_end(phase_token)
  endif
  call driver_trace_begin(atm1, driver_trace_final, token)
  call driver_trace_end(token)
  call driver_trace_begin(atm2, driver_trace_final, token)
  call driver_trace_end(token)
  call driver_trace_begin(ocn, driver_trace_final, token)
  call driver_trace_end(token)
  call driver_trace_finalize()
  call driver_trace_finalize()
  if (trim(mode) == 'collision') call driver_trace_initialize(trim(filename), communicator, instance, 6)
  call t_finalizef()
  write(*, '(a,i0)') 'DRIVER_FINISHED ', rank
  call MPI_Finalize(ierr)
contains
  subroutine exercise_gptl()
    integer, external :: GPTLstart, GPTLstop, GPTLstart_handle, GPTLstop_handle
    integer, external :: GPTLprefix_set, GPTLprefix_unset, GPTLstartstop_vals
    integer :: status
    type(c_ptr) :: handle
    status = GPTLprefix_set('f/')
    if (status /= 0) stop 2
    call t_startf('fortran_parent')
    status = GPTLstart('fortran_child')
    if (status /= 0) stop 2
    status = GPTLstop('fortran_child')
    if (status /= 0) stop 2
    handle = c_null_ptr
    status = GPTLstart_handle('fortran_handle', handle)
    if (status /= 0) stop 2
    status = GPTLstop_handle('fortran_handle', handle)
    if (status /= 0) stop 2
    call t_stopf('fortran_parent')
    status = GPTLstartstop_vals('fortran_aggregate', 1.5_c_double, 2)
    if (status /= 0) stop 2
    status = GPTLprefix_unset()
    if (status /= 0) stop 2
  end subroutine
end program
