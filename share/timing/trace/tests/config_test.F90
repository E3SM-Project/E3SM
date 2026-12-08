program config_test
  use, intrinsic :: iso_c_binding, only: c_char, c_null_char
  use mpi
  use trace_mod
  use trace_config_mod
  use perf_mod, only: t_initf, t_finalizef, t_startf, t_stopf
  implicit none
  type(trace_config) :: config
  character(len=2048) :: filename
  character(len=16) :: mode, argument
  character(len=512) :: message
  character(len=4096) :: line
  integer :: rank, ierr, status, threads, repetition

  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
  call get_command_argument(1, filename)
  call get_command_argument(2, mode)
  call get_command_argument(3, argument)
  read(argument, *) threads
  ! Non-root deliberately has no input file. Configuration must be distributed.
  if (rank /= 0) filename = 'non-root-does-not-read-input'
  call trace_get_config(config)
  if (config%enabled /= 0) stop 2

  do repetition = 1, 2
    if (trim(mode) == 'reset' .and. repetition == 2) filename = 'missing-reset-input'
    if (trim(mode) == 'perf') then
      call t_initf(trim(filename), LogPrint=.false., mpicom=MPI_COMM_WORLD, &
                   MasterTask=(rank == 0), MaxThreads=threads)
      call t_startf('configuration_test')
      call t_stopf('configuration_test')
      call t_finalizef()
      status = 0
      message = ''
    else
      if (trim(mode) == 'local') then
        call trace_read_config(trim(filename), threads, status, message)
      else
        call trace_read_config(trim(filename), threads, status, message, MPI_COMM_WORLD)
      endif
    endif
    call trace_get_config(config)
    if (trace_is_enabled() /= 0) stop 3
  enddo

  write(line, '(a,15(i0,a),a)') 'CONFIG|', rank, '|', status, '|', config%enabled, '|', &
       config%max_threads, '|', config%capture_init, '|', config%capture_final, '|', &
       config%step_start, '|', config%step_count, '|', config%buffer_bytes, '|', &
       config%detail_limit, '|', config%clock_check_final, '|', &
       config%cpu_sample_ms, '|', config%cpu_buffer_bytes, '|', &
       config%gpu_backend, '|', config%gpu_buffer_bytes, '|', &
       from_c(config%output_dir)//'|'//from_c(config%components)//'|'// &
       from_c(config%ranks)//'|'//from_c(config%nodes)//'|'//trim(message)
  write(*, '(a)') trim(line)
  call MPI_Finalize(ierr)

contains

  function from_c(value) result(text)
    character(kind=c_char), intent(in) :: value(:)
    character(len=:), allocatable :: text
    integer :: index
    text = ''
    do index = 1, size(value)
      if (value(index) == c_null_char) exit
      text = text//value(index)
    enddo
  end function

end program
