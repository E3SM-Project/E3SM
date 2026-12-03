program fortran_test
  use, intrinsic :: iso_c_binding
  use trace_mod
  implicit none
  type(trace_config) :: config
  type(trace_process) :: process
  type(trace_statistics) :: statistics
  character(len=1024) :: output_dir
  integer(c_int) :: status, region, component
  integer(c_int64_t) :: span

  call get_command_argument(1, output_dir)
  call trace_config_default(config)
  config%enabled = 1
  config%buffer_bytes = 4096
  process%world_rank = 3
  process%driver_rank = 1
  process%driver_instance = 2
  status = trace_set_string(config%output_dir, trim(output_dir))
  if (status /= trace_success) stop 1
  status = trace_set_string(process%run_id, 'fortran')
  if (status /= trace_success) stop 2
  status = trace_initialize(config, process)
  if (status /= trace_success) stop 3
  status = trace_set_step(1_c_int64_t, 20000101_c_int, 0_c_int)
  if (status /= trace_success) stop 4
  status = trace_register_name('elm region', region)
  if (status /= trace_success) stop 5
  status = trace_register_name('lnd', component)
  if (status /= trace_success) stop 6
  status = trace_span_begin(region, component, 1_c_int, 4_c_int, trace_phase_run, 0_c_int, span)
  if (status /= trace_success) stop 7
  status = trace_span_end(span)
  if (status /= trace_success) stop 8
  status = trace_finalize()
  if (status /= trace_success) stop 9
  status = trace_get_statistics(statistics)
  if (status /= trace_success .or. statistics%records /= 3 .or. statistics%dropped_records /= 0) stop 10
end program
