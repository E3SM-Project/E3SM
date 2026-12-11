! Copyright (c) 2013-2018,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICENSE file
! distributed with this code, or at http://mpas-dev.github.io/license.html
!
module li_core

   use mpas_framework
   use mpas_timekeeping
   use mpas_log

   use li_analysis_driver
   use li_velocity
   use li_setup
   use li_mask
   use li_mesh
   use li_config

   implicit none
   private


   !--------------------------------------------------------------------
   !
   ! Public member functions
   !
   !--------------------------------------------------------------------

   public :: li_core_init, &
             li_core_run, &
             li_core_finalize, &
             li_simulation_clock_init, &
             li_core_initial_solve

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------


!***********************************************************************

   contains

!***********************************************************************



!***********************************************************************
!
!  function li_core_init
!
!> \brief   Initializes land ice core
!> \author  Matt Hoffman
!> \date    11 September 2013
!> \details
!>  This routine initializes the land ice core.
!
!-----------------------------------------------------------------------

   function li_core_init(domain, startTimeStamp) result(err)

      use mpas_derived_types
      use mpas_pool_routines
      use mpas_stream_manager
      use li_velocity
      use li_velocity_external
      use li_thermal
      use li_setup
      use li_constants
      use li_subglacial_hydro
      use li_bedtopo
      use li_advection
      use li_time_average_coupled
!!!      use mpas_tracer_advection
!!!      use li_global_diagnostics

      implicit none

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: domain  !< Input/output: Domain

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------
      character(len=*), intent(out) :: startTimeStamp   !< Output: starting time stamp

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------
      type (block_type), pointer :: block
      type (MPAS_Time_Type) :: startTime
      integer :: i, err, err_tmp, globalErr
      logical, pointer :: config_do_restart
      real (kind=RKIND), pointer :: deltat  ! variable in each block
      real (kind=RKIND) :: dtSeconds ! local variable
      type (MPAS_Pool_type), pointer :: meshPool, geometryPool, velocityPool, timeAveragingPool
      type (MPAS_TimeInterval_type) :: timeStepInterval
      character (len=StrKIND), pointer :: xtime, simulationStartTime
      real (kind=RKIND), pointer :: daysSinceStart
      integer, dimension(:), pointer :: cellProcID
      type (MPAS_Time_type) :: xtime_timeType, simulationStartTime_timeType
      type (MPAS_stream_list_type), pointer :: stream_cursor
      type (MPAS_Alarm_type), pointer :: alarm_cursor
      character (len=StrKIND) :: actualWhen
      integer :: streamErr
      character (len=StrKIND), pointer :: config_fem_extension_method
      character (len=StrKIND), pointer :: femExtensionMethod
      character (len=StrKIND) :: resolvedFemExtensionMethod
      character (len=StrKIND) :: meshStreamID
      integer :: femExtAttErr

      err = 0
      err_tmp = 0
      globalErr = 0
      streamErr = 0
      femExtAttErr = 0

      call li_config_init(domain % configs)
      call mpas_pool_get_config(domain % configs, 'config_do_restart', config_do_restart)

      ! A zero or negative config_ice_density or config_ocean_density in the
      ! namelist means: use the value from E3SM's Physical Constants Dictionary
      ! (PCD), which li_constants takes from shr_const_mod
      call resolve_shared_density(domain, 'config_ice_density', rho_ice)
      call resolve_shared_density(domain, 'config_ocean_density', rho_iceshelf_seawater)

      !
      ! Initialize config option settings as needed
      !
      call li_setup_config_options( domain, err_tmp )
      err = ior(err, err_tmp)

      if (config_do_restart) then
         call mpas_log_write("This is a restart: read stream 'restart'.")
         call mpas_timer_start('io_read', .false.)
         call mpas_stream_mgr_read(domain % streamManager, streamID='restart', ierr=err_tmp)
         call mpas_timer_stop('io_read')
         err = ior(err, err_tmp)
         call mpas_timer_start('reset_io_alarms', .false.)
         call MPAS_stream_mgr_reset_alarms(domain % streamManager, streamID='restart', ierr=err_tmp)
         err = ior(err, err_tmp)
         call mpas_timer_stop('reset_io_alarms')
      else
         call mpas_log_write("This is not a restart: read input streams with alarm ringing at initial time.")
         call mpas_log_write("  (Streams with input_interval='initial_only', " // &
                             "plus streams whose input_interval matches the start time.)")
         call mpas_timer_start('io_read', .false.)
         call mpas_stream_mgr_read(domain % streamManager, readInputOutputStreams=.false., ierr=err_tmp)
         call mpas_timer_stop('io_read')
         err = ior(err, err_tmp)
         call mpas_timer_start('reset_io_alarms', .false.)
         call mpas_stream_mgr_reset_alarms(domain % streamManager, direction=MPAS_STREAM_INPUT, ierr=err_tmp)
         err = ior(err, err_tmp)
         call mpas_timer_stop('reset_io_alarms')
      end if
      call mpas_timer_start('reset_io_alarms', .false.)
      call mpas_stream_mgr_reset_alarms(domain % streamManager, direction=MPAS_STREAM_OUTPUT, ierr=err_tmp)
      err = ior(err, err_tmp)
      call mpas_timer_stop('reset_io_alarms')

      !
      ! Resolve config_fem_extension_method='auto' using the 'fem_extension_method'
      ! global attribute from whichever mesh/restart file was just read above.  This
      ! allows a run to automatically continue using whatever extension method was
      ! used to produce its initial condition (e.g. a restart file written by an
      ! earlier version of the model), rather than silently switching methods
      ! mid-run-chain.  The resolved value (never 'auto') is stored in the
      ! femExtensionMethod registry variable (below, once meshPool is available for
      ! each block) rather than overwriting config_fem_extension_method, since the
      ! latter should continue to reflect what the user actually requested.  The
      ! resolved value is then (re-)written as a global attribute to all
      ! subsequently-written restart and output files so that this provenance is
      ! always self-documenting and 'auto' can be resolved consistently on any future
      ! restart from those files.
      call mpas_pool_get_config(domain % configs, 'config_fem_extension_method', config_fem_extension_method)
      if (trim(config_fem_extension_method) == 'auto') then
         meshStreamID = 'input'
         if (config_do_restart) meshStreamID = 'restart'
         call MPAS_stream_mgr_get_att(domain % streamManager, trim(meshStreamID), &
            'fem_extension_method', resolvedFemExtensionMethod, ierr=femExtAttErr)
         if ( (femExtAttErr /= MPAS_STREAM_MGR_NOERR) .or. &
              ( (trim(resolvedFemExtensionMethod) /= 'ismip6-era') .and. &
                (trim(resolvedFemExtensionMethod) /= 'ismip7-era') .and. &
                (trim(resolvedFemExtensionMethod) /= 'flat-cliff') .and. &
                (trim(resolvedFemExtensionMethod) /= 'ismip6-era-landcap') ) ) then
            call mpas_log_write("config_fem_extension_method='auto' but a valid " // &
               "'fem_extension_method' global attribute was not found in stream '" // &
               trim(meshStreamID) // "'.  Defaulting to 'ismip6-era'.", MPAS_LOG_WARN)
            resolvedFemExtensionMethod = 'ismip6-era'
         end if
         call mpas_log_write("config_fem_extension_method='auto' resolved to '" // &
            trim(resolvedFemExtensionMethod) // "' from stream '" // trim(meshStreamID) // "'.")
      else
         resolvedFemExtensionMethod = trim(config_fem_extension_method)
      end if
      ! Record the resolved fem extension method as a global attribute on the 'restart'
      ! and 'output' streams, so it can be recovered by a subsequent 'auto' run that
      ! restarts from one of those files.  (These streams already exist by this point in
      ! initialization, so an explicit streamID must be given for the attribute to take
      ! effect; see MPAS_stream_mgr_add_att()'s documentation.)
      call MPAS_stream_mgr_add_att(domain % streamManager, 'fem_extension_method', &
         trim(resolvedFemExtensionMethod), streamID='restart', ierr=err_tmp)
      err = ior(err, err_tmp)
      call MPAS_stream_mgr_add_att(domain % streamManager, 'fem_extension_method', &
         trim(resolvedFemExtensionMethod), streamID='output', ierr=err_tmp)
      err = ior(err, err_tmp)

      !
      ! Read time-varying inputs, if present (i.e., forcing)
      !
      ! Note: The stream manager will not read streams with input_interval set to a time interval on init
      ! But in general, we want that behavior - we do not want to have to wait a whole time step (or input_interval)
      ! before having forcing applied.  Therefore, we must force those streams to be read here.
      call mpas_timer_start('io_read', .false.)
      call mpas_log_write("Looking for recurring input streams (forcing) that should be forced to be read at the initial time.")
      stream_cursor => domain % streamManager % streams % head
      do while (associated(stream_cursor))
         if (stream_cursor % direction == MPAS_STREAM_INPUT) then
            ! Only consider streams of direction input (don't consider input/output streams)
            if (trim(stream_cursor % name) == 'restart') then
               ! Don't want to read the special 'restart' stream here
               ! Note could also use the readInputOutputStreams optional argument to mpas_stream_mgr_read below instead.
               ! That would provide more general behavior of ignoring any INPUT_OUTPUT stream, not just 'restart'.
               stream_cursor => stream_cursor % next
               cycle
            endif
            ! Only force a read of streams that are recurring.  To find out if a stream is recurring, we need to
            ! get its input alarm.  To find the alarm, loop over the alarms in the stream manager's clock until we find it.
            alarm_cursor => domain % streamManager % streamClock % alarmListHead
            do while (associated(alarm_cursor))
               if (trim(alarm_cursor % alarmID) == (trim(stream_cursor % name)//'_input')) then
                  ! We found the stream we are looking for
                  if (alarm_cursor % isRecurring) then
                     ! Force a read of this stream, and use the latest before time available in the file
                     call mpas_stream_mgr_read(domain % streamManager, streamID = stream_cursor % name, rightNow = .true., &
                             whence = MPAS_STREAM_LATEST_BEFORE, saveActualWhen=.true., ierr=err_tmp)
                     err = ior(err, err_tmp)
                     call mpas_get_time(stream_cursor%mostRecentAccessTime,  dateTimeString=actualWhen, ierr=err_tmp)
                     err = ior(err, err_tmp)
                     call mpas_log_write("  * Forced an initial read of input stream '" // trim(stream_cursor%name) // &
                             "' from time: " // trim(actualWhen))
                  endif
                  exit ! skip the rest of this loop - we processed the alarm we were looking for
               endif
               alarm_cursor => alarm_cursor % next
            end do
         end if ! if stream direction is INPUT
         stream_cursor => stream_cursor % next
      end do
      call mpas_timer_stop('io_read')
      call mpas_timer_start('reset_io_alarms', .false.)
      call mpas_stream_mgr_reset_alarms(domain % streamManager, direction=MPAS_STREAM_INPUT, ierr=err_tmp)
      err = ior(err, err_tmp)
      call mpas_timer_stop('reset_io_alarms')
      call mpas_log_write("Finished processing recurring input streams at initial time.")

      ! ===
      ! Initialize land ice mesh public paramters
      call li_meshCreate(domain)
      ! ===

      ! ===
      ! Initialize some time stuff on each block
      ! ===
      ! Set startTimeStamp based on the start time of the simulation clock
      startTime = mpas_get_clock_time(domain % clock, MPAS_START_TIME, err_tmp)
      call mpas_get_time(startTime, dateTimeString=startTimeStamp) ! Get the start time as a time stamp
      err = ior(err, err_tmp)

      timeStepInterval = mpas_get_clock_timestep(domain % clock, ierr=err_tmp)  ! get timestep interval object
      err = ior(err,err_tmp)
      call mpas_get_timeInterval(timeStepInterval, StartTimeIn=startTime, dt=dtSeconds, ierr=err_tmp)  ! Get config dt in seconds
      err = ior(err,err_tmp)

      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)

         ! Assign initial time stamp
         call mpas_pool_get_array(meshPool, 'xtime', xtime)
         xtime = startTimeStamp

         ! Set simulationStartTime on a cold start only - it should have been read from restart otherwise
         call mpas_pool_get_array(meshPool, 'simulationStartTime', simulationStartTime)
         if (trim(simulationStartTime)=="no_date_available") then
            if (config_do_restart) then
               call mpas_log_write("simulationStartTime is undefined but this is a restart, " // &
                  "so setting its value to the current start time which may be incorrect.", MPAS_LOG_WARN)
            endif
            simulationStartTime = startTimeStamp
         elseif ((trim(simulationStartTime)/="no_date_available") .and. (.not. config_do_restart)) then
            call mpas_log_write("This is a cold start but simulationStartTime is already defined, " // &
               "so its value may be incorrect.", MPAS_LOG_WARN)
         endif

         ! compute time since start of simulation, in days
         call mpas_pool_get_array(meshPool, 'daysSinceStart',daysSinceStart)
         call mpas_set_time(xtime_timeType, dateTimeString=xtime)
         call mpas_set_time(simulationStartTime_timeType, dateTimeString=simulationStartTime)
         call mpas_get_timeInterval(xtime_timeType - simulationStartTime_timeType,dt=daysSinceStart)
         daysSinceStart = daysSinceStart / seconds_per_day

         ! Initialize dt in seconds
         call mpas_pool_get_array(meshPool, 'deltat', deltat)
         deltat = dtSeconds

         ! Record the resolved (never 'auto') fem extension method, so
         ! li_velocity_external_block_init (called below via li_velocity_init) can use
         ! it without needing to know about 'auto' or re-resolve it itself.
         call mpas_pool_get_array(meshPool, 'femExtensionMethod', femExtensionMethod)
         femExtensionMethod = resolvedFemExtensionMethod

         block => block % next
      end do

      ! ===
      ! This is where li_updateMeshFIelds would be called if we wanted to be consistent with mpas-ocean.
      ! We don't currently think this needs to be called, so leaving it out for now.
      ! ===

      ! ===
      ! === Initialize modules ===
      ! ===

      call li_velocity_init(domain, err_tmp)
      err = ior(err, err_tmp)

!!!      call mpas_tracer_advection_init(err_tmp)  ! Calling signature may be incorrect here.
!!!      err = ior(err,err_tmp)

      ! ===
      ! === Initialize blocks ===
      ! ===
      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_array(meshPool, 'cellProcID', cellProcID)
         cellProcID(:) = domain % dminfo % my_proc_id

         call landice_init_block(block, domain % dminfo, err_tmp)
         err = ior(err, err_tmp)

         block => block % next
      end do

      ! Update mask and geometry
      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'velocity', velocityPool)
         call mpas_pool_get_subpool(block % structs, 'geometry', geometryPool)
         call mpas_pool_get_subpool(block % structs, 'timeAveraging', timeAveragingPool)

         call li_calculate_mask(meshPool, velocityPool, geometryPool, err_tmp)
         err = ior(err, err_tmp)
         call li_update_geometry(geometryPool)

         block => block % next
      end do

      ! initialize thermal solver
      ! Note: This subroutine includes a loop over blocks
      call li_thermal_init(domain, err_tmp)
      err = ior(err, err_tmp)

      ! Initialize subglacial hydrology solver
      call li_SGH_init(domain, err_tmp)
      err = ior(err, err_tmp)

      ! Initialize bed topo module
      call li_bedtopo_init(domain, err_tmp)
      err = ior(err, err_tmp)

      if (err>0) call mpas_log_write("Error detected in li_core_init (after li_bedtopo_init, before li_analysis_init)", MPAS_LOG_ERR)

      ! initialize analysis driver
      call li_analysis_init(domain, err_tmp)
      err = ior(err, err_tmp)
      if (err>0) call mpas_log_write("Error detected after li_analysis_init", MPAS_LOG_ERR)

      ! initialize time averaging of fields sent to coupler
      call li_time_average_coupled_init(meshPool,timeAveragingPool)      

      ! halo update for reconstruction coefficients
      ! Note: Results on multiple processors may be incorrect without this update

      call mpas_timer_start("halo updates")
      call mpas_dmpar_field_halo_exch(domain, 'coeffs_reconstruct')
      call mpas_timer_stop("halo updates")

      ! ===
      ! Perform albany mesh write if requested - Note: model terminates after this.
      ! I think this has to come here so we 1. have the vertical coordinate initialized first,
      ! which occurs in landice_init_block and 2. have li_velocity_init.
      ! ===
      call li_velocity_external_write_albany_mesh(domain)

      call mpas_dmpar_max_int(domain % dminfo, abs(err), globalErr)  ! Find out if any blocks got an error
      if (globalErr /= 0) then
          call mpas_log_write("An error has occurred in li_core_init. Aborting...", MPAS_LOG_CRIT)
      endif

   !--------------------------------------------------------------------
   end function li_core_init



!***********************************************************************
!
!  function li_core_run
!
!> \brief   Runs the land ice core
!> \author  Matt Hoffman
!> \date    11 September 2013
!> \details
!>  This routine runs the land ice core.
!
!-----------------------------------------------------------------------

   function li_core_run(domain) result(err)

      use mpas_derived_types
      use mpas_pool_routines
      use mpas_kind_types
      use mpas_stream_manager
      use mpas_timer
      use mpas_io_streams, only: MPAS_STREAM_LATEST_BEFORE
      use mpas_io_units
      use li_diagnostic_vars
      use li_setup
      use li_statistics
      use li_time_integration
      use li_time_average_coupled, only: li_time_average_coupled_init
      use li_bedtopo, only: li_bedtopo_write_restart

      implicit none

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: domain   !< Input/output: Domain

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------
      integer, pointer :: timestepNumber
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: geometryPool, meshPool, timeAveragingPool
      integer, pointer :: config_stats_interval   !< interval (number of timesteps) for writing stats
      character(len=StrKIND), pointer :: config_restart_timestamp_name
      character(len=StrKIND), pointer :: config_velocity_solver
      character(len=StrKIND), pointer :: config_timeaveraging_interval
      ! Variables needed for printing timestamps
      type (MPAS_Time_Type) :: currTime
      type (MPAS_TimeInterval_type) :: timeAveragingInterval
      character(len=StrKIND) :: timeStamp
      logical :: isRinging
      integer :: restartTimestampUnit

      integer :: err, err_tmp, err_tmp2, globalErr


      err = 0
      err_tmp = 0
      err_tmp2 = 0
      globalErr = 0

      ! Get Pool stuff that will be needed
      call mpas_pool_get_config(liConfigs, 'config_restart_timestamp_name', config_restart_timestamp_name)
      call mpas_pool_get_config(liConfigs, 'config_stats_interval', config_stats_interval)
      call mpas_pool_get_config(liConfigs, 'config_velocity_solver', config_velocity_solver)
      call mpas_pool_get_config(liConfigs, 'config_timeaveraging_interval', config_timeaveraging_interval)

      call mpas_timer_start("land ice core run")

      ! initialize time step number.  initial time is 0
      block => domain % blocklist
      do while(associated(block))
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_array(meshPool, 'timestepNumber', timestepNumber)
         timestepNumber = 0
         block => block % next
      end do

      ! ===
      ! Solve initial state before beginning time stepping
      ! ===
      err_tmp = li_core_initial_solve(domain)
      err = ior(err,err_tmp)  ! li_core_initial_solve would abort if there was an error, but being safe.

      ! During integration, time level 1 stores the model state at the beginning of the
      !   time step, and time level 2 stores the state advanced dt in time by timestep(...)
      ! ===
      ! === Time step loop
      ! ===
      do while (.not. mpas_is_clock_stop_time(domain % clock))

         ! Update time step number
         block => domain % blocklist
         do while(associated(block))
            call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
            call mpas_pool_get_array(meshPool, 'timestepNumber', timestepNumber)
            timestepNumber = timestepNumber + 1
            block => block % next
         end do

         call mpas_log_write('')
         call mpas_log_write('=============================')
         call mpas_log_write('Starting timestep number $i', intArgs=(/timestepNumber/))
         call mpas_log_write('=============================')
         call mpas_log_write('', flushNow=.true.)

         ! ===
         ! === Perform Timestep
         ! ===
         call mpas_timer_start("time integration")

         call li_timestep(domain, err_tmp)
         err = ior(err,err_tmp)
         if (err_tmp > 0) call mpas_log_write('Error in li_timestep', MPAS_LOG_ERR)

         ! Write statistics at designated interval
         if (config_stats_interval > 0) then
            if (mod(timestepNumber, config_stats_interval) == 0) then
               call mpas_timer_start("compute_statistics")
               call li_compute_statistics(domain, timestepNumber)
               call mpas_timer_stop("compute_statistics")
            end if
         end if

         call mpas_timer_stop("time integration")

         ! ===
         ! === Read time-varying inputs, if present (i.e., forcing)
         ! ===
         ! This should happen at the end of the time step so that if we write out
         ! the forcing it is at the correct time level.
         ! For an explicit time-stepping method, we want the forcing to be at the
         ! *old* time when it is applied during time integration.  Reading it here
         ! will allow that.
         ! Finally, set whence to latest_before so we have piecewise-constant forcing.
         ! Could add, e.g., linear interpolation later.
         call mpas_stream_mgr_read(domain % streamManager, whence=MPAS_STREAM_LATEST_BEFORE, saveActualWhen = .true., ierr=err_tmp)
         err = ior(err, err_tmp)
         call mpas_stream_mgr_reset_alarms(domain % streamManager, direction=MPAS_STREAM_INPUT, ierr=err_tmp)
         err = ior(err, err_tmp)

         ! call analysis driver compute, restart, write subroutines
         ! (note: alarms and timers are handled by the analysis member code)
         call li_analysis_compute(domain, err_tmp)
         err = ior(err, err_tmp)
         if (err_tmp > 0) call mpas_log_write('Error in li_analysis_compute', MPAS_LOG_ERR)
         call li_analysis_restart(domain, err_tmp)
         err = ior(err, err_tmp)
         if (err_tmp > 0) call mpas_log_write('Error in li_analysis_restart', MPAS_LOG_ERR)
         call li_analysis_write(domain, err_tmp)
         err = ior(err, err_tmp)
         if (err_tmp > 0) call mpas_log_write('Error in li_analysis_write', MPAS_LOG_ERR)

         ! ===
         ! === Write Output and/or Restart, if needed
         ! ===

         call mpas_timer_start("write streams")
         call mpas_stream_mgr_write(domain % streamManager, ierr=err_tmp)
         if (err_tmp > 0) then
            call mpas_log_write('Error writing output or restart streams.', MPAS_LOG_ERR)
         endif
         err = ior(err, err_tmp)
         ! Update the restart_timestamp file with the new time, if needed.
         if ( domain % dminfo % my_proc_id == 0 ) then  ! Only have 1 task write this file.
            ! Do this only after writing has completed successfully.
            ! (Otherwise we would be setting the restart_timestamp to an invalid time level.)
            ! (This ignores the situation where restart wrote successfully but one or more other output streams did not.)
            if (err_tmp == 0) then
               isRinging = mpas_stream_mgr_ringing_alarms(domain % streamManager, streamID='restart', &
                              direction=MPAS_STREAM_OUTPUT, ierr=err_tmp2)
               if (err_tmp2 > 0) then
                  call mpas_log_write('Error checking restart stream alarm.', MPAS_LOG_ERR)
               endif
               err = ior(err, err_tmp2)

               if (isRinging) then
                  ! Need updated timestamp for writing restart timestamp
                  currTime = mpas_get_clock_time(domain % clock, MPAS_NOW, err_tmp2)
                  if (err_tmp2 > 0) then
                     call mpas_log_write('Error in mpas_get_clock_time when writing restart timestamp.', MPAS_LOG_ERR)
                  endif
                  err = ior(err, err_tmp2)
                  call mpas_get_time(curr_time=currTime, dateTimeString=timeStamp, ierr=err_tmp2)
                  if (err_tmp2 > 0) then
                     call mpas_log_write('Error in mpas_get_time when writing restart timestamp.', MPAS_LOG_ERR)
                  endif
                  err = ior(err, err_tmp2)

                  ! write the timestamp to file
                  call mpas_new_unit(restartTimestampUnit)
                  open(restartTimestampUnit, file=config_restart_timestamp_name, form='formatted', &
                       status='replace', iostat=err_tmp2)
                  if (err_tmp2 > 0) then
                     call mpas_log_write('Error opening file to write restart timestamp:' // &
                              trim(config_restart_timestamp_name), MPAS_LOG_ERR)
                  endif
                  err = ior(err, err_tmp2)
                  write(restartTimestampUnit, *, iostat=err_tmp2) timeStamp
                  if (err_tmp2 > 0) then
                     call mpas_log_write('Error writing restart timestamp to file ' // &
                              trim(config_restart_timestamp_name), MPAS_LOG_ERR)
                  endif
                  err = ior(err, err_tmp2)
                  close(restartTimestampUnit)
                  call mpas_release_unit(restartTimestampUnit)

                  ! Keep any sub-model that carries its own prognostic, history-dependent
                  ! state (currently just FastIsostasy) in lockstep with MALI's restart
                  ! stream, so a subsequent restart can resume that state instead of
                  ! silently re-initializing it (see li_bedtopo_write_restart).
                  call li_bedtopo_write_restart(domain, err_tmp2)
                  if (err_tmp2 > 0) then
                     call mpas_log_write('Error writing FastIsostasy restart file.', MPAS_LOG_ERR)
                  endif
                  err = ior(err, err_tmp2)
               end if ! isRinging
            end if ! err_tmp==0
         end if ! master task
         ! Now that we are done here, reset output alarms (can be called whether or not it was ringing)
         call mpas_stream_mgr_reset_alarms(domain % streamManager, direction=MPAS_STREAM_OUTPUT, ierr=err_tmp)
         if (err_tmp > 0) then
            call mpas_log_write('Error resetting output-direction stream alarms.', MPAS_LOG_ERR)
         endif
         err = ior(err, err_tmp)
         call mpas_timer_stop("write streams")

         ! === reset time-averaging accmulation if necessary
         call mpas_set_timeInterval(timeAveragingInterval, timeString=config_timeaveraging_interval, ierr=err_tmp)
         err = ior(err, err_tmp)
         if (mpas_is_alarm_ringing(domain % clock, 'timeAveragingInterval', ierr=err_tmp)) then
            err = ior(err, err_tmp)
            call mpas_log_write('Resetting coupled time averaging accumulation.')
            block => domain % blocklist
            do while (associated(block))
               call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
               call mpas_pool_get_subpool(block % structs, 'timeAveraging', timeAveragingPool)
               call li_time_average_coupled_init(meshPool, timeAveragingPool)
               block => block % next
            end do
            call mpas_reset_clock_alarm(domain % clock, 'timeAveragingInterval', ierr=err_tmp)
            err = ior(err, err_tmp)
         endif


         ! === (end of output section) ===

         ! Move time level 1 fields (current values) into time level 2 (old values) for next time step
         ! (for those fields with multiple time levels)
         block => domain % blocklist
         do while(associated(block))
            call mpas_pool_get_subpool(block % structs, 'geometry', geometryPool)
            call mpas_pool_shift_time_levels(geometryPool)
            block => block % next
         end do

         ! Reset the alarm for checking for force setting of the adaptive timestep interval
         if (mpas_is_alarm_ringing(domain % clock, 'adaptiveTimestepForceInterval', ierr=err_tmp)) then
            err = ior(err, err_tmp)
            call mpas_reset_clock_alarm(domain % clock, 'adaptiveTimestepForceInterval', ierr=err_tmp)
            err = ior(err, err_tmp)
         endif

         ! === error check and exit
         call mpas_dmpar_max_int(domain % dminfo, err, globalErr)  ! Find out if any blocks got an error
         if (globalErr > 0) then
             call mpas_log_write("An error has occurred in li_core_run. Aborting...", MPAS_LOG_CRIT)
         endif

      end do
      call mpas_timer_stop("land ice core run")

   !--------------------------------------------------------------------
   end function li_core_run



!***********************************************************************
!
!  function li_core_finalize
!
!> \brief   Finalizes the land ice core
!> \author  Matt Hoffman
!> \date    11 September 2013
!> \details
!>  This routine finalizes the land ice core.
!
!-----------------------------------------------------------------------
   function li_core_finalize(domain) result(err)

      use mpas_derived_types
      use mpas_decomp
      use li_velocity, only: li_velocity_finalize
      use li_subglacial_hydro, only: li_SGH_finalize

      implicit none

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: domain    !< Input/output: Domain

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------
      integer :: err, err_tmp, globalErr

      call mpas_timer_start("land ice finalize")

      err = 0
      err_tmp = 0
      globalErr = 0

      ! velocity finalize
      call li_velocity_finalize(domain, err_tmp)
      err = ior(err, err_tmp)

      ! subglacial hydro finalize
      call li_SGH_finalize(domain, err_tmp)
      err = ior(err, err_tmp)

      ! call finalize subroutine in analysis driver
      call li_analysis_finalize(domain, err_tmp)
      err = ior(err, err_tmp)

      call mpas_destroy_clock(domain % clock, err_tmp)
      err = ior(err, err_tmp)

      call mpas_decomp_destroy_decomp_list(domain % decompositions)

      err = ior(err, err_tmp)

      call li_meshDestroy(err_tmp)
      err = ior(err, err_tmp)

      ! === error check and exit
      call mpas_dmpar_max_int(domain % dminfo, err, globalErr)  ! Find out if any blocks got an error
      if (globalErr > 0) then
          call mpas_log_write("An error has occurred in li_core_finalize. Aborting...", MPAS_LOG_CRIT)
      endif

      call mpas_timer_stop("land ice finalize")

   end function li_core_finalize
   !--------------------------------------------------------------------



!***********************************************************************
!
!  function li_core_initial_solve
!
!> \brief   Performs the initial diagnostic solve for the LI core
!> \author  Matt Hoffman
!> \date    23 September 2015
!> \details
!>  This routine performs the initial diagnostic solve for the LI core.
!>  Rather than inlining these calculations, there are done in this
!>  routine to keep them modular.
!>  This has been made public so it can be called from an ESM.
!
!-----------------------------------------------------------------------
   function li_core_initial_solve(domain) result(err)

      use mpas_derived_types
      use mpas_pool_routines
      use mpas_kind_types
      use mpas_stream_manager
      use mpas_timer
      use li_diagnostic_vars
      use li_setup
      use li_statistics
      use li_advection
      use li_calving, only: li_calve_ice
      use mpas_io_streams, only: MPAS_STREAM_LATEST_BEFORE

      implicit none

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: domain   !< Input/output: Domain

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: geometryPool, meshPool, velocityPool
      logical, pointer :: config_do_restart, config_write_output_on_startup, config_write_stats_on_startup
      character(len=StrKIND), pointer :: config_velocity_solver
      character(len=StrKIND), pointer :: config_calving
      character(len=StrKIND), pointer :: config_damage_calving_method
      ! Variables needed for printing timestamps
      type (MPAS_Time_Type) :: currTime
      character(len=StrKIND) :: timeStamp
      real(kind=RKIND), pointer :: deltat
      real(kind=RKIND) :: deltatTemp
      logical :: calvingIsRateBased

      integer :: err, err_tmp, globalErr
      integer, pointer :: albanyVelocityError
      logical :: solveVelo

      integer, dimension(:), pointer :: vertexMask


      err = 0
      err_tmp = 0
      globalErr = 0

      ! Get Pool stuff that will be needed
      call mpas_pool_get_config(liConfigs, 'config_do_restart', config_do_restart)
      call mpas_pool_get_config(liConfigs, 'config_write_output_on_startup', config_write_output_on_startup)
      call mpas_pool_get_config(liConfigs, 'config_write_stats_on_startup', config_write_stats_on_startup)
      call mpas_pool_get_config(liConfigs, 'config_velocity_solver', config_velocity_solver)
      call mpas_pool_get_config(liConfigs, 'config_calving', config_calving)
      call mpas_pool_get_config(liConfigs, 'config_damage_calving_method', config_damage_calving_method)

      currTime = mpas_get_clock_time(domain % clock, MPAS_NOW, err_tmp)
      err = ior(err, err_tmp)
      call mpas_get_time(curr_time=currTime, dateTimeString=timeStamp, ierr=err_tmp)
      err = ior(err, err_tmp)
      call mpas_log_write('Initial timestep ' // trim(timeStamp))


      ! ===
      ! === Calculate Initial state
      ! ===
      call mpas_timer_start("initial state calculation")

      ! On a restart, we already have the exact velocity field we need,
      ! so don't do the expensive calculation again.
      if (config_do_restart) then
         solveVelo = .false.
      else
      ! Otherwise, we need to calculate velocity for the initial state
      !  (Note: even if the velocity is supplied, we should still calculate it
      !   to ensure it is consistent with the current geometry/B.C.  If the
      !   velocity solver is iterative, the supplied field will be used as an
      !   initial guess, so the solution should be quick.
         solveVelo = .true.
      endif

      ! Update mask and geometry
      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'velocity', velocityPool)
         call mpas_pool_get_subpool(block % structs, 'geometry', geometryPool)

         call li_calculate_mask(meshPool, velocityPool, geometryPool, err_tmp)
         call li_update_geometry(geometryPool)

         block => block % next
      end do

      ! Initial velocity solve
      call mpas_pool_get_subpool(domain % blocklist % structs, 'velocity', velocityPool)
      call mpas_pool_get_array(velocityPool, 'albanyVelocityError', albanyVelocityError)
      albanyVelocityError = 0
      call li_velocity_solve(domain, solveVelo=solveVelo, updateMask=.true., err=err_tmp)
      err = ior(err, err_tmp)

      ! Initial calving solution
      ! This is required for the calving CFL to work correctly for rate-based calving laws.
      ! For rate-based calving laws, no calving actually occurs because dt=0.
      ! For threshold calving laws, this call is unnecessary and should be skipped.
      ! Note that during a timestep, calving occurs before velocity, but because
      ! many calving laws require velocity-related fields, it needs to be called
      ! after velocity here.

      ! Determine if a rate-based calving law is active
      calvingIsRateBased = .false.
      if (trim(config_calving) == 'eigencalving' .or. &
          trim(config_calving) == 'specified_calving_velocity' .or. &
          trim(config_calving) == 'specified_retreat_velocity' .or. &
          trim(config_calving) == 'von_Mises_stress' .or. &
          trim(config_calving) == 'ismip6_retreat' .or. &
          (trim(config_calving) == 'damagecalving' .and. &
          trim(config_damage_calving_method) == 'calving_rate')) then
         calvingIsRateBased = .true.
      endif

      if (.not. config_do_restart .and. calvingIsRateBased) then
         ! Temporarily set dt to 0 to avoid actually calving anything for rate-based calving laws
         call mpas_pool_get_array(meshPool, 'deltat', deltat)
         deltatTemp = deltat
         deltat = 0.0_RKIND

         call li_calve_ice(domain, err_tmp)
         err = ior(err, err_tmp)

         ! Restore appropriate value for dt
         deltat = deltatTemp
      endif


      ! Calculate diagnostic vars
      call li_calculate_diagnostic_vars(domain, err=err_tmp)
      err = ior(err, err_tmp)

      call mpas_timer_stop("initial state calculation")

      if (config_write_stats_on_startup) then
         call mpas_timer_start("compute_statistics")
         call li_compute_statistics(domain, 0)     ! itimestep = 0
         call mpas_timer_stop("compute_statistics")
      endif

      ! compute analysis members on startup if option activated (checked inside routine)
      ! If we are doing a restart, any required output from this time level should already be written, so don't recalculate/rewrite
      ! Note: for debugging inexact restarts, it can be useful to enable this write on a restart
      if (.not. config_do_restart) then
          call mpas_timer_start("analysis member startup calculations")
          call li_analysis_compute_startup(domain, err_tmp)
          err = ior(err, err_tmp)
          call mpas_timer_stop("analysis member startup calculations")
      endif

      ! ===
      ! === Write Initial Output
      ! ===

      if (config_write_output_on_startup) then
         ! If we are doing a restart, any required output from this time level should already be written, so don't rewrite
         ! Note: for debugging inexact restarts, it can be useful to enable this write on a restart
         if (.not. config_do_restart) then
            call mpas_timer_start("write output")
            call mpas_stream_mgr_write(domain % streamManager, 'output', forceWriteNow=.true., ierr=err_tmp)
            call mpas_timer_stop("write output")
         endif
      endif


      ! Move time level 1 fields (current values) into time level 2 (old values) for next time step
      ! (for those fields with multiple time levels)
      block => domain % blocklist
      do while(associated(block))
         call mpas_pool_get_subpool(block % structs, 'geometry', geometryPool)
         call mpas_pool_shift_time_levels(geometryPool)
         block => block % next
      end do

      if (config_do_restart .and. (trim(config_velocity_solver) /= 'sia')) then
         ! On a restart with the HO dycore, we need to make sure the FEM mesh will be rebuilt
         ! on the first time step.  Force this by setting the vertexMask at the end of the
         ! initial time to 0.  (Do this after writing output.)
         block => domain % blocklist
         do while(associated(block))
            call mpas_pool_get_subpool(block % structs, 'geometry', geometryPool)
            call mpas_pool_get_array(geometryPool, 'vertexMask', vertexMask, timeLevel=2)  ! Get the old vertexMask
            vertexMask = 0
            block => block % next
         end do
      endif

      ! === error check and exit
      call mpas_dmpar_max_int(domain % dminfo, err, globalErr)  ! Find out if any blocks got an error
      if (globalErr > 0) then
          call mpas_log_write("An error has occurred in li_core_initial_solve. Aborting...", MPAS_LOG_CRIT)
      endif


   end function li_core_initial_solve
   !--------------------------------------------------------------------



!***********************************************************************
!***********************************************************************
! Private subroutines:
!***********************************************************************
!***********************************************************************



!***********************************************************************
!
!  routine landice_init_block
!
!> \brief   Initializes blocks for the land ice core
!> \author  Matt Hoffman
!> \date    11 September 2013
!> \details
!>  This routine initializes blocks for the land ice core.
!
!-----------------------------------------------------------------------
   subroutine landice_init_block(block, dminfo, err)

      use mpas_derived_types
      use mpas_pool_routines
      use mpas_rbf_interpolation
      use mpas_vector_reconstruction
      use li_setup
      use li_mask
      use li_velocity

      implicit none

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------
      type (dm_info), intent(in) :: dminfo             !< Input: Domain info

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------
      type (block_type), intent(inout) :: block         !< Input/output: Block object

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------
      integer, intent(out) :: err  !< error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: geometryPool
      integer, dimension(:), pointer :: vertexMask
      real (kind=RKIND), dimension(:), pointer :: thickness, thicknessOld
      real (kind=RKIND), dimension(:,:), pointer :: layerThickness
      character (len=StrKIND), pointer :: config_velocity_solver
      logical, pointer :: config_do_velocity_reconstruction_for_external_dycore
      logical, pointer :: config_adaptive_timestep_include_DCFL
      logical, pointer :: config_SGH
      integer :: err_tmp

      err = 0
      err_tmp = 0

      ! Get pool stuff
      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
      call mpas_pool_get_subpool(block % structs, 'geometry', geometryPool)
      call mpas_pool_get_config(liConfigs, 'config_velocity_solver', config_velocity_solver)
      call mpas_pool_get_config(liConfigs, 'config_do_velocity_reconstruction_for_external_dycore', &
         config_do_velocity_reconstruction_for_external_dycore)
      call mpas_pool_get_config(liConfigs, 'config_adaptive_timestep_include_DCFL', config_adaptive_timestep_include_DCFL)
      call mpas_pool_get_config(liConfigs, 'config_SGH', config_SGH)

      ! Copy data from first time level into all other time levels
      call mpas_pool_initialize_time_levels(geometryPool)

      ! Initialize vertexMask on time level 2 to 0, so diagnostic_solve_before_velocity in li_diagnostic_vars
      ! says that the vertexMask has changed (needed by external dycore)
      call mpas_pool_get_array(geometryPool, 'vertexMask', vertexMask, timeLevel = 2)
      vertexMask = 0

      ! ===
      ! === Call init routines ===
      ! ===
      call li_setup_vertical_grid(meshPool, geometryPool, err_tmp)
      err = ior(err, err_tmp)

      call li_setup_sign_and_index_fields(meshPool)

! This was needed to init FCT once.
!!!      ! Init for FCT tracer advection
!!!      mesh % maxLevelCell % array = mesh % nVertLevels ! Needed for FCT tracer advection
!!!      mesh % maxLevelEdgeTop % array = mesh % nVertLevels ! Needed for FCT tracer advection
!!!      mesh % maxLevelEdgeBot % array = mesh % nVertLevels ! Needed for FCT tracer advection
!!!      call ocn_initialize_advection_rk(mesh, err)
!!!      call mpas_ocn_tracer_advection_coefficients(mesh, err_tmp)
!!!      err = ior(err, err_tmp)

      ! Init for reconstruction of velocity
      !    Note: mpas_init_reconstruct fails with the MISMIP3d periodic mesh
      !      because x_period and y_period are not set properly.
      !      That should be fixed for that test, but a workaround is to
      !      disable these two calls for those runs.
      call mpas_rbf_interp_initialize(meshPool)
      call mpas_init_reconstruct(meshPool)

      ! Initialize velocity solver
      !WHL - This is now after the call to mpas_init_reconstruct, so that the reconstruction coefficients are available.
      call mpas_timer_start("initialize velocity")
      call li_velocity_block_init(block, err_tmp)
      err = ior(err, err_tmp)
      call mpas_timer_stop("initialize velocity")

      ! SIA and hydro need these weights initialized for some options
      call li_init_barycentric_weights_vertex(block, err_tmp)
      err = ior(err, err_tmp)

      ! Higher-order velo solvers needs vertex-to-cell interp routine initialized
      if ( (trim(config_velocity_solver) == 'L1L2') .or.    &
           (trim(config_velocity_solver) == 'FO') .or.      &
           (trim(config_velocity_solver) == 'Stokes') ) then
         call li_setup_wachspress_vertex_to_cell_weights(meshPool)
      endif

      ! Mask init identifies initial ice extent
      call li_calculate_mask_init(geometryPool, err=err_tmp)
      err = ior(err, err_tmp)

      ! Initialize thicknessOld variable used to calculate dHdt
      call mpas_pool_get_array(geometryPool, 'thickness', thickness)
      call mpas_pool_get_array(geometryPool, 'thicknessOld', thicknessOld)
      thicknessOld = thickness

      ! Initialize layerThickness
      call mpas_pool_get_array(geometryPool, 'layerThickness', layerThickness)
      call li_calculate_layerThickness(meshPool, thickness, layerThickness)


      ! === error check
      if (err > 0) then
          call mpas_log_write("An error has occurred in landice_init_block.", MPAS_LOG_ERR)
      endif

   !--------------------------------------------------------------------
   end subroutine landice_init_block



!***********************************************************************
!
!  routine simulation_clock_init
!
!> \brief   Initializes the simulation clock
!> \author  ??
!> \date    ??
!> \details
!>  This routine initializes the simulation clock.
!
!-----------------------------------------------------------------------

   subroutine li_simulation_clock_init(core_clock, configs, ierr)

      use mpas_derived_types
      use mpas_pool_routines

      implicit none

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------


      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------
      type (MPAS_Clock_type), intent(inout) :: core_clock  !< Input/output: core_clock
      type (mpas_pool_type), intent(inout) :: configs      !< Input/output: configs

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------
      integer, intent(out) :: ierr !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------
      type (MPAS_Time_Type) :: startTime, stopTime, alarmStartTime
      type (MPAS_TimeInterval_type) :: runDuration, timeStep, alarmTimeStep
      type (MPAS_TimeInterval_type) :: adaptDtForceInterval
      type (MPAS_TimeInterval_type) :: timeAveragingInterval
      type (MPAS_TimeInterval_type) :: zeroInterval
      character (len=StrKIND), pointer :: config_start_time, config_run_duration, config_stop_time, &
         config_output_interval ! MPAS standard configs
      character (len=StrKIND), pointer :: config_dt  ! MPAS LI-specific config option
      character (len=StrKIND), pointer :: config_adaptive_timestep_force_interval  ! MPAS LI-specific config option
      character (len=StrKIND), pointer :: config_timeaveraging_interval  ! MPAS LI-specific config option
      character (len=StrKIND), pointer :: config_restart_timestamp_name
      integer, pointer :: config_slm_coupling_interval
      character (len=StrKIND) :: restartTimeStamp !< string to be read from file
      integer, pointer :: config_year_digits
      integer :: err_tmp

      ierr = 0
      err_tmp = 0

      ! Adjust number of digits representing the year
      call mpas_pool_get_config(configs, 'config_year_digits', config_year_digits)
      call mpas_timekeeping_set_year_width(config_year_digits)

      ! Get configs needed for rest of routine
      call mpas_pool_get_config(configs, 'config_dt', config_dt)
      call mpas_pool_get_config(configs, 'config_start_time', config_start_time)
      call mpas_pool_get_config(configs, 'config_run_duration', config_run_duration)
      call mpas_pool_get_config(configs, 'config_stop_time', config_stop_time)
      call mpas_pool_get_config(configs, 'config_restart_timestamp_name', config_restart_timestamp_name)
      call mpas_pool_get_config(configs, 'config_adaptive_timestep_force_interval', config_adaptive_timestep_force_interval)
      call mpas_pool_get_config(configs, 'config_timeaveraging_interval', config_timeaveraging_interval)
      call mpas_pool_get_config(configs, 'config_slm_coupling_interval', config_slm_coupling_interval)


      ! Set time to the user-specified start time OR use a restart time from file
      if ( trim(config_start_time) == "file" ) then
         open(22, file=config_restart_timestamp_name, form='formatted', status='old')
         read(22,*) restartTimeStamp
         close(22)
         call mpas_set_time(curr_time=startTime, dateTimeString=restartTimeStamp, ierr=err_tmp)
         ierr = ior(ierr,err_tmp)
      else
         call mpas_set_time(curr_time=startTime, dateTimeString=config_start_time, ierr=err_tmp)
         ierr = ior(ierr,err_tmp)
      end if

      ! Set interval to the user-specified time interval string
      call mpas_set_timeInterval(timeStep, timeString=config_dt, ierr=err_tmp)
      ierr = ior(ierr,err_tmp)

      ! Setup start/stop/duration times
      ! config_run_duration takes precedence over config_stop_time
      if (trim(config_run_duration) /= "none") then
         call mpas_set_timeInterval(runDuration, timeString=config_run_duration, ierr=err_tmp)
         ierr = ior(ierr,err_tmp)
         call mpas_create_clock(core_clock, startTime=startTime, timeStep=timeStep, runDuration=runDuration, ierr=err_tmp)
         ierr = ior(ierr,err_tmp)

         if (trim(config_stop_time) /= "none") then
            call mpas_set_time(curr_time=stopTime, dateTimeString=config_stop_time, ierr=err_tmp)
            ierr = ior(ierr,err_tmp)
            if(startTime + runduration /= stopTime) then
               call mpas_log_write('config_run_duration and config_stop_time are inconsistent: using config_run_duration.', &
                  MPAS_LOG_WARN)
            end if
         end if
      else if (trim(config_stop_time) /= "none") then
         call mpas_set_time(curr_time=stopTime, dateTimeString=config_stop_time, ierr=err_tmp)
         ierr = ior(ierr,err_tmp)
         if (stopTime .lt. startTime) then
            call mpas_log_write('config_stop_time is earlier than config_start_time!', MPAS_LOG_ERR)
            ierr = 1
         endif
         call mpas_create_clock(core_clock, startTime=startTime, timeStep=timeStep, stopTime=stopTime, ierr=err_tmp)
         ierr = ior(ierr,err_tmp)
      else
          call mpas_log_write('Neither config_run_duration nor config_stop_time were specified.', MPAS_LOG_ERR)
          ierr = 1
      end if

      ! Set up the adaptiveTimestepForceInterval alarm.
      ! This is only needed if the adaptive time stepper is being used, but can be set up regardless.
      call mpas_set_timeInterval(adaptDtForceInterval, timeString=config_adaptive_timestep_force_interval, ierr=err_tmp)
      ierr = ior(ierr,err_tmp)
      call mpas_add_clock_alarm(core_clock, 'adaptiveTimestepForceInterval', alarmTime=startTime, &
              alarmTimeInterval=adaptDtForceInterval, ierr=err_tmp)
      ierr = ior(ierr,err_tmp)
      ! Reset the alarm for checking for force setting of the adaptive timestep interval
      if (mpas_is_alarm_ringing(core_clock, 'adaptiveTimestepForceInterval', ierr=err_tmp)) then
         ierr = ior(ierr, err_tmp)
         call mpas_reset_clock_alarm(core_clock, 'adaptiveTimestepForceInterval', ierr=err_tmp)
         ierr = ior(ierr, err_tmp)
      endif
      ierr = ior(ierr, err_tmp)

      ! Set up the timeAveragingInterval alarm.
      call mpas_set_timeInterval(zeroInterval, dt = 0.0_RKIND, ierr=err_tmp)
      ierr = ior(ierr,err_tmp)
      call mpas_set_timeInterval(timeAveragingInterval, timeString=config_timeaveraging_interval, ierr=err_tmp)
      ierr = ior(ierr,err_tmp)
      ! Only set up the alarm if the interval is greater than zero (i.e., if the user specified an interval for this)
      if (timeAveragingInterval .gt. zeroInterval) then
         call mpas_add_clock_alarm(core_clock, 'timeAveragingInterval', alarmTime=startTime, &
                 alarmTimeInterval=timeAveragingInterval, ierr=err_tmp)
         ierr = ior(ierr,err_tmp)
         if (mpas_is_alarm_ringing(core_clock, 'timeAveragingInterval', ierr=err_tmp)) then
            ierr = ior(ierr, err_tmp)
            call mpas_reset_clock_alarm(core_clock, 'timeAveragingInterval', ierr=err_tmp)
            ierr = ior(ierr, err_tmp)
         endif
         ierr = ior(ierr, err_tmp)
      endif

      ! === error check
      if (ierr /= 0) then
          call mpas_log_write("An error has occurred in li_simulation_clock_init.", MPAS_LOG_ERR)
      endif

   !--------------------------------------------------------------------
   end subroutine li_simulation_clock_init


!***********************************************************************
!
!  routine resolve_shared_density
!
!> \brief   Replace a non-positive density namelist option with a shared value
!> \details
!>  A zero or negative value of the namelist option configName means "use
!>  sharedValue"; a positive value is kept. The option is updated in the
!>  configs pool and in the stream attributes: add_stream_attributes
!>  copied the namelist values into them before core init, so output
!>  files would otherwise record the zero or negative value.
!
!-----------------------------------------------------------------------
   subroutine resolve_shared_density(domain, configName, sharedValue)

      use mpas_derived_types
      use mpas_pool_routines
      use mpas_stream_manager, only: MPAS_stream_mgr_add_att

      type (domain_type), intent(inout) :: domain
      character (len=*), intent(in) :: configName
      real (kind=RKIND), intent(in) :: sharedValue

      real (kind=RKIND), pointer :: configValue
      integer :: attErr

      call mpas_pool_get_config(domain % configs, configName, configValue)
      if (configValue > 0.0_RKIND) return

      configValue = sharedValue
      call mpas_log_write(trim(configName) // ' <= 0: using the PCD value, $r kg m^-3', &
           realArgs=(/ configValue /))

      ! Default attributes (for streams created later), then every existing stream
      call MPAS_stream_mgr_add_att(domain % streamManager, configName, configValue, ierr=attErr)
      call MPAS_stream_mgr_add_att(domain % streamManager, configName, configValue, streamID='.*', ierr=attErr)

   end subroutine resolve_shared_density



end module li_core
