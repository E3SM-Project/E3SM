module glc_comp_mct

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!BOP
! !MODULE: glc_comp_mct
! !INTERFACE:

! !DESCRIPTION:
!  This is the main driver for the Model for Predication Across Scales - ALBANY Land Ice Model (MALI).
!
! !REVISION HISTORY:
!
! !AUTHOR:  Matt Hoffman
!
! !USES:
  ! cpl modules
  use mct_mod
  use esmf
  use seq_flds_mod
  use seq_cdata_mod
  use seq_infodata_mod
  use seq_timemgr_mod
  use seq_comm_mct,      only : seq_comm_suffix, seq_comm_inst, seq_comm_name, info_taskmap_comp
  use shr_file_mod
  use shr_cal_mod,       only : shr_cal_date2ymd
  use shr_sys_mod
  use shr_taskmap_mod,   only : shr_taskmap_write
  use shr_pio_mod
  use perf_mod

  ! glc driver modules
  use glc_cpl_indices
  use glc_mct_vars

  ! MPAS framework modules
  use mpas_framework
  use mpas_derived_types
  use mpas_pool_routines
  use mpas_stream_manager
  use mpas_kind_types
  use mpas_io_units
  use mpas_timekeeping
  use mpas_bootstrapping
  use mpas_dmpar
  use mpas_log

  use iso_c_binding, only : c_char, c_loc, c_ptr, c_int
  use mpas_c_interfacing, only : mpas_f_to_c_string, mpas_c_to_f_string

#ifdef HAVE_MOAB
  use shr_kind_mod    , only: cxx => SHR_KIND_CXX
  use mpas_moabmesh
  use seq_comm_mct,     only: MBGLID
  use seq_comm_mct,     only: num_moab_exports
  use iMOAB, only: iMOAB_DefineTagStorage, iMOAB_SetDoubleTagStorage, &
                   iMOAB_GetMeshInfo, iMOAB_GetDoubleTagStorage
#ifdef MOABDEBUG
  use iMOAB, only: iMOAB_WriteMesh
#endif
#endif

  ! MALI modules
  use li_core
  use li_core_interface

  implicit none
  save
  private   ! By default make data private

  ! Public interfaces
  public :: glc_init_mct
  public :: glc_run_mct
  public :: glc_final_mct

  ! Private data interfaces
  private :: glc_SetGSMap_mct
  private :: glc_domain_mct

! !PRIVATE MODULE VARIABLES
#ifdef HAVE_MOAB
  private :: glc_domain_moab
  integer , private :: mblsize, totalmbls, totalmbls_r
  ! moab arrays for exchange with the coupler; tag storage is (cell, field) ordered,
  ! while import/export routines expect (field, cell), hence the transpose twins
  real (kind=RKIND) , allocatable, private :: g2x_gm(:,:), g2x_gm2(:,:)
  real (kind=RKIND) , allocatable, private :: x2g_gm(:,:), x2g_gm2(:,:)
#endif

  integer, private :: my_task

  integer  :: nsend, nrecv

  character(len=StrKIND) :: runtype  !< E3SM run type: initial, continue, branch
  character(len=StrKIND) :: coupleTimeStamp

  type(seq_infodata_type), pointer :: infodata  ! coupler infodata
  type (iosystem_desc_t), pointer :: io_system  ! ?

  integer :: glcLogUnit ! unit number for glc log

  logical  :: ocn_c2_glctf           ! .true.  => ocn to glc thermal forcing coupling on
  logical  :: shelfMaskUngrounded    ! .true.  => ice-shelf geometry sent to ocn excludes grounded ice

  ! MPAS Datatypes
  !type (dm_info), pointer :: dminfo
  type (core_type), pointer :: corelist => null()
  type (domain_type), pointer:: domain
  integer :: itimestep, &  ! time step number for MPAS
             glc_cpl_dt    ! length of coupling interval in seconds - set by coupler/ESMF
  character (len=*), parameter :: coupleAlarmID = 'coupling'  ! the MPAS alarm for coupling intervals
  character (len=*), parameter :: dataModeStreamName = 'data-mode-input'  ! the thickness stream buildnml writes in data mode

!=======================================================================

contains

!***********************************************************************
! ! ROUTINE: glc_init_mct
!
! ! INTERFACE:
  subroutine glc_init_mct( EClock, cdata_g, x2g_g, g2x_g, NLFilename )!{{{
!
! ! DESCRIPTION:
! Initialize MALI
!
! !INPUT/OUTPUT PARAMETERS:

    type(ESMF_Clock), intent(inout) :: EClock
    type(seq_cdata), intent(inout) :: cdata_g
    type(mct_aVect), intent(inout) :: x2g_g, g2x_g
    character(len=*), optional, intent(in) :: NLFilename ! Namelist filename
!
! !REVISION HISTORY:
! Author: Matt Hoffman

!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

    integer :: glcID !< task number
    integer :: mpicom_g, lsize, start_ymd, start_tod, start_year, start_day,   &
       start_month, start_hour, iyear, mpas_li_cpl_dt, pio_iotype
    integer :: shrloglev, shrlogunit !< shr log level and log unit
    integer :: glcPossibleErrUnit !< unit number to reserve for if a err log needs to be opened

    type(mct_gsMap), pointer :: gsMap_g

    type(mct_gGrid), pointer :: dom_g

    integer :: errorCode  ! error code
    integer :: err_tmp
    integer :: ioerr
    character(len=StrKIND) :: ioerrstr, scratchFName

    character(len=StrKIND) :: cpl_seq_option

    type (MPAS_Time_Type) :: currTime
    integer :: iam, npes, ierr, ierr_local
    integer :: iyear0, imonth0
    character(len=StrKIND)  :: starttype          ! infodata start type
    character(len=StrKIND)  :: timeStamp
    character(len=StrKIND)  :: nml_filename
    character(len=16) :: inst_suffix
    integer :: inst_index
    integer :: lbnum

    type (MPAS_Time_Type) :: alarmStartTime
    type (MPAS_TimeInterval_Type) :: alarmTimeStep
    type (block_type), pointer :: block_ptr

    type (mpas_pool_type), pointer :: meshPool, statePool, &
                                      forcingPool, diagnosticsPool, &
                                      averagePool

    logical :: exists
    logical :: verbose_taskmap_output                ! true then use verbose task-to-node mapping format

    character(kind=c_char), dimension(StrKIND+1) :: c_filename       ! StrKIND+1 for C null-termination character
    integer(kind=c_int) :: c_comm
    integer(kind=c_int) :: c_ierr
    type (c_ptr) :: mgr_p
    character(len=StrKIND) :: mesh_stream
    character(len=StrKIND) :: mesh_filename
    character(len=StrKIND) :: mesh_filename_temp
    character(len=StrKIND) :: ref_time_temp
    character(len=StrKIND) :: filename_interval_temp
    character(kind=c_char), dimension(StrKIND+1) :: c_mesh_stream
    character(kind=c_char), dimension(StrKIND+1) :: c_mesh_filename_temp
    character(kind=c_char), dimension(StrKIND+1) :: c_ref_time_temp
    character(kind=c_char), dimension(StrKIND+1) :: c_filename_interval_temp
    character(kind=c_char), dimension(StrKIND+1) :: c_iotype
    character(len=8) :: c_inst_index ! instance number
    character(len=8) :: c_npes       ! number of pes
    type (MPAS_Time_type) :: start_time
    type (MPAS_Time_type) :: ref_time
    type (MPAS_TimeInterval_type) :: filename_interval
    type (MPAS_TimeInterval_type) :: denInterval, remInterval, zeroInterval
    integer (kind=I8KIND) :: numDivs
    character(len=StrKIND) :: start_timestamp
    character(len=StrKIND) :: iotype
    character(len=StrKIND) :: glc2ocn_shelf_mask ! mask for the ice-shelf geometry sent to ocn
    logical :: streamsExists
    integer :: mesh_iotype

    logical, pointer :: tempLogicalConfig, config_create_all_logs_in_e3sm
    character(len=StrKIND), pointer :: tempCharConfig

#ifdef HAVE_MOAB
    integer :: ierrmb, numco, tagtype, tagindex, ent_type
    character(CXX) :: tagname
#ifdef MOABDEBUG
    character(CXX) :: outfile, wopts
#endif
#endif


    interface
       subroutine xml_stream_parser(xmlname, mgr_p, comm, ierr) bind(c)
          use iso_c_binding, only : c_char, c_ptr, c_int
          character(kind=c_char), dimension(*), intent(in) :: xmlname
          type (c_ptr), intent(inout) :: mgr_p
          integer(kind=c_int), intent(inout) :: comm
          integer(kind=c_int), intent(out) :: ierr
       end subroutine xml_stream_parser

       subroutine xml_stream_get_attributes(xmlname, streamname, comm, filename, ref_time, filename_interval, io_type, ierr) bind(c)
          use iso_c_binding, only : c_char, c_int
          character(kind=c_char), dimension(*), intent(in) :: xmlname
          character(kind=c_char), dimension(*), intent(in) :: streamname
          integer(kind=c_int), intent(inout) :: comm
          character(kind=c_char), dimension(*), intent(out) :: filename
          character(kind=c_char), dimension(*), intent(out) :: ref_time
          character(kind=c_char), dimension(*), intent(out) :: filename_interval
          character(kind=c_char), dimension(*), intent(out) :: io_type
          integer(kind=c_int), intent(out) :: ierr
       end subroutine xml_stream_get_attributes
    end interface

!-----------------------------------------------------------------------
!
!   setup mali data structures
!
!-----------------------------------------------------------------------
    allocate(corelist)
    nullify(corelist % next)

    allocate(corelist % domainlist)
    nullify(corelist % domainlist % next)

    domain => corelist % domainlist
    domain % core => corelist

    call mpas_allocate_domain(domain)

!-----------------------------------------------------------------------
!
!   set cdata pointers
!
!-----------------------------------------------------------------------

    errorCode = 0

    call seq_cdata_setptrs(cdata_g, ID=glcID, mpicom=mpicom_g, &
         gsMap=gsMap_g, dom=dom_g, infodata=infodata)

    MALI_MCT_glcID =  glcID  ! task number
    MALI_MCT_gsMap_g => gsMap_g
    MALI_MCT_dom_g   => dom_g

    call MPI_comm_rank(mpicom_g,iam,ierr)
#if (defined _MEMTRACE)
     if(iam == 0) then
         lbnum=1
         call memmon_dump_fort('memmon.out','glc_init_mct:start::',lbnum)
     endif
#endif

!-----------------------------------------------------------------------
!
!   first initializaiton phase of mali
!   initialize mali because grid information is needed for
!   creation of GSMap_glc.
!   call mali initialization routines
!
!-----------------------------------------------------------------------

    call t_startf('mali_init')

    io_system => shr_pio_getiosys(glcid)

    pio_iotype = shr_pio_getiotype(glcid)
    call MPAS_io_set_iotype(domain % iocontext, pio_iotype)

    ! ----------------
    ! Set up log file information
    ! ----------------
    inst_suffix = seq_comm_suffix(glcID) ! a suffix to append to log file name
    glcLogUnit = shr_file_getUnit() ! reserve unit number for log unit
    glcPossibleErrUnit = shr_file_getUnit() ! reserve unit number for possible error log file

    ! Note: In following code, a file glc_modelio.nml is queried to determine the log file name to use.
    ! This file is generated when a case is created.  The default file name in there is currently glc.log.DATE-TIME.
    if (iam==0) then
       inquire(file='glc_modelio.nml'//trim(inst_suffix),exist=exists)
       call shr_file_setio('glc_modelio.nml'//trim(inst_suffix), glcLogUnit)
    endif

    ! Store shr log unit and level so we can reassign them later when GLC control is complete
    call shr_file_getLogUnit(shrlogunit)
    call shr_file_getLogLevel(shrloglev)
    ! Set the shr log unit to be the glcLogUnit
    !  (I believe this is so that shr routines called from the GLC driver write any messages to the GLC log file.)
    call shr_file_setLogUnit(glcLogUnit)

    ! Write to glcLogUnit here, because the log module is not open yet.
    if (iam==0) write(glcLogUnit,'(a,i6)') '=== Beginning glc_init_mct: rank=',iam

    call mpas_framework_init_phase1(domain % dminfo, mpicom_g)

    ! Identify SMP nodes and process/SMP mapping for this instance
    ! (Assume that processor names are SMP node names on SMP clusters.)
    inst_index = seq_comm_inst(glcID)
    write(c_inst_index,'(i8)') inst_index

    if (info_taskmap_comp > 0) then

       if (info_taskmap_comp == 1) then
          verbose_taskmap_output = .false.
       else
          verbose_taskmap_output = .true.
       endif

       call MPI_comm_size(mpicom_g,npes,ierr)
       write(c_npes,'(i8)') npes

       if (iam==0) then
          write(glcLogUnit,'(/,3A)') &
             trim(adjustl(c_npes)), &
             ' pes participating in computation of MPAS-ALBANY-LANDICE instance #', &
             trim(adjustl(c_inst_index))
          call shr_sys_flush(glcLogUnit)
       endif

       call t_startf("shr_taskmap_write")
       call shr_taskmap_write(glcLogUnit, mpicom_g,                 &
                              'GLC #'//trim(adjustl(c_inst_index)), &
                              verbose=verbose_taskmap_output        )
       call t_stopf("shr_taskmap_write")

    endif

    ! Setup function pointers for MALI core and domain types
    call li_setup_core(corelist)
    call li_setup_domain(domain)
    domain % domainID = 0

    ! ===========
    ! Initialize log manager
    call mpas_log_init(domain % logInfo, domain, unitNumbers=(/glcLogUnit, glcPossibleErrUnit/), err=ierr)
    if ( ierr /= 0 ) then
       write(glcLogUnit,*) 'ERROR: log init failed for core ' // trim(domain % core % coreName)
       call mpas_dmpar_abort(domain % dminfo)
    end if

    ! ----------
    ! Process namelist and streams files
    ! ----------
    ! Override the names of the stream and namelist files
    domain % namelist_filename = 'mali_in'
    domain % streams_filename = 'streams.landice'

    ! Setup namelist variables, and read the namelist
    ierr = domain % core % setup_namelist(domain % configs, domain % namelist_filename, domain % dminfo)
    if ( ierr /= 0 ) then
       call mpas_log_write('Namelist setup failed for core ' // trim(domain % core % coreName), MPAS_LOG_CRIT)
    end if

    ! Set core specific options here
    ! Disable output from all but the master task for E3SM!
    ! (This overrides the default set by mpas_log_init based on MPAS_DEBUG setting.)
    call mpas_pool_get_config(domain % configs, 'config_create_all_logs_in_e3sm', config_create_all_logs_in_e3sm)
    if (config_create_all_logs_in_e3sm) then
       domain % logInfo % outputLog % isActive = .true.
    else
       if (iam /= 0) then
          domain % logInfo % outputLog % isActive = .false.
       endif
    endif

    ! After core has had a chance to modify log defaults, open the output log
    call mpas_log_open(err=ierr)
    if ( ierr /= 0 ) then
       write(glcLogUnit,*) 'ERROR: log open failed for core ' // trim(domain % core % coreName)
       call mpas_dmpar_abort(domain % dminfo)
    end if
    ! ===========

    call mpas_framework_init_phase2(domain, io_system)

    ! Define package variables
    ierr = domain % core % define_packages(domain % packages)
    if ( ierr /= 0 ) then
       call mpas_log_write('Package definition failed for core ' // trim(domain % core % coreName), MPAS_LOG_CRIT)
    end if

    ! Setup packages (i.e. determine if they should be on or off)
    ierr = domain % core % setup_packages(domain % configs, domain % packages, domain % iocontext)
    if ( ierr /= 0 ) then
       call mpas_log_write('Package setup failed for core ' // trim(domain % core % coreName), MPAS_LOG_CRIT)
    end if

    ! Setup decompositions available for dimensions
    ierr = domain % core % setup_decompositions(domain % decompositions)
    if ( ierr /= 0 ) then
       call mpas_log_write('Decomposition setup failed for core ' // trim(domain % core % coreName), MPAS_LOG_CRIT)
    end if


    ! ----------
    ! Override namelist options based on start type
    ! ----------
    call seq_infodata_GetData( infodata, start_type=starttype)
    if (     trim(starttype) == trim(seq_infodata_start_type_start)) then
       runtype = "initial"
    else if (trim(starttype) == trim(seq_infodata_start_type_cont) ) then
       runtype = "continue"
    else if (trim(starttype) == trim(seq_infodata_start_type_brnch)) then
       runtype = "branch"
    else
       call mpas_log_write('glc_comp_mct ERROR: infodata provided unknown starttype: ' // trim(starttype), MPAS_LOG_CRIT)
    end if
    if (runtype == "initial") then ! Start up run

        ! Turn off restart
        call mpas_pool_get_config(domain % configs, "config_do_restart", tempLogicalConfig)
        tempLogicalConfig = .false.

        ! Setup start time. Will be over written later when clocks are synchronized
        call mpas_pool_get_config(domain % configs, "config_start_time", tempCharConfig)
        tempCharConfig = trim(tempCharConfig) // "0:00:00"

        ! Setup run duration. Will be ignored in coupled run, since coupler defines how long the run is.
        call mpas_pool_get_config(domain % configs, "config_run_duration", tempCharConfig)
        tempCharConfig = "0001-00-00_00:00:00"

    else if (runtype == "continue" .or. runtype == "branch") then ! Restart run or branch run

        ! Turn on restart
        call mpas_pool_get_config(domain % configs, "config_do_restart", tempLogicalConfig)
        tempLogicalConfig = .true.

        ! Set start time to be read from file
        call mpas_pool_get_config(domain % configs, "config_start_time", tempCharConfig)
        tempCharConfig = "file"

        ! Setup run duration. Will be ignored in coupled run, since coupler defines how long the run is.
        call mpas_pool_get_config(domain % configs, "config_run_duration", tempCharConfig)
        tempCharConfig = "0001-00-00_00:00:00"

    end if

    ! Setup MALI simulation clock
    ierr = domain % core % setup_clock(domain % clock, domain % configs)
    if ( ierr /= 0 ) then
       call mpas_log_write('Clock setup failed for core ' // trim(domain % core % coreName), MPAS_LOG_CRIT)
    end if

    call mpas_log_write('Reading streams configuration from file '//trim(domain % streams_filename))
    inquire(file=trim(domain % streams_filename), exist=streamsExists)

    if ( .not. streamsExists ) then
       call mpas_log_write('Streams file '//trim(domain % streams_filename)//' does not exist.', MPAS_LOG_CRIT)
    end if

    !
    ! Using information from the namelist, a graph.info file, and a file containing
    !    mesh fields, build halos and allocate blocks in the domain
    !
    ierr = domain % core % get_mesh_stream(domain % configs, mesh_stream)
    if ( ierr /= 0 ) then
       call mpas_log_write('Failed to find mesh stream for core ' // trim(domain % core % coreName), MPAS_LOG_CRIT)
    end if


    call mpas_f_to_c_string(domain % streams_filename, c_filename)
    call mpas_f_to_c_string(mesh_stream, c_mesh_stream)
    c_comm = domain % dminfo % comm
    call xml_stream_get_attributes(c_filename, c_mesh_stream, c_comm, &
                                   c_mesh_filename_temp, c_ref_time_temp, &
                                   c_filename_interval_temp, c_iotype, c_ierr)
    if (c_ierr /= 0) then
       call mpas_log_write('xml_stream_get_attributes failed.', MPAS_LOG_CRIT)
    end if
    call mpas_c_to_f_string(c_mesh_filename_temp, mesh_filename_temp)
    call mpas_c_to_f_string(c_ref_time_temp, ref_time_temp)
    call mpas_c_to_f_string(c_filename_interval_temp, filename_interval_temp)
    call mpas_c_to_f_string(c_iotype, iotype)

    if (trim(iotype) == 'pnetcdf') then
       mesh_iotype = MPAS_IO_PNETCDF
    else if (trim(iotype) == 'pnetcdf,cdf5') then
       mesh_iotype = MPAS_IO_PNETCDF5
    else if (trim(iotype) == 'netcdf') then
       mesh_iotype = MPAS_IO_NETCDF
    else if (trim(iotype) == 'netcdf4') then
       mesh_iotype = MPAS_IO_NETCDF4
    else if (trim(iotype) == 'adios') then
       mesh_iotype = MPAS_IO_ADIOS
    else if (trim(iotype) == 'adiosc') then
       mesh_iotype = MPAS_IO_ADIOSC
    else
       mesh_iotype = MPAS_IO_PNETCDF
    end if

    start_time = mpas_get_clock_time(domain % clock, MPAS_START_TIME, ierr)
    if ( trim(ref_time_temp) == 'initial_time' ) then
        call mpas_get_time(start_time, dateTimeString=ref_time_temp, ierr=ierr)
    end if

    if ( trim(filename_interval_temp) == 'none' ) then
        call mpas_expand_string(ref_time_temp, -1, mesh_filename_temp, mesh_filename)
    else
        call mpas_set_time(ref_time, dateTimeString=ref_time_temp, ierr=ierr)
        call mpas_set_timeInterval(filename_interval, timeString=filename_interval_temp, ierr=ierr)
        call mpas_build_stream_filename(ref_time, start_time, filename_interval, mesh_filename_temp, -1, mesh_filename, ierr)
    end if

    call mpas_log_write(' ** Attempting to bootstrap MPAS framework using stream: ' // trim(mesh_stream))

    ! Bootstrap framework (1). Here data structures are setup, but dimensions and arrays are not finalized.
    call mpas_bootstrap_framework_phase1(domain, mesh_filename, mesh_iotype)

    !
    ! Set up run-time streams
    !
    call MPAS_stream_mgr_init(domain % streamManager, domain % ioContext, domain % clock, domain % blocklist % allFields, domain % packages, domain % blocklist % allStructs)

    call add_stream_attributes(domain % streamManager, domain)

    ! Setup all immutable streams for the core
    ierr = domain % core % setup_immutable_streams(domain % streamManager)
    if ( ierr /= 0 ) then
       call mpas_log_write('Immutable streams setup failed for core ' // trim(domain % core % coreName), MPAS_LOG_CRIT)
    end if

    ! Parse / read all streams configuration
    mgr_p = c_loc(domain % streamManager)
    call xml_stream_parser(c_filename, mgr_p, c_comm, c_ierr)
    if (c_ierr /= 0) then
       call mpas_log_write('xml_stream_parser failed.', MPAS_LOG_CRIT)
    end if

    my_task = domain % dminfo % my_proc_id

    !
    ! Finalize the setup of blocks and fields
    !
    call mpas_bootstrap_framework_phase2(domain)

    ! Determine coupling type (not currently needed by MALI)
    call seq_infodata_GetData(infodata, cpl_seq_option=cpl_seq_option)

    ! Determine if ocn to glc thermal forcing coupling is on
    call seq_infodata_GetData(infodata, ocn_c2_glctf=ocn_c2_glctf)

    ! Determine the mask applied to the ice-shelf geometry sent to the ocean
    call seq_infodata_GetData(infodata, glc2ocn_shelf_mask=glc2ocn_shelf_mask)
    select case (trim(glc2ocn_shelf_mask))
    case ('below_sea_level')
       shelfMaskUngrounded = .false.
    case ('ungrounded')
       shelfMaskUngrounded = .true.
    case default
       call mpas_log_write('glc_comp_mct ERROR: unknown glc2ocn_shelf_mask: ' // &
                           trim(glc2ocn_shelf_mask), MPAS_LOG_CRIT)
    end select

    ! Initialize the MALI core
    ierr = domain % core % core_init(domain, timeStamp)
    if ( ierr /= 0 ) then
       call mpas_log_write('Core init failed for core ' // trim(domain % core % coreName), MPAS_LOG_CRIT)
    end if

!-----------------------------------------------------------------------
!
!   initialize time-stamp information
!
!-----------------------------------------------------------------------
    call t_stopf ('mali_init')

#ifdef HAVE_MOAB
    call init_moab_mpas(domain, glcID, MBGLID)
    call mpas_log_write('initialized MOAB MPAS land ice instance... ')
#ifdef MOABDEBUG
    if (MBGLID .ge. 0 ) then !  we are on glc comp pes
       outfile = 'GLC_mpas.h5m'//C_NULL_CHAR
       wopts   = ';PARALLEL=WRITE_PART'//C_NULL_CHAR
       ierrmb = iMOAB_WriteMesh(MBGLID, trim(outfile), trim(wopts))
    endif
#endif
#endif

!-----------------------------------------------------------------------
!
!   check for consistency of mali and sync clock initial time
!
!-----------------------------------------------------------------------

    if (runtype == 'initial') then
       call seq_timemgr_EClockGetData(EClock, ECurrTime=currTime % t)
       call mpas_set_clock_time(domain % clock, currTime, MPAS_START_TIME, ierr)
       call mpas_set_clock_time(domain % clock, currTime, MPAS_NOW, ierr)
    else if (runtype == 'continue' .or. runtype == 'branch') then
       call seq_timemgr_EClockGetData(EClock, ECurrTime=currTime % t)
       call mpas_set_clock_time(domain % clock, currTime, MPAS_START_TIME, ierr)
       call mpas_set_clock_time(domain % clock, currTime, MPAS_NOW, ierr)
    end if
    call check_clocks_sync(domain % clock, Eclock, err_tmp)
    ierr = ior(ierr,err_tmp)

    ! Reset the alarm for checking for force setting of the adaptive timestep interval
    if (mpas_is_alarm_ringing(domain % clock, 'adaptiveTimestepForceInterval', ierr=err_tmp)) then
       ierr = ior(ierr, err_tmp)
       call mpas_reset_clock_alarm(domain % clock, 'adaptiveTimestepForceInterval', ierr=err_tmp)
       ierr = ior(ierr, err_tmp)
    endif
    ierr = ior(ierr, err_tmp)

!-----------------------------------------------------------------------
!
!   initialize MCT attribute vectors and indices
!
!-----------------------------------------------------------------------

    call t_startf ('mali_mct_init')

    call glc_cpl_indices_set()

    call glc_SetGSMap_mct( mpicom_g, glcID, GSMap_g )
    lsize = mct_gsMap_lsize(gsMap_g, mpicom_g)
    call mpas_log_write('MALI gsMap lsize = $i', intArgs=(/lsize/))

    ! Initialize mct glc domain (needs glc initialization info)
    call glc_domain_mct( lsize, gsMap_g, dom_g )

    ! Initialize mct attribute vectors

    call mct_aVect_init(x2g_g, rList=seq_flds_x2g_fields, lsize=lsize)
    call mct_aVect_zero(x2g_g)

    call mct_aVect_init(g2x_g, rList=seq_flds_g2x_fields, lsize=lsize)
    call mct_aVect_zero(g2x_g)

    nsend = mct_avect_nRattr(g2x_g)
    nrecv = mct_avect_nRattr(x2g_g)

#ifdef HAVE_MOAB
    ! initialize moab tag storage for the coupling fields, on cells;
    ! also allocate the arrays used to move data between MALI and the tags
    mblsize = lsize
    totalmbls = mblsize * nsend  ! size of the double array for g2x fields
    allocate ( g2x_gm (lsize, nsend) )
    allocate ( g2x_gm2(nsend, lsize) )
    g2x_gm  = 0.0_RKIND
    g2x_gm2 = 0.0_RKIND

    tagtype = 1  ! dense, double
    numco = 1    ! one value per cell
    ent_type = 1 ! cells
    tagname = trim(seq_flds_g2x_fields)//C_NULL_CHAR
    ierrmb = iMOAB_DefineTagStorage(MBGLID, tagname, tagtype, numco, tagindex)
    if ( ierrmb /= 0 ) then
       call mpas_log_write('cannot define tags for MOAB g2x fields', MPAS_LOG_ERR)
    endif
    ierrmb = iMOAB_SetDoubleTagStorage ( MBGLID, tagname, totalmbls, ent_type, g2x_gm )
    if ( ierrmb /= 0 ) then
       call mpas_log_write('fail to zero MOAB g2x fields', MPAS_LOG_ERR)
    endif

    totalmbls_r = mblsize * nrecv  ! size of the double array for x2g fields
    allocate ( x2g_gm (lsize, nrecv) )
    allocate ( x2g_gm2(nrecv, lsize) )
    x2g_gm  = 0.0_RKIND
    x2g_gm2 = 0.0_RKIND

    tagname = trim(seq_flds_x2g_fields)//C_NULL_CHAR
    ierrmb = iMOAB_DefineTagStorage(MBGLID, tagname, tagtype, numco, tagindex)
    if ( ierrmb /= 0 ) then
       call mpas_log_write('cannot define tags for MOAB x2g fields', MPAS_LOG_ERR)
    endif
    ierrmb = iMOAB_SetDoubleTagStorage ( MBGLID, tagname, totalmbls_r, ent_type, x2g_gm )
    if ( ierrmb /= 0 ) then
       call mpas_log_write('fail to zero MOAB x2g fields', MPAS_LOG_ERR)
    endif

    ! add domain tags and fill them with the same values used for the mct domain
    tagname = trim(seq_flds_dom_fields)//C_NULL_CHAR
    ierrmb = iMOAB_DefineTagStorage(MBGLID, tagname, tagtype, numco, tagindex)
    if ( ierrmb /= 0 ) then
       call mpas_log_write('cannot define tags for MOAB dom fields', MPAS_LOG_ERR)
    endif
    call glc_domain_moab(MBGLID)
#endif

!-----------------------------------------------------------------------
!
!   initialize necessary coupling info
!
!-----------------------------------------------------------------------

    ! set glc_cpl_dt (coupling interval in integer seconds) from the EClock
    call seq_timemgr_EClockGetData(EClock, dtime=glc_cpl_dt)
    ! convert this dt to a time interval
    call mpas_set_timeInterval(alarmTimeStep, S=glc_cpl_dt, ierr=err_tmp)
    call mpas_get_timeInterval(alarmTimeStep, timeString=coupleTimeStamp, ierr=ierr)
    ierr = ior(ierr,err_tmp)
    call mpas_log_write( 'Applying GLC coupling dt (s) of: $i', intArgs=(/glc_cpl_dt/))

    ! Verify the mpas time step fits into a coupling interval
    call mpas_pool_get_config(domain % configs, 'config_dt', tempCharConfig)
    call mpas_set_timeInterval(denInterval, timeString=tempCharConfig, ierr=ierr)
    call mpas_set_timeInterval(zeroInterval, S=0, ierr=ierr)
    call mpas_interval_division(start_time, alarmTimeStep, denInterval, numDivs, remInterval)

    ierr = 0

    if ( alarmTimeStep < denInterval ) then
       ierr = 1
    end if
    ierr_local = ierr
    call mpas_dmpar_max_int(domain % dminfo, ierr_local, ierr)

    if ( ierr == 1 ) then
       call mpas_log_write('Coupling interval is: ' // trim(coupleTimeStamp), MPAS_LOG_ERR)
       call mpas_log_write('        GLC Model time step is: ' // trim(tempCharConfig), MPAS_LOG_ERR)

       call mpas_log_write('        The model time step cannot be longer then the coupling interval', MPAS_LOG_ERR)
       call mpas_log_write('Model is not properly configured for coupling interval.', MPAS_LOG_CRIT)
    end if

    if ( remInterval > zeroInterval ) then
       ierr = 1
    end if

    ierr_local = ierr
    call mpas_dmpar_max_int(domain % dminfo, ierr_local, ierr)

    if ( ierr == 1 ) then
       call mpas_log_write('Coupling interval is: ' // trim(coupleTimeStamp), MPAS_LOG_ERR)
       call mpas_log_write('        GLC Model time step is: ' // trim(tempCharConfig), MPAS_LOG_ERR)
       call mpas_log_write('        These are not synchronized, so time steps will not match to coupling interval boundaries.', MPAS_LOG_ERR)
       call mpas_log_write('        Please reconfigure either the coupling interval or the time step.', MPAS_LOG_ERR)
       call mpas_log_write('Model is not properly configured for coupling interval.', MPAS_LOG_CRIT)
    end if

    ! set coupling alarm
    alarmStartTime = currTime
    call mpas_add_clock_alarm(domain % clock, coupleAlarmID, alarmStartTime, alarmTimeStep, ierr=err_tmp)
    ierr = ior(ierr,err_tmp)
    call mpas_reset_clock_alarm(domain % clock, coupleAlarmID, ierr=err_tmp)
    ierr = ior(ierr,err_tmp)


    ! Setup clock for initial runs
    if ( runtype == 'initial' ) then
       block_ptr => domain % blocklist
       do while(associated(block_ptr))
!          call mpas_pool_get_subpool(block_ptr % structs, 'forcing', forcingPool)
!          call mpas_pool_get_subpool(block_ptr % structs, 'diagnostics', diagnosticsPool)

!          call ocn_time_average_coupled_init(forcingPool)
!          call ocn_time_average_coupled_accumulate(diagnosticsPool, forcingPool)
          block_ptr => block_ptr % next
       end do
    end if

    !call mpas_print_alarm(domain % clock, couplealarmID, ierr) ! DEBUG to see alarm details

!-----------------------------------------------------------------------
!
!   get initial state from driver
!
!-----------------------------------------------------------------------

! GLC CURRENTLY DOES NOT REQUIRE IMPORT OF THE INITIAL STATE
!    call glc_import_mct(x2g_g, errorCode)
!    if (errorCode /= 0) then
!       call mpas_dmpar_global_abort('ERROR in glc_import_mct')
!    endif

! MPASO builds forcing arrays, which we don't have
!    ! Build forcing arrays.
!    block_ptr => domain % blocklist
!    do while(associated(block_ptr))
!        call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool)
!        call mpas_pool_get_subpool(block_ptr % structs, 'state', statePool)
!        call mpas_pool_get_subpool(block_ptr % structs, 'forcing', forcingPool)
!        call ocn_forcing_build_arrays(meshPool, statePool, forcingPool, ierr, 1)
!        call ocn_forcing_build_transmission_array(meshPool, statePool, forcingPool, ierr, 1)
!        block_ptr => block_ptr % next
!    end do

! initialize ocean z-levels, if necessary
! these are used for ocean thermal forcing coupling
    call init_ocean_z_levels(domain, err_tmp)
    ierr = ior(ierr,err_tmp)

!-----------------------------------------------------------------------
!
!   Calculate initial state in MALI (velocity, upperSurface, masks, etc.)
!
!-----------------------------------------------------------------------
    err_tmp = li_core_initial_solve(domain)
    ierr = ior(ierr,err_tmp)  ! li_core_finalize would abort if there was an error, but being safe.


    itimestep = 0  ! Initialize this module, save counter variable

! MPASO handles an average pool here, which we don't have
!    block_ptr => domain % blocklist
!    do while(associated(block_ptr))
!      call mpas_pool_get_subpool(block_ptr % structs, 'average', averagePool)
!      call ocn_time_average_init(averagePool)
!      block_ptr => block_ptr % next
!    end do

!    call ocn_analysis_compute_startup(domain, stream_manager, ierr)

    ! Reset all output alarms, to prevent initial time step from writing any output, unless it's ringing.
    call mpas_stream_mgr_reset_alarms(domain % streamManager, direction=MPAS_STREAM_OUTPUT, ierr=ierr)
    call mpas_stream_mgr_reset_alarms(domain % streamManager, direction=MPAS_STREAM_INPUT, ierr=ierr)

!-----------------------------------------------------------------------
!
!   send initial state to driver
!
!-----------------------------------------------------------------------

#ifdef HAVE_MOAB
    g2x_gm2 = 0.0_RKIND
    call glc_export_mct(g2x_gm2, errorCode)
    if (errorCode /= 0) then
       call mpas_log_write('Error in glc_export_mct', MPAS_LOG_CRIT)
    endif
    ! set the initial g2x fields into the MOAB tags on cells
    g2x_gm = transpose(g2x_gm2)
    tagname = trim(seq_flds_g2x_fields)//C_NULL_CHAR
    ent_type = 1 ! cells
    ierrmb = iMOAB_SetDoubleTagStorage ( MBGLID, tagname, totalmbls, ent_type, g2x_gm )
    if ( ierrmb /= 0 ) then
       call mpas_log_write('fail to set MOAB g2x fields', MPAS_LOG_ERR)
    endif
#else
    call glc_export_mct(g2x_g%rAttr, errorCode)
    if (errorCode /= 0) then
       call mpas_log_write('Error in glc_export_mct', MPAS_LOG_CRIT)
    endif
#endif

    ! Setup clock for initial runs
! Some MPASO ocean pools handled here, but we don't have them.
!    if ( runtype == 'continue' ) then
!      block_ptr => domain % blocklist
!      do while(associated(block_ptr))
!        call mpas_pool_get_subpool(block_ptr % structs, 'forcing', forcingPool)
!        call mpas_pool_get_subpool(block_ptr % structs, 'diagnostics', diagnosticsPool)
!        call mpas_pool_get_subpool(block_ptr % structs, 'average', averagePool)
!        call ocn_time_average_init(averagePool)
!        call ocn_time_average_coupled_init(forcingPool)
!        call ocn_time_average_coupled_accumulate(diagnosticsPool, forcingPool)
!        block_ptr => block_ptr % next
!      end do
!    end if

    call t_stopf ('mali_mct_init')

    call seq_infodata_PutData( infodata, glc_prognostic=.true.)


!----------------------------------------------------------------------------
!   Reset shr logging to original values
!----------------------------------------------------------------------------
    call shr_file_setLogUnit (shrlogunit)
    call shr_file_setLogLevel(shrloglev)

#if defined (_MEMTRACE)
    if(iam  == 0) then
        lbnum=1
        call memmon_dump_fort('memmon.out','glc_init_mct:end::',lbnum)
        call memmon_reset_addr()
    endif
#endif

    call mpas_log_write('=== Completed glc_init_mct ===', flushNow=.true.)

!-----------------------------------------------------------------------
!EOC

  end subroutine glc_init_mct!}}}



!***********************************************************************
!
! !IROUTINE: glc_run_mct
!
! !INTERFACE:
  subroutine glc_run_mct( EClock, cdata_g, x2g_g, g2x_g)!{{{

    ! MALI modules
    use li_time_integration
    use li_statistics
    use li_time_average_coupled

    implicit none
!
! !DESCRIPTION:
! Run MALI for one coupling interval
!
! !INPUT/OUTPUT PARAMETERS:
    type(ESMF_Clock)            , intent(inout) :: EClock
    type(seq_cdata)             , intent(inout) :: cdata_g
    type(mct_aVect)             , intent(inout) :: x2g_g
    type(mct_aVect)             , intent(inout) :: g2x_g

!! !REVISION HISTORY:
!! Author: Matt Hoffman

!!-----------------------------------------------------------------------
!!
!!  local variables
!!
!!-----------------------------------------------------------------------
! Variables related to E3SM coupler
      integer :: shrloglev, shrlogunit

! Variable related to MALI
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: geometryPool, meshPool, timeAveragingPool
      integer, pointer :: config_stats_interval   !< interval (number oftimesteps) for writing stats
      logical, pointer :: config_do_restart, config_write_output_on_startup, config_write_stats_on_startup
      character(len=StrKIND), pointer :: config_restart_timestamp_name

      type (MPAS_Time_Type) :: currTime
      character(len=StrKIND) :: timeStamp, streamName
      integer :: err, err_tmp, globalErr, streamDirection, iam
      logical :: solveVelo, streamActive, readDataMode
#ifdef HAVE_MOAB
      integer :: ierrmb, ent_type
      character(CXX) :: tagname
#ifdef MOABDEBUG
      integer :: cur_glc_stepno
      character(CXX) :: outfile, wopts, lnum
#endif
#endif

      iam = domain % dminfo % my_proc_id

      ! Set MPAS Log module instance
      mpas_log_info => domain % logInfo
      call mpas_log_write("")
      call mpas_log_write("=== Beginning glc_run_mct ===")

      err = 0
      err_tmp = 0
      globalErr = 0

      ! Setup log information.
      call shr_file_getLogUnit (shrlogunit)
      call shr_file_getLogLevel(shrloglev)
      call shr_file_setLogUnit (glcLogUnit)

      ! Get config options that will be needed
      call mpas_pool_get_config(domain % configs, 'config_restart_timestamp_name', config_restart_timestamp_name)
      call mpas_pool_get_config(domain % configs, 'config_stats_interval', config_stats_interval)

      ! reset coupler alarm before we start

      call mpas_reset_clock_alarm(domain % clock, coupleAlarmID, ierr=err_tmp)
      err = ior(err, err_tmp)

      ! Get current time
      currTime = mpas_get_clock_time(domain % clock, MPAS_NOW, err_tmp)
      err = ior(err, err_tmp)

      ! Import state from coupler
#ifdef HAVE_MOAB
      tagname = trim(seq_flds_x2g_fields)//C_NULL_CHAR
      ent_type = 1 ! cells
      ierrmb = iMOAB_GetDoubleTagStorage ( MBGLID, tagname, totalmbls_r, ent_type, x2g_gm )
      if ( ierrmb /= 0 ) then
         call mpas_log_write('fail to get MOAB x2g fields', MPAS_LOG_ERR)
      endif
      x2g_gm2 = transpose(x2g_gm)
      call glc_import_mct(x2g_gm2, err_tmp)
#else
      call glc_import_mct(x2g_g%rAttr, err_tmp)
#endif
      err = ior(err,err_tmp)

      ! Initialize time average fields
      block => domain % blocklist
      do while(associated(block))
        call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
        call mpas_pool_get_subpool(block % structs, 'timeAveraging', timeAveragingPool)
        call li_time_average_coupled_init(meshPool,timeAveragingPool)
        block => block % next
      end do

      ! During integration, time level 1 stores the model state to be solved.
      ! For a variables with a second time level, it is the previous value.
      do while (.not. mpas_is_alarm_ringing(domain % clock, coupleAlarmID, ierr=err_tmp))
         err = ior(err,err_tmp)

         itimestep = itimestep + 1

         call mpas_log_write('Starting timestep number $i', intArgs=(/iTimeStep/))

         ! ===
         ! === Perform Timestep
         ! ===
         call mpas_timer_start("time integration")

         call li_timestep(domain, err_tmp)
         err = ior(err,err_tmp)

         currTime = mpas_get_clock_time(domain % clock, MPAS_NOW, err_tmp)
         call mpas_get_time(curr_time=currTime, dateTimeString=timeStamp, ierr=err_tmp)

         ! Write statistics at designated interval
         if (config_stats_interval > 0) then
            if (mod(itimestep, config_stats_interval) == 0) then
               call mpas_timer_start("compute_statistics")
               call li_compute_statistics(domain, itimestep)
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

         ! NOTE: If any input ("forcing") files here contain fields that the coupler also passes, 
         ! the input file versions here will clobber the fields passed from the coupler.

         ! In data mode, a new thickness record replaces the thickness after li_timestep has
         ! computed the masks and surfaces from it, so these need updating before they are
         ! written or exported.
         readDataMode = .false.
         if (mpas_stream_mgr_stream_exists(domain % streamManager, dataModeStreamName)) then
            readDataMode = mpas_stream_mgr_ringing_alarms(domain % streamManager, streamID=dataModeStreamName, &
                                                          direction=MPAS_STREAM_INPUT, ierr=err_tmp)
            err = ior(err, err_tmp)
         end if

         call mpas_stream_mgr_read(domain % streamManager, whence=MPAS_STREAM_LATEST_BEFORE, saveActualWhen = .true., ierr=err_tmp)
         err = ior(err, err_tmp)
         call mpas_stream_mgr_reset_alarms(domain % streamManager, direction=MPAS_STREAM_INPUT, ierr=err_tmp)
         err = ior(err, err_tmp)

         if (readDataMode) then
            call update_masks_and_geometry(err_tmp)
            err = ior(err, err_tmp)
         end if

         ! call analysis driver compute, restart, write subroutines
         ! (note: alarms and timers are handled by the analysis member code)
         call li_analysis_compute(domain, err_tmp)
         err = ior(err, err_tmp)
         call li_analysis_restart(domain, err_tmp)
         err = ior(err, err_tmp)
         call li_analysis_write(domain, err_tmp)
         err = ior(err, err_tmp)

         ! ===
         ! === Write Output and/or Restart, if needed
         ! ===
         call mpas_timer_start("write output")

         ! Reset any restart alarms to prevent restart files being written without the coupler requesting it.
         call mpas_stream_mgr_begin_iteration(domain % streamManager)

         do while ( mpas_stream_mgr_get_next_stream( domain % streamManager, streamID=streamName, &
                    directionProperty=streamDirection, activeProperty=streamActive ) )

            if ( streamActive .and. streamDirection == MPAS_STREAM_INPUT_OUTPUT ) then
               call mpas_stream_mgr_reset_alarms(domain % streamManager, streamID=streamName, ierr=err_tmp)
               err = ior(err,err_tmp)
            end if
         end do
         err = ior(err, err_tmp)

         ! These calls will handle ALL output streams that need writing.
         ! [Could add them individually, as the ocean does, if some other actions are needed when a
         ! specific alarm is ringing (e.g., global stats calculated only when output stream gets written)]
         call mpas_stream_mgr_write(domain % streamManager, ierr=err_tmp)
         err = ior(err, err_tmp)
         call mpas_stream_mgr_reset_alarms(domain % streamManager,   direction=MPAS_STREAM_OUTPUT, ierr=err_tmp)
         err = ior(err, err_tmp)
         call mpas_timer_stop("write output")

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
         err = ior(err, err_tmp)

         ! === error check and exit
         call mpas_dmpar_max_int(domain % dminfo, err, globalErr)  ! Find out if any blocks got an error
         if (globalErr > 0) then
             call mpas_log_write("An error has occurred in mpas_core_run. Aborting...", MPAS_LOG_CRIT)
         endif

         call mpas_log_write('Completed timestep number $i', intArgs=(/iTimeStep/))
      end do
      err = ior(err, err_tmp)

      ! Move time levels back so current values are in time level 1 for any additional output/export
      block => domain % blocklist
      do while(associated(block))
         call mpas_pool_get_subpool(block % structs, 'geometry', geometryPool)
         call mpas_pool_shift_time_levels(geometryPool)
         block => block % next
      end do


      ! Check if coupler wants us to write a restart file.
      ! We only write restart files at the end of a coupling interval
      if (seq_timemgr_RestartAlarmIsOn(EClock)) then

         ! Write a restart file, because the coupler asked for it.
         call mpas_stream_mgr_begin_iteration(domain % streamManager)

         do while ( mpas_stream_mgr_get_next_stream( domain % streamManager, streamID=streamName, &
                    directionProperty=streamDirection, activeProperty=streamActive ) )

            if ( streamActive .and. streamDirection == MPAS_STREAM_INPUT_OUTPUT ) then
               call mpas_stream_mgr_write(domain % streamManager, forceWriteNow=.true., streamID=streamName, ierr=err_tmp)
               err = ior(err,err_tmp)
            end if
         end do

         if ( iam == 0 ) then
            open(22, file=config_restart_timestamp_name, form='formatted', status='replace')
            write(22, *) trim(timeStamp)
            close(22)
         end if
      end if

      ! Normalize time averaged fields
!      block_ptr => domain % blocklist
!      do while(associated(block_ptr))
!        call mpas_pool_get_subpool(block_ptr % structs, 'forcing', forcingPool)
!        call ocn_time_average_coupled_normalize(forcingPool)
!        block_ptr => block_ptr % next
!      end do

      ! Export state to coupler
#ifdef HAVE_MOAB
      g2x_gm2 = 0.0_RKIND
      call glc_export_mct(g2x_gm2, err_tmp)
      g2x_gm = transpose(g2x_gm2)
      tagname = trim(seq_flds_g2x_fields)//C_NULL_CHAR
      ent_type = 1 ! cells
      ierrmb = iMOAB_SetDoubleTagStorage ( MBGLID, tagname, totalmbls, ent_type, g2x_gm )
      if ( ierrmb /= 0 ) then
         call mpas_log_write('fail to set MOAB g2x fields', MPAS_LOG_ERR)
      endif
#ifdef MOABDEBUG
      call seq_timemgr_EClockGetData( EClock, stepno=cur_glc_stepno )
      write(lnum,"(I0.2)") cur_glc_stepno
      outfile = 'glc_export_'//trim(lnum)//'.h5m'//C_NULL_CHAR
      wopts   = 'PARALLEL=WRITE_PART'//C_NULL_CHAR
      ierrmb = iMOAB_WriteMesh(MBGLID, outfile, wopts)
#endif
#else
      call glc_export_mct(g2x_g%rAttr, err_tmp)
#endif
      err = ior(err,err_tmp)

      ! Move time levels back the way MPAS will expect them on the next time step
      block => domain % blocklist
      do while(associated(block))
         call mpas_pool_get_subpool(block % structs, 'geometry', geometryPool)
         call mpas_pool_shift_time_levels(geometryPool)
         block => block % next
      end do

      call check_clocks_sync(domain % clock, Eclock, err_tmp)
      err = ior(err,err_tmp)

      call mpas_log_write('=== Completed glc_run_mct. ===', flushNow=.true.)

      ! Reset I/O logs
      call shr_file_setLogUnit (shrlogunit)
      call shr_file_setLogLevel(shrloglev)

!-----------------------------------------------------------------------
  end subroutine glc_run_mct!}}}



!***********************************************************************
!
! !ROUTINE: glc_final_mct
!
! !INTERFACE:
  subroutine glc_final_mct( EClock, cdata_g, x2g_g, g2x_g)!{{{

    ! MPAS Framework modules
    use mpas_stream_manager, only : MPAS_stream_mgr_finalize
    ! MPAS Land Ice modules
    use li_velocity, only: li_velocity_finalize
!
! !DESCRIPTION:
! Finalize MALI
!
! !USES:
! !ARGUMENTS:
    type(ESMF_Clock)            , intent(inout) :: EClock
    type(seq_cdata)             , intent(inout) :: cdata_g
    type(mct_aVect)             , intent(inout) :: x2g_g
    type(mct_aVect)             , intent(inout) :: g2x_g
!
! !REVISION HISTORY:
! Author: Matt Hoffman

!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------
    integer :: shrloglev, shrlogunit, iam
    integer :: err, err_tmp, iErr, ioerr
    character(len=StrKIND) :: ioerrstr

!-----------------------------------------------------------------------

    iam = domain % dminfo % my_proc_id

    ! Set MPAS Log module instance
    mpas_log_info => domain % logInfo

    ! Setup I/O logs
    call shr_file_getLogUnit (shrlogunit)
    call shr_file_getLogLevel(shrloglev)
    call shr_file_setLogUnit (glcLogUnit)

    ! Finalize MALI
    iErr = domain % core % core_finalize(domain)
    if ( iErr /= 0 ) then
       call mpas_log_write('Core finalize failed for core ' // trim(domain % core % coreName), MPAS_LOG_CRIT)
    end if

    call mpas_timer_write()

    call MPAS_stream_mgr_finalize(domain % streamManager)

    call mpas_log_finalize(iErr)
    if ( iErr /= 0 ) then
       write(glcLogUnit,*) 'ERROR: log finalize failed for core ' // trim(domain % core % coreName)
       call mpas_dmpar_abort(domain % dminfo)
    end if

    call mpas_framework_finalize(domain % dminfo, domain, io_system)

#ifdef HAVE_MOAB
    if (allocated(g2x_gm))  deallocate(g2x_gm)
    if (allocated(g2x_gm2)) deallocate(g2x_gm2)
    if (allocated(x2g_gm))  deallocate(x2g_gm)
    if (allocated(x2g_gm2)) deallocate(x2g_gm2)
#endif

    ! Reset I/O logs
    call shr_file_setLogUnit (shrlogunit)
    call shr_file_setLogLevel(shrloglev)

  end subroutine glc_final_mct!}}}



!***********************************************************************
! !ROUTINE: glc_SetGSMap_mct
! !INTERFACE:

 subroutine glc_SetGSMap_mct( mpicom_glc, GLCID, gsMap_glc )!{{{

   use mpas_dmpar

! !DESCRIPTION:
!  This routine sets up the MALI grid numbering for MCT
!
! !REVISION HISTORY:
!  same as module

! !INPUT/OUTPUT PARAMETERS:

    implicit none
    integer        , intent(in)    :: mpicom_glc
    integer        , intent(in)    :: GLCID
    type(mct_gsMap), intent(inout) :: gsMap_glc

!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

    integer,allocatable :: &
      gindex(:)

    integer ::   &
      i,j, k, n, iblock, &
      lsize, gsize,   &
      ier

    type (block_type), pointer :: block_ptr
    type (mpas_pool_type), pointer :: meshPool

    integer, dimension(:), pointer :: indexToCellID

    integer, pointer :: nCellsSolve

    ! Loop over all cells in all blocks to determine total number.
    n = 0
    block_ptr => domain % blocklist
    do while(associated(block_ptr))
      call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool)

      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)

      n = n + nCellsSolve
      block_ptr => block_ptr % next
    end do

    ! Determine total number of cells across all processors
    lsize = n
    call mpas_dmpar_sum_int(domain % dminfo, lsize, gsize)
    allocate(gindex(lsize),stat=ier)

    ! Setup the mapping (gindex)
    n = 0
    block_ptr => domain % blocklist
    do while(associated(block_ptr))
      call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool)

      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)

      call mpas_pool_get_array(meshPool, 'indexToCellID', indexToCellID)

      do i = 1, nCellsSolve
        n = n + 1
        gindex(n) = indexToCellID(i)
      end do
      block_ptr => block_ptr % next
    end do

    ! Init the gsMap with gindex
    call mct_gsMap_init( gsMap_glc, gindex, mpicom_glc, GLCID, lsize, gsize )

    deallocate(gindex)

!-----------------------------------------------------------------------
  end subroutine glc_SetGSMap_mct!}}}



!***********************************************************************
! !ROUTINE: glc_domain_mct
! !INTERFACE:

  subroutine glc_domain_mct( lsize, gsMap_g, dom_g )!{{{

! !DESCRIPTION:
!  This routine sets up the MCT domain for MALI
!
! !REVISION HISTORY:
!  same as module
!
! !INPUT/OUTPUT PARAMETERS:

    use shr_const_mod, only: SHR_CONST_PI, SHR_CONST_REARTH

    implicit none
    integer        , intent(in)    :: lsize
    type(mct_gsMap), intent(in)    :: gsMap_g
    type(mct_ggrid), intent(inout) :: dom_g

!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

    integer, pointer :: idata(:)

    real(kind=RKIND), pointer :: data(:)
    real(kind=RKIND) :: r2d

    integer :: i,j, k, n, ier

    type (block_type), pointer :: block_ptr

    type (mpas_pool_type), pointer :: meshPool

    integer, pointer :: nCellsSolve

    real (kind=RKIND), dimension(:), pointer :: lonCell, latCell, areaCell

    real (kind=RKIND), pointer :: sphere_radius

    r2d = 180.0_RKIND / SHR_CONST_PI

!-------------------------------------------------------------------
!
!  initialize mct domain type
!
!-------------------------------------------------------------------

    call mct_gGrid_init( GGrid=dom_g, CoordChars=trim(seq_flds_dom_coord), &
       OtherChars=trim(seq_flds_dom_other), lsize=lsize )
    call mct_aVect_zero(dom_g%data)
    allocate(data(lsize))

!-------------------------------------------------------------------
!
! Determine global gridpoint number attribute, GlobGridNum, which is set automatically by MCT
!
!-------------------------------------------------------------------

    call mct_gsMap_orderedPoints(gsMap_g, my_task, idata)
    call mct_gGrid_importIAttr(dom_g,'GlobGridNum',idata,lsize)

!-------------------------------------------------------------------
!
! Determine domain
! Initialize attribute vector with special value
!
!-------------------------------------------------------------------

    data(:) = -9999.0_RKIND
    call mct_gGrid_importRAttr(dom_g,"lat"  ,data,lsize)
    call mct_gGrid_importRAttr(dom_g,"lon"  ,data,lsize)
    call mct_gGrid_importRAttr(dom_g,"area" ,data,lsize)
    call mct_gGrid_importRAttr(dom_g,"aream",data,lsize)
    data(:) = 1.0_RKIND
    call mct_gGrid_importRAttr(dom_g,"mask",data,lsize)
    call mct_gGrid_importRAttr(dom_g,"frac",data,lsize)

!-------------------------------------------------------------------
!
! Fill in correct values for domain components
!
!-------------------------------------------------------------------

    n = 0
    block_ptr => domain % blocklist
    do while(associated(block_ptr))
      call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool)

      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)

      call mpas_pool_get_array(meshPool, 'lonCell', lonCell)

      do i = 1, nCellsSolve
        n = n + 1
        data(n) = lonCell(i) * r2d
      end do

      block_ptr => block_ptr % next
    end do
    !write(stderrUnit,*) 'lonrange',minval(data), maxval(data), n
    call mct_gGrid_importRattr(dom_g,"lon",data,lsize)

    n = 0
    block_ptr => domain % blocklist
    do while(associated(block_ptr))
      call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool)

      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)

      call mpas_pool_get_array(meshPool, 'latCell', latCell)

      !write(stderrUnit,*) 'lsize=',lsize,' nCellsSolve=', nCellsSolve

      do i = 1, nCellsSolve
        n = n + 1
        data(n) = latCell(i) * r2d
      end do
      block_ptr => block_ptr % next
    end do
    !write(stderrUnit,*) 'latrange',minval(data), maxval(data), n
    call mct_gGrid_importRattr(dom_g,"lat",data,lsize)

    n = 0
    block_ptr => domain % blocklist
    do while(associated(block_ptr))
      call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool)

      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)

      call mpas_pool_get_array(meshPool, 'areaCell', areaCell)

      ! Note: for spherical meshes, we should get the sphere_radius!
      ! But currently only supporting planar meshes
      !call mpas_pool_get_config(meshPool, 'sphere_radius', sphere_radius)

      do i = 1, nCellsSolve
        n = n + 1
        ! Convert m^2 to rad^2 with the same radius the coupler uses to convert back
        data(n) = areaCell(i) / SHR_CONST_REARTH**2
      end do
      block_ptr => block_ptr % next
    end do
    !write(stderrUnit,*) 'arearange',minval(data), maxval(data), n
    call mct_gGrid_importRattr(dom_g,"area",data,lsize)

    ! For now, assume mask and frac are 1 everywhere.
    ! This may need to be changed in the future.
    data(:) = 1.0_RKIND
    call mct_gGrid_importRattr(dom_g,"mask",data,lsize)
    call mct_gGrid_importRattr(dom_g,"frac",data,lsize)

    deallocate(data)
    deallocate(idata)

!-----------------------------------------------------------------------
  end subroutine glc_domain_mct!}}}

#ifdef HAVE_MOAB
!***********************************************************************
!
! !IROUTINE: glc_domain_moab
!
! !INTERFACE:
  subroutine glc_domain_moab( mbid )!{{{

! !DESCRIPTION:
!  Set the domain tags (lat, lon, area, mask, frac) on the MOAB mesh for MALI;
!  same values as the mct domain set by glc_domain_mct

    use shr_const_mod, only: SHR_CONST_PI, SHR_CONST_REARTH
    use iMOAB, only: iMOAB_SetDoubleTagStorage, iMOAB_GetMeshInfo

    implicit none
    integer, intent(in) :: mbid  ! moab app id for the MALI mesh on component pes

    real(kind=RKIND), allocatable :: data(:)
    real(kind=RKIND) :: r2d
    integer :: i, n, ierr, arrsize, ent_type
    character(CXX) :: tagname

    type (block_type), pointer :: block_ptr
    type (mpas_pool_type), pointer :: meshPool
    integer, pointer :: nCellsSolve
    real (kind=RKIND), dimension(:), pointer :: lonCell, latCell, areaCell

    integer nvert(3), nvise(3), nbl(3), nsurf(3), nvisBC(3)

    r2d = 180.0_RKIND / SHR_CONST_PI

    ! find out the number of local cells in the moab mesh
    ierr = iMOAB_GetMeshInfo ( mbid, nvert, nvise, nbl, nsurf, nvisBC )
    if ( ierr /= 0 ) then
       call mpas_log_write('fail to get moab mesh info for MALI', MPAS_LOG_ERR)
    endif
    arrsize = nvise(1)
    allocate(data(arrsize))
    ent_type = 1 ! cells

    n = 0
    block_ptr => domain % blocklist
    do while(associated(block_ptr))
      call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool)
      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)
      call mpas_pool_get_array(meshPool, 'lonCell', lonCell)
      do i = 1, nCellsSolve
        n = n + 1
        data(n) = lonCell(i) * r2d
      end do
      block_ptr => block_ptr % next
    end do
    tagname = 'lon'//C_NULL_CHAR
    ierr = iMOAB_SetDoubleTagStorage ( mbid, tagname, arrsize, ent_type, data )
    if ( ierr /= 0 ) then
       call mpas_log_write('fail to set moab lon tag for MALI', MPAS_LOG_ERR)
    endif

    n = 0
    block_ptr => domain % blocklist
    do while(associated(block_ptr))
      call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool)
      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)
      call mpas_pool_get_array(meshPool, 'latCell', latCell)
      do i = 1, nCellsSolve
        n = n + 1
        data(n) = latCell(i) * r2d
      end do
      block_ptr => block_ptr % next
    end do
    tagname = 'lat'//C_NULL_CHAR
    ierr = iMOAB_SetDoubleTagStorage ( mbid, tagname, arrsize, ent_type, data )
    if ( ierr /= 0 ) then
       call mpas_log_write('fail to set moab lat tag for MALI', MPAS_LOG_ERR)
    endif

    n = 0
    block_ptr => domain % blocklist
    do while(associated(block_ptr))
      call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool)
      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)
      call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
      ! Note: only supporting planar meshes, same as glc_domain_mct
      do i = 1, nCellsSolve
        n = n + 1
        ! Convert m^2 to rad^2 with the same radius the coupler uses to convert back
        data(n) = areaCell(i) / SHR_CONST_REARTH**2
      end do
      block_ptr => block_ptr % next
    end do
    tagname = 'area'//C_NULL_CHAR
    ierr = iMOAB_SetDoubleTagStorage ( mbid, tagname, arrsize, ent_type, data )
    if ( ierr /= 0 ) then
       call mpas_log_write('fail to set moab area tag for MALI', MPAS_LOG_ERR)
    endif

    ! For now, assume mask and frac are 1 everywhere, same as glc_domain_mct
    data(:) = 1.0_RKIND
    tagname = 'mask'//C_NULL_CHAR
    ierr = iMOAB_SetDoubleTagStorage ( mbid, tagname, arrsize, ent_type, data )
    if ( ierr /= 0 ) then
       call mpas_log_write('fail to set moab mask tag for MALI', MPAS_LOG_ERR)
    endif
    tagname = 'frac'//C_NULL_CHAR
    ierr = iMOAB_SetDoubleTagStorage ( mbid, tagname, arrsize, ent_type, data )
    if ( ierr /= 0 ) then
       call mpas_log_write('fail to set moab frac tag for MALI', MPAS_LOG_ERR)
    endif

    deallocate(data)

!-----------------------------------------------------------------------
  end subroutine glc_domain_moab!}}}
#endif

!=================================================================================


   subroutine glc_import_mct(x2g_g, errorCode)

! !INPUT/OUTPUT PARAMETERS:

    ! raw field data, shaped (nfields, ncells); the mct caller passes the
    ! attribute vector rAttr array, the moab caller passes the transposed tag data
    real (kind=RKIND), dimension(:,:), intent(in) :: x2g_g

! !OUTPUT PARAMETERS:

   integer, intent(out) :: &
      errorCode              ! returned error code

!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

   character (len=StrKIND) ::   &
      label,                 &
      message

   integer ::  &
      i, n, iLev

   type (block_type), pointer :: block

   type (mpas_pool_type), pointer :: meshPool
   type (mpas_pool_type), pointer :: geometryPool
   type (mpas_pool_type), pointer :: thermalPool
   type (mpas_pool_type), pointer :: extrapOceanDataPool

   integer, pointer :: nCellsSolve, nISMIP6OceanLayers

   real (kind=RKIND), dimension(:), pointer :: sfcMassBal,&
                                               floatingBasalMassBal,&
                                               surfaceTemperature,&
                                               basalOceanHeatflx,&
                                               OceanDensity
   real (kind=RKIND), dimension(:,:), pointer :: ismip6shelfMelt_3dThermalForcing
   integer, dimension(:,:), pointer :: orig3dOceanMask
   real (kind=RKIND), dimension(:), pointer :: iceOceanInterfaceTemperature
   real(kind=RKIND), pointer :: config_invalid_value_TF
   real(kind=RKIND), pointer :: config_min_floating_frac, config_invalid_value_ocn_intr_temp
   character(len=StrKIND), pointer :: config_smb_source
   real(kind=RKIND) :: fractionalMaskVal, floatingFraction
   logical, pointer :: ismip6ShelfMeltActive, extrapOceanDataActive
   logical :: importTF, importTFMask

    errorCode = 0

    ! the 3-D thermal forcing and its mask are fields of packages that are
    ! inactive when no option uses them, even if the coupler sends them
    call mpas_pool_get_package(domain % packages, 'ismip6ShelfMeltActive', ismip6ShelfMeltActive)
    call mpas_pool_get_package(domain % packages, 'extrapOceanDataActive', extrapOceanDataActive)

    call mpas_pool_get_config(domain % configs, 'config_invalid_value_TF', config_invalid_value_TF)
    call mpas_pool_get_config(domain % configs, 'config_smb_source', config_smb_source)
    call mpas_pool_get_config(domain % configs, 'config_min_floating_frac', config_min_floating_frac)
    call mpas_pool_get_config(domain % configs, 'config_invalid_value_ocn_intr_temp', &
                              config_invalid_value_ocn_intr_temp)

    n = 0
    block => domain % blocklist

    do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'geometry', geometryPool)
         call mpas_pool_get_subpool(block % structs, 'thermal', thermalPool)
         call mpas_pool_get_subpool(block % structs, 'extrapOceanData', extrapOceanDataPool)

         ! Get dimensions
         call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)
         call mpas_pool_get_dimension(geometryPool, 'nISMIP6OceanLayers', nISMIP6OceanLayers)

         ! Get variables from pools
         call mpas_pool_get_array(geometryPool, 'sfcMassBal', sfcMassBal)
         call mpas_pool_get_array(geometryPool, 'floatingBasalMassBal',floatingBasalMassBal)
         call mpas_pool_get_array(thermalPool, 'surfaceTemperature',surfaceTemperature)
         call mpas_pool_get_array(thermalPool, 'iceOceanInterfaceTemperature', iceOceanInterfaceTemperature)
         call mpas_pool_get_array(geometryPool, 'ismip6shelfMelt_3dThermalForcing', ismip6shelfMelt_3dThermalForcing)
         call mpas_pool_get_array(extrapOceanDataPool, 'orig3dOceanMask', orig3dOceanMask)
!         call mpas_pool_get_array(thermalPool, 'basalOceanHeatflx',basalOceanHeatflx)
         !call mpas_pool_get_array(geometryPool, 'OceanDensity',OceanDensity)

         importTF = (nISMIP6OceanLayers > 0) .and. ismip6ShelfMeltActive
         importTFMask = (nISMIP6OceanLayers > 0) .and. extrapOceanDataActive
         if (importTFMask) orig3dOceanMask(:,:) = 0
         if (importTF) ismip6shelfMelt_3dThermalForcing(:,:) = 0.0_RKIND
         do i = 1, nCellsSolve
            n = n + 1
            if (trim(config_smb_source) == 'coupler') then
               sfcMassBal(i) = x2g_g(index_x2g_Flgl_qice, n)
            elseif (trim(config_smb_source) == 'file') then
               ! do nothing, use data read-in from file
            else
               call mpas_log_write("Unknown value for 'config_smb_source'", MPAS_LOG_ERR)
               errorCode = ior(errorCode, 1)
            endif
            ! net ice-shelf melt from the ocean, already normalized by the floating
            ! fraction; floatingBasalMassBal is positive for accretion
            if (index_x2g_Foxo_ismf > 0) then
               floatingBasalMassBal(i) = -x2g_g(index_x2g_Foxo_ismf, n)
            else
               floatingBasalMassBal(i) = 0.0_RKIND
            endif

            ! ice-ocean interface temperature from the ocean, weighted by the ocean
            ! floating fraction; invalid where too little floating ice contributes
            floatingFraction = 0.0_RKIND
            if ((index_x2g_So_liflfrac > 0) .and. (index_x2g_So_tfrz_isf > 0)) then
               floatingFraction = x2g_g(index_x2g_So_liflfrac, n)
            endif
            if (floatingFraction > config_min_floating_frac) then
               iceOceanInterfaceTemperature(i) = x2g_g(index_x2g_So_tfrz_isf, n) / floatingFraction
            else
               iceOceanInterfaceTemperature(i) = config_invalid_value_ocn_intr_temp
            endif
            if (nISMIP6OceanLayers > 0) then
            if (importTF .or. importTFMask) then
               do iLev = 1, nISMIP6OceanLayers
                  fractionalMaskVal = x2g_g(index_x2g_So_tf3d_mask(iLev), n)
                  if (fractionalMaskVal > 0.5_RKIND) then
                     ! Only use MALI grid cells that have at least 50% overlap with MPAS-Ocean cells
                     ! if valid, mark our integer mask as 1 and scale the TF value by the fractional mask
                     if (importTFMask) orig3dOceanMask(iLev,i) = 1
                     if (importTF) ismip6shelfMelt_3dThermalForcing(iLev, i) = &
                        x2g_g(index_x2g_So_tf3d(iLev), n) / fractionalMaskVal
                  else
                     ! if not using, insert 0 in mask and bad val in TF field
                     if (importTFMask) orig3dOceanMask(iLev,i) = 0
                     if (importTF) ismip6shelfMelt_3dThermalForcing(iLev, i) = config_invalid_value_TF
                  endif
               enddo
            endif
            endif
!            surfaceTemperature(i) = x2g_g(index_x2g_Sl_tsrf, n)
!JW            basalOceanHeatflx(i) = x2g_g(index_x2g_Fogo_qiceh, n)
            !OceanDensity (i) = x2g_g(, n)
         end do

         block => block % next
    end do

  end subroutine glc_import_mct


!=================================================================================


  subroutine glc_export_mct(g2x_g, errorCode)

   use li_mask
   use shr_const_mod, only: SHR_CONST_G

   !-------------------------------------------------------------------

   ! raw field data, shaped (nfields, ncells); the mct caller passes the
   ! attribute vector rAttr array, the moab caller passes an array that is
   ! transposed afterwards and set into the moab tags
   real (kind=RKIND), dimension(:,:), intent(inout) :: g2x_g
   integer, intent(out) :: errorCode

   !-------------------------------------------------------------------
   integer ::  &
      i,n

   type (block_type), pointer :: block

   real (kind=RKIND), pointer :: config_sea_level
   real (kind=RKIND), pointer :: config_ice_density
   character(len=StrKIND), pointer :: config_basal_mass_bal_float
   character(len=StrKIND), pointer :: config_thermal_solver

   type (mpas_pool_type), pointer :: meshPool
   type (mpas_pool_type), pointer :: geometryPool
   type (mpas_pool_type), pointer :: thermalPool
   type (mpas_pool_type), pointer :: timeAveragingPool

   integer, pointer :: nCellsSolve, nVertLevels

   real (kind=RKIND), dimension(:), pointer :: upperSurface
   real (kind=RKIND), dimension(:), pointer :: thickness
   real (kind=RKIND), dimension(:), pointer :: avgBareIceAblationApplied
   real (kind=RKIND), dimension(:), pointer :: avgCalvingFlux
   real (kind=RKIND), dimension(:), pointer :: avgFaceMeltFlux
   real (kind=RKIND), dimension(:), pointer :: avgFloatingBMBFlux
   real (kind=RKIND), dimension(:), pointer :: bedTopography
   real (kind=RKIND), dimension(:), pointer :: basalConductiveFlux
   integer, dimension(:), pointer :: cellMask
   real (kind=RKIND) :: belowSeaLevelMask
   !-------------------------------------------------------------------

    errorCode = 0

    n = 0
    block => domain % blocklist

    call mpas_pool_get_config(domain % configs, 'config_sea_level', config_sea_level)
    call mpas_pool_get_config(domain % configs, 'config_basal_mass_bal_float', config_basal_mass_bal_float)
    call mpas_pool_get_config(domain % configs, 'config_ice_density', config_ice_density)
    call mpas_pool_get_config(domain % configs, 'config_thermal_solver', config_thermal_solver)

    do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)
         call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)

         ! Get variables from pools
         call mpas_pool_get_subpool(block % structs, 'geometry', geometryPool)
         call mpas_pool_get_subpool(block % structs, 'thermal', thermalPool)
         call mpas_pool_get_subpool(block % structs, 'timeAveraging', timeAveragingPool)

         call mpas_pool_get_array(geometryPool, 'upperSurface', upperSurface)
         call mpas_pool_get_array(geometryPool, 'thickness', Thickness, timeLevel = 1)

         call mpas_pool_get_array(timeAveragingPool, 'avgBareIceAblationApplied', avgBareIceAblationApplied)
         call mpas_pool_get_array(timeAveragingPool, 'avgCalvingFlux', avgCalvingFlux)
         call mpas_pool_get_array(timeAveragingPool, 'avgFaceMeltFlux', avgFaceMeltFlux)
         call mpas_pool_get_array(timeAveragingPool, 'avgFloatingBMBFlux', avgFloatingBMBFlux)

         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
         call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopography)
         call mpas_pool_get_array(thermalPool, 'basalConductiveFlux', basalConductiveFlux)

         do i = 1, nCellsSolve
            n = n + 1

            ! Fogg_rofl
            g2x_g(index_g2x_Fogg_rofl,n) = avgBareIceAblationApplied(i) 
            ! Figg_rofi
            g2x_g(index_g2x_Figg_rofi,n) = 0.0 ! placeholder
            ! Fogg_rofi
            g2x_g(index_g2x_Fogg_rofi,n) = avgCalvingFlux(i) 
            g2x_g(index_g2x_Fogg_rofi,n) = g2x_g(index_g2x_Fogg_rofi,n) + avgFaceMeltFlux(i)
            if (trim(config_basal_mass_bal_float) == 'ismip6') then
               ! if MALI is calculating ISMF, add that to rofi
               ! In some configurations, ISMF will be calculated in coupler or MPAS-Ocean
               ! Note avgFloatingBMBFlux is + for mass gain to ice sheet, so sign should be flipped for rofi
               g2x_g(index_g2x_Fogg_rofi,n) = g2x_g(index_g2x_Fogg_rofi,n) - avgFloatingBMBFlux(i)
            endif

            g2x_g(index_g2x_Sg_topo, n) = max(0.0, upperSurface(i)) !updated to avoid warning for values below sea level

            !!!Mask configurations
            g2x_g(index_g2x_Sg_ice_covered, n) = li_mask_is_ice_int(cellMask(i))
            ! Sg_icemask should be 1 in locations where GLC will use a SMB value
            ! This is cells with ice or bare land (no ocean cells)
            ! This can easily be checked by any cells where upperSurface is
            ! above sea level!
            if (upperSurface(i) > config_sea_level) then
               g2x_g(index_g2x_Sg_icemask, n) = 1
            else
               g2x_g(index_g2x_Sg_icemask, n) = 0
            endif

            ! icemask_coupled_fluxes for now should be the same as icemask
            ! If we add in the ability to prevent the ice sheet from evolving
            ! (i.e., to ignore these fluxes) then this should be set to 0 everywhere.
            g2x_g(index_g2x_Sg_icemask_coupled_fluxes, n) = g2x_g(index_g2x_Sg_icemask, n)

            ! Fields for ice-shelf coupling with the ocean.  They are masked by
            ! where the bed is below sea level (where ocean can be present) so the
            ! ocean can renormalize them by the remapped mask.  With
            ! glc2ocn_shelf_mask = 'ungrounded', grounded ice is excluded from the
            ! mask, so the ocean sees only floating ice in partially grounded cells.
            ! Floating ice is always in the mask, so the floating mask (and the
            ! ice-shelf fluxes normalized by it) is the same either way.
            if (bedTopography(i) <= config_sea_level) then
               belowSeaLevelMask = 1.0_RKIND
            else
               belowSeaLevelMask = 0.0_RKIND
            endif
            if (shelfMaskUngrounded .and. li_mask_is_grounded_ice(cellMask(i))) then
               belowSeaLevelMask = 0.0_RKIND
            endif
            g2x_g(index_g2x_Sg_below_sea_level_mask, n) = belowSeaLevelMask
            g2x_g(index_g2x_Sg_lithop, n) = belowSeaLevelMask * thickness(i) * config_ice_density * SHR_CONST_G
            g2x_g(index_g2x_Sg_icemask_floating, n) = belowSeaLevelMask * li_mask_is_floating_ice_int(cellMask(i))
            g2x_g(index_g2x_Sg_icemask_grounded, n) = belowSeaLevelMask * li_mask_is_grounded_ice_int(cellMask(i))

            ! conductive heat flux at the base of floating ice (positive down, into
            ! the ocean); zero if the thermal solver is not computing it and for ice
            ! too thin to be dynamically active, where the temperature gradient over
            ! the bottom half-layer is too poorly resolved to be meaningful
            if ((trim(config_thermal_solver) /= 'none') .and. li_mask_is_floating_ice(cellMask(i)) &
                .and. li_mask_is_dynamic_ice(cellMask(i))) then
               g2x_g(index_g2x_Fogg_hcond, n) = basalConductiveFlux(i)
            else
               g2x_g(index_g2x_Fogg_hcond, n) = 0.0_RKIND
            endif

         end do

         block => block % next
    end do

  end subroutine glc_export_mct


!=================================================================================


  subroutine check_clocks_sync(MPASclock, Eclock, err)
    type (MPAS_Clock_type), intent(in) :: MPASclock
    type(ESMF_Clock), intent(in)       :: EClock
    integer, intent(out)               :: err
    ! local variables
    type (MPAS_Time_Type) :: currTime
    integer :: iyear, imonth, iday, ihour, iminute, isecond
    integer :: ymd, tod
    integer :: curr_ymd, curr_tod
    integer :: err_tmp

    err = 0

    ! Check if clocks are in sync
    currTime = mpas_get_clock_time(MPASclock, MPAS_NOW, err_tmp)
    err = ior(err,err_tmp)
    call mpas_get_time(curr_time=currTime, YYYY=iyear, MM=imonth, DD=iday, H=ihour, M=iminute, S=isecond, ierr=err_tmp)
    err = ior(err,err_tmp)
    ymd = iyear * 10000 + imonth * 100 + iday
    tod = ihour * 3600 + iminute * 60 + isecond

    call seq_timemgr_EClockGetData(EClock, curr_ymd=curr_ymd, curr_tod=curr_tod)

    if (.not. seq_timemgr_EClockDateInSync( EClock, ymd, tod)) then
       call mpas_log_write('MPAS ymd=$i  MPAS tod=$i', MPAS_LOG_ERR, intArgs=(/ymd, tod/))
       call mpas_log_write('sync ymd=$i  sync tod=$i', MPAS_LOG_ERR, intArgs=(/curr_ymd, curr_tod/))
       call mpas_log_write('Internal mpas clock not in sync with sync clock', MPAS_LOG_ERR)
       call mpas_log_write("Internal MPAS clock not in sync with E3SM sync clock. Aborting...", MPAS_LOG_CRIT)
    end if

   end subroutine check_clocks_sync

   subroutine convert_seconds_to_timestamp(seconds, timeStamp)!{{{
      integer, intent(in) :: seconds
      character (len=StrKIND), intent(out) :: timeStamp
      real (kind=RKIND) :: secondsPerHour, secondsPerMinute, remaining
      integer :: minutes, hours, secondsLeft
   
      secondsPerHour = 3600
      secondsPerMinute = 60
   
      if(seconds < 0 .or. seconds > 86400) then
        secondsLeft = 00
        minutes = 00
        hours = 00
      else
        hours = int(seconds/secondsPerHour)
        remaining = seconds - real(hours) * secondsPerHour
   
        minutes = int(remaining/secondsPerMinute)
        remaining = remaining - real(minutes) * secondsPerMinute
   
        secondsLeft = int(remaining)
      end if
   
      write(timeStamp,"(a,i2.2,a,i2.2,a,i2.2)") "00_",hours,":",minutes,":",secondsLeft
      timeStamp = trim(timeStamp)
   
   end subroutine convert_seconds_to_timestamp!}}}

   subroutine add_stream_attributes(stream_manager, domain)!{{{

      use mpas_stream_manager, only : MPAS_stream_mgr_add_att

      implicit none

      type (MPAS_streamManager_type), intent(inout) :: stream_manager
      type (domain_type), intent(inout) :: domain

      type (MPAS_Pool_iterator_type) :: itr
      integer, pointer :: intAtt
      logical, pointer :: logAtt
      character (len=StrKIND), pointer :: charAtt
      real (kind=RKIND), pointer :: realAtt
      character (len=StrKIND) :: histAtt
      character (len=StrKIND) :: caseid, model_version, hostname, username, &
                                 timeString
      character (len=8) :: curdate, curtime

      integer :: local_ierr

      if (domain % dminfo % nProcs < 10) then
          write(histAtt, '(A,I1,A,A,A)') 'mpirun -n ', domain % dminfo % nProcs, ' ./', trim(domain % core % coreName), '_model'
      else if (domain % dminfo % nProcs < 100) then
          write(histAtt, '(A,I2,A,A,A)') 'mpirun -n ', domain % dminfo % nProcs, ' ./', trim(domain % core % coreName), '_model'
      else if (domain % dminfo % nProcs < 1000) then
          write(histAtt, '(A,I3,A,A,A)') 'mpirun -n ', domain % dminfo % nProcs, ' ./', trim(domain % core % coreName), '_model'
      else if (domain % dminfo % nProcs < 10000) then
          write(histAtt, '(A,I4,A,A,A)') 'mpirun -n ', domain % dminfo % nProcs, ' ./', trim(domain % core % coreName), '_model'
      else if (domain % dminfo % nProcs < 100000) then
          write(histAtt, '(A,I5,A,A,A)') 'mpirun -n ', domain % dminfo % nProcs, ' ./', trim(domain % core % coreName), '_model'
      else
          write(histAtt, '(A,I6,A,A,A)') 'mpirun -n ', domain % dminfo % nProcs, ' ./', trim(domain % core % coreName), '_model'
      end if

      call seq_infodata_GetData(infodata,case_name=caseid, &
                                 model_version=model_version, &
                                 username=username, &
                                 hostname=hostname)

       !Add E3SM run specific variables to MPAS output files
       call MPAS_stream_mgr_add_att(domain % streamManager, 'title', 'MPAS-Albany-Landice output file information')
       call MPAS_stream_mgr_add_att(domain % streamManager, 'source', 'E3SM MPAS-Albany-Landice Model')
       call MPAS_stream_mgr_add_att(domain % streamManager, 'source_id', trim(model_version))
       call MPAS_stream_mgr_add_att(domain % streamManager, 'product', 'model-output')
       call MPAS_stream_mgr_add_att(domain % streamManager, 'realm', 'landIce')
       call MPAS_stream_mgr_add_att(domain % streamManager, 'case', trim(caseid))
       call MPAS_stream_mgr_add_att(domain % streamManager, 'username', trim(username))
       call MPAS_stream_mgr_add_att(domain % streamManager, 'hostname', trim(hostname))
       call MPAS_stream_mgr_add_att(domain % streamManager, 'git_version', trim(model_version))
       call datetime(curdate, curtime)
       timeString = 'created on ' // curdate // ' ' // curtime
       call MPAS_stream_mgr_add_att(domain % streamManager, 'history', trim(timeString))
       call MPAS_stream_mgr_add_att(domain % streamManager, 'Conventions', 'CF-1.7')
       call MPAS_stream_mgr_add_att(domain % streamManager, 'institution_id', 'E3SM-Project')
       call MPAS_stream_mgr_add_att(domain % streamManager, 'institution', &
           'LLNL (Lawrence Livermore National Laboratory); &
           &ANL (Argonne National Laboratory); &
           &BNL (Brookhaven National Laboratory); &
           &LANL (Los Alamos National Laboratory); &
           &LBNL (Lawrence Berkeley National Laboratory); &
           &ORNL (Oak Ridge National Laboratory); &
           &PNNL (Pacific Northwest National Laboratory); &
           &SNL (Sandia National Laboratories). &
           &Mailing address: LLNL Climate Program, c/o Peter M. Caldwell, &
           &Principal Investigator, L-103, 7000 East Avenue, Livermore, CA 94550, USA')
       call MPAS_stream_mgr_add_att(domain % streamManager, 'contact', &
           'e3sm-data-support@llnl.gov')
       call MPAS_stream_mgr_add_att(domain % streamManager, 'license', &
           'http://spdx.org/licenses/CC-BY-4.0 (CC-BY-4.0)')


      call MPAS_stream_mgr_add_att(stream_manager, 'on_a_sphere', domain % on_a_sphere)
      call MPAS_stream_mgr_add_att(stream_manager, 'sphere_radius', domain % sphere_radius)
      call MPAS_stream_mgr_add_att(stream_manager, 'model_name', domain % core % modelName)
      call MPAS_stream_mgr_add_att(stream_manager, 'core_name', domain % core % coreName)
      ! DWJ 10/01/2014: Eventually add the real history attribute, for now (due to length restrictions)
      ! add a shortened version.
      call MPAS_stream_mgr_add_att(stream_manager, 'parent_id', domain % parent_id)
      call MPAS_stream_mgr_add_att(stream_manager, 'mesh_spec', domain % mesh_spec)

      call mpas_pool_begin_iteration(domain % configs)

      do while (mpas_pool_get_next_member(domain % configs, itr))

         if ( itr % memberType == MPAS_POOL_CONFIG) then

            if ( itr % dataType == MPAS_POOL_REAL ) then
               call mpas_pool_get_config(domain % configs, itr % memberName, realAtt)
               call MPAS_stream_mgr_add_att(stream_manager, itr % memberName, realAtt, ierr=local_ierr)
            else if ( itr % dataType == MPAS_POOL_INTEGER ) then
               call mpas_pool_get_config(domain % configs, itr % memberName, intAtt)
               call MPAS_stream_mgr_add_att(stream_manager, itr % memberName, intAtt, ierr=local_ierr)
            else if ( itr % dataType == MPAS_POOL_CHARACTER ) then
               call mpas_pool_get_config(domain % configs, itr % memberName, charAtt)
               call MPAS_stream_mgr_add_att(stream_manager, itr % memberName, charAtt, ierr=local_ierr)
            else if ( itr % dataType == MPAS_POOL_LOGICAL ) then
               call mpas_pool_get_config(domain % configs, itr % memberName, logAtt)
               if (logAtt) then
                  call MPAS_stream_mgr_add_att(stream_manager, itr % memberName, 'YES', ierr=local_ierr)
               else
                  call MPAS_stream_mgr_add_att(stream_manager, itr % memberName, 'NO', ierr=local_ierr)
               end if
            end if

          end if
      end do

   end subroutine add_stream_attributes!}}}

   subroutine datetime(cdate, ctime)!{{{

       implicit none

       character, intent(out) :: cdate*8, ctime*8

       integer, dimension(8) :: values
       character :: date*8, time*10, zone*5

       call date_and_time (date, time, zone, values)
       cdate(1:2) = date(5:6)
       cdate(3:3) = '/'
       cdate(4:5) = date(7:8)
       cdate(6:6) = '/'
       cdate(7:8) = date(3:4)
       ctime(1:2) = time(1:2)
       ctime(3:3) = ':'
       ctime(4:5) = time(3:4)
       ctime(6:6) = ':'
       ctime(7:8) = time(5:6)

    end subroutine datetime!}}}

   !-----------------------------------------------------------------------
   !  routine update_masks_and_geometry
   !
   !> \brief   Recompute masks and surfaces from the current thickness
   !> \details
   !>  Called after data mode reads a new thickness record, so that the masks
   !>  and surfaces written to history files and exported to the coupler
   !>  agree with the new thickness.
   !-----------------------------------------------------------------------
   subroutine update_masks_and_geometry(err)!{{{

      use li_mask, only: li_calculate_mask
      use li_advection, only: li_update_geometry

      integer, intent(out) :: err

      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: meshPool, velocityPool, geometryPool
      integer :: err_tmp

      err = 0

      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'velocity', velocityPool)
         call mpas_pool_get_subpool(block % structs, 'geometry', geometryPool)

         call li_calculate_mask(meshPool, velocityPool, geometryPool, err_tmp)
         err = ior(err, err_tmp)

         block => block % next
      end do

      call mpas_dmpar_field_halo_exch(domain, 'cellMask')
      call mpas_dmpar_field_halo_exch(domain, 'edgeMask')
      call mpas_dmpar_field_halo_exch(domain, 'vertexMask')

      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'geometry', geometryPool)

         call li_update_geometry(geometryPool)

         block => block % next
      end do

   end subroutine update_masks_and_geometry!}}}

    subroutine init_ocean_z_levels(domain, err)
       use glc_zocnclass_mod

       implicit none
       type (domain_type), pointer, intent(inout) :: domain
       integer, intent(out) :: err

       ! local vars
       type (block_type), pointer :: block_ptr
       type (mpas_pool_type), pointer :: geometryPool
       integer, pointer :: nISMIP6OceanLayers
       real (kind=RKIND), dimension(:), pointer :: ismip6shelfMelt_zOcean
       real (kind=RKIND), dimension(:,:), pointer :: ismip6shelfMelt_zBndsOcean
       logical, pointer :: ismip6ShelfMeltActive
       integer :: cpl_num_zocn, iLev

       err = 0

       cpl_num_zocn = glc_get_num_zocn_classes()

       block_ptr => domain % blocklist
       call mpas_pool_get_subpool(block_ptr % structs, 'geometry', geometryPool)
       call mpas_pool_get_dimension(geometryPool, 'nISMIP6OceanLayers', nISMIP6OceanLayers)

       ! check that the num z-levels in the coupler matches what MALI was told to use
       if (nISMIP6OceanLayers /= cpl_num_zocn) then
          call mpas_log_write("nISMIP6OceanLayers=$i does not match glc_get_num_zocn_classes=$i", &
                              MPAS_LOG_ERR, intArgs=(/nISMIP6OceanLayers, cpl_num_zocn/))
          err = ior(err, 1)
          return
       endif
       call seq_infodata_PutData(infodata, glc_nzoc=cpl_num_zocn)

       ! the z-levels are stored in fields of the ismip6ShelfMelt package, which is
       ! inactive when no option uses 3-D ocean thermal forcing
       call mpas_pool_get_package(domain % packages, 'ismip6ShelfMeltActive', ismip6ShelfMeltActive)
       if ((nISMIP6OceanLayers > 0) .and. (.not. ismip6ShelfMeltActive)) then
          call mpas_log_write("Not storing the coupler's $i ocean z-levels: no option uses " // &
                              "3-D ocean thermal forcing", intArgs=(/nISMIP6OceanLayers/))
          return
       endif

       block_ptr => domain % blocklist
       do while(associated(block_ptr))
          call mpas_pool_get_subpool(block_ptr % structs, 'geometry', geometryPool)
          if (nISMIP6OceanLayers > 0) then
             call mpas_pool_get_array(geometryPool, 'ismip6shelfMelt_zOcean', ismip6shelfMelt_zOcean)
             call mpas_pool_get_array(geometryPool, 'ismip6shelfMelt_zBndsOcean', ismip6shelfMelt_zBndsOcean)


             ismip6shelfMelt_zOcean = glc_get_zlevels()
             ismip6shelfMelt_zBndsOcean = glc_get_zocnclass_bounds()

             call mpas_log_write("Using $i levels for ismip6shelfMelt_zOcean", intArgs=(/nISMIP6OceanLayers/))
             do iLev = 1, nISMIP6OceanLayers
                call mpas_log_write("-- z-level $i: upper=$r, mid=$r, lower=$r", intArgs=(/iLev/), &
                     realArgs=(/ismip6shelfMelt_zBndsOcean(1,iLev), &
                                ismip6shelfMelt_zOcean(iLev), &
                                ismip6shelfMelt_zBndsOcean(2,iLev)/))
             enddo
          endif

          block_ptr => block_ptr % next
       end do
    end subroutine init_ocean_z_levels


end module glc_comp_mct

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
