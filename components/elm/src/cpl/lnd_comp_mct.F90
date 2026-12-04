module lnd_comp_mct

  !---------------------------------------------------------------------------
  ! !DESCRIPTION:
  !  Interface of the active land model component of CESM the ELM (E3SM Land Model)
  !  with the main E3SM driver. This is a thin interface taking E3SM driver information
  !  in MCT (Model Coupling Toolkit) format and converting it to use by ELM.
  !
  ! !uses:
  use shr_kind_mod     , only : r8 => shr_kind_r8, cxx => SHR_KIND_CXX
  use shr_sys_mod      , only : shr_sys_flush
  use mct_mod          , only : mct_avect, mct_gsmap
  use decompmod        , only : bounds_type, ldecomp
  use lnd_import_export
  use shr_bounds_mod   , only : shr_bounds_type
  use iso_c_binding
  use esmf, only: ESMF_clock

#ifdef HAVE_MOAB
  use seq_comm_mct,       only: mlnid! id of moab land app
  use seq_comm_mct,       only: num_moab_exports
  use iMOAB,              only: iMOAB_GetDoubleTagStorage, iMOAB_SetDoubleTagStorage
#endif
  !
  ! !public member functions:
  implicit none
  save
  private                     ! by default make data private
  !
  ! !public member functions:
  public :: lnd_init_mct      ! elm initialization
  public :: lnd_run_mct       ! elm run phase
  public :: lnd_final_mct     ! elm finalization/cleanup
  !
  ! !private member functions:
  private :: lnd_setgsmap_mct ! set the land model mct gs map
  private :: lnd_domain_mct   ! set the land model domain information
  private :: lnd_bounds_init   ! set up the bounds checks on coupler fields
  private :: lnd_bounds_check  ! bounds-check an import or export array
  private :: lnd_bounds_report ! write the bounds-check statistics

#ifdef HAVE_MOAB
  private :: init_moab_land   ! create moab mesh (cloud of points)
  integer :: mlndghostid     ! id of the moab land app with ghost cell regions
  integer , private :: mblsize, totalmbls
  real (r8) , allocatable, private :: l2x_lm(:,:)   ! (nsend, lsz) - lnd_export output for MOAB
  real (r8) , allocatable, private :: l2x_lm_t(:,:) ! (lsz, nsend) - transpose of l2x_lm for MOAB

  integer :: nrecv, totalmblsimp
  real (r8) , allocatable, private :: x2l_lm(:,:)   ! (lsz, nrecv) - tags from MOAB
  real (r8) , allocatable, private :: x2l_lm_t(:,:) ! (nrecv, lsz) - transpose of x2l_lm

  integer  :: mpicom_lnd_moab ! used for iMOAB_RegisterApplication in init_moab_land

#endif

  type(shr_bounds_type), private :: bnd_x2l  ! bounds-check statistics on the import array
  type(shr_bounds_type), private :: bnd_l2x  ! bounds-check statistics on the export array
  !---------------------------------------------------------------------------

contains

  !====================================================================================

  subroutine lnd_init_mct( EClock, cdata_l, x2l_l, l2x_l, NLFilename )
    !
    ! !DESCRIPTION:
    ! Initialize land surface model and obtain relevant atmospheric model arrays
    ! back from (i.e. albedos, surface temperature and snow cover over land).
    !
    ! !USES:
    use abortutils       , only : endrun
    use shr_log_mod      , only : errMsg => shr_log_errMsg
    use shr_kind_mod     , only : SHR_KIND_CL
    use elm_time_manager , only : get_nstep, get_step_size, set_timemgr_init, set_nextsw_cday
    use elm_initializeMod, only : initialize1, initialize2, initialize3
    use elm_instMod      , only : lnd2atm_vars, lnd2glc_vars, lnd2iac_vars
    use elm_instance     , only : elm_instance_init
    use elm_varctl       , only : finidat,single_column, elm_varctl_set, iulog, noland, fatmlndfrc, &
                                  scm_multcols, scm_nx, scm_ny
    use elm_varctl       , only : inst_index, inst_suffix, inst_name, precip_downscaling_method
    use elm_varorb       , only : eccen, obliqr, lambm0, mvelpp
    use controlMod       , only : control_setNL
    use decompMod        , only : get_proc_bounds
    use domainMod        , only : ldomain
    use shr_file_mod     , only : shr_file_setLogUnit, shr_file_setLogLevel
    use shr_file_mod     , only : shr_file_getLogUnit, shr_file_getLogLevel
    use shr_file_mod     , only : shr_file_getUnit, shr_file_setIO, shr_file_freeunit
    use shr_taskmap_mod  , only : shr_taskmap_write
    use seq_cdata_mod    , only : seq_cdata, seq_cdata_setptrs
    use seq_comm_mct     , only : info_taskmap_comp
    use seq_timemgr_mod  , only : seq_timemgr_EClockGetData
    use seq_infodata_mod , only : seq_infodata_type, seq_infodata_GetData, seq_infodata_PutData, &
                                  seq_infodata_start_type_start, seq_infodata_start_type_cont,   &
                                  seq_infodata_start_type_brnch
    use seq_comm_mct     , only : seq_comm_suffix, seq_comm_inst, seq_comm_name
    use seq_flds_mod     , only : seq_flds_x2l_fields, seq_flds_l2x_fields
    use seq_flds_mod     , only : lnd_rof_two_way, ocn_lnd_one_way
    use spmdMod          , only : masterproc, npes, spmd_init
    use elm_varctl       , only : nsrStartup, nsrContinue, nsrBranch
    use elm_varctl       , only:  elm_varctl_set_iac_flag
    use elm_varctl       , only : use_lnd_rof_two_way, use_ocn_lnd_one_way
    use elm_cpl_indices  , only : elm_cpl_indices_set
    use ImportExportStatsMod, only : ImportExportStats_Init
    use perf_mod         , only : t_startf, t_stopf
    use mct_mod
    use ESMF
#ifdef MOABDEBUG
    use iMOAB        , only: iMOAB_WriteMesh
#endif

    !
    ! !ARGUMENTS:
    type(ESMF_Clock),           intent(inout) :: EClock           ! Input synchronization clock
    type(seq_cdata),            intent(inout) :: cdata_l          ! Input land-model driver data
    type(mct_aVect),            intent(inout) :: x2l_l, l2x_l     ! land model import and export states
    character(len=*), optional, intent(in)    :: NLFilename       ! Namelist filename to read
    !
    ! !LOCAL VARIABLES:
    integer                          :: LNDID        ! Land identifyer
    integer                          :: mpicom_lnd   ! MPI communicator
    type(mct_gsMap),         pointer :: GSMap_lnd    ! Land model MCT GS map
    type(mct_gGrid),         pointer :: dom_l        ! Land model domain
    type(seq_infodata_type), pointer :: infodata     ! CESM driver level info data
    integer  :: lsz                                  ! size of attribute vector
    integer  :: g,i,j                                ! indices
    integer  :: dtime_sync                           ! coupling time-step from the input synchronization clock
    integer  :: dtime_elm                            ! elm time-step
    logical  :: iac_flag                             ! Flag if IAC is present
    logical  :: exists                               ! true if file exists
    logical  :: verbose_taskmap_output               ! true then use verbose task-to-node mapping format
    logical  :: atm_aero                             ! Flag if aerosol data sent from atm model
    logical  :: atm_present                          ! Flag if atmosphere model present
    real(r8) :: scmlat                               ! single-column latitude
    real(r8) :: scmlon                               ! single-column longitude
    real(r8) :: nextsw_cday                          ! calday from clock of next radiation computation
    character(len=SHR_KIND_CL) :: caseid             ! case identifier name
    character(len=SHR_KIND_CL) :: ctitle             ! case description title
    character(len=SHR_KIND_CL) :: starttype          ! start-type (startup, continue, branch, hybrid)
    character(len=SHR_KIND_CL) :: calendar           ! calendar type name
    character(len=SHR_KIND_CL) :: hostname           ! hostname of machine running on
    character(len=SHR_KIND_CL) :: version            ! Model version
    character(len=SHR_KIND_CL) :: username           ! user running the model
    character(len=8)           :: c_inst_index       ! instance number
    character(len=8)           :: c_npes             ! number of pes
    integer :: nsrest                                ! elm restart type
    integer :: ref_ymd                               ! reference date (YYYYMMDD)
    integer :: ref_tod                               ! reference time of day (sec)
    integer :: start_ymd                             ! start date (YYYYMMDD)
    integer :: start_tod                             ! start time of day (sec)
    integer :: stop_ymd                              ! stop date (YYYYMMDD)
    integer :: stop_tod                              ! stop time of day (sec)
    logical :: brnch_retain_casename                 ! flag if should retain the case name on a branch start type
    integer :: lbnum                                 ! input to memory diagnostic
    integer :: shrlogunit,shrloglev                  ! old values for log unit and log level
    integer :: nstep
    type(bounds_type) :: bounds                      ! bounds
    character(len=32), parameter :: sub = 'lnd_init_mct'
    character(len=*),  parameter :: format = "('("//trim(sub)//") :',A)"

#ifdef HAVE_MOAB
    character*100 outfile, wopts
    integer :: ierr, nsend, n, ent_type
    character(cxx) :: tagname
#endif
    !-----------------------------------------------------------------------

    ! Set cdata data

    call seq_cdata_setptrs(cdata_l, ID=LNDID, mpicom=mpicom_lnd, &
         gsMap=GSMap_lnd, dom=dom_l, infodata=infodata)

    ! Set and save LNDID for easy access by other modules

    call elm_instance_init( LNDID )

    ! Determine attriute vector indices
#ifdef HAVE_MOAB
    mpicom_lnd_moab = mpicom_lnd ! store for iMOAB_RegisterApplication in init_moab_land
#endif

    ! Determine if iac is active, and set flag
    call seq_infodata_GetData(infodata, iac_present=iac_flag)
    call elm_varctl_set_iac_flag(iac_flag)

    call elm_cpl_indices_set()

    ! Initialize elm MPI communicator

    call spmd_init( mpicom_lnd, LNDID )

#if (defined _MEMTRACE)
    if(masterproc) then
       lbnum=1
       call memmon_dump_fort('memmon.out','lnd_init_mct:start::',lbnum)
    endif
#endif

    inst_name   = seq_comm_name(LNDID)
    inst_index  = seq_comm_inst(LNDID)
    inst_suffix = seq_comm_suffix(LNDID)

    ! Initialize io log unit

    call shr_file_getLogUnit (shrlogunit)
    if (masterproc) then
       inquire(file='lnd_modelio.nml'//trim(inst_suffix),exist=exists)
       if (exists) then
          iulog = shr_file_getUnit()
          call shr_file_setIO('lnd_modelio.nml'//trim(inst_suffix),iulog)
       end if
       write(iulog,format) "ELM land model initialization"
    else
       iulog = shrlogunit
    end if

    call shr_file_getLogLevel(shrloglev)
    call shr_file_setLogUnit (iulog)

    ! Identify SMP nodes and process/SMP mapping for this instance
    ! (Assume that processor names are SMP node names on SMP clusters.)
    write(c_inst_index,'(i8)') inst_index

    if (info_taskmap_comp > 0) then

       if (info_taskmap_comp == 1) then
          verbose_taskmap_output = .false.
       else
          verbose_taskmap_output = .true.
       endif

       write(c_npes,'(i8)') npes

       if (masterproc) then
          write(iulog,'(/,3A)') &
             trim(adjustl(c_npes)), &
             ' pes participating in computation of ELM instance #', &
             trim(adjustl(c_inst_index))
          call shr_sys_flush(iulog)
       endif

       call t_startf("shr_taskmap_write")
       call shr_taskmap_write(iulog, mpicom_lnd,                    &
                              'LND #'//trim(adjustl(c_inst_index)), &
                              verbose=verbose_taskmap_output        )
       call t_stopf("shr_taskmap_write")

    endif

    ! Use infodata to set orbital values

    call seq_infodata_GetData( infodata, orb_eccen=eccen, orb_mvelpp=mvelpp, &
         orb_lambm0=lambm0, orb_obliqr=obliqr )

    ! Consistency check on namelist filename

    call control_setNL("lnd_in"//trim(inst_suffix))

    ! Initialize elm
    ! initialize1 reads namelist, grid and surface data (need this to initialize gsmap)
    ! initialize2 performs rest of initialization

    call seq_timemgr_EClockGetData(EClock,                               &
                                   start_ymd=start_ymd,                  &
                                   start_tod=start_tod, ref_ymd=ref_ymd, &
                                   ref_tod=ref_tod, stop_ymd=stop_ymd,   &
                                   stop_tod=stop_tod,                    &
                                   calendar=calendar )
    call seq_infodata_GetData(infodata, case_name=caseid,    &
                              case_desc=ctitle, single_column=single_column,    &
                              scm_multcols=scm_multcols,scm_nx=scm_nx,scm_ny=scm_ny,    &
                              scmlat=scmlat, scmlon=scmlon,                     &
                              brnch_retain_casename=brnch_retain_casename,      &
                              start_type=starttype, model_version=version,      &
                              hostname=hostname, username=username )
    call set_timemgr_init( calendar_in=calendar, start_ymd_in=start_ymd, start_tod_in=start_tod, &
                           ref_ymd_in=ref_ymd, ref_tod_in=ref_tod, stop_ymd_in=stop_ymd,         &
                           stop_tod_in=stop_tod)
    if (     trim(starttype) == trim(seq_infodata_start_type_start)) then
       nsrest = nsrStartup
    else if (trim(starttype) == trim(seq_infodata_start_type_cont) ) then
       nsrest = nsrContinue
    else if (trim(starttype) == trim(seq_infodata_start_type_brnch)) then
       nsrest = nsrBranch
    else
       call endrun( sub//' ERROR: unknown starttype' )
    end if

    ! If SCM domain mode, force single_column flag to be false for this
    !  block of code, as special treatment is needed
    if (scm_multcols) single_column = .false.
    call elm_varctl_set(caseid_in=caseid, ctitle_in=ctitle,                      &
                        brnch_retain_casename_in=brnch_retain_casename,          &
                        scm_multcols_in=scm_multcols, scm_nx_in=scm_nx, scm_ny_in=scm_ny,&
                        single_column_in=single_column, scmlat_in=scmlat,        &
                        scmlon_in=scmlon, nsrest_in=nsrest, version_in=version,  &
                        hostname_in=hostname, username_in=username)

    use_lnd_rof_two_way = lnd_rof_two_way

    use_ocn_lnd_one_way = ocn_lnd_one_way
    
    ! Read namelist, grid and surface data

    call initialize1( )

    ! If no land then exit out of initialization

    if ( noland ) then
       call seq_infodata_PutData( infodata, lnd_present   =.false.)
       call seq_infodata_PutData( infodata, lnd_prognostic=.false.)
       return
    end if

    ! Determine if aerosol and dust deposition come from atmosphere component

    call seq_infodata_GetData(infodata, atm_present=atm_present)
    call seq_infodata_GetData(infodata, atm_aero=atm_aero )
    !DMR 6/12/15 - remove this requirement (CPL_BPYASS mode uses SATM)
    if ( .not. atm_aero .and. atm_present )then
       call endrun( sub//' ERROR: atmosphere model MUST send aerosols to ELM' )
    end if

    ! Initialize elm gsMap, elm domain and elm attribute vectors

    call get_proc_bounds( bounds )

    call lnd_SetgsMap_mct( bounds, mpicom_lnd, LNDID, gsMap_lnd )

    lsz = mct_gsMap_lsize(gsMap_lnd, mpicom_lnd)

    call lnd_domain_mct( bounds, lsz, gsMap_lnd, dom_l )

    call lnd_bounds_init( bounds, mpicom_lnd, atm_present )
#ifdef HAVE_MOAB
    if (iac_present) then
      call endrun(msg=sub//'ERROR: EHC not supported with MOAB yet: '//errMsg(__FILE__, __LINE__))
    endif
    ! let us create the point-cloud MOAB mesh that the coupler needs
    call init_moab_land(bounds, LNDID)
    ! now let us create that MOAB app that represents the full ELM mesh
#endif
    call mct_aVect_init(x2l_l, rList=seq_flds_x2l_fields, lsize=lsz)
    call mct_aVect_zero(x2l_l)

    call mct_aVect_init(l2x_l, rList=seq_flds_l2x_fields, lsize=lsz)
    call mct_aVect_zero(l2x_l)

    ! Register every coupler field for import/export statistics. The namelist has been
    ! read by initialize1 above, so do_import_export_stats is known here.
    call ImportExportStats_Init(bounds, x2l_l, l2x_l)

#ifdef HAVE_MOAB
    mblsize = lsz
    nsend = mct_avect_nRattr(l2x_l)
    totalmbls = mblsize * nsend ! size of the double array
    allocate (l2x_lm(nsend, lsz) )  ! field-major to match lnd_export layout

    nrecv = mct_avect_nRattr(x2l_l) ! number of fields retrived from MOAB tags, based on names from seq_flds_x2l_fields
    totalmblsimp = mblsize * nrecv ! size of the double array to fill with data from MOAB
    allocate (x2l_lm(lsz, nrecv) )
    if (masterproc) then
       write(iulog,*) sub, 'mblsize= ',mblsize,' nsend, nrecv for moab:', nsend, nrecv
    end if
#endif
    ! Finish initializing elm

    call initialize2()
    call initialize3()

    ! Check that elm internal dtime aligns with elm coupling interval

    call seq_timemgr_EClockGetData(EClock, dtime=dtime_sync )
    dtime_elm = get_step_size()
    if (masterproc) then
       write(iulog,*)'dtime_sync= ',dtime_sync,&
            ' dtime_elm= ',dtime_elm,' mod = ',mod(dtime_sync,dtime_elm)
    end if
    if (mod(dtime_sync,dtime_elm) /= 0) then
       write(iulog,*)'elm dtime ',dtime_elm,' and Eclock dtime ',&
            dtime_sync,' never align'
       call endrun( sub//' ERROR: time out of sync' )
    end if

    ! Create land export state 
    ! Note that lnd2iac_vars is not set yet for restart
    if (atm_present .or. iac_present) then
#ifdef HAVE_MOAB
      call lnd_export(bounds, lnd2atm_vars, lnd2glc_vars, lnd2iac_vars, l2x_lm)
      l2x_lm_t = transpose(l2x_lm)
      tagname = trim(seq_flds_l2x_fields)//C_NULL_CHAR
      ent_type = 0 ! vertices only
      ierr = iMOAB_SetDoubleTagStorage(mlnid, tagname, totalmbls, ent_type, l2x_lm_t)
      if (ierr > 0) call endrun(sub//' Error: fail to set moab l2x '//trim(seq_flds_l2x_fields))
#else
      call lnd_export(bounds, lnd2atm_vars, lnd2glc_vars, lnd2iac_vars, l2x_l%rattr)
#endif
      ! Not bounds-checked: on a startup run some fields (e.g. Sl_tref) are
      ! still 0 because elm has not run yet
    endif

    ! Fill in infodata settings

    call seq_infodata_PutData(infodata, lnd_prognostic=.true., lndocn_prognostic=use_ocn_lnd_one_way)
    call seq_infodata_PutData(infodata, lnd_nx=ldomain%ni, lnd_ny=ldomain%nj, precip_downscaling_method = precip_downscaling_method)

#ifdef HAVE_MOAB
    call seq_infodata_PutData(infodata, lnd_domain= fatmlndfrc)
#endif

    ! Get infodata info

    call seq_infodata_GetData(infodata, nextsw_cday=nextsw_cday )
    call set_nextsw_cday(nextsw_cday)

    if (.not. atm_present) then
      !Calculate next radiation calendar day (since atm model did not run to set
      !this)
      !DMR:  NOTE this assumes a no-leap calendar and equal input/model timesteps
      nstep = get_nstep()
      nextsw_cday = mod((nstep/(86400._r8/dtime_elm))*1.0_r8,365._r8)+1._r8
      call set_nextsw_cday( nextsw_cday )
    end if

    ! Reset shr logging to original values

    call shr_file_setLogUnit (shrlogunit)
    call shr_file_setLogLevel(shrloglev)

#if (defined _MEMTRACE)
    if(masterproc) then
       write(iulog,*) TRIM(Sub) // ':end::'
       lbnum=1
       call memmon_dump_fort('memmon.out','lnd_int_mct:end::',lbnum)
       call memmon_reset_addr()
    endif
#endif
#ifdef MOABDEBUG
    !     write out the mesh file to disk, in parallel
    outfile = 'wholeLnd.h5m'//C_NULL_CHAR
    wopts   = 'PARALLEL=WRITE_PART'//C_NULL_CHAR
    if (mlnid >= 0) then
       ierr = iMOAB_WriteMesh(mlnid, outfile, wopts)
       if (ierr > 0 )  &
         call endrun('Error: fail to write the land mesh file')
    endif
#endif

  end subroutine lnd_init_mct

  !====================================================================================

  subroutine lnd_run_mct(EClock, cdata_l, x2l_l, l2x_l)
    !
    ! !DESCRIPTION:
    ! Run elm model
    !
    ! !USES:
    use shr_kind_mod    ,  only : r8 => shr_kind_r8
    use elm_instMod     , only : lnd2atm_vars, atm2lnd_vars, lnd2glc_vars, glc2lnd_vars
    use elm_instMod     , only : lnd2iac_vars, iac2lnd_vars, ocn2lnd_vars
    use elm_driver      ,  only : elm_drv
    use elm_time_manager,  only : get_curr_date, get_nstep, get_curr_calday, get_step_size
    use elm_time_manager,  only : advance_timestep, set_nextsw_cday,update_rad_dtime
    use decompMod       ,  only : get_proc_bounds
    use abortutils      ,  only : endrun
    use elm_varctl      ,  only : iulog
    use elm_varorb      ,  only : eccen, obliqr, lambm0, mvelpp
    use shr_file_mod    ,  only : shr_file_setLogUnit, shr_file_setLogLevel
    use shr_file_mod    ,  only : shr_file_getLogUnit, shr_file_getLogLevel
    use seq_cdata_mod   ,  only : seq_cdata, seq_cdata_setptrs
    use seq_timemgr_mod ,  only : seq_timemgr_EClockGetData, seq_timemgr_StopAlarmIsOn
    use seq_timemgr_mod ,  only : seq_timemgr_RestartAlarmIsOn, seq_timemgr_EClockDateInSync
    use seq_infodata_mod,  only : seq_infodata_type, seq_infodata_GetData
    use spmdMod         ,  only : masterproc, mpicom
    use elm_varctl      ,  only : import_export_stats_inst, import_export_stats_daily
    use elm_varctl      ,  only : import_export_stats_month, import_export_stats_ann
    use elm_varctl      ,  only : import_export_stats_ltann, import_export_stats_ltend
    use ImportExportStatsMod, only : ImportExportStats_Print
    use perf_mod        ,  only : t_startf, t_stopf, t_barrierf
    use shr_orb_mod     ,  only : shr_orb_decl
    use mct_mod
    use ESMF
#ifdef HAVE_MOAB
    use seq_flds_mod     , only : seq_flds_x2l_fields, seq_flds_l2x_fields
#endif
    !
    ! !ARGUMENTS:
    type(ESMF_Clock) , intent(inout) :: EClock    ! Input synchronization clock from driver
    type(seq_cdata)  , intent(inout) :: cdata_l   ! Input driver data for land model
    type(mct_aVect)  , intent(inout) :: x2l_l     ! Import state to land model
    type(mct_aVect)  , intent(inout) :: l2x_l     ! Export state from land model
    !
    ! !LOCAL VARIABLES:
    integer      :: ymd_sync             ! Sync date (YYYYMMDD)
    integer      :: yr_sync              ! Sync current year
    integer      :: mon_sync             ! Sync current month
    integer      :: day_sync             ! Sync current day
    integer      :: tod_sync             ! Sync current time of day (sec)
    integer      :: ymd                  ! ELM current date (YYYYMMDD)
    integer      :: yr                   ! ELM current year
    integer      :: mon                  ! ELM current month
    integer      :: day                  ! ELM current day
    integer      :: tod                  ! ELM current time of day (sec)
    integer      :: dtime                ! time step increment (sec)
    integer      :: nstep                ! time step index
    logical      :: rstwr_sync           ! .true. ==> write restart file before returning
    logical      :: rstwr                ! .true. ==> write restart file before returning
    logical      :: nlend_sync           ! Flag signaling last time-step
    logical      :: nlend                ! .true. ==> last time-step
    logical      :: dosend               ! true => send data back to driver
    logical      :: doalb                ! .true. ==> do albedo calculation on this time step
    real(r8)     :: nextsw_cday          ! calday from clock of next radiation computation
    real(r8)     :: caldayp1             ! elm calday plus dtime offset
    integer      :: shrlogunit,shrloglev ! old values for share log unit and log level
    integer      :: lbnum                ! input to memory diagnostic
    integer      :: g,i,lsz              ! counters
    real(r8)     :: calday               ! calendar day for nstep
    real(r8)     :: declin               ! solar declination angle in radians for nstep
    real(r8)     :: declinp1             ! solar declination angle in radians for nstep+1
    real(r8)     :: eccf                 ! earth orbit eccentricity factor
    real(r8)     :: recip                ! reciprical
    logical,save :: first_call = .true.  ! first call work
    logical      :: atm_present
    type(seq_infodata_type),pointer :: infodata             ! CESM information from the driver
    type(mct_gGrid),        pointer :: dom_l                ! Land model domain data
    type(bounds_type)               :: bounds               ! bounds
    character(len=32)               :: rdate                ! date char string for restart file names
    character(len=32), parameter    :: sub = "lnd_run_mct"
#ifdef HAVE_MOAB
    integer      :: ent_type, ierr
    character(cxx) :: tagname
#endif
    !---------------------------------------------------------------------------

    ! Determine processor bounds

    call get_proc_bounds(bounds)

#if (defined _MEMTRACE)
    if(masterproc) then
       lbnum=1
       call memmon_dump_fort('memmon.out','lnd_run_mct:start::',lbnum)
    endif
#endif

    ! Reset shr logging to my log file
    call shr_file_getLogUnit (shrlogunit)
    call shr_file_getLogLevel(shrloglev)
    call shr_file_setLogUnit (iulog)

    ! Determine time of next atmospheric shortwave calculation
    call seq_cdata_setptrs(cdata_l, infodata=infodata, dom=dom_l)
    call seq_timemgr_EClockGetData(EClock, &
         curr_ymd=ymd, curr_tod=tod_sync,  &
         curr_yr=yr_sync, curr_mon=mon_sync, curr_day=day_sync)
    call seq_infodata_GetData(infodata, nextsw_cday=nextsw_cday )

    call set_nextsw_cday( nextsw_cday )
    dtime = get_step_size()

    call seq_infodata_GetData(infodata, atm_present=atm_present)
    if (.not. atm_present) then
      !Calcualte next radiation calendar day (since atm model did not run to set this)
      !DMR:  NOTE this assumes a no-leap calendar and equal input/model timesteps
      nstep = get_nstep()
      nextsw_cday = mod((nstep/(86400._r8/dtime))*1.0_r8,365._r8)+1._r8
      call set_nextsw_cday( nextsw_cday )
    end if

    write(rdate,'(i4.4,"-",i2.2,"-",i2.2,"-",i5.5)') yr_sync,mon_sync,day_sync,tod_sync
    nlend_sync = seq_timemgr_StopAlarmIsOn( EClock )
    rstwr_sync = seq_timemgr_RestartAlarmIsOn( EClock )

    ! Map MCT to land data type
    ! Perform downscaling if appropriate


    ! Map to elm (only when state and/or fluxes need to be updated)

    call t_startf ('lc_lnd_import')
#ifdef HAVE_MOAB
    tagname = trim(seq_flds_x2l_fields)//C_NULL_CHAR
    ent_type = 0 ! vertices, point cloud
    ierr = iMOAB_GetDoubleTagStorage( mlnid, tagname, totalmblsimp, ent_type, x2l_lm )
    if ( ierr > 0 ) then
      call endrun('Error: fail to get seq_flds_x2l_fields for land moab mesh')
    endif
    ! Create transpose of x2l_lm
    x2l_lm_t = transpose(x2l_lm)
    call lnd_bounds_check(bnd_x2l, x2l_lm_t)
    call lnd_import( bounds, x2l_lm_t, atm2lnd_vars, glc2lnd_vars, ocn2lnd_vars, lnd2atm_vars, iac2lnd_vars)
#else
    call lnd_bounds_check(bnd_x2l, x2l_l%rattr)
    call lnd_import( bounds, x2l_l%rattr, atm2lnd_vars, glc2lnd_vars, ocn2lnd_vars, lnd2atm_vars, iac2lnd_vars)
#endif
    call t_stopf ('lc_lnd_import')

    ! Use infodata to set orbital values if updated mid-run

    call seq_infodata_GetData( infodata, orb_eccen=eccen, orb_mvelpp=mvelpp, &
         orb_lambm0=lambm0, orb_obliqr=obliqr )

    ! Loop over time steps in coupling interval

    dosend = .false.
    do while(.not. dosend)

       ! Determine if dosend
       ! When time is not updated at the beginning of the loop - then return only if
       ! are in sync with clock before time is updated

       call get_curr_date( yr, mon, day, tod )
       ymd = yr*10000 + mon*100 + day
       tod = tod
       dosend = (seq_timemgr_EClockDateInSync( EClock, ymd, tod))

       ! Determine doalb based on nextsw_cday sent from atm model

       nstep = get_nstep()
       caldayp1 = get_curr_calday(offset=dtime)
       if (nstep == 0) then
	        doalb = .false.
       else if (nstep == 1) then
          doalb = (abs(nextsw_cday- caldayp1) < 1.e-10_r8)
       else
          doalb = (nextsw_cday >= -0.5_r8)
       end if
       call update_rad_dtime(doalb)

       ! Determine if time to write cam restart and stop

       rstwr = .false.
       if (rstwr_sync .and. dosend) rstwr = .true.
       nlend = .false.
       if (nlend_sync .and. dosend) nlend = .true.

       ! Run elm

       call t_barrierf('sync_elm_run1', mpicom)
       call t_startf ('elm_run')
       call t_startf ('shr_orb_decl')
       calday = get_curr_calday()
       call shr_orb_decl( calday     , eccen, mvelpp, lambm0, obliqr, declin  , eccf )
       call shr_orb_decl( nextsw_cday, eccen, mvelpp, lambm0, obliqr, declinp1, eccf )
       call t_stopf ('shr_orb_decl')
       call elm_drv(doalb, nextsw_cday, declinp1, declin, rstwr, nlend, rdate)
       call t_stopf ('elm_run')

       ! Create l2x_l export state - add river runoff input to l2x_l if appropriate

#ifndef CPL_BYPASS
       call t_startf ('lc_lnd_export')
#ifdef HAVE_MOAB
       call lnd_export(bounds, lnd2atm_vars, lnd2glc_vars, lnd2iac_vars, l2x_lm)
       l2x_lm_t = transpose(l2x_lm)
       tagname = trim(seq_flds_l2x_fields)//C_NULL_CHAR
       ent_type = 0 ! vertices only
       ierr = iMOAB_SetDoubleTagStorage(mlnid, tagname, totalmbls, ent_type, l2x_lm_t)
       if (ierr > 0) call endrun(sub//' Error: fail to set moab l2x '//trim(seq_flds_l2x_fields))
       call lnd_bounds_check(bnd_l2x, l2x_lm)
#else
       call lnd_export(bounds, lnd2atm_vars, lnd2glc_vars, lnd2iac_vars, l2x_l%rattr)
       call lnd_bounds_check(bnd_l2x, l2x_l%rattr)
#endif
       call t_stopf ('lc_lnd_export')
#endif

       ! Statistics of the fields imported from and exported to the coupler. Both
       ! directions are complete for this time step at this point. Collective, so it is
       ! called by every task and outside any OpenMP region.

       call t_startf ('lc_lnd_impexp_stats')
       call ImportExportStats_Print(import_export_stats_inst,  &
            import_export_stats_daily, import_export_stats_month, &
            import_export_stats_ann,   import_export_stats_ltann, &
            import_export_stats_ltend, nlend)
       call t_stopf ('lc_lnd_impexp_stats')

       ! Advance elm time step

       call t_startf ('lc_elm2_adv_timestep')
       call advance_timestep()
       call t_stopf ('lc_elm2_adv_timestep')

    end do

    call lnd_bounds_report( EClock )

    ! Check that internal clock is in sync with master clock

    call get_curr_date( yr, mon, day, tod, offset=-dtime )
    ymd = yr*10000 + mon*100 + day
    tod = tod
    if ( .not. seq_timemgr_EClockDateInSync( EClock, ymd, tod ) )then
       call seq_timemgr_EclockGetData( EClock, curr_ymd=ymd_sync, curr_tod=tod_sync )
       write(iulog,*)' elm ymd=',ymd     ,'  elm tod= ',tod
       write(iulog,*)'sync ymd=',ymd_sync,' sync tod= ',tod_sync
       call endrun( sub//":: ELM clock not in sync with Master Sync clock" )
    end if

    ! Reset shr logging to my original values

    call shr_file_setLogUnit (shrlogunit)
    call shr_file_setLogLevel(shrloglev)

#if (defined _MEMTRACE)
    if(masterproc) then
       lbnum=1
       call memmon_dump_fort('memmon.out','lnd_run_mct:end::',lbnum)
       call memmon_reset_addr()
    endif
#endif

    first_call  = .false.

  end subroutine lnd_run_mct

  !====================================================================================

  subroutine lnd_final_mct( EClock, cdata_l, x2l_l, l2x_l)
    !
    ! !DESCRIPTION:
    ! Finalize land surface model

    use seq_cdata_mod   ,only : seq_cdata, seq_cdata_setptrs
    use seq_timemgr_mod ,only : seq_timemgr_EClockGetData, seq_timemgr_StopAlarmIsOn
    use seq_timemgr_mod ,only : seq_timemgr_RestartAlarmIsOn, seq_timemgr_EClockDateInSync
    use mct_mod
    use esmf
    use elm_finalizeMod, only : final
    !
    ! !ARGUMENTS:
    type(ESMF_Clock) , intent(inout) :: EClock    ! Input synchronization clock from driver
    type(seq_cdata)  , intent(inout) :: cdata_l   ! Input driver data for land model
    type(mct_aVect)  , intent(inout) :: x2l_l     ! Import state to land model
    type(mct_aVect)  , intent(inout) :: l2x_l     ! Export state from land model
    !---------------------------------------------------------------------------

    ! fill this in
#ifdef HAVE_MOAB
    ! deallocate moab fields arrays
    if (allocated(l2x_lm)) deallocate (l2x_lm)
    if (allocated(l2x_lm_t)) deallocate (l2x_lm_t)
    if (allocated(x2l_lm))  deallocate (x2l_lm)
#endif
    call final()

  end subroutine lnd_final_mct

  !====================================================================================

  subroutine lnd_setgsmap_mct( bounds, mpicom_lnd, LNDID, gsMap_lnd )
    !
    ! !DESCRIPTION:
    ! Set the MCT GS map for the land model
    !
    ! !USES:
    use shr_kind_mod , only : r8 => shr_kind_r8
    use domainMod    , only : ldomain
    use mct_mod      , only : mct_gsMap, mct_gsMap_init
    implicit none
    !
    ! !ARGUMENTS:
    type(bounds_type) , intent(in)  :: bounds     ! bounds
    integer           , intent(in)  :: mpicom_lnd ! MPI communicator for the elm land model
    integer           , intent(in)  :: LNDID      ! Land model identifyer number
    type(mct_gsMap)   , intent(out) :: gsMap_lnd  ! Resulting MCT GS map for the land model
    !
    ! !LOCAL VARIABLES:
    integer,allocatable :: gindex(:)  ! Number the local grid points
    integer :: i, j, n, gi            ! Indices
    integer :: lsize,gsize            ! GS Map size
    integer :: ier                    ! Error code
    !---------------------------------------------------------------------------

    ! Build the land grid numbering for MCT
    ! NOTE:  Numbering scheme is: West to East and South to North
    ! starting at south pole.  Should be the same as what's used in SCRIP

    allocate(gindex(bounds%begg:bounds%endg),stat=ier)

    ! number the local grid

    do n = bounds%begg, bounds%endg
       gindex(n) = ldecomp%gdc2glo(n)
    end do
    lsize = bounds%endg - bounds%begg + 1
    gsize = ldomain%ni * ldomain%nj

    call mct_gsMap_init( gsMap_lnd, gindex, mpicom_lnd, LNDID, lsize, gsize )

    deallocate(gindex)

  end subroutine lnd_SetgsMap_mct

  !====================================================================================

  subroutine lnd_bounds_init( bounds, mpicom_lnd, atm_present )
    !
    ! !DESCRIPTION:
    ! Set up the bounds checks on the fields elm receives from and sends to
    ! the coupler (limits in share/field_limits.yaml). The import check is
    ! skipped when the atmospheric forcing does not come from the coupler
    ! (CPL_BYPASS, or no atmosphere): the atm fields in x2l are then unset.
    !
    ! !USES:
    use shr_bounds_mod , only : shr_bounds_init
    use seq_flds_mod   , only : seq_flds_x2l_fields, seq_flds_l2x_fields
    use seq_flds_mod   , only : bounds_check_component_fields
    use domainMod      , only : ldomain
    use elm_varctl     , only : iulog
    use spmdMod        , only : masterproc
    !
    ! !ARGUMENTS:
    type(bounds_type) , intent(in) :: bounds      ! bounds
    integer           , intent(in) :: mpicom_lnd  ! MPI communicator for the elm land model
    logical           , intent(in) :: atm_present ! atmosphere model present
    !
    ! !LOCAL VARIABLES:
    integer  :: gindex(bounds%begg:bounds%endg) ! global index of each local grid cell
    integer  :: g
    logical  :: check_import                    ! atm forcing comes through x2l
    !---------------------------------------------------------------------------

    if (trim(bounds_check_component_fields) == 'off') return

#ifdef CPL_BYPASS
    check_import = .false.
#else
    check_import = atm_present
#endif

    do g = bounds%begg, bounds%endg
       gindex(g) = ldecomp%gdc2glo(g)
    end do
    if (check_import) then
       call shr_bounds_init(bnd_x2l, 'lnd', 'import', seq_flds_x2l_fields, gindex, &
            ldomain%latc(bounds%begg:bounds%endg), ldomain%lonc(bounds%begg:bounds%endg), &
            mpicom_lnd, iulog)
    else if (masterproc) then
       write(iulog,'(a)') 'lnd_bounds_init: import bounds check skipped, '// &
            'atmospheric forcing does not come from the coupler (CPL_BYPASS or no atm)'
    end if
    call shr_bounds_init(bnd_l2x, 'lnd', 'export', seq_flds_l2x_fields, gindex, &
         ldomain%latc(bounds%begg:bounds%endg), ldomain%lonc(bounds%begg:bounds%endg), &
         mpicom_lnd, iulog)

  end subroutine lnd_bounds_init

  !====================================================================================

  subroutine lnd_bounds_check( bnd, values )
    !
    ! !DESCRIPTION:
    ! Bounds-check an import or export array, laid out as (field, grid cell)
    !
    ! !USES:
    use shr_bounds_mod , only : shr_bounds_check
    use seq_flds_mod   , only : bounds_check_component_fields
    use perf_mod       , only : t_startf, t_stopf
    !
    ! !ARGUMENTS:
    type(shr_bounds_type) , intent(inout) :: bnd
    real(r8)              , intent(in)    :: values(:,:)
    !---------------------------------------------------------------------------

    if (trim(bounds_check_component_fields) == 'off') return
    if (.not. bnd%initialized) return  ! check skipped in lnd_bounds_init

    call t_startf('lc_bounds_check')
    call shr_bounds_check(bnd, values, field_major=.true., &
         abort_on_violation=(trim(bounds_check_component_fields) == 'abort'))
    call t_stopf('lc_bounds_check')

  end subroutine lnd_bounds_check

  !====================================================================================

  subroutine lnd_bounds_report( EClock )
    !
    ! !DESCRIPTION:
    ! Write the bounds-check statistics to the land log once per model day
    ! and at the end of the run
    !
    ! !USES:
    use shr_bounds_mod  , only : shr_bounds_report
    use seq_flds_mod    , only : bounds_check_component_fields
    use seq_timemgr_mod , only : seq_timemgr_EClockGetData, seq_timemgr_StopAlarmIsOn
    use spmdMod         , only : mpicom
    use elm_varctl      , only : iulog
    use perf_mod        , only : t_startf, t_stopf
    use ESMF
    !
    ! !ARGUMENTS:
    type(ESMF_Clock) , intent(inout) :: EClock ! synchronization clock from driver
    !
    ! !LOCAL VARIABLES:
    integer :: ymd, tod
    !---------------------------------------------------------------------------

    if (trim(bounds_check_component_fields) == 'off') return

    call seq_timemgr_EClockGetData(EClock, curr_ymd=ymd, curr_tod=tod)
    if (tod /= 0 .and. .not. seq_timemgr_StopAlarmIsOn(EClock)) return

    call t_startf('lc_bounds_report')
    call shr_bounds_report(bnd_x2l, ymd, tod, mpicom, iulog)
    call shr_bounds_report(bnd_l2x, ymd, tod, mpicom, iulog)
    call t_stopf('lc_bounds_report')

  end subroutine lnd_bounds_report

  !====================================================================================

  subroutine lnd_domain_mct( bounds, lsz, gsMap_l, dom_l )
    !
    ! !DESCRIPTION:
    ! Send the land model domain information to the coupler
    !
    ! !USES:
    use elm_varcon  , only: re
    use domainMod   , only: ldomain
    use spmdMod     , only: iam
    use mct_mod     , only: mct_gsMap, mct_gGrid, mct_gGrid_importIAttr
    use mct_mod     , only: mct_gGrid_importRAttr, mct_gGrid_init, mct_gsMap_orderedPoints
    use seq_flds_mod, only: seq_flds_dom_coord, seq_flds_dom_other
    !
    ! !ARGUMENTS:
    type(bounds_type), intent(in)  :: bounds  ! bounds
    integer        , intent(in)    :: lsz     ! land model domain data size
    type(mct_gsMap), intent(inout) :: gsMap_l ! Output land model MCT GS map
    type(mct_ggrid), intent(out)   :: dom_l   ! Output domain information for land model
    !
    ! Local Variables
    integer :: g,i,j              ! index
    real(r8), pointer :: data(:)  ! temporary
    integer , pointer :: idata(:) ! temporary
    !---------------------------------------------------------------------------
    !
    ! Initialize mct domain type
    ! lat/lon in degrees,  area in radians^2, mask is 1 (land), 0 (non-land)
    ! Note that in addition land carries around landfrac for the purposes of domain checking
    !
    call mct_gGrid_init( GGrid=dom_l, CoordChars=trim(seq_flds_dom_coord), &
       OtherChars=trim(seq_flds_dom_other), lsize=lsz )
    !
    ! Allocate memory
    !
    allocate(data(lsz))
    !
    ! Determine global gridpoint number attribute, GlobGridNum, which is set automatically by MCT
    !
    call mct_gsMap_orderedPoints(gsMap_l, iam, idata)
    call mct_gGrid_importIAttr(dom_l,'GlobGridNum',idata,lsz)
    !
    ! Determine domain (numbering scheme is: West to East and South to North to South pole)
    ! Initialize attribute vector with special value
    !
    data(:) = -9999.0_R8
    call mct_gGrid_importRAttr(dom_l,"lat"  ,data,lsz)
    call mct_gGrid_importRAttr(dom_l,"lon"  ,data,lsz)
    call mct_gGrid_importRAttr(dom_l,"area" ,data,lsz)
    call mct_gGrid_importRAttr(dom_l,"aream",data,lsz)
    data(:) = 0.0_R8
    call mct_gGrid_importRAttr(dom_l,"mask" ,data,lsz)
    !
    ! Fill in correct values for domain components
    ! Note aream will be filled in in the atm-lnd mapper
    !
    do g = bounds%begg,bounds%endg
       i = 1 + (g - bounds%begg)
       data(i) = ldomain%lonc(g)
    end do
    call mct_gGrid_importRattr(dom_l,"lon",data,lsz)

    do g = bounds%begg,bounds%endg
       i = 1 + (g - bounds%begg)
       data(i) = ldomain%latc(g)
    end do
    call mct_gGrid_importRattr(dom_l,"lat",data,lsz)

    do g = bounds%begg,bounds%endg
       i = 1 + (g - bounds%begg)
       data(i) = ldomain%area(g)/(re*re)
    end do
    call mct_gGrid_importRattr(dom_l,"area",data,lsz)

    do g = bounds%begg,bounds%endg
       i = 1 + (g - bounds%begg)
       data(i) = real(ldomain%mask(g), r8)
    end do
    call mct_gGrid_importRattr(dom_l,"mask",data,lsz)

    do g = bounds%begg,bounds%endg
       i = 1 + (g - bounds%begg)
       data(i) = real(ldomain%frac(g), r8)
    end do
    call mct_gGrid_importRattr(dom_l,"frac",data,lsz)

    deallocate(data)
    deallocate(idata)

  end subroutine lnd_domain_mct

#ifdef HAVE_MOAB
  subroutine init_moab_land(bounds, LNDID)
    use seq_flds_mod     , only :  seq_flds_l2x_fields, seq_flds_x2l_fields
    use shr_kind_mod     , only : CXX => SHR_KIND_CXX
    use spmdMod     , only: iam  ! rank on the land communicator
    use domainMod   , only: ldomain ! ldomain is coming from module, not even passed
    use elm_varcon  , only: re
    use shr_const_mod, only: SHR_CONST_PI
    use elm_varctl  ,  only : iulog  ! for messages
     use spmdmod          , only: masterproc
    use iMOAB        , only: iMOAB_CreateVertices, iMOAB_WriteMesh, iMOAB_RegisterApplication, &
    iMOAB_DefineTagStorage, iMOAB_SetIntTagStorage, iMOAB_SetDoubleTagStorage, &
    iMOAB_ResolveSharedEntities, iMOAB_UpdateMeshInfo

    type(bounds_type) , intent(in)  :: bounds
    integer , intent(in) :: LNDID ! id of the land app

    integer,allocatable :: gindex(:)  ! Number the local grid points; used for global ID
    integer lsz !  keep local size
    integer gsize ! global size, that we do not need, actually
    integer n
    ! local variables to fill in data
    integer, dimension(:), allocatable :: vgids
    !  retrieve everything we need from land domain mct_ldom
    ! number of vertices is the size of land domain
    real(r8), dimension(:), allocatable :: moab_vert_coords  ! temporary
    real(r8)   :: latv, lonv
    integer   dims, i, iv, ilat, ilon, igdx, ierr, tagindex
    integer tagtype, numco, ent_type, mbtype, block_ID
    character*100 outfile, wopts
    character(CXX) ::  tagname ! hold all fields
    character*32  appname

    ! define a MOAB app for ELM
    appname="LNDMB"
    ! first land instance, should be 9
    ierr = iMOAB_RegisterApplication(trim(appname)//C_NULL_CHAR, mpicom_lnd_moab, LNDID, mlnid)
    if (ierr > 0 )  &
       call endrun('Error: cannot register moab app')
    if(masterproc) then
       write(iulog,*) " "
       write(iulog,*) "register MOAB app:", trim(appname), "  mlnid=", mlnid
       write(iulog,*) " "
    endif

    ! start describing the mesh to MOAB

    dims  =3 ! store as 3d mesh
    ! number the local grid
    lsz = bounds%endg - bounds%begg + 1

    allocate(vgids(lsz)) ! use it for global ids, for elements in full mesh or vertices in point cloud

    do n = 1, lsz
       vgids(n) = ldecomp%gdc2glo(bounds%begg+n-1) ! local to global !
    end do
    gsize = ldomain%ni * ldomain%nj ! size of the total grid


    allocate(moab_vert_coords(lsz*dims))
    do i = 1, lsz
      n = i-1 + bounds%begg
      lonv = ldomain%lonc(n) *SHR_CONST_PI/180.
      latv = ldomain%latc(n) *SHR_CONST_PI/180.
      moab_vert_coords(3*i-2)=COS(latv)*COS(lonv)
      moab_vert_coords(3*i-1)=COS(latv)*SIN(lonv)
      moab_vert_coords(3*i  )=SIN(latv)
    enddo
    ierr = iMOAB_CreateVertices(mlnid, lsz*3, dims, moab_vert_coords)
    if (ierr > 0 )  &
      call endrun('Error: fail to create MOAB vertices in land model')

    tagtype = 0  ! dense, integer
    numco = 1
    tagname='GLOBAL_ID'//C_NULL_CHAR
    ierr = iMOAB_DefineTagStorage(mlnid, tagname, tagtype, numco,  tagindex )
    if (ierr > 0 )  &
      call endrun('Error: fail to retrieve GLOBAL_ID tag ')

    ent_type = 0 ! vertex type
    ierr = iMOAB_SetIntTagStorage ( mlnid, tagname, lsz , ent_type, vgids)
    if (ierr > 0 )  &
      call endrun('Error: fail to set GLOBAL_ID tag ')

    ierr = iMOAB_ResolveSharedEntities( mlnid, lsz, vgids );
    if (ierr > 0 )  &
      call endrun('Error: fail to resolve shared entities')

    !there are no shared entities, but we will set a special partition tag, in order to see the
    ! partitions ; it will be visible with a Pseudocolor plot in VisIt
    tagname='partition'//C_NULL_CHAR
    ierr = iMOAB_DefineTagStorage(mlnid, tagname, tagtype, numco,  tagindex )
    if (ierr > 0 )  &
      call endrun('Error: fail to create new partition tag ')

    vgids = iam
    ierr = iMOAB_SetIntTagStorage ( mlnid, tagname, lsz , ent_type, vgids)
    if (ierr > 0 )  &
      call endrun('Error: fail to set partition tag ')

    ! use moab_vert_coords as a data holder for a frac tag and area tag that we will create
    !   on the vertices; do not allocate other data array
    tagname='frac'//C_NULL_CHAR
    tagtype = 1 ! dense, double
    ierr = iMOAB_DefineTagStorage(mlnid, tagname, tagtype, numco,  tagindex )
    if (ierr > 0 )  &
      call endrun('Error: fail to create frac tag ')

    do i = 1, lsz
      n = i-1 + bounds%begg
      moab_vert_coords(i) = ldomain%frac(n)
    enddo
    ierr = iMOAB_SetDoubleTagStorage ( mlnid, tagname, lsz , ent_type, moab_vert_coords)
    if (ierr > 0 )  &
      call endrun('Error: fail to set frac tag ')

    tagname='area'//C_NULL_CHAR
    ierr = iMOAB_DefineTagStorage(mlnid, tagname, tagtype, numco,  tagindex )
    if (ierr > 0 )  &
      call endrun('Error: fail to create area tag ')
    do i = 1, lsz
      n = i-1 + bounds%begg
      moab_vert_coords(i) = ldomain%area(n)/(re*re) ! use the same doubles for second tag :)
    enddo

    ierr = iMOAB_SetDoubleTagStorage ( mlnid, tagname, lsz , ent_type, moab_vert_coords )
    if (ierr > 0 )  &
      call endrun('Error: fail to set area tag ')

    ! aream needed in cime_init for now.
    tagname='aream'//C_NULL_CHAR
    ierr = iMOAB_DefineTagStorage(mlnid, tagname, tagtype, numco,  tagindex )
    if (ierr > 0 )  &
      call endrun('Error: fail to create aream tag ')
    ! ierr = iMOAB_SetDoubleTagStorage ( mlnid, tagname, lsz , ent_type, moab_vert_coords )
    ! if (ierr > 0 )  &
    !   call endrun('Error: fail to set aream tag ')
    ierr = iMOAB_UpdateMeshInfo( mlnid )
    if (ierr > 0 )  &
      call endrun('Error: fail to update mesh info ')

  ! add more domain fields that are missing from domain fields: lat, lon, mask, hgt
  tagname = 'lat:lon:mask:hgt'//C_NULL_CHAR
  tagtype = 1 ! dense, double
  numco = 1
  ierr = iMOAB_DefineTagStorage(mlnid, tagname, tagtype, numco,  tagindex )
  if (ierr > 0 )  &
    call endrun('Error: fail to create lat:lon:mask:hgt tags ')

 ! moab_vert_coords is big enough in both case to hold enough data for us: lat, lon, mask
    do i = 1, lsz
      n = i-1 + bounds%begg
      moab_vert_coords(i) = ldomain%latc(n)  ! lat
      moab_vert_coords(lsz + i) = ldomain%lonc(n) ! lon
      moab_vert_coords(2*lsz + i) = ldomain%mask(n) ! mask
    enddo
    tagname = 'lat:lon:mask'//C_NULL_CHAR

    ent_type = 0 ! point cloud usually

    ierr = iMOAB_SetDoubleTagStorage ( mlnid, tagname, lsz*3 , ent_type, moab_vert_coords)
    if (ierr > 0 )  &
      call endrun('Error: fail to set lat lon mask tag ')
    deallocate(moab_vert_coords)
    deallocate(vgids)

  ! define all tags from seq_flds_l2x_fields
  ! define tags according to the seq_flds_l2x_fields
    tagtype = 1  ! dense, double
    numco = 1 !  one value per cell / entity

    tagname = trim(seq_flds_l2x_fields)//C_NULL_CHAR
    ierr = iMOAB_DefineTagStorage(mlnid, tagname, tagtype, numco,  tagindex )
    if ( ierr > 0) then
        call endrun('Error: fail to define seq_flds_l2x_fields for land moab mesh')
    endif

    tagname = trim(seq_flds_x2l_fields)//C_NULL_CHAR
    ierr = iMOAB_DefineTagStorage(mlnid, tagname, tagtype, numco,  tagindex )
    if ( ierr > 0) then
        call endrun('Error: fail to define seq_flds_x2l_fields for land moab mesh')
    endif

  end subroutine init_moab_land

! endif for ifdef HAVE_MOAB
#endif

end module lnd_comp_mct
