module cime_comp_mod
  use driver_trace_mod, only: driver_trace_initialize, driver_trace_finalize, driver_trace_step, driver_trace_clock
  use driver_trace_mod, only: driver_trace_enabled, driver_trace_phase_begin, driver_trace_end, &
       driver_trace_set_phase, driver_trace_final
  use, intrinsic :: iso_c_binding, only: c_int64_t

  !-------------------------------------------------------------------------------
  !
  ! Purpose: Main program for CIME cpl7. Can have different
  !          land, sea-ice, and ocean models plugged in at compile-time.
  !          These models can be either: stub, dead, data, or active
  !          components or some combination of the above.
  !
  !               stub -------- Do nothing.
  !               dead -------- Send analytic data back.
  !               data -------- Send data back interpolated from input files.
  !               prognostic -- Prognostically simulate the given component.
  !
  ! Method: Call appropriate initialization, run (time-stepping), and
  !         finalization routines.
  !
  !-------------------------------------------------------------------------------

  !----------------------------------------------------------------------------
  ! share code & libs
  !----------------------------------------------------------------------------
  use shr_kind_mod,      only: r8 => SHR_KIND_R8
  use shr_kind_mod,      only: i8 => SHR_KIND_I8
  use shr_kind_mod,      only: cs => SHR_KIND_CS
  use shr_kind_mod,      only: cl => SHR_KIND_CL
  use shr_sys_mod,       only: shr_sys_abort, shr_sys_flush, shr_sys_irtc
  use shr_const_mod,     only: shr_const_cday
  use shr_file_mod,      only: shr_file_setLogLevel, shr_file_setLogUnit
  use shr_file_mod,      only: shr_file_setIO, shr_file_getUnit, shr_file_freeUnit
  use shr_scam_mod,      only: shr_scam_checkSurface
  use shr_map_mod,       only: shr_map_setDopole
  use shr_mpi_mod,       only: shr_mpi_min, shr_mpi_max
  use shr_mpi_mod,       only: shr_mpi_bcast, shr_mpi_commrank, shr_mpi_commsize
  use shr_mem_mod,       only: shr_mem_init, shr_mem_getusage
  use shr_cal_mod,       only: shr_cal_date2ymd, shr_cal_ymd2date, shr_cal_advdateInt
  use shr_cal_mod,       only: shr_cal_ymds2rday_offset
  use shr_orb_mod,       only: shr_orb_params
  use shr_frz_mod,       only: shr_frz_freezetemp_init
  use shr_reprosum_mod,  only: shr_reprosum_setopts
  use shr_taskmap_mod,   only: shr_taskmap_write
  use mct_mod            ! mct_ wrappers for mct lib
  use perf_mod
  use ESMF

  !----------------------------------------------------------------------------
  ! component model interfaces (init, run, final methods)
  !----------------------------------------------------------------------------

  use atm_comp_mct  , only: atm_init=>atm_init_mct, atm_run=>atm_run_mct, atm_final=>atm_final_mct
  use lnd_comp_mct  , only: lnd_init=>lnd_init_mct, lnd_run=>lnd_run_mct, lnd_final=>lnd_final_mct
  use ocn_comp_mct  , only: ocn_init=>ocn_init_mct, ocn_run=>ocn_run_mct, ocn_final=>ocn_final_mct
  use ice_comp_mct  , only: ice_init=>ice_init_mct, ice_run=>ice_run_mct, ice_final=>ice_final_mct
  use glc_comp_mct  , only: glc_init=>glc_init_mct, glc_run=>glc_run_mct, glc_final=>glc_final_mct
  use wav_comp_mct  , only: wav_init=>wav_init_mct, wav_run=>wav_run_mct, wav_final=>wav_final_mct
  use rof_comp_mct  , only: rof_init=>rof_init_mct, rof_run=>rof_run_mct, rof_final=>rof_final_mct
  use esp_comp_mct  , only: esp_init=>esp_init_mct, esp_run=>esp_run_mct, esp_final=>esp_final_mct
  use iac_comp_mct  , only: iac_init=>iac_init_mct, iac_run=>iac_run_mct, iac_final=>iac_final_mct

  !----------------------------------------------------------------------------
  ! cpl7 modules
  !----------------------------------------------------------------------------

  ! mpi comm data & routines, plus logunit and loglevel
  use seq_comm_mct, only: CPLID, GLOID, logunit, loglevel, info_taskmap_comp, info_taskmap_model, info_mprof, info_mprof_dt
  use seq_comm_mct, only: ATMID, LNDID, OCNID, ICEID, GLCID, ROFID, WAVID, ESPID
  use seq_comm_mct, only: ALLATMID,ALLLNDID,ALLOCNID,ALLICEID,ALLGLCID,ALLROFID,ALLWAVID,ALLESPID
  use seq_comm_mct, only: CPLALLATMID,CPLALLLNDID,CPLALLOCNID,CPLALLICEID
  use seq_comm_mct, only: CPLALLGLCID,CPLALLROFID,CPLALLWAVID,CPLALLESPID
  use seq_comm_mct, only: CPLATMID,CPLLNDID,CPLOCNID,CPLICEID,CPLGLCID,CPLROFID,CPLWAVID,CPLESPID
  use seq_comm_mct, only: IACID, ALLIACID, CPLALLIACID, CPLIACID
  use seq_comm_mct, only: num_inst_atm, num_inst_lnd, num_inst_rof
  use seq_comm_mct, only: num_inst_ocn, num_inst_ice, num_inst_glc
  use seq_comm_mct, only: num_inst_wav, num_inst_esp
  use seq_comm_mct, only: num_inst_iac
  use seq_comm_mct, only: num_inst_xao, num_inst_frc, num_inst_phys
  use seq_comm_mct, only: num_inst_total, num_inst_max
  use seq_comm_mct, only: seq_comm_iamin, seq_comm_name, seq_comm_namelen
  use seq_comm_mct, only: seq_comm_init, seq_comm_setnthreads, seq_comm_getnthreads
  use seq_comm_mct, only: seq_comm_getinfo => seq_comm_setptrs, seq_comm_gloroot
  use seq_comm_mct, only: cpl_inst_tag
  use seq_comm_mct, only: driver_nnodes, driver_task_node_map

  ! clock & alarm routines and variables
  use seq_timemgr_mod, only: seq_timemgr_type
  use seq_timemgr_mod, only: seq_timemgr_clockInit
  use seq_timemgr_mod, only: seq_timemgr_clockAdvance
  use seq_timemgr_mod, only: seq_timemgr_clockPrint
  use seq_timemgr_mod, only: seq_timemgr_EClockGetData
  use seq_timemgr_mod, only: seq_timemgr_alarmIsOn
  use seq_timemgr_mod, only: seq_timemgr_histavg_type
  use seq_timemgr_mod, only: seq_timemgr_type_never
  use seq_timemgr_mod, only: seq_timemgr_alarm_restart
  use seq_timemgr_mod, only: seq_timemgr_alarm_stop
  use seq_timemgr_mod, only: seq_timemgr_alarm_datestop
  use seq_timemgr_mod, only: seq_timemgr_alarm_history
  use seq_timemgr_mod, only: seq_timemgr_alarm_atmrun
  use seq_timemgr_mod, only: seq_timemgr_alarm_lndrun
  use seq_timemgr_mod, only: seq_timemgr_alarm_ocnrun
  use seq_timemgr_mod, only: seq_timemgr_alarm_icerun
  use seq_timemgr_mod, only: seq_timemgr_alarm_glcrun
  use seq_timemgr_mod, only: seq_timemgr_alarm_glcrun_avg
  use seq_timemgr_mod, only: seq_timemgr_alarm_ocnnext
  use seq_timemgr_mod, only: seq_timemgr_alarm_tprof
  use seq_timemgr_mod, only: seq_timemgr_alarm_histavg
  use seq_timemgr_mod, only: seq_timemgr_alarm_rofrun
  use seq_timemgr_mod, only: seq_timemgr_alarm_wavrun
  use seq_timemgr_mod, only: seq_timemgr_alarm_esprun
  use seq_timemgr_mod, only: seq_timemgr_alarm_iacrun
  use seq_timemgr_mod, only: seq_timemgr_alarm_barrier
  use seq_timemgr_mod, only: seq_timemgr_alarm_pause
  use seq_timemgr_mod, only: seq_timemgr_pause_active
  use seq_timemgr_mod, only: seq_timemgr_pause_component_active
  use seq_timemgr_mod, only: seq_timemgr_pause_component_index

  ! "infodata" gathers various control flags into one datatype
  use seq_infodata_mod, only: seq_infodata_putData, seq_infodata_GetData
  use seq_infodata_mod, only: seq_infodata_init, seq_infodata_exchange
  use seq_infodata_mod, only: seq_infodata_type, seq_infodata_orb_variable_year
  use seq_infodata_mod, only: seq_infodata_print, seq_infodata_init2
  use seq_infodata_mod, only: nlmaps_exclude_max_number, nlmaps_exclude_nchar

  ! nonlinear maps
  use seq_nlmap_mod, only : seq_nlmap_setopts, seq_nlmap_init_a2oi_cons, seq_nlmap_init_a2l_cons

  ! domain related routines
  use seq_domain_mct, only : seq_domain_check_moab

  ! history file routines
  use seq_hist_mod, only : seq_hist_write, seq_hist_writeavg, seq_hist_writeaux

  ! restart file routines
  use seq_rest_mod, only : seq_rest_mb_read, seq_rest_mb_write
#ifdef MOABDEBUG
  use seq_rest_mod, only : write_moab_state
  use iMOAB, only: iMOAB_GetDoubleTagStorage, iMOAB_GetMeshInfo
  use component_type_mod, only: component_get_name, component_get_c2x_cc
#endif

  ! flux calc routines
  use seq_flux_mct, only: seq_flux_init, seq_flux_initexch_mct, seq_flux_ocnalb
  use seq_flux_mct, only: seq_flux_atmocnexch_mct, seq_flux_readnl_mct

  use seq_flux_mct, only: seq_flux_atmocn_moab ! will set the ao fluxes on atm or ocn coupler mesh

  ! domain fraction routines
  use seq_frac_mct, only : seq_frac_init, seq_frac_set

  ! i/o subroutines
  use seq_io_mod, only : seq_io_cpl_init

  ! rearrange type routines
  use cplcomp_exchange_mod, only: seq_mctext_decomp

  ! diagnostic routines
  use seq_diag_moab, only : seq_diag_zero_moab, seq_diag_lnd_moab
  use seq_diag_moab, only : seq_diag_rof_moab , seq_diag_ocn_moab, seq_diag_atm_moab
  use seq_diag_moab, only : seq_diag_ice_moab , seq_diag_accum_moab, seq_diag_print_moab
  use seq_diag_moab, only : seq_diag_glc_moab
  use seq_diagBGC_moab, only : seq_diagBGC_zero_moab, seq_diagBGC_lnd_moab
  use seq_diagBGC_moab, only : seq_diagBGC_rof_moab  , seq_diagBGC_ocn_moab, seq_diagBGC_atm_moab
  use seq_diagBGC_moab, only : seq_diagBGC_ice_moab  , seq_diagBGC_accum_moab

  ! list of fields transferred between components
  use seq_flds_mod, only : seq_flds_a2x_fluxes, seq_flds_x2a_fluxes
  use seq_flds_mod, only : seq_flds_i2x_fluxes, seq_flds_x2i_fluxes
  use seq_flds_mod, only : seq_flds_l2x_fluxes, seq_flds_x2l_fluxes
  use seq_flds_mod, only : seq_flds_o2x_fluxes, seq_flds_x2o_fluxes
  use seq_flds_mod, only : seq_flds_g2x_fluxes, seq_flds_x2g_fluxes
  use seq_flds_mod, only : seq_flds_w2x_fluxes, seq_flds_x2w_fluxes
  use seq_flds_mod, only : seq_flds_r2x_fluxes, seq_flds_x2r_fluxes
  use seq_flds_mod, only : seq_flds_set
  use seq_flds_mod, only : seq_flds_z2x_fluxes, seq_flds_x2z_fluxes

  ! component type and accessor functions
  use component_type_mod, only: component_get_iamin_compid, component_get_suffix
  use component_type_mod, only: component_get_iamroot_compid
  use component_type_mod, only: component_get_name, component_get_c2x_cx
  use component_type_mod, only: atm, lnd, ice, ocn, rof, glc, wav, esp, iac
  use component_mod,      only: component_init_pre
  use component_mod,      only: component_init_cc, component_init_cx
  use component_mod,      only: component_run, component_final
  use component_mod,      only: component_init_aream
  use component_mod,      only: component_init_areacor_moab
  use component_mod,      only: component_exch, component_diag
  use cplcomp_exchange_mod,      only: component_exch_moab

! used to send from components to coupler instances
  ! use component_mod,      only: ocn_cpl_moab

  ! prep routines (includes mapping routines between components and merging routines)
  use prep_lnd_mod
  use prep_ice_mod
  use prep_wav_mod
  use prep_rof_mod
  use prep_glc_mod
  use prep_ocn_mod
  use prep_atm_mod
  use prep_aoflux_mod
  use prep_iac_mod

  !--- mapping routines ---
  use seq_map_type_mod
  use seq_map_mod      ! generic mapping

  ! --- timing routines ---
  use t_drv_timers_mod

  ! --- control variables ---
  use seq_flds_mod,  only   : rof_heat

  use shr_moab_mod



  use iso_c_binding


  implicit none

  private

  ! public data
  public  :: timing_dir
  public  :: mpicom_GLOID
  public  :: cime_pre_init2_lb

  ! public routines
  public  :: cime_pre_init1
  public  :: cime_pre_init2
  public  :: cime_init
  public  :: cime_run
  public  :: cime_final

  ! private routines
  private :: cime_esmf_readnl
  private :: cime_printlogheader
  private :: cime_comp_barriers
  private :: cime_cpl_init
  private :: cime_run_atmocn_fluxes
  private :: cime_run_ocn_albedos
  private :: cime_run_atm_setup_send
  private :: cime_run_atm_recv_post
  private :: cime_run_ocn_setup_send
  private :: cime_run_ocn_recv_post
  private :: cime_run_atmocn_setup
  private :: cime_run_lnd_setup_send
  private :: cime_run_lnd_recv_post
  private :: cime_run_glc_setup_send
  private :: cime_run_glc_accum_avg
  private :: cime_run_glc_recv_post
  private :: cime_run_rof_setup_send
  private :: cime_run_rof_recv_post
  private :: cime_run_ice_setup_send
  private :: cime_run_ice_recv_post
  private :: cime_run_wav_setup_send
  private :: cime_run_wav_recv_post
  private :: cime_run_iac_setup_send
  private :: cime_run_iac_recv_post
  private :: cime_run_update_fractions
  private :: cime_run_calc_budgets1
  private :: cime_run_calc_budgets2
  private :: cime_run_calc_budgets3
  private :: cime_run_write_history
  private :: cime_run_write_restart
  private :: cime_write_performance_checkpoint

#include <mpif.h>

  !----------------------------------------------------------------------------
  ! temporary variables
  !----------------------------------------------------------------------------

  !- from prep routines (arrays of instances)
  type(mct_aVect) , pointer :: a2x_ox(:) => null()
  type(mct_aVect) , pointer :: o2x_ax(:) => null()
  type(mct_aVect) , pointer :: xao_ox(:) => null()
  type(mct_aVect) , pointer :: xao_ax(:) => null()

  !- from component type (single instance inside array of components)
  type(mct_aVect) , pointer :: o2x_ox => null()
  type(mct_aVect) , pointer :: a2x_ax => null()

  character(len=CL) :: inst_suffix
  logical           :: iamin_id
  character(len=seq_comm_namelen) :: compname

  !----------------------------------------------------------------------------
  ! domains & related
  !----------------------------------------------------------------------------

  !--- domain fractions (only defined on cpl pes) ---
  type(mct_aVect) , pointer :: fractions_ax(:)   ! Fractions on atm grid, cpl processes
  type(mct_aVect) , pointer :: fractions_lx(:)   ! Fractions on lnd grid, cpl processes
  type(mct_aVect) , pointer :: fractions_ix(:)   ! Fractions on ice grid, cpl processes
  type(mct_aVect) , pointer :: fractions_ox(:)   ! Fractions on ocn grid, cpl processes
  type(mct_aVect) , pointer :: fractions_gx(:)   ! Fractions on glc grid, cpl processes
  type(mct_aVect) , pointer :: fractions_rx(:)   ! Fractions on rof grid, cpl processes
  type(mct_aVect) , pointer :: fractions_wx(:)   ! Fractions on wav grid, cpl processes
  type(mct_aVect) , pointer :: fractions_zx(:)   ! Fractions on iac grid, cpl processes

  !--- domain equivalent 2d grid size ---
  integer  :: atm_nx, atm_ny  ! nx, ny of 2d grid, if known
  integer  :: lnd_nx, lnd_ny
  integer  :: ice_nx, ice_ny
  integer  :: ocn_nx, ocn_ny
  integer  :: rof_nx, rof_ny
  integer  :: glc_nx, glc_ny
  integer  :: wav_nx, wav_ny
  integer  :: iac_nx, iac_ny

  !----------------------------------------------------------------------------
  ! Infodata: inter-model control flags, domain info
  !----------------------------------------------------------------------------

  type (seq_infodata_type), target :: infodata ! single instance for cpl and all comps

  !----------------------------------------------------------------------------
  ! time management
  !----------------------------------------------------------------------------

  type (seq_timemgr_type), SAVE :: seq_SyncClock ! array of all clocks & alarm
  type (ESMF_Clock), target :: EClock_d      ! driver clock
  type (ESMF_Clock), target :: EClock_a      ! atmosphere clock
  type (ESMF_Clock), target :: EClock_l      ! land clock
  type (ESMF_Clock), target :: EClock_o      ! ocean clock
  type (ESMF_Clock), target :: EClock_i      ! ice clock
  type (ESMF_Clock), target :: EClock_g      ! glc clock
  type (ESMF_Clock), target :: EClock_r      ! rof clock
  type (ESMF_Clock), target :: EClock_w      ! wav clock
  type (ESMF_Clock), target :: EClock_e      ! esp clock
  type (ESMF_Clock), target :: EClock_z      ! iac clock

  logical  :: restart_alarm          ! restart alarm
  logical  :: history_alarm          ! history alarm
  logical  :: histavg_alarm          ! history alarm
  logical  :: stop_alarm             ! stop alarm
  logical  :: atmrun_alarm           ! atm run alarm
  logical  :: lndrun_alarm           ! lnd run alarm
  logical  :: icerun_alarm           ! ice run alarm
  logical  :: ocnrun_alarm           ! ocn run alarm
  logical  :: ocnnext_alarm          ! ocn run alarm on next timestep
  logical  :: glcrun_alarm           ! glc run alarm
  logical  :: glcrun_avg_alarm       ! glc run averaging alarm
  logical  :: rofrun_alarm           ! rof run alarm
  logical  :: wavrun_alarm           ! wav run alarm
  logical  :: esprun_alarm           ! esp run alarm
  logical  :: iacrun_alarm           ! iac run alarm
  logical  :: tprof_alarm            ! timing profile alarm
  logical  :: barrier_alarm          ! barrier alarm
  logical  :: t1hr_alarm             ! alarm every hour
  logical  :: t2hr_alarm             ! alarm every two hours
  logical  :: t3hr_alarm             ! alarm every three hours
  logical  :: t6hr_alarm             ! alarm every six hours
  logical  :: t12hr_alarm            ! alarm every twelve hours
  logical  :: t24hr_alarm            ! alarm every twentyfour hours
  logical  :: t1yr_alarm             ! alarm every year, at start of year
  logical  :: pause_alarm            ! pause alarm
  logical  :: write_hist_alarm       ! alarm to write a history file under multiple conditions
  integer  :: drv_index              ! seq_timemgr index for driver

  real(r8) :: days_per_year = 365.0  ! days per year

  integer  :: dtime                  ! dt of one coupling interval
  integer  :: ncpl                   ! number of coupling intervals per day
  integer  :: ymd                    ! Current date (YYYYMMDD)
  integer  :: year                   ! Current date (YYYY)
  integer  :: month                  ! Current date (MM)
  integer  :: day                    ! Current date (DD)
  integer  :: tod                    ! Current time of day (seconds)
  integer  :: ymdtmp                 ! temporary date (YYYYMMDD)
  integer  :: todtmp                 ! temporary time of day (seconds)
  character(CL) :: orb_mode          ! orbital mode
  character(CS) :: tfreeze_option    ! Freezing point calculation
  integer  :: orb_iyear              ! orbital year
  integer  :: orb_iyear_align        ! associated with model year
  integer  :: orb_cyear              ! orbital year for current orbital computation
  integer  :: orb_nyear              ! orbital year associated with currrent model year
  real(r8) :: orb_eccen              ! orbital eccentricity
  real(r8) :: orb_obliq              ! obliquity in degrees
  real(r8) :: orb_mvelp              ! moving vernal equinox long
  real(r8) :: orb_obliqr             ! Earths obliquity in rad
  real(r8) :: orb_lambm0             ! Mean long of perihelion at vernal equinox (radians)
  real(r8) :: orb_mvelpp             ! moving vernal equinox long
  real(r8) :: wall_time_limit        ! wall time limit in hours
  real(r8) :: wall_time              ! current wall time used
  character(CS) :: force_stop_at     ! force stop at next (month, day, etc)
  logical  :: force_stop             ! force the model to stop
  integer  :: force_stop_ymd         ! force stop ymd
  integer  :: force_stop_tod         ! force stop tod

  !--- for documenting speed of the model ---
  character(8) :: dstr              ! date string
  character(10) :: tstr              ! time string
  integer       :: begStep, endStep  ! Begining and ending step number
  character(CL) :: calendar          ! calendar name
  real(r8)      :: simDays           ! Number of simulated days
  real(r8)      :: SYPD              ! Simulated years per day
  real(r8)      :: Time_begin        ! Start time
  real(r8)      :: Time_end          ! Ending time
  real(r8)      :: Time_bstep        ! Start time
  real(r8)      :: Time_estep        ! Ending time
  real(r8)      :: time_brun         ! Start time
  real(r8)      :: time_erun         ! Ending time
  real(r8)      :: cktime            ! delta time
  real(r8)      :: cktime_acc(10)    ! cktime accumulator array 1 = all, 2 = atm, etc
  integer       :: cktime_cnt(10)    ! cktime counter array
  real(r8)      :: max_cplstep_time
  real(r8)      :: mpi_init_time     ! time elapsed in mpi_init call
  real(r8)      :: cime_pre_init2_lb ! time elapsed in cime_pre_init2 call after call to t_initf
  character(CL) :: timing_file       ! Local path to tprof filename
  character(CL) :: timing_dir        ! timing directory
  character(CL) :: tchkpt_dir        ! timing checkpoint directory

  !----------------------------------------------------------------------------
  ! control flags
  !----------------------------------------------------------------------------

  logical  :: atm_present            ! .true.  => atm is present
  logical  :: lnd_present            ! .true.  => land is present
  logical  :: ice_present            ! .true.  => ice is present
  logical  :: ocn_present            ! .true.  => ocn is present
  logical  :: glc_present            ! .true.  => glc is present
  logical  :: glclnd_present         ! .true.  => glc is computing land coupling
  logical  :: glcocn_present         ! .true.  => glc is computing ocean runoff
  logical  :: glcice_present         ! .true.  => glc is computing icebergs
  logical  :: rofice_present         ! .true.  => rof is computing icebergs
  logical  :: rof_present            ! .true.  => rof is present
  logical  :: flood_present          ! .true.  => rof is computing flood
  logical  :: wav_present            ! .true.  => wav is present
  logical  :: esp_present            ! .true.  => esp is present
  logical  :: iac_present            ! .true.  => iac is present

  logical  :: atm_prognostic         ! .true.  => atm comp expects input
  logical  :: lnd_prognostic         ! .true.  => lnd comp expects input
  logical  :: ice_prognostic         ! .true.  => ice comp expects input
  logical  :: iceberg_prognostic     ! .true.  => ice comp can handle iceberg input
  logical  :: ocn_prognostic         ! .true.  => ocn comp expects input
  logical  :: ocnrof_prognostic      ! .true.  => ocn comp expects runoff input
  logical  :: glc_prognostic         ! .true.  => glc comp expects input
  logical  :: rof_prognostic         ! .true.  => rof comp expects input
  logical  :: rofocn_prognostic      ! .true.  => rof comp expects ssh input
  logical  :: wav_prognostic         ! .true.  => wav comp expects input
  logical  :: esp_prognostic         ! .true.  => esp comp expects input
  logical  :: iac_prognostic         ! .true.  => iac comp expects input

  logical  :: atm_c2_lnd             ! .true.  => atm to lnd coupling on
  logical  :: atm_c2_rof             ! .true.  => atm to rof coupling on
  logical  :: atm_c2_ocn             ! .true.  => atm to ocn coupling on
  logical  :: atm_c2_ice             ! .true.  => atm to ice coupling on
  logical  :: atm_c2_wav             ! .true.  => atm to wav coupling on
  logical  :: lnd_c2_atm             ! .true.  => lnd to atm coupling on
  logical  :: lnd_c2_rof             ! .true.  => lnd to rof coupling on
  logical  :: lnd_c2_glc             ! .true.  => lnd to glc coupling on
  logical  :: ocn_c2_atm             ! .true.  => ocn to atm coupling on
  logical  :: ocn_c2_ice             ! .true.  => ocn to ice coupling on
  logical  :: ocn_c2_glctf           ! .true.  => ocn to glc thermal forcing coupling on
  integer  :: glc_nzoc               ! number of z-levels for ocn/glc TF coupling
  logical  :: ocn_c2_glcshelf        ! .true.  => ocn to glc ice shelf coupling on
  logical  :: ocn_c2_wav             ! .true.  => ocn to wav coupling on
  logical  :: ocn_c2_rof             ! .true.  => ocn to rof coupling on
  logical  :: ice_c2_atm             ! .true.  => ice to atm coupling on
  logical  :: ice_c2_ocn             ! .true.  => ice to ocn coupling on
  logical  :: ice_c2_wav             ! .true.  => ice to wav coupling on
  logical  :: rof_c2_lnd             ! .true.  => rof to lnd coupling on
  logical  :: rof_c2_ocn             ! .true.  => rof to ocn coupling on
  logical  :: rof_c2_ice             ! .true.  => rof to ice coupling on
  logical  :: glc_c2_lnd             ! .true.  => glc to lnd coupling on
  logical  :: glc_c2_ocn             ! .true.  => glc to ocn coupling on
  logical  :: glc_c2_ice             ! .true.  => glc to ice coupling on
  logical  :: glcshelf_c2_ocn        ! .true.  => glc ice shelf to ocn coupling on
  logical  :: glcshelf_c2_ice        ! .true.  => glc ice shelf to ice coupling on
  logical  :: wav_c2_ocn             ! .true.  => wav to ocn coupling on
  logical  :: wav_c2_atm             ! .true.  => wav to atm coupling on
  logical  :: wav_c2_ice             ! .true.  => wav to ice coupling on

  logical  :: iac_c2_lnd             ! .true.  => iac to lnd coupling on
  logical  :: iac_c2_atm             ! .true.  => iac to atm coupling on
  logical  :: lnd_c2_iac             ! .true.  => lnd to iac coupling on

  logical  :: dead_comps             ! .true.  => dead components
  logical  :: esmf_map_flag          ! .true.  => use esmf for mapping

  logical  :: areafact_samegrid      ! areafact samegrid flag
  logical  :: single_column          ! scm mode logical
  logical  :: scm_multcols           ! scm mode over multiple columns logical
  real(r8) :: scmlon                 ! single column lon
  real(r8) :: scmlat                 ! single column lat
  integer  :: scm_nx                 ! points in x direction for SCM functionality
  integer  :: scm_ny                 ! points in y direction for SCM functionality
  logical  :: aqua_planet            ! aqua planet mode
  real(r8) :: nextsw_cday            ! radiation control
  logical  :: atm_aero               ! atm provides aerosol data

  character(CL) :: cpl_seq_option    ! coupler sequencing option
  logical  :: cpl_compute_maps_online ! coupler map online/offline option
  logical  :: skip_ocean_run         ! skip the ocean model first pass
  logical  :: cpl2ocn_first          ! use to call initial cpl2ocn timer
  logical  :: run_barriers           ! barrier the component run calls

  character(CS) :: aoflux_grid       ! grid for a/o flux calc: atm xor ocn
  character(CS) :: vect_map          ! vector mapping type

  character(CL) :: atm_gnam          ! atm grid
  character(CL) :: lnd_gnam          ! lnd grid
  character(CL) :: ocn_gnam          ! ocn grid
  character(CL) :: ice_gnam          ! ice grid
  character(CL) :: rof_gnam          ! rof grid
  character(CL) :: glc_gnam          ! glc grid
  character(CL) :: wav_gnam          ! wav grid
  character(CL) :: iac_gnam          ! iac grid

  logical  :: samegrid_ao            ! samegrid atm and ocean
  logical  :: samegrid_al            ! samegrid atm and land
  logical  :: samegrid_lr            ! samegrid land and rof
  logical  :: samegrid_oi            ! samegrid ocean and ice
  logical  :: samegrid_ro            ! samegrid runoff and ocean
  logical  :: samegrid_aw            ! samegrid atm and wave
  logical  :: samegrid_ow            ! samegrid ocean and wave
  logical  :: samegrid_lg            ! samegrid glc and land
  logical  :: samegrid_og            ! samegrid glc and ocean
  logical  :: samegrid_ig            ! samegrid glc and ice
  logical  :: samegrid_alo           ! samegrid atm, lnd, ocean
  logical  :: samegrid_zl            ! samegrid iac and land

  logical       :: read_restart      ! local read restart flag
  character(CL) :: rest_file         ! restart file path + filename

  logical  :: shr_map_dopole         ! logical for dopole in shr_map_mod
  logical  :: domain_check           ! .true.  => check consistency of domains
  logical  :: reprosum_use_ddpdd     ! setup reprosum, use ddpdd
  logical  :: reprosum_allow_infnan  ! setup reprosum, allow INF and NaN in summands
  real(r8) :: reprosum_diffmax       ! setup reprosum, set rel_diff_max
  logical  :: reprosum_recompute     ! setup reprosum, recompute if tolerance exceeded

  logical  :: output_perf = .false.  ! require timing data output for this pe
  logical  :: in_first_day = .true.  ! currently simulating first day

  !--- history & budgets ---
  logical :: do_budgets              ! heat/water budgets on
  logical :: do_bgc_budgets          ! BGC budgets on
  logical :: do_histinit             ! initial hist file
  logical :: do_histavg              ! histavg on or off
  logical :: do_hist_r2x             ! create aux files: r2x
  logical :: do_hist_l2x             ! create aux files: l2x
  logical :: do_hist_a2x24hr         ! create aux files: a2x
  logical :: do_hist_l2x1yrg         ! create aux files: l2x 1yr glc forcings
  logical :: do_hist_a2x             ! create aux files: a2x
  logical :: do_hist_a2x3hrp         ! create aux files: a2x 3hr precip
  logical :: do_hist_a2x3hr          ! create aux files: a2x 3hr states
  logical :: do_hist_a2x1hri         ! create aux files: a2x 1hr instantaneous
  logical :: do_hist_a2x1hr          ! create aux files: a2x 1hr
  logical :: do_hist_z2x             ! create aux files: z2x
  integer :: budget_inst             ! instantaneous budget flag
  integer :: budget_daily            ! daily budget flag
  integer :: budget_month            ! monthly budget flag
  integer :: budget_ann              ! annual budget flag
  integer :: budget_ltann            ! long term budget flag for end of year writing
  integer :: budget_ltend            ! long term budget flag for end of run writing

  character(CL) :: hist_a2x_flds     = &
       'Faxa_swndr:Faxa_swvdr:Faxa_swndf:Faxa_swvdf'

  character(CL) :: hist_a2x3hrp_flds = &
       'Faxa_rainc:Faxa_rainl:Faxa_snowc:Faxa_snowl'

  character(CL) :: hist_a2x24hr_flds = &
       'Faxa_bcphiwet:Faxa_bcphodry:Faxa_bcphidry:Faxa_ocphiwet:Faxa_ocphidry:&
       &Faxa_ocphodry:Faxa_dstwet1:Faxa_dstdry1:Faxa_dstwet2:Faxa_dstdry2:Faxa_dstwet3:&
       &Faxa_dstdry3:Faxa_dstwet4:Faxa_dstdry4:Sa_co2prog:Sa_co2diag'

  character(CL) :: hist_a2x1hri_flds = &
       'Faxa_swndr:Faxa_swvdr:Faxa_swndf:Faxa_swvdf'

  character(CL) :: hist_a2x1hr_flds  = &
       'Sa_u:Sa_v'

  character(CL) :: hist_a2x3hr_flds  = &
       'Sa_z:Sa_topo:Sa_u:Sa_v:Sa_tbot:Sa_ptem:Sa_shum:Sa_dens:Sa_pbot:Sa_pslv:Faxa_lwdn:&
       &Faxa_rainc:Faxa_rainl:Faxa_snowc:Faxa_snowl:&
       &Faxa_swndr:Faxa_swvdr:Faxa_swndf:Faxa_swvdf:&
       &Sa_co2diag:Sa_co2prog'

  ! --- other ---
  character(len=cs)        :: cime_model

  integer  :: driver_id              ! ID for multi-driver setup
  integer  :: ocnrun_count           ! number of times ocn run alarm went on
  logical  :: exists                 ! true if file exists
  integer  :: ierr                   ! MPI error return

  character(*), parameter :: NLFileName = "drv_in"  ! input namelist filename

  integer  :: info_debug = 0         ! local info_debug level

  !----------------------------------------------------------------------------
  ! memory monitoring
  !----------------------------------------------------------------------------
  real(r8) :: msize,msize0,msize1     ! memory size (high water)
  real(r8) :: mrss ,mrss0 ,mrss1      ! resident size (current memory use)
  real(r8),allocatable :: msizeOnTask(:),mrssOnTask(:) ! msize,mrss on each MPI task
  real(r8),allocatable :: msizeOnNode(:),mrssOnNode(:) ! msize,mrss on each node
  integer  :: mlog

  !----------------------------------------------------------------------------
  ! threading control
  !----------------------------------------------------------------------------
  integer  :: nthreads_GLOID         ! OMP global number of threads
  integer  :: nthreads_CPLID         ! OMP cpl number of threads
  integer  :: nthreads_ATMID         ! OMP atm number of threads
  integer  :: nthreads_LNDID         ! OMP lnd number of threads
  integer  :: nthreads_ICEID         ! OMP ice number of threads
  integer  :: nthreads_OCNID         ! OMP ocn number of threads
  integer  :: nthreads_GLCID         ! OMP glc number of threads
  integer  :: nthreads_ROFID         ! OMP glc number of threads
  integer  :: nthreads_WAVID         ! OMP wav number of threads
  integer  :: nthreads_ESPID         ! OMP esp number of threads
  integer  :: nthreads_IACID         ! OMP iac number of threads

  integer  :: pethreads_GLOID        ! OMP number of threads per task

  logical  :: drv_threading          ! driver threading control

  !----------------------------------------------------------------------------
  ! communicator groups and related
  !----------------------------------------------------------------------------
  integer  :: global_comm
  integer  :: mpicom_GLOID          ! MPI global communicator
  integer  :: mpicom_CPLID          ! MPI cpl communicator
  integer  :: mpicom_OCNID          ! MPI ocn communicator for ensemble member 1

  integer  :: mpicom_CPLALLATMID    ! MPI comm for CPLALLATMID
  integer  :: mpicom_CPLALLLNDID    ! MPI comm for CPLALLLNDID
  integer  :: mpicom_CPLALLICEID    ! MPI comm for CPLALLICEID
  integer  :: mpicom_CPLALLOCNID    ! MPI comm for CPLALLOCNID
  integer  :: mpicom_CPLALLGLCID    ! MPI comm for CPLALLGLCID
  integer  :: mpicom_CPLALLROFID    ! MPI comm for CPLALLROFID
  integer  :: mpicom_CPLALLWAVID    ! MPI comm for CPLALLWAVID
  integer  :: mpicom_CPLALLIACID    ! MPI comm for CPLALLIACID

  integer  :: iam_GLOID             ! pe number in global id
  integer  :: npes_GLOID            ! global number of pes
  logical  :: iamin_CPLID           ! pe associated with CPLID
  logical  :: iamroot_GLOID         ! GLOID masterproc
  logical  :: iamroot_CPLID         ! CPLID masterproc

  logical  :: iamin_CPLALLATMID     ! pe associated with CPLALLATMID
  logical  :: iamin_CPLALLLNDID     ! pe associated with CPLALLLNDID
  logical  :: iamin_CPLALLICEID     ! pe associated with CPLALLICEID
  logical  :: iamin_CPLALLOCNID     ! pe associated with CPLALLOCNID
  logical  :: iamin_CPLALLGLCID     ! pe associated with CPLALLGLCID
  logical  :: iamin_CPLALLROFID     ! pe associated with CPLALLROFID
  logical  :: iamin_CPLALLWAVID     ! pe associated with CPLALLWAVID
  logical  :: iamin_CPLALLIACID     ! pe associated with CPLALLIACID

  integer  :: cpl_rootpe,atm_rootpe,lnd_rootpe,ice_rootpe,ocn_rootpe,&
              glc_rootpe,rof_rootpe,wav_rootpe,iac_rootpe

  !----------------------------------------------------------------------------
  ! complist: list of comps on this pe
  !----------------------------------------------------------------------------

  ! allow enough room for names of all physical components + coupler,
  ! where each string can be up to (max_inst_name_len+1) characters
  ! long (+1 allows for a space before each name)
  character(len=(seq_comm_namelen+1)*(num_inst_phys+1)) :: complist

  !----------------------------------------------------------------------------
  ! comp_num_<comp>: unique component number for each component type
  !----------------------------------------------------------------------------
  integer, parameter :: comp_num_atm = 1
  integer, parameter :: comp_num_lnd = 2
  integer, parameter :: comp_num_ice = 3
  integer, parameter :: comp_num_ocn = 4
  integer, parameter :: comp_num_glc = 5
  integer, parameter :: comp_num_rof = 6
  integer, parameter :: comp_num_wav = 7
  integer, parameter :: comp_num_esp = 8
  integer, parameter :: comp_num_iac = 9

  !----------------------------------------------------------------------------
  ! Data structures and parameters for rpointer-consistency management.
  !----------------------------------------------------------------------------
  ! The number of components, including the driver. This should be 1 more than
  ! the maximum comp_num_x integer.
  integer, parameter :: rpointer_ncomp = 10
  ! Suffixes x for rpointer.x files.
  character(3), parameter :: rpointer_suffixes(rpointer_ncomp) = &
       ['atm', 'lnd', 'ice', 'ocn', 'glc', 'rof', 'wav', 'esp', 'iac', 'drv']
  ! Wrapper to a clock pointer.
  type, private :: EClockPointer_t
     type (ESMF_Clock), pointer :: ptr
  end type EClockPointer_t
  ! Manager data structure.
  type, private :: RpointerMgr_t
     ! Number of components active.
     integer :: npresent
     ! Program state variable.
     logical :: remove_prev_in_next_call
     ! Component i is present.
     logical :: cpresent(rpointer_ncomp)
     ! Component i's restart alarm rang.
     logical :: rang(rpointer_ncomp)
     ! Component i's clock.
     type (EClockPointer_t) :: clock(rpointer_ncomp)
     ! Verbosity flag
     logical :: verbose
  end type RpointerMgr_t
  ! Manager object.
  type (RpointerMgr_t) :: rpointer_mgr

  !----------------------------------------------------------------------------
  ! misc
  !----------------------------------------------------------------------------

  integer, parameter :: ens1=1         ! use first instance of ensemble only
  integer, parameter :: fix1=1         ! temporary hard-coding to first ensemble, needs to be fixed
  integer :: eai, eli, eoi, eii, egi, eri, ewi, eei, exi, efi, ezi  ! component instance counters

  !----------------------------------------------------------------------------
  ! formats
  !----------------------------------------------------------------------------
  character(*), parameter :: subname = '(cpl7moab_driver)'
  character(*), parameter :: F00 = "('"//subname//" : ', 4A )"
  character(*), parameter :: F0L = "('"//subname//" : ', A, L6 )"
  character(*), parameter :: F01 = "('"//subname//" : ', A, 2i8, 3x, A )"
  character(*), parameter :: F0R = "('"//subname//" : ', A, 2g23.15 )"
  character(*), parameter :: FormatA = '(A,": =============== ", A44,          " ===============")'
  character(*), parameter :: FormatD = '(A,": =============== ", A20,I10.8,I8,6x,   " ===============")'
  character(*), parameter :: FormatR = '(A,": =============== ", A31,F12.3,1x,  " ===============")'
  character(*), parameter :: FormatQ = '(A,": =============== ", A20,2F10.2,4x," ===============")'

#ifdef MOABDEBUG
! allocate to get data frpm moab
  real(r8) ,  private, pointer :: moab_tag_vals(:,:) ! various tags for debug purposes
  integer nvert(3), nvise(3), nbl(3), nsurf(3), nvisBC(3), arrsize, ent_type
  character(100) :: tagname
  type(mct_aVect) , pointer :: a2x_aa => null()
#endif
  real(r8) , pointer :: a2x_ox_tag_vals(:,:)     ! a2x-ox tags (accumulated, pre-mapping)
  real(r8) , pointer :: a2x_ox_new_tag_vals(:,:) ! a2x-ox tags (new, post-mapping)
  integer ::   a2x_ox_size
  !===============================================================================
contains
  !===============================================================================

  !===============================================================================
  !*******************************************************************************
  !===============================================================================

  subroutine cime_pre_init1(esmf_log_option)
    use shr_pio_mod, only : shr_pio_init1, shr_pio_init2
    use seq_comm_mct, only: num_inst_driver
#if defined(MPINIT_WORKAROUND) && (MPINIT_WORKAROUND == 1)
    use iso_c_binding, only: c_int
#endif
#ifndef NO_MPIMOD
    use mpi
#endif
    !----------------------------------------------------------
    !| Initialize MOAB and MPI communicators and IO
    !----------------------------------------------------------

    character(CS), intent(out) :: esmf_log_option    ! For esmf_logfile_kind

    integer, dimension(num_inst_total) :: comp_id, comp_comm, comp_comm_iam
    logical :: comp_iamin(num_inst_total)
    character(len=seq_comm_namelen) :: comp_name(num_inst_total)
    integer :: it
    integer :: driver_comm
    integer :: npes_CPLID
    logical :: verbose_taskmap_output
    character(len=8) :: c_cpl_inst    ! coupler instance number
    character(len=8) :: c_cpl_npes    ! number of pes in coupler

    integer(i8) :: beg_count          ! start time
    integer(i8) :: end_count          ! end time
    integer(i8) :: irtc_rate          ! factor to convert time to seconds

    integer :: tmode ! Thread mode provided by the MPI library

#if defined(MPINIT_WORKAROUND) && (MPINIT_WORKAROUND == 1)
    ! HIP must be initialized before MPI_Init for GPU-aware Cray MPICH. Call the
    ! HIP runtime directly so this works for any component.
    interface
       integer(c_int) function hipInit(flags) bind(C, name="hipInit")
         import :: c_int
         integer(c_int), value :: flags
       end function hipInit
    end interface
#endif

    beg_count = shr_sys_irtc(irtc_rate)

#if defined(MPINIT_WORKAROUND) && (MPINIT_WORKAROUND == 1)
    ierr = hipInit(0_c_int)
#endif
#if defined(MPI_INIT_THREADED)
    call mpi_init_thread(MPI_THREAD_MULTIPLE, tmode, ierr)
#else
    call mpi_init(ierr)
#endif

    call shr_mpi_chkerr(ierr,subname//' mpi_init')

    end_count = shr_sys_irtc(irtc_rate)
    mpi_init_time = real( (end_count-beg_count), r8)/real(irtc_rate, r8)

    call mpi_comm_dup(MPI_COMM_WORLD, global_comm, ierr)
    call shr_mpi_chkerr(ierr,subname//' mpi_comm_dup')

    comp_comm = MPI_COMM_NULL
    time_brun = mpi_wtime()

    !--- Initialize multiple driver instances, if requested ---
    call cime_cpl_init(global_comm, driver_comm, num_inst_driver, driver_id)

    call shr_pio_init1(num_inst_total,NLFileName, driver_comm)

    !--- Initialize communicators, layouts
    !--- Init MOAB
    if (num_inst_driver > 1) then
       call seq_comm_init(global_comm, driver_comm, NLFileName, drv_comm_ID=driver_id)
       write(cpl_inst_tag,'("_",i4.4)') driver_id
    else
       call seq_comm_init(global_comm, driver_comm, NLFileName)
       cpl_inst_tag = ''
    end if

    !--- set task based threading counts ---
    call seq_comm_getinfo(GLOID,pethreads=pethreads_GLOID,iam=iam_GLOID,npes=npes_GLOID)
    call seq_comm_setnthreads(pethreads_GLOID)

    !--- get some general data ---
    it=1
    call seq_comm_getinfo(GLOID,mpicom=mpicom_GLOID,&
         iamroot=iamroot_GLOID,nthreads=nthreads_GLOID)
    if (iamroot_GLOID) output_perf = .true.

    call seq_comm_getinfo(CPLID,mpicom=mpicom_CPLID,&
         iamroot=iamroot_CPLID,npes=npes_CPLID, &
         nthreads=nthreads_CPLID,iam=comp_comm_iam(it))
    if (iamroot_CPLID) output_perf = .true.

    comp_id(it)    = CPLID
    comp_comm(it)  = mpicom_CPLID
    iamin_CPLID    = seq_comm_iamin(CPLID)
    comp_iamin(it) = seq_comm_iamin(comp_id(it))
    comp_name(it)  = seq_comm_name(comp_id(it))

    cpl_rootpe = seq_comm_gloroot(CPLID)
    atm_rootpe = seq_comm_gloroot(ALLATMID)
    lnd_rootpe = seq_comm_gloroot(ALLLNDID)
    ice_rootpe = seq_comm_gloroot(ALLICEID)
    ocn_rootpe = seq_comm_gloroot(ALLOCNID)
    glc_rootpe = seq_comm_gloroot(ALLGLCID)
    rof_rootpe = seq_comm_gloroot(ALLROFID)
    wav_rootpe = seq_comm_gloroot(ALLWAVID)
    iac_rootpe = seq_comm_gloroot(ALLIACID)

    do eai = 1,num_inst_atm
       it=it+1
       comp_id(it)    = ATMID(eai)
       comp_iamin(it) = seq_comm_iamin(comp_id(it))
       comp_name(it)  = seq_comm_name(comp_id(it))
       call seq_comm_getinfo(ATMID(eai), mpicom=comp_comm(it), &
            nthreads=nthreads_ATMID, iam=comp_comm_iam(it))
       if (seq_comm_iamroot(ATMID(eai))) output_perf = .true.
    enddo
    call seq_comm_getinfo(CPLALLATMID, mpicom=mpicom_CPLALLATMID)
    iamin_CPLALLATMID = seq_comm_iamin(CPLALLATMID)

    do eli = 1,num_inst_lnd
       it=it+1
       comp_id(it)    = LNDID(eli)
       comp_iamin(it) = seq_comm_iamin(comp_id(it))
       comp_name(it)  = seq_comm_name(comp_id(it))
       call seq_comm_getinfo(LNDID(eli), mpicom=comp_comm(it), &
            nthreads=nthreads_LNDID, iam=comp_comm_iam(it))
       if (seq_comm_iamroot(LNDID(eli))) output_perf = .true.
    enddo
    call seq_comm_getinfo(CPLALLLNDID, mpicom=mpicom_CPLALLLNDID)
    iamin_CPLALLLNDID = seq_comm_iamin(CPLALLLNDID)

    do eoi = 1,num_inst_ocn
       it=it+1
       comp_id(it)    = OCNID(eoi)
       comp_iamin(it) = seq_comm_iamin(comp_id(it))
       comp_name(it)  = seq_comm_name(comp_id(it))
       call seq_comm_getinfo(OCNID(eoi), mpicom=comp_comm(it), &
            nthreads=nthreads_OCNID, iam=comp_comm_iam(it))
       if (seq_comm_iamroot(OCNID(eoi))) output_perf = .true.
    enddo
    call seq_comm_getinfo(CPLALLOCNID, mpicom=mpicom_CPLALLOCNID)
    iamin_CPLALLOCNID = seq_comm_iamin(CPLALLOCNID)

    do eii = 1,num_inst_ice
       it=it+1
       comp_id(it)    = ICEID(eii)
       comp_iamin(it) = seq_comm_iamin(comp_id(it))
       comp_name(it)  = seq_comm_name(comp_id(it))
       call seq_comm_getinfo(ICEID(eii), mpicom=comp_comm(it), &
            nthreads=nthreads_ICEID, iam=comp_comm_iam(it))
       if (seq_comm_iamroot(ICEID(eii))) output_perf = .true.
    enddo
    call seq_comm_getinfo(CPLALLICEID, mpicom=mpicom_CPLALLICEID)
    iamin_CPLALLICEID = seq_comm_iamin(CPLALLICEID)

    do egi = 1,num_inst_glc
       it=it+1
       comp_id(it)    = GLCID(egi)
       comp_iamin(it) = seq_comm_iamin(comp_id(it))
       comp_name(it)  = seq_comm_name(comp_id(it))
       call seq_comm_getinfo(GLCID(egi), mpicom=comp_comm(it), nthreads=nthreads_GLCID, iam=comp_comm_iam(it))
       if (seq_comm_iamroot(GLCID(egi))) output_perf = .true.
    enddo
    call seq_comm_getinfo(CPLALLGLCID, mpicom=mpicom_CPLALLGLCID)
    iamin_CPLALLGLCID = seq_comm_iamin(CPLALLGLCID)

    do eri = 1,num_inst_rof
       it=it+1
       comp_id(it)    = ROFID(eri)
       comp_iamin(it) = seq_comm_iamin(comp_id(it))
       comp_name(it)  = seq_comm_name(comp_id(it))
       call seq_comm_getinfo(ROFID(eri), mpicom=comp_comm(it), &
            nthreads=nthreads_ROFID, iam=comp_comm_iam(it))
       if (seq_comm_iamroot(ROFID(eri))) output_perf = .true.
    enddo
    call seq_comm_getinfo(CPLALLROFID, mpicom=mpicom_CPLALLROFID)
    iamin_CPLALLROFID = seq_comm_iamin(CPLALLROFID)

    do ewi = 1,num_inst_wav
       it=it+1
       comp_id(it)    = WAVID(ewi)
       comp_iamin(it) = seq_comm_iamin(comp_id(it))
       comp_name(it)  = seq_comm_name(comp_id(it))
       call seq_comm_getinfo(WAVID(ewi), mpicom=comp_comm(it), &
            nthreads=nthreads_WAVID, iam=comp_comm_iam(it))
       if (seq_comm_iamroot(WAVID(ewi))) output_perf = .true.
    enddo
    call seq_comm_getinfo(CPLALLWAVID, mpicom=mpicom_CPLALLWAVID)
    iamin_CPLALLWAVID = seq_comm_iamin(CPLALLWAVID)

    ! IAC mods
    do ezi = 1,num_inst_iac
       it=it+1
       comp_id(it)    = IACID(ezi)
       comp_iamin(it) = seq_comm_iamin(comp_id(it))
       comp_name(it)  = seq_comm_name(comp_id(it))
       call seq_comm_getinfo(IACID(ezi), mpicom=comp_comm(it), &
            nthreads=nthreads_IACID, iam=comp_comm_iam(it))
       if (seq_comm_iamin(IACID(ezi))) then
          complist = trim(complist)//' '//trim(seq_comm_name(IACID(ezi)))
       endif
       if (seq_comm_iamroot(IACID(ezi))) output_perf = .true.
    enddo
    call seq_comm_getinfo(CPLALLIACID, mpicom=mpicom_CPLALLIACID)
    iamin_CPLALLIACID = seq_comm_iamin(CPLALLIACID)

   do eei = 1,num_inst_esp
       it=it+1
       comp_id(it)    = ESPID(eei)
       comp_iamin(it) = seq_comm_iamin(comp_id(it))
       comp_name(it)  = seq_comm_name(comp_id(it))
       call seq_comm_getinfo(ESPID(eei), mpicom=comp_comm(it), &
            nthreads=nthreads_ESPID, iam=comp_comm_iam(it))
    enddo
    ! ESP components do not use the coupler (they are 'external')

    !----------------------------------------------------------
    !| Set logging parameters both for shr code and locally
    !----------------------------------------------------------

    if (iamroot_CPLID) then
       inquire(file='cpl_modelio.nml'//trim(cpl_inst_tag),exist=exists)
       if (exists) then
          logunit = shr_file_getUnit()
          call shr_file_setIO('cpl_modelio.nml'//trim(cpl_inst_tag),logunit)
          call shr_file_setLogUnit(logunit)
          loglevel = 1
          call shr_file_setLogLevel(loglevel)
       endif
    else
       loglevel = 0
       call shr_file_setLogLevel(loglevel)
    endif

    !----------------------------------------------------------
    !| Output task-to-node mapping data for coupler
    !----------------------------------------------------------

    if (info_taskmap_comp > 0) then
       ! Identify SMP nodes and process/SMP mapping for the coupler.
       ! (Assume that processor names are SMP node names on SMP clusters.)

       if (iamin_CPLID) then

          if (info_taskmap_comp == 1) then
            verbose_taskmap_output = .false.
          else
            verbose_taskmap_output = .true.
          endif

          write(c_cpl_inst,'(i8)') num_inst_driver

          if (iamroot_CPLID) then
             write(c_cpl_npes,'(i8)') npes_CPLID
             write(logunit,'(3A)') trim(adjustl(c_cpl_npes)), &
                                   ' pes participating in computation of CPL instance #', &
                                   trim(adjustl(c_cpl_inst))
             call shr_sys_flush(logunit)
          endif

          call t_startf("shr_taskmap_write")
          call shr_taskmap_write(logunit, mpicom_CPLID,                &
                                 'CPL #'//trim(adjustl(c_cpl_inst)),   &
                                 verbose=verbose_taskmap_output        )
          call t_stopf("shr_taskmap_write")

       endif

    endif

    !----------------------------------------------------------
    ! Log info about the environment settings
    !----------------------------------------------------------

    if (iamroot_CPLID) then
       write(logunit,'(2A)') subname,' Using esmf_wrf_timemgr'
       write(logunit,'(2A)') subname,' CPL7-MOAB interface is set'
       if (num_inst_driver > 1) then
            write(logunit,'(2A,I0,A)') subname,' driver-moab does not yet support multi-driver'
            call shr_sys_abort( subname//':: Multi-driver not supported')
       endif
    endif

    !----------------------------------------------------------
    ! Read ESMF namelist settings
    !----------------------------------------------------------
    call cime_esmf_readnl(NLFileName, mpicom_GLOID, esmf_log_option)

    !
    !  When using io servers (pio_async_interface=.true.) the server tasks do not return from
    !  shr_pio_init2
    !
    call shr_pio_init2(comp_id,comp_name,comp_iamin,comp_comm,comp_comm_iam)

  end subroutine cime_pre_init1

  !===============================================================================

  subroutine cime_esmf_readnl(NLFileName, mpicom, esmf_logfile_kind)
     use shr_file_mod, only: shr_file_getUnit, shr_file_freeUnit

     character(len=*),  intent(in)  :: NLFileName
     integer,           intent(in)  :: mpicom
     character(len=CS), intent(out) :: esmf_logfile_kind

     integer                     :: ierr   ! I/O error code
     integer                     :: unitn  ! Namelist unit number to read
     integer                     :: rank
     character(len=*), parameter :: subname = '(esmf_readnl) '

     namelist /esmf_inparm/ esmf_logfile_kind

     esmf_logfile_kind = 'ESMF_LOGKIND_NONE'
     call mpi_comm_rank(mpicom, rank, ierr)

     !-------------------------------------------------------------------------
     ! Read in namelist
     !-------------------------------------------------------------------------
     if (rank == 0) then
        unitn = shr_file_getUnit()
        write(logunit,"(A)") subname,' read esmf_inparm namelist from: '//trim(NLFileName)
        open(unitn, file=trim(NLFileName), status='old')
        ierr = 1
        do while( ierr /= 0 )
           read(unitn, nml=esmf_inparm, iostat=ierr)
           if (ierr < 0) then
              call shr_sys_abort( subname//':: namelist read returns an'// &
                   ' end of file or end of record condition' )
           end if
        end do
        close(unitn)
        call shr_file_freeUnit(unitn)
     end if

     call mpi_bcast(esmf_logfile_kind, CS, MPI_CHARACTER, 0, mpicom, ierr)

   end subroutine cime_esmf_readnl

  !===============================================================================
  !*******************************************************************************
  !===============================================================================

  subroutine cime_pre_init2()
    use seq_comm_mct, only: num_inst_driver
    use pio, only : file_desc_t, pio_closefile, pio_file_is_open
    use shr_const_mod, only: shr_const_tkfrz, shr_const_tktrip, &
         shr_const_mwwv, shr_const_mwdair
    use shr_wv_sat_mod, only: shr_wv_sat_set_default, shr_wv_sat_init, &
         ShrWVSatTableSpec, shr_wv_sat_make_tables

    type(file_desc_t) :: pioid
    integer :: maxthreads
    integer :: trace_driver_instance

    character(CS) :: wv_sat_scheme
    real(r8) :: wv_sat_transition_start
    logical :: wv_sat_use_tables
    real(r8) :: wv_sat_table_spacing
    character(CL) :: errstring

    type(ShrWVSatTableSpec) :: liquid_spec, ice_spec, mixed_spec

    real(r8), parameter :: epsilo = shr_const_mwwv/shr_const_mwdair

    logical :: bfbflag !.true. if bfbflag is true
    integer(i8) :: beg_count          ! start time
    integer(i8) :: end_count          ! end time
    integer(i8) :: irtc_rate          ! factor to convert time to seconds
    logical :: nlmaps_atm2srf_conserve
    character(nlmaps_exclude_nchar) :: nlmaps_exclude_fields(nlmaps_exclude_max_number)

    !----------------------------------------------------------
    !| Timer initialization (has to be after mpi init)
    !----------------------------------------------------------

    maxthreads = max(nthreads_GLOID,nthreads_CPLID,nthreads_ATMID, &
         nthreads_LNDID,nthreads_ICEID,nthreads_OCNID,nthreads_GLCID, &
         nthreads_ROFID, nthreads_WAVID, nthreads_ESPID, nthreads_IACID, &
         pethreads_GLOID )
    call t_initf(NLFileName, LogPrint=.true., mpicom=mpicom_GLOID, &
         MasterTask=iamroot_GLOID,MaxThreads=maxthreads)
    trace_driver_instance = 1
    if (num_inst_driver > 1) trace_driver_instance = driver_id
    call driver_trace_initialize(NLFileName, mpicom_GLOID, trace_driver_instance, logunit)

    !----------------------------------------------------------
    !| Record timer parent/child relationships for what has
    !  occurred previously. CPL:INIT timer is stopped in
    !  cime_driver.
    !----------------------------------------------------------
    call t_startf('CPL:INIT')
    call t_adj_detailf(+1)

    call t_startf('CPL:cime_pre_init1')
    call t_startstop_valsf('CPL:mpi_init', walltime=mpi_init_time)
    call t_stopf('CPL:cime_pre_init1')

    call t_startf('CPL:ESMF_Initialize')
    call t_stopf('CPL:ESMF_Initialize')

    call t_startf('CPL:cime_pre_init2')
    beg_count = shr_sys_irtc(irtc_rate)

    if (iamin_CPLID) then
       call seq_io_cpl_init()
    endif

    !----------------------------------------------------------
    !| Memory test
    !----------------------------------------------------------

    !mt   call shr_mem_init(prt=.true.)
    call shr_mem_init(prt=iamroot_CPLID)

    !----------------------------------------------------------
    !| Prepare consistent rpointer.x files
    !----------------------------------------------------------
    ! This call must be made before the seq_infodata_init call below to make
    ! rpointer.drv consistent.
    call rpointer_prepare_restart()

    !----------------------------------------------------------
    !| Initialize infodata
    !----------------------------------------------------------

    call t_startf('CPL:seq_infodata_init')
    if (len_trim(cpl_inst_tag) > 0) then
       call seq_infodata_init(infodata,nlfilename, GLOID, pioid, &
            cpl_tag=cpl_inst_tag)
    else
       call seq_infodata_init(infodata,nlfilename, GLOID, pioid)
    end if
    call t_stopf('CPL:seq_infodata_init')

    call seq_infodata_GetData(infodata, cime_model=cime_model)

    !----------------------------------------------------------
    ! Read shr_flux  namelist settings
    !----------------------------------------------------------
    call seq_flux_readnl_mct(nlfilename, CPLID)

    !----------------------------------------------------------
    ! Print Model heading and copyright message
    !----------------------------------------------------------

    if (iamroot_CPLID) call cime_printlogheader()

    !----------------------------------------------------------
    !| Initialize coupled fields (depends on infodata)
    !----------------------------------------------------------

    ! MOAB  declare fldname_ext for moab extensions
    call seq_flds_set(nlfilename, GLOID, infodata)

    !----------------------------------------------------------
    !| Obtain infodata info
    !----------------------------------------------------------

    call seq_infodata_GetData(infodata, &
         info_debug=info_debug)

    if (info_debug > 1 .and. iamroot_CPLID) then
       write(logunit,*) ' '
       write(logunit,'(2A)') 'Status of infodata after seq_infodata_init'
       call seq_infodata_print( infodata )
       write(logunit,*) ' '
    endif

    call seq_infodata_GetData(infodata             , &
         read_restart=read_restart                 , &
         restart_file=rest_file                    , &
         timing_dir=timing_dir                     , &
         tchkpt_dir=tchkpt_dir                     , &
         info_debug=info_debug                     , &
         atm_present=atm_present                   , &
         lnd_present=lnd_present                   , &
         ice_present=ice_present                   , &
         ocn_present=ocn_present                   , &
         glc_present=glc_present                   , &
         rof_present=rof_present                   , &
         wav_present=wav_present                   , &
         esp_present=esp_present                   , &
         iac_present=iac_present                   , &
         single_column=single_column               , &
         scm_multcols=scm_multcols                 , &
         scm_nx=scm_nx                             , &
         scm_ny=scm_ny                             , &
         aqua_planet=aqua_planet                   , &
         cpl_seq_option=cpl_seq_option             , &
         cpl_compute_maps_online=cpl_compute_maps_online, &
         drv_threading=drv_threading               , &
         do_histinit=do_histinit                   , &
         do_budgets=do_budgets                     , &
         do_bgc_budgets=do_bgc_budgets             , &
         budget_inst=budget_inst                   , &
         budget_daily=budget_daily                 , &
         budget_month=budget_month                 , &
         budget_ann=budget_ann                     , &
         budget_ltann=budget_ltann                 , &
         budget_ltend=budget_ltend                 , &
         histaux_a2x=do_hist_a2x                   , &
         histaux_a2x1hri=do_hist_a2x1hri           , &
         histaux_a2x1hr=do_hist_a2x1hr             , &
         histaux_a2x3hr =do_hist_a2x3hr            , &
         histaux_a2x3hrp=do_hist_a2x3hrp           , &
         histaux_a2x24hr=do_hist_a2x24hr           , &
         histaux_l2x=do_hist_l2x                   , &
         histaux_l2x1yrg=do_hist_l2x1yrg           , &
         histaux_r2x=do_hist_r2x                   , &
         histaux_z2x=do_hist_z2x                   , &
         run_barriers=run_barriers                 , &
         mct_usealltoall=mct_usealltoall           , &
         mct_usevector=mct_usevector               , &
         aoflux_grid=aoflux_grid                   , &
         vect_map=vect_map                         , &
         atm_gnam=atm_gnam                         , &
         lnd_gnam=lnd_gnam                         , &
         ocn_gnam=ocn_gnam                         , &
         ice_gnam=ice_gnam                         , &
         rof_gnam=rof_gnam                         , &
         glc_gnam=glc_gnam                         , &
         wav_gnam=wav_gnam                         , &
         iac_gnam=iac_gnam                         , &
         tfreeze_option = tfreeze_option           , &
         cpl_decomp=seq_mctext_decomp              , &
         shr_map_dopole=shr_map_dopole             , &
         wall_time_limit=wall_time_limit           , &
         force_stop_at=force_stop_at               , &
         reprosum_use_ddpdd=reprosum_use_ddpdd     , &
         reprosum_allow_infnan=reprosum_allow_infnan, &
         reprosum_diffmax=reprosum_diffmax         , &
         reprosum_recompute=reprosum_recompute     , &
         max_cplstep_time=max_cplstep_time         , &
         nlmaps_atm2srf_conserve=nlmaps_atm2srf_conserve, &
         nlmaps_exclude_fields=nlmaps_exclude_fields)

    ! above - cpl_decomp is set to pass the cpl_decomp value to seq_mctext_decomp
    ! (via a use statement)

    call shr_map_setDopole(shr_map_dopole)

    call shr_reprosum_setopts(&
         repro_sum_use_ddpdd_in    = reprosum_use_ddpdd, &
         repro_sum_allow_infnan_in = reprosum_allow_infnan, &
         repro_sum_rel_diff_max_in = reprosum_diffmax, &
         repro_sum_recompute_in    = reprosum_recompute)

    call seq_nlmap_setopts(nlmaps_exclude_fields_in = nlmaps_exclude_fields, &
         nlmaps_atm2srf_conserve_in = nlmaps_atm2srf_conserve)

    ! Check cpl_seq_option

    if (trim(cpl_seq_option) /= 'CESM1_MOD' .and. &
        trim(cpl_seq_option) /= 'CESM1_MOD_TIGHT' .and. &
        trim(cpl_seq_option) /= 'RASM_OPTION1' .and. &
        trim(cpl_seq_option) /= 'RASM_OPTION2') then
       call shr_sys_abort(subname//' invalid cpl_seq_option = '//trim(cpl_seq_option))
    endif

    !----------------------------------------------------------
    !| Test Threading Setup in driver
    !  happens to be valid on all pes for all IDs
    !----------------------------------------------------------

    if (drv_threading) then
       if (iamroot_GLOID) write(logunit,*) ' '
       if (iamroot_GLOID) write(logunit,'(2A)    ') subname,' Test Threading in driver'
       call seq_comm_setnthreads(nthreads_GLOID)
       if (iamroot_GLOID) write(logunit,'(2A,2I4)') subname,'    nthreads_GLOID = ',&
            nthreads_GLOID,seq_comm_getnthreads()
       call seq_comm_setnthreads(nthreads_CPLID)
       if (iamroot_GLOID) write(logunit,'(2A,2I4)') subname,'    nthreads_CPLID = ',&
            nthreads_CPLID,seq_comm_getnthreads()
       call seq_comm_setnthreads(nthreads_ATMID)
       if (iamroot_GLOID) write(logunit,'(2A,2I4)') subname,'    nthreads_ATMID = ',&
            nthreads_ATMID,seq_comm_getnthreads()
       call seq_comm_setnthreads(nthreads_LNDID)
       if (iamroot_GLOID) write(logunit,'(2A,2I4)') subname,'    nthreads_LNDID = ',&
            nthreads_LNDID,seq_comm_getnthreads()
       call seq_comm_setnthreads(nthreads_OCNID)
       if (iamroot_GLOID) write(logunit,'(2A,2I4)') subname,'    nthreads_OCNID = ',&
            nthreads_OCNID,seq_comm_getnthreads()
       call seq_comm_setnthreads(nthreads_ICEID)
       if (iamroot_GLOID) write(logunit,'(2A,2I4)') subname,'    nthreads_ICEID = ',&
            nthreads_ICEID,seq_comm_getnthreads()
       call seq_comm_setnthreads(nthreads_GLCID)
       if (iamroot_GLOID) write(logunit,'(2A,2I4)') subname,'    nthreads_GLCID = ',&
            nthreads_GLCID,seq_comm_getnthreads()
       call seq_comm_setnthreads(nthreads_ROFID)
       if (iamroot_GLOID) write(logunit,'(2A,2I4)') subname,'    nthreads_ROFID = ',&
            nthreads_ROFID,seq_comm_getnthreads()
       call seq_comm_setnthreads(nthreads_WAVID)
       if (iamroot_GLOID) write(logunit,'(2A,2I4)') subname,'    nthreads_WAVID = ',&
            nthreads_WAVID,seq_comm_getnthreads()
       call seq_comm_setnthreads(nthreads_ESPID)
       if (iamroot_GLOID) write(logunit,'(2A,2I4)') subname,'    nthreads_ESPID = ',&
            nthreads_ESPID,seq_comm_getnthreads()
       call seq_comm_setnthreads(nthreads_IACID)
       if (iamroot_GLOID) write(logunit,'(2A,2I4)') subname,'    nthreads_IACID = ',&
            nthreads_IACID,seq_comm_getnthreads()
       if (iamroot_GLOID) write(logunit,*) ' '

       call seq_comm_setnthreads(nthreads_GLOID)
    endif

    !----------------------------------------------------------
    !| Initialize time manager
    !----------------------------------------------------------

    call t_startf('CPL:seq_timemgr_clockInit')
    call seq_timemgr_clockInit(seq_SyncClock, nlfilename, &
         read_restart, rest_file, pioid, mpicom_gloid,           &
         EClock_d, EClock_a, EClock_l, EClock_o,          &
         EClock_i, Eclock_g, Eclock_r, Eclock_w, Eclock_e, &
         EClock_z)
    call t_stopf('CPL:seq_timemgr_clockInit')
    if (driver_trace_enabled()) then
       call seq_timemgr_EClockGetData(EClock_d, curr_ymd=ymd, curr_tod=tod)
       call driver_trace_clock(ymd, tod)
    endif

    if (iamroot_CPLID) then
       call seq_timemgr_clockPrint(seq_SyncClock)
    endif

    !----------------------------------------------------------
    !| Initialize infodata items which need the clocks
    !----------------------------------------------------------
    call seq_infodata_init2(infodata, GLOID)

    call seq_infodata_getData(infodata,   &
         orb_iyear=orb_iyear,             &
         orb_iyear_align=orb_iyear_align, &
         orb_mode=orb_mode)

    !----------------------------------------------------------
    ! Initialize freezing point calculation for all components
    !----------------------------------------------------------

    call shr_frz_freezetemp_init(tfreeze_option, iamroot_GLOID)

    !----------------------------------------------------------
    ! Initialize orbital params
    !----------------------------------------------------------

    if (trim(orb_mode) == trim(seq_infodata_orb_variable_year)) then
       call seq_timemgr_EClockGetData( EClock_d, curr_ymd=ymd)

       call shr_cal_date2ymd(ymd,year,month,day)
       orb_cyear = orb_iyear + (year - orb_iyear_align)

       call shr_orb_params(orb_cyear, orb_eccen, orb_obliq, orb_mvelp, &
            orb_obliqr, orb_lambm0, orb_mvelpp, iamroot_CPLID)

       call seq_infodata_putData(infodata, &
            orb_eccen=orb_eccen,           &
            orb_obliqr=orb_obliqr,         &
            orb_lambm0=orb_lambm0,         &
            orb_mvelpp=orb_mvelpp)
    endif

    !----------------------------------------------------------
    ! Initialize satvap table
    !----------------------------------------------------------

    call seq_infodata_getData(infodata,                   &
         wv_sat_scheme=wv_sat_scheme,                     &
         wv_sat_transition_start=wv_sat_transition_start, &
         wv_sat_use_tables=wv_sat_use_tables,             &
         wv_sat_table_spacing=wv_sat_table_spacing)

    if (.not. shr_wv_sat_set_default(wv_sat_scheme)) then
       call shr_sys_abort('Invalid wv_sat_scheme.')
    end if

    call shr_wv_sat_init(shr_const_tkfrz, shr_const_tktrip, &
         wv_sat_transition_start, epsilo, errstring)

    if (errstring /= "") then
       call shr_sys_abort('shr_wv_sat_init: '//trim(errstring))
    end if

    ! The below produces internal lookup tables in the range 175-374K for
    ! liquid water, and 125-274K for ice, with a resolution set by the
    ! option wv_sat_table_spacing.
    ! In theory these ranges could be specified in the namelist, but in
    ! practice users will want to change them *very* rarely if ever, which
    ! is why only the spacing is in the namelist.
    if (wv_sat_use_tables) then
       liquid_spec = ShrWVSatTableSpec(ceiling(200._r8/wv_sat_table_spacing), &
            175._r8, wv_sat_table_spacing)
       ice_spec = ShrWVSatTableSpec(ceiling(150._r8/wv_sat_table_spacing), &
            125._r8, wv_sat_table_spacing)
       mixed_spec = ShrWVSatTableSpec(ceiling(250._r8/wv_sat_table_spacing), &
            125._r8, wv_sat_table_spacing)
       call shr_wv_sat_make_tables(liquid_spec, ice_spec, mixed_spec)
    end if

    call seq_infodata_putData(infodata, &
         atm_phase=1,                   &
         lnd_phase=1,                   &
         ocn_phase=1,                   &
         ice_phase=1,                   &
         glc_phase=1,                   &
         wav_phase=1,                   &
         iac_phase=1,                   &
         esp_phase=1)

    !----------------------------------------------------------
    !| Set aqua_planet and single_column flags
    !  If in single column mode, overwrite flags according to focndomain file
    !  in ocn_in namelist. SCAM can reset the "present" flags for lnd,
    !  ocn, ice, rof, and flood.
    !----------------------------------------------------------

    if (.not.aqua_planet .and. single_column) then
       call seq_infodata_getData( infodata, &
            scmlon=scmlon, scmlat=scmlat)

       call seq_comm_getinfo(OCNID(ens1), mpicom=mpicom_OCNID)

       call shr_scam_checkSurface(scmlon, scmlat, &
            scm_multcols,scm_nx,scm_ny,           &
            OCNID(ens1), mpicom_OCNID,            &
            lnd_present=lnd_present,              &
            ocn_present=ocn_present,              &
            ice_present=ice_present,              &
            rof_present=rof_present,              &
            flood_present=flood_present,          &
            rofice_present=rofice_present,        &
            iac_present=iac_present)

       call seq_infodata_putData(infodata,  &
            lnd_present=lnd_present,        &
            ocn_present=ocn_present,        &
            ice_present=ice_present,        &
            rof_present=rof_present,        &
            flood_present=flood_present,    &
            rofice_present=rofice_present,  &
            iac_present=iac_present)
    endif
    if(PIO_FILE_IS_OPEN(pioid)) then
       call pio_closefile(pioid)
    endif

    !Print BFBFLAG value in the log file
    if (iamroot_CPLID) then
       call seq_infodata_GetData(infodata, bfbflag=bfbflag)
       write(logunit,'(2A,L4)') subname,'BFBFLAG is:',bfbflag
    endif


    call t_stopf('CPL:cime_pre_init2')

    ! CPL:cime_pre_init2 timer elapsed time will be double counted
    ! in cime_driver. Recording time spent in timer using shr_sys_irtc
    ! so that this can be adjusted. Count is started inside the t_startf
    ! call and stopped outside the t_stopf call to approximate the portion
    ! of the cost of the two clocks in t_startf/t_stopf that is captured
    ! by the cime_pre_init2 timer.
    end_count = shr_sys_irtc(irtc_rate)
    cime_pre_init2_lb = real( (end_count-beg_count), r8)/real(irtc_rate, r8)

    call t_adj_detailf(-1)
    ! Remember: CPL:INIT timer is still running, and needs to be stopped
    ! in cime_driver.F90.

  end subroutine cime_pre_init2

  !===============================================================================
  !*******************************************************************************
  !===============================================================================

  subroutine cime_init()
    use seq_flds_mod , only : seq_flds_x2a_fields, seq_flds_a2x_fields, seq_flds_l2x_fields, &
     seq_flds_o2x_fields, seq_flds_r2x_fields, seq_flds_i2x_fields
    use seq_flds_mod , only : seq_flds_g2x_fluxes, seq_flds_g2x_fields
    use seq_comm_mct , only :  mphaid, mbaxid, mlnid, mblxid,  mrofid, mbrxid, mpoid, mboxid,  mpsiid, mbixid
    use seq_comm_mct , only :  mbglid, mbgxid
    use seq_comm_mct,        only: num_moab_exports  ! used to count the steps for moab files

    integer :: nfields, numpts
    type(mct_list) :: temp_list
    type(seq_map), pointer :: mapper_lcl

103 format( 5A )
104 format( A, i10.8, i8)

  !-----------------------------------------------------------------------------
  !| Component Initialization
  !  Note that within each component initialization, the relevant x_present flag
  !  part of CIMEInit can be modified
  !  By default, all these flags are set to true
  !  The atm can reset the lnd_present, ice_present and ocn_present flags based
  !  on aqua_planet, ideal_phys and adiabatic modes
  !  The stub components will reset the present flags to false, all other
  !  components will set them to true for the purposes of symmetry
  !-----------------------------------------------------------------------------

    call t_startf('CPL:cime_init')
    call t_adj_detailf(+1)

    call t_startf('CPL:init_comps')
    if (iamroot_CPLID )then
       write(logunit,*) ' '
       write(logunit,F00) 'Initialize each component: atm, lnd, rof, ocn, ice, glc, wav, esp, iac'
       call shr_sys_flush(logunit)
    endif

   !---------------------------------------------------------------------------------------
   !  Initialize the comp data type for each model.  Valid on all processors across driver.
   !  includes allocation, but not definition, of pointers for gsmap, domain and cdata_cc
   !---------------------------------------------------------------------------------------

    call t_startf('CPL:comp_init_pre_all')
    call component_init_pre(atm, ATMID, CPLATMID, CPLALLATMID, infodata, ntype='atm')
    call component_init_pre(lnd, LNDID, CPLLNDID, CPLALLLNDID, infodata, ntype='lnd')
    call component_init_pre(rof, ROFID, CPLROFID, CPLALLROFID, infodata, ntype='rof')
    call component_init_pre(ocn, OCNID, CPLOCNID, CPLALLOCNID, infodata, ntype='ocn')
    call component_init_pre(ice, ICEID, CPLICEID, CPLALLICEID, infodata, ntype='ice')
    call component_init_pre(glc, GLCID, CPLGLCID, CPLALLGLCID, infodata, ntype='glc')
    call component_init_pre(wav, WAVID, CPLWAVID, CPLALLWAVID, infodata, ntype='wav')
    call component_init_pre(esp, ESPID, CPLESPID, CPLALLESPID, infodata, ntype='esp')
    call component_init_pre(iac, IACID, CPLIACID, CPLALLIACID, infodata, ntype='iac')

    call t_stopf('CPL:comp_init_pre_all')

   !---------------------------------------------------------------------------------------
   ! Initialize components including domain/grid info.
   !  If processor has cpl or model: Do a cpl2mod_init infodata exchange
   !  Initialize pointers to the main _cc attribute vectors in comp datatype
   !  If the model is active on this processor
   !     Call init method for each model
   !       initialize GsMap, Avs (attributes and size) in comp struct
   !       initialize comp%domain and fill it with GlobGridNum, lat, lon, area, mask, frac
   !       MOAB  component app registered, mesh created, tags defined (mesh and data), areas set
   !  If processor has cpl or model: Do an mod2cpl_init infodata exchange
   !  If processor has model: Copy area to aream for now.
   !---------------------------------------------------------------------------------------
    call t_startf('CPL:comp_init_cc_atm')
    call t_adj_detailf(+2)

    call t_startf('CPL:comp_init_cc_iac')
    call t_adj_detailf(+2)
    call component_init_cc(Eclock_z, iac, iac_init, infodata, NLFilename)
    call t_adj_detailf(-2)
    call t_stopf('CPL:comp_init_cc_iac')

    call component_init_cc(Eclock_a, atm, atm_init, infodata, NLFilename)
    call t_adj_detailf(-2)
    call t_stopf('CPL:comp_init_cc_atm')

    call t_startf('CPL:comp_init_cc_lnd')
    call t_adj_detailf(+2)
    call component_init_cc(Eclock_l, lnd, lnd_init, infodata, NLFilename)
    call t_adj_detailf(-2)
    call t_stopf('CPL:comp_init_cc_lnd')

    call t_startf('CPL:comp_init_cc_rof')
    call t_adj_detailf(+2)
    call component_init_cc(Eclock_r, rof, rof_init, infodata, NLFilename)
    call t_adj_detailf(-2)
    call t_stopf('CPL:comp_init_cc_rof')

    call t_startf('CPL:comp_init_cc_ocn')
    call t_adj_detailf(+2)
    call component_init_cc(Eclock_o, ocn, ocn_init, infodata, NLFilename)
    call t_adj_detailf(-2)
    call t_stopf('CPL:comp_init_cc_ocn')

    call t_startf('CPL:comp_init_cc_ice')
    call t_adj_detailf(+2)
    call component_init_cc(Eclock_i, ice, ice_init, infodata, NLFilename)
    call t_adj_detailf(-2)
    call t_stopf('CPL:comp_init_cc_ice')

    call t_startf('CPL:comp_init_cc_glc')
    call t_adj_detailf(+2)
    call component_init_cc(Eclock_g, glc, glc_init, infodata, NLFilename)
    call t_adj_detailf(-2)
    call t_stopf('CPL:comp_init_cc_glc')

    call t_startf('CPL:comp_init_cc_wav')
    call t_adj_detailf(+2)
    call component_init_cc(Eclock_w, wav, wav_init, infodata, NLFilename)
    call t_adj_detailf(-2)
    call t_stopf('CPL:comp_init_cc_wav')

    call t_startf('CPL:comp_init_cc_esp')
    call t_adj_detailf(+2)
    call component_init_cc(Eclock_e, esp, esp_init, infodata, NLFilename)
    call t_adj_detailf(-2)
    call t_stopf('CPL:comp_init_cc_esp')


   !---------------------------------------------------------------------------------------
   ! Initialize coupler-component data
   !  if processor has cpl or model
   !    call call cplcomp_moab_Init and use infodata
   !       on component, send mesh (except lnd and rof).
   !       on coupler, register coupler version
   !         of app and receive mesh (except lnd and rof). The initial CommGraph is computed as part of
   !         send/receive of the mesh.
   !       for lnd and rof, read the mesh on coupler side from file and
   !         compute CommGraph between component (just a point cloud) and coupler version (full mesh)
   !       define c2x, x2c, domain tags
   !       Fill domain info from component using component_exch_moab
   !---------------------------------------------------------------------------------------
    call t_startf('CPL:comp_init_cx_all')
    call t_adj_detailf(+2)
    call component_init_cx(iac, infodata)
    call component_init_cx(atm, infodata)
    call component_init_cx(lnd, infodata)
    call component_init_cx(rof, infodata)
    call component_init_cx(ocn, infodata)
    call component_init_cx(ice, infodata)
    call component_init_cx(glc, infodata)
    call component_init_cx(wav, infodata)
    call t_adj_detailf(-2)
    call t_stopf('CPL:comp_init_cx_all')

   !---------------------------------------------------------------------------------------
   ! Determine complist (list of comps for each id)
   ! Build complist string that will be output later.
   !---------------------------------------------------------------------------------------

    call t_startf('CPL:comp_list_all')
    call t_adj_detailf(+2)
    complist = " "
    if (iamin_CPLID) complist = trim(complist)//' cpl'

    do eai = 1,num_inst_atm
       iamin_ID = component_get_iamin_compid(atm(eai))
       if (iamin_ID) then
          compname = component_get_name(atm(eai))
          complist = trim(complist)//' '//trim(compname)
       endif
    enddo
    do eli = 1,num_inst_lnd
       iamin_ID = component_get_iamin_compid(lnd(eli))
       if (iamin_ID) then
          compname = component_get_name(lnd(eli))
          complist = trim(complist)//' '//trim(compname)
       endif
    enddo
    do eii = 1,num_inst_ice
       iamin_ID = component_get_iamin_compid(ice(eii))
       if (iamin_ID) then
          compname = component_get_name(ice(eii))
          complist = trim(complist)//' '//trim(compname)
       endif
    enddo
    do eoi = 1,num_inst_ocn
       iamin_ID = component_get_iamin_compid(ocn(eoi))
       if (iamin_ID) then
          compname = component_get_name(ocn(eoi))
          complist = trim(complist)//' '//trim(compname)
       endif
    enddo
    do egi = 1,num_inst_glc
       iamin_ID = component_get_iamin_compid(glc(egi))
       if (iamin_ID) then
          compname = component_get_name(glc(egi))
          complist = trim(complist)//' '//trim(compname)
       endif
    enddo
    do eri = 1,num_inst_rof
       iamin_ID = component_get_iamin_compid(rof(eri))
       if (iamin_ID) then
          compname = component_get_name(rof(eri))
          complist = trim(complist)//' '//trim(compname)
       endif
    enddo
    do ewi = 1,num_inst_wav
       iamin_ID = component_get_iamin_compid(wav(ewi))
       if (iamin_ID) then
          compname = component_get_name(wav(ewi))
          complist = trim(complist)//' '//trim(compname)
       endif
    enddo

    do ezi = 1,num_inst_iac
       iamin_ID = component_get_iamin_compid(iac(ezi))
       if (iamin_ID) then
          compname = component_get_name(iac(ezi))
          complist = trim(complist)//' '//trim(compname)
       endif
    enddo

    do eei = 1,num_inst_esp
       iamin_ID = component_get_iamin_compid(esp(eei))
       if (iamin_ID) then
          compname = component_get_name(esp(eei))
          complist = trim(complist)//' '//trim(compname)
       endif
    enddo

    call t_adj_detailf(-2)
    call t_stopf('CPL:comp_list_all')

    call t_stopf('CPL:init_comps')

    !----------------------------------------------------------
    !| Determine coupling interactions based on present and prognostic flags
    !----------------------------------------------------------

    if (iamin_CPLALLATMID) call seq_infodata_exchange(infodata,CPLALLATMID,'cpl2atm_init')
    if (iamin_CPLALLLNDID) call seq_infodata_exchange(infodata,CPLALLLNDID,'cpl2lnd_init')
    if (iamin_CPLALLOCNID) call seq_infodata_exchange(infodata,CPLALLOCNID,'cpl2ocn_init')
    if (iamin_CPLALLICEID) call seq_infodata_exchange(infodata,CPLALLICEID,'cpl2ice_init')
    if (iamin_CPLALLGLCID) call seq_infodata_exchange(infodata,CPLALLGLCID,'cpl2glc_init')
    if (iamin_CPLALLROFID) call seq_infodata_exchange(infodata,CPLALLROFID,'cpl2rof_init')
    if (iamin_CPLALLWAVID) call seq_infodata_exchange(infodata,CPLALLWAVID,'cpl2wav_init')
    if (iamin_CPLALLIACID) call seq_infodata_exchange(infodata,CPLALLIACID,'cpl2iac_init')

    if (iamroot_CPLID) then
       write(logunit,F00) 'Determine final settings for presence of surface components'
       call shr_sys_flush(logunit)
    endif

    call seq_infodata_getData(infodata,         &
         atm_present=atm_present,               &
         lnd_present=lnd_present,               &
         ice_present=ice_present,               &
         ocn_present=ocn_present,               &
         glc_present=glc_present,               &
         glclnd_present=glclnd_present,         &
         glcocn_present=glcocn_present,         &
         glcice_present=glcice_present,         &
         rof_present=rof_present,               &
         rofice_present=rofice_present,         &
         wav_present=wav_present,               &
         iac_present=iac_present,               &
         esp_present=esp_present,               &
         flood_present=flood_present,           &
         atm_prognostic=atm_prognostic,         &
         lnd_prognostic=lnd_prognostic,         &
         ice_prognostic=ice_prognostic,         &
         iceberg_prognostic=iceberg_prognostic, &
         ocn_prognostic=ocn_prognostic,         &
         ocnrof_prognostic=ocnrof_prognostic,   &
         ocn_c2_glcshelf=ocn_c2_glcshelf,       &
	 ocn_c2_glctf=ocn_c2_glctf,             &
	 glc_nzoc=glc_nzoc,                     &
         glc_prognostic=glc_prognostic,         &
         rof_prognostic=rof_prognostic,         &
         rofocn_prognostic=rofocn_prognostic,   &
         wav_prognostic=wav_prognostic,         &
         iac_prognostic=iac_prognostic,         &
         esp_prognostic=esp_prognostic,         &
         dead_comps=dead_comps,                 &
         esmf_map_flag=esmf_map_flag,           &
         atm_nx=atm_nx, atm_ny=atm_ny,          &
         lnd_nx=lnd_nx, lnd_ny=lnd_ny,          &
         rof_nx=rof_nx, rof_ny=rof_ny,          &
         ice_nx=ice_nx, ice_ny=ice_ny,          &
         glc_nx=glc_nx, glc_ny=glc_ny,          &
         ocn_nx=ocn_nx, ocn_ny=ocn_ny,          &
         wav_nx=wav_nx, wav_ny=wav_ny,          &
         iac_nx=iac_nx, iac_ny=iac_ny,          &
         atm_aero=atm_aero )

    ! Initialize the rpointer manager. This is called after the restart routine
    ! because we need to be further along in initialization to fully initialize
    ! the manager. The restart routine doesn't need the initialized manager.
    call rpointer_init_manager()

    ! derive samegrid flags

    samegrid_ao  = .true.
    samegrid_al  = .true.
    samegrid_lr  = .true.
    samegrid_oi  = .true.
    samegrid_ro  = .true.
    samegrid_aw  = .true.
    samegrid_ow  = .true.
    samegrid_lg  = .true.
    samegrid_og  = .true.
    samegrid_ig  = .true.
    samegrid_alo = .true.

    ! set samegrid to true for single column
    if (.not. single_column) then
       if (trim(atm_gnam) /= trim(ocn_gnam)) samegrid_ao = .false.
       if (trim(atm_gnam) /= trim(lnd_gnam)) samegrid_al = .false.
       if (trim(lnd_gnam) /= trim(rof_gnam)) samegrid_lr = .false.
       if (trim(rof_gnam) /= trim(ocn_gnam)) samegrid_ro = .false.
       if (trim(ocn_gnam) /= trim(ice_gnam)) samegrid_oi = .false.
       if (trim(atm_gnam) /= trim(wav_gnam)) samegrid_aw = .false.
       if (trim(ocn_gnam) /= trim(wav_gnam)) samegrid_ow = .false.
       if (trim(lnd_gnam) /= trim(glc_gnam)) samegrid_lg = .false.
       if (trim(ocn_gnam) /= trim(glc_gnam)) samegrid_og = .false.
       if (trim(ice_gnam) /= trim(glc_gnam)) samegrid_ig = .false.
       samegrid_alo = (samegrid_al .and. samegrid_ao)
    endif

    ! derive coupling connection flags

    atm_c2_lnd = .false.
    atm_c2_rof = .false.
    atm_c2_ocn = .false.
    atm_c2_ice = .false.
    atm_c2_wav = .false.
    lnd_c2_atm = .false.
    lnd_c2_rof = .false.
    lnd_c2_glc = .false.
    ocn_c2_atm = .false.
    ocn_c2_ice = .false.
    ocn_c2_wav = .false.
    ocn_c2_rof = .false.
    ice_c2_atm = .false.
    ice_c2_ocn = .false.
    ice_c2_wav = .false.
    rof_c2_lnd = .false.
    rof_c2_ocn = .false.
    rof_c2_ice = .false.
    glc_c2_lnd = .false.
    glc_c2_ocn = .false.
    glc_c2_ice = .false.
    glcshelf_c2_ocn = .false.
    glcshelf_c2_ice = .false.
    wav_c2_ocn = .false.
    wav_c2_atm = .false.
    wav_c2_ice = .false.
    iac_c2_atm = .false.
    iac_c2_lnd = .false.
    lnd_c2_iac = .false.

    if (atm_present) then
       if (lnd_prognostic) atm_c2_lnd = .true.
       if (lnd_present   ) atm_c2_lnd = .true. ! needed for aream initialization
       if (rof_prognostic .and. rof_heat) atm_c2_rof = .true.
       if (ocn_prognostic) atm_c2_ocn = .true.
       if (ocn_present   ) atm_c2_ocn = .true. ! needed for aoflux calc if aoflux=ocn
       if (ice_prognostic) atm_c2_ice = .true.
       if (wav_prognostic) atm_c2_wav = .true.
    endif
    if (lnd_present) then
       if (atm_prognostic) lnd_c2_atm = .true.
       if (rof_prognostic) lnd_c2_rof = .true.
       if (glc_prognostic) lnd_c2_glc = .true.
       if (iac_prognostic) lnd_c2_iac = .true.
    endif
    if (ocn_present) then
       if (atm_prognostic) ocn_c2_atm = .true.
       if (atm_present   ) ocn_c2_atm = .true. ! needed for aoflux calc if aoflux=atm
       if (ice_prognostic) ocn_c2_ice = .true.
       if (glc_prognostic .and. (glc_nzoc > 0)) ocn_c2_glctf = .true.
       if (wav_prognostic) ocn_c2_wav = .true.
       if (rofocn_prognostic) ocn_c2_rof = .true.

    endif
    if (ice_present) then
       if (atm_prognostic) ice_c2_atm = .true.
       if (ocn_prognostic) ice_c2_ocn = .true.
       if (wav_prognostic) ice_c2_wav = .true.
    endif
    if (rof_present) then
       if (lnd_prognostic   ) rof_c2_lnd = .true.
       if (ocnrof_prognostic) rof_c2_ocn = .true.
       if (rofice_present .and. iceberg_prognostic) rof_c2_ice = .true.
    endif
    if (glc_present) then
       if (glclnd_present .and. lnd_prognostic) glc_c2_lnd = .true.
       if (glcocn_present .and. ocn_prognostic) glc_c2_ocn = .true.
       ! For now, glcshelf->ocn only activated if the ocean has activated ocn->glcshelf
       if (ocn_c2_glcshelf .and. glcocn_present .and. ocn_prognostic) glcshelf_c2_ocn = .true.
       ! For now, glacshelf->ice also controlled by ocean's ocn_c2_glcshelf flag
       !    Note that ice also has to be prognostic for glcshelf_c2_ice to be true.
       !    It is not expected that glc and ice would ever be run without ocn prognostic.
       if (ocn_c2_glcshelf .and. glcice_present .and. ice_prognostic) glcshelf_c2_ice = .true.
       if (glcice_present .and. iceberg_prognostic) glc_c2_ice = .true.
    endif
    if (wav_present) then
       if (atm_prognostic) wav_c2_atm = .true.
       if (ocn_prognostic) wav_c2_ocn = .true.
       if (ice_prognostic) wav_c2_ice = .true.
    endif
    if (iac_present) then
       if (lnd_prognostic) iac_c2_lnd = .true.
       if (atm_prognostic) iac_c2_atm = .true.
    endif

    !----------------------------------------------------------
    ! Set domain check and other flag
    !----------------------------------------------------------

    domain_check = .true.
    if (single_column         ) domain_check = .false.
    if (dead_comps            ) domain_check = .false.

    ! set skip_ocean_run flag, used primarily for ocn run on first timestep
    ! use reading a restart as a surrogate from whether this is a startup run

    skip_ocean_run = .true.
    if ( read_restart) skip_ocean_run = .false.
    ocnrun_count = 0
    cpl2ocn_first = .true.

    do_histavg = .true.
    if (seq_timemgr_histavg_type == seq_timemgr_type_never) then
       do_histavg = .false.
    endif

    !----------------------------------------------------------
    !| Write component and coupler setup information
    !----------------------------------------------------------

    if (iamroot_CPLID) then
       write(logunit,*  )' '
       write(logunit,F00)'After component initialization:'
       write(logunit,F0L)'atm model present     = ',atm_present
       write(logunit,F0L)'lnd model present     = ',lnd_present
       write(logunit,F0L)'ocn model present     = ',ocn_present
       write(logunit,F0L)'ice model present     = ',ice_present
       write(logunit,F0L)'glc model present     = ',glc_present
       write(logunit,F0L)'glc/lnd   present     = ',glclnd_present
       write(logunit,F0L)'glc/ocn   present     = ',glcocn_present
       write(logunit,F0L)'glc/ice   present     = ',glcice_present
       write(logunit,F0L)'rof model present     = ',rof_present
       write(logunit,F0L)'rof/ice   present     = ',rofice_present
       write(logunit,F0L)'rof/flood present     = ',flood_present
       write(logunit,F0L)'wav model present     = ',wav_present
       write(logunit,F0L)'iac model present     = ',iac_present
       write(logunit,F0L)'esp model present     = ',esp_present

       write(logunit,F0L)'atm model prognostic  = ',atm_prognostic
       write(logunit,F0L)'lnd model prognostic  = ',lnd_prognostic
       write(logunit,F0L)'ocn model prognostic  = ',ocn_prognostic
       write(logunit,F0L)'ice model prognostic  = ',ice_prognostic
       write(logunit,F0L)'iceberg   prognostic  = ',iceberg_prognostic
       write(logunit,F0L)'glc model prognostic  = ',glc_prognostic
       write(logunit,F0L)'rof model prognostic  = ',rof_prognostic
       write(logunit,F0L)'rof ocn   prognostic  = ',rofocn_prognostic
       write(logunit,F0L)'ocn rof   prognostic  = ',ocnrof_prognostic
       write(logunit,F0L)'wav model prognostic  = ',wav_prognostic
       write(logunit,F0L)'iac model prognostic  = ',iac_prognostic
       write(logunit,F0L)'esp model prognostic  = ',esp_prognostic

       write(logunit,F0L)'atm_c2_lnd            = ',atm_c2_lnd
       write(logunit,F0L)'atm_c2_rof            = ',atm_c2_rof
       write(logunit,F0L)'atm_c2_ocn            = ',atm_c2_ocn
       write(logunit,F0L)'atm_c2_ice            = ',atm_c2_ice
       write(logunit,F0L)'atm_c2_wav            = ',atm_c2_wav
       write(logunit,F0L)'lnd_c2_atm            = ',lnd_c2_atm
       write(logunit,F0L)'lnd_c2_rof            = ',lnd_c2_rof
       write(logunit,F0L)'lnd_c2_glc            = ',lnd_c2_glc
       write(logunit,F0L)'ocn_c2_atm            = ',ocn_c2_atm
       write(logunit,F0L)'ocn_c2_ice            = ',ocn_c2_ice
       write(logunit,F0L)'ocn_c2_glcshelf       = ',ocn_c2_glcshelf
       write(logunit,F0L)'ocn_c2_wav            = ',ocn_c2_wav
       write(logunit,F0L)'ocn_c2_rof            = ',ocn_c2_rof
       write(logunit,F0L)'ice_c2_atm            = ',ice_c2_atm
       write(logunit,F0L)'ice_c2_ocn            = ',ice_c2_ocn
       write(logunit,F0L)'ice_c2_wav            = ',ice_c2_wav
       write(logunit,F0L)'rof_c2_lnd            = ',rof_c2_lnd
       write(logunit,F0L)'rof_c2_ocn            = ',rof_c2_ocn
       write(logunit,F0L)'rof_c2_ice            = ',rof_c2_ice
       write(logunit,F0L)'glc_c2_lnd            = ',glc_c2_lnd
       write(logunit,F0L)'glc_c2_ocn            = ',glc_c2_ocn
       write(logunit,F0L)'glc_c2_ice            = ',glc_c2_ice
       write(logunit,F0L)'glcshelf_c2_ocn       = ',glcshelf_c2_ocn
       write(logunit,F0L)'glcshelf_c2_ice       = ',glcshelf_c2_ice
       write(logunit,F0L)'wav_c2_ocn            = ',wav_c2_ocn
       write(logunit,F0L)'wav_c2_atm            = ',wav_c2_atm
       write(logunit,F0L)'wav_c2_ice            = ',wav_c2_ice
       write(logunit,F0L)'iac_c2_lnd            = ',iac_c2_lnd
       write(logunit,F0L)'iac_c2_atm            = ',iac_c2_atm

       write(logunit,F0L)'dead components       = ',dead_comps
       write(logunit,F0L)'domain_check          = ',domain_check
       write(logunit,F01)'atm_nx,atm_ny         = ',atm_nx,atm_ny,trim(atm_gnam)
       write(logunit,F01)'lnd_nx,lnd_ny         = ',lnd_nx,lnd_ny,trim(lnd_gnam)
       write(logunit,F01)'rof_nx,rof_ny         = ',rof_nx,rof_ny,trim(rof_gnam)
       write(logunit,F01)'ice_nx,ice_ny         = ',ice_nx,ice_ny,trim(ice_gnam)
       write(logunit,F01)'ocn_nx,ocn_ny         = ',ocn_nx,ocn_ny,trim(ocn_gnam)
       write(logunit,F01)'glc_nx,glc_ny         = ',glc_nx,glc_ny,trim(glc_gnam)
       write(logunit,F01)'wav_nx,wav_ny         = ',wav_nx,wav_ny,trim(wav_gnam)
       write(logunit,F01)'iac_nx,iac_ny         = ',iac_nx,iac_ny,trim(iac_gnam)
       write(logunit,F0L)'samegrid_ao           = ',samegrid_ao
       write(logunit,F0L)'samegrid_al           = ',samegrid_al
       write(logunit,F0L)'samegrid_ro           = ',samegrid_ro
       write(logunit,F0L)'samegrid_aw           = ',samegrid_aw
       write(logunit,F0L)'samegrid_ow           = ',samegrid_ow
       write(logunit,F0L)'skip init ocean run   = ',skip_ocean_run
       write(logunit,F00)'cpl sequence option   = ',trim(cpl_seq_option)
       write(logunit,F0L)'do_histavg            = ',do_histavg
       write(logunit,F0L)'atm_aero              = ',atm_aero
       write(logunit,*  )' '
       call shr_sys_flush(logunit)
    endif

    !----------------------------------------------------------
    !| Present and prognostic consistency checks
    !----------------------------------------------------------

    if (atm_prognostic .and. .not.atm_present) then
       call shr_sys_abort(subname//' ERROR: if prognostic atm must also have atm present')
    endif
    if (ocn_prognostic .and. .not.ocn_present) then
       call shr_sys_abort(subname//' ERROR: if prognostic ocn must also have ocn present')
    endif
    if (lnd_prognostic .and. .not.lnd_present) then
       call shr_sys_abort(subname//' ERROR: if prognostic lnd must also have lnd present')
    endif
    if (ice_prognostic .and. .not.ice_present) then
       call shr_sys_abort(subname//' ERROR: if prognostic ice must also have ice present')
    endif
    if (iceberg_prognostic .and. .not.ice_prognostic) then
       call shr_sys_abort(subname//' ERROR: if prognostic iceberg must also have ice prognostic')
    endif
    if (glc_prognostic .and. .not.glc_present) then
       call shr_sys_abort(subname//' ERROR: if prognostic glc must also have glc present')
    endif
    if (rof_prognostic .and. .not.rof_present) then
       call shr_sys_abort(subname//' ERROR: if prognostic rof must also have rof present')
    endif
    if (wav_prognostic .and. .not.wav_present) then
       call shr_sys_abort(subname//' ERROR: if prognostic wav must also have wav present')
    endif
    if (esp_prognostic .and. .not.esp_present) then
       call shr_sys_abort(subname//' ERROR: if prognostic esp must also have esp present')
    endif
    if (iac_prognostic .and. .not.iac_present) then
       call shr_sys_abort(subname//' ERROR: if prognostic iac must also have iac present')
    endif
#ifndef CPL_BYPASS
    if ((ice_prognostic .or. ocn_prognostic .or. lnd_prognostic) .and. .not. atm_present) then
       call shr_sys_abort(subname//' ERROR: if prognostic surface model must also have atm present')
    endif
#endif
    if ((glclnd_present .or. glcocn_present .or. glcice_present) .and. .not.glc_present) then
       call shr_sys_abort(subname//' ERROR: if glcxxx present must also have glc present')
    endif
    if ((ocn_c2_glcshelf .and. .not. glcshelf_c2_ocn) .or. (glcshelf_c2_ocn .and. .not. ocn_c2_glcshelf)) then
       ! Current logic will not allow this to be true, but future changes could make it so, which may be nonsensical
       call shr_sys_abort(subname//' ERROR: if glc_c2_ocn must also have ocn_c2_glc and vice versa. '//&
            'Ice-shelf coupling exchanges fields in both directions.')
    endif
    if (ocn_c2_glcshelf) then
       call shr_sys_abort(subname//' ERROR: ice-shelf coupling between ocn and glc '//&
            'is only supported with driver-mct.')
    endif
    if (rofice_present .and. .not.rof_present) then
       call shr_sys_abort(subname//' ERROR: if rofice present must also have rof present')
    endif
    if (ocnrof_prognostic .and. .not.rof_present) then
       if (iamroot_CPLID) then
          write(logunit,F00) 'WARNING: ocnrof_prognostic is TRUE but rof_present is FALSE'
          call shr_sys_flush(logunit)
       endif
    endif
    if (rofocn_prognostic .and. .not.ocn_present) then
       if (iamroot_CPLID) then
          write(logunit,F00) 'WARNING: rofocn_prognostic is TRUE but ocn_present is FALSE'
          call shr_sys_flush(logunit)
       endif
    endif

    !----------------------------------------------------------
    !| Samegrid checks
    !----------------------------------------------------------

    if (.not. samegrid_oi) then
       call shr_sys_abort(subname//' ERROR: samegrid_oi is false')
    endif

    !----------------------------------------------------------
    !| Check instances of prognostic components
    !----------------------------------------------------------

    if (atm_prognostic .and. num_inst_atm /= num_inst_max) &
         call shr_sys_abort(subname//' ERROR: atm_prognostic but num_inst_atm not num_inst_max')
    if (lnd_prognostic .and. num_inst_lnd /= num_inst_max) &
         call shr_sys_abort(subname//' ERROR: lnd_prognostic but num_inst_lnd not num_inst_max')
    if (ocn_prognostic .and. (num_inst_ocn /= num_inst_max .and. num_inst_ocn /= 1)) &
         call shr_sys_abort(subname//' ERROR: ocn_prognostic but num_inst_ocn not 1 or num_inst_max')
    if (ice_prognostic .and. num_inst_ice /= num_inst_max) &
         call shr_sys_abort(subname//' ERROR: ice_prognostic but num_inst_ice not num_inst_max')
    if (glc_prognostic .and. num_inst_glc /= num_inst_max) &
         call shr_sys_abort(subname//' ERROR: glc_prognostic but num_inst_glc not num_inst_max')
    if (rof_prognostic .and. num_inst_rof /= num_inst_max) &
         call shr_sys_abort(subname//' ERROR: rof_prognostic but num_inst_rof not num_inst_max')
    if (wav_prognostic .and. num_inst_wav /= num_inst_max) &
         call shr_sys_abort(subname//' ERROR: wav_prognostic but num_inst_wav not num_inst_max')
    if (iac_prognostic .and. num_inst_iac /= num_inst_max) &
         call shr_sys_abort(subname//' ERROR: iac_prognostic but num_inst_iac not num_inst_max')

    !----------------------------------------------------------
    ! Initialize all attribute vectors from other components that are mapped to each grid.
    ! e.g. for atmosphere, init l2x_ax, o2x_ax, i2x_ax
    ! MAP Initialize map for each transformation. States and Fluxes, all sources.
    !      Includes reading weights from file
    !
    ! MOAB: register coupler apps between components: e.g. OCN_ATM_COU
    ! MOAB: compute intersection intx for each pair of grids on coupler and weights
    ! MOAB: or read maps and read the appropriate aream
    ! MOAB: augment seq_map_type object with MOAB attributes to enable seq_map_map to do MOAB-based projections
    !----------------------------------------------------------

    if (iamin_CPLID) then

       call t_startf('CPL:init_maps')
       call t_adj_detailf(+2)
       if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

       ! init maps for So2a, Sl2a, Si2a, Fo2a, Fl2a, Fi2a
       ! MOAB: calculate o2a intx, l2a intx for tri-grid
       call prep_atm_init(infodata, ocn_c2_atm, ice_c2_atm, lnd_c2_atm, iac_c2_lnd)

       ! init maps for Sa2l, Fa2l, Fr2l, Sg2l, Fg2l
       ! MOABTODO:  a2l intx for tri-grid  r2l intx for bi-grid intx
       call prep_lnd_init(infodata, atm_c2_lnd, rof_c2_lnd, glc_c2_lnd, iac_c2_lnd)

       ! init maps for Sa2o, Va2o, Fa2o, Fr2o, Rr2o_liq, Rr2o_ice, SFi2o, Rg2o_liq, Rg2o_ice, Sg2o, Fg2o, Sw2o
       ! MOAB: calc a2o intx, read file for r2o,
       call prep_ocn_init(infodata, atm_c2_ocn, atm_c2_ice, ice_c2_ocn, rof_c2_ocn, wav_c2_ocn, glc_c2_ocn, glcshelf_c2_ocn)

       ! init maps for SFo2i, Rg2i, Sg2i, Fg2i, Rr2i
       ! MOABTODO:  ocn 2 ice intx, r2i intx ?
       call prep_ice_init(infodata, ocn_c2_ice, glc_c2_ice, glcshelf_c2_ice, rof_c2_ice, wav_c2_ice)

       ! init maps for Sa2r, Fa2r, Fl2r
       ! MOABTODO:  l2r intx, a2r intx
       call prep_rof_init(infodata, lnd_c2_rof, atm_c2_rof, ocn_c2_rof)

       call prep_glc_init(infodata, lnd_c2_glc, ocn_c2_glctf, ocn_c2_glcshelf)

       call prep_wav_init(infodata, atm_c2_wav, ocn_c2_wav, ice_c2_wav)

       call prep_iac_init(infodata, lnd_c2_iac)

       if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
       call t_adj_detailf(-2)
       call t_stopf('CPL:init_maps')

    endif

    !----------------------------------------------------------
    !| Update aream in domains where appropriate
    ! Read from mapping files and rearrange if necessary.
    ! MAP: aream between some coupler meshes
    !----------------------------------------------------------

    if (iamin_CPLID) then
       call t_startf ('CPL:init_aream')
       call t_adj_detailf(+2)

       if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)
       if (iamroot_CPLID) then
          write(logunit,*) ' '
          write(logunit,F00) 'Updating aream'
          call shr_sys_flush(logunit)
       endif

       call component_init_aream(infodata, rof_c2_ocn, samegrid_ao, samegrid_al, &
            samegrid_ro, samegrid_lg)

       if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)

       call t_adj_detailf(-2)
       call t_stopf ('CPL:init_aream')
    endif ! iamin_CPLID

    !----------------------------------------------------------
    !| Check domains
    !  This must be done after the mappers are initialized since
    !  checking is done on each processor and not with a global gather
    !----------------------------------------------------------

    if (iamin_CPLID) then
       call t_startf ('CPL:init_domain_check')
       call t_adj_detailf(+2)

       if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)
       if (domain_check) then
          if (iamroot_CPLID) then
             write(logunit,*) ' '
             write(logunit,F00) 'Performing MOAB domain checking'
             call shr_sys_flush(logunit)
          endif

          ! MOAB-based domain checking
          call seq_domain_check_moab( infodata,                                         &
               samegrid_al, samegrid_ao, samegrid_ro, samegrid_lg)

       endif
       if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)

       call t_adj_detailf(-2)
       call t_stopf ('CPL:init_domain_check')
    endif ! iamin_CPLID

    !----------------------------------------------------------
    !| Initialize area corrections based on aream (read in map_init) and area
    !| Area correct component initialization output fields
    !| SEND (Rearrange) initial component AVs from component to coupler pes
    !----------------------------------------------------------

    areafact_samegrid = .false.
#if (defined E3SM_SCM_REPLAY )
    if (.not.samegrid_alo) then
       call shr_sys_abort(subname//' ERROR: samegrid_alo is false - Must run with same atm/ocn/lnd grids when configured for scam iop')
    else
       areafact_samegrid = .true.
    endif
#endif
    if (single_column) areafact_samegrid = .true.

    call t_startf ('CPL:init_areacor')
    call t_adj_detailf(+2)
    if (iamroot_CPLID) then
       write(logunit,*) ' '
       write(logunit,F00) 'Calculating area corrections, sending initial data'
       call shr_sys_flush(logunit)
    endif

    ! mostly for debug mode
    num_moab_exports = 0

    call mpi_barrier(mpicom_GLOID,ierr)
    if (atm_present) call component_init_areacor_moab(atm, areafact_samegrid, mphaid, mbaxid, seq_flds_a2x_fluxes, seq_flds_a2x_fields)

    call mpi_barrier(mpicom_GLOID,ierr)
    if (lnd_present) call component_init_areacor_moab(lnd, areafact_samegrid, mlnid, mblxid, seq_flds_l2x_fluxes, seq_flds_l2x_fields)

    call mpi_barrier(mpicom_GLOID,ierr)
    if (rof_present) call component_init_areacor_moab(rof, areafact_samegrid, mrofid, mbrxid, seq_flds_r2x_fluxes, seq_flds_r2x_fields)

    call mpi_barrier(mpicom_GLOID,ierr)
    if (ocn_present) call component_init_areacor_moab(ocn, areafact_samegrid, mpoid, mboxid, seq_flds_o2x_fluxes, seq_flds_o2x_fields)

    call mpi_barrier(mpicom_GLOID,ierr)
    if (ice_present) call component_init_areacor_moab(ice, areafact_samegrid, mpsiid, mbixid, seq_flds_i2x_fluxes, seq_flds_i2x_fields)

    call mpi_barrier(mpicom_GLOID,ierr)
    if (glc_present) call component_init_areacor_moab(glc, areafact_samegrid, mbglid, mbgxid, seq_flds_g2x_fluxes, seq_flds_g2x_fields)

    call mpi_barrier(mpicom_GLOID,ierr)
    !if (wav_present) call component_init_areacor(wav, areafact_samegrid, seq_flds_w2x_fluxes)

    call mpi_barrier(mpicom_GLOID,ierr)
    !if (iac_present) call component_init_areacor(iac, areafact_samegrid, seq_flds_z2x_fluxes)

    call t_adj_detailf(-2)
    call t_stopf ('CPL:init_areacor')

    !----------------------------------------------------------
    !| global sum diagnostics for initial data sent to coupler.
    !----------------------------------------------------------

    if (iamin_CPLID .and. info_debug > 1) then
       call t_startf ('CPL:init_diag')
       call t_adj_detailf(+2)

       if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)
       if (atm_present) then
          call component_diag(infodata, atm, flow='c2x', comment='recv IC atm', &
               info_debug=info_debug)
       endif
       if (ice_present) then
          call component_diag(infodata, ice, flow='c2x', comment='recv IC ice', &
               info_debug=info_debug)
       endif
       if (lnd_present) then
          call component_diag(infodata, lnd, flow='c2x', comment='recv IC lnd', &
               info_debug=info_debug)
       endif
       if (rof_present) then
          call component_diag(infodata, rof, flow='c2x', comment='recv IC rof', &
               info_debug=info_debug)
       endif
       if (ocn_present) then
          call component_diag(infodata, ocn, flow='c2x', comment='recv IC ocn', &
               info_debug=info_debug)
       endif
       if (glc_present) then
          call component_diag(infodata, glc, flow='c2x', comment='recv IC glc', &
               info_debug=info_debug)
       endif
       if (wav_present) then
          call component_diag(infodata, wav, flow='c2x', comment='recv IC wav', &
               info_debug=info_debug)
       endif
       if (iac_present) then
          call component_diag(infodata, iac, flow='c2x', comment='recv IC iac', &
               info_debug=info_debug)
       endif
       if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)

       call t_adj_detailf(-2)
       call t_stopf ('CPL:init_diag')
    endif

    !----------------------------------------------------------
    !| Initialize fractions
    ! doma:  afrac=1
    !   MOAB: add fraclist_a tags to mesh for atm and set afrac=1
    ! domg: gfrac=frac from domain
    ! doml: lfrin = frac from domain
    !  MOAB  add fraclist_l tags to mesh and set lfrin
    !  map afrac to lnd, lfrin to atm
    ! domr: rfrac = frac from domain
    !  MOAB add fraclist_r tags to mesh set rface
    ! domw: set all to 1
    ! domiac: set all to 1
    ! domseaice: ofrac = fraom from dom_i
    !  map ofrac to atm
    !  MOAB add fraclist_i tags to mesh, set ofrac
    ! domocn: set all to 0
    !  MOAB  add fraclist_o and set to 0
    !  map ofrac from i to o
    !  MOAB set ofrac from dom_i to ocean
    !  if no ice model:  set ofrac from dom_o and map to a
    !  if atm map afrac from a to o
    !  MOAB do mapping with lots of code !
    !  !!! iulian: if maps are augmented for MOAB, we do not need additional MOAB code; MOABTODO: check
    ! domatm:
    !     if i or o: lfrac = 1 - ofrac
    !     if land: lfrac = lfrin, ofrac = 1 - lfrin
    !----------------------------------------------------------

    if (iamin_CPLID) then
       call t_startf ('CPL:init_fracs')
       call t_adj_detailf(+2)

       allocate(fractions_ax(num_inst_frc))
       allocate(fractions_lx(num_inst_frc))
       allocate(fractions_ox(num_inst_frc))
       allocate(fractions_ix(num_inst_frc))
       allocate(fractions_gx(num_inst_frc))
       allocate(fractions_rx(num_inst_frc))
       allocate(fractions_wx(num_inst_frc))
       allocate(fractions_zx(num_inst_frc))

       if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)
       do efi = 1,num_inst_frc
          eii = mod((efi-1),num_inst_ice) + 1

          if (iamroot_CPLID) then
             write(logunit,*) ' '
             if (efi == 1) write(logunit,F00) 'Initializing fractions'
          endif

          call seq_frac_init(infodata,                                  &
               atm(ens1), ice(ens1), lnd(ens1),                         &
               ocn(ens1), glc(ens1), rof(ens1),                         &
               wav(ens1), iac(ens1),                                    &
               fractions_ax(efi), fractions_ix(efi), fractions_lx(efi), &
               fractions_ox(efi), fractions_gx(efi), fractions_rx(efi), &
               fractions_wx(efi), fractions_zx(efi))

          if (iamroot_CPLID) then
             write(logunit,*) ' '
             if (efi == 1) write(logunit,F00) 'Setting fractions'
          endif

          call seq_frac_set(infodata, ice(eii), ocn(ens1), &
               fractions_ax(efi), fractions_ix(efi), fractions_ox(efi))

       enddo
       if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)

       call t_adj_detailf(-2)
       call t_stopf ('CPL:init_fracs')
    endif

    !----------------------------------------------------------
    !| Initialize prep_aoflux_mod module variables xao_*x and
    ! set to zero.
    ! MOAB: add xao_fields tags to second copy of ocean mesh.
    !----------------------------------------------------------

    if (iamin_CPLID) then
       call prep_aoflux_init(infodata)
    endif

    !----------------------------------------------------------
    !| Initialize atm/ocn flux component. Allocate arrays for flux
    ! calculation and set to 0.  Define a mask to use.
    !----------------------------------------------------------

    if (iamin_CPLID) then
       if (ocn_present) then
          call t_startf ('CPL:init_aoflux')
          call t_adj_detailf(+2)

          if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)
          if (iamroot_CPLID) then
             write(logunit,*) ' '
             write(logunit,F00) 'Initializing atm/ocn flux component'
          endif

          if (trim(aoflux_grid) == 'ocn') then

             call seq_flux_init(ocn(ens1), fractions_ox(ens1),mboxid)

          elseif (trim(aoflux_grid) == 'atm') then

          !TODO check that atm works
             call seq_flux_init(atm(ens1), fractions_ax(ens1),mbaxid)

          elseif (trim(aoflux_grid) == 'exch') then

          !TODO  could use intersection mesh for exchange grid
             call shr_sys_abort(subname//' aoflux_grid = exch not validated')
             call seq_flux_initexch_mct(atm(ens1), ocn(ens1), mpicom_cplid, cplid)

          else
             call shr_sys_abort(subname//' aoflux_grid = '//trim(aoflux_grid)//' not available')

          endif

    !----------------------------------------------------------
    !| compute ocean albedos; update rad fractions
    ! NOTE:  a2x_ox and xao_ox are zero on input.
    ! MOAB: update rad fractions
    !----------------------------------------------------------
          do exi = 1,num_inst_xao
             !tcx is this correct? relation between xao and frc for ifrad and ofrad
             efi = mod((exi-1),num_inst_frc) + 1
             eai = mod((exi-1),num_inst_atm) + 1
             xao_ox => prep_aoflux_get_xao_ox()        ! array over all instances
             a2x_ox => prep_ocn_get_a2x_ox()
             call seq_flux_ocnalb(infodata, ocn(1), a2x_ox(eai), fractions_ox(efi), xao_ox(exi))

          enddo

          if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)

          call t_adj_detailf(-2)
          call t_stopf ('CPL:init_aoflux')
       endif
    endif

    !----------------------------------------------------------
    !| Initialize atm/srf exact mass conservation if requested
    !----------------------------------------------------------

    if (iamin_CPLID) then
       if (atm_present .and. ocn_present .and. lnd_present .and. ice_present) then
          ! Returns immediately if atm2srf_conserve is .false.
          mapper_lcl => prep_lnd_get_mapper_Fa2l()
          call seq_nlmap_init_a2l_cons(mapper_lcl, fractions_ax)
          mapper_lcl => prep_ocn_get_mapper_Fa2o()
          call seq_nlmap_init_a2oi_cons(mapper_lcl, fractions_ax)
       end if
    end if

    !----------------------------------------------------------
    !| ATM PREP for recalculation of initial solar
    !  Note that ocean albedos are ALWAYS CALCULATED on the ocean grid
    !  If aoflux_grid = 'ocn' , xao_ox is input for atm/ocn fluxes and xao_ax is output
    !  If aoflux_grid = 'atm' , xao_ax is input for atm/ocn fluxes and xao_ox is not used
    !  If aoflux_grid = 'exch', xao_ax is input for atm/ocn /fluxes and xao_ox is not used
    !  Merge atmosphere input state and run atmospheric radiation
    !----------------------------------------------------------

    if (atm_prognostic) then
       if (iamin_CPLID) then

          if (lnd_present) then
             ! MAP lnd output to atm grid
             call prep_atm_calc_l2x_ax(fractions_lx, timer='CPL:init_atminit')
          endif

          if (ice_present) then
             ! MAP ice output to atm grid
             call prep_atm_calc_i2x_ax(fractions_ix, timer='CPL:init_atminit')
          endif

          if (ocn_present) then
             ! MAP ocn output to atm grid
             call prep_atm_calc_o2x_ax(fractions_ox, timer='CPL:init_atminit')
          endif

          if (ocn_present) then
             ! MAP albedos to atm grid
             call prep_aoflux_calc_xao_ax(fractions_ox, flds='albedos', timer='CPL:init_atminit')

             ! MAP atm/ocn fluxes to atm grid
             if (trim(aoflux_grid) == 'ocn') then
                call prep_aoflux_calc_xao_ax(fractions_ox, flds='states_and_fluxes', &
                     timer='CPL:init_atminit')
             endif
          endif

          if (lnd_present .or. ocn_present) then
             ! Merge input to atmosphere on coupler pes
             ! Set x2a_ax to zero then fill it.
             xao_ax => prep_aoflux_get_xao_ax()
             if (associated(xao_ax)) then
                ! will call prep_atm_merge for each instance.
                call  prep_atm_mrg_moab(infodata, xao_ax, timer_mrg='CPL:init_atminit')
             endif
          endif

          call component_diag(infodata, atm, flow='x2c', comment='send ALB atm', info_debug=info_debug)

       endif

    endif  ! atm_prognostic

    !----------------------------------------------------------
    !| Second phase of atmosphere component initialization
    !  Recalculate solar based on input albedo's from surface components.
    !  Data or dead atmosphere may just return on this phase.
    !----------------------------------------------------------

    if (atm_prognostic) then

       call t_startf('CPL:comp_init_cc_atm2')
       call t_adj_detailf(+2)

       if (iamroot_CPLID) then
          write(logunit,F00) 'Calling atm_init_mct phase 2'
       endif

       ! Send atm input data from coupler pes to atm pes
       call component_exch_moab(atm(1), mbaxid, mphaid, 'x2c', seq_flds_x2a_fields, &
            infodata=infodata, infodata_string='cpl2atm_init')

       ! Set atm init phase to 2 for all atm instances on component instance pes
       do eai = 1,num_inst_atm
          if (component_get_iamin_compid(atm(eai))) then
             call seq_infodata_putData(infodata, atm_phase=2)
          endif
       enddo

       ! Run atm_init_mct with init phase of 2
       call component_init_cc(Eclock_a, atm, atm_init,                   &
            infodata, NLFilename,                                        &
            seq_flds_x2c_fluxes=seq_flds_x2a_fluxes,                     &
            seq_flds_c2x_fluxes=seq_flds_a2x_fluxes)

       ! Send atm output data from atm pes to cpl pes
       call component_exch_moab(atm(1), mphaid, mbaxid, 'c2x', seq_flds_a2x_fields, &
            infodata=infodata, infodata_string='atm2cpl_init')

       if (iamin_CPLID) then
          if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)
          call component_diag(infodata, atm, flow='c2x', comment= 'recv IC2 atm', &
               info_debug=info_debug)
          if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
       endif

       call t_adj_detailf(-2)
       call t_stopf('CPL:comp_init_cc_atm2')
    endif   ! atm present

    !----------------------------------------------------------
    !| Get time manager's index for driver
    !----------------------------------------------------------
    drv_index = seq_timemgr_pause_component_index('drv')

    !----------------------------------------------------------
    !| Read driver restart file, overwrite anything previously sent or computed
    ! MOABTODO:  read restart
    !----------------------------------------------------------

    call t_startf('CPL:init_readrestart')
    call t_adj_detailf(+2)

    call seq_diag_zero_moab(mode='all')
    call seq_diagBGC_zero_moab(mode='all')
    if (read_restart .and. iamin_CPLID) then

       if (iamroot_CPLID) then
          write(logunit,103) subname,' Reading moab restart file ','moab_'//trim(rest_file)
          call shr_sys_flush(logunit)
       end if
       call t_startf('CPL:seq_rest_read-init')
       call seq_rest_mb_read(rest_file, infodata, samegrid_al, samegrid_lr)
       call t_stopf('CPL:seq_rest_read-init')
#ifdef MOABDEBUG
       call write_moab_state(.false.)
#endif


    endif

    call t_adj_detailf(-2)
    call t_stopf  ('CPL:init_readrestart')

    !----------------------------------------------------------
    !| allocate arrays to hold data
    !----------------------------------------------------------
    if (ocn_present .and. iamin_CPLID) then
      numpts =  mbGetnCells(mboxid)
      call mct_list_init(temp_list, seq_flds_a2x_fields)
      nfields=mct_list_nitem (temp_list)
      call mct_list_clean(temp_list)
      allocate(a2x_ox_tag_vals(numpts,nfields))
      allocate(a2x_ox_new_tag_vals(numpts,nfields))
      a2x_ox_size = nfields*numpts
    endif

    !----------------------------------------------------------
    !| Map initial r2x_rx and g2x_gx to _ox, _ix and _lx
    !----------------------------------------------------------

    if (iamin_CPLID ) then
       if (rof_c2_ocn) then
          call prep_ocn_calc_r2x_ox(timer='CPL:init_rof2ocn')
       endif
       if (glc_c2_ocn) then
          call prep_ocn_calc_g2x_ox(timer='CPL:init_glc2ocn')
       endif

       if (glcshelf_c2_ocn) then
          call prep_ocn_shelf_calc_g2x_ox(timer='CPL:init_glc2ocn_shelf')
       endif

       if (rof_c2_ice) then
          call prep_ice_calc_r2x_ix(timer='CPL:init_rof2ice')
       endif
       if (glc_c2_ice) then
          call prep_ice_calc_g2x_ix(timer='CPL:init_glc2ice')
       endif

       if (glcshelf_c2_ice) then
          call prep_ice_shelf_calc_g2x_ix(timer='CPL:init_glc2ice_shelf')
       endif

       if (rof_c2_lnd) then
          call prep_lnd_calc_r2x_lx(timer='CPL:init_rof2lnd')
       endif
       if (glc_c2_lnd) then
          call prep_lnd_calc_g2x_lx(timer='CPL:init_gllndnd')
       endif
    endif

    !----------------------------------------------------------
    !| Write histinit output file
    !----------------------------------------------------------

    if (do_histinit) then
       if (iamin_CPLID) then
          call t_startf('CPL:init_histinit')
          call t_adj_detailf(+2)

          if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)
          if (iamroot_CPLID) then
             call seq_timemgr_EClockGetData( EClock_d, curr_ymd=ymd, curr_tod=tod )
             write(logunit,104) ' Write history file at ',ymd,tod
             call shr_sys_flush(logunit)
          endif

          call t_startf('CPL:seq_hist_write-init')
          call seq_hist_write(infodata, EClock_d, &
               atm, lnd, ice, ocn, rof, glc, wav, iac, &
               samegrid_al,samegrid_lr, trim(cpl_inst_tag))
          call t_stopf('CPL:seq_hist_write-init')

          if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)

          call t_adj_detailf(-2)
          call t_stopf('CPL:init_histinit')
       endif
    endif

    if (iamroot_CPLID )then
       write(logunit,*) ' '
       write(logunit,F00) 'Model initialization complete '
       write(logunit,*) ' '
       call shr_sys_flush(logunit)
    endif



    call t_adj_detailf(-1)
    call t_stopf('CPL:cime_init')

  end subroutine cime_init

  !===============================================================================
  !*******************************************************************************
  !===============================================================================

  subroutine cime_run()
    use shr_string_mod,      only: shr_string_listGetIndexF
    use seq_comm_mct,        only: atm_layout, lnd_layout, ice_layout
    use seq_comm_mct,        only: glc_layout, rof_layout, ocn_layout
    use seq_comm_mct,        only: wav_layout, esp_layout, iac_layout, num_inst_driver
    use seq_comm_mct,        only: seq_comm_inst
    use seq_comm_mct,        only: num_moab_exports  ! used to count the steps for moab files
    use seq_pauseresume_mod, only: seq_resume_store_comp, seq_resume_get_files
    use seq_pauseresume_mod, only: seq_resume_free
    use seq_comm_mct , only :  mphaid, mbaxid, mlnid, mblxid,  mrofid, mbrxid, mpoid, mboxid,  mpsiid, mbixid
    use seq_flds_mod , only : seq_flds_x2a_fields, seq_flds_a2x_fields, seq_flds_l2x_fields, &
     seq_flds_o2x_fields, seq_flds_r2x_fields, seq_flds_i2x_fields

    ! gptl timer lookup variables
    integer, parameter    :: hashcnt=7
    integer               :: hashint(hashcnt)
                                                  ! Driver pause/resume
    logical               :: drv_pause            ! Driver writes pause restart file
    logical               :: drv_resume           ! Driver resets state from restart file
    character(len=CL)     :: drv_resume_file      ! The restart (resume) file
    character(len=CL), pointer :: resume_files(:) ! Component resume files

    logical               :: lnd2glc_averaged_now ! Whether lnd2glc averages were taken this timestep
    logical               :: prep_glc_accum_avg_called ! Whether prep_glc_accum_avg has been called this timestep
    integer               :: i, nodeId
    character(len=15)     :: c_ymdtod
    character(len=28)     :: c_mprof_file
    integer               :: cur_step_no ! step number

    integer(c_int64_t) :: trace_ocnpre1
    integer(c_int64_t) :: trace_rofpost
    integer(c_int64_t) :: trace_restart_read

101 format( A, i10.8, i8, 12A, A, F8.2, A, F8.2 )
102 format( A, i10.8, i8, A, 10L3 )
103 format( 5A )
104 format( A, i10.8, i8)
105 format( A, i10.8, i8, A, f10.2, A, f10.2, A, A, i8, A, A)
108 format( A, f10.2, A, i8.8)
109 format( A, 2f10.3)
110 format( A,   999999999(:, A8,  i0, A8,  i0) )
111 format( A,   999999999(:, A12, i0, A12, i0) )
112 format( A14, 999999999(:, ',', f13.3) )
113 format( A14, 999999999(:, ',', f13.3) )


    call t_startf ('CPL:cime_run_init')
    hashint = 0
    drv_resume=.FALSE.

    call seq_infodata_putData(infodata,atm_phase=1,lnd_phase=1,ocn_phase=1,ice_phase=1)
    call seq_timemgr_EClockGetData( EClock_d, stepno=begstep)
    call seq_timemgr_EClockGetData( EClock_d, dtime=dtime)
    call seq_timemgr_EClockGetData( EClock_d, calendar=calendar)
    ncpl = 86400/dtime
    cktime_acc = 0._r8
    cktime_cnt = 0
    stop_alarm = seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_stop)
    if (seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_datestop)) then
       if (iamroot_CPLID) then
          write(logunit,*) ' '
          write(logunit,103) subname,' NOTE: Stopping from alarm STOP DATE'
          write(logunit,*) ' '
       endif
       stop_alarm = .true.
    endif
    force_stop = .false.
    force_stop_ymd = -1
    force_stop_tod = -1

    ! --- Write out performance data for initialization
    call seq_timemgr_EClockGetData( EClock_d, curr_ymd=ymd, curr_tod=tod)
    ! Report on memory usage
    call shr_mem_getusage(msize,mrss)

    ! (For now, just look at the first instance of each component)
    if ( iamroot_CPLID .or. &
         ocn(ens1)%iamroot_compid .or. &
         atm(ens1)%iamroot_compid .or. &
         lnd(ens1)%iamroot_compid .or. &
         ice(ens1)%iamroot_compid .or. &
         glc(ens1)%iamroot_compid .or. &
         rof(ens1)%iamroot_compid .or. &
         wav(ens1)%iamroot_compid .or. &
         iac(ens1)%iamroot_compid .or. &
         info_mprof == 2) then

       write(logunit,105) ' memory_write: model date = ',ymd,tod, &
            ' memory = ',msize,' MB (highwater)    ',mrss,' MB (usage)', &
            '  (pe=',iam_GLOID,' comps=',trim(complist)//')'
    endif

    if (info_mprof > 0) then ! memory profiling is enabled
       allocate( msizeOnTask(0:npes_GLOID-1), mrssOnTask(0:npes_GLOID-1), stat=ierr)
       if (ierr /= 0) call shr_sys_abort('cime_run: allocate msizeOnTask,mrssOnTask failed')

       ! log from cpl_rootpe only: first, gather from all tasks
       msizeOnTask(:) = 0
       mrssOnTask(:)  = 0
       call mpi_gather (msize, 1, mpi_real8, &
                        msizeOnTask, 1, mpi_real8, &
                        cpl_rootpe, mpicom_GLOID, ierr)
       call mpi_gather (mrss, 1, mpi_real8, &
                        mrssOnTask, 1, mpi_real8, &
                        cpl_rootpe, mpicom_GLOID, ierr)

       if (info_mprof > 2) then ! aggregate task-level to node-level mem-usage
          allocate( msizeOnNode(0:driver_nnodes-1), mrssOnNode(0:driver_nnodes-1), stat=ierr)
          if (ierr /= 0) call shr_sys_abort('cime_run: allocate msizeOnNode,mrssOnNode failed')
          msizeOnNode(:) = 0
          mrssOnNode(:) = 0
          do i=0,npes_GLOID-1
             nodeId = driver_task_node_map(i)
             msizeOnNode(nodeId) =  msizeOnNode(nodeId) + msizeOnTask(i)
             mrssOnNode(nodeId)  =  mrssOnNode(nodeId)  + mrssOnTask(i)
          enddo
       endif ! aggregate

       ! write to standalone file
       if ( iamroot_CPLID) then
          mlog = shr_file_getUnit()
          ! log-name: memory.{0,1,2,3,4}.$nsecs.log (single instance)
          !       or: memory_$ninst_driver.{0,1,2,3,4}.$nsecs.log (multiple instances)
          if (num_inst_driver > 1) then
             write(c_mprof_file,'(a7,i4.4,a1,i1,a1,i0,a4)') 'memory_',driver_id,'.',info_mprof,'.',info_mprof_dt,'.log'
          else
             write(c_mprof_file,'(a7,i1,a1,i0,a4)') 'memory.',info_mprof,'.',info_mprof_dt,'.log'
          endif
          inquire(file=trim(c_mprof_file),exist=exists)
          if (exists) then
             open(mlog, file=trim(c_mprof_file), status='old', position='append')
          else
             open(mlog, file=trim(c_mprof_file), status='new', position='append')
             ! write header row
             if (info_mprof == 2) then       ! log each task
                write(mlog,110) "#TOD", &
                   (", VSZ_T_",i,", RSS_T_",i,i=0,npes_GLOID-1)
             else if (info_mprof == 1) then  ! log ROOTPE tasks only
                write(mlog,111) "#TOD",&
                   & ", VSZ_CPL_T_",iam_GLOID, ", RSS_CPL_T_",iam_GLOID,  &
                   & ", VSZ_ATM_T_",atm_rootpe,", RSS_ATM_T_",atm_rootpe, &
                   & ", VSZ_LND_T_",lnd_rootpe,", RSS_LND_T_",lnd_rootpe, &
                   & ", VSZ_ICE_T_",ice_rootpe,", RSS_ICE_T_",ice_rootpe, &
                   & ", VSZ_OCN_T_",ocn_rootpe,", RSS_OCN_T_",ocn_rootpe, &
                   & ", VSZ_GLC_T_",glc_rootpe,", RSS_GLC_T_",glc_rootpe, &
                   & ", VSZ_ROF_T_",rof_rootpe,", RSS_ROF_T_",rof_rootpe, &
                   & ", VSZ_WAV_T_",wav_rootpe,", RSS_WAV_T_",wav_rootpe, &
                   & ", VSZ_IAC_T_",iac_rootpe,", RSS_IAC_T_",iac_rootpe
             else if (info_mprof == 4) then  ! log each node
                write(mlog,110) "#TOD", &
                   (", VSZ_N_",i,", RSS_N_",i,i=0,driver_nnodes-1)
             else if (info_mprof == 3) then  ! log ROOTPE nodes
                write(mlog,111) "#TOD",&
                   & ", VSZ_CPL_N_",driver_task_node_map(iam_GLOID), &
                   & ", RSS_CPL_N_",driver_task_node_map(iam_GLOID), &
                   & ", VSZ_ATM_N_",driver_task_node_map(atm_rootpe),&
                   & ", RSS_ATM_N_",driver_task_node_map(atm_rootpe),&
                   & ", VSZ_LND_N_",driver_task_node_map(lnd_rootpe),&
                   & ", RSS_LND_N_",driver_task_node_map(lnd_rootpe),&
                   & ", VSZ_ICE_N_",driver_task_node_map(ice_rootpe),&
                   & ", RSS_ICE_N_",driver_task_node_map(ice_rootpe),&
                   & ", VSZ_OCN_N_",driver_task_node_map(ocn_rootpe),&
                   & ", RSS_OCN_N_",driver_task_node_map(ocn_rootpe),&
                   & ", VSZ_GLC_N_",driver_task_node_map(glc_rootpe),&
                   & ", RSS_GLC_N_",driver_task_node_map(glc_rootpe),&
                   & ", VSZ_ROF_N_",driver_task_node_map(rof_rootpe),&
                   & ", RSS_ROF_N_",driver_task_node_map(rof_rootpe),&
                   & ", VSZ_WAV_N_",driver_task_node_map(wav_rootpe),&
                   & ", RSS_WAV_N_",driver_task_node_map(wav_rootpe),&
                   & ", VSZ_IAC_N_",driver_task_node_map(iac_rootpe),&
                   & ", RSS_IAC_N_",driver_task_node_map(iac_rootpe)
             endif
          endif

          ! log memory highwater and usage
          write(c_ymdtod,'(f14.5)') ymd+tod/86400.
          if (info_mprof == 2) then        ! log each task
             !---YMMDD.HHMMSS,--1234.567,--1234.567, msize,mrss (in MB) for each task
             write(mlog,112) c_ymdtod, &
                (msizeOnTask(i),mrssOnTask(i),i=0,npes_GLOID-1)
          else if (info_mprof == 1) then  ! log ROOTPE tasks only
             write(mlog,113) c_ymdtod, &
                (/msizeOnTask(iam_GLOID), mrssOnTask(iam_GLOID),  &
                & msizeOnTask(atm_rootpe),mrssOnTask(atm_rootpe), &
                & msizeOnTask(lnd_rootpe),mrssOnTask(lnd_rootpe), &
                & msizeOnTask(ice_rootpe),mrssOnTask(ice_rootpe), &
                & msizeOnTask(ocn_rootpe),mrssOnTask(ocn_rootpe), &
                & msizeOnTask(glc_rootpe),mrssOnTask(glc_rootpe), &
                & msizeOnTask(rof_rootpe),mrssOnTask(rof_rootpe), &
                & msizeOnTask(wav_rootpe),mrssOnTask(wav_rootpe), &
                & msizeOnTask(iac_rootpe),mrssOnTask(iac_rootpe)/)
          else if (info_mprof == 4) then  ! log each node
             write(mlog,112) c_ymdtod, &
                (msizeOnNode(i),mrssOnNode(i),i=0,driver_nnodes-1)
          else if (info_mprof == 3) then  ! log ROOTPE nodes
             write(mlog,113) c_ymdtod, &
                (/msizeOnNode(driver_task_node_map(iam_GLOID)),  &
                &  mrssOnNode(driver_task_node_map(iam_GLOID)),  &
                & msizeOnNode(driver_task_node_map(atm_rootpe)), &
                &  mrssOnNode(driver_task_node_map(atm_rootpe)), &
                & msizeOnNode(driver_task_node_map(lnd_rootpe)), &
                &  mrssOnNode(driver_task_node_map(lnd_rootpe)), &
                & msizeOnNode(driver_task_node_map(ice_rootpe)), &
                &  mrssOnNode(driver_task_node_map(ice_rootpe)), &
                & msizeOnNode(driver_task_node_map(ocn_rootpe)), &
                &  mrssOnNode(driver_task_node_map(ocn_rootpe)), &
                & msizeOnNode(driver_task_node_map(glc_rootpe)), &
                &  mrssOnNode(driver_task_node_map(glc_rootpe)), &
                & msizeOnNode(driver_task_node_map(rof_rootpe)), &
                &  mrssOnNode(driver_task_node_map(rof_rootpe)), &
                & msizeOnNode(driver_task_node_map(wav_rootpe)), &
                &  mrssOnNode(driver_task_node_map(wav_rootpe)), &
                & msizeOnNode(driver_task_node_map(iac_rootpe)), &
                &  mrssOnNode(driver_task_node_map(iac_rootpe))/)
          else
             write(logunit,*) "cime_run: valid info_mprof values:0-4; given:",info_mprof
          endif
       endif ! iamroot_CPLID
    endif ! info_mprof > 0
    ! Write out a timing file checkpoint
    write(timing_file,'(a,i8.8,a1,i5.5)') &
          trim(tchkpt_dir)//"/model_timing"//trim(cpl_inst_tag)//"_",ymd,"_",tod

    call t_stopf ('CPL:cime_run_init')

    call t_set_prefixf("CPL:INIT_")
    call cime_write_performance_checkpoint(output_perf,timing_file,mpicom_GLOID)
    call t_unset_prefixf()

    !|----------------------------------------------------------
    !| Beginning of driver time step loop
    !|----------------------------------------------------------

    call t_startf ('CPL:RUN_LOOP_BSTART')
    call mpi_barrier(mpicom_GLOID,ierr)
    call t_stopf ('CPL:RUN_LOOP_BSTART')
    Time_begin = mpi_wtime()
    Time_bstep = mpi_wtime()
    do while ( .not. stop_alarm)

       call t_startf('CPL:RUN_LOOP', hashint(1))
       call t_startf('CPL:CLOCK_ADVANCE')

       !----------------------------------------------------------
       !| Advance Clock
       !  (this is time that models should have before they return
       !  to the driver).  Write timestamp and run alarm status
       !----------------------------------------------------------
       num_moab_exports = num_moab_exports + 1! this is moab clock used for debugging
       call seq_timemgr_clockAdvance( seq_SyncClock, force_stop, force_stop_ymd, force_stop_tod)
       call seq_timemgr_EClockGetData(EClock_d, stepno=cur_step_no)
#ifdef MOABDEBUG
       if (iamroot_CPLID) then
         write(logunit,*) ' num_moab_exports , cur_step_no ',num_moab_exports, cur_step_no
         call shr_sys_flush(logunit)
       endif
#endif
       call seq_timemgr_EClockGetData( EClock_d, curr_ymd=ymd, curr_tod=tod)
       call driver_trace_step(ymd, tod)
       call shr_cal_date2ymd(ymd,year,month,day)
       stop_alarm    = seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_stop)
       atmrun_alarm  = seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_atmrun)
       lndrun_alarm  = seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_lndrun)
       rofrun_alarm  = seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_rofrun)
       icerun_alarm  = seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_icerun)
       glcrun_alarm  = seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_glcrun)
       wavrun_alarm  = seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_wavrun)
       esprun_alarm  = seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_esprun)
       ocnrun_alarm  = seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_ocnrun)
       ocnnext_alarm = seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_ocnnext)
       iacrun_alarm  = seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_iacrun)
       restart_alarm = seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_restart)
       history_alarm = seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_history)
       histavg_alarm = seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_histavg)
       tprof_alarm   = seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_tprof)
       barrier_alarm = seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_barrier)
       pause_alarm   = seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_pause)

       ! Does the driver need to pause?
       drv_pause = pause_alarm .and. seq_timemgr_pause_component_active(drv_index)

       ! Monitor each component's restart alarm. Determine when to prepare
       ! backup copies of the rpointer files and when it's OK to remove
       ! these. .false. on input means never to force removal of the backup
       ! files until the monitor's state machine says they can be removed.
       call rpointer_manage(.false.)

       if (glc_prognostic .or. do_hist_l2x1yrg) then
          ! Is it time to average fields to pass to glc?
          !
          ! Note that the glcrun_avg_alarm just controls what is passed to glc in terms
          ! of averaged fields - it does NOT control when glc is called currently -
          ! glc will be called on the glcrun_alarm setting - but it might not be passed relevant
          ! info if the time averaging period to accumulate information passed to glc is greater
          ! than the glcrun interval.
          !
          ! Note also that we need to set glcrun_avg_alarm even if glc_prognostic is
          ! false, if do_hist_l2x1yrg is set, so that we have valid cpl hist fields
          glcrun_avg_alarm = seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_glcrun_avg)
          if (glc_prognostic .and. glcrun_avg_alarm .and. .not. glcrun_alarm) then
             write(logunit,*) 'ERROR: glcrun_avg_alarm is true, but glcrun_alarm is false'
             write(logunit,*) 'Make sure that NCPL_BASE_PERIOD, GLC_NCPL and GLC_AVG_PERIOD'
             write(logunit,*) 'are set so that glc averaging only happens at glc coupling times.'
             write(logunit,*) '(It is allowable for glc coupling to be more frequent than glc averaging,'
             write(logunit,*) 'but not for glc averaging to be more frequent than glc coupling.)'
             call shr_sys_abort(subname//' glcrun_avg_alarm is true, but glcrun_alarm is false')
          end if
       else
          ! glcrun_avg_alarm shouldn't matter in this case
          glcrun_avg_alarm = .false.
       end if

       ! this probably belongs in seq_timemgr somewhere using proper clocks
       t1hr_alarm = .false.
       t2hr_alarm = .false.
       t3hr_alarm = .false.
       t6hr_alarm = .false.
       t12hr_alarm = .false.
       t24hr_alarm = .false.
       t1yr_alarm = .false.
       if (mod(tod, 3600) == 0) t1hr_alarm = .true.
       if (mod(tod, 7200) == 0) t2hr_alarm = .true.
       if (mod(tod,10800) == 0) t3hr_alarm = .true.
       if (mod(tod,21600) == 0) t6hr_alarm = .true.
       if (mod(tod,43200) == 0) t12hr_alarm = .true.
       if (tod            == 0) t24hr_alarm = .true.
       if (month==1 .and. day==1 .and. tod==0) t1yr_alarm = .true.

       lnd2glc_averaged_now = .false.
       prep_glc_accum_avg_called = .false.

       if (seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_datestop)) then
          if (iamroot_CPLID) then
             write(logunit,*) ' '
             write(logunit,103) subname,' NOTE: Stopping from alarm STOP DATE'
             write(logunit,*) ' '
          endif
          stop_alarm = .true.
       endif

       ! update the orbital data as needed
       if (trim(orb_mode) == trim(seq_infodata_orb_variable_year)) then
          orb_nyear =  orb_iyear + (year - orb_iyear_align)
          if (orb_nyear /= orb_cyear) then
             orb_cyear = orb_nyear
             call shr_orb_params(orb_cyear, orb_eccen, orb_obliq, orb_mvelp, &
                  orb_obliqr, orb_lambm0, orb_mvelpp, iamroot_CPLID)
             call seq_infodata_putData(infodata,orb_eccen=orb_eccen,orb_obliqr=orb_obliqr, &
                  orb_lambm0=orb_lambm0,orb_mvelpp=orb_mvelpp)
          endif
       endif

       ! override ocnrun_alarm and ocnnext_alarm for first ocn run
       ! skip_ocean_run is initialized above to true if it's a startup
       ! if it's not a startup, ignore all of this
       ! stop the overide on the second ocnrun_alarm

       if (ocnrun_alarm) ocnrun_count = ocnrun_count + 1
       if (ocnrun_count > 1) skip_ocean_run = .false.
       if (skip_ocean_run) then
          ocnrun_alarm = .false.
          ocnnext_alarm = .false.
       endif

       if (iamroot_CPLID) then
          if (loglevel > 1) then
             write(logunit,102) ' Alarm_state: model date = ',ymd,tod, &
                  ' aliongrwei run alarms = ',  atmrun_alarm, lndrun_alarm, &
                  icerun_alarm, ocnrun_alarm, ocnnext_alarm, glcrun_alarm, &
                  rofrun_alarm, wavrun_alarm, esprun_alarm, iacrun_alarm
             write(logunit,102) ' Alarm_state: model date = ',ymd,tod, &
                  ' 1.2.3.6.12.24 run alarms = ',  t1hr_alarm, t2hr_alarm, &
                  t3hr_alarm, t6hr_alarm, t12hr_alarm, t24hr_alarm
             call shr_sys_flush(logunit)
          endif
       endif

       call t_stopf ('CPL:CLOCK_ADVANCE')

       !----------------------------------------------------------
       !| IAC SETUP-SEND
       !----------------------------------------------------------
       if (iac_present .and. iacrun_alarm) then
          call cime_run_iac_setup_send()
       endif

       !----------------------------------------------------------
       !| MAP ATM to OCN
       !   Map a2x fields to ocean mesh
       !  This will be used later in the ice prep and in the
       !  atm/ocn flux calculation
       !  BUT for some sequencing options, have to wait to modify ocean mesh values
       !----------------------------------------------------------
       if (iamin_CPLID .and. (atm_c2_ocn .or. atm_c2_ice)) then
          call cime_comp_barriers(mpicom=mpicom_CPLID, timer='CPL:OCNPRE1_BARRIER')
          call t_drvstartf ('CPL:OCNPRE1',cplrun=.true.,barrier=mpicom_CPLID,hashint=hashint(3))
          call driver_trace_phase_begin('CPL:OCNPRE1', CPLID, trace_ocnpre1)
          if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

          ! save current values of a2x fields on ocean mesh
          call mbGetCellTagVals(mboxid, seq_flds_a2x_fields,a2x_ox_tag_vals,a2x_ox_size)

          ! do all a2o mappings which updates mboxid
          call prep_ocn_calc_a2x_ox(timer='CPL:ocnpre1_atm2ocn')

          ! save the newly mapped a2x values so we can restore them later
          ! without a redundant re-mapping (used below after cime_run_ocn_setup_send)
          call mbGetCellTagVals(mboxid, seq_flds_a2x_fields,a2x_ox_new_tag_vals,a2x_ox_size)

          ! move the proj of atm to ice right after calc of a2x_ox
          ! make a2x_ix using a2x_ox so its just a rearrange
          if (atm_c2_ice .and. ice_prognostic ) then
            ! This is special to avoid remapping atm to ice
            ! Note it is constrained that different prep modules cannot  use or call each other
            a2x_ox => prep_ocn_get_a2x_ox() ! array
            call prep_ice_calc_a2x_ix(a2x_ox, timer='CPL:iceprep_atm2ice')
          endif

          ! Now that a2x_ix is set, put a2x_ox back for these options
          ! RASM_OPTION1 will continue to use new values of a2x_ox
          ! others should not
          if (trim(cpl_seq_option) == 'CESM1_MOD'       .or. &
              trim(cpl_seq_option) == 'CESM1_MOD_TIGHT') then
                call mbSetCellTagVals(mboxid, seq_flds_a2x_fields,a2x_ox_tag_vals,a2x_ox_size)
          endif

          if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
          call driver_trace_end(trace_ocnpre1)
          call t_drvstopf  ('CPL:OCNPRE1',cplrun=.true.,hashint=hashint(3))
       endif

       !----------------------------------------------------------
       !| ATM/OCN SETUP (rasm_option1)
       ! map i,w to ocean, calc atmocn fluxes, do merge, accum on ocean
       !    calc ocn albedos
       !----------------------------------------------------------
       if (ocn_present) then
          if (trim(cpl_seq_option) == 'RASM_OPTION1') then
             call cime_run_atmocn_setup(hashint)
          end if
       endif

       !----------------------------------------------------------
       !| OCN SETUP-SEND (cesm1_mod, cesm1_mod_tight, or rasm_option1)
       ! make ocean time average, send ocean forcing from coupler
       !----------------------------------------------------------
       if (ocn_present .and. ocnrun_alarm) then
          if (trim(cpl_seq_option) == 'CESM1_MOD'       .or. &
              trim(cpl_seq_option) == 'CESM1_MOD_TIGHT' .or. &
              trim(cpl_seq_option) == 'RASM_OPTION1') then
             call cime_run_ocn_setup_send()
          end if
       endif

       !----------------------------------------------------------
       !| MAP ATM to OCN (restore)
       !  For CESM1_MOD and CESM1_MOD_TIGHT, restore the freshly mapped
       !  a2x_ox values that were saved above (before cime_run_ocn_setup_send
       !  temporarily restored the old accumulated values to mboxid).
       !  This avoids a redundant full atm->ocn remapping.
       !----------------------------------------------------------
       if (trim(cpl_seq_option) == 'CESM1_MOD'       .or. &
           trim(cpl_seq_option) == 'CESM1_MOD_TIGHT') then
       if (iamin_CPLID .and. (atm_c2_ocn .or. atm_c2_ice)) then
          call cime_comp_barriers(mpicom=mpicom_CPLID, timer='CPL:OCNPRE1_BARRIER')
          call t_drvstartf ('CPL:OCNPRE1',cplrun=.true.,barrier=mpicom_CPLID,hashint=hashint(3))
          call driver_trace_phase_begin('CPL:OCNPRE1', CPLID, trace_ocnpre1)
          if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

          ! restore the previously saved post-mapping values; no re-mapping needed
          call mbSetCellTagVals(mboxid, seq_flds_a2x_fields,a2x_ox_new_tag_vals,a2x_ox_size)

          if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
          call driver_trace_end(trace_ocnpre1)
          call t_drvstopf  ('CPL:OCNPRE1',cplrun=.true.,hashint=hashint(3))
       endif
       endif

       !----------------------------------------------------------
       !| LND SETUP-SEND
       ! map a2l, merge land, diag, send
       !----------------------------------------------------------
       if (lnd_present .and. lndrun_alarm) then
          call cime_run_lnd_setup_send()
       endif

       !----------------------------------------------------------
       !| ICE SETUP-SEND
       !  map o2i (o2x_ox to o2x_ix)
       !  mrg ice, diag, send
       !----------------------------------------------------------
       if (ice_present .and. icerun_alarm) then
          call cime_run_ice_setup_send()
       endif

       !----------------------------------------------------------
       !| WAV SETUP-SEND
       !----------------------------------------------------------
       if (wav_present .and. wavrun_alarm) then
          call cime_run_wav_setup_send()
       endif

       !----------------------------------------------------------
       !| ROF SETUP-SEND
       !  avg rof, map l2r, a2r, o2r, mrg, diag send
       !----------------------------------------------------------
       if (rof_present .and. rofrun_alarm) then
          call cime_run_rof_setup_send()
       endif

       !----------------------------------------------------------
       !| RUN IAC MODEL
       !----------------------------------------------------------
       if (iac_present .and. iacrun_alarm) then
          call component_run(Eclock_z, iac, iac_run, infodata, &
               seq_flds_x2c_fluxes=seq_flds_x2z_fluxes, &
               seq_flds_c2x_fluxes=seq_flds_z2x_fluxes, &
               comp_prognostic=iac_prognostic, comp_num=comp_num_iac, &
               timer_barrier= 'CPL:IAC_RUN_BARRIER', timer_comp_run='CPL:IAC_RUN', &
               run_barriers=run_barriers, ymd=ymd, tod=tod,comp_layout=iac_layout)
       endif

       !----------------------------------------------------------
       !| RUN ICE MODEL
       !----------------------------------------------------------
       if (ice_present .and. icerun_alarm) then
          call component_run(Eclock_i, ice, ice_run, infodata, &
               seq_flds_x2c_fluxes=seq_flds_x2i_fluxes, &
               seq_flds_c2x_fluxes=seq_flds_i2x_fluxes, &
               comp_prognostic=ice_prognostic, comp_num=comp_num_ice, &
               timer_barrier= 'CPL:ICE_RUN_BARRIER', timer_comp_run='CPL:ICE_RUN', &
               run_barriers=run_barriers, ymd=ymd, tod=tod,comp_layout=ice_layout)
       endif

       !----------------------------------------------------------
       !| RUN LND MODEL
       !----------------------------------------------------------
       if (lnd_present .and. lndrun_alarm) then
          call component_run(Eclock_l, lnd, lnd_run, infodata, &
               seq_flds_x2c_fluxes=seq_flds_x2l_fluxes, &
               seq_flds_c2x_fluxes=seq_flds_l2x_fluxes, &
               comp_prognostic=lnd_prognostic, comp_num=comp_num_lnd, &
               timer_barrier= 'CPL:LND_RUN_BARRIER', timer_comp_run='CPL:LND_RUN', &
               run_barriers=run_barriers, ymd=ymd, tod=tod,comp_layout=lnd_layout)
       endif

       !----------------------------------------------------------
       !| RUN ROF MODEL
       !----------------------------------------------------------
       if (rof_present .and. rofrun_alarm) then
          call component_run(Eclock_r, rof, rof_run, infodata, &
               seq_flds_x2c_fluxes=seq_flds_x2r_fluxes, &
               seq_flds_c2x_fluxes=seq_flds_r2x_fluxes, &
               comp_prognostic=rof_prognostic, comp_num=comp_num_rof, &
               timer_barrier= 'CPL:ROF_RUN_BARRIER', timer_comp_run='CPL:ROF_RUN', &
               run_barriers=run_barriers, ymd=ymd, tod=tod,comp_layout=rof_layout)
       endif

       !----------------------------------------------------------
       !| RUN WAV MODEL
       !----------------------------------------------------------
       if (wav_present .and. wavrun_alarm) then
          call component_run(Eclock_w, wav, wav_run, infodata, &
               seq_flds_x2c_fluxes=seq_flds_x2w_fluxes, &
               seq_flds_c2x_fluxes=seq_flds_w2x_fluxes, &
               comp_prognostic=wav_prognostic, comp_num=comp_num_wav, &
               timer_barrier= 'CPL:WAV_RUN_BARRIER', timer_comp_run='CPL:WAV_RUN', &
               run_barriers=run_barriers, ymd=ymd, tod=tod,comp_layout=wav_layout)
       endif

       !----------------------------------------------------------
       !| RUN OCN MODEL (cesm1_mod_tight)
       !----------------------------------------------------------
       if (ocn_present .and. ocnrun_alarm) then
          if (trim(cpl_seq_option) == 'CESM1_MOD_TIGHT') then
             call component_run(Eclock_o, ocn, ocn_run, infodata, &
                  seq_flds_x2c_fluxes=seq_flds_x2o_fluxes, &
                  seq_flds_c2x_fluxes=seq_flds_o2x_fluxes, &
                  comp_prognostic=ocn_prognostic, comp_num=comp_num_ocn, &
                  timer_barrier= 'CPL:OCNT_RUN_BARRIER', timer_comp_run='CPL:OCNT_RUN', &
                  run_barriers=run_barriers, ymd=ymd, tod=tod,comp_layout=ocn_layout)
          endif
       end if

       !----------------------------------------------------------
       !| IAC RECV-POST
       !----------------------------------------------------------
       if (iac_present .and. iacrun_alarm) then
          call cime_run_iac_recv_post()
       endif

       !----------------------------------------------------------
       !| OCN RECV-POST (cesm1_mod_tight)
       !----------------------------------------------------------
       if (ocn_present .and. ocnnext_alarm) then
          if (trim(cpl_seq_option) == 'CESM1_MOD_TIGHT') then
             call cime_run_ocn_recv_post()
          endif
       end if

       !----------------------------------------------------------
       !| ATM/OCN SETUP (cesm1_mod or cesm1_mod_tight)
       !----------------------------------------------------------
       ! The following maps to the ocean, computes atm/ocn fluxes, merges to the ocean,
       ! accumulates ocn input and computes ocean albedos
       if (ocn_present) then
          if (trim(cpl_seq_option) == 'CESM1_MOD'       .or. &
              trim(cpl_seq_option) == 'CESM1_MOD_TIGHT') then
             call cime_run_atmocn_setup(hashint)
          end if
       endif

       !----------------------------------------------------------
       !| LND RECV-POST
       !----------------------------------------------------------
       if (lnd_present .and. lndrun_alarm) then
          call cime_run_lnd_recv_post()
       endif

       !----------------------------------------------------------
       !| GLC SETUP-SEND
       !----------------------------------------------------------
       if (glc_present) then
          if (glcrun_alarm) then
             call cime_run_glc_setup_send(lnd2glc_averaged_now, prep_glc_accum_avg_called)
          else
             if (iamin_CPLID) call prep_glc_zero_fields()
          endif
       endif

       ! ------------------------------------------------------------------------
       ! Also average lnd2glc fields if needed for requested l2x1yrg auxiliary history
       ! files, even if running with a stub glc model.
       ! ------------------------------------------------------------------------

       if (do_hist_l2x1yrg .and. iamin_CPLID .and. glcrun_avg_alarm .and. &
            .not. prep_glc_accum_avg_called) then
          ! Checking .not. prep_glc_accum_avg_called ensures that we don't do this
          ! averaging a second time if we already did it above (because we're running with
          ! a prognostic glc model).
          call cime_run_glc_accum_avg(lnd2glc_averaged_now, prep_glc_accum_avg_called)
       end if

       !----------------------------------------------------------
       !| ROF RECV-POST
       !----------------------------------------------------------
       if (rof_present .and. rofrun_alarm) then
          call cime_run_rof_recv_post()
       endif
       if (rof_present) then
          if (iamin_CPLID) then

             call cime_comp_barriers(mpicom=mpicom_CPLID, timer='CPL:ROFPOST_BARRIER')
             call t_drvstartf  ('CPL:ROFPOST',cplrun=.true.,barrier=mpicom_CPLID)
             call driver_trace_phase_begin('CPL:ROFPOST', CPLID, trace_rofpost)
             if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)
             if (do_hist_r2x) then
                ! Write coupler's hr2x file at 24 hour marks,
                ! and at the end of the run interval, even if that's not at a 24 hour mark.
                write_hist_alarm = t24hr_alarm .or. stop_alarm

                call t_startf('CPL:seq_hist_writeaux-r2x')
                do eri = 1,num_inst_rof
                   inst_suffix =  component_get_suffix(rof(eri))
                   call seq_hist_writeaux(infodata, EClock_d, rof(eri), flow='c2x', &
                        aname='r2x',dname='domrb',inst_suffix=trim(inst_suffix),  &
                        nx=rof_nx, ny=rof_ny, nt=1, write_now=write_hist_alarm)
                enddo
                call t_stopf('CPL:seq_hist_writeaux-r2x')

             endif
             call driver_trace_end(trace_rofpost)
             call t_drvstopf  ('CPL:ROFPOST', cplrun=.true.)

          endif
       endif
       !----------------------------------------------------------
       !| Budget with old fractions
       !----------------------------------------------------------
       if (do_budgets) then
          call cime_run_calc_budgets1()
       endif

       !----------------------------------------------------------
       !| ICE RECV-POST
       !----------------------------------------------------------
       if (ice_present .and. icerun_alarm) then
          call cime_run_ice_recv_post()
       endif

       !----------------------------------------------------------
       !| Update fractions based on new ice fractions
       !----------------------------------------------------------
       call cime_run_update_fractions()

       !----------------------------------------------------------
       !| ATM/OCN SETUP (rasm_option2)
       !----------------------------------------------------------
       ! The following maps to the ocean, computes atm/ocn fluxes, merges to the ocean,
       ! accumulates ocn input and computes ocean albedos
       if (ocn_present) then
          if (trim(cpl_seq_option) == 'RASM_OPTION2') then
             call cime_run_atmocn_setup(hashint)
          end if
       endif

       !----------------------------------------------------------
       !| OCN SETUP-SEND (rasm_option2)
       !----------------------------------------------------------
       if (ocn_present .and. ocnrun_alarm) then
          if (trim(cpl_seq_option) == 'RASM_OPTION2') then
             call cime_run_ocn_setup_send()
          end if
       endif

       !----------------------------------------------------------
       !| ATM SETUP-SEND
       !----------------------------------------------------------
       if (atm_present .and. atmrun_alarm) then
          call cime_run_atm_setup_send()
       endif

       !----------------------------------------------------------
       !| RUN OCN MODEL (NOT cesm1_mod_tight)
       !----------------------------------------------------------
       if (ocn_present .and. ocnrun_alarm) then
          if (trim(cpl_seq_option) == 'CESM1_MOD'    .or. &
              trim(cpl_seq_option) == 'RASM_OPTION1' .or. &
              trim(cpl_seq_option) == 'RASM_OPTION2') then
             call component_run(Eclock_o, ocn, ocn_run, infodata, &
                  seq_flds_x2c_fluxes=seq_flds_x2o_fluxes, &
                  seq_flds_c2x_fluxes=seq_flds_o2x_fluxes, &
                  comp_prognostic=ocn_prognostic, comp_num=comp_num_ocn, &
                  timer_barrier= 'CPL:OCN_RUN_BARRIER', timer_comp_run='CPL:OCN_RUN', &
                  run_barriers=run_barriers, ymd=ymd, tod=tod,comp_layout=ocn_layout)
          endif
       end if

       !----------------------------------------------------------
       !| RUN ATM MODEL
       !----------------------------------------------------------
       if (atm_present .and. atmrun_alarm) then
          call component_run(Eclock_a, atm, atm_run, infodata, &
               seq_flds_x2c_fluxes=seq_flds_x2a_fluxes, &
               seq_flds_c2x_fluxes=seq_flds_a2x_fluxes, &
               comp_prognostic=atm_prognostic, comp_num=comp_num_atm, &
               timer_barrier= 'CPL:ATM_RUN_BARRIER', timer_comp_run='CPL:ATM_RUN', &
               run_barriers=run_barriers, ymd=ymd, tod=tod, comp_layout=atm_layout)
       endif

       !----------------------------------------------------------
       !| RUN GLC MODEL
       !----------------------------------------------------------
       if (glc_present .and. glcrun_alarm) then
          call component_run(Eclock_g, glc, glc_run, infodata, &
               seq_flds_x2c_fluxes=seq_flds_x2g_fluxes, &
               seq_flds_c2x_fluxes=seq_flds_g2x_fluxes, &
               comp_prognostic=glc_prognostic, comp_num=comp_num_glc, &
               timer_barrier= 'CPL:GLC_RUN_BARRIER', timer_comp_run='CPL:GLC_RUN', &
               run_barriers=run_barriers, ymd=ymd, tod=tod,comp_layout=glc_layout)
       endif

       !----------------------------------------------------------
       !| WAV RECV-POST
       !----------------------------------------------------------
       if (wav_present .and. wavrun_alarm) then
          call cime_run_wav_recv_post()
       endif

       !----------------------------------------------------------
       !| GLC RECV-POST
       !----------------------------------------------------------
       if (glc_present .and. glcrun_alarm) then
          call cime_run_glc_recv_post()
       endif

       !----------------------------------------------------------
       !| ATM RECV-POST
       !----------------------------------------------------------
       if (atm_present .and. atmrun_alarm) then
          call cime_run_atm_recv_post
       endif


       !----------------------------------------------------------
       !| Budget with new fractions
       !----------------------------------------------------------
       if (do_budgets) then
          call cime_run_calc_budgets2()
       endif

       !----------------------------------------------------------
       !| OCN RECV-POST (NOT cesm1_mod_tight)
       !----------------------------------------------------------
       if (ocn_present .and. ocnnext_alarm) then
          if (trim(cpl_seq_option) == 'CESM1_MOD'    .or. &
              trim(cpl_seq_option) == 'RASM_OPTION1' .or. &
              trim(cpl_seq_option) == 'RASM_OPTION2') then
             call cime_run_ocn_recv_post()
          end if
       end if

       !----------------------------------------------------------
       !| Write driver restart file
       !----------------------------------------------------------
       call cime_run_write_restart(drv_pause, restart_alarm, drv_resume_file)

       !----------------------------------------------------------
       !| Write history file, only AVs on CPLID
       !----------------------------------------------------------
       call cime_run_write_history(lnd2glc_averaged_now)

       !----------------------------------------------------------
       !| RUN ESP MODEL
       !----------------------------------------------------------
       if (esp_present .and. esprun_alarm) then
          ! Make sure that all couplers are here in multicoupler mode before running ESP component
          if (num_inst_driver > 1) then
             call mpi_barrier(global_comm, ierr)
          end if
          ! Gather up each instance's 'resume' files (written before 'pause')
          do eai = 1, num_inst_atm
             call seq_resume_store_comp(atm(eai)%oneletterid,                 &
                  atm(eai)%cdata_cc%resume_filename, num_inst_atm,            &
                  ATMID(eai), component_get_iamroot_compid(atm(eai)))
          end do
          do eli = 1, num_inst_lnd
             call seq_resume_store_comp(lnd(eli)%oneletterid,                 &
                  lnd(eli)%cdata_cc%resume_filename, num_inst_lnd,            &
                  LNDID(eli), component_get_iamroot_compid(lnd(eli)))
          end do
          do eoi = 1, num_inst_ocn
             call seq_resume_store_comp(ocn(eoi)%oneletterid,                 &
                  ocn(eoi)%cdata_cc%resume_filename, num_inst_ocn,            &
                  OCNID(eoi), component_get_iamroot_compid(ocn(eoi)))
          end do
          do eii = 1, num_inst_ice
             call seq_resume_store_comp(ice(eii)%oneletterid,                 &
                  ice(eii)%cdata_cc%resume_filename, num_inst_ice,            &
                  ICEID(eii), component_get_iamroot_compid(ice(eii)))
          end do
          do eri = 1, num_inst_rof
             call seq_resume_store_comp(rof(eri)%oneletterid,                 &
                  rof(eri)%cdata_cc%resume_filename, num_inst_rof,            &
                  ROFID(eri), component_get_iamroot_compid(rof(eri)))
          end do
          do egi = 1, num_inst_glc
             call seq_resume_store_comp(glc(egi)%oneletterid,                 &
                  glc(egi)%cdata_cc%resume_filename, num_inst_glc,            &
                  GLCID(egi), component_get_iamroot_compid(glc(egi)))
          end do
          do ewi = 1, num_inst_wav
             call seq_resume_store_comp(wav(ewi)%oneletterid,                 &
                  wav(ewi)%cdata_cc%resume_filename, num_inst_wav,            &
                  WAVID(ewi), component_get_iamroot_compid(wav(ewi)))
          end do
          ! Here we pass 1 as num_inst_driver as num_inst_driver is used inside
          call seq_resume_store_comp('x', drv_resume_file, 1,                 &
               driver_id, iamroot_CPLID)
          call component_run(Eclock_e, esp, esp_run, infodata,                &
               comp_prognostic=esp_prognostic, comp_num=comp_num_esp,         &
               timer_barrier= 'CPL:ESP_RUN_BARRIER', timer_comp_run='CPL:ESP_RUN', &
               run_barriers=run_barriers, ymd=ymd, tod=tod,comp_layout=esp_layout)

          !---------------------------------------------------------------------
          !| ESP computes resume options for other components -- update everyone
          !---------------------------------------------------------------------
          call seq_resume_get_files('a', resume_files)
          if (associated(resume_files)) then
             do eai = 1, num_inst_atm
                atm(eai)%cdata_cc%resume_filename = resume_files(ATMID(eai))
             end do
          end if
          call seq_resume_get_files('l', resume_files)
          if (associated(resume_files)) then
             do eli = 1, num_inst_lnd
                lnd(eli)%cdata_cc%resume_filename = resume_files(LNDID(eli))
             end do
          end if
          call seq_resume_get_files('o', resume_files)
          if (associated(resume_files)) then
             do eoi = 1, num_inst_ocn
                ocn(eoi)%cdata_cc%resume_filename = resume_files(OCNID(eoi))
             end do
          end if
          call seq_resume_get_files('i', resume_files)
          if (associated(resume_files)) then
             do eii = 1, num_inst_ice
                ice(eii)%cdata_cc%resume_filename = resume_files(ICEID(eii))
             end do
          end if
          call seq_resume_get_files('r', resume_files)
          if (associated(resume_files)) then
             do eri = 1, num_inst_rof
                rof(eri)%cdata_cc%resume_filename = resume_files(ROFID(eri))
             end do
          end if
          call seq_resume_get_files('g', resume_files)
          if (associated(resume_files)) then
             do egi = 1, num_inst_glc
                glc(egi)%cdata_cc%resume_filename = resume_files(GLCID(egi))
             end do
          end if
          call seq_resume_get_files('w', resume_files)
          if (associated(resume_files)) then
             do ewi = 1, num_inst_wav
                wav(ewi)%cdata_cc%resume_filename = resume_files(WAVID(ewi))
             end do
          end if
          call seq_resume_get_files('x', resume_files)
          if (associated(resume_files)) then
             drv_resume_file = resume_files(driver_id)
          end if
       end if

       !----------------------------------------------------------
       !| RESUME (read restart) if signaled
       !----------------------------------------------------------
       if (drv_resume)  then
          if (iamroot_CPLID) then
             write(logunit,103) subname,' Reading restart (resume) file ',trim(drv_resume_file)
             call shr_sys_flush(logunit)
          end if
          if (iamin_CPLID) then
             call cime_comp_barriers(mpicom=mpicom_CPLID, timer='CPL:RESTART_READ_BARRIER')
             call t_drvstartf ('CPL:RESTART_READ',cplrun=.true.,barrier=mpicom_CPLID)
             call driver_trace_phase_begin('CPL:RESTART_READ', CPLID, trace_restart_read)
             call t_startf('CPL:seq_rest_read')

             if (iamroot_CPLID) then
               write(logunit,103) subname,' resume by moab restart file ','moab_'//trim(drv_resume_file)
               call shr_sys_flush(logunit)
             end if
             call seq_rest_mb_read(drv_resume_file, infodata, samegrid_al, samegrid_lr)

             call t_stopf('CPL:seq_rest_read')
             call driver_trace_end(trace_restart_read)
             call t_drvstopf  ('CPL:RESTART_READ',cplrun=.true.)
          end if
          ! Clear the resume file so we don't try to read it again
          drv_resume = .FALSE.
          drv_resume_file = ' '
       end if

       !----------------------------------------------------------
       !| Timing and memory diagnostics
       !----------------------------------------------------------

       call t_drvstartf ('CPL:TSTAMP_WRITE',cplrun=.true.)
       if (tod == 0 .or. info_debug > 1) then
          if (iamroot_CPLID) then
             call date_and_time(dstr,tstr)
             Time_estep = mpi_wtime()
             cktime = time_estep-time_bstep
             cktime_acc(1) = cktime_acc(1) + cktime
             cktime_cnt(1) = cktime_cnt(1) + 1
#ifndef CPL_BYPASS
             write(logunit,101) ' tStamp_write: model date = ',ymd,tod, &
                  ' wall clock = ',dstr(1:4),'-',dstr(5:6),'-',dstr(7:8),' ',&
                  tstr(1:2),':',tstr(3:4),':',tstr(5:6), &
                  ' avg dt = ',cktime_acc(1)/cktime_cnt(1),' dt = ',cktime
#endif
             Time_bstep = mpi_wtime()
             call shr_sys_flush(logunit)
             if(cktime > max_cplstep_time .and. max_cplstep_time > 0.0) then
                call shr_sys_abort(subname//'Wall clock time exceeds max_cplstep_time')
             else if(max_cplstep_time < -0.05) then
                ! if max_cplstep_time is < 0 we use abs(max_cplstep_time)
                ! times the initial cktime value as a threshhold
                max_cplstep_time = -(max_cplstep_time)*cktime
             endif
          endif
       end if
       if (tod == 0 .and. wall_time_limit > 0.0_r8 .and. .not. force_stop) then
          time_erun = mpi_wtime()
          ! time_*run is seconds, wall_time_limit is hours
          wall_time = (time_erun - time_brun) / 3600._r8   ! convert secs to hrs
          write(logunit,109) subname//' check wall_time_limit: ',wall_time, wall_time_limit
          if (wall_time > wall_time_limit) then
             force_stop = .true.
             force_stop_tod = 0
             if (trim(force_stop_at) == 'month') then
                call shr_cal_date2ymd(ymd,year,month,day)
                month = month + 1
                do while (month > 12)
                   month = month - 12
                   year = year + 1
                enddo
                call shr_cal_ymd2date(year,month,1,force_stop_ymd)
             elseif (trim(force_stop_at) == 'year') then  ! next year
                call shr_cal_date2ymd(ymd,year,month,day)
                call shr_cal_ymd2date(year+1,1,1,force_stop_ymd)
             elseif (trim(force_stop_at) == 'day') then   ! next day
                ymdtmp = ymd
                call shr_cal_advDateInt(1,'days'  ,ymdtmp,0,force_stop_ymd,todtmp,calendar)
             else    ! day is default
                ymdtmp = ymd
                call shr_cal_advDateInt(1,'days'  ,ymdtmp,0,force_stop_ymd,todtmp,calendar)
             endif
             write(logunit,108) subname//' reached wall_time_limit (hours) =',wall_time_limit, &
                  ' :stop at ',force_stop_ymd
          endif
       endif
#ifndef CPL_BYPASS
       if (tod == 0 .or. info_debug > 1 .or. (mod(tod, info_mprof_dt) == 0)) then

          !! Report on memory usage
          call shr_mem_getusage(msize,mrss)

          !! For now, just look at the first instance of each component
          if ((tod == 0 .or. info_debug > 1) .and. &
              (iamroot_CPLID .or. &
               ocn(ens1)%iamroot_compid .or. &
               atm(ens1)%iamroot_compid .or. &
               lnd(ens1)%iamroot_compid .or. &
               ice(ens1)%iamroot_compid .or. &
               glc(ens1)%iamroot_compid .or. &
               wav(ens1)%iamroot_compid .or. &
               rof(ens1)%iamroot_compid .or. &
               iac(ens1)%iamroot_compid .or. &
               info_mprof == 2)) then

             write(logunit,105) ' memory_write: model date = ',ymd,tod, &
                  ' memory = ',msize,' MB (highwater)    ',mrss,' MB (usage)', &
                  '  (pe=',iam_GLOID,' comps=',trim(complist)//')'
          endif
          if (info_mprof > 0) then ! memory profiling is enabled
             call mpi_gather (msize, 1, mpi_real8, &
                              msizeOnTask, 1, mpi_real8, &
                              cpl_rootpe, mpicom_GLOID, ierr)
             call mpi_gather (mrss, 1, mpi_real8, &
                              mrssOnTask, 1, mpi_real8, &
                              cpl_rootpe, mpicom_GLOID, ierr)

             if (info_mprof > 2) then ! aggregate task-level to node-level mem-usage
                msizeOnNode(:) = 0
                mrssOnNode(:) = 0
                do i=0,npes_GLOID-1
                   nodeId = driver_task_node_map(i)
                   msizeOnNode(nodeId) =  msizeOnNode(nodeId) + msizeOnTask(i)
                   mrssOnNode(nodeId)  =  mrssOnNode(nodeId)  + mrssOnTask(i)
                enddo
             endif

             if (iamroot_CPLID) then
                ! log memory highwater and usage
                write(c_ymdtod,'(f14.5)') ymd+tod/86400.
                if (info_mprof == 2) then      ! log each task
                   !---YMMDD.HHMMSS,--1234.567,--1234.567, msize,mrss (in MB) for each task
                   write(mlog,112) c_ymdtod, &
                      (msizeOnTask(i),mrssOnTask(i),i=0,npes_GLOID-1)
                else if (info_mprof == 1) then ! ROOTPEs only
                   write(mlog,113) c_ymdtod, &
                      (/msizeOnTask(iam_GLOID), mrssOnTask(iam_GLOID),  &
                      & msizeOnTask(atm_rootpe),mrssOnTask(atm_rootpe), &
                      & msizeOnTask(lnd_rootpe),mrssOnTask(lnd_rootpe), &
                      & msizeOnTask(ice_rootpe),mrssOnTask(ice_rootpe), &
                      & msizeOnTask(ocn_rootpe),mrssOnTask(ocn_rootpe), &
                      & msizeOnTask(glc_rootpe),mrssOnTask(glc_rootpe), &
                      & msizeOnTask(rof_rootpe),mrssOnTask(rof_rootpe), &
                      & msizeOnTask(wav_rootpe),mrssOnTask(wav_rootpe), &
                      & msizeOnTask(iac_rootpe),mrssOnTask(iac_rootpe)/)
                else if (info_mprof == 4) then  ! log each node
                   write(mlog,112) c_ymdtod, &
                      (msizeOnNode(i),mrssOnNode(i),i=0,driver_nnodes-1)
                else if (info_mprof == 3) then  ! log ROOTPE nodes
                   write(mlog,113) c_ymdtod, &
                      (/msizeOnNode(driver_task_node_map(iam_GLOID)),  &
                      &  mrssOnNode(driver_task_node_map(iam_GLOID)),  &
                      & msizeOnNode(driver_task_node_map(atm_rootpe)), &
                      &  mrssOnNode(driver_task_node_map(atm_rootpe)), &
                      & msizeOnNode(driver_task_node_map(lnd_rootpe)), &
                      &  mrssOnNode(driver_task_node_map(lnd_rootpe)), &
                      & msizeOnNode(driver_task_node_map(ice_rootpe)), &
                      &  mrssOnNode(driver_task_node_map(ice_rootpe)), &
                      & msizeOnNode(driver_task_node_map(ocn_rootpe)), &
                      &  mrssOnNode(driver_task_node_map(ocn_rootpe)), &
                      & msizeOnNode(driver_task_node_map(glc_rootpe)), &
                      &  mrssOnNode(driver_task_node_map(glc_rootpe)), &
                      & msizeOnNode(driver_task_node_map(rof_rootpe)), &
                      &  mrssOnNode(driver_task_node_map(rof_rootpe)), &
                      & msizeOnNode(driver_task_node_map(wav_rootpe)), &
                      &  mrssOnNode(driver_task_node_map(wav_rootpe)), &
                      & msizeOnNode(driver_task_node_map(iac_rootpe)), &
                      &  mrssOnNode(driver_task_node_map(iac_rootpe))/)
                else
                   write(logunit,*) "cime_run: valid info_mprof values:0-4; given:",info_mprof
                endif
             endif ! iamroot_CPLID
          endif ! info_mprof > 0
       endif ! tod == 0
#endif
       if (info_debug > 1) then
          if (iamroot_CPLID) then
             call seq_infodata_GetData(infodata,nextsw_cday=nextsw_cday)
             !            write(logunit,106) ' nextsw_cday = ',nextsw_cday
             write(logunit,*) '  nextsw_cday = ',nextsw_cday
          endif
       endif
       call t_drvstopf  ('CPL:TSTAMP_WRITE',cplrun=.true.)

       call t_stopf  ('CPL:RUN_LOOP', hashint(1))

       ! --- Write out performance data
       call t_startf  ('CPL:TPROF_WRITE')
       if ((tprof_alarm) .or. ((tod == 0) .and. in_first_day)) then

          if ((tod == 0) .and. in_first_day) then
             in_first_day = .false.
          endif

          write(timing_file,'(a,i8.8,a1,i5.5)') &
                trim(tchkpt_dir)//"/model_timing"//trim(cpl_inst_tag)//"_",ymd,"_",tod

          call t_set_prefixf("CPL:RUN_LOOP_")
          call cime_write_performance_checkpoint(output_perf,timing_file,mpicom_GLOID)
          call t_unset_prefixf()

       endif
       call t_stopf  ('CPL:TPROF_WRITE')

       if (barrier_alarm) then
          call t_drvstartf  ('CPL:BARRIERALARM',cplrun=.true.)
          call mpi_barrier(mpicom_GLOID,ierr)
          call t_drvstopf   ('CPL:BARRIERALARM',cplrun=.true.)
       endif

    enddo   ! driver run loop
    ! A terminal boundary closes the last observed coupling-step interval.
    call driver_trace_step(ymd, tod)

    !|----------------------------------------------------------
    !| End of driver time step loop
    !|---------------------------------------------------------

    call t_startf ('CPL:RUN_LOOP_BSTOP')
    call mpi_barrier(mpicom_GLOID,ierr)
    call t_stopf ('CPL:RUN_LOOP_BSTOP')

    call seq_resume_free()
    Time_end = mpi_wtime()

  end subroutine cime_run

  !===============================================================================
  !*******************************************************************************
  !===============================================================================

  subroutine cime_final()

    use shr_pio_mod, only : shr_pio_finalize
    use shr_wv_sat_mod, only: shr_wv_sat_final

    !------------------------------------------------------------------------
    ! Finalization of all models
    !------------------------------------------------------------------------

    call t_barrierf ('CPL:FINAL_BARRIER', mpicom_GLOID)
    call driver_trace_set_phase(driver_trace_final)
    call t_startf ('CPL:FINAL')
    call t_adj_detailf(+1)

    call t_startf('CPL:cime_final')
    call t_adj_detailf(+1)

    call seq_timemgr_EClockGetData( EClock_d, stepno=endstep)
    call shr_mem_getusage(msize,mrss)

    call component_final(EClock_w, iac, iac_final)
    call component_final(EClock_w, wav, wav_final)
    call component_final(EClock_g, glc, glc_final)
    call component_final(EClock_o, ocn, ocn_final)
    call component_final(EClock_i, ice, ice_final)
    call component_final(EClock_r, rof, rof_final)
    call component_final(EClock_l, lnd, lnd_final)
    call component_final(EClock_a, atm, atm_final)

    ! Finalize the rpointer manager. The manager can't always tell the earliest
    ! time at which it can safely remove the backup rpointer files; pass
    ! .true. here to force their removal if they still exist, because we now are
    ! certain they can be removed.
    call rpointer_manage(.true.)

    !------------------------------------------------------------------------
    ! End the run cleanly
    !------------------------------------------------------------------------

    call shr_wv_sat_final()
    call shr_pio_finalize( )

    call shr_mpi_min(msize ,msize0,mpicom_GLOID,' driver msize0', all=.true.)
    call shr_mpi_max(msize ,msize1,mpicom_GLOID,' driver msize1', all=.true.)
    call shr_mpi_min(mrss  ,mrss0,mpicom_GLOID,'  driver mrss0',  all=.true.)
    call shr_mpi_max(mrss  ,mrss1,mpicom_GLOID,'  driver mrss1',  all=.true.)

    if (iamroot_CPLID )then
       call seq_timemgr_EClockGetData( EClock_d, curr_ymd=ymd, curr_tod=tod, dtime=dtime)
       simDays = (endStep-begStep)*dtime/(24._r8*3600._r8)
       write(logunit,'(//)')
       write(logunit,FormatA) subname, 'SUCCESSFUL TERMINATION OF CPL7-MOAB in '//trim(cime_model)
       write(logunit,FormatD) subname, '  at YMD,TOD = ',ymd,tod
       write(logunit,FormatR) subname, '# simulated days (this run) = ', simDays
       write(logunit,FormatR) subname, 'compute time (hrs)          = ', (Time_end-Time_begin)/3600._r8
       if ( (Time_end /= Time_begin) .and. (simDays /= 0.0_r8) )then
          SYPD = shr_const_cday*simDays/(days_per_year*(Time_end-Time_begin))
          write(logunit,FormatR) subname, '# simulated years / cmp-day = ', SYPD
       endif
       write(logunit,FormatR) subname,' pes min memory highwater  (MB)  = ',msize0
       write(logunit,FormatR) subname,' pes max memory highwater  (MB)  = ',msize1
       write(logunit,FormatR) subname,' pes min memory last usage (MB)  = ',mrss0
       write(logunit,FormatR) subname,' pes max memory last usage (MB)  = ',mrss1
       write(logunit,'(//)')
       close(logunit)
       if (info_mprof > 0) then
          close(mlog)
          call shr_file_freeUnit(mlog)
       endif
    endif
    if (info_mprof > 0) then
       deallocate(msizeOnTask, mrssOnTask)
       if (info_mprof > 2) then
          deallocate(msizeOnNode, mrssOnNode, driver_task_node_map)
       endif
    endif

    call t_adj_detailf(-1)
    call t_stopf('CPL:cime_final')

    call t_adj_detailf(-1)
    call t_stopf  ('CPL:FINAL')

    call t_set_prefixf("CPL:FINAL_")

    call t_startf("sync1_tprf")
    call mpi_barrier(mpicom_GLOID,ierr)
    call t_stopf("sync1_tprf")

    if (output_perf) then
       call t_prf(trim(timing_dir)//'/model_timing'//trim(cpl_inst_tag), &
            mpicom=mpicom_GLOID, output_thispe=output_perf)
    else
       call t_prf(trim(timing_dir)//'/model_timing'//trim(cpl_inst_tag), &
            mpicom=mpicom_GLOID)
    endif

    call t_unset_prefixf()

    call driver_trace_finalize()
    call t_finalizef()

  end subroutine cime_final

  !===============================================================================
  !*******************************************************************************
  !===============================================================================

  subroutine cime_printlogheader()

    !-----------------------------------------------------------------------
    !
    ! Purpose: Print basic information on what this driver program is
    ! to the logfile.
    !
    !-----------------------------------------------------------------------
    !
    ! Local variables
    !

    character(len=8) :: cdate          ! System date
    character(len=8) :: ctime          ! System time
    integer          :: values(8)
    character        :: date*8, time*10, zone*5

    !-------------------------------------------------------------------------------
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
    write(logunit,F00) '------------------------------------------------------------'
    write(logunit,F00) '                      CPL7-MOAB                             '
    write(logunit,F00) '------------------------------------------------------------'
    write(logunit,F00) '            (Online documentation is available              '
    write(logunit,F00) '                https://docs.e3sm.org)             '
    write(logunit,F00) '     License information is available as a link from above  '
    write(logunit,F00) '------------------------------------------------------------'
    write(logunit,F00) '                     MODEL ',trim(cime_model)
    write(logunit,F00) '------------------------------------------------------------'
    write(logunit,F00) '                DATE ',cdate, ' TIME ', ctime
    write(logunit,F00) '------------------------------------------------------------'
    write(logunit,*)' '
    write(logunit,*)' '

  end subroutine cime_printlogheader

  !===============================================================================

  subroutine cime_comp_barriers(mpicom, timer)
    integer         , intent(in) :: mpicom
    character(len=*), intent(in) :: timer
    integer :: ierr

    if (run_barriers) then
       call t_drvstartf (trim(timer))
       call mpi_barrier(mpicom,ierr)
       call t_drvstopf (trim(timer))
    endif
  end subroutine cime_comp_barriers

  !===============================================================================

  subroutine cime_cpl_init(comm_in, comm_out, num_inst_driver, id)
    !-----------------------------------------------------------------------
    !
    ! Initialize multiple coupler instances, if requested
    !
    !-----------------------------------------------------------------------

    implicit none

    integer , intent(in) :: comm_in
    integer , intent(out) :: comm_out
    integer , intent(out)   :: num_inst_driver
    integer , intent(out)   :: id      ! instance ID, starts from 1
    !
    ! Local variables
    !
    integer :: ierr, mype, nu, numpes !, pes
    integer :: ninst_driver, drvpes
    character(len=*),    parameter :: subname = '(cime_cpl_init) '

    namelist /cime_driver_inst/ ninst_driver

    call shr_mpi_commrank(comm_in, mype  , ' cime_cpl_init')
    call shr_mpi_commsize(comm_in, numpes, ' cime_cpl_init')

    num_inst_driver = 1
    id    = 1 ! For compatiblity with component instance numbering

    if (mype == 0) then
       ! Read coupler namelist if it exists
       ninst_driver = 1
       nu = shr_file_getUnit()
       open(unit = nu, file = NLFileName, status = 'old', iostat = ierr)
       rewind(unit = nu)
       ierr = 1
       do while ( ierr /= 0 )
          read(unit = nu, nml = cime_driver_inst, iostat = ierr)
          if (ierr < 0) then
             call shr_sys_abort( subname//':: namelist read returns an'// &
                  ' end of file or end of record condition' )
          endif
       enddo
       close(unit = nu)
       call shr_file_freeUnit(nu)
       num_inst_driver = max(ninst_driver, 1)
    end if

    call shr_mpi_bcast(num_inst_driver, comm_in, 'ninst_driver')

    if (mod(numpes, num_inst_driver) /= 0) then
       call shr_sys_abort(subname // &
            ' : Total PE number must be a multiple of coupler instance number')
    end if

    if (num_inst_driver == 1) then
       call mpi_comm_dup(comm_in, comm_out, ierr)
       call shr_mpi_chkerr(ierr,subname//' mpi_comm_dup')
    else
       id = mype * num_inst_driver / numpes + 1
       call mpi_comm_split(comm_in, id, 0, comm_out, ierr)
       call shr_mpi_chkerr(ierr,subname//' mpi_comm_split')
    end if
    call shr_mpi_commsize(comm_out, drvpes, ' cime_cpl_init')

  end subroutine cime_cpl_init

  !===============================================================================

  subroutine cime_run_atmocn_fluxes(hashint)
    use seq_comm_mct , only :  mbaxid, mboxid, mbofxid
    integer, intent(inout) :: hashint(:)

    !----------------------------------------------------------
    !| atm/ocn flux on atm grid
    !----------------------------------------------------------
    integer(c_int64_t) :: trace_atmocna_fluxa
    integer(c_int64_t) :: trace_atmocnp_fluxo

    if (trim(aoflux_grid) == 'atm') then
       ! compute o2x_ax for flux_atmocn, will be updated before atm merge
       ! do not use fractions because fractions here are NOT consistent with fractions in atm_mrg
       if (ocn_c2_atm) call prep_atm_calc_o2x_ax(timer='CPL:atmoca_ocn2atm')

       call t_drvstartf ('CPL:atmocna_fluxa',barrier=mpicom_CPLID, hashint=hashint(6))
       call driver_trace_phase_begin('CPL:atmocna_fluxa', CPLID, trace_atmocna_fluxa)
       do exi = 1,num_inst_xao
          eai = mod((exi-1),num_inst_atm) + 1
          eoi = mod((exi-1),num_inst_ocn) + 1
          efi = mod((exi-1),num_inst_frc) + 1
          a2x_ax => component_get_c2x_cx(atm(eai))
          o2x_ax => prep_atm_get_o2x_ax()    ! array over all instances
          xao_ax => prep_aoflux_get_xao_ax() ! array over all instances
          ! TODO:  Fix this so it works with fluxes on atm mesh.  Need mbafxid
          call seq_flux_atmocn_moab(infodata, tod, dtime, a2x_ax, o2x_ax(eoi), xao_ax(exi), mbaxid, mbofxid)
       enddo
       call driver_trace_end(trace_atmocna_fluxa)
       call t_drvstopf  ('CPL:atmocna_fluxa',hashint=hashint(6))

       if (atm_c2_ocn) call prep_aoflux_calc_xao_ox(timer='CPL:atmocna_atm2ocn')
    endif  ! aoflux_grid

    !----------------------------------------------------------
    !| atm/ocn flux on ocn grid
    !----------------------------------------------------------
    if (trim(aoflux_grid) == 'ocn') then
       call t_drvstartf ('CPL:atmocnp_fluxo',barrier=mpicom_CPLID, hashint=hashint(6))
       call driver_trace_phase_begin('CPL:atmocnp_fluxo', CPLID, trace_atmocnp_fluxo)
       do exi = 1,num_inst_xao
          eai = mod((exi-1),num_inst_atm) + 1
          eoi = mod((exi-1),num_inst_ocn) + 1
          efi = mod((exi-1),num_inst_frc) + 1
          a2x_ox => prep_ocn_get_a2x_ox()
          o2x_ox => component_get_c2x_cx(ocn(eoi))
          xao_ox => prep_aoflux_get_xao_ox()
          call seq_flux_atmocn_moab(infodata, tod, dtime, a2x_ox(eai), o2x_ox, xao_ox(exi), mboxid, mbofxid)
       enddo
       call driver_trace_end(trace_atmocnp_fluxo)
       call t_drvstopf  ('CPL:atmocnp_fluxo',hashint=hashint(6))
    endif  ! aoflux_grid

  end subroutine cime_run_atmocn_fluxes

!----------------------------------------------------------------------------------

  subroutine cime_run_ocn_albedos(hashint)
    integer, intent(inout) :: hashint(:)

    integer(c_int64_t) :: trace_atmocnp_ocnalb

    call t_drvstartf ('CPL:atmocnp_ocnalb', barrier=mpicom_CPLID, hashint=hashint(5))
    call driver_trace_phase_begin('CPL:atmocnp_ocnalb', CPLID, trace_atmocnp_ocnalb)
    do exi = 1,num_inst_xao
       efi = mod((exi-1),num_inst_frc) + 1
       eai = mod((exi-1),num_inst_atm) + 1
       xao_ox => prep_aoflux_get_xao_ox()        ! array over all instances
       a2x_ox => prep_ocn_get_a2x_ox()
       call seq_flux_ocnalb(infodata, ocn(1), a2x_ox(eai), fractions_ox(efi), xao_ox(exi))
    enddo
    call driver_trace_end(trace_atmocnp_ocnalb)
    call t_drvstopf  ('CPL:atmocnp_ocnalb', hashint=hashint(5))

  end subroutine cime_run_ocn_albedos

!----------------------------------------------------------------------------------

  subroutine cime_run_atm_setup_send()
    use seq_flds_mod , only : seq_flds_x2a_fields
    use seq_comm_mct , only :  mphaid, mbaxid !
    !----------------------------------------------------------
    !| atm prep-merge
    !----------------------------------------------------------

    integer(c_int64_t) :: trace_atmprep

    if (iamin_CPLID .and. atm_prognostic) then
       call cime_comp_barriers(mpicom=mpicom_CPLID, timer='CPL:ATMPREP_BARRIER')
       call t_drvstartf ('CPL:ATMPREP',cplrun=.true.,barrier=mpicom_CPLID)
       call driver_trace_phase_begin('CPL:ATMPREP', CPLID, trace_atmprep)
       if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

       if (ocn_c2_atm) then
          if (trim(aoflux_grid) == 'ocn') then
             ! map xao_ox states and fluxes to xao_ax if fluxes were computed on ocn grid
             call prep_aoflux_calc_xao_ax(fractions_ox, flds='states_and_fluxes', &
                  timer='CPL:atmprep_xao2atm')
          endif

          ! recompute o2x_ax now for the merge with fractions associated with merge
          call prep_atm_calc_o2x_ax(fractions_ox, timer='CPL:atmprep_ocn2atm')

          ! map xao_ox albedos to the atm grid, these are always computed on the ocean grid
          call prep_aoflux_calc_xao_ax(fractions_ox, flds='albedos', timer='CPL:atmprep_alb2atm')
       endif
       if (ice_c2_atm) then
          call prep_atm_calc_i2x_ax(fractions_ix, timer='CPL:atmprep_ice2atm')
       endif
       if (lnd_c2_atm) then
          call prep_atm_calc_l2x_ax(fractions_lx, timer='CPL:atmprep_lnd2atm')
       endif
       if (iac_c2_atm) then
          call prep_atm_calc_z2x_ax(fractions_zx, timer='CPL:atmprep_iac2atm')
       endif
       if (associated(xao_ax)) then
          call  prep_atm_mrg_moab(infodata, xao_ax, timer_mrg='CPL:atmprep_mrgx2a')
       endif

       call component_diag(infodata, atm, flow='x2c', comment= 'send atm', info_debug=info_debug, &
            timer_diag='CPL:atmprep_diagav')

       call driver_trace_end(trace_atmprep)
       call t_drvstopf  ('CPL:ATMPREP',cplrun=.true.)
       if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
    endif

    !----------------------------------------------------------
    !| cpl -> atm
    !----------------------------------------------------------

    if (iamin_CPLALLATMID .and. atm_prognostic) then
       ! will migrate the tag from coupler pes to component pes, on atm mesh
       call component_exch_moab(atm(1), mbaxid, mphaid, 'x2c', seq_flds_x2a_fields, &
            infodata=infodata, infodata_string='cpl2atm_run', &
            mpicom_barrier=mpicom_CPLALLATMID, run_barriers=run_barriers, &
            timer_barrier='CPL:C2A_BARRIER', timer_comp_exch='CPL:C2A', &
            timer_map_exch='CPL:c2a_atmx2atmg', timer_infodata_exch='CPL:c2a_infoexch')
    endif

  end subroutine cime_run_atm_setup_send

!----------------------------------------------------------------------------------

  subroutine cime_run_atm_recv_post()
     use seq_flds_mod , only : seq_flds_a2x_fields
     use seq_comm_mct , only :  mphaid, mbaxid !
    !----------------------------------------------------------
    !| atm -> cpl
    !----------------------------------------------------------
    integer(c_int64_t) :: trace_atmpost

    if (iamin_CPLALLATMID) then
       ! will migrate the tag from component pes to coupler pes, on atm mesh
       call component_exch_moab(atm(1), mphaid, mbaxid, 'c2x', seq_flds_a2x_fields, &
            infodata=infodata, infodata_string='atm2cpl_run', &
            mpicom_barrier=mpicom_CPLALLATMID, run_barriers=run_barriers, &
            timer_barrier='CPL:A2C_BARRIER', timer_comp_exch='CPL:A2C', &
            timer_map_exch='CPL:a2c_atma2atmx', timer_infodata_exch='CPL:a2c_infoexch')
    endif

    !----------------------------------------------------------
    !| atm post
    !----------------------------------------------------------
    if (iamin_CPLID) then
       call cime_comp_barriers(mpicom=mpicom_CPLID, timer='CPL:ATMPOST_BARRIER')
       call t_drvstartf ('CPL:ATMPOST',cplrun=.true.,barrier=mpicom_CPLID)
       call driver_trace_phase_begin('CPL:ATMPOST', CPLID, trace_atmpost)
       if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

       if (atm_c2_rof) then
          call prep_rof_accum_atm_moab(timer='CPL:atmpost_acca2r')
       endif

       call component_diag(infodata, atm, flow='c2x', comment= 'recv atm', &
            info_debug=info_debug, timer_diag='CPL:atmpost_diagav')

       if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
       call driver_trace_end(trace_atmpost)
       call t_drvstopf  ('CPL:ATMPOST',cplrun=.true.)
    endif

  end subroutine cime_run_atm_recv_post

!----------------------------------------------------------------------------------

  subroutine cime_run_ocn_setup_send()
    use seq_flds_mod , only : seq_flds_x2o_fields
    use seq_comm_mct , only : mboxid, mpoid !
    !----------------------------------------------------
    ! "startup" wait
    !----------------------------------------------------
    integer(c_int64_t) :: trace_ocnprep

    if (iamin_CPLALLOCNID .and. cpl2ocn_first) then
       ! want to know the time the ocean pes waited for the cpl pes
       ! at the first ocnrun_alarm, min ocean wait is wait time
       ! do not use t_barrierf here since it can be "off", use mpi_barrier
       do eoi = 1,num_inst_ocn
          if (ocn(eoi)%iamin_compid) call t_drvstartf ('CPL:C2O_INITWAIT')
       enddo
       call mpi_barrier(mpicom_CPLALLOCNID,ierr)
       do eoi = 1,num_inst_ocn
          if (ocn(eoi)%iamin_compid) call t_drvstopf  ('CPL:C2O_INITWAIT')
       enddo
       cpl2ocn_first = .false.
    endif

    !----------------------------------------------------
    ! ocn average
    !----------------------------------------------------
    if (iamin_CPLID .and. ocn_prognostic) then
       call cime_comp_barriers(mpicom=mpicom_CPLID, timer='CPL:OCNPREP_BARRIER')
       call t_drvstartf ('CPL:OCNPREP',cplrun=.true.,barrier=mpicom_CPLID)
       call driver_trace_phase_begin('CPL:OCNPREP', CPLID, trace_ocnprep)
       if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

       ! finish accumulating ocean inputs
       ! reset the value of x2o_ox with the value in x2oacc_ox (module variable in prep_ocn_mod)
       call prep_ocn_accum_avg_moab(timer_accum='CPL:ocnprep_avg')

       call component_diag(infodata, ocn, flow='x2c', comment= 'send ocn', &
            info_debug=info_debug, timer_diag='CPL:ocnprep_diagav')

       if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
       call driver_trace_end(trace_ocnprep)
       call t_drvstopf  ('CPL:OCNPREP',cplrun=.true.)
    endif

    !----------------------------------------------------
    ! cpl -> ocn
    !----------------------------------------------------
    if (iamin_CPLALLOCNID .and. ocn_prognostic) then
       call component_exch_moab(ocn(1), mboxid, mpoid, 'x2c', seq_flds_x2o_fields, &
            infodata=infodata, infodata_string='cpl2ocn_run', &
            mpicom_barrier=mpicom_CPLALLOCNID, run_barriers=run_barriers, &
            timer_barrier='CPL:C2O_BARRIER', timer_comp_exch='CPL:C2O', &
            timer_map_exch='CPL:c2o_ocnx2ocno', timer_infodata_exch='CPL:c2o_infoexch')

    endif

  end subroutine cime_run_ocn_setup_send

  !----------------------------------------------------------------------------------

  subroutine cime_run_ocn_recv_post()

    use seq_flds_mod , only : seq_flds_o2x_fields
    use seq_comm_mct , only : mboxid, mpoid !
    !----------------------------------------------------------
    ! ocn -> cpl
    !----------------------------------------------------------
    integer(c_int64_t) :: trace_ocnpostt

    if (iamin_CPLALLOCNID) then
       call component_exch_moab(ocn(1), mpoid, mboxid, 'c2x', seq_flds_o2x_fields, &
            infodata=infodata, infodata_string='ocn2cpl_run', &
            mpicom_barrier=mpicom_CPLALLOCNID, run_barriers=run_barriers, &
            timer_barrier='CPL:O2CT_BARRIER', timer_comp_exch='CPL:O2CT', &
            timer_map_exch='CPL:o2c_ocno2ocnx', timer_infodata_exch='CPL:o2c_infoexch')
    endif

    !----------------------------------------------------------
    ! ocn post
    !----------------------------------------------------------
    if (iamin_CPLID) then
       call cime_comp_barriers(mpicom=mpicom_CPLID, timer='CPL:OCNPOSTT_BARRIER')
       call t_drvstartf  ('CPL:OCNPOSTT',cplrun=.true.,barrier=mpicom_CPLID)
       call driver_trace_phase_begin('CPL:OCNPOSTT', CPLID, trace_ocnpostt)
       if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

       call component_diag(infodata, ocn, flow='c2x', comment= 'recv ocn', &
            info_debug=info_debug, timer_diag='CPL:ocnpost_diagav')

       if (ocn_c2_rof) call prep_rof_accum_ocn_moab(timer='CPL:ocnpost_acco2r')

       call cime_run_ocnglc_coupling()

       if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
       call driver_trace_end(trace_ocnpostt)
       call t_drvstopf  ('CPL:OCNPOSTT',cplrun=.true.)
    endif

  end subroutine cime_run_ocn_recv_post

  !----------------------------------------------------------------------------------
  subroutine cime_run_iac_setup_send()

    !-------------------------------------------------------
    ! | iac prep-merge
    !-------------------------------------------------------

    integer(c_int64_t) :: trace_iacprep

    if (iamin_CPLID .and. iac_prognostic) then
       call cime_comp_barriers(mpicom=mpicom_CPLID, timer='CPL:IACPREP_BARRIER')

       call t_drvstartf ('CPL:IACPREP', cplrun=.true., barrier=mpicom_CPLID)
       call driver_trace_phase_begin('CPL:IACPREP', CPLID, trace_iacprep)
       if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

       ! Average our accumulators
       call prep_iac_accum_avg(timer='CPL:iacprep_l2xavg')

       ! Setup lnd inputs on iac grid.  Right now I think they will be the same
       ! thing, but I'm trying to code for the general case
       if (lnd_c2_iac) then
          call prep_iac_calc_l2x_zx(timer='CPL:iacprep_lnd2iac')
       endif


      ! call prep_iac_mrg(infodata, fractions_zx, timer_mrg='CPL:iacprep_mrgx2z')

       call component_diag(infodata, iac, flow='x2c', comment= 'send iac', &
            info_debug=info_debug, timer_diag='CPL:iacprep_diagav')

       if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
       call driver_trace_end(trace_iacprep)
       call t_drvstopf  ('CPL:IACPREP',cplrun=.true.)
    endif

    !----------------------------------------------------
    !| cpl -> iac
    !----------------------------------------------------

    if (iamin_CPLALLIACID .and. iac_prognostic) then
       call component_exch(iac, flow='x2c', &
            infodata=infodata, infodata_string='cpl2iac_run', &
            mpicom_barrier=mpicom_CPLALLLNDID, run_barriers=run_barriers, &
            timer_barrier='CPL:C2Z_BARRIER', timer_comp_exch='CPL:C2Z', &
            timer_map_exch='CPL:c2z_iacx2iacr', timer_infodata_exch='CPL:c2z_infoexch')
    endif

  end subroutine cime_run_iac_setup_send

  !----------------------------------------------------------------------------------
  subroutine cime_run_iac_recv_post()

    !----------------------------------------------------------
    !| iac -> cpl
    !----------------------------------------------------------

    integer(c_int64_t) :: trace_iacpost

    if (iamin_CPLALLIACID) then
       call component_exch(rof, flow='c2x', &
            infodata=infodata, infodata_string='iac2cpl_run', &
            mpicom_barrier=mpicom_CPLALLIACID, run_barriers=run_barriers, &
            timer_barrier='CPL:Z2C_BARRIER', timer_comp_exch='CPL:Z2C', &
            timer_map_exch='CPL:z2c_iacr2iacx', timer_infodata_exch='CPL:z2c_infoexch')
    endif

    !----------------------------------------------------------
    !| iac post
    !----------------------------------------------------------

    if (iamin_CPLID) then
       call cime_comp_barriers(mpicom=mpicom_CPLID, timer='CPL:IACPOST_BARRIER')
       call t_drvstartf  ('CPL:IACPOST',cplrun=.true.,barrier=mpicom_CPLID)
       call driver_trace_phase_begin('CPL:IACPOST', CPLID, trace_iacpost)
       if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

       call component_diag(infodata, iac, flow='c2x', comment= 'recv iac', &
            info_debug=info_debug, timer_diag='CPL:iacpost_diagav')

       ! TRS I think this is wrong - review these prep functions.  I think it's more likely
       if (iac_c2_lnd) then
          call prep_lnd_calc_z2x_lx(timer='CPL:iacpost_iac2lnd')
       endif

       if (iac_c2_atm) then
          call prep_atm_calc_z2x_ax(fractions_zx, timer='CPL:iacpost_iac2atm')
       endif

       call driver_trace_end(trace_iacpost)
       call t_drvstopf  ('CPL:IACPOST', cplrun=.true.)
    endif

  end subroutine cime_run_iac_recv_post

  !----------------------------------------------------------------------------------

  subroutine cime_run_atmocn_setup(hashint)
    integer, intent(inout) :: hashint(:)

    integer(c_int64_t) :: trace_atmocnp

    if (iamin_CPLID) then
       call cime_comp_barriers(mpicom=mpicom_CPLID, timer='CPL:ATMOCNP_BARRIER')
       call t_drvstartf ('CPL:ATMOCNP',cplrun=.true.,barrier=mpicom_CPLID,hashint=hashint(7))
       call driver_trace_phase_begin('CPL:ATMOCNP', CPLID, trace_atmocnp)
       if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

       if (ocn_prognostic) then
          ! Map ice to ocn
          if (ice_c2_ocn) then
            call prep_ocn_calc_i2x_ox(timer='CPL:atmocnp_ice2ocn')

          endif
          if (wav_c2_ocn) call prep_ocn_calc_w2x_ox(timer='CPL:atmocnp_wav2ocn')
       end if

       ! atm/ocn flux on either atm or ocean grid (MOAB: only ocean)
       call cime_run_atmocn_fluxes(hashint)

       ! ocn prep-merge (cesm1_mod or cesm1_mod_tight)
       if (ocn_prognostic) then
          ! ocn prep-merge
          xao_ox => prep_aoflux_get_xao_ox()
          call prep_ocn_mrg_moab(infodata, xao_ox, timer_mrg='CPL:atmocnp_mrgx2o')

          ! Accumulate ocn inputs - form partial sum of tavg ocn inputs (virtual "send" to ocn)
          call prep_ocn_accum_moab(timer='CPL:atmocnp_accum')
       end if

       !----------------------------------------------------------
       ! ocn albedos
       ! (MUST BE AFTER prep_ocn_mrg for swnet to ocn to be computed properly
       !----------------------------------------------------------
       call cime_run_ocn_albedos(hashint)

       !----------------------------------------------------------
       ! ocn budget
       !----------------------------------------------------------
       if (do_budgets) then
          call cime_run_calc_budgets3(in_cplrun=.true.)
       endif

       if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
       call driver_trace_end(trace_atmocnp)
       call t_drvstopf  ('CPL:ATMOCNP',cplrun=.true.,hashint=hashint(7))
    end if

  end subroutine cime_run_atmocn_setup

!----------------------------------------------------------------------------------

  subroutine cime_run_ocnglc_coupling()
    !---------------------------------------
    ! Description: Run calculation of coupling fluxes between OCN and GLC
    !    Note: this happens in the coupler to allow it be calculated on the
    !    ocean time step but the GLC grid.
    !---------------------------------------

    if (glc_present) then

       ! create o2x_gx for either ocn-glc coupling or ocn-glc shelf coupling
       if (ocn_c2_glctf .or. (ocn_c2_glcshelf .and. glcshelf_c2_ocn)) then
          call prep_glc_calc_o2x_gx(ocn_c2_glctf, ocn_c2_glcshelf, timer='CPL:glcprep_ocn2glc') !remap ocean fields to o2x_g at ocean couping interval
       endif

       ! if ice-shelf coupling is on, now proceed to handle those calculations here in the coupler
       if (ocn_c2_glcshelf .and. glcshelf_c2_ocn) then
          call prep_ocn_shelf_calc_g2x_ox(timer='CPL:glcpost_glcshelf2ocn')
                                        !Map g2x_gx shelf fields to g2x_ox.
                                        !Do this at intrinsic coupling
                                        !frequency
          call prep_glc_accum_ocn(timer='CPL:glcprep_accum_ocn') !accum x2g_g fields here into x2g_gacc
       endif

       if (glcshelf_c2_ice) then
          call prep_ice_shelf_calc_g2x_ix(timer='CPL:glcpost_glcshelf2ice')
                                        !Map g2x_gx shelf fields to g2x_ix.
                                        !Do this at intrinsic coupling
                                        !frequency.  This is perhaps an
                                        !unnecessary place to put this
                                        !call, since these fields aren't
                                        !changing on the intrinsic
                                        !timestep.  But I don't think it's
                                        !unsafe to do it here.
       endif

    endif

  end subroutine cime_run_ocnglc_coupling

!----------------------------------------------------------------------------------

  subroutine cime_run_lnd_setup_send()
    use seq_flds_mod, only : seq_flds_x2l_fields
    use seq_comm_mct, only : mblxid, mlnid
    !----------------------------------------------------
    !| lnd prep-merge
    !----------------------------------------------------
    integer(c_int64_t) :: trace_lndprep

    if (iamin_CPLID) then
       call cime_comp_barriers(mpicom=mpicom_CPLID, timer='CPL:LNDPREP_BARRIER')
       call t_drvstartf ('CPL:LNDPREP',cplrun=.true.,barrier=mpicom_CPLID)
       call driver_trace_phase_begin('CPL:LNDPREP', CPLID, trace_lndprep)
       if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

       if (atm_c2_lnd) call prep_lnd_calc_a2x_lx(timer='CPL:lndprep_atm2lnd')

       ! IAC export onto lnd grid
       if (iac_c2_lnd) then
          call prep_lnd_calc_z2x_lx(timer='CPL:lndprep_iac2lnd')
       endif

       if (lnd_prognostic) then
          call prep_lnd_mrg_moab(infodata, timer_mrg='CPL:lndprep_mrgx2l')

          call component_diag(infodata, lnd, flow='x2c', comment= 'send lnd', &
               info_debug=info_debug, timer_diag='CPL:lndprep_diagav')
       endif

       if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
       call driver_trace_end(trace_lndprep)
       call t_drvstopf  ('CPL:LNDPREP',cplrun=.true.)
    endif

    !----------------------------------------------------
    !| cpl -> lnd
    !----------------------------------------------------
    if (iamin_CPLALLLNDID) then
       call component_exch_moab(lnd(1), mblxid, mlnid, 'x2c', seq_flds_x2l_fields, &
            infodata=infodata, infodata_string='cpl2lnd_run', &
            mpicom_barrier=mpicom_CPLALLLNDID, run_barriers=run_barriers, &
            timer_barrier='CPL:C2L_BARRIER', timer_comp_exch='CPL:C2L', &
            timer_map_exch='CPL:c2l_lndx2lndl', timer_infodata_exch='CPL:c2l_infoexch')
    endif

  end subroutine cime_run_lnd_setup_send

!----------------------------------------------------------------------------------

  subroutine cime_run_lnd_recv_post()

    use seq_flds_mod , only : seq_flds_l2x_fields
    use seq_comm_mct , only : mlnid, mblxid !
    !----------------------------------------------------------
    !| lnd -> cpl
    !----------------------------------------------------------
    integer(c_int64_t) :: trace_lndpost

    if (iamin_CPLALLLNDID) then
       ! send from land to coupler,
       call component_exch_moab(lnd(1), mlnid, mblxid, 'c2x', seq_flds_l2x_fields, &
            infodata=infodata, infodata_string='lnd2cpl_run', &
            mpicom_barrier=mpicom_CPLALLLNDID, run_barriers=run_barriers, &
            timer_barrier='CPL:L2C_BARRIER', timer_comp_exch='CPL:L2C', &
            timer_map_exch='CPL:l2c_lndl2lndx', timer_infodata_exch='lnd2cpl_run')
    endif

    !----------------------------------------------------------
    !| lnd post
    !----------------------------------------------------------
    if (iamin_CPLID) then
       call cime_comp_barriers(mpicom=mpicom_CPLID, timer='CPL:LNDPOST_BARRIER')
       call t_drvstartf  ('CPL:LNDPOST',cplrun=.true.,barrier=mpicom_CPLID)
       call driver_trace_phase_begin('CPL:LNDPOST', CPLID, trace_lndpost)
       if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

       call component_diag(infodata, lnd, flow='c2x', comment='recv lnd', &
            info_debug=info_debug, timer_diag='CPL:lndpost_diagav')

       ! Accumulate rof and glc inputs (module variables in prep_rof_mod and prep_glc_mod)
       if (lnd_c2_rof) call prep_rof_accum_lnd_moab(timer='CPL:lndpost_accl2r')
       if (lnd_c2_glc .or. do_hist_l2x1yrg) call prep_glc_accum_lnd(timer='CPL:lndpost_accl2g' )
       if (lnd_c2_iac) call prep_iac_accum(timer='CPL:lndpost_accl2z')

       if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
       call driver_trace_end(trace_lndpost)
       call t_drvstopf  ('CPL:LNDPOST',cplrun=.true.)
    endif

  end subroutine cime_run_lnd_recv_post

!----------------------------------------------------------------------------------

  subroutine cime_run_glc_setup_send(lnd2glc_averaged_now, prep_glc_accum_avg_called)

    use seq_flds_mod , only : seq_flds_x2g_fields
    use seq_comm_mct , only : mbglid, mbgxid

    logical, intent(inout) :: lnd2glc_averaged_now ! Set to .true. if lnd2glc averages are taken this timestep (otherwise left unchanged)
    logical, intent(inout) :: prep_glc_accum_avg_called ! Set to .true. if prep_glc_accum_avg is called here (otherwise left unchanged)

    !----------------------------------------------------
    !| glc prep-merge
    !----------------------------------------------------
    integer(c_int64_t) :: trace_glcprep

    if (iamin_CPLID .and. glc_prognostic) then
       call cime_comp_barriers(mpicom=mpicom_CPLID, timer='CPL:GLCPREP_BARRIER')
       call t_drvstartf ('CPL:GLCPREP',cplrun=.true.,barrier=mpicom_CPLID)
       call driver_trace_phase_begin('CPL:GLCPREP', CPLID, trace_glcprep)
       if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

       ! NOTE - only create appropriate input to glc if the avg_alarm is on
       if (lnd_c2_glc .or. ocn_c2_glcshelf) then
          if (glcrun_avg_alarm) then
             call prep_glc_accum_avg(timer='CPL:glcprep_avg', &
                  lnd2glc_averaged_now=lnd2glc_averaged_now)
             prep_glc_accum_avg_called = .true.

             if (lnd_c2_glc) then
                ! Note that the mapped fields are obtained from the accumulated lnd
                ! fields (set back into the land mesh tags by prep_glc_accum_avg)
                call prep_glc_calc_l2x_gx(fractions_lx, timer='CPL:glcprep_lnd2glc')

                call prep_glc_mrg_lnd(infodata, timer_mrg='CPL:glcprep_mrgx2g')
             endif

             call component_diag(infodata, glc, flow='x2c', comment='send glc', &
                  info_debug=info_debug, timer_diag='CPL:glcprep_diagav')

          else
             call prep_glc_zero_fields()
          endif ! glcrun_avg_alarm
       end if ! lnd_c2_glc or ocn_c2_glcshelf

       if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
       call driver_trace_end(trace_glcprep)
       call t_drvstopf  ('CPL:GLCPREP',cplrun=.true.)

    end if  ! iamin_CPLID .and. glc_prognostic

    ! Set the infodata field on all tasks (not just those with iamin_CPLID).
    if (glc_prognostic) then
       if (glcrun_avg_alarm) then
          call seq_infodata_PutData(infodata, glc_valid_input=.true.)
       else
          call seq_infodata_PutData(infodata, glc_valid_input=.false.)
       end if
    end if

    !----------------------------------------------------
    !| cpl -> glc
    !----------------------------------------------------
    if (iamin_CPLALLGLCID .and. glc_prognostic) then
       call component_exch_moab(glc(1), mbgxid, mbglid, 'x2c', seq_flds_x2g_fields, &
            infodata=infodata, infodata_string='cpl2glc_run', &
            mpicom_barrier=mpicom_CPLALLGLCID, run_barriers=run_barriers, &
            timer_barrier='CPL:C2G_BARRIER', timer_comp_exch='CPL:C2G', &
            timer_map_exch='CPL:c2g_glcx2glcg', timer_infodata_exch='CPL:c2g_infoexch')
    endif

  end subroutine cime_run_glc_setup_send

!----------------------------------------------------------------------------------

  subroutine cime_run_glc_accum_avg(lnd2glc_averaged_now, prep_glc_accum_avg_called)
    ! Calls glc_accum_avg in case it's needed but hasn't already been called

    logical, intent(inout) :: lnd2glc_averaged_now ! Set to .true. if lnd2glc averages were taken this timestep (otherwise left unchanged)
    logical, intent(inout) :: prep_glc_accum_avg_called ! Set to .true. if prep_glc_accum_avg is called here (otherwise left unchanged)

    integer(c_int64_t) :: trace_avg_l2x1yrg

    call cime_comp_barriers(mpicom=mpicom_CPLID, timer='CPL:AVG_L2X1YRG_BARRIER')
    call t_drvstartf ('CPL:AVG_L2X1YRG',cplrun=.true.,barrier=mpicom_CPLID)
    call driver_trace_phase_begin('CPL:AVG_L2X1YRG', CPLID, trace_avg_l2x1yrg)
    if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

    call prep_glc_accum_avg(timer='CPL:glcprep_avg', &
         lnd2glc_averaged_now=lnd2glc_averaged_now)
    prep_glc_accum_avg_called = .true.

    if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
    call driver_trace_end(trace_avg_l2x1yrg)
    call t_drvstopf  ('CPL:AVG_L2X1YRG',cplrun=.true.)
  end subroutine cime_run_glc_accum_avg

!----------------------------------------------------------------------------------

  subroutine cime_run_glc_recv_post()

    use seq_flds_mod , only : seq_flds_g2x_fields
    use seq_comm_mct , only : mbglid, mbgxid

    !----------------------------------------------------------
    ! glc -> cpl
    !----------------------------------------------------------
    integer(c_int64_t) :: trace_glcpost

    if (iamin_CPLALLGLCID) then
       call component_exch_moab(glc(1), mbglid, mbgxid, 'c2x', seq_flds_g2x_fields, &
            infodata=infodata, infodata_string='glc2cpl_run', &
            mpicom_barrier=mpicom_CPLALLGLCID, run_barriers=run_barriers, &
            timer_barrier='CPL:G2C_BARRIER', timer_comp_exch='CPL:G2C', &
            timer_map_exch='CPL:g2c_glcg2glcx', timer_infodata_exch='CPL:g2c_infoexch')
    endif

    !----------------------------------------------------------
    ! glc post
    !----------------------------------------------------------
    if (iamin_CPLID) then
       call cime_comp_barriers(mpicom=mpicom_CPLID, timer='CPL:GLCPOST_BARRIER')
       call t_drvstartf  ('CPL:GLCPOST',cplrun=.true.,barrier=mpicom_CPLID)
       call driver_trace_phase_begin('CPL:GLCPOST', CPLID, trace_glcpost)
       if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

       call component_diag(infodata, glc, flow='c2x', comment= 'recv glc', &
            info_debug=info_debug, timer_diag='CPL:glcpost_diagav')

       if (glc_c2_lnd) call prep_lnd_calc_g2x_lx(timer='CPL:glcpost_glc2lnd')
       if (glc_c2_ocn) call prep_ocn_calc_g2x_ox(timer='CPL:glcpost_glc2ocn')
       if (glc_c2_ice) call prep_ice_calc_g2x_ix(timer='CPL:glcpost_glc2ice')

       if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
       call driver_trace_end(trace_glcpost)
       call t_drvstopf  ('CPL:GLCPOST',cplrun=.true.)
    endif

  end subroutine cime_run_glc_recv_post

!----------------------------------------------------------------------------------

  subroutine cime_run_rof_setup_send()

    use seq_flds_mod , only : seq_flds_x2r_fields
    use seq_comm_mct , only : mrofid, mbrxid !
    !----------------------------------------------------
    ! rof prep-merge
    !----------------------------------------------------
    integer(c_int64_t) :: trace_rofprep

    if (iamin_CPLID .and. rof_prognostic) then
       call cime_comp_barriers(mpicom=mpicom_CPLID, timer='CPL:ROFPREP_BARRIER')

       call t_drvstartf ('CPL:ROFPREP', cplrun=.true., barrier=mpicom_CPLID)
       call driver_trace_phase_begin('CPL:ROFPREP', CPLID, trace_rofprep)
       if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

       call prep_rof_accum_avg_moab(timer='CPL:rofprep_l2xavg', ocn_c2_rof=ocn_c2_rof)
       if (lnd_c2_rof) call prep_rof_calc_l2r_rx(fractions_lx, timer='CPL:rofprep_lnd2rof')

       if (atm_c2_rof) call prep_rof_calc_a2r_rx(timer='CPL:rofprep_atm2rof')

       if (ocn_c2_rof) call prep_rof_calc_o2r_rx(timer='CPL:rofprep_ocn2rof')
       call prep_rof_mrg_moab(infodata, timer_mrg='CPL:rofprep_mrgx2r')

       call component_diag(infodata, rof, flow='x2c', comment= 'send rof', &
            info_debug=info_debug, timer_diag='CPL:rofprep_diagav')

       if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
       call driver_trace_end(trace_rofprep)
       call t_drvstopf  ('CPL:ROFPREP',cplrun=.true.)
    endif

    !----------------------------------------------------
    ! cpl -> rof
    !----------------------------------------------------
    if (iamin_CPLALLROFID .and. rof_prognostic) then
       call component_exch_moab(rof(1), mbrxid, mrofid, 'x2c', seq_flds_x2r_fields, &
            infodata=infodata, infodata_string='cpl2rof_run', &
            mpicom_barrier=mpicom_CPLALLLNDID, run_barriers=run_barriers, &
            timer_barrier='CPL:C2R_BARRIER', timer_comp_exch='CPL:C2R', &
            timer_map_exch='CPL:c2r_rofx2rofr', timer_infodata_exch='CPL:c2r_infoexch')
    endif

  end subroutine cime_run_rof_setup_send

!----------------------------------------------------------------------------------

  subroutine cime_run_rof_recv_post()

    use seq_comm_mct, only: mrofid, mbrxid
    use seq_flds_mod, only: seq_flds_r2x_fields
    !----------------------------------------------------------
    ! rof -> cpl
    !----------------------------------------------------------
    integer(c_int64_t) :: trace_rofrunpost

    if (iamin_CPLALLROFID) then
       call component_exch_moab(rof(1), mrofid, mbrxid, 'c2x', seq_flds_r2x_fields, &
            infodata=infodata, infodata_string='rof2cpl_run', &
            mpicom_barrier=mpicom_CPLALLROFID, run_barriers=run_barriers, &
            timer_barrier='CPL:R2C_BARRIER', timer_comp_exch='CPL:R2C', &
            timer_map_exch='CPL:r2c_rofr2rofx', timer_infodata_exch='CPL:r2c_infoexch')
    endif

    !----------------------------------------------------------
    ! rof post
    !----------------------------------------------------------
    if (iamin_CPLID) then

       call cime_comp_barriers(mpicom=mpicom_CPLID, timer='CPL:ROFRUNPOST_BARRIER')
       call t_drvstartf ('CPL:ROFRUNPOST',cplrun=.true.,barrier=mpicom_CPLID)
       call driver_trace_phase_begin('CPL:ROFRUNPOST', CPLID, trace_rofrunpost)

       if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

       call component_diag(infodata, rof, flow='c2x', comment= 'recv rof', &
            info_debug=info_debug, timer_diag='CPL:rofpost_diagav')

       if (rof_c2_lnd) call prep_lnd_calc_r2x_lx(timer='CPL:rofpost_rof2lnd')
       if (rof_c2_ice) call prep_ice_calc_r2x_ix(timer='CPL:rofpost_rof2ice')
       if (rof_c2_ocn) call prep_ocn_calc_r2x_ox(timer='CPL:rofpost_rof2ocn')

       call driver_trace_end(trace_rofrunpost)
       call t_drvstopf  ('CPL:ROFRUNPOST', cplrun=.true.)

    endif

  end subroutine cime_run_rof_recv_post

!----------------------------------------------------------------------------------

  subroutine cime_run_ice_setup_send()

   use seq_flds_mod, only : seq_flds_x2i_fields
   use seq_comm_mct, only : mpsiid, mbixid
    !  Note that for atm->ice mapping below will leverage the assumption that the
    !  ice and ocn are on the same grid and that mapping of atm to ocean is
    !  done already for use by atmocn flux and ice model prep

    !----------------------------------------------------
    ! ice prep-merge
    !----------------------------------------------------
    integer(c_int64_t) :: trace_iceprep

    if (iamin_CPLID .and. ice_prognostic) then
       call cime_comp_barriers(mpicom=mpicom_CPLID, timer='CPL:ICEPREP_BARRIER')

       call t_drvstartf ('CPL:ICEPREP',cplrun=.true.,barrier=mpicom_CPLID)
       call driver_trace_phase_begin('CPL:ICEPREP', CPLID, trace_iceprep)
       if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

       if (ocn_c2_ice) call prep_ice_calc_o2x_ix(timer='CPL:iceprep_ocn2ice')

      !  if (atm_c2_ice) then
      !     ! This is special to avoid remapping atm to ocn
      !     ! Note it is constrained that different prep modules cannot  use or call each other
      !     a2x_ox => prep_ocn_get_a2x_ox() ! array
      !     call prep_ice_calc_a2x_ix(a2x_ox, timer='CPL:iceprep_atm2ice')
      !  endif

       if (wav_c2_ice) call prep_ice_calc_w2x_ix(timer='CPL:iceprep_wav2ice')

       call prep_ice_mrg_moab(infodata, rof_c2_ice, timer_mrg='CPL:iceprep_mrgx2i')

       call component_diag(infodata, ice, flow='x2c', comment= 'send ice', &
            info_debug=info_debug, timer_diag='CPL:iceprep_diagav')

       if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
       call driver_trace_end(trace_iceprep)
       call t_drvstopf  ('CPL:ICEPREP',cplrun=.true.)
    endif

    !----------------------------------------------------
    ! cpl -> ice
    !----------------------------------------------------
    if (iamin_CPLALLICEID .and. ice_prognostic) then
       call component_exch_moab(ice(1), mbixid, mpsiid, 'x2c', seq_flds_x2i_fields, &
            infodata=infodata, infodata_string='cpl2ice_run', &
            mpicom_barrier=mpicom_CPLALLICEID, run_barriers=run_barriers, &
            timer_barrier='CPL:C2I_BARRIER', timer_comp_exch='CPL:C2I', &
            timer_map_exch='CPL:c2i_icex2icei', timer_infodata_exch='CPL:ice_infoexch')
    endif

  end subroutine cime_run_ice_setup_send

!----------------------------------------------------------------------------------

  subroutine cime_run_ice_recv_post()
    use seq_comm_mct, only : mpsiid, mbixid
    use seq_flds_mod, only : seq_flds_i2x_fields
    !----------------------------------------------------------
    ! ice -> cpl
    !----------------------------------------------------------
    use seq_flds_mod , only : seq_flds_i2x_fields
    use seq_comm_mct , only : mpsiid, mbixid !
    integer(c_int64_t) :: trace_icepost

    if (iamin_CPLALLICEID) then
       call component_exch_moab(ice(1), mpsiid, mbixid, 'c2x', seq_flds_i2x_fields, &
            infodata=infodata, infodata_string='ice2cpl_run', &
            mpicom_barrier=mpicom_CPLALLICEID, run_barriers=run_barriers, &
            timer_barrier='CPL:I2C_BARRIER', timer_comp_exch='CPL:I2C', &
            timer_map_exch='CPL:i2c_icei2icex', timer_infodata_exch='CPL:i2c_infoexch') ! this migrates all fields from ice to coupler
    endif

    !----------------------------------------------------------
    ! ice post
    !----------------------------------------------------------
    if (iamin_CPLID) then
       call cime_comp_barriers(mpicom=mpicom_CPLID, timer='CPL:ICEPOST_BARRIER')
       call t_drvstartf  ('CPL:ICEPOST',cplrun=.true.,barrier=mpicom_CPLID)
       call driver_trace_phase_begin('CPL:ICEPOST', CPLID, trace_icepost)
       if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

       call component_diag(infodata, ice, flow='c2x', comment= 'recv ice', &
            info_debug=info_debug, timer_diag='CPL:icepost_diagav')

       if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
       call driver_trace_end(trace_icepost)
       call t_drvstopf  ('CPL:ICEPOST',cplrun=.true.)
    endif

  end subroutine cime_run_ice_recv_post

!----------------------------------------------------------------------------------

  subroutine cime_run_wav_setup_send()

    !----------------------------------------------------------
    ! wav prep-merge
    !----------------------------------------------------------
    integer(c_int64_t) :: trace_wavprep

    if (iamin_CPLID .and. wav_prognostic) then
       call cime_comp_barriers(mpicom=mpicom_CPLID, timer='CPL:WAVPREP_BARRIER')

       call t_drvstartf ('CPL:WAVPREP',cplrun=.true.,barrier=mpicom_CPLID)
       call driver_trace_phase_begin('CPL:WAVPREP', CPLID, trace_wavprep)
       if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

       if (atm_c2_wav) call prep_wav_calc_a2x_wx(timer='CPL:wavprep_atm2wav')
       if (ocn_c2_wav) call prep_wav_calc_o2x_wx(timer='CPL:wavprep_ocn2wav')
       if (ice_c2_wav) call prep_wav_calc_i2x_wx(timer='CPL:wavprep_ice2wav')

       !call prep_wav_mrg(infodata, fractions_wx, timer_mrg='CPL:wavprep_mrgx2w')

       call component_diag(infodata, wav, flow='x2c', comment= 'send wav', &
            info_debug=info_debug, timer_diag='CPL:wavprep_diagav')

       if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
       call driver_trace_end(trace_wavprep)
       call t_drvstopf  ('CPL:WAVPREP',cplrun=.true.)
    endif

    !----------------------------------------------------------
    ! cpl -> wav
    !----------------------------------------------------------
    if (iamin_CPLALLWAVID .and. wav_prognostic) then
       call component_exch(wav, flow='x2c', &
            infodata=infodata, infodata_string='cpl2wav_run', &
            mpicom_barrier=mpicom_CPLALLWAVID, run_barriers=run_barriers, &
            timer_barrier='CPL:C2W_BARRIER', timer_comp_exch='CPL:C2W', &
            timer_map_exch='CPL:c2w_wavx2wavw', timer_infodata_exch='CPL:c2w_infoexch')
    endif

  end subroutine cime_run_wav_setup_send

!----------------------------------------------------------------------------------

  subroutine cime_run_wav_recv_post()

    !----------------------------------------------------------
    ! wav -> cpl
    !----------------------------------------------------------
    integer(c_int64_t) :: trace_wavpost

    if (iamin_CPLALLWAVID) then
       call component_exch(wav, flow='c2x', infodata=infodata, infodata_string='wav2cpl_run', &
            mpicom_barrier=mpicom_CPLALLWAVID, run_barriers=run_barriers, &
            timer_barrier='CPL:W2C_BARRIER', timer_comp_exch='CPL:W2C', &
            timer_map_exch='CPL:w2c_wavw2wavx', timer_infodata_exch='CPL:w2c_infoexch')
    endif

    !----------------------------------------------------------
    ! wav post
    !----------------------------------------------------------
    if (iamin_CPLID) then
       call cime_comp_barriers(mpicom=mpicom_CPLID, timer='CPL:WAVPOST_BARRIER')
       call t_drvstartf  ('CPL:WAVPOST',cplrun=.true.,barrier=mpicom_CPLID)
       call driver_trace_phase_begin('CPL:WAVPOST', CPLID, trace_wavpost)
       if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

       call component_diag(infodata, wav, flow='c2x', comment= 'recv wav', &
            info_debug=info_debug, timer_diag='CPL:wavpost_diagav')

       if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
       call driver_trace_end(trace_wavpost)
       call t_drvstopf  ('CPL:WAVPOST',cplrun=.true.)
    endif

  end subroutine cime_run_wav_recv_post

!----------------------------------------------------------------------------------

  subroutine cime_run_update_fractions()

    integer(c_int64_t) :: trace_fracset
    integer(c_int64_t) :: trace_fracset_fracset

    if (iamin_CPLID) then
       call cime_comp_barriers(mpicom=mpicom_CPLID, timer='CPL:FRACSET_BARRIER')
       call t_drvstartf ('CPL:FRACSET',cplrun=.true.,barrier=mpicom_CPLID)
       call driver_trace_phase_begin('CPL:FRACSET', CPLID, trace_fracset)
       if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)
       call t_drvstartf ('CPL:fracset_fracset',barrier=mpicom_CPLID)
       call driver_trace_phase_begin('CPL:fracset_fracset', CPLID, trace_fracset_fracset)

       do efi = 1,num_inst_frc
          eii = mod((efi-1),num_inst_ice) + 1
          call seq_frac_set(infodata, ice(eii), ocn(1), fractions_ax(efi), fractions_ix(efi), fractions_ox(efi))
       enddo
       call driver_trace_end(trace_fracset_fracset)
       call t_drvstopf  ('CPL:fracset_fracset')

       if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
       call driver_trace_end(trace_fracset)
       call t_drvstopf  ('CPL:FRACSET',cplrun=.true.)
    endif

  end subroutine cime_run_update_fractions

!----------------------------------------------------------------------------------

  subroutine cime_run_calc_budgets1(in_cplrun)

    !----------------------------------------------------------
    ! Budget with old fractions
    !----------------------------------------------------------

    ! WJS (2-17-11): I am just using the first instance for the budgets because we
    ! don't expect budgets to be conserved for our case (I case). Also note that we
    ! don't expect budgets to be conserved for the interactive ensemble use case either.
    ! tcraig (aug 2012): put this after rof->cpl so the budget sees the new r2x_rx.
    ! it will also use the current r2x_ox here which is the value from the last timestep
    ! consistent with the ocean coupling

    logical,intent(in),optional :: in_cplrun  ! flag indicating whether routine
                                              ! called within the scope of the
                                              ! CPL:RUN timer

    logical :: lcplrun
    !-------------------------------------------------------------------------------

    integer(c_int64_t) :: trace_budget1

    lcplrun  = .true.
    if (present(in_cplrun)) then
       lcplrun = .not. in_cplrun
    endif

    if (iamin_CPLID) then
       call cime_comp_barriers(mpicom=mpicom_CPLID, timer='CPL:BUDGET1_BARRIER')
       call t_drvstartf ('CPL:BUDGET1',cplrun=lcplrun,budget=.true.,barrier=mpicom_CPLID)
       call driver_trace_phase_begin('CPL:BUDGET1', CPLID, trace_budget1)
       if (lnd_present) then
          call seq_diag_lnd_moab(lnd(ens1), infodata, do_l2x=.true., do_x2l=.true.)
       endif
       if (rof_present) then
          call seq_diag_rof_moab(rof(ens1), infodata)
       endif
       if (ice_present) then
          call seq_diag_ice_moab(ice(ens1), infodata, do_x2i=.true.)
       endif
       if (glc_present) then
          call seq_diag_glc_moab(glc(ens1), infodata, do_x2g=.true.)
       endif
       if (do_bgc_budgets) then
          if (rof_present) then
             call seq_diagBGC_rof_moab(rof(ens1), infodata)
          endif
       endif
       call driver_trace_end(trace_budget1)
       call t_drvstopf  ('CPL:BUDGET1',cplrun=lcplrun,budget=.true.)
    end if
  end subroutine cime_run_calc_budgets1

!----------------------------------------------------------------------------------

  subroutine cime_run_calc_budgets2(in_cplrun)

    !----------------------------------------------------------
    ! Budget with new fractions
    !----------------------------------------------------------

    logical,intent(in),optional :: in_cplrun  ! flag indicating whether routine
                                              ! called within the scope of the
                                              ! CPL:RUN timer

    logical :: lcplrun
    !-------------------------------------------------------------------------------

    integer(c_int64_t) :: trace_budget2
    integer(c_int64_t) :: trace_budget3
    integer(c_int64_t) :: trace_budgetf

    lcplrun  = .true.
    if (present(in_cplrun)) then
       lcplrun = .not. in_cplrun
    endif

    if (iamin_CPLID) then
       call cime_comp_barriers(mpicom=mpicom_CPLID, timer='CPL:BUDGET2_BARRIER')

       call t_drvstartf ('CPL:BUDGET2',cplrun=lcplrun,budget=.true.,barrier=mpicom_CPLID)
       call driver_trace_phase_begin('CPL:BUDGET2', CPLID, trace_budget2)
       if (atm_present) then
          call seq_diag_atm_moab(atm(ens1), infodata, do_a2x=.true., do_x2a=.true.)
       endif
       if (ice_present) then
          call seq_diag_ice_moab(ice(ens1), infodata, do_i2x=.true.)
       endif
       if (glc_present) then
          call seq_diag_glc_moab(glc(ens1), infodata, do_g2x=.true.)
       endif
       if (do_bgc_budgets) then
          if (atm_present) then
             call seq_diagBGC_atm_moab(atm(ens1), infodata, do_a2x=.true., do_x2a=.true.)
          endif
          if (ice_present) then
             call seq_diagBGC_ice_moab(ice(ens1), infodata, do_i2x=.true., do_x2i=.true.)
          endif
          if (lnd_present) then
             call seq_diagBGC_lnd_moab(lnd(ens1), infodata, do_l2x=.true., do_x2l=.true.)
          endif
          if (ocn_present) then
             call seq_diagBGC_ocn_moab(ocn(ens1), infodata, do_o2x=.true., do_x2o=.true.)
          endif
       endif
       call driver_trace_end(trace_budget2)
       call t_drvstopf  ('CPL:BUDGET2',cplrun=lcplrun,budget=.true.)

       call t_drvstartf ('CPL:BUDGET3',cplrun=lcplrun,budget=.true.,barrier=mpicom_CPLID)
       call driver_trace_phase_begin('CPL:BUDGET3', CPLID, trace_budget3)
       call seq_diag_accum_moab()
       if (do_bgc_budgets) then
          call seq_diagBGC_accum_moab()
       endif
       call driver_trace_end(trace_budget3)
       call t_drvstopf  ('CPL:BUDGET3',cplrun=lcplrun,budget=.true.)

       call t_drvstartf ('CPL:BUDGETF',cplrun=lcplrun,budget=.true.,barrier=mpicom_CPLID)
       call driver_trace_phase_begin('CPL:BUDGETF', CPLID, trace_budgetf)
       if (.not. dead_comps) then
          call seq_diag_print_moab(EClock_d,stop_alarm,do_bgc_budgets, budget_inst, &
               budget_daily, budget_month, budget_ann, budget_ltann, &
               budget_ltend, infodata)
       endif
       call seq_diag_zero_moab(EClock=EClock_d)
       if (do_bgc_budgets) then
          call seq_diagBGC_zero_moab(EClock=EClock_d)
       endif

       call driver_trace_end(trace_budgetf)
       call t_drvstopf  ('CPL:BUDGETF',cplrun=lcplrun,budget=.true.)
    end if
  end subroutine cime_run_calc_budgets2

!----------------------------------------------------------------------------------

  subroutine cime_run_calc_budgets3(in_cplrun)

    !----------------------------------------------------------
    ! ocn budget (rasm_option2)
    !----------------------------------------------------------

    logical,intent(in),optional :: in_cplrun  ! flag indicating whether routine
                                              ! called within the scope of the
                                              ! CPL:RUN timer

    logical :: lcplrun
    !-------------------------------------------------------------------------------

    integer(c_int64_t) :: trace_budget0

    lcplrun  = .true.
    if (present(in_cplrun)) then
       lcplrun = .not. in_cplrun
    endif

    if (iamin_CPLID) then
       call cime_comp_barriers(mpicom=mpicom_CPLID, timer='CPL:BUDGET0_BARRIER')
       call t_drvstartf ('CPL:BUDGET0',cplrun=lcplrun,budget=.true.,barrier=mpicom_CPLID)
       call driver_trace_phase_begin('CPL:BUDGET0', CPLID, trace_budget0)
       xao_ox => prep_aoflux_get_xao_ox() ! array over all instances
       call seq_diag_ocn_moab(ocn(ens1), infodata, do_o2x=.true., do_x2o=.true., do_xao=.true.)
       call driver_trace_end(trace_budget0)
       call t_drvstopf ('CPL:BUDGET0',cplrun=lcplrun,budget=.true.)
    end if
  end subroutine cime_run_calc_budgets3

!----------------------------------------------------------------------------------

  subroutine cime_run_write_history(lnd2glc_averaged_now)

    !----------------------------------------------------------
    ! Write history file, only AVs on CPLID
    !----------------------------------------------------------

    logical,intent(in)    :: lnd2glc_averaged_now ! Whether lnd2glc averages were taken this timestep

    type(ESMF_Time)       :: etime_curr           ! Current model time
    real(r8)              :: tbnds1_offset        ! Time offset for call to seq_hist_writeaux
    real(r8), pointer     :: p_l2gacc_lm(:,:)     ! averaged lnd->glc accumulator (moab)


    if (iamin_CPLID) then

       call cime_comp_barriers(mpicom=mpicom_CPLID, timer='CPL:HISTORY_BARRIER')
       call t_drvstartf ('CPL:HISTORY',cplrun=.true.,barrier=mpicom_CPLID)
       call driver_trace_phase_begin('CPL:HISTORY', CPLID, trace_history)
       call t_startf('CPL:cime_run_write_history')

       if ( history_alarm) then
          if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)
          if (iamroot_CPLID) then
             write(logunit,104) ' Write history file at ',ymd,tod
             call shr_sys_flush(logunit)
          endif

          call t_startf('CPL:seq_hist_write')
          call seq_hist_write(infodata, EClock_d, &
               atm, lnd, ice, ocn, rof, glc, wav, iac, &
               samegrid_al,samegrid_lr, trim(cpl_inst_tag))
          call t_stopf('CPL:seq_hist_write')

          if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
       endif

       if (do_histavg) then

          call t_startf('CPL:seq_hist_writeavg')
          call seq_hist_writeavg(infodata, EClock_d, &
               atm, lnd, ice, ocn, rof, glc, wav, iac, histavg_alarm, &
               trim(cpl_inst_tag), rofrun_alarm)
          call t_stopf('CPL:seq_hist_writeavg')

       endif

       if (do_hist_a2x) then

          call t_startf('CPL:seq_hist_writeaux-a2x')
          do eai = 1,num_inst_atm
             inst_suffix =  component_get_suffix(atm(eai))
             if (trim(hist_a2x_flds) == 'all') then
                call seq_hist_writeaux(infodata, EClock_d, atm(eai), flow='c2x', &
                     aname='a2x',dname='doma', inst_suffix=trim(inst_suffix), &
                     nx=atm_nx, ny=atm_ny, nt=ncpl)
             else
                call seq_hist_writeaux(infodata, EClock_d, atm(eai), flow='c2x', &
                     aname='a2x',dname='doma', inst_suffix=trim(inst_suffix), &
                     nx=atm_nx, ny=atm_ny, nt=ncpl, flds=hist_a2x_flds)
             endif
          enddo
          call t_stopf('CPL:seq_hist_writeaux-a2x')

       endif

       if (do_hist_a2x1hri .and. t1hr_alarm) then

          call t_startf('CPL:seq_hist_writeaux-a2x1hri')
          do eai = 1,num_inst_atm
             inst_suffix =  component_get_suffix(atm(eai))
             if (trim(hist_a2x1hri_flds) == 'all') then
                call seq_hist_writeaux(infodata, EClock_d, atm(eai), flow='c2x', &
                     aname='a2x1hi',dname='doma',inst_suffix=trim(inst_suffix),  &
                     nx=atm_nx, ny=atm_ny, nt=24)
             else
                call seq_hist_writeaux(infodata, EClock_d, atm(eai), flow='c2x', &
                     aname='a2x1hi',dname='doma',inst_suffix=trim(inst_suffix),  &
                     nx=atm_nx, ny=atm_ny, nt=24, flds=hist_a2x1hri_flds)
             endif
          enddo
          call t_stopf('CPL:seq_hist_writeaux-a2x1hri')

       endif

       if (do_hist_a2x1hr) then

          call t_startf('CPL:seq_hist_writeaux-a2x1hr')
          do eai = 1,num_inst_atm
             inst_suffix =  component_get_suffix(atm(eai))
             if (trim(hist_a2x1hr_flds) == 'all') then
                call seq_hist_writeaux(infodata, EClock_d, atm(eai), flow='c2x', &
                     aname='a2x1h',dname='doma',inst_suffix=trim(inst_suffix),  &
                     nx=atm_nx, ny=atm_ny, nt=24, write_now=t1hr_alarm)
             else
                call seq_hist_writeaux(infodata, EClock_d, atm(eai), flow='c2x', &
                     aname='a2x1h',dname='doma',inst_suffix=trim(inst_suffix),  &
                     nx=atm_nx, ny=atm_ny, nt=24, write_now=t1hr_alarm, flds=hist_a2x1hr_flds)
             endif
          enddo
          call t_stopf('CPL:seq_hist_writeaux-a2x1hr')

       endif

       if (do_hist_a2x3hr) then

          call t_startf('CPL:seq_hist_writeaux-a2x3hr')
          do eai = 1,num_inst_atm
             inst_suffix =  component_get_suffix(atm(eai))
             if (trim(hist_a2x3hr_flds) == 'all') then
                call seq_hist_writeaux(infodata, EClock_d, atm(eai), flow='c2x', &
                     aname='a2x3h',dname='doma',inst_suffix=trim(inst_suffix),  &
                     nx=atm_nx, ny=atm_ny, nt=8, write_now=t3hr_alarm)
             else
                call seq_hist_writeaux(infodata, EClock_d, atm(eai), flow='c2x', &
                     aname='a2x3h',dname='doma',inst_suffix=trim(inst_suffix),  &
                     nx=atm_nx, ny=atm_ny, nt=8, write_now=t3hr_alarm, flds=hist_a2x3hr_flds)
             endif
          enddo
          call t_stopf('CPL:seq_hist_writeaux-a2x3hr')

       endif

       if (do_hist_a2x3hrp) then

          call t_startf('CPL:seq_hist_writeaux-a2x3hrp')
          do eai = 1,num_inst_atm
             inst_suffix = component_get_suffix(atm(eai))
             if (trim(hist_a2x3hrp_flds) == 'all') then
                call seq_hist_writeaux(infodata, EClock_d, atm(eai), flow='c2x', &
                     aname='a2x3h_prec',dname='doma',inst_suffix=trim(inst_suffix),  &
                     nx=atm_nx, ny=atm_ny, nt=8, write_now=t3hr_alarm)
             else
                call seq_hist_writeaux(infodata, EClock_d, atm(eai), flow='c2x', &
                     aname='a2x3h_prec',dname='doma',inst_suffix=trim(inst_suffix),  &
                     nx=atm_nx, ny=atm_ny, nt=8, write_now=t3hr_alarm, flds=hist_a2x3hrp_flds)
             endif
          enddo
          call t_stopf('CPL:seq_hist_writeaux-a2x3hrp')

       endif

       if (do_hist_a2x24hr) then

          call t_startf('CPL:seq_hist_writeaux-a2x24hr')
          do eai = 1,num_inst_atm
             inst_suffix = component_get_suffix(atm(eai))
             if (trim(hist_a2x24hr_flds) == 'all') then
                call seq_hist_writeaux(infodata, EClock_d, atm(eai), flow='c2x', &
                     aname='a2x1d',dname='doma',inst_suffix=trim(inst_suffix),  &
                     nx=atm_nx, ny=atm_ny, nt=1, write_now=t24hr_alarm)
             else
                call seq_hist_writeaux(infodata, EClock_d, atm(eai), flow='c2x', &
                     aname='a2x1d',dname='doma',inst_suffix=trim(inst_suffix),  &
                     nx=atm_nx, ny=atm_ny, nt=1, write_now=t24hr_alarm, flds=hist_a2x24hr_flds)
             endif
          enddo
          call t_stopf('CPL:seq_hist_writeaux-a2x24hr')

       endif

       if (do_hist_l2x1yrg) then
          ! We use a different approach here than for other aux hist files: For other
          ! files, we let seq_hist_writeaux accumulate fields in time. However, if we
          ! stop in the middle of an accumulation period, these accumulated fields get
          ! reset (because they aren't written to the cpl restart file); this is
          ! potentially a problem for this year-long accumulation. Thus, here, we use
          ! the existing accumulated fields from prep_glc_mod, because those *do*
          ! continue properly through a restart.

          ! The logic here assumes that we average the lnd2glc fields exactly at the
          ! year boundary - no more and no less. If that's not the case, we're likely
          ! to be writing the wrong thing to these aux files, so we check that
          ! assumption here.
          if (t1yr_alarm .and. .not. lnd2glc_averaged_now) then
             write(logunit,*) 'ERROR: histaux_l2x1yrg requested;'
             write(logunit,*) 'it is the year boundary, but lnd2glc fields were not averaged this time step.'
             call shr_sys_abort(subname// &
                  ' do_hist_l2x1yrg and t1yr_alarm are true, but lnd2glc_averaged_now is false')
          end if
          if (lnd2glc_averaged_now .and. .not. t1yr_alarm) then
             ! If we're averaging more frequently than yearly, then just writing the
             ! current values of the averaged fields once per year won't give the true
             ! annual averages.
             write(logunit,*) 'ERROR: histaux_l2x1yrg requested;'
             write(logunit,*) 'lnd2glc fields were averaged this time step, but it is not the year boundary.'
             write(logunit,*) '(It only works to request histaux_l2x1yrg if GLC_AVG_PERIOD is yearly.)'
             call shr_sys_abort(subname// &
                  ' do_hist_l2x1yrg and lnd2glc_averaged_now are true, but t1yr_alarm is false')
          end if

          if (t1yr_alarm) then
             call seq_timemgr_EClockGetData( EClock_d, ECurrTime = etime_curr)
             ! We need to pass in tbnds1_offset because (unlike with most
             ! seq_hist_writeaux calls) here we don't call seq_hist_writeaux every time
             ! step, so the automatically determined lower time bound can be wrong. For
             ! typical runs with a noleap calendar, we want tbnds1_offset =
             ! -365. However, to determine this more generally, based on the calendar
             ! we're using, we call this shr_cal routine.
             call shr_cal_ymds2rday_offset(etime=etime_curr, &
                  rdays_offset = tbnds1_offset, &
                  years_offset = -1)

             call t_startf('CPL:seq_hist_writeaux-l2x1yrg')
             ! the averaged data lives in the prep_glc accumulator array, not in the
             ! (instantaneous) l2x tags; the attribute vector supplies the field list
             p_l2gacc_lm => prep_glc_get_l2gacc_lm()
             do eli = 1,num_inst_lnd
                inst_suffix = component_get_suffix(lnd(eli))
                ! Use yr_offset=-1 so the file with fields from year 1 has time stamp
                ! 0001-01-01 rather than 0002-01-01, etc.
                call seq_hist_writeaux(infodata, EClock_d, lnd(eli), flow='c2x', &
                     aname='l2x1yr_glc',dname='doml',inst_suffix=trim(inst_suffix),  &
                     nx=lnd_nx, ny=lnd_ny, nt=1, write_now=.true., &
                     tbnds1_offset = tbnds1_offset, yr_offset=-1, &
                     av_to_write=prep_glc_get_l2gacc_lx_one_instance(eli), &
                     matrix=p_l2gacc_lm)
             enddo
             call t_stopf('CPL:seq_hist_writeaux-l2x1yrg')

          endif
       endif

       if (do_hist_l2x) then

          call t_startf('CPL:seq_hist_writeaux-l2x')
          do eli = 1,num_inst_lnd
             inst_suffix =  component_get_suffix(lnd(eli))
             call seq_hist_writeaux(infodata, EClock_d, lnd(eli), flow='c2x', &
                  aname='l2x',dname='doml',inst_suffix=trim(inst_suffix),  &
                  nx=lnd_nx, ny=lnd_ny, nt=ncpl)
          enddo
          call t_stopf('CPL:seq_hist_writeaux-l2x')

       endif
       if (do_hist_z2x) then
          do ezi = 1,num_inst_iac
             inst_suffix =  component_get_suffix(iac(ezi))
             call seq_hist_writeaux(infodata, EClock_d, iac(ezi), flow='c2x', &
                  aname='z2x',dname='domz',inst_suffix=trim(inst_suffix), &
                  nx=iac_nx, ny=iac_ny, nt=ncpl)
          enddo
       endif

       call t_stopf('CPL:cime_run_write_history')
       call driver_trace_end(trace_history)
       call t_drvstopf  ('CPL:HISTORY',cplrun=.true.)

    end if

    integer(c_int64_t) :: trace_history

104 format( A, i10.8, i8)
  end subroutine cime_run_write_history

!----------------------------------------------------------------------------------

  subroutine cime_run_write_restart(drv_pause, write_restart, drv_resume_file)

    !----------------------------------------------------------
    ! Write driver restart file
    !----------------------------------------------------------

    logical         , intent(in)    :: drv_pause
    logical         , intent(in)    :: write_restart
    character(len=*), intent(inout) :: drv_resume_file ! Driver resets state from restart file

    integer(c_int64_t) :: trace_restart

103 format( 5A )
104 format( A, i10.8, i8)


    if (iamin_CPLID) then
       if ( (restart_alarm .or. drv_pause)) then
          call cime_comp_barriers(mpicom=mpicom_CPLID, timer='CPL:RESTART_BARRIER')
          call t_drvstartf ('CPL:RESTART',cplrun=.true.,barrier=mpicom_CPLID)
          call driver_trace_phase_begin('CPL:RESTART', CPLID, trace_restart)
          call t_startf('CPL:cime_run_write_restart')

          if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)
          if (iamroot_CPLID) then
             write(logunit,104) ' Write restart file at ',ymd,tod
             call shr_sys_flush(logunit)
          endif

#ifdef MOABDEBUG
          call write_moab_state( .true. )
#endif
          call t_startf('CPL:seq_rest_mb_write')
          call seq_rest_mb_write(EClock_d, seq_SyncClock, infodata,       &
               atm, lnd, ice, ocn, rof, glc, wav, esp, iac,            &
               trim(cpl_inst_tag), samegrid_al, samegrid_lr, drv_resume_file)
          call t_stopf('CPL:seq_rest_mb_write')

          if (iamroot_CPLID) then
             write(logunit,103) ' Restart filename: ',trim(drv_resume_file)
             call shr_sys_flush(logunit)
          endif

          if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)

          call t_stopf('CPL:cime_run_write_restart')
          call driver_trace_end(trace_restart)
          call t_drvstopf  ('CPL:RESTART',cplrun=.true.)
       else
          drv_resume_file = ' '
       endif
    end if

  end subroutine cime_run_write_restart

!----------------------------------------------------------------------------------

  subroutine cime_write_performance_checkpoint(output_ckpt, ckpt_filename, &
                                               ckpt_mpicom)

    !----------------------------------------------------------
    ! Checkpoint performance data
    !----------------------------------------------------------

    logical, intent(in)             :: output_ckpt
    character(len=*), intent(in)    :: ckpt_filename
    integer, intent(in)             :: ckpt_mpicom

103 format( 5A )
104 format( A, i10.8, i8)

    call t_adj_detailf(+1)

    call t_startf("sync1_tprf")
    call mpi_barrier(ckpt_mpicom,ierr)
    call t_stopf("sync1_tprf")

    if (output_ckpt) then
       call t_prf(filename=trim(ckpt_filename), mpicom=ckpt_mpicom, &
            num_outpe=0, output_thispe=output_ckpt)
    else
       call t_prf(filename=trim(ckpt_filename), mpicom=ckpt_mpicom, &
            num_outpe=0)
    endif

    call t_startf("sync2_tprf")
    call mpi_barrier(ckpt_mpicom,ierr)
    call t_stopf("sync2_tprf")

    call t_adj_detailf(-1)

  end subroutine cime_write_performance_checkpoint

!----------------------------------------------------------------------------------
!
! The following subroutines improve robustness of restart writing and reading.
!
! It's possible for a crash that occurs during restart writing to lead to
! inconsistent or incomplete rpointer files. While we can't salvage the restart
! files in general, we can at least provide a consistent set of rpointer files
! -- namely, the previous ones -- for the next restart.
!
! These routines provide this capability by copying all rpointer.X files to
! rpointer.X.prev before components write restart files, then removing
! rpointer.X.prev files when all components are done.
!
! If a crash occurs midway through, on restart, the consistent rpointer.X.prev
! files will be used.
!
!----------------------------------------------------------------------------------

  subroutine rpointer_prepare_restart()
    ! Prepare to restart. If .prev file are present, something went wrong in the
    ! previous run's final restart write. Use the .prev files instead of the
    ! invalid regular ones. If there are no prev files, then this subroutine
    ! doesn't do anything.
    !
    ! This routine is called independently of the ones after it; in particular,
    ! it does not require the manager to be initialized.

    integer :: i, n, idxlist(rpointer_ncomp), sleep_len, rcode, unit
    logical :: file_exists, ok, same, complete

    ! Each rank checks if .prev files exist.
    n = 0
    do i = 1, rpointer_ncomp
       inquire(file='rpointer.'//rpointer_suffixes(i)//'.prev', &
            exist=file_exists)
       if (file_exists) then
          n = n + 1
          idxlist(n) = i
       end if
    end do

    if (n == 0) return

    ! .prev files exist.

    ! Check that there is not an rpointer.x file with no corresponding
    ! rpointer.x.prev file. If there is, then we assume the .prev files are
    ! incomplete and error out. Note the presence of at least one
    ! rpointer.x.prev file means something went wrong in the previous run, so
    ! it's best to let the user sort things out.
    if (iamroot_CPLID) then
       complete = .true.
       do i = 1, rpointer_ncomp
          inquire(file='rpointer.'//rpointer_suffixes(i), &
               exist=file_exists)
          if (file_exists) then
             inquire(file='rpointer.'//rpointer_suffixes(i)//'.prev', &
                  exist=file_exists)
             if (.not. file_exists) then
                complete = .false.
                write(logunit,'(3a)') 'rpointer> ERROR: ', rpointer_suffixes(i), &
                     ' has an rpointer.x file with no corresponding rpointer.x.prev file'
             end if
          end if
       end do
       if (.not. complete) then
          call shr_sys_abort('rpointer_prepare_restart: &
               &rpointer.x.prev files exist but rpointer.y &
               &has no corresponding rpointer.y.prev file.')
       end if
    end if

    ! The root rank copies the .prev files to regular files.
    if (iamroot_CPLID) then
       do i = 1, n
          rcode = copy_and_trim_rpointer_file( &
               'rpointer.'//rpointer_suffixes(idxlist(i))//'.prev', &
               'rpointer.'//rpointer_suffixes(idxlist(i)))
          if (rcode /= 0) write(logunit,*) 'rpointer> copy x.prev->x', rcode
       end do
    end if

    ! Read-after-write consistency generally does not hold, so each rank
    ! waits until it does, as follows: Check if rpointer.x is the same as
    ! rpointer.x.prev. If not, then sleep and loop to try again. The sleep
    ! period doubles each try until 15 seconds have elapsed, at which point,
    ! if consistency still doesn't hold, give up.
    sleep_len = 1
    do while (.true.)
       ok = .true.
       do i = 1, n
          same = are_files_same( &
               'rpointer.'//rpointer_suffixes(idxlist(i))//'.prev', &
               'rpointer.'//rpointer_suffixes(idxlist(i)))
          if (.not. same) then
             ok = .false.
             exit
          end if
       end do
       if (ok) exit
       call sleep(sleep_len)
       sleep_len = 2*sleep_len
       ! Wait for up to 8 + 4 + 2 + 1 = 15 seconds.
       if (sleep_len > 8) exit
    end do
    if (.not. ok) then
       call shr_sys_abort('rpointer_prepare_restart: &
            &Could not copy rpointer.x.prev to rpointer.x')
    end if
    ! This rank is consistent. Wait for everyone else.
    call mpi_barrier(mpicom_GLOID, rcode)

    ! After the barrier exits, the root rank can delete the .prev files.
    if (iamroot_CPLID) then
       unit = shr_file_getUnit()
       do i = 1, n
          open(file='rpointer.'//rpointer_suffixes(i)//'.prev', &
               unit=unit, iostat=rcode)
          if (rcode == 0) close(unit=unit, status='delete', iostat=rcode)
       end do
       call shr_file_freeUnit(unit)
    end if

  contains

    function are_files_same(afname, bfname) result(same)
      ! Do files afname and bfname contain the same contents?

      character(*), intent(in) :: afname, bfname

      integer :: aunit, bunit, astat, bstat, i, line
      character(1024) :: abuf, bbuf
      logical :: same

      same = .true.

      aunit = shr_file_getUnit()
      bunit = shr_file_getUnit()

      open(aunit, file=trim(afname), action='READ', iostat=astat)
      open(bunit, file=trim(bfname), action='READ', iostat=bstat)

      if ((astat == 0) .neqv. (bstat == 0)) same = .false.

      if (same .and. astat /= 0) same = .false.

      if (same) then
         astat = 0
         bstat = 0
         abuf(:) = ' '
         bbuf(:) = ' '
         line = 1
         do while (same .and. astat == 0 .and. bstat == 0)
            read(aunit, '(a1024)', iostat=astat) abuf
            read(bunit, '(a1024)', iostat=bstat) bbuf
            if ((astat == 0) .neqv. (bstat == 0)) then
               same = .false.
               exit
            end if
            if (astat /= 0) exit
            do i = 1, 1024
               if (abuf(i:i) /= bbuf(i:i)) then
                  same = .false.
                  exit
               end if
            end do
            line = line + 1
         end do
      end if

      close(aunit)
      close(bunit)
      call shr_file_freeUnit(aunit)
      call shr_file_freeUnit(bunit)

    end function are_files_same

  end subroutine rpointer_prepare_restart

  subroutine rpointer_init_manager()
    ! Initialize a manager that is accessed through calls to rpointer_manage.

    integer :: i, n

    rpointer_mgr%verbose = .false.
    rpointer_mgr%rang(:) = .false.

    do i = 1, rpointer_ncomp
       rpointer_mgr%clock(i)%ptr => null()
    end do

    rpointer_mgr%cpresent(:) = .false.
    n = 0

    if (atm_present) then
       n = n + 1
       rpointer_mgr%cpresent(comp_num_atm) = .true.
       rpointer_mgr%clock(comp_num_atm)%ptr => EClock_a
    end if
    if (lnd_present) then
       n = n + 1
       rpointer_mgr%cpresent(comp_num_lnd) = .true.
       rpointer_mgr%clock(comp_num_lnd)%ptr => EClock_l
    end if
    if (ice_present) then
       n = n + 1
       rpointer_mgr%cpresent(comp_num_ice) = .true.
       rpointer_mgr%clock(comp_num_ice)%ptr => EClock_i
    end if
    if (ocn_present) then
       n = n + 1
       rpointer_mgr%cpresent(comp_num_ocn) = .true.
       rpointer_mgr%clock(comp_num_ocn)%ptr => EClock_o
    end if
    if (glc_present) then
       n = n + 1
       rpointer_mgr%cpresent(comp_num_glc) = .true.
       rpointer_mgr%clock(comp_num_glc)%ptr => EClock_g
    end if
    if (rof_present) then
       n = n + 1
       rpointer_mgr%cpresent(comp_num_rof) = .true.
       rpointer_mgr%clock(comp_num_rof)%ptr => EClock_r
    end if
    if (wav_present) then
       n = n + 1
       rpointer_mgr%cpresent(comp_num_wav) = .true.
       rpointer_mgr%clock(comp_num_wav)%ptr => EClock_w
    end if
    if (esp_present) then
       n = n + 1
       rpointer_mgr%cpresent(comp_num_esp) = .true.
       rpointer_mgr%clock(comp_num_esp)%ptr => EClock_e
    end if
    if (iac_present) then
       n = n + 1
       rpointer_mgr%cpresent(comp_num_iac) = .true.
       rpointer_mgr%clock(comp_num_iac)%ptr => EClock_z
    end if
    n = n + 1
    rpointer_mgr%cpresent(rpointer_ncomp) = .true.
    rpointer_mgr%clock(rpointer_ncomp)%ptr => EClock_d

    rpointer_mgr%npresent = n
    rpointer_mgr%remove_prev_in_next_call = .false.

  end subroutine rpointer_init_manager

  subroutine rpointer_manage(force_remove)
    ! Call this routine at certain places in the driver loop. This subroutine
    ! monitors the restart alarms of all the active components and carries out
    ! the steps required for rpointer file consistency based on state.

    logical, intent(in) :: force_remove ! force removal of .prev files in this call

    integer :: i, n, rcode, unit
    logical :: previous_rings, file_exists
    character(32) :: buf

    if (.not. iamroot_CPLID) return

    if (rpointer_mgr%remove_prev_in_next_call .or. force_remove) then
       ! Now we've been told the restart writes really are all valid. Remove the
       ! .prev files.
       unit = shr_file_getUnit()
       do i = 1, size(rpointer_suffixes,1)
          if (rpointer_mgr%cpresent(i)) then
             buf = 'rpointer.'//rpointer_suffixes(i)//'.prev'
             inquire(file=trim(buf), exist=file_exists)
             if (file_exists) then
                open(file=trim(buf), unit=unit, iostat=rcode)
                if (rcode == 0) close(unit, status='delete', iostat=rcode)
             end if
          end if
       end do
       call shr_file_freeUnit(unit)
       rpointer_mgr%rang(:) = .false.
       rpointer_mgr%remove_prev_in_next_call = .false.
       if (rpointer_mgr%verbose) write(logunit,*) 'rpointer> rm .prev files'
       return
    end if

    previous_rings = .false.
    do i = 1, rpointer_ncomp
       if (rpointer_mgr%rang(i)) previous_rings = .true.
    end do

    n = 0
    do i = 1, rpointer_ncomp
       if (.not. rpointer_mgr%cpresent(i)) cycle
       if (.not. rpointer_mgr%rang(i)) then
          if (seq_timemgr_alarmIsOn(rpointer_mgr%clock(i)%ptr, &
               seq_timemgr_alarm_restart)) then
             rpointer_mgr%rang(i) = .true.
          end if
       end if
       if (rpointer_mgr%rang(i)) n = n + 1
    end do

    if (n > 0 .and. rpointer_mgr%verbose) then
       write (logunit,*) 'rpointer> state'
       do i = 1, rpointer_ncomp
          if (rpointer_mgr%cpresent(i)) then
             write (logunit, '(a,i2,i2,i2,a4,l2)') &
                  'rpointer>',i,n,rpointer_mgr%npresent,rpointer_suffixes(i), &
                  rpointer_mgr%rang(i)
          end if
       end do
    end if

    if (previous_rings .and. n == rpointer_mgr%npresent) then
       ! All restart timers have rung. Get ready to remove the .prev files. We
       ! don't want to do it in this rpointer_manage call, however. Because of
       ! things like partial steps in the atmosphere model (initiated from
       ! cime_final rather than cime_run), we can't yet be sure all
       ! restart-related writes at the level of history tapes are complete. Set
       ! our state to tell us that in the next call, we can remove the files.
       rpointer_mgr%remove_prev_in_next_call = .true.
       if (rpointer_mgr%verbose) &
            write(logunit,*) 'rpointer> set remove_prev_in_next_call=true'
       return
    else if (.not. previous_rings) then
       if (n == 0) then
          ! Nothing happened.
          return
       else
          ! A new round of restart writes is starting. Copy previous, valid
          ! rpointer files to .prev in case one or more of the restart writes that
          ! are about to occur fail.
          do i = 1, size(rpointer_suffixes,1)
             if (rpointer_mgr%cpresent(i)) then
                buf = 'rpointer.'//rpointer_suffixes(i)
                inquire(file=trim(buf), exist=file_exists)
                if (file_exists) then
                   rcode = copy_and_trim_rpointer_file(trim(buf), &
                        'rpointer.'//rpointer_suffixes(i)//'.prev')
                   if (rcode /= 0 .and. rpointer_mgr%verbose) &
                        write(logunit,*) 'rpointer> copy x->x.prev',rcode
                   if (rpointer_mgr%verbose) then
                      if (rcode == 0) then
                         write(logunit,*) 'rpointer> copied: ', rpointer_suffixes(i)
                      else
                         write(logunit,*) 'rpointer> failed to copy: ', rpointer_suffixes(i)
                      end if
                   end if
                end if
             end if
          end do
          return
       end if
    end if

    ! If we reach this point, there were previous rings and n < npresent,
    ! meaning > 2 iterations of the driver run loop will occur before all
    ! restart alarms have rung, now that at least one has rung. Don't do
    ! anything more yet.

  end subroutine rpointer_manage

  function copy_and_trim_rpointer_file(src, dst) result(out)
    ! Copy rpointer file src to dst, with the caveat that the lines are
    ! trimmed. We found that shr_file_put would result in mysterious errors
    ! preventing copying, whereas this manual approach has yet to exhibit this
    ! problem.

    character(*), intent(in) :: src, dst

    character(1024) :: buf
    character(16) :: status
    integer :: soi, doi, stat, out
    logical :: file_exists

    soi = shr_file_getUnit()
    out = 0
    open(soi, file=trim(src), status='old', action='read', iostat=stat)
    if (stat /= 0) then
       out = -3
       call shr_file_freeUnit(soi)
       return
    end if
    inquire(file=trim(dst), exist=file_exists)
    ! Probably not needed; always using 'replace' I think should work.
    if (file_exists) then
       status = 'replace'
    else
       status = 'new'
    end if
    doi = shr_file_getUnit()
    open(doi, file=trim(dst), status=trim(status), action='write', iostat=stat)
    if (stat /= 0) then
       close(soi)
       out = -2
       call shr_file_freeUnit(soi)
       call shr_file_freeUnit(doi)
       return
    end if
    do while (.true.)
       read(soi, '(a1024)', iostat=stat) buf
       if (stat /= 0) exit
       write(doi, '(a)', iostat=stat) trim(buf)
       if (stat /= 0) out = -1
    end do
    close(soi)
    close(doi)
    call shr_file_freeUnit(soi)
    call shr_file_freeUnit(doi)

  end function copy_and_trim_rpointer_file

end module cime_comp_mod
