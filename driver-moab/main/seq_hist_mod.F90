! !MODULE: seq_hist_mod -- cpl7 history writing routines
!
! !DESCRIPTION:
!
!    Creates cpl7 history files, instantanious, time-avg, and auxilliary
!
! !REVISION HISTORY:
!     2009-Sep-25 - B. Kauffman - move from cpl7 main program into hist module
!     2009-mmm-dd - T. Craig - initial versions
!
! !INTERFACE: ------------------------------------------------------------------

module seq_hist_mod

  ! !USES:

  use shr_kind_mod,      only: R8 => SHR_KIND_R8, IN => SHR_KIND_IN
  use shr_kind_mod,      only: CL => SHR_KIND_CL, CS => SHR_KIND_CS
  use shr_kind_mod,      only: CXX => SHR_KIND_CXX
  use shr_sys_mod,       only: shr_sys_abort, shr_sys_flush
  use shr_cal_mod,       only: shr_cal_date2ymd, shr_cal_datetod2string, shr_cal_ymdtod2string
  use mct_mod           ! adds mct_ prefix to mct lib
  use ESMF

  use seq_infodata_mod  ! "infodata" gathers various control flags into one datatype
  use seq_timemgr_mod   ! clock & alarm routines
  use seq_io_mod        ! lower level io routines

  use seq_comm_mct     , only: seq_comm_getdata=>seq_comm_setptrs
  use seq_comm_mct, only: nens   ! ensemble width of the coupler tags
  use seq_comm_mct, only: seq_comm_inst   ! instance number of a component id
  use seq_comm_mct,      only: seq_comm_setnthreads, seq_comm_iamin
  use seq_comm_mct,      only: CPLID, GLOID, logunit, loglevel
  use seq_comm_mct,      only: num_inst_atm, num_inst_lnd, num_inst_ocn
  use seq_comm_mct,      only: num_inst_ice, num_inst_glc, num_inst_wav
  use seq_comm_mct,      only: num_inst_rof, num_inst_xao, num_inst_iac

  use prep_ocn_mod,      only: prep_ocn_get_r2x_ox
  use prep_ocn_mod,      only: prep_ocn_get_x2oacc_ox
  use prep_ocn_mod,      only: prep_ocn_get_x2oacc_om_cnt
  use prep_ocn_mod,      only: prep_ocn_get_x2oacc_om
  use prep_atm_mod,      only: prep_atm_get_o2x_am
  use prep_lnd_mod,      only: prep_lnd_get_x2l_lm
  use prep_aoflux_mod,   only: prep_aoflux_get_xao_ox
  use prep_aoflux_mod,   only: prep_aoflux_get_xao_ax

  use seq_comm_mct,     only: mbaxid, mbixid, mboxid, mblxid, mbrxid, mbofxid, mbgxid
  use seq_flds_mod, only: seq_flds_a2x_fields, seq_flds_xao_fields, seq_flds_o2x_fields, seq_flds_x2o_fields
  use seq_flds_mod, only: seq_flds_i2x_fields, seq_flds_r2x_fields,seq_flds_dom_fields
  use seq_flds_mod, only: seq_flds_l2x_fields, seq_flds_x2a_fields, seq_flds_x2i_fields
  use seq_flds_mod, only: seq_flds_x2l_fields, seq_flds_x2r_fields
  use seq_flds_mod, only: seq_flds_g2x_fields, seq_flds_x2g_fields
  use shr_moab_mod,      only: mbGetnCells,mbGetCellTagVals,mbSetCellTagVals

  use component_type_mod

  implicit none

  private

  ! !PUBLIC TYPES:

  ! no public types

  ! !PUBLIC MEMBER FUNCTIONS

  public :: seq_hist_write     ! write instantaneous hist file
  public :: seq_hist_writeavg  ! write time-avg      hist file
  public :: seq_hist_writeaux  ! write auxiliary     hist files
  public :: seq_hist_spewav    ! write avs to history file for debugging

  ! !PUBLIC DATA MEMBERS:

  ! no public data

  !EOP

  !----------------------------------------------------------------------------
  ! local/module data
  !----------------------------------------------------------------------------

  logical     :: iamin_CPLID            ! pe associated with CPLID
  integer(IN) :: mpicom_GLOID           ! MPI global communicator
  integer(IN) :: mpicom_CPLID           ! MPI cpl communicator

  integer(IN) :: nthreads_GLOID         ! OMP global number of threads
  integer(IN) :: nthreads_CPLID         ! OMP cpl number of threads
  logical     :: drv_threading          ! driver threading control

  logical     :: atm_present            ! .true.  => atm is present
  logical     :: lnd_present            ! .true.  => land is present
  logical     :: ice_present            ! .true.  => ice is present
  logical     :: ocn_present            ! .true.  => ocn is present
  logical     :: rof_present            ! .true.  => land runoff is present
  logical     :: glc_present            ! .true.  => glc is present
  logical     :: wav_present            ! .true.  => wav is present
  logical     :: iac_present            ! .true.  => iac is present

  logical     :: atm_prognostic         ! .true.  => atm comp expects input
  logical     :: lnd_prognostic         ! .true.  => lnd comp expects input
  logical     :: ice_prognostic         ! .true.  => ice comp expects input
  logical     :: ocn_prognostic         ! .true.  => ocn comp expects input
  logical     :: ocnrof_prognostic      ! .true.  => ocn comp expects runoff input
  logical     :: rof_prognostic         ! .true.  => rof comp expects input
  logical     :: glc_prognostic         ! .true.  => glc comp expects input
  logical     :: wav_prognostic         ! .true.  => wav comp expects input
  logical     :: iac_prognostic         ! .true.  => iac comp expects input

  logical     :: histavg_atm            ! .true.  => write atm fields to average history file
  logical     :: histavg_lnd            ! .true.  => write lnd fields to average history file
  logical     :: histavg_ocn            ! .true.  => write ocn fields to average history file
  logical     :: histavg_ice            ! .true.  => write ice fields to average history file
  logical     :: histavg_rof            ! .true.  => write rof fields to average history file
  logical     :: histavg_glc            ! .true.  => write glc fields to average history file
  logical     :: histavg_wav            ! .true.  => write wav fields to average history file
  logical     :: histavg_iac            ! .true.  => write iac fields to average history file
  logical     :: histavg_xao            ! .true.  => write flux xao fields to average history file

  logical     :: single_column

  !--- domain equivalent 2d grid size ---
  integer(IN) :: atm_nx, atm_ny         ! nx,ny of 2d grid, if known
  integer(IN) :: lnd_nx, lnd_ny         ! nx,ny of 2d grid, if known
  integer(IN) :: ice_nx, ice_ny         ! nx,ny of 2d grid, if known
  integer(IN) :: ocn_nx, ocn_ny         ! nx,ny of 2d grid, if known
  integer(IN) :: rof_nx, rof_ny         ! nx,ny of 2d grid, if known
  integer(IN) :: glc_nx, glc_ny         ! nx,ny of 2d grid, if known
  integer(IN) :: wav_nx, wav_ny         ! nx,ny of 2d grid, if known
  integer(IN) :: iac_nx, iac_ny         ! nx,ny of 2d grid, if known

  !--- temporary pointers ---
  type(mct_aVect), pointer :: r2x_ox(:)
  type(mct_aVect), pointer :: x2oacc_ox(:)
  integer        , pointer :: x2oacc_ox_cnt
  type(mct_aVect), pointer :: xao_ox(:)
  type(mct_aVect), pointer :: xao_ax(:)
  type(mct_aVect), pointer :: o2x_ax(:)

  !--- derived type for aux history accumulator buffers ---
  type :: avg_buf_type
     real(r8), allocatable :: data(:,:)  ! (numpts, nflds)
  end type avg_buf_type

  !===============================================================================
contains
  !===============================================================================

  subroutine seq_hist_write(infodata, EClock_d, &
       atm, lnd, ice, ocn, rof, glc, wav, iac, &
       samegrid_al, samegrid_lr,cpl_inst_tag)
    implicit none
    !
    ! Arguments
    type(seq_infodata_type) , intent(in)    :: infodata
    type (ESMF_Clock)       , intent(in)    :: EClock_d   ! driver clock
    type (component_type)   , intent(inout) :: atm(:)
    type (component_type)   , intent(inout) :: lnd(:)
    type (component_type)   , intent(inout) :: ice(:)
    type (component_type)   , intent(inout) :: ocn(:)
    type (component_type)   , intent(inout) :: rof(:)
    type (component_type)   , intent(inout) :: glc(:)
    type (component_type)   , intent(inout) :: wav(:)
    type (component_type)   , intent(inout) :: iac(:)
    logical        ,         intent(in) :: samegrid_al ! needed for land nx
    logical        ,         intent(in) :: samegrid_lr ! needed for land nx, too
    character(len=*)        ,  intent(in) :: cpl_inst_tag
    !
    ! Local Variables
    integer(IN)   :: curr_ymd     ! Current date YYYYMMDD
    integer(IN)   :: curr_tod     ! Current time-of-day (s)
    integer(IN)   :: start_ymd    ! Starting date YYYYMMDD
    integer(IN)   :: start_tod    ! Starting time-of-day (s)
    real(r8)      :: curr_time    ! Time interval since reference time
    integer(IN)   :: fk           ! index
    integer(IN)   :: latlonid(2)  ! ids of lat lon dimensions
    integer(IN)   :: alatlonid(2)  ! ids of atmosphere lat lon dimensions
    character(CL) :: time_units   ! units of time variable
    character(CL) :: calendar     ! calendar type
    character(CL) :: case_name    ! case name
    character(CL) :: hist_file    ! Local path to history filename
    real(r8)      :: tbnds(2)     ! CF1.0 time bounds
    logical       :: whead,wdata  ! for writing restart/history cdf files
    character(len=18) :: date_str
    character(CL) :: model_doi_url
    logical       :: bfbflag      !to write out bfbflag value
    integer       ::  ierr, dummy,nx_lnd, numpts
    real(r8), dimension(:,:), pointer  :: p_x2oacc_om
    real(r8), dimension(:,:), pointer  :: p_o2x_am
    real(r8), dimension(:,:), pointer  :: p_x2l_lm
    real(r8), dimension(:), allocatable  :: mask
    real(r8), dimension(:,:), allocatable,target  :: zeros
    type(mct_list) :: temp_list
    integer :: size_list

    !-------------------------------------------------------------------------------
    !
    !-------------------------------------------------------------------------------

    !----------------------------------------------------------------------------
    ! get required infodata
    !----------------------------------------------------------------------------
    iamin_CPLID  = seq_comm_iamin(CPLID)

    call seq_comm_getdata(GLOID,mpicom=mpicom_GLOID,nthreads=nthreads_GLOID)
    call seq_comm_getdata(CPLID,mpicom=mpicom_CPLID,nthreads=nthreads_CPLID)

    call seq_infodata_getData(infodata,       &
         drv_threading=drv_threading,         &
         atm_present=atm_present,             &
         lnd_present=lnd_present,             &
         rof_present=rof_present,             &
         ice_present=ice_present,             &
         ocn_present=ocn_present,             &
         glc_present=glc_present,             &
         wav_present=wav_present,             &
         iac_present=iac_present,             &
         atm_prognostic=atm_prognostic,       &
         lnd_prognostic=lnd_prognostic,       &
         ice_prognostic=ice_prognostic,       &
         ocn_prognostic=ocn_prognostic,       &
         ocnrof_prognostic=ocnrof_prognostic, &
         rof_prognostic=rof_prognostic,       &
         glc_prognostic=glc_prognostic,       &
         wav_prognostic=wav_prognostic,       &
         iac_prognostic=iac_prognostic,       &
         atm_nx=atm_nx, atm_ny=atm_ny,        &
         lnd_nx=lnd_nx, lnd_ny=lnd_ny,        &
         rof_nx=rof_nx, rof_ny=rof_ny,        &
         ice_nx=ice_nx, ice_ny=ice_ny,        &
         glc_nx=glc_nx, glc_ny=glc_ny,        &
         wav_nx=wav_nx, wav_ny=wav_ny,        &
         iac_nx=iac_nx, iac_ny=iac_ny,        &
         ocn_nx=ocn_nx, ocn_ny=ocn_ny,        &
         single_column=single_column,         &
         case_name=case_name,                 &
         model_doi_url=model_doi_url,         &
         bfbflag=bfbflag)


    !--- Get current date from clock needed to label the history pointer file ---

    call seq_timemgr_EClockGetData( EClock_d, curr_ymd=curr_ymd, curr_tod=curr_tod, &
         start_ymd=start_ymd, start_tod=start_tod, curr_time=curr_time, &
         calendar=calendar)
    call shr_cal_datetod2string(date_str, curr_ymd, curr_tod)

    write(hist_file,"(6a)") &
         trim(case_name), '.cpl',cpl_inst_tag,'.hi.', trim(date_str),'.nc'

    time_units = 'days since ' &
         // trim(seq_io_date2yyyymmdd(start_ymd)) // ' ' // seq_io_sec2hms(start_tod)

    if (iamin_CPLID) then

       if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)
       call seq_io_wopen(hist_file,clobber=.true., model_doi_url=model_doi_url, bfbflag=bfbflag)

       ! loop twice, first time write header, second time write data for perf

       do fk = 1,2
          if (fk == 1) then
             whead = .true.
             wdata = .false.
          elseif (fk == 2) then
             whead = .false.
             wdata = .true.
             call seq_io_enddef(hist_file)
          else
             call shr_sys_abort('seq_hist_write fk illegal')
          end if

          tbnds = curr_time
          call seq_io_write(hist_file,&
               time_units=time_units, time_cal=calendar, time_val=curr_time, &
               nt=1,whead=whead, wdata=wdata)
          if (atm_present) then
             call seq_io_write(hist_file, mbaxid, 'doma',  &
                  trim(seq_flds_dom_fields), whead=whead, wdata=wdata,nx=atm_nx, ny=atm_ny, nt=1, dims2do=alatlonid)
             call seq_io_write(hist_file, mbaxid, 'fraca',  &
                  'afrac:ifrac:ofrac:lfrac:lfrin',whead=whead, wdata=wdata,nx=atm_nx, ny=atm_ny, nt=1,dims2din=alatlonid)
             call seq_io_write(hist_file, mbaxid, 'x2a', &
                  trim(seq_flds_x2a_fields),whead=whead, wdata=wdata, nx=atm_nx, ny=atm_ny, nt=1, dims2din=alatlonid)
             call seq_io_write(hist_file, mbaxid, 'a2x', &
                  trim(seq_flds_a2x_fields),whead=whead, wdata=wdata, nx=atm_nx, ny=atm_ny, nt=1,dims2din=alatlonid)
          endif

          if (lnd_present) then
                call seq_io_write(hist_file, mblxid, 'doml', &
                  trim(seq_flds_dom_fields), whead=whead, wdata=wdata,nx=lnd_nx, ny=lnd_ny, nt=1,dims2do=latlonid)
                call seq_io_write(hist_file, mblxid, 'fracl',  &
                    'afrac:lfrac:lfrin', whead=whead, wdata=wdata, nx=lnd_nx, ny=lnd_ny, nt=1,dims2din=latlonid)
                call seq_io_write(hist_file, mblxid, 'l2x', &
                  trim(seq_flds_l2x_fields),whead=whead, wdata=wdata,nx=lnd_nx, ny=lnd_ny, nt=1, dims2din=latlonid)
                ! the land mrg, where prep_lnd_get_x2l_lm is defined, is only called if lnd_prognostic is true.
                ! MCT will still output zero because x2l is initialized to zero.  MOAB needs to
                ! handle and match that.
                if(lnd_prognostic) then
                   p_x2l_lm =>  prep_lnd_get_x2l_lm()
                   call seq_io_write(hist_file, mblxid, 'x2l',&
                     trim(seq_flds_x2l_fields), whead=whead, wdata=wdata, nx=lnd_nx, ny=lnd_ny, &
                     nt=1,matrix=p_x2l_lm,dims2din=latlonid)
                else
                   numpts = mbGetnCells(mblxid)
                   call mct_list_init(temp_list ,seq_flds_x2l_fields)
                   size_list=mct_list_nitem (temp_list)
                   allocate(zeros(numpts,size_list))
                   zeros(:,:)=0.0_r8
                   p_x2l_lm => zeros
                   call seq_io_write(hist_file, mblxid, 'x2l',&
                     trim(seq_flds_x2l_fields), whead=whead, wdata=wdata, nx=lnd_nx, ny=lnd_ny, &
                     nt=1,matrix=p_x2l_lm,dims2din=latlonid)
                   call mct_list_clean(temp_list)
                   deallocate(zeros)
                endif
          endif

          if (rof_present) then
             call seq_io_write(hist_file, mbrxid, 'domr',  &
                  trim(seq_flds_dom_fields),whead=whead, wdata=wdata, nx=rof_nx, ny=rof_ny, nt=1,dims2do=latlonid)
             call seq_io_write(hist_file, mbrxid, 'fracr',  &
                  'lfrac:lfrin:rfrac', whead=whead, wdata=wdata, nx=rof_nx, ny=rof_ny, nt=1,dims2din=latlonid)
             call seq_io_write(hist_file, mbrxid,  'r2x', &
                  trim(seq_flds_r2x_fields), whead=whead, wdata=wdata, nx=rof_nx, ny=rof_ny, nt=1,dims2din=latlonid)
             call seq_io_write(hist_file, mbrxid, 'x2r',  &
                  trim(seq_flds_x2r_fields), whead=whead, wdata=wdata,nx=rof_nx, ny=rof_ny, nt=1, dims2din=latlonid)
          endif

          if (ocn_present) then
             call seq_io_write(hist_file, mboxid, 'domo',  &
                  trim(seq_flds_dom_fields), whead=whead, wdata=wdata, nx=ocn_nx, ny=ocn_ny, nt=1, dims2do=latlonid)
             call seq_io_write(hist_file, mboxid, 'fraco',  &
                  'afrac:ifrac:ofrac:ifrad:ofrad', whead=whead, wdata=wdata, nx=ocn_nx, ny=ocn_ny, nt=1, dims2din=latlonid)
             call seq_io_write(hist_file, mboxid,  'o2x', &
                  trim(seq_flds_o2x_fields), whead=whead, wdata=wdata, nx=ocn_nx, ny=ocn_ny, nt=1, dims2din=latlonid)

             ! instead of writing x2o, write x2oacc
             ! x2oacc_om is allocated in prep_ocn_init which is always called
             p_x2oacc_om => prep_ocn_get_x2oacc_om()
             call seq_io_write(hist_file, mboxid, 'x2oacc', &
                  trim(seq_flds_x2o_fields), &
                  whead=whead, wdata=wdata, nx=ocn_nx, ny=ocn_ny, nt=1, dims2din=latlonid,  matrix=p_x2oacc_om)

             x2oacc_ox_cnt => prep_ocn_get_x2oacc_om_cnt()
             call seq_io_write(hist_file, x2oacc_ox_cnt, 'x2oacc_ox_cnt',  &
                  whead=whead, wdata=wdata)

             call seq_io_write(hist_file, mbofxid, 'xaoo',  &
                   trim(seq_flds_xao_fields), whead=whead, wdata=wdata, nx=ocn_nx, ny=ocn_ny, nt=1, dims2din=latlonid)

             ! the atm mrg, where prep_atm_get_o2x_am is defined, is only called if atm_prognostic is true.
             ! MCT will still output zero because o2xa is initialized to zero.  MOAB needs to
             ! handle and match that.
             if(atm_prognostic) then
                p_o2x_am => prep_atm_get_o2x_am()
                call seq_io_write(hist_file, mbaxid, 'o2xa',  &
                    trim(seq_flds_o2x_fields), &
                    whead=whead, wdata=wdata, nx=atm_nx, ny=atm_ny, nt=1, dims2din=alatlonid, matrix=p_o2x_am)
             else
                numpts = mbGetnCells(mbaxid)
                call mct_list_init(temp_list ,seq_flds_o2x_fields)
                size_list=mct_list_nitem (temp_list)
                allocate(zeros(numpts,size_list))
                zeros(:,:)=0.0_r8
                p_o2x_am => zeros
                call seq_io_write(hist_file, mbaxid, 'o2xa',  &
                    trim(seq_flds_o2x_fields), &
                    whead=whead, wdata=wdata, nx=atm_nx, ny=atm_ny, nt=1, dims2din=alatlonid, matrix=p_o2x_am)
                call mct_list_clean(temp_list)
                deallocate(zeros)
             endif

             call seq_io_write(hist_file, mbaxid,  'xaoa',  &
                  trim(seq_flds_xao_fields), whead=whead, wdata=wdata, nx=atm_nx, ny=atm_ny, nt=1, dims2din=alatlonid)
          endif

          if (rof_present .and. ocnrof_prognostic) then
             call seq_io_write(hist_file, mboxid, 'r2xo',  &
                  trim(seq_flds_r2x_fields), whead=whead, wdata=wdata, nx=ocn_nx, ny=ocn_ny, nt=1, dims2din=latlonid)
          endif

          if (ice_present) then
             call seq_io_write(hist_file, mbixid, 'domi',  &
                  trim(seq_flds_dom_fields), whead=whead, wdata=wdata, nx=ice_nx, ny=ice_ny, nt=1, dims2do=latlonid)
             call seq_io_write(hist_file, mbixid, 'fraci',  &
                  'afrac:ifrac:ofrac', whead=whead, wdata=wdata, nx=ice_nx, ny=ice_ny, nt=1, dims2din=latlonid)
             numpts = mbGetnCells(mbixid)
             allocate(mask(numpts))
             call mbGetCellTagVals(mbixid, 'mask',mask,numpts)
             call seq_io_write(hist_file, mbixid, 'i2x', trim(seq_flds_i2x_fields), &
                  whead=whead, wdata=wdata, nx=ice_nx, ny=ice_ny, nt=1, dims2din=latlonid,mask=mask)
             call seq_io_write(hist_file, mbixid, 'x2i', trim(seq_flds_x2i_fields), &
                  whead=whead, wdata=wdata, nx=ice_nx, ny=ice_ny, nt=1, dims2din=latlonid,mask=mask)
             deallocate(mask)
          endif

          if (glc_present) then
             call seq_io_write(hist_file, mbgxid, 'domg',  &
                  trim(seq_flds_dom_fields), whead=whead, wdata=wdata, nx=glc_nx, ny=glc_ny, nt=1, dims2do=latlonid)
             call seq_io_write(hist_file, mbgxid, 'fracg',  &
                  'gfrac:lfrac', whead=whead, wdata=wdata, nx=glc_nx, ny=glc_ny, nt=1, dims2din=latlonid)
             call seq_io_write(hist_file, mbgxid, 'g2x', &
                  trim(seq_flds_g2x_fields), whead=whead, wdata=wdata, nx=glc_nx, ny=glc_ny, nt=1, dims2din=latlonid)
             call seq_io_write(hist_file, mbgxid, 'x2g', &
                  trim(seq_flds_x2g_fields), whead=whead, wdata=wdata, nx=glc_nx, ny=glc_ny, nt=1, dims2din=latlonid)
          endif

          !MOAB TODO:  convert this
!         if (wav_present) then
!             gsmap => component_get_gsmap_cx(wav(1))
!             dom   => component_get_dom_cx(wav(1))
!             call seq_io_write(hist_file, gsmap, dom%data, 'dom_wx',  &
!                  nx=wav_nx, ny=wav_ny, nt=1, whead=whead, wdata=wdata, dims2do=latlonid, pre='domw')
!             call seq_io_write(hist_file, gsmap, fractions_wx, 'fractions_wx',  &
!                  nx=wav_nx, ny=wav_ny, nt=1, whead=whead, wdata=wdata, dims2din=latlonid, pre='fracw')
!             call seq_io_write(hist_file, wav, 'c2x', 'w2x_wx', &
!                  nx=wav_nx, ny=wav_ny, nt=1, whead=whead, wdata=wdata, dims2din=latlonid, pre='w2x')
!             call seq_io_write(hist_file, wav, 'x2c', 'x2w_wx', &
!                  nx=wav_nx, ny=wav_ny, nt=1, whead=whead, wdata=wdata, dims2din=latlonid, pre='x2w')
!          endif

          ! MOAB TODO: convert this
!          if (iac_present) then
!             gsmap => component_get_gsmap_cx(iac(1))
!             dom   => component_get_dom_cx(iac(1))
!             call seq_io_write(hist_file, gsmap, dom%data, 'dom_zx',  &
!                  nx=iac_nx, ny=iac_ny, nt=1, whead=whead, wdata=wdata, dims2do=latlonid, pre='domz')
!             call seq_io_write(hist_file, gsmap, fractions_zx, 'fractions_zx',  &
!                  nx=iac_nx, ny=iac_ny, nt=1, whead=whead, wdata=wdata, dims2din=latlonid, pre='fracz')
!             call seq_io_write(hist_file, iac, 'c2x', 'z2x_zx', &
!                  nx=iac_nx, ny=iac_ny, nt=1, whead=whead, wdata=wdata, dims2din=latlonid, pre='z2x')
!             call seq_io_write(hist_file, iac, 'x2c', 'x2z_zx', &
!                  nx=iac_nx, ny=iac_ny, nt=1, whead=whead, wdata=wdata, dims2din=latlonid, pre='x2z')
!          endif
        enddo
       call seq_io_close(hist_file)
       if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
    endif

  end subroutine seq_hist_write

  !===============================================================================

  subroutine seq_hist_writeavg(infodata, EClock_d, &
       atm, lnd, ice, ocn, rof, glc, wav, iac, write_now, cpl_inst_tag, &
       rof_coupled_now)

    implicit none

    type(seq_infodata_type) ,  intent(in) :: infodata
    type (ESMF_Clock)       ,  intent(in) :: EClock_d   ! driver clock
    type (component_type)   ,  intent(in) :: atm(:)
    type (component_type)   ,  intent(in) :: lnd(:)
    type (component_type)   ,  intent(in) :: ice(:)
    type (component_type)   ,  intent(in) :: ocn(:)
    type (component_type)   ,  intent(in) :: rof(:)
    type (component_type)   ,  intent(in) :: glc(:)
    type (component_type)   ,  intent(in) :: wav(:)
    type (component_type)   ,  intent(in) :: iac(:)
    logical                 ,  intent(in) :: write_now  ! write or accumulate
    character(len=*)        ,  intent(in) :: cpl_inst_tag
    logical                 ,  intent(in) :: rof_coupled_now ! .true. if rof coupled this step

    integer(IN)           :: curr_ymd     ! Current date YYYYMMDD
    integer(IN)           :: curr_tod     ! Current time-of-day (s)
    integer(IN)           :: prev_ymd     ! Previous date YYYYMMDD
    integer(IN)           :: prev_tod     ! Previous time-of-day (s)
    integer(IN)           :: start_ymd    ! Starting date YYYYMMDD
    integer(IN)           :: start_tod    ! Starting time-of-day (s)
    real(r8)              :: curr_time    ! Time interval since reference time
    real(r8)              :: prev_time    ! Time interval since reference time
    real(r8)              :: avg_time     ! Average time of tavg
    integer(IN)           :: yy, mm, dd   ! year,  month,  day
    integer(IN)           :: fk           ! index
    character(CL)         :: time_units   ! units of time variable
    character(CL)         :: calendar     ! calendar type
    character(CL)         :: case_name    ! case name
    character(CL)         :: hist_file    ! Local path to history filename
    logical               :: whead, wdata ! flags write header vs. data
    integer(IN)           :: iidx         ! component instance counter

    type(avg_buf_type), save :: a2x_ax_avg(num_inst_atm)
    type(avg_buf_type), save :: x2a_ax_avg(num_inst_atm)
    type(avg_buf_type), save :: l2x_lx_avg(num_inst_lnd)
    type(avg_buf_type), save :: x2l_lx_avg(num_inst_lnd)
    type(avg_buf_type), save :: r2x_rx_avg(num_inst_rof)
    type(avg_buf_type), save :: x2r_rx_avg(num_inst_rof)
    type(avg_buf_type), save :: o2x_ox_avg(num_inst_ocn)
    type(avg_buf_type), save :: x2o_ox_avg(num_inst_ocn)
    type(avg_buf_type), save :: i2x_ix_avg(num_inst_ice)
    type(avg_buf_type), save :: x2i_ix_avg(num_inst_ice)
    type(avg_buf_type), save, allocatable :: xao_ox_avg(:)
    type(avg_buf_type), save, allocatable :: xao_ax_avg(:)

    integer(IN)    , save  :: cnt                 ! counts samples in tavg
    real(r8)       , save  :: tbnds(2)            ! CF1.0 time bounds
    character(len=18) :: date_str

    logical        , save  :: first_call = .true. ! flags 1st call of this routine
    logical        , save  :: rof_coupled = .false. ! .true. once rof has coupled at least once

    integer(IN)   :: numpts, nflds, ii
    real(r8), allocatable :: tag_data(:)
    real(r8), allocatable, target :: matrix_data(:,:)
    real(r8), dimension(:,:), pointer :: p_matrix
    real(r8), dimension(:,:), pointer :: p_x2l_lm ! land merge snapshot of x2l
    type(mct_list) :: temp_list
    type(mct_string) :: mctOStr
    character(CL) :: model_doi_url

    !-------------------------------------------------------------------------------
    !
    !-------------------------------------------------------------------------------

    !----------------------------------------------------------------------------
    ! get required infodata
    !----------------------------------------------------------------------------
    iamin_CPLID  = seq_comm_iamin(CPLID)
    call seq_comm_getdata(GLOID, &
         mpicom=mpicom_GLOID, nthreads=nthreads_GLOID)
    call seq_comm_getdata(CPLID, &
         mpicom=mpicom_CPLID, nthreads=nthreads_CPLID)

    call seq_infodata_getData(infodata,       &
         drv_threading=drv_threading,         &
         atm_present=atm_present,             &
         lnd_present=lnd_present,             &
         rof_present=rof_present,             &
         ice_present=ice_present,             &
         ocn_present=ocn_present,             &
         glc_present=glc_present,             &
         wav_present=wav_present,             &
         iac_present=iac_present,             &
         atm_prognostic=atm_prognostic,       &
         lnd_prognostic=lnd_prognostic,       &
         ice_prognostic=ice_prognostic,       &
         ocn_prognostic=ocn_prognostic,       &
         ocnrof_prognostic=ocnrof_prognostic, &
         glc_prognostic=glc_prognostic,       &
         wav_prognostic=wav_prognostic,       &
         atm_nx=atm_nx,  atm_ny=atm_ny,       &
         lnd_nx=lnd_nx,  lnd_ny=lnd_ny,       &
         rof_nx=rof_nx,  rof_ny=rof_ny,       &
         ice_nx=ice_nx,  ice_ny=ice_ny,       &
         glc_nx=glc_nx,  glc_ny=glc_ny,       &
         wav_nx=wav_nx,  wav_ny=wav_ny,       &
         iac_nx=iac_nx,  iac_ny=iac_ny,       &
         ocn_nx=ocn_nx,  ocn_ny=ocn_ny,       &
         histavg_atm=histavg_atm,             &
         histavg_lnd=histavg_lnd,             &
         histavg_ocn=histavg_ocn,             &
         histavg_ice=histavg_ice,             &
         histavg_rof=histavg_rof,             &
         histavg_glc=histavg_glc,             &
         histavg_wav=histavg_wav,             &
         histavg_iac=histavg_iac,             &
         histavg_xao=histavg_xao,             &
         model_doi_url=model_doi_url)

    ! Get current date from clock needed to label the histavg pointer file

    call seq_timemgr_EClockGetData( EClock_d,  curr_ymd=curr_ymd,  curr_tod=curr_tod,  &
         start_ymd=start_ymd,  start_tod=start_tod,  curr_time=curr_time,  prev_time=prev_time,  &
         calendar=calendar)

    if (first_call) then
       if (atm_present .and. histavg_atm) then
          numpts = mbGetnCells(mbaxid)
          call mct_list_init(temp_list, seq_flds_a2x_fields)
          nflds = mct_list_nitem(temp_list)
          call mct_list_clean(temp_list)
          do iidx = 1, num_inst_atm
             allocate(a2x_ax_avg(iidx)%data(numpts, nflds))
             a2x_ax_avg(iidx)%data = 0.0_r8
          enddo
          call mct_list_init(temp_list, seq_flds_x2a_fields)
          nflds = mct_list_nitem(temp_list)
          call mct_list_clean(temp_list)
          do iidx = 1, num_inst_atm
             allocate(x2a_ax_avg(iidx)%data(numpts, nflds))
             x2a_ax_avg(iidx)%data = 0.0_r8
          enddo
       endif
       if (lnd_present .and. histavg_lnd) then
          numpts = mbGetnCells(mblxid)
          call mct_list_init(temp_list, seq_flds_l2x_fields)
          nflds = mct_list_nitem(temp_list)
          call mct_list_clean(temp_list)
          do iidx = 1, num_inst_lnd
             allocate(l2x_lx_avg(iidx)%data(numpts, nflds))
             l2x_lx_avg(iidx)%data = 0.0_r8
          enddo
          call mct_list_init(temp_list, seq_flds_x2l_fields)
          nflds = mct_list_nitem(temp_list)
          call mct_list_clean(temp_list)
          do iidx = 1, num_inst_lnd
             allocate(x2l_lx_avg(iidx)%data(numpts, nflds))
             x2l_lx_avg(iidx)%data = 0.0_r8
          enddo
       endif
       if (rof_present .and. histavg_rof) then
          numpts = mbGetnCells(mbrxid)
          call mct_list_init(temp_list, seq_flds_r2x_fields)
          nflds = mct_list_nitem(temp_list)
          call mct_list_clean(temp_list)
          do iidx = 1, num_inst_rof
             allocate(r2x_rx_avg(iidx)%data(numpts, nflds))
             r2x_rx_avg(iidx)%data = 0.0_r8
          enddo
          call mct_list_init(temp_list, seq_flds_x2r_fields)
          nflds = mct_list_nitem(temp_list)
          call mct_list_clean(temp_list)
          do iidx = 1, num_inst_rof
             allocate(x2r_rx_avg(iidx)%data(numpts, nflds))
             x2r_rx_avg(iidx)%data = 0.0_r8
          enddo
       endif
       if (ocn_present .and. histavg_ocn) then
          numpts = mbGetnCells(mboxid)
          call mct_list_init(temp_list, seq_flds_o2x_fields)
          nflds = mct_list_nitem(temp_list)
          call mct_list_clean(temp_list)
          do iidx = 1, num_inst_ocn
             allocate(o2x_ox_avg(iidx)%data(numpts, nflds))
             o2x_ox_avg(iidx)%data = 0.0_r8
          enddo
          call mct_list_init(temp_list, seq_flds_x2o_fields)
          nflds = mct_list_nitem(temp_list)
          call mct_list_clean(temp_list)
          do iidx = 1, num_inst_ocn
             allocate(x2o_ox_avg(iidx)%data(numpts, nflds))
             x2o_ox_avg(iidx)%data = 0.0_r8
          enddo
       endif
       if (ice_present .and. histavg_ice) then
          numpts = mbGetnCells(mbixid)
          call mct_list_init(temp_list, seq_flds_i2x_fields)
          nflds = mct_list_nitem(temp_list)
          call mct_list_clean(temp_list)
          do iidx = 1, num_inst_ice
             allocate(i2x_ix_avg(iidx)%data(numpts, nflds))
             i2x_ix_avg(iidx)%data = 0.0_r8
          enddo
          call mct_list_init(temp_list, seq_flds_x2i_fields)
          nflds = mct_list_nitem(temp_list)
          call mct_list_clean(temp_list)
          do iidx = 1, num_inst_ice
             allocate(x2i_ix_avg(iidx)%data(numpts, nflds))
             x2i_ix_avg(iidx)%data = 0.0_r8
          enddo
       endif
       if (ocn_present .and. histavg_xao) then
          numpts = mbGetnCells(mbofxid)
          call mct_list_init(temp_list, seq_flds_xao_fields)
          nflds = mct_list_nitem(temp_list)
          call mct_list_clean(temp_list)
          allocate(xao_ox_avg(num_inst_xao))
          do iidx = 1, num_inst_xao
             allocate(xao_ox_avg(iidx)%data(numpts, nflds))
             xao_ox_avg(iidx)%data = 0.0_r8
          enddo
       endif
       if (atm_present .and. histavg_xao) then
          numpts = mbGetnCells(mbaxid)
          call mct_list_init(temp_list, seq_flds_xao_fields)
          nflds = mct_list_nitem(temp_list)
          call mct_list_clean(temp_list)
          allocate(xao_ax_avg(num_inst_xao))
          do iidx = 1, num_inst_xao
             allocate(xao_ax_avg(iidx)%data(numpts, nflds))
             xao_ax_avg(iidx)%data = 0.0_r8
          enddo
       endif
       cnt = 0
       tbnds(1) = prev_time
       first_call = .false.
    endif

    ! Latch whether rof has coupled at least once. Until then the x2r MOAB tags
    ! have never been written, so x2r must contribute zero to the average (this
    ! matches driver-mct, where the x2r attribute vector is zero-filled at alloc).
    rof_coupled = rof_coupled .or. rof_coupled_now

    if (.not.write_now) then ! accumulate values in buffer
       cnt = cnt + 1
       allocate(tag_data(max(mbGetnCells(mbaxid),mbGetnCells(mblxid), &
                             mbGetnCells(mbrxid),mbGetnCells(mboxid), &
                             mbGetnCells(mbixid),mbGetnCells(mbofxid))))
       if (atm_present .and. histavg_atm) then
          numpts = mbGetnCells(mbaxid)
          call mct_list_init(temp_list, seq_flds_a2x_fields)
          nflds = mct_list_nitem(temp_list)
          do iidx = 1, num_inst_atm
             do ii = 1, nflds
                call mct_list_get(mctOStr, ii, temp_list)
                call mbGetCellTagVals(mbaxid, mct_string_toChar(mctOStr), tag_data, numpts, member=iidx)
                call mct_string_clean(mctOStr)
                a2x_ax_avg(iidx)%data(:,ii) = a2x_ax_avg(iidx)%data(:,ii) + tag_data(1:numpts)
             enddo
          enddo
          call mct_list_clean(temp_list)
          call mct_list_init(temp_list, seq_flds_x2a_fields)
          nflds = mct_list_nitem(temp_list)
          do iidx = 1, num_inst_atm
             do ii = 1, nflds
                call mct_list_get(mctOStr, ii, temp_list)
                call mbGetCellTagVals(mbaxid, mct_string_toChar(mctOStr), tag_data, numpts, member=iidx)
                call mct_string_clean(mctOStr)
                x2a_ax_avg(iidx)%data(:,ii) = x2a_ax_avg(iidx)%data(:,ii) + tag_data(1:numpts)
             enddo
          enddo
          call mct_list_clean(temp_list)
       endif
       if (lnd_present .and. histavg_lnd) then
          numpts = mbGetnCells(mblxid)
          call mct_list_init(temp_list, seq_flds_l2x_fields)
          nflds = mct_list_nitem(temp_list)
          do iidx = 1, num_inst_lnd
             do ii = 1, nflds
                call mct_list_get(mctOStr, ii, temp_list)
                call mbGetCellTagVals(mblxid, mct_string_toChar(mctOStr), tag_data, numpts, member=iidx)
                call mct_string_clean(mctOStr)
                l2x_lx_avg(iidx)%data(:,ii) = l2x_lx_avg(iidx)%data(:,ii) + tag_data(1:numpts)
             enddo
          enddo
          call mct_list_clean(temp_list)
          ! Accumulate x2l from the x2l_lm snapshot taken during the land merge,
          ! not from the live MOAB tag.  Fields mapped into x2l later in the same
          ! step (e.g. Flrr_volr, mapped in cime_run_rof_recv_post after the land
          ! merge has already run) would otherwise be picked up a step early and
          ! counted one extra time relative to driver-mct.  This is the same
          ! source the instantaneous history uses.
          if (lnd_prognostic) then
             do iidx = 1, num_inst_lnd
                p_x2l_lm => prep_lnd_get_x2l_lm()
                ! block iidx of the snapshot: member iidx (the only block without an ensemble)
                x2l_lx_avg(iidx)%data(:,:) = x2l_lx_avg(iidx)%data(:,:) + &
                     p_x2l_lm(:, (iidx-1)*size(x2l_lx_avg(iidx)%data,2)+1:iidx*size(x2l_lx_avg(iidx)%data,2))
             enddo
          endif
       endif
       if (rof_present .and. histavg_rof) then
          numpts = mbGetnCells(mbrxid)
          call mct_list_init(temp_list, seq_flds_r2x_fields)
          nflds = mct_list_nitem(temp_list)
          do iidx = 1, num_inst_rof
             do ii = 1, nflds
                call mct_list_get(mctOStr, ii, temp_list)
                call mbGetCellTagVals(mbrxid, mct_string_toChar(mctOStr), tag_data, numpts, member=iidx)
                call mct_string_clean(mctOStr)
                r2x_rx_avg(iidx)%data(:,ii) = r2x_rx_avg(iidx)%data(:,ii) + tag_data(1:numpts)
             enddo
          enddo
          call mct_list_clean(temp_list)
          ! x2r tags are unwritten until rof first couples; add zero until then
          if (rof_coupled) then
             call mct_list_init(temp_list, seq_flds_x2r_fields)
             nflds = mct_list_nitem(temp_list)
             do iidx = 1, num_inst_rof
                do ii = 1, nflds
                   call mct_list_get(mctOStr, ii, temp_list)
                   call mbGetCellTagVals(mbrxid, mct_string_toChar(mctOStr), tag_data, numpts, member=iidx)
                   call mct_string_clean(mctOStr)
                   x2r_rx_avg(iidx)%data(:,ii) = x2r_rx_avg(iidx)%data(:,ii) + tag_data(1:numpts)
                enddo
             enddo
             call mct_list_clean(temp_list)
          endif
       endif
       if (ocn_present .and. histavg_ocn) then
          numpts = mbGetnCells(mboxid)
          call mct_list_init(temp_list, seq_flds_o2x_fields)
          nflds = mct_list_nitem(temp_list)
          do iidx = 1, num_inst_ocn
             do ii = 1, nflds
                call mct_list_get(mctOStr, ii, temp_list)
                call mbGetCellTagVals(mboxid, mct_string_toChar(mctOStr), tag_data, numpts, member=iidx)
                call mct_string_clean(mctOStr)
                o2x_ox_avg(iidx)%data(:,ii) = o2x_ox_avg(iidx)%data(:,ii) + tag_data(1:numpts)
             enddo
          enddo
          call mct_list_clean(temp_list)
          call mct_list_init(temp_list, seq_flds_x2o_fields)
          nflds = mct_list_nitem(temp_list)
          do iidx = 1, num_inst_ocn
             do ii = 1, nflds
                call mct_list_get(mctOStr, ii, temp_list)
                call mbGetCellTagVals(mboxid, mct_string_toChar(mctOStr), tag_data, numpts, member=iidx)
                call mct_string_clean(mctOStr)
                x2o_ox_avg(iidx)%data(:,ii) = x2o_ox_avg(iidx)%data(:,ii) + tag_data(1:numpts)
             enddo
          enddo
          call mct_list_clean(temp_list)
       endif
       if (ice_present .and. histavg_ice) then
          numpts = mbGetnCells(mbixid)
          call mct_list_init(temp_list, seq_flds_i2x_fields)
          nflds = mct_list_nitem(temp_list)
          do iidx = 1, num_inst_ice
             do ii = 1, nflds
                call mct_list_get(mctOStr, ii, temp_list)
                call mbGetCellTagVals(mbixid, mct_string_toChar(mctOStr), tag_data, numpts, member=iidx)
                call mct_string_clean(mctOStr)
                i2x_ix_avg(iidx)%data(:,ii) = i2x_ix_avg(iidx)%data(:,ii) + tag_data(1:numpts)
             enddo
          enddo
          call mct_list_clean(temp_list)
          call mct_list_init(temp_list, seq_flds_x2i_fields)
          nflds = mct_list_nitem(temp_list)
          do iidx = 1, num_inst_ice
             do ii = 1, nflds
                call mct_list_get(mctOStr, ii, temp_list)
                call mbGetCellTagVals(mbixid, mct_string_toChar(mctOStr), tag_data, numpts, member=iidx)
                call mct_string_clean(mctOStr)
                x2i_ix_avg(iidx)%data(:,ii) = x2i_ix_avg(iidx)%data(:,ii) + tag_data(1:numpts)
             enddo
          enddo
          call mct_list_clean(temp_list)
       endif
       if (ocn_present .and. histavg_xao) then
          numpts = mbGetnCells(mbofxid)
          call mct_list_init(temp_list, seq_flds_xao_fields)
          nflds = mct_list_nitem(temp_list)
          do iidx = 1, num_inst_xao
             do ii = 1, nflds
                call mct_list_get(mctOStr, ii, temp_list)
                call mbGetCellTagVals(mbofxid, mct_string_toChar(mctOStr), tag_data, numpts, member=iidx)
                call mct_string_clean(mctOStr)
                xao_ox_avg(iidx)%data(:,ii) = xao_ox_avg(iidx)%data(:,ii) + tag_data(1:numpts)
             enddo
          enddo
          call mct_list_clean(temp_list)
       endif
       if (atm_present .and. histavg_xao) then
          numpts = mbGetnCells(mbaxid)
          call mct_list_init(temp_list, seq_flds_xao_fields)
          nflds = mct_list_nitem(temp_list)
          do iidx = 1, num_inst_xao
             do ii = 1, nflds
                call mct_list_get(mctOStr, ii, temp_list)
                call mbGetCellTagVals(mbaxid, mct_string_toChar(mctOStr), tag_data, numpts, member=iidx)
                call mct_string_clean(mctOStr)
                xao_ax_avg(iidx)%data(:,ii) = xao_ax_avg(iidx)%data(:,ii) + tag_data(1:numpts)
             enddo
          enddo
          call mct_list_clean(temp_list)
       endif
       deallocate(tag_data)

    else  ! accumulate one more slice, make average, write

       cnt = cnt + 1
       tbnds(2) = curr_time
       allocate(tag_data(max(mbGetnCells(mbaxid),mbGetnCells(mblxid), &
                             mbGetnCells(mbrxid),mbGetnCells(mboxid), &
                             mbGetnCells(mbixid),mbGetnCells(mbofxid))))
       if (atm_present .and. histavg_atm) then
          numpts = mbGetnCells(mbaxid)
          call mct_list_init(temp_list, seq_flds_a2x_fields)
          nflds = mct_list_nitem(temp_list)
          do iidx = 1, num_inst_atm
             do ii = 1, nflds
                call mct_list_get(mctOStr, ii, temp_list)
                call mbGetCellTagVals(mbaxid, mct_string_toChar(mctOStr), tag_data, numpts, member=iidx)
                call mct_string_clean(mctOStr)
                a2x_ax_avg(iidx)%data(:,ii) = (a2x_ax_avg(iidx)%data(:,ii) + tag_data(1:numpts)) / (cnt * 1.0_r8)
             enddo
          enddo
          call mct_list_clean(temp_list)
          call mct_list_init(temp_list, seq_flds_x2a_fields)
          nflds = mct_list_nitem(temp_list)
          do iidx = 1, num_inst_atm
             do ii = 1, nflds
                call mct_list_get(mctOStr, ii, temp_list)
                call mbGetCellTagVals(mbaxid, mct_string_toChar(mctOStr), tag_data, numpts, member=iidx)
                call mct_string_clean(mctOStr)
                x2a_ax_avg(iidx)%data(:,ii) = (x2a_ax_avg(iidx)%data(:,ii) + tag_data(1:numpts)) / (cnt * 1.0_r8)
             enddo
          enddo
          call mct_list_clean(temp_list)
       endif
       if (lnd_present .and. histavg_lnd) then
          numpts = mbGetnCells(mblxid)
          call mct_list_init(temp_list, seq_flds_l2x_fields)
          nflds = mct_list_nitem(temp_list)
          do iidx = 1, num_inst_lnd
             do ii = 1, nflds
                call mct_list_get(mctOStr, ii, temp_list)
                call mbGetCellTagVals(mblxid, mct_string_toChar(mctOStr), tag_data, numpts, member=iidx)
                call mct_string_clean(mctOStr)
                l2x_lx_avg(iidx)%data(:,ii) = (l2x_lx_avg(iidx)%data(:,ii) + tag_data(1:numpts)) / (cnt * 1.0_r8)
             enddo
          enddo
          call mct_list_clean(temp_list)
          ! See the comment in the accumulate branch: x2l comes from the land
          ! merge snapshot, not the live MOAB tag.
          do iidx = 1, num_inst_lnd
             if (lnd_prognostic) then
                p_x2l_lm => prep_lnd_get_x2l_lm()
                x2l_lx_avg(iidx)%data(:,:) = (x2l_lx_avg(iidx)%data(:,:) + &
                     p_x2l_lm(:, (iidx-1)*size(x2l_lx_avg(iidx)%data,2)+1:iidx*size(x2l_lx_avg(iidx)%data,2))) / (cnt * 1.0_r8)
             else
                x2l_lx_avg(iidx)%data(:,:) = x2l_lx_avg(iidx)%data(:,:) / (cnt * 1.0_r8)
             endif
          enddo
       endif
       if (rof_present .and. histavg_rof) then
          numpts = mbGetnCells(mbrxid)
          call mct_list_init(temp_list, seq_flds_r2x_fields)
          nflds = mct_list_nitem(temp_list)
          do iidx = 1, num_inst_rof
             do ii = 1, nflds
                call mct_list_get(mctOStr, ii, temp_list)
                call mbGetCellTagVals(mbrxid, mct_string_toChar(mctOStr), tag_data, numpts, member=iidx)
                call mct_string_clean(mctOStr)
                r2x_rx_avg(iidx)%data(:,ii) = (r2x_rx_avg(iidx)%data(:,ii) + tag_data(1:numpts)) / (cnt * 1.0_r8)
             enddo
          enddo
          call mct_list_clean(temp_list)
          call mct_list_init(temp_list, seq_flds_x2r_fields)
          nflds = mct_list_nitem(temp_list)
          do iidx = 1, num_inst_rof
             do ii = 1, nflds
                if (rof_coupled) then
                   ! rof has coupled: fold in this step's x2r sample, then average
                   call mct_list_get(mctOStr, ii, temp_list)
                   call mbGetCellTagVals(mbrxid, mct_string_toChar(mctOStr), tag_data, numpts, member=iidx)
                   call mct_string_clean(mctOStr)
                   x2r_rx_avg(iidx)%data(:,ii) = (x2r_rx_avg(iidx)%data(:,ii) + tag_data(1:numpts)) / (cnt * 1.0_r8)
                else
                   ! rof never coupled this window: buffer is a sum of zeros; just average
                   x2r_rx_avg(iidx)%data(:,ii) = x2r_rx_avg(iidx)%data(:,ii) / (cnt * 1.0_r8)
                endif
             enddo
          enddo
          call mct_list_clean(temp_list)
       endif
       if (ocn_present .and. histavg_ocn) then
          numpts = mbGetnCells(mboxid)
          call mct_list_init(temp_list, seq_flds_o2x_fields)
          nflds = mct_list_nitem(temp_list)
          do iidx = 1, num_inst_ocn
             do ii = 1, nflds
                call mct_list_get(mctOStr, ii, temp_list)
                call mbGetCellTagVals(mboxid, mct_string_toChar(mctOStr), tag_data, numpts, member=iidx)
                call mct_string_clean(mctOStr)
                o2x_ox_avg(iidx)%data(:,ii) = (o2x_ox_avg(iidx)%data(:,ii) + tag_data(1:numpts)) / (cnt * 1.0_r8)
             enddo
          enddo
          call mct_list_clean(temp_list)
          call mct_list_init(temp_list, seq_flds_x2o_fields)
          nflds = mct_list_nitem(temp_list)
          do iidx = 1, num_inst_ocn
             do ii = 1, nflds
                call mct_list_get(mctOStr, ii, temp_list)
                call mbGetCellTagVals(mboxid, mct_string_toChar(mctOStr), tag_data, numpts, member=iidx)
                call mct_string_clean(mctOStr)
                x2o_ox_avg(iidx)%data(:,ii) = (x2o_ox_avg(iidx)%data(:,ii) + tag_data(1:numpts)) / (cnt * 1.0_r8)
             enddo
          enddo
          call mct_list_clean(temp_list)
       endif
       if (ice_present .and. histavg_ice) then
          numpts = mbGetnCells(mbixid)
          call mct_list_init(temp_list, seq_flds_i2x_fields)
          nflds = mct_list_nitem(temp_list)
          do iidx = 1, num_inst_ice
             do ii = 1, nflds
                call mct_list_get(mctOStr, ii, temp_list)
                call mbGetCellTagVals(mbixid, mct_string_toChar(mctOStr), tag_data, numpts, member=iidx)
                call mct_string_clean(mctOStr)
                i2x_ix_avg(iidx)%data(:,ii) = (i2x_ix_avg(iidx)%data(:,ii) + tag_data(1:numpts)) / (cnt * 1.0_r8)
             enddo
          enddo
          call mct_list_clean(temp_list)
          call mct_list_init(temp_list, seq_flds_x2i_fields)
          nflds = mct_list_nitem(temp_list)
          do iidx = 1, num_inst_ice
             do ii = 1, nflds
                call mct_list_get(mctOStr, ii, temp_list)
                call mbGetCellTagVals(mbixid, mct_string_toChar(mctOStr), tag_data, numpts, member=iidx)
                call mct_string_clean(mctOStr)
                x2i_ix_avg(iidx)%data(:,ii) = (x2i_ix_avg(iidx)%data(:,ii) + tag_data(1:numpts)) / (cnt * 1.0_r8)
             enddo
          enddo
          call mct_list_clean(temp_list)
       endif
       if (ocn_present .and. histavg_xao) then
          numpts = mbGetnCells(mbofxid)
          call mct_list_init(temp_list, seq_flds_xao_fields)
          nflds = mct_list_nitem(temp_list)
          do iidx = 1, num_inst_xao
             do ii = 1, nflds
                call mct_list_get(mctOStr, ii, temp_list)
                call mbGetCellTagVals(mbofxid, mct_string_toChar(mctOStr), tag_data, numpts, member=iidx)
                call mct_string_clean(mctOStr)
                xao_ox_avg(iidx)%data(:,ii) = (xao_ox_avg(iidx)%data(:,ii) + tag_data(1:numpts)) / (cnt * 1.0_r8)
             enddo
          enddo
          call mct_list_clean(temp_list)
       endif
       if (atm_present .and. histavg_xao) then
          numpts = mbGetnCells(mbaxid)
          call mct_list_init(temp_list, seq_flds_xao_fields)
          nflds = mct_list_nitem(temp_list)
          do iidx = 1, num_inst_xao
             do ii = 1, nflds
                call mct_list_get(mctOStr, ii, temp_list)
                call mbGetCellTagVals(mbaxid, mct_string_toChar(mctOStr), tag_data, numpts, member=iidx)
                call mct_string_clean(mctOStr)
                xao_ax_avg(iidx)%data(:,ii) = (xao_ax_avg(iidx)%data(:,ii) + tag_data(1:numpts)) / (cnt * 1.0_r8)
             enddo
          enddo
          call mct_list_clean(temp_list)
       endif
       deallocate(tag_data)

       call seq_infodata_GetData( infodata,  case_name=case_name)
       call seq_timemgr_EClockGetData( EClock_d,  prev_ymd=prev_ymd,  prev_tod=prev_tod)
       call shr_cal_date2ymd(prev_ymd, yy, mm, dd)
       if (seq_timemgr_histavg_type == seq_timemgr_type_nyear) then
          call shr_cal_ymdtod2string(date_str, yy)
       else if (seq_timemgr_histavg_type == seq_timemgr_type_nmonth) then
          call shr_cal_ymdtod2string(date_str, yy, mm)
       else if (seq_timemgr_histavg_type == seq_timemgr_type_nday) then
          call shr_cal_ymdtod2string(date_str, yy, mm, dd)
       else
          ! Notice that this uses curr_ymd and curr_tod rather than prev_ymd and prev_tod
          call shr_cal_datetod2string(date_str, curr_ymd, curr_tod)
       end if
       write(hist_file, "(6a)") &
            trim(case_name),  '.cpl',cpl_inst_tag,'.ha.',  trim(date_str), '.nc'

       time_units = 'days since ' &
            // trim(seq_io_date2yyyymmdd(start_ymd)) // ' ' // seq_io_sec2hms(start_tod)

       if (iamin_CPLID) then

          if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)
          call seq_io_wopen(hist_file, clobber=.true., model_doi_url=model_doi_url)

          ! loop twice,  first time write header,  second time write data for perf

          do fk = 1, 2
             if (fk == 1) then
                whead = .true.
                wdata = .false.
             elseif (fk == 2) then
                whead = .false.
                wdata = .true.
                call seq_io_enddef(hist_file)
             else
                call shr_sys_abort('seq_hist_writeavg fk illegal')
             end if

             avg_time = 0.5_r8 * (tbnds(1) + tbnds(2))

             !---------- tcx nov 2011 tbnds of same values causes problems in ferret
             if (tbnds(1) == tbnds(2)) then
                call seq_io_write(hist_file, &
                     time_units=time_units, time_cal=calendar, time_val=avg_time, &
                     whead=whead, wdata=wdata, nt=1)
             else
                call seq_io_write(hist_file, &
                     time_units=time_units, time_cal=calendar, time_val=avg_time, &
                     whead=whead, wdata=wdata, nt=1, tbnds=tbnds)
             endif

             if (atm_present .and. histavg_atm) then
                call seq_io_write(hist_file, mbaxid, 'doma', &
                     trim(seq_flds_dom_fields), nx=atm_nx, ny=atm_ny, nt=1, &
                     whead=whead, wdata=wdata)
                call avg_blocks(x2a_ax_avg, matrix_data)
                p_matrix => matrix_data
                call seq_io_write(hist_file, mbaxid, 'x2aavg', &
                     trim(seq_flds_x2a_fields), nx=atm_nx, ny=atm_ny, nt=1, &
                     whead=whead, wdata=wdata, matrix=p_matrix)
                call avg_blocks(a2x_ax_avg, matrix_data)
                p_matrix => matrix_data
                call seq_io_write(hist_file, mbaxid, 'a2xavg', &
                     trim(seq_flds_a2x_fields), nx=atm_nx, ny=atm_ny, nt=1, &
                     whead=whead, wdata=wdata, matrix=p_matrix)
             endif
             if (lnd_present .and. histavg_lnd) then
                call seq_io_write(hist_file, mblxid, 'doml', &
                     trim(seq_flds_dom_fields), nx=lnd_nx, ny=lnd_ny, nt=1, &
                     whead=whead, wdata=wdata)
                call avg_blocks(l2x_lx_avg, matrix_data)
                p_matrix => matrix_data
                call seq_io_write(hist_file, mblxid, 'l2xavg', &
                     trim(seq_flds_l2x_fields), nx=lnd_nx, ny=lnd_ny, nt=1, &
                     whead=whead, wdata=wdata, matrix=p_matrix)
                call avg_blocks(x2l_lx_avg, matrix_data)
                p_matrix => matrix_data
                call seq_io_write(hist_file, mblxid, 'x2lavg', &
                     trim(seq_flds_x2l_fields), nx=lnd_nx, ny=lnd_ny, nt=1, &
                     whead=whead, wdata=wdata, matrix=p_matrix)
             endif
             if (rof_present .and. histavg_rof) then
                call seq_io_write(hist_file, mbrxid, 'domr', &
                     trim(seq_flds_dom_fields), nx=rof_nx, ny=rof_ny, nt=1, &
                     whead=whead, wdata=wdata)
                call avg_blocks(r2x_rx_avg, matrix_data)
                p_matrix => matrix_data
                call seq_io_write(hist_file, mbrxid, 'r2xavg', &
                     trim(seq_flds_r2x_fields), nx=rof_nx, ny=rof_ny, nt=1, &
                     whead=whead, wdata=wdata, matrix=p_matrix)
                call avg_blocks(x2r_rx_avg, matrix_data)
                p_matrix => matrix_data
                call seq_io_write(hist_file, mbrxid, 'x2ravg', &
                     trim(seq_flds_x2r_fields), nx=rof_nx, ny=rof_ny, nt=1, &
                     whead=whead, wdata=wdata, matrix=p_matrix)
             endif
             if (ocn_present .and. histavg_ocn) then
                call seq_io_write(hist_file, mboxid, 'domo', &
                     trim(seq_flds_dom_fields), nx=ocn_nx, ny=ocn_ny, nt=1, &
                     whead=whead, wdata=wdata)
                call avg_blocks(o2x_ox_avg, matrix_data)
                p_matrix => matrix_data
                call seq_io_write(hist_file, mboxid, 'o2xavg', &
                     trim(seq_flds_o2x_fields), nx=ocn_nx, ny=ocn_ny, nt=1, &
                     whead=whead, wdata=wdata, matrix=p_matrix)
                call avg_blocks(x2o_ox_avg, matrix_data)
                p_matrix => matrix_data
                call seq_io_write(hist_file, mboxid, 'x2oavg', &
                     trim(seq_flds_x2o_fields), nx=ocn_nx, ny=ocn_ny, nt=1, &
                     whead=whead, wdata=wdata, matrix=p_matrix)
             endif
             if (ice_present .and. histavg_ice) then
                call seq_io_write(hist_file, mbixid, 'domi', &
                     trim(seq_flds_dom_fields), nx=ice_nx, ny=ice_ny, nt=1, &
                     whead=whead, wdata=wdata)
                call avg_blocks(i2x_ix_avg, matrix_data)
                p_matrix => matrix_data
                call seq_io_write(hist_file, mbixid, 'i2xavg', &
                     trim(seq_flds_i2x_fields), nx=ice_nx, ny=ice_ny, nt=1, &
                     whead=whead, wdata=wdata, matrix=p_matrix)
                call avg_blocks(x2i_ix_avg, matrix_data)
                p_matrix => matrix_data
                call seq_io_write(hist_file, mbixid, 'x2iavg', &
                     trim(seq_flds_x2i_fields), nx=ice_nx, ny=ice_ny, nt=1, &
                     whead=whead, wdata=wdata, matrix=p_matrix)
             endif
             if (ocn_present .and. histavg_xao) then
                call avg_blocks(xao_ox_avg, matrix_data)
                p_matrix => matrix_data
                call seq_io_write(hist_file, mbofxid, 'xaooavg', &
                     trim(seq_flds_xao_fields), nx=ocn_nx, ny=ocn_ny, nt=1, &
                     whead=whead, wdata=wdata, matrix=p_matrix)
             endif
             if (atm_present .and. histavg_xao) then
                call avg_blocks(xao_ax_avg, matrix_data)
                p_matrix => matrix_data
                call seq_io_write(hist_file, mbaxid, 'xaoaavg', &
                     trim(seq_flds_xao_fields), nx=atm_nx, ny=atm_ny, nt=1, &
                     whead=whead, wdata=wdata, matrix=p_matrix)
             endif
          enddo

          call seq_io_close(hist_file)

          if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)

          if (atm_present .and. histavg_atm) then
             do iidx = 1, num_inst_atm
                a2x_ax_avg(iidx)%data = 0.0_r8
                x2a_ax_avg(iidx)%data = 0.0_r8
             enddo
          endif
          if (lnd_present .and. histavg_lnd) then
             do iidx = 1, num_inst_lnd
                l2x_lx_avg(iidx)%data = 0.0_r8
                x2l_lx_avg(iidx)%data = 0.0_r8
             enddo
          endif
          if (rof_present .and. histavg_rof) then
             do iidx = 1, num_inst_rof
                r2x_rx_avg(iidx)%data = 0.0_r8
                x2r_rx_avg(iidx)%data = 0.0_r8
             enddo
          endif
          if (ocn_present .and. histavg_ocn) then
             do iidx = 1, num_inst_ocn
                o2x_ox_avg(iidx)%data = 0.0_r8
                x2o_ox_avg(iidx)%data = 0.0_r8
             enddo
          endif
          if (ice_present .and. histavg_ice) then
             do iidx = 1, num_inst_ice
                i2x_ix_avg(iidx)%data = 0.0_r8
                x2i_ix_avg(iidx)%data = 0.0_r8
             enddo
          endif
          if (ocn_present .and. histavg_xao) then
             do iidx = 1, num_inst_xao
                xao_ox_avg(iidx)%data = 0.0_r8
             enddo
          endif
          if (atm_present .and. histavg_xao) then
             do iidx = 1, num_inst_xao
                xao_ax_avg(iidx)%data = 0.0_r8
             enddo
          endif
          cnt = 0
          tbnds(1) = curr_time

       endif  ! if CPL task
    endif ! end of average and write block

  end subroutine seq_hist_writeavg

  !===============================================================================

  subroutine seq_hist_writeaux(infodata, EClock_d, comp, flow, aname, dname, inst_suffix, &
       nx, ny, nt, write_now, flds, tbnds1_offset, yr_offset, av_to_write, matrix)

    implicit none

    !--- arguments ---
    type (seq_infodata_type) , intent(inout)        :: infodata
    type(ESMF_Clock)         , intent(in)           :: EClock_d    ! driver clock
    type(component_type)     , intent(in)           :: comp        ! component instance
    character(len=3)         , intent(in)           :: flow        ! 'x2c' or 'c2x'
    character(*)             , intent(in)           :: aname       ! avect name for hist file
    character(*)             , intent(in)           :: dname       ! domain name for hist file
    character(*)             , intent(in)           :: inst_suffix ! instance number part of file name
    integer(IN)              , intent(in)           :: nx          ! 2d global size nx
    integer(IN)              , intent(in)           :: ny          ! 2d global size ny
    integer(IN)              , intent(in)           :: nt          ! number of time samples per file
    logical                  , optional, intent(in) :: write_now   ! write a sample now, if not used, write every call
    character(*)             , optional, intent(in) :: flds        ! list of fields to write

    ! Offset for starting time bound, in fractional days. This should be negative. If
    ! tbnds1_offset is provided, then: When it's time to write the file, create the lower
    ! time bound as curr_time + tbnds1_offset.
    !
    ! If tbnds1_offset is not provided, then the lower bound is either (a) the time from
    ! the previous write, or (b) for the first write after restarting the model, the
    ! model's prev_time from the first call to seq_hist_writeaux for this file. To achieve
    ! accurate time bounds, it is important to provide this argument for (1) files for
    ! which we do not call this every time step, but rather only call this when it's time
    ! to write (which causes problems for (a)), and/or (2) files that are written
    ! infrequently, for which there might be a model restart in the middle of an interval
    ! (which causes problems for (b)).
    real(r8)                 , optional, intent(in) :: tbnds1_offset

    ! Offset to apply to current year when generating file name.
    ! For example, for a field written once a year, yr_offset=-1 will make it so the file
    ! with fields from year 1 has time stamp 0001-01-01 rather than 0002-01-01, which can
    ! simplify later reading by a data model.
    integer                  , optional, intent(in) :: yr_offset

    ! If av_to_write is provided, use it to get the list of tags to write.
    ! The data is written from MOAB tags unless 'matrix' is provided.
    ! Otherwise, get the tag list from 'comp', based on 'flow'.
    type(mct_avect), target  , optional, intent(in) :: av_to_write

    ! If matrix is provided (non-averaged writes only), write the data directly
    ! from this (numpts, nflds) array instead of reading the MOAB tags; the columns
    ! must follow the tag-list order. Used for the l2x1yrg aux file, whose data
    ! comes from the prep_glc accumulator rather than the instantaneous l2x tags.
    real(r8), dimension(:,:), pointer, optional :: matrix

    !--- local ---
    type(mct_avect), pointer :: av
    character(CL)            :: case_name  ! case name
    integer(IN)              :: curr_ymd   ! Current date YYYYMMDD
    integer(IN)              :: curr_tod   ! Current time-of-day (s)
    integer(IN)              :: start_ymd  ! Starting date YYYYMMDD
    integer(IN)              :: start_tod  ! Starting time-of-day (s)
    real(r8)                 :: curr_time  ! Time interval since reference time
    real(r8)                 :: prev_time  ! Time interval since reference time
    real(r8)                 :: avg_time   ! Average time for time average
    integer(IN)              :: yy, mm, dd ! year,  month,  day
    integer(IN)              :: n, fk, fk1 ! index
    character(CL)            :: time_units ! units of time variable
    character(CL)            :: calendar   ! calendar type
    integer(IN)              :: samples_per_file
    integer(IN)              :: numpts     ! local size from MOAB mesh
    integer(IN)              :: nflds      ! number of fields
    logical                  :: first_call
    integer                  :: lmem   ! ensemble member of this instance (1 without an ensemble)
    integer(IN)              :: found = -10
    logical                  :: useavg
    logical                  :: use_double ! if true, use double-precision
    logical                  :: lwrite_now
    logical                  :: whead, wdata  ! for writing restart/history cdf files
    real(r8)                 :: tbnds(2)
    character(len=16) :: date_str
    integer(IN)              :: mbxid      ! MOAB mesh ID for this component
    character(CXX)           :: tag_list   ! field list for MOAB IO
    type(mct_list)           :: temp_list  ! for parsing full tag_list
    type(mct_list)           :: flds_list  ! for parsing flds subset
    type(mct_string)         :: mctOStr    ! for extracting field names
    type(mct_string)         :: mctOStr2   ! for comparing field names
    integer(IN)              :: ii, jj     ! loop indices
    integer(IN)              :: nflds_out  ! number of fields in flds subset
    real(r8), dimension(:,:), allocatable, target :: matrix_data ! for writing via matrix param
    real(r8), dimension(:,:), pointer :: p_matrix
    real(r8), dimension(:), allocatable :: tag_data  ! temp buffer for reading one tag

    integer(IN), parameter   :: maxout = 20
    integer(IN)       , save :: ntout = 0
    character(CS)     , save :: tname(maxout) = 'x1y2z3'
    integer(IN)       , save :: ncnt(maxout)  = -10
    character(CL)     , save :: hist_file(maxout)       ! local path to history filename
    integer(IN)       , save :: nflds_saved(maxout) = 0 ! number of fields per entry
    type(avg_buf_type), save :: avavg(maxout)           ! accumulator buffers
    integer(IN)       , save :: avcnt(maxout) = 0       ! accumulator counter
    logical           , save :: fwrite(maxout) = .true. ! first write
    real(r8)          , save :: tbnds1(maxout)          ! first time_bnds
    real(r8)          , save :: tbnds2(maxout)          ! second time_bnds

    real(r8), parameter :: c0 = 0.0_r8 ! zero
    character(CL) :: model_doi_url
    !-------------------------------------------------------------------------------
    !
    !-------------------------------------------------------------------------------

    !----------------------------------------------------------------------------
    ! get required infodata
    !----------------------------------------------------------------------------
    iamin_CPLID  = seq_comm_iamin(CPLID)

    call seq_comm_getdata(GLOID, &
         mpicom=mpicom_GLOID, nthreads=nthreads_GLOID)
    call seq_comm_getdata(CPLID, &
         mpicom=mpicom_CPLID, nthreads=nthreads_CPLID)

    lwrite_now = .true.
    useavg = .false.
    if (present(write_now)) then
       useavg = .true.
       lwrite_now = write_now
    endif

    call seq_timemgr_EClockGetData( EClock_d, &
         curr_ymd=curr_ymd,                   &
         curr_tod=curr_tod,                   &
         start_ymd=start_ymd,                 &
         start_tod=start_tod,                 &
         curr_time=curr_time,                 &
         prev_time=prev_time,                 &
         calendar=calendar)

    ! this instance's member of the coupler tags (instance k = member k)
    lmem = 1
    if (nens > 1) lmem = seq_comm_inst(comp%compid)
    first_call = .true.
    do n = 1, ntout
       if (trim(tname(n)) == trim(aname)//trim(inst_suffix)) then
          first_call = .false.
          found = n
       endif
    enddo

    if (iamin_CPLID) then
       ! Determine MOAB mesh ID from component type
       select case(trim(comp%ntype))
         case('atm')
           mbxid = mbaxid
         case('lnd')
           mbxid = mblxid
         case('rof')
           mbxid = mbrxid
         case('ocn')
           mbxid = mboxid
         case('ice')
           mbxid = mbixid
         case default
           call shr_sys_abort('seq_hist_writeaux: unsupported component type: '//trim(comp%ntype))
       end select
       numpts = mbGetnCells(mbxid)

       ! Get tag_list: use av_to_write if provided, otherwise component aVect
       if (present(av_to_write)) then
          av => av_to_write
       else
          if (flow == 'c2x') then
             av => component_get_c2x_cx(comp)
          else if (flow == 'x2c') then
             av => component_get_x2c_cx(comp)
          end if
       end if
       tag_list = mct_aVect_exportRList2c(av)
       call mct_list_init(temp_list, trim(tag_list))
       nflds = mct_list_nitem(temp_list)
    end if

    if (first_call) then
       ntout = ntout + 1
       if (ntout > maxout) then
          write(logunit, *) 'write_history_writeaux maxout exceeded', ntout, maxout
          call shr_sys_abort()
       endif
       tname(ntout) = trim(aname)//trim(inst_suffix)   ! one slot per instance
       ncnt(ntout) = -10
       if (iamin_CPLID .and. useavg) then
          nflds_saved(ntout) = nflds
          allocate(avavg(ntout)%data(numpts, nflds))
          avavg(ntout)%data(:,:) = 0.0_r8
          avcnt(ntout) = 0
       endif
       tbnds1(ntout) = prev_time
       found = ntout
    endif

    if (iamin_CPLID) then !>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

       samples_per_file = nt

       ! Accumulate from MOAB tags into plain real array
       if (useavg) then
          nflds = nflds_saved(found)
          allocate(tag_data(numpts))
          if (lwrite_now) then
             avcnt(found) = avcnt(found) + 1
             do ii = 1, nflds
                call mct_list_get(mctOStr, ii, temp_list)
                call mbGetCellTagVals(mbxid, mct_string_toChar(mctOStr), tag_data, numpts, member=lmem)
                call mct_string_clean(mctOStr)
                call mct_string_clean(mctOStr)
                avavg(found)%data(:,ii) = (avavg(found)%data(:,ii) + tag_data(:)) / (avcnt(found) * 1.0_r8)
             enddo
          else
             avcnt(found) = avcnt(found) + 1
             do ii = 1, nflds
                call mct_list_get(mctOStr, ii, temp_list)
                call mbGetCellTagVals(mbxid, mct_string_toChar(mctOStr), tag_data, numpts, member=lmem)
                call mct_string_clean(mctOStr)
                call mct_string_clean(mctOStr)
                avavg(found)%data(:,ii) = avavg(found)%data(:,ii) + tag_data(:)
             enddo
          endif
          deallocate(tag_data)
       endif

       if (lwrite_now) then

          call seq_infodata_getData(infodata, &
               drv_threading=drv_threading, &
               histaux_double_precision = use_double)

          ncnt(found) = ncnt(found) + 1
          if (ncnt(found) < 1 .or. ncnt(found) > samples_per_file) ncnt(found) = 1

          time_units = 'days since ' &
               // trim(seq_io_date2yyyymmdd(start_ymd)) // ' ' // seq_io_sec2hms(start_tod)
          tbnds2(found) = curr_time

          if (ncnt(found) == 1) then
             fk1 = 1
             fwrite(found) = .true.
             call seq_infodata_GetData( infodata,  case_name=case_name)
             call shr_cal_date2ymd(curr_ymd, yy, mm, dd)

             if (present(yr_offset)) then
                yy = yy + yr_offset
             end if
             call shr_cal_ymdtod2string(date_str, yy, mm, dd, curr_tod)
             write(hist_file(found), "(8a)") &
                  trim(case_name),'.cpl',trim(inst_suffix),'.h',trim(aname),'.',trim(date_str), '.nc'
          else
             fk1 = 2
          endif

          if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)
          if (fk1 == 1) then
             call seq_io_wopen(hist_file(found), clobber=.true., file_ind=found, model_doi_url=model_doi_url, set_fill=.true.)
          endif

          ! loop twice,  first time write header,  second time write data for perf

          tbnds(2) = tbnds2(found)
          if (present(tbnds1_offset)) then
             if (tbnds1_offset >= 0) then
                call shr_sys_abort('seq_hist_writeaux: Expect negative tbnds1_offset for '// &
                     trim(aname))
             end if
             tbnds(1) = tbnds(2) + tbnds1_offset
          else
             tbnds(1) = tbnds1(found)
          end if

          do fk = fk1, 2
             if (fk == 1) then
                whead = .true.
                wdata = .false.
             elseif (fk == 2) then
                whead = .false.
                wdata = .true.
             else
                call shr_sys_abort('seq_hist_writeaux fk illegal')
             end if

             avg_time = 0.5_r8 * (tbnds(1) + tbnds(2))
             !------- tcx nov 2011 tbnds of same values causes problems in ferret
             if (tbnds(1) >= tbnds(2)) then
                call seq_io_write(hist_file(found), &
                     time_units=time_units, time_cal=calendar, time_val=avg_time, &
                     nt=ncnt(found), whead=whead, wdata=wdata, file_ind=found)
             else
                call seq_io_write(hist_file(found), &
                     time_units=time_units, time_cal=calendar, time_val=avg_time, &
                     nt=ncnt(found), whead=whead, wdata=wdata, tbnds=tbnds, file_ind=found)
             endif

             ! Write domain on first write of each file
             if (fwrite(found)) then
                call seq_io_write(hist_file(found), mbxid, trim(dname), &
                     trim(seq_flds_dom_fields), whead=whead, wdata=wdata, &
                     nx=nx, ny=ny, file_ind=found)
             endif

             ! Write field data
             if (useavg) then
                if (present(flds)) then
                   ! Averaged with field subset: extract matching columns from accumulator
                   call mct_list_init(flds_list, trim(flds))
                   nflds_out = mct_list_nitem(flds_list)
                   allocate(matrix_data(numpts, nflds_out))
                   do ii = 1, nflds_out
                      call mct_list_get(mctOStr, ii, flds_list)
                      ! Find matching column index in full tag_list
                      do jj = 1, nflds_saved(found)
                         call mct_list_get(mctOStr2, jj, temp_list)
                         if (trim(mct_string_toChar(mctOStr)) == &
                             trim(mct_string_toChar(mctOStr2))) then
                            matrix_data(:,ii) = avavg(found)%data(:,jj)
                            call mct_string_clean(mctOStr2)
                            exit
                         endif
                         call mct_string_clean(mctOStr2)
                      enddo
                      call mct_string_clean(mctOStr)
                   enddo
                   p_matrix => matrix_data
                   call seq_io_write(hist_file(found), mbxid, trim(aname), &
                        trim(flds), whead=whead, wdata=wdata, &
                        nx=nx, ny=ny, nt=ncnt(found), &
                        matrix=p_matrix, file_ind=found, &
                        use_float=(.not. use_double), member=lmem)
                   deallocate(matrix_data)
                   call mct_list_clean(flds_list)
                else
                   ! Averaged, all fields
                   allocate(matrix_data(numpts, nflds_saved(found)))
                   matrix_data = avavg(found)%data
                   p_matrix => matrix_data
                   call seq_io_write(hist_file(found), mbxid, trim(aname), &
                        trim(tag_list), whead=whead, wdata=wdata, &
                        nx=nx, ny=ny, nt=ncnt(found), &
                        matrix=p_matrix, file_ind=found, &
                        use_float=(.not. use_double), member=lmem)
                   deallocate(matrix_data)
                end if
             else if (present(flds)) then
                ! Non-averaged with field subset: write from MOAB tags
                call seq_io_write(hist_file(found), mbxid, trim(aname), &
                     trim(flds), whead=whead, wdata=wdata, &
                     nx=nx, ny=ny, nt=ncnt(found), &
                     file_ind=found, &
                     use_float=(.not. use_double), member=lmem)
             else if (present(matrix)) then
                ! Non-averaged, all fields, data supplied by the caller
                call seq_io_write(hist_file(found), mbxid, trim(aname), &
                     trim(tag_list), whead=whead, wdata=wdata, &
                     nx=nx, ny=ny, nt=ncnt(found), &
                     matrix=matrix, file_ind=found, &
                     use_float=(.not. use_double), member=lmem)
             else
                ! Non-averaged, all fields: write from MOAB tags
                call seq_io_write(hist_file(found), mbxid, trim(aname), &
                     trim(tag_list), whead=whead, wdata=wdata, &
                     nx=nx, ny=ny, nt=ncnt(found), &
                     file_ind=found, &
                     use_float=(.not. use_double), member=lmem)
             endif

             if (fk == 1) then
                call seq_io_enddef(hist_file(found), file_ind=found)
             end if

             if (fk == 2) then
                fwrite(found) = .false.
                if (useavg) then
                   avavg(found)%data(:,:) = 0.0_r8
                   avcnt(found) = 0
                endif
                tbnds1(found) = curr_time
             endif

          enddo ! fk=1,2

          if (ncnt(found) == nt) then
             call seq_io_close(hist_file(found), file_ind=found)
          end if
          if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)

       endif   ! lwrite_now

       call mct_list_clean(temp_list)

    endif   ! iamin_CPLID <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

  end subroutine seq_hist_writeaux

  !===============================================================================

  subroutine seq_hist_spewav(infodata, aname, inst_suffix, gsmap, av, nx, ny, nt, write_now, flds)

    implicit none

    type(seq_infodata_type) , intent(in)    :: infodata
    character(*)    , intent(in)           :: aname       ! avect name for hist file
    character(*)    , intent(in)           :: inst_suffix ! instance number part of file name
    type(mct_gsmap) , intent(in)           :: gsmap       ! gsmap
    type(mct_aVect) , intent(in)           :: av          ! avect
    integer(IN)     , intent(in)           :: nx          ! 2d global size nx
    integer(IN)     , intent(in)           :: ny          ! 2d global size ny
    integer(IN)     , intent(in)           :: nt          ! number of time samples per file
    logical         , intent(in), optional :: write_now   ! write a sample now,  if not used,  write every call
    character(*)    , intent(in), optional :: flds        ! list of fields to write

    !--- local ---
    character(CL)           :: case_name         ! case name
    integer(IN)             :: n,fk,fk1          ! index
    integer(IN)             :: samples_per_file
    integer(IN)             :: lsize             ! local size of an aVect
    logical                 :: first_call
    integer(IN)             :: found = -10
    logical                 :: useavg
    logical                 :: lwrite_now
    logical                 :: whead,wdata  ! for writing restart/history cdf files
    real(r8)                :: tbnds(2)

    integer(IN),parameter   :: maxout = 20
    integer(IN)       ,save :: ntout = 0
    character(CS)     ,save :: tname(maxout) = 'x1y2z3'
    integer(IN)       ,save :: ncnt(maxout)  = -10
    integer(IN)       ,save :: nfiles(maxout) = 0
    character(CL)     ,save :: hist_file(maxout)       ! local path to history filename
    type(mct_aVect)   ,save :: avavg(maxout)           ! av accumulator if needed
    integer(IN)       ,save :: avcnt(maxout) = 0       ! accumulator counter
    logical           ,save :: fwrite(maxout) = .true. ! first write

    type(mct_aVect)         :: avflds                  ! non-avg av for a subset of fields

    real(r8),parameter :: c0 = 0.0_r8 ! zero
    character(CL) :: model_doi_url
    !-------------------------------------------------------------------------------
    !
    !-------------------------------------------------------------------------------

    !----------------------------------------------------------------------------
    ! get required infodata
    !----------------------------------------------------------------------------
    iamin_CPLID  = seq_comm_iamin(CPLID)

    call seq_comm_getdata(GLOID, mpicom=mpicom_GLOID, nthreads=nthreads_GLOID)
    call seq_comm_getdata(CPLID, mpicom=mpicom_CPLID, nthreads=nthreads_CPLID)

    call seq_infodata_getData(infodata, &
         drv_threading=drv_threading, &
         model_doi_url=model_doi_url)

    lwrite_now = .true.
    useavg = .false.
    if (present(write_now)) then
       useavg = .true.
       lwrite_now = write_now
    endif

    first_call = .true.
    do n = 1, ntout
       if (trim(tname(n)) == trim(aname)) then
          first_call = .false.
          found = n
       endif
    enddo

    if (first_call) then
       ntout = ntout + 1
       if (ntout > maxout) then
          write(logunit, *) 'write_history_spewAV maxout exceeded', ntout, maxout
          call shr_sys_abort()
       endif
       tname(ntout) = trim(aname)
       ncnt(ntout) = -10
       nfiles(ntout) = 0
       if (iamin_CPLID .and. useavg) then
          lsize = mct_aVect_lsize(av)
          call mct_aVect_init(avavg(ntout), av, lsize)
          call mct_aVect_zero(avavg(ntout))
          avcnt(ntout) = 0
       endif
       found = ntout
    endif

    !  if (.not. iamin_CPLID) return
    if (iamin_CPLID) then !>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

       samples_per_file = nt

       if (useavg) then
          if (lwrite_now) then
             avcnt(found) = avcnt(found) + 1
             avavg(found)%rAttr = (avavg(found)%rAttr + av%rAttr) / (avcnt(found) * 1.0_r8)
          else
             avcnt(found) = avcnt(found) + 1
             avavg(found)%rAttr = avavg(found)%rAttr + av%rAttr
          endif
       endif

       if (lwrite_now) then

          ncnt(found) = ncnt(found) + 1
          if (ncnt(found) < 1 .or. ncnt(found) > samples_per_file) then
             ncnt(found) = 1
             nfiles(found) = nfiles(found) + 1
          endif

          if (ncnt(found) == 1) then
             fk1 = 1
             call seq_infodata_GetData( infodata,  case_name=case_name)
             write(hist_file(found), "(a, i4.4, a)") &
                  trim(case_name)//'.cpl'//trim(inst_suffix)//'.h'//trim(aname)//'.', nfiles(found), '.nc'
          else
             fk1 = 2
          endif

          if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)
          if (fk1 == 1) then
             call seq_io_wopen(hist_file(found), clobber=.true. , model_doi_url=model_doi_url)
          else
             call seq_io_wopen(hist_file(found), clobber=.false., model_doi_url=model_doi_url)
          endif

          ! loop twice,  first time write header,  second time write data for perf

          do fk = fk1, 2
             if (fk == 1) then
                whead = .true.
                wdata = .false.
             elseif (fk == 2) then
                whead = .false.
                wdata = .true.
             else
                call shr_sys_abort('seq_hist_spewav fk illegal')
             end if

             if (present(flds)) then
                if (fk == fk1) then
                   lsize = mct_aVect_lsize(av)
                   call mct_aVect_init(avflds,  rList=flds,  lsize=lsize)
                   call mct_aVect_zero(avflds)
                end if
             end if

             tbnds = real(ncnt(found), r8)
             !------- tcx nov 2011 tbnds of same values causes problems in ferret
             if (tbnds(1) >= tbnds(2)) then
                call seq_io_write(hist_file(found), &
                     time_units='nstep', time_cal='nstep', time_val=real(ncnt(found), r8), &
                     nt=ncnt(found), whead=whead, wdata=wdata)
             else
                call seq_io_write(hist_file(found), &
                     time_units='nstep', time_cal='nstep', time_val=real(ncnt(found), r8), &
                     nt=ncnt(found), whead=whead, wdata=wdata, tbnds=tbnds)
             endif

             if (useavg) then
                if (present(flds)) then
                   call mct_aVect_copy(aVin=avavg(found),  aVout=avflds)
               !   call seq_io_write(hist_file(found),  gsmap,  avflds,  trim(aname),  &
               !        nx=nx,  ny=ny,  nt=ncnt(found),  whead=whead,  wdata=wdata,  &
               !        pre=trim(aname), tavg=.true., use_float=.true.)
                else
               !   call seq_io_write(hist_file(found),  gsmap,  avavg(found),  trim(aname),  &
               !        nx=nx,  ny=ny,  nt=ncnt(found),  whead=whead,  wdata=wdata,  &
               !        pre=trim(aname), tavg=.true.,  use_float=.true.)
                end if
             else if (present(flds)) then
                call mct_aVect_copy(aVin=av,  aVout=avflds)
               !call seq_io_write(hist_file(found),  gsmap,  avflds,  trim(aname),  &
               !     nx=nx, ny=ny, nt=ncnt(found), whead=whead, wdata=wdata, pre=trim(aname), &
               !     use_float=.true.)
             else
               !call seq_io_write(hist_file(found),  gsmap,  av,  trim(aname),  &
               !     nx=nx, ny=ny, nt=ncnt(found), whead=whead, wdata=wdata, pre=trim(aname), &
               !     use_float=.true.)
             endif

             if (present(flds)) then
                if (fk == 2) then
                   call mct_aVect_clean(avflds)
                end if
             end if

             if (fk == 1) call seq_io_enddef(hist_file(found))
             if (fk == 2) then
                fwrite(found) = .false.
                if (useavg) then
                   call mct_aVect_zero(avavg(found))
                   avcnt(found) = 0
                endif
             endif
          enddo

          call seq_io_close(hist_file(found))
          if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)

       endif   ! lwrite_now

    endif   ! iamin_CPLID <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

  end subroutine seq_hist_spewav

  !===============================================================================

  !===============================================================================
  ! Instance averages of seq_hist_writeavg as one matrix: instance k in columns
  ! (k-1)*nflds+1:k*nflds, so seq_io_write writes a <dname>_ni dimension when there are
  ! several instances (as driver-mct). One instance: a copy, as before.
  subroutine avg_blocks(avg, matrix_data)
    type(avg_buf_type), intent(in)         :: avg(:)
    real(r8), allocatable, intent(inout)   :: matrix_data(:,:)
    integer :: k, nf
    if (size(avg) == 1) then
       matrix_data = avg(1)%data
       return
    endif
    nf = size(avg(1)%data, 2)
    if (allocated(matrix_data)) deallocate(matrix_data)
    allocate(matrix_data(size(avg(1)%data, 1), nf*size(avg)))
    do k = 1, size(avg)
       matrix_data(:, (k-1)*nf+1:k*nf) = avg(k)%data
    enddo
  end subroutine avg_blocks

end module seq_hist_mod
