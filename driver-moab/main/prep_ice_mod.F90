module prep_ice_mod

  use shr_kind_mod    , only: r8 => SHR_KIND_R8
  use shr_moab_mod, only: mbDefineDoubleTags  ! dense double tags, nens components for data fields
  use shr_moab_mod, only: mbSetTagsM  ! one ensemble member of coupler tags (0 = every member)
  use shr_kind_mod    , only: cs => SHR_KIND_CS
  use shr_kind_mod    , only: cl => SHR_KIND_CL
  use shr_sys_mod     , only: shr_sys_abort, shr_sys_flush
  use shr_moab_mod    , only: mbGetnCells, mbGetEntityType
  use shr_moab_mod, only: mbInstLoop  ! ensemble: one mapping pass covers all members
  use seq_comm_mct    , only: num_inst_atm, num_inst_ocn, num_inst_glc
  use seq_comm_mct    , only: num_inst_ice, num_inst_frc, num_inst_rof
  use seq_comm_mct    , only: num_inst_wav
  use seq_comm_mct    , only: CPLID, ICEID, logunit
  use seq_comm_mct    , only: seq_comm_getData=>seq_comm_setptrs
  use seq_comm_mct    , only: mboxid   ! iMOAB id for MPAS-O migrated mesh to coupler PEs
  use seq_comm_mct    , only: mbrxid   ! iMOAB id of moab ROF read on couple PEs
  use seq_comm_mct    , only: mbixid   ! iMOAB for SEA-ICE migrated to coupler PEs
  use seq_comm_mct    , only: mbgxid   ! iMOAB id for the glc mesh on coupler pes
  use seq_comm_mct    , only: mbintxri ! iMOAB id for intx mesh between ROF and ICE
  use seq_comm_mct    , only: num_moab_exports

  use seq_comm_mct    , only: seq_comm_getinfo => seq_comm_setptrs

  use seq_infodata_mod, only: seq_infodata_type, seq_infodata_getdata
  use seq_map_type_mod
  use seq_map_mod
  use seq_flds_mod
  use t_drv_timers_mod
  use mct_mod
  use perf_mod
  use component_type_mod, only: component_get_x2c_cx, component_get_c2x_cx
  use component_type_mod, only: ice, atm, ocn, glc, rof, wav
  use iso_c_binding

  implicit none
  save
  private

  !--------------------------------------------------------------------------
  ! Public interfaces
  !--------------------------------------------------------------------------

  public :: prep_ice_init
  public :: prep_ice_mrg_moab

  public :: prep_ice_calc_a2x_ix
  public :: prep_ice_calc_o2x_ix
  public :: prep_ice_calc_r2x_ix
  public :: prep_ice_calc_g2x_ix
  public :: prep_ice_shelf_calc_g2x_ix
  public :: prep_ice_calc_w2x_ix

  public :: prep_ice_get_a2x_ix
  public :: prep_ice_get_o2x_ix
  public :: prep_ice_get_g2x_ix
  public :: prep_ice_get_r2x_ix
  public :: prep_ice_get_w2x_ix

  public :: prep_ice_get_mapper_SFo2i
  public :: prep_ice_get_mapper_Rg2i
  public :: prep_ice_get_mapper_Sg2i
  public :: prep_ice_get_mapper_Fg2i
  public :: prep_ice_get_mapper_Sw2i

  !--------------------------------------------------------------------------
  ! Private interfaces
  !--------------------------------------------------------------------------

  !--------------------------------------------------------------------------
  ! Private data
  !--------------------------------------------------------------------------

  ! mappers
  type(seq_map), pointer :: mapper_SFo2i
  type(seq_map), pointer :: mapper_Rg2i
  type(seq_map), pointer :: mapper_Sg2i
  type(seq_map), pointer :: mapper_Fg2i
  integer :: mbintxgi = -1               ! iMOAB app holding the glc->ice read maps
  logical :: glc_c2_ice_saved = .false.  ! glc runoff to sea ice (merge)
  type(seq_map), pointer :: mapper_Rr2i
  type(seq_map), pointer :: mapper_Sw2i

  ! attribute vectors
  type(mct_aVect), pointer :: a2x_ix(:) ! Atm export, ice grid, cpl pes - allocated in driver
  type(mct_aVect), pointer :: o2x_ix(:) ! Ocn export, ice grid, cpl pes - allocated in driver
  type(mct_aVect), pointer :: g2x_ix(:) ! Glc export, ice grid, cpl pes - allocated in driver
  type(mct_aVect), pointer :: r2x_ix(:) ! Rof export, ice grid, cpl pes - allocated in driver
  type(mct_aVect), pointer :: w2x_ix(:) ! Wav export, ice grid, cpl pes - allocated in driver

! MOAB arrays
  real (kind=r8) , allocatable, private :: x2i_im (:,:)
  real (kind=r8) , allocatable, private :: a2x_im (:,:)
  real (kind=r8) , allocatable, private :: r2x_im (:,:)
  ! seq_comm_getData variables
  integer :: mpicom_CPLID                         ! MPI cpl communicator

  logical :: no_match ! used to force a new mapper
  logical :: compute_maps_online_r2i
  character*32             :: wgtIdSr2i

  !================================================================================================

contains

  !================================================================================================

  subroutine prep_ice_init(infodata, ocn_c2_ice, glc_c2_ice, glcshelf_c2_ice, rof_c2_ice, &
                           wav_c2_ice)

    use iMOAB, only: iMOAB_RegisterApplication, &
      iMOAB_WriteMesh, iMOAB_DefineTagStorage, iMOAB_ComputeCommGraph, iMOAB_SetDoubleTagStorage
    use shr_string_mod, only: shr_string_listGetNum
    !---------------------------------------------------------------
    ! Description
    ! Initialize module attribute vectors and all other non-mapping
    ! module variables
    !
    ! Arguments
    type (seq_infodata_type) , intent(in)    :: infodata
    logical,                   intent(in)    :: ocn_c2_ice ! .true.  => ocn to ice coupling on
    logical,                   intent(in)    :: glc_c2_ice ! .true.  => glc to ice coupling on
    logical,                   intent(in)    :: glcshelf_c2_ice ! .true.  => glc ice shelf to ice coupling on
    logical,                   intent(in)    :: rof_c2_ice ! .true.  => rof to ice coupling on
    logical,                   intent(in)    :: wav_c2_ice ! .true. => wav to ice coupling on
    !
    ! Local Variables
    integer                          :: lsize_i
    integer                          :: eai, eoi, egi, eri, ewi
    logical                          :: iamroot_CPLID ! .true. => CPLID masterproc
    logical                          :: samegrid_ig   ! samegrid glc and ice
    logical                          :: samegrid_ro   ! samegrid rof and ice/ocn
    logical                          :: samegrid_iw   ! samegrid ice and wav
    logical                          :: ice_present   ! .true. => ice is present
    logical                          :: esmf_map_flag ! .true. => use esmf for mapping
    character(CL)                    :: ice_gnam      ! ice grid
    character(CL)                    :: ocn_gnam      ! ocn grid
    character(CL)                    :: glc_gnam      ! glc grid
    character(CL)                    :: rof_gnam      ! rof grid
    character(CL)                    :: wav_gnam      ! wav grid
    type(mct_avect), pointer         :: i2x_ix
    character(*), parameter          :: subname = '(prep_ice_init)'
    logical                          :: no_match      ! to force a new map between ocean and ice, always
    character(*), parameter          :: F00 = "('"//subname//" : ', 4A )"
!MOAB stuff
    ! MOAB stuff
    integer                  :: ierr, idintx, rank
    character*32             :: appname, outfile, wopts, lnum
    integer                  :: orderS, orderT, volumetric, noConserve, validate, fInverseDistanceMap
    integer                  :: fNoBubble, monotonicity
! will do comm graph over coupler PES, in 2-hop strategy
    integer                  :: mpigrp_CPLID ! coupler pes group, used for comm graph phys <-> atm-ocn

    integer                  :: type1, type2 ! type for computing graph; should be the same type for ocean, 3 (FV)
    integer                  :: arearead
    integer                  :: tagtype, numco, tagindex
    character(CXX)           :: tagName
    integer                  :: mlsize, ent_type, arrsize   ! zeroing the g2x tags on the ice mesh
    real(r8), allocatable    :: tmparray(:)

    !---------------------------------------------------------------

    call seq_infodata_getData(infodata, &
         esmf_map_flag=esmf_map_flag  , &
         ice_present=ice_present      , &
         ice_gnam=ice_gnam            , &
         ocn_gnam=ocn_gnam            , &
         rof_gnam=rof_gnam            , &
         wav_gnam=wav_gnam            , &
         glc_gnam=glc_gnam)

    ! C_NULL_CHAR is added at each iMOAB C API call site; keep variable clean for diagnostics.
    wgtIdSr2i = 'scalar_r2i'
    compute_maps_online_r2i = .false. ! force read from disk
    no_match = .true. ! force to create a new mapper object

    allocate(mapper_SFo2i)
    allocate(mapper_Rg2i)
    allocate(mapper_Sg2i)
    allocate(mapper_Fg2i)
    allocate(mapper_Rr2i)
    allocate(mapper_Sw2i)

    if (ice_present) then

       call seq_comm_getData(CPLID, &
            mpicom=mpicom_CPLID, iamroot=iamroot_CPLID)

       i2x_ix => component_get_c2x_cx(ice(1))
       lsize_i = mct_aVect_lsize(i2x_ix)

       allocate(a2x_ix(num_inst_atm))
       do eai = 1,num_inst_atm
          call mct_aVect_init(a2x_ix(eai), rList=seq_flds_a2x_fields, lsize=lsize_i)
          call mct_aVect_zero(a2x_ix(eai))
       end do
       allocate(o2x_ix(num_inst_ocn))
       do eoi = 1,num_inst_ocn
          call mct_aVect_init(o2x_ix(eoi), rList=seq_flds_o2x_fields, lsize=lsize_i)
          call mct_aVect_zero(o2x_ix(eoi))
       enddo
       allocate(g2x_ix(num_inst_glc))
       do egi = 1,num_inst_glc
          call mct_aVect_init(g2x_ix(egi), rList=seq_flds_g2x_fields, lsize=lsize_i)
          call mct_aVect_zero(g2x_ix(egi))
       enddo
       allocate(r2x_ix(num_inst_rof))
       do eri = 1,num_inst_rof
          call mct_aVect_init(r2x_ix(eri), rList=seq_flds_r2x_fields, lsize=lsize_i)
          call mct_aVect_zero(r2x_ix(eri))
       end do
       allocate(w2x_ix(num_inst_wav))
       do ewi = 1,num_inst_wav
          call mct_aVect_init(w2x_ix(ewi), rList=seq_flds_w2x_fields, lsize=lsize_i)
          call mct_aVect_zero(w2x_ix(ewi))
       end do

       samegrid_ig = .true.
       samegrid_ro = .true.
       samegrid_iw = .true.
       if (trim(ice_gnam) /= trim(glc_gnam)) samegrid_ig = .false.
       if (trim(rof_gnam) /= trim(ocn_gnam)) samegrid_ro = .false.
       if (trim(ice_gnam) /= trim(wav_gnam)) samegrid_iw = .false.

       if (ocn_c2_ice) then
          if (iamroot_CPLID) then
             write(logunit,*) ' '
             write(logunit,F00) 'Initializing mapper_SFo2i'
          end if
          call seq_map_mapinit(mapper_SFo2i, mpicom_CPLID)
          mapper_SFo2i%rearrange_only = .true.
          mapper_SFo2i%strategy = "rearrange"

          if ( (mbixid .ge. 0) .and. (mboxid .ge. 0)) then
            if (iamroot_CPLID) then
               write(logunit,*) ' '
               write(logunit,F00) 'Initializing MOAB mapper_SFo2i'
            end if
            ! MOAB will do just a rearrange, based on the comm graph that is computed here
            call seq_comm_getinfo(CPLID ,mpigrp=mpigrp_CPLID)   !  second group, the coupler group CPLID is global variable

            type1 = 3
            type2 = 3 ! FV-FV graph
            ! iMOAB compute comm graph ICE-OCN, based on the same global ID
            ! This will be a simple migration from ICE mesh directly to OCN, using the comm graph computed here
            ierr = iMOAB_ComputeCommGraph( mboxid, mbixid, mpicom_CPLID, mpigrp_CPLID, mpigrp_CPLID, &
               type1, type2, ocn(1)%cplcompid, ice(1)%cplcompid)
            if (ierr .ne. 0) then
                  write(logunit,*) subname,' error in computing graph ocn - ice x '
                  call shr_sys_abort(subname//' ERROR  in computing graph ocn -ice x ')
            endif

            ! define tags according to the seq_flds_i2x_fields
            tagtype = 1  ! dense, double
            numco = 1 !  one value per cell / entity
            tagname = trim(seq_flds_o2x_fields)//C_NULL_CHAR
            ierr = mbDefineDoubleTags(mbixid, tagname)
            if ( ierr == 1 ) then
               call shr_sys_abort( subname//' ERROR: cannot define tags for ice proj to ocn' )
            end if
            if ( mapper_SFo2i%src_mbid .gt. -1 ) then
                if (iamroot_CPLID) then
                     write(logunit,F00) 'overwriting '//trim(mapper_SFo2i%mbname) &
                             //' mapper_SFo2i'
                endif
            endif

            mapper_SFo2i%src_mbid = mboxid
            mapper_SFo2i%tgt_mbid = mbixid
            ! no intersection, so will have to transform data without it
            mapper_SFo2i%src_context = ocn(1)%cplcompid
            mapper_SFo2i%intx_context = ice(1)%cplcompid
            mapper_SFo2i%mbname = 'mapper_SFo2i'
         endif
       endif

       ! glc -> ice maps (runoff and ice-shelf fields): moab context, every glc->ice map
       ! file in one map application (GLC_ICE_COU), one coverage migration / comm graph
       glc_c2_ice_saved = glc_c2_ice
       if (glc_c2_ice .or. glcshelf_c2_ice) then
          call seq_map_mapinit(mapper_Rg2i, mpicom_CPLID)
          call seq_map_mapinit(mapper_Sg2i, mpicom_CPLID)
          call seq_map_mapinit(mapper_Fg2i, mpicom_CPLID)
          if ((mbgxid >= 0) .and. (mbixid >= 0)) then
             if (iamroot_CPLID) then
                write(logunit,*) ' '
                write(logunit,F00) 'Initializing MOAB glc->ice maps (GLC_ICE_COU)'
             end if
             call moab_map_app_register('GLC_ICE_COU', glc(1)%cplcompid, ice(1)%cplcompid, mbintxgi)
             if (glc_c2_ice) then
                call moab_map_read_pair(mapper_Rg2i, mbgxid, mbixid, mbintxgi, &
                     glc(1)%cplcompid, ice(1)%cplcompid, 'glc2ice_rmapname:', 'glc2ice_rmaptype:', &
                     'runoff_g2i', 'mapper_Rg2i', samegrid_ig, esmf_map_flag)
             endif
             if (glcshelf_c2_ice) then
                call moab_map_read_pair(mapper_Sg2i, mbgxid, mbixid, mbintxgi, &
                     glc(1)%cplcompid, ice(1)%cplcompid, 'glc2ice_smapname:', 'glc2ice_smaptype:', &
                     'scalar_g2i', 'mapper_Sg2i', samegrid_ig, esmf_map_flag)
                call moab_map_read_pair(mapper_Fg2i, mbgxid, mbixid, mbintxgi, &
                     glc(1)%cplcompid, ice(1)%cplcompid, 'glc2ice_fmapname:', 'glc2ice_fmaptype:', &
                     'flux_g2i', 'mapper_Fg2i', samegrid_ig, esmf_map_flag)
             endif
             call moab_map_app_finalize(mbgxid, mbintxgi, glc(1)%cplcompid, ice(1)%cplcompid, 'GLC_ICE_COU')
             ! the glc fields mapped to the ice coupler mesh; zeroed, since iMOAB's default
             ! double value is not zero and the merge reads Figg_rofi
             ! (nens components per data field, as every other coupler tag)
             tagName = trim(seq_flds_g2x_fields)//C_NULL_CHAR
             ierr = mbDefineDoubleTags(mbixid, tagName)
             if (ierr .ne. 0) call shr_sys_abort(subname//' ERROR defining g2x tags on the ice coupler mesh')
             mlsize = mbGetnCells(mbixid)
             ent_type = mbGetEntityType(mbixid)
             arrsize = shr_string_listGetNum(trim(seq_flds_g2x_fields))*mlsize
             allocate(tmparray(arrsize))
             tmparray = 0._r8
             ierr = mbSetTagsM(mbixid, tagName, arrsize, ent_type, tmparray, 0)   ! every member
             if (ierr .ne. 0) call shr_sys_abort(subname//' ERROR zeroing g2x tags on the ice coupler mesh')
             deallocate(tmparray)
          endif
       endif

       if (rof_c2_ice) then
          if (iamroot_CPLID) then
             write(logunit,*) ' '
             write(logunit,F00) 'Initializing mapper_Rr2i'
          end if
          call seq_map_mapinit(mapper_Rr2i, mpicom_CPLID)
          if (samegrid_ro) then
             mapper_Rr2i%rearrange_only = .true.
             mapper_Rr2i%strategy = "rearrange"
          endif
          if ((mbrxid .ge. 0) .and.  (mbixid .ge. 0)) then
            ! now take care of the mapper
            if (iamroot_CPLID) then
               write(logunit,*) ' '
               write(logunit,F00) 'Initializing MOAB mapper_Rr2i'
            end if

            appname = "ROF_ICE_COU"
            ! idintx is a unique number of MOAB app that takes care of intx between lnd and rof mesh
            idintx = 100*rof(1)%cplcompid + ice(1)%cplcompid ! something different, to differentiate it
            ierr = iMOAB_RegisterApplication(trim(appname)//C_NULL_CHAR, mpicom_CPLID, idintx, mbintxri)
            if (ierr .ne. 0) then
              write(logunit,*) subname,' error in registering ROF-ICE intersection'
              call shr_sys_abort(subname//' ERROR in registering ROF-ICE intersection')
            endif

            mapper_Rr2i%src_mbid = mbrxid
            mapper_Rr2i%tgt_mbid = mbixid
            mapper_Rr2i%intx_mbid = mbintxri
            ! If loading map from disk, then load the scalar map as well
            if (.not. compute_maps_online_r2i) then
               type1 = 3 ! this is type of grid
               arearead = 0
               call moab_map_init_rcfile( mapper_Rr2i, type1, &
                     'seq_maps.rc', 'rof2ice_rmapname:', 'rof2ice_rmaptype:', samegrid_ro, &
                     arearead, wgtIdSr2i, 'mapper_Rr2i MOAB initialization', esmf_map_flag )
            end if
            mapper_Rr2i%src_context = rof(1)%cplcompid
            mapper_Rr2i%intx_context = idintx
            mapper_Rr2i%weight_identifier = wgtIdSr2i
            mapper_Rr2i%mbname = 'mapper_Rr2i'
          end if ! if ((mbrxid .ge. 0) .and.  (mbixid .ge. 0)) then
       endif
       call shr_sys_flush(logunit)

       if (wav_c2_ice) then
          if (iamroot_CPLID) then
             write(logunit,*) ' '
             write(logunit,F00) 'Initializing mapper_Sw2i'
          end if
          call seq_map_init_rcfile(mapper_Sw2i, wav(1), ice(1), &
               'seq_maps.rc','wav2ice_smapname:','wav2ice_smaptype:',samegrid_iw, &
               'mapper_Sw2i initialization', esmf_map_flag)
       endif
       call shr_sys_flush(logunit)

    end if

  end subroutine prep_ice_init

  !================================================================================================

  subroutine prep_ice_mrg_moab(infodata, rof_c2_ice, timer_mrg)
    use shr_moab_mod, only : mbGetTagsM, mbSetTagsM   ! one ensemble member of coupler tags
    use seq_comm_mct, only : nens
    use iMOAB , only : iMOAB_GetDoubleTagStorage, &
    iMOAB_SetDoubleTagStorage, iMOAB_WriteMesh

    !-----------------------------------------------------------------------
    !
    ! Arguments
    type(seq_infodata_type) , intent(in)    :: infodata
    logical,                   intent(in)    :: rof_c2_ice ! .true.  => rof to ice coupling on
    character(len=*)        , intent(in)    :: timer_mrg
    !
    ! Local variables
    real(r8)        :: flux_epbalfact
    integer       :: i,i1,o1, arrsize
    integer,save  :: niflds,naflds,nrflds
    integer       :: lsize
    integer, save :: index_a2x_Faxa_rainc
    integer, save :: index_a2x_Faxa_rainl
    integer, save :: index_a2x_Faxa_snowc
    integer, save :: index_a2x_Faxa_snowl
    integer, save :: index_g2x_Figg_rofi
    integer, save :: index_r2x_Firr_rofi
    integer, save :: index_x2i_Faxa_rain
    integer, save :: index_x2i_Faxa_snow
    integer, save :: index_x2i_Fixx_rofi
    !wiso fields:
    integer, save :: index_a2x_Faxa_rainc_16O
    integer, save :: index_a2x_Faxa_rainl_16O
    integer, save :: index_a2x_Faxa_snowc_16O
    integer, save :: index_a2x_Faxa_snowl_16O
    integer, save :: index_x2i_Faxa_rain_16O
    integer, save :: index_x2i_Faxa_snow_16O
    integer, save :: index_a2x_Faxa_rainc_18O
    integer, save :: index_a2x_Faxa_rainl_18O
    integer, save :: index_a2x_Faxa_snowc_18O
    integer, save :: index_a2x_Faxa_snowl_18O
    integer, save :: index_x2i_Faxa_rain_18O
    integer, save :: index_x2i_Faxa_snow_18O
    integer, save :: index_a2x_Faxa_rainc_HDO
    integer, save :: index_a2x_Faxa_rainl_HDO
    integer, save :: index_a2x_Faxa_snowc_HDO
    integer, save :: index_a2x_Faxa_snowl_HDO
    integer, save :: index_x2i_Faxa_rain_HDO
    integer, save :: index_x2i_Faxa_snow_HDO
    logical, save :: first_time = .true.
    logical       :: iamroot

    character(CXX) ::tagname, mct_field
    character(CL),allocatable :: mrgstr(:)   ! temporary string

    character(CL) :: field   ! string converted to char

    type(mct_avect) , pointer, save   :: a2x_i
    type(mct_avect) , pointer, save   :: x2i_i
    type(mct_avect) , pointer, save   :: r2x_i
    type(mct_avect) , pointer, save   :: o2x_i
    type(mct_avect) , pointer, save   :: g2x_i
    type(mct_aVect_sharedindices),save :: o2x_SharedIndices
    type(mct_aVect_sharedindices),save :: a2x_SharedIndices
    type(mct_aVect_sharedindices),save :: g2x_SharedIndices

    integer ent_type, ierr,n
#ifdef MOABDEBUG
    character*32             :: outfile, wopts, lnum
#endif


    character(*), parameter   :: subname = '(prep_ice_mrg_moab) '
    real(r8), allocatable, save :: g2i_im(:)   ! glc ice runoff (Figg_rofi) on the ice mesh
    integer :: lmem   ! ensemble member
    !-----------------------------------------------------------------------
    call t_drvstartf (trim(timer_mrg),barrier=mpicom_CPLID)
    call seq_infodata_GetData(infodata, &
         flux_epbalfact=flux_epbalfact)

    call seq_comm_getdata(CPLID, iamroot=iamroot)

    ! SCM data ice is represented by vertices, while regular sea-ice meshes
    ! store fields on elements. Use the shared helpers for both cases.
    lsize = mbGetnCells(mbixid)

    if (first_time) then
      a2x_i => a2x_ix(1)
      r2x_i => r2x_ix(1)
      o2x_i => o2x_ix(1)
      g2x_i => g2x_ix(1)
      x2i_i => component_get_x2c_cx(ice(1))

      niflds = mct_aVect_nRattr(x2i_i)
      naflds = mct_aVect_nRattr(a2x_i)
      nrflds = mct_aVect_nRattr(r2x_i)


       allocate(x2i_im(lsize,niflds))
       allocate(a2x_im(lsize,naflds))
       allocate(r2x_im(lsize,nrflds))
       r2x_im = 0._r8 ! should we zero out all of them ?

       allocate(mrgstr(niflds))
       index_a2x_Faxa_snowc = mct_aVect_indexRA(a2x_i,'Faxa_snowc')
       index_a2x_Faxa_snowl = mct_aVect_indexRA(a2x_i,'Faxa_snowl')
       index_a2x_Faxa_rainc = mct_aVect_indexRA(a2x_i,'Faxa_rainc')
       index_a2x_Faxa_rainl = mct_aVect_indexRA(a2x_i,'Faxa_rainl')
       index_g2x_Figg_rofi  = mct_aVect_indexRA(g2x_i,'Figg_rofi')
       index_r2x_Firr_rofi  = mct_aVect_indexRA(r2x_i,'Firr_rofi')
       index_x2i_Faxa_rain  = mct_aVect_indexRA(x2i_i,'Faxa_rain' )
       index_x2i_Faxa_snow  = mct_aVect_indexRA(x2i_i,'Faxa_snow' )
       index_x2i_Fixx_rofi  = mct_aVect_indexRA(x2i_i,'Fixx_rofi')

       ! Water isotope fields
       index_a2x_Faxa_snowc_16O = mct_aVect_indexRA(a2x_i,'Faxa_snowc_16O', perrWith='quiet')
       index_a2x_Faxa_snowl_16O = mct_aVect_indexRA(a2x_i,'Faxa_snowl_16O', perrWith='quiet')
       index_a2x_Faxa_rainc_16O = mct_aVect_indexRA(a2x_i,'Faxa_rainc_16O', perrWith='quiet')
       index_a2x_Faxa_rainl_16O = mct_aVect_indexRA(a2x_i,'Faxa_rainl_16O', perrWith='quiet')
       index_x2i_Faxa_rain_16O  = mct_aVect_indexRA(x2i_i,'Faxa_rain_16O',  perrWith='quiet' )
       index_x2i_Faxa_snow_16O  = mct_aVect_indexRA(x2i_i,'Faxa_snow_16O',  perrWith='quiet' )

       index_a2x_Faxa_snowc_18O = mct_aVect_indexRA(a2x_i,'Faxa_snowc_18O', perrWith='quiet')
       index_a2x_Faxa_snowl_18O = mct_aVect_indexRA(a2x_i,'Faxa_snowl_18O', perrWith='quiet')
       index_a2x_Faxa_rainc_18O = mct_aVect_indexRA(a2x_i,'Faxa_rainc_18O', perrWith='quiet')
       index_a2x_Faxa_rainl_18O = mct_aVect_indexRA(a2x_i,'Faxa_rainl_18O', perrWith='quiet')
       index_x2i_Faxa_rain_18O  = mct_aVect_indexRA(x2i_i,'Faxa_rain_18O',  perrWith='quiet' )
       index_x2i_Faxa_snow_18O  = mct_aVect_indexRA(x2i_i,'Faxa_snow_18O',  perrWith='quiet' )

       index_a2x_Faxa_snowc_HDO = mct_aVect_indexRA(a2x_i,'Faxa_snowc_HDO', perrWith='quiet')
       index_a2x_Faxa_snowl_HDO = mct_aVect_indexRA(a2x_i,'Faxa_snowl_HDO', perrWith='quiet')
       index_a2x_Faxa_rainc_HDO = mct_aVect_indexRA(a2x_i,'Faxa_rainc_HDO', perrWith='quiet')
       index_a2x_Faxa_rainl_HDO = mct_aVect_indexRA(a2x_i,'Faxa_rainl_HDO', perrWith='quiet')
       index_x2i_Faxa_rain_HDO  = mct_aVect_indexRA(x2i_i,'Faxa_rain_HDO',  perrWith='quiet' )
       index_x2i_Faxa_snow_HDO  = mct_aVect_indexRA(x2i_i,'Faxa_snow_HDO',  perrWith='quiet' )

       do i = 1,niflds
          field = mct_aVect_getRList2c(i, x2i_i)
          mrgstr(i) = subname//'x2i%'//trim(field)//' ='
       enddo

       call mct_aVect_setSharedIndices(o2x_i, x2i_i, o2x_SharedIndices)
       call mct_aVect_setSharedIndices(a2x_i, x2i_i, a2x_SharedIndices)
       call mct_aVect_setSharedIndices(g2x_i, x2i_i, g2x_SharedIndices)

       !--- document copy operations ---
       do i=1,o2x_SharedIndices%shared_real%num_indices
          i1=o2x_SharedIndices%shared_real%aVindices1(i)
          o1=o2x_SharedIndices%shared_real%aVindices2(i)
          field = mct_aVect_getRList2c(i1, o2x_i)
          mrgstr(o1) = trim(mrgstr(o1))//' = o2x%'//trim(field)
#ifdef MOABDEBUG
          write(lnum, "(I3, A18, I3)" )i1, ' in o2x_ix, x2i_ix ', o1
          mrgstr(o1) = trim(mrgstr(o1))//trim(lnum)
#endif
       enddo
       do i=1,a2x_SharedIndices%shared_real%num_indices
          i1=a2x_SharedIndices%shared_real%aVindices1(i)
          o1=a2x_SharedIndices%shared_real%aVindices2(i)
          field = mct_aVect_getRList2c(i1, a2x_i)
          mrgstr(o1) = trim(mrgstr(o1))//' = a2x%'//trim(field)
#ifdef MOABDEBUG
          write(lnum, "(I3, A18, I3)" )i1, ' in a2x_ix, x2i_ix', o1
          mrgstr(o1) = trim(mrgstr(o1))//trim(lnum)
#endif
       enddo
       do i=1,g2x_SharedIndices%shared_real%num_indices
          i1=g2x_SharedIndices%shared_real%aVindices1(i)
          o1=g2x_SharedIndices%shared_real%aVindices2(i)
          field = mct_aVect_getRList2c(i1, g2x_i)
          mrgstr(o1) = trim(mrgstr(o1))//' = g2x%'//trim(field)
#ifdef MOABDEBUG
          write(lnum, "(I3, A18, I3)" )i1, ' in g2x_ix, x2i_ix ', o1
          mrgstr(o1) = trim(mrgstr(o1))//trim(lnum)
#endif
       enddo

       !--- document manual merges ---
       mrgstr(index_x2i_Faxa_rain) = trim(mrgstr(index_x2i_Faxa_rain))//' = '// &
            '(a2x%Faxa_rainc + a2x%Faxa_rainl)*flux_epbalfact'
       mrgstr(index_x2i_Faxa_snow) = trim(mrgstr(index_x2i_Faxa_snow))//' = '// &
            '(a2x%Faxa_snowc + a2x%Faxa_snowl)*flux_epbalfact'
       mrgstr(index_x2i_Fixx_rofi) = trim(mrgstr(index_x2i_Fixx_rofi))//' = '// &
            '(g2x%Figg_rofi + r2x%Firr_rofi)*flux_epbalfact'

       !--- water isotope document manual merges ---
       if ( index_x2i_Faxa_rain_16O /= 0 ) then
          mrgstr(index_x2i_Faxa_rain_16O) = trim(mrgstr(index_x2i_Faxa_rain_16O))//' = '// &
               '(a2x%Faxa_rainc_16O + a2x%Faxa_rainl_16O)*flux_epbalfact'
          mrgstr(index_x2i_Faxa_snow_16O) = trim(mrgstr(index_x2i_Faxa_snow_16O))//' = '// &
               '(a2x%Faxa_snowc_16O + a2x%Faxa_snowl_16O)*flux_epbalfact'
       end if
       if ( index_x2i_Faxa_rain_18O /= 0 ) then
          mrgstr(index_x2i_Faxa_rain_18O) = trim(mrgstr(index_x2i_Faxa_rain_18O))//' = '// &
               '(a2x%Faxa_rainc_18O + a2x%Faxa_rainl_18O)*flux_epbalfact'
          mrgstr(index_x2i_Faxa_snow_18O) = trim(mrgstr(index_x2i_Faxa_snow_18O))//' = '// &
               '(a2x%Faxa_snowc_18O + a2x%Faxa_snowl_18O)*flux_epbalfact'
       end if
       if ( index_x2i_Faxa_rain_HDO /= 0 ) then
          mrgstr(index_x2i_Faxa_rain_HDO) = trim(mrgstr(index_x2i_Faxa_rain_HDO))//' = '// &
               '(a2x%Faxa_rainc_HDO + a2x%Faxa_rainl_HDO)*flux_epbalfact'
          mrgstr(index_x2i_Faxa_snow_HDO) = trim(mrgstr(index_x2i_Faxa_snow_HDO))//' = '// &
               '(a2x%Faxa_snowc_HDO + a2x%Faxa_snowl_HDO)*flux_epbalfact'
       end if

    endif

    !call mct_aVect_copy(aVin=o2x_i, aVout=x2i_i, vector=mct_usevector, sharedIndices=o2x_SharedIndices)
    !call mct_aVect_copy(aVin=a2x_i, aVout=x2i_i, vector=mct_usevector, sharedIndices=a2x_SharedIndices)
    !call mct_aVect_copy(aVin=g2x_i, aVout=x2i_i, vector=mct_usevector, sharedIndices=g2x_SharedIndices)

    ! Ensemble: member k of the merged fields from member k of every source (members are
    ! filled by mod pairing, as driver-mct pairs instances). nens = 1: one pass, plain calls.
    do lmem = 1, max(nens, 1)
    ! get data that needs custom merges
    ent_type = mbGetEntityType(mbixid)

   ! git the x2i_im field which has been mostly filled out by mapping calls.
    tagname = trim(seq_flds_x2i_fields)//C_NULL_CHAR
    arrsize = niflds * lsize
    ierr = mbGetTagsM( mbixid, tagname, arrsize , ent_type, x2i_im, lmem)
    if (ierr .ne. 0) then
      call shr_sys_abort(subname//' error in getting x2i_im array ')
    endif

! get the a2x data that was mapped to i
    tagname = trim(seq_flds_a2x_fields)//C_NULL_CHAR
    arrsize = naflds * lsize !        allocate (a2x_om (lsize, naflds))
    ierr = mbGetTagsM( mbixid, tagname, arrsize , ent_type, a2x_im, lmem)
    if (ierr .ne. 0) then
      write(logunit, *) 'MOAB error ', ierr
      call shr_sys_abort(subname//' error in getting a2x_im array ')
    endif

! get the r2x data that was mapped to i
    tagname = trim(seq_flds_r2x_fields)//C_NULL_CHAR
    arrsize = nrflds * lsize !        allocate (a2x_om (lsize, naflds))
    ierr = mbGetTagsM( mbixid, tagname, arrsize , ent_type, r2x_im, lmem)
    if (ierr .ne. 0) then
      call shr_sys_abort(subname//' error in getting r2x_im array ')
    endif

! get the glc ice runoff mapped to i (mapper_Rg2i)
    if (glc_c2_ice_saved) then
      if (.not. allocated(g2i_im)) allocate(g2i_im(lsize))
      tagname = 'Figg_rofi'//C_NULL_CHAR
      ierr = mbGetTagsM ( mbixid, tagname, lsize, ent_type, g2i_im, lmem)   ! this member's glc ice runoff
      if (ierr .ne. 0) then
        call shr_sys_abort(subname//' error in getting glc runoff on the ice mesh ')
      endif
    endif

    ! Merge total snow and precip for ice input
    ! Scale total precip and runoff by flux_epbalfact


    do n = 1,lsize
       x2i_im(n,index_x2i_Faxa_rain) = a2x_im(n,index_a2x_Faxa_rainc) + a2x_im(n,index_a2x_Faxa_rainl)
       x2i_im(n,index_x2i_Faxa_snow) = a2x_im(n,index_a2x_Faxa_snowc) + a2x_im(n,index_a2x_Faxa_snowl)

! no glacier yet
!       x2i_im(n,index_x2i_Fixx_rofi) = g2x_im(n,index_g2x_Figg_rofi) + &
!            r2x_im(n,index_r2x_Firr_rofi)
        ! ice runoff: glc + rof (same order of operations as driver-mct)
        if (rof_c2_ice .and. glc_c2_ice_saved) then
            x2i_im(n,index_x2i_Fixx_rofi) = g2i_im(n) + r2x_im(n,index_r2x_Firr_rofi)
        else if (glc_c2_ice_saved) then
            x2i_im(n,index_x2i_Fixx_rofi) = g2i_im(n)
        else if(rof_c2_ice) then
            x2i_im(n,index_x2i_Fixx_rofi) = r2x_im(n,index_r2x_Firr_rofi)
        else
            x2i_im(n,index_x2i_Fixx_rofi) = 0._r8
        endif

       x2i_im(n,index_x2i_Faxa_rain) = x2i_im(n,index_x2i_Faxa_rain) * flux_epbalfact
       x2i_im(n,index_x2i_Faxa_snow) = x2i_im(n,index_x2i_Faxa_snow) * flux_epbalfact
       x2i_im(n,index_x2i_Fixx_rofi) = x2i_im(n,index_x2i_Fixx_rofi) * flux_epbalfact

       ! For water isotopes
       if ( index_x2i_Faxa_rain_16O /= 0 ) then
          x2i_im(n,index_x2i_Faxa_rain_16O) = a2x_im(n,index_a2x_Faxa_rainc_16O) + &
               a2x_im(n,index_a2x_Faxa_rainl_16O)
          x2i_im(n,index_x2i_Faxa_snow_16O) = a2x_im(n,index_a2x_Faxa_snowc_16O) + &
               a2x_im(n,index_a2x_Faxa_snowl_16O)

          x2i_im(n,index_x2i_Faxa_rain_16O) = x2i_im(n,index_x2i_Faxa_rain_16O) * flux_epbalfact
          x2i_im(n,index_x2i_Faxa_snow_16O) = x2i_im(n,index_x2i_Faxa_snow_16O) * flux_epbalfact
       end if
       if ( index_x2i_Faxa_rain_18O /= 0 ) then
          x2i_im(n,index_x2i_Faxa_rain_18O) = a2x_im(n,index_a2x_Faxa_rainc_18O) + &
               a2x_im(n,index_a2x_Faxa_rainl_18O)
          x2i_im(n,index_x2i_Faxa_snow_18O) = a2x_im(n,index_a2x_Faxa_snowc_18O) + &
               a2x_im(n,index_a2x_Faxa_snowl_18O)

          x2i_im(n,index_x2i_Faxa_rain_18O) = x2i_im(n,index_x2i_Faxa_rain_18O) * flux_epbalfact
          x2i_im(n,index_x2i_Faxa_snow_18O) = x2i_im(n,index_x2i_Faxa_snow_18O) * flux_epbalfact
       end if
       if ( index_x2i_Faxa_rain_HDO /= 0 ) then
          x2i_im(n,index_x2i_Faxa_rain_HDO) = a2x_im(n,index_a2x_Faxa_rainc_HDO) + &
               a2x_im(n,index_a2x_Faxa_rainl_HDO)
          x2i_im(n,index_x2i_Faxa_snow_HDO) = a2x_im(n,index_a2x_Faxa_snowc_HDO) + &
               a2x_im(n,index_a2x_Faxa_snowl_HDO)

          x2i_im(n,index_x2i_Faxa_rain_HDO) = x2i_im(n,index_x2i_Faxa_rain_HDO) * flux_epbalfact
          x2i_im(n,index_x2i_Faxa_snow_HDO) = x2i_im(n,index_x2i_Faxa_snow_HDO) * flux_epbalfact
       end if

    end do
    tagname = trim(seq_flds_x2i_fields)//C_NULL_CHAR
    arrsize = niflds * lsize
    ierr = mbSetTagsM( mbixid, tagname, arrsize , ent_type, x2i_im, lmem)
    if (ierr .ne. 0) then
      call shr_sys_abort(subname//' error in setting x2i_im array ')
    endif
    enddo  ! ensemble members

    if (first_time) then
       if (iamroot) then
          write(logunit,'(A)') subname//' Summary MOAB:'
          do i = 1,niflds
             write(logunit,'(A)') trim(mrgstr(i))
          enddo
       endif
       deallocate(mrgstr)
    endif



    first_time = .false.
#ifdef MOABDEBUG
    if (mbixid .ge. 0 ) then !  we are on coupler pes, for sure
       write(lnum,"(I0.2)")num_moab_exports
       outfile = 'IceCplAftMm'//trim(lnum)//'.h5m'//C_NULL_CHAR
       wopts   = ';PARALLEL=WRITE_PART'//C_NULL_CHAR !
       ierr = iMOAB_WriteMesh(mbixid, trim(outfile), trim(wopts))
    endif
#endif

    call t_drvstopf (trim(timer_mrg))

  end subroutine prep_ice_mrg_moab

  subroutine prep_ice_calc_a2x_ix(a2x_ox, timer)
    use iMOAB , only : iMOAB_WriteMesh
    !---------------------------------------------------------------
    ! Description
    ! Create a2x_ix (note that a2x_ix is a local module variable)
    !
    ! Arguments
    type(mct_aVect) , intent(in) :: a2x_ox(:)
    character(len=*), intent(in) :: timer
    !
    ! Local Variables
    integer :: eai
    character(*), parameter :: subname = '(prep_ice_calc_a2x_ix)'
    !---------------------------------------------------------------

    call t_drvstartf (trim(timer),barrier=mpicom_CPLID)
    do eai = 1,mbInstLoop(num_inst_atm)  ! MOAB maps every member at once
       call seq_map_map(mapper_SFo2i, a2x_ox(eai), a2x_ix(eai), norm=.true.)
    enddo
    call t_drvstopf  (trim(timer))

  end subroutine prep_ice_calc_a2x_ix

  !================================================================================================

  subroutine prep_ice_calc_o2x_ix(timer)
    !---------------------------------------------------------------
    ! Description
    ! Create o2x_ix (note that o2x_ix is a local module variable)
    !
    ! Arguments
    character(len=*), intent(in) :: timer
    !
    ! Local Variables
    integer :: eoi
    type(mct_aVect) , pointer :: o2x_ox
    character(*), parameter :: subname = '(prep_ice_calc_o2x_ix)'

    !---------------------------------------------------------------

    call t_drvstartf (trim(timer),barrier=mpicom_CPLID)
    do eoi = 1,mbInstLoop(num_inst_ocn)  ! MOAB maps every member at once
       o2x_ox => component_get_c2x_cx(ocn(eoi))
       call seq_map_map(mapper_SFo2i, o2x_ox, o2x_ix(eoi), norm=.true.)
    enddo
    call t_drvstopf  (trim(timer))

  end subroutine prep_ice_calc_o2x_ix

  !================================================================================================

  subroutine prep_ice_calc_r2x_ix(timer)
    !---------------------------------------------------------------
    ! Description
    ! Create r2x_ix (note that r2x_ix is a local module variable)
    !
    ! Arguments
    character(len=*), intent(in) :: timer
    !
    ! Local Variables
    integer :: eri
    type(mct_aVect), pointer :: r2x_rx
    character(*), parameter :: subname = '(prep_ice_calc_r2x_ix)'
    !---------------------------------------------------------------

    call t_drvstartf (trim(timer),barrier=mpicom_CPLID)
    do eri = 1,mbInstLoop(num_inst_rof)  ! MOAB maps every member at once
       r2x_rx => component_get_c2x_cx(rof(eri))

       call seq_map_map(mapper_Rr2i, r2x_rx, r2x_ix(eri), &
            fldlist='Firr_rofi', norm=.false.)
    enddo
    call t_drvstopf  (trim(timer))

  end subroutine prep_ice_calc_r2x_ix

  !================================================================================================

  subroutine prep_ice_calc_g2x_ix(timer)
    !---------------------------------------------------------------
    ! Description
    ! Create g2x_ix (note that g2x_ix is a local module variable)
    !
    ! Arguments
    character(len=*), intent(in) :: timer
    !
    ! Local Variables
    integer :: egi
    type(mct_aVect), pointer :: g2x_gx
    character(*), parameter :: subname = '(prep_ice_calc_g2x_ix)'
    !---------------------------------------------------------------

    call t_drvstartf (trim(timer),barrier=mpicom_CPLID)
    do egi = 1,mbInstLoop(num_inst_glc)  ! MOAB maps every member at once
       g2x_gx => component_get_c2x_cx(glc(egi))
       ! map the glc ice runoff itself (driver-mct names the x2i field 'Fixx_rofi' here,
       ! which is in neither attribute vector, so its g2x_ix Figg_rofi stays zero)
       call seq_map_map(mapper_Rg2i, g2x_gx, g2x_ix(egi), &
                        fldlist='Figg_rofi', norm=.true.)
    enddo
    call t_drvstopf  (trim(timer))

  end subroutine prep_ice_calc_g2x_ix

  !================================================================================================

  subroutine prep_ice_shelf_calc_g2x_ix(timer)
    !---------------------------------------------------------------
    ! Description
    ! Create g2x_ix (note that g2x_ix is a local module variable)
    !
    ! Arguments
    character(len=*), intent(in) :: timer
    !
    ! Local Variables
    integer :: egi
    type(mct_aVect), pointer :: g2x_gx
    character(*), parameter :: subname = '(prep_ice_calc_g2x_ix)'
    !---------------------------------------------------------------

    call t_drvstartf (trim(timer),barrier=mpicom_CPLID)
    do egi = 1,mbInstLoop(num_inst_glc)  ! MOAB maps every member at once (was num_inst_rof)
       g2x_gx => component_get_c2x_cx(glc(egi))
       call seq_map_map(mapper_Sg2i, g2x_gx, g2x_ix(egi), &
                        fldlist='Sg_icemask_coupled_fluxes', norm=.true.)
    enddo
    call t_drvstopf  (trim(timer))

  end subroutine prep_ice_shelf_calc_g2x_ix

  !================================================================================================

  subroutine prep_ice_calc_w2x_ix(timer)
    !---------------------------------------------------------------
    ! Description
    ! Create w2x_ix (note that w2x_ix is a local module variable)
    !
    ! Arguments
    character(len=*), intent(in) :: timer
    !
    ! Local Variables
    integer :: ewi
    type(mct_aVect), pointer :: w2x_wx
    character(*), parameter :: subname = '(prep_ice_calc_w2x_ix)'
    !---------------------------------------------------------------

    call t_drvstartf (trim(timer),barrier=mpicom_CPLID)
    do ewi = 1,mbInstLoop(num_inst_wav)  ! MOAB maps every member at once
       w2x_wx => component_get_c2x_cx(wav(ewi))
       call seq_map_map(mapper_Sw2i, w2x_wx, w2x_ix(ewi), fldlist=seq_flds_w2x_states, norm=.true.)
    enddo
    call t_drvstopf  (trim(timer))

  end subroutine prep_ice_calc_w2x_ix

  !================================================================================================

  function prep_ice_get_a2x_ix()
    type(mct_aVect), pointer :: prep_ice_get_a2x_ix(:)
    prep_ice_get_a2x_ix => a2x_ix(:)
  end function prep_ice_get_a2x_ix

  function prep_ice_get_o2x_ix()
    type(mct_aVect), pointer :: prep_ice_get_o2x_ix(:)
    prep_ice_get_o2x_ix => o2x_ix(:)
  end function prep_ice_get_o2x_ix

  function prep_ice_get_g2x_ix()
    type(mct_aVect), pointer :: prep_ice_get_g2x_ix(:)
    prep_ice_get_g2x_ix => g2x_ix(:)
  end function prep_ice_get_g2x_ix

  function prep_ice_get_r2x_ix()
    type(mct_aVect), pointer :: prep_ice_get_r2x_ix(:)
    prep_ice_get_r2x_ix => r2x_ix(:)
  end function prep_ice_get_r2x_ix

  function prep_ice_get_w2x_ix()
    type(mct_aVect), pointer :: prep_ice_get_w2x_ix(:)
    prep_ice_get_w2x_ix => w2x_ix(:)
  end function prep_ice_get_w2x_ix

  function prep_ice_get_mapper_SFo2i()
    type(seq_map), pointer :: prep_ice_get_mapper_SFo2i
    prep_ice_get_mapper_SFo2i => mapper_SFo2i
  end function prep_ice_get_mapper_SFo2i

  function prep_ice_get_mapper_Rg2i()
    type(seq_map), pointer :: prep_ice_get_mapper_Rg2i
    prep_ice_get_mapper_Rg2i => mapper_Rg2i
  end function prep_ice_get_mapper_Rg2i

  function prep_ice_get_mapper_Sg2i()
    type(seq_map), pointer :: prep_ice_get_mapper_Sg2i
    prep_ice_get_mapper_Sg2i => mapper_Sg2i
  end function prep_ice_get_mapper_Sg2i

  function prep_ice_get_mapper_Fg2i()
    type(seq_map), pointer :: prep_ice_get_mapper_Fg2i
    prep_ice_get_mapper_Fg2i => mapper_Fg2i
  end function prep_ice_get_mapper_Fg2i

  function prep_ice_get_mapper_Sw2i()
    type(seq_map), pointer :: prep_ice_get_mapper_Sw2i
    prep_ice_get_mapper_Sw2i => mapper_Sw2i
  end function prep_ice_get_mapper_Sw2i

end module prep_ice_mod
