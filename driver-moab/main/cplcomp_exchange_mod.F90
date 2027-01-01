module cplcomp_exchange_mod

  use shr_kind_mod, only: R8 => SHR_KIND_R8, IN=>SHR_KIND_IN
  use shr_kind_mod, only: CL => SHR_KIND_CL, CX => SHR_KIND_CX, CXX => SHR_KIND_CXX
  use shr_sys_mod
  use shr_const_mod
  use shr_mct_mod,  only: shr_mct_sMatPInitnc, shr_mct_queryConfigFile
  use mct_mod
  use seq_map_type_mod
  use component_type_mod
  use seq_flds_mod, only: seq_flds_dom_coord, seq_flds_dom_other
  use seq_flds_mod, only: seq_flds_dom_fields
  use seq_flds_mod, only: seq_flds_a2x_fields, seq_flds_x2a_fields !
  use seq_flds_mod, only: seq_flds_o2x_fields ! needed for MOAB init of ocean fields o2x to be able to transfer to coupler
  use seq_flds_mod, only: seq_flds_x2o_fields ! needed for MOAB init of ocean fields x2o to be able to transfer from coupler
  use seq_flds_mod, only: seq_flds_i2x_fields, seq_flds_x2i_fields ! needed for MOAB init of ice fields x2o on coupler side, to save them
  use seq_flds_mod, only: seq_flds_l2x_fields, seq_flds_x2l_fields !
  use seq_flds_mod, only: seq_flds_r2x_fields, seq_flds_x2r_fields, seq_flds_r2x_fluxes
  use seq_flds_mod, only: seq_flds_g2x_fields, seq_flds_x2g_fields ! needed for MOAB init of glc fields on coupler side
  use seq_comm_mct, only: cplid, logunit
  use seq_comm_mct, only: seq_comm_getinfo => seq_comm_setptrs, seq_comm_iamin
  use cplcomp_moab_helpers_mod, only: moab_register_app, moab_send_mesh, moab_receive_mesh, &
     moab_load_mesh, moab_free_sender_buffers, moab_define_global_id_tag, moab_define_double_tag

  use seq_comm_mct, only : mhid, mpoid, mbaxid, mboxid, mbofxid ! iMOAB app ids, for atm, ocean, ax mesh, ox mesh
  use seq_comm_mct, only : mhpgid         !    iMOAB app id for atm pgx grid, on atm pes
  use seq_comm_mct, only : atm_pg_active  ! flag if PG mesh instanced
  use seq_comm_mct, only : mb_scm_atm
  use seq_comm_mct, only : mlnid , mblxid !    iMOAB app id for land , on land pes and coupler pes
  use seq_comm_mct, only : mb_scm_land    !  logical used to identify land scm case; moab will migrate land then
  use seq_comm_mct, only : mb_scm_ocn, mb_scm_ice ! SCM data component point clouds
  use seq_comm_mct, only : mb_dead_comps  !  logical to identify dead component configuration
  use seq_comm_mct, only : mphaid !            iMOAB app id for phys atm; comp atm is 5, phys 5+200
  use seq_comm_mct, only : MPSIID, mbixid  !  sea-ice on comp pes and on coupler pes
  use seq_comm_mct, only : mrofid, mbrxid  ! iMOAB id of moab rof app on comp pes and on coupler too
  use seq_comm_mct, only : mbglid, mbgxid  ! iMOAB id of moab glc app on comp pes and on coupler too
  use shr_mpi_mod,  only: shr_mpi_max, shr_mpi_min
  ! use dimensions_mod, only : np     ! for atmosphere
  use iso_c_binding

  implicit none
  private  ! except
#include <mpif.h>
  save

  !--------------------------------------------------------------------------
  ! Public interfaces
  !--------------------------------------------------------------------------

  public :: cplcomp_moab_Init       ! called to migrate MOAB mesh from
                                    !   component pes to coupler pes
  public :: component_exch_moab
  public :: seq_mctext_avCreate
  !--------------------------------------------------------------------------
  ! Private interfaces
  !--------------------------------------------------------------------------

   ! Shared routines for helper dispatch, invariants, and comm-graph setup.

   private :: copy_aream_from_area
   private :: moab_exchange_domain_tags
    private :: cplcomp_moab_init_atm
    private :: cplcomp_moab_init_ocn
    private :: cplcomp_moab_init_lnd
      private :: cplcomp_moab_init_ice
   private :: cplcomp_moab_init_rof
   private :: cplcomp_moab_init_glc
    private :: cplcomp_moab_resolve_comm_types
    private :: cplcomp_moab_compute_comm_graph
    private :: cplcomp_moab_clone_point_cloud
    private :: cplcomp_moab_samegrid_clone
    private :: cplcomp_moab_clone_fv_mesh
    private :: cplcomp_moab_check_clone_coords
    private :: cplcomp_moab_atm_comp_layout
    private :: cplcomp_moab_exch_lookup
    private :: cplcomp_moab_app_size
    private :: cplcomp_moab_mark_land_cells
    private :: cplcomp_moab_grow_buffer
    private :: cplcomp_moab_create_scm_point_cloud
    private :: cplcomp_moab_atm_phys_cid
  !--------------------------------------------------------------------------
  ! Component-coupler exchanges done as local copies (component_exch_moab).
  ! One entry per (coupler-component id, direction); the identical-layout
  ! check is done on the first exchange.  perm(i) is the local index on the
  ! sending app of the i-th entity of the receiving app.
  !--------------------------------------------------------------------------
  integer, parameter :: lc_maxpairs = 64
  integer, save      :: lc_npairs = 0
  integer, save      :: lc_join(lc_maxpairs), lc_dir(lc_maxpairs)
  integer, save      :: lc_app1(lc_maxpairs), lc_app2(lc_maxpairs)
  logical, save      :: lc_local(lc_maxpairs)
  logical, save      :: lc_ident(lc_maxpairs)   ! permutation is the identity on this task
  type lc_perm_type
     integer, allocatable :: perm(:)
  end type lc_perm_type
  type(lc_perm_type), save :: lc_perm(lc_maxpairs)
  ! work buffers for the local copies, kept between calls: allocating
  ! them on every exchange costs page faults comparable to the copy itself
  real(r8), allocatable, save :: lc_buf1(:), lc_buf2(:)

  !--------------------------------------------------------------------------
  ! Public data
  !--------------------------------------------------------------------------

  integer,public :: seq_mctext_decomp

  !--------------------------------------------------------------------------
  ! Private data
  !--------------------------------------------------------------------------

  character(*),parameter :: subName = '(seq_mctext_mct)'
  real(r8),parameter :: c1 = 1.0_r8
   integer, parameter :: ATM_PHYS_ID_OFFSET = 200

  !=======================================================================
contains
  !=======================================================================

  subroutine seq_mctext_avCreate(AVin,IDin,AVout,ID,lsize)

    !-----------------------------------------------------------------------
    ! Extend an AV to a larger set of pes or
    ! Initialize an AV on another set of pes
    !-----------------------------------------------------------------------

    implicit none
    type(mct_aVect), intent(INOUT):: AVin
    integer         ,intent(IN)   :: IDin ! ID associated with AVin
    type(mct_aVect), intent(INOUT):: AVout
    integer        , intent(IN)   :: ID   ! ID to initialize over
    integer        , intent(IN)   :: lsize

    ! Local variables

    character(len=*),parameter :: subname = "(seq_mctext_avCreate) "
    integer :: mpicom
    integer :: rank
    integer :: lsizei, lsizen
    integer :: srank,srankg
    integer :: ierr
    character(len=CXX) :: iList,rList

    call seq_comm_getinfo(ID,mpicom=mpicom,iam=rank)

    ! --- lsizen is the size of the newly initialized AV, zero is valid

    lsizei = -1
    if (seq_comm_iamin(IDin)) lsizei = mct_aVect_lsize(AVin)
    lsizen = lsize

    ! --- find a pe that already has AVin allocated, use MPI_MAX to do so
    ! --- set the pe and broadcast it to all other pes

    srank = -1
    srankg = -1
    if (lsizei > 0) srank = rank

    call mpi_allreduce(srank,srankg,1,MPI_INTEGER,MPI_MAX,mpicom,ierr)
    call shr_mpi_chkerr(ierr,subname//' mpi_allreduce max')

    if (srankg < 0) then
       write(logunit,*) subname,' ERROR AVin not initialized '
       call shr_sys_abort()
    endif

    ! --- set the iList and rList from the broadcast pe (srankg) and
    ! --- broadcast the lists

    iList = " "
    rList = " "
    if (rank == srankg) then
       if (mct_aVect_nIAttr(AVin) /= 0) iList = mct_aVect_ExportIList2c(AVin)
       if (mct_aVect_nRattr(AVin) /= 0) rList = mct_aVect_ExportRList2c(AVin)
    endif

    call mpi_bcast(iList,len(iList),MPI_CHARACTER,srankg,mpicom,ierr)
    call mpi_bcast(rList,len(rList),MPI_CHARACTER,srankg,mpicom,ierr)

    ! --- now allocate the AV on all pes.  the AV should not exist before.
    ! --- If it does, mct should die.

    if(len_trim(iList) > 0 .and. len_trim(rList) > 0) then
       call mct_aVect_init(AVout,iList=iList,rList=rList,lsize=lsizen)
    elseif (len_trim(iList) > 0 .and. len_trim(rList) == 0) then
       call mct_aVect_init(AVout,iList=iList,lsize=lsizen)
    elseif (len_trim(iList) == 0 .and. len_trim(rList) > 0) then
       call mct_aVect_init(AVout,rList=rList,lsize=lsizen)
    endif

  end subroutine seq_mctext_avCreate

  !=======================================================================

subroutine  copy_aream_from_area(mbappid)

      ! maybe we will move this from here
      use iMOAB, only: iMOAB_GetDoubleTagStorage, iMOAB_SetDoubleTagStorage, iMOAB_GetMeshInfo

      integer, intent(in) :: mbappid
      character(CXX)           :: tagname
      integer                  nvert(3), nvise(3), nbl(3), nsurf(3), nvisBC(3)
      real(r8),    allocatable    :: tagValues(:) ! used for setting aream tags for atm domain read case
      integer                     :: arrSize ! for the size of tagValues
      integer :: ierr, ent_type

      ! copy aream from area
      if (mbappid >= 0) then  ! coupler procs
         ierr  = iMOAB_GetMeshInfo ( mbappid, nvert, nvise, nbl, nsurf, nvisBC )
         ! Use mesh-intrinsic detection: if the mesh has cells, area
         ! lives on cells (domain-file meshes, PG2 ATM, dead comps).
         ! Point-cloud meshes (spectral ATM) have no cells, so use vertices.
         ! if (.not.atm_pg_active .and. .not. mb_dead_comps) then
         if (nvise(1) > 0) then
            arrSize  = nvise(1) ! cells
            ent_type = 1 ! cells
         else
            arrSize  = nvert(1) ! vertices (point cloud)
            ent_type = 0 ! vertices
         endif
         allocate(tagValues(arrSize))
         ierr  = iMOAB_GetDoubleTagStorage( mbappid, 'area'//C_NULL_CHAR, arrsize , ent_type, tagValues )
         ierr  = iMOAB_SetDoubleTagStorage( mbappid, 'aream'//C_NULL_CHAR, arrsize , ent_type, tagValues )
         deallocate(tagValues)
      endif

      return
  !=======================================================================
 end subroutine copy_aream_from_area

  integer function cplcomp_moab_atm_phys_cid(id_old)

      integer, intent(in) :: id_old

      cplcomp_moab_atm_phys_cid = ATM_PHYS_ID_OFFSET + id_old

  end function cplcomp_moab_atm_phys_cid

   subroutine moab_exchange_domain_tags(comp, comp_appid, cpl_appid, domain_fields, dom_context)
       type(component_type), intent(inout) :: comp
       integer,              intent(in)    :: comp_appid, cpl_appid
       character(len=*),     intent(in)    :: domain_fields, dom_context
       character(CXX) :: tagname
       tagname = trim(domain_fields)  ! No C_NULL_CHAR stored - clean for log output
       call component_exch_moab(comp, comp_appid, cpl_appid, 'c2x', tagname, context_exch=dom_context)
       call copy_aream_from_area(cpl_appid)
   end subroutine moab_exchange_domain_tags

  subroutine cplcomp_moab_resolve_comm_types(src_has_cells, tgt_has_cells, typeA, typeB)

      logical, intent(in) :: src_has_cells, tgt_has_cells
      integer, intent(out) :: typeA, typeB

      if (src_has_cells) then
         typeA = 3
      else
         typeA = 2
      endif

      if (tgt_has_cells) then
         typeB = 3
      else
         typeB = 2
      endif

  end subroutine cplcomp_moab_resolve_comm_types

  subroutine cplcomp_moab_compute_comm_graph(src_appid, tgt_appid, mpicom_join, mpigrp_src, mpigrp_tgt, &
       src_has_cells, tgt_has_cells, src_context, tgt_context, subname, graph_name)

      use iMOAB, only: iMOAB_ComputeCommGraph

      integer, intent(in) :: src_appid, tgt_appid
      integer, intent(in) :: mpicom_join, mpigrp_src, mpigrp_tgt
      logical, intent(in) :: src_has_cells, tgt_has_cells
      integer, intent(in) :: src_context, tgt_context
      character(len=*), intent(in) :: subname, graph_name

      integer :: ierr, typeA, typeB

      if (mpicom_join == MPI_COMM_NULL) then
         write(logunit,*) subname,' invalid communicator for ', trim(graph_name)
         call shr_sys_abort(subname//' ERROR in computing comm graph for '//trim(graph_name))
      endif

      call cplcomp_moab_resolve_comm_types(src_has_cells, tgt_has_cells, typeA, typeB)

      ierr = iMOAB_ComputeCommGraph(src_appid, tgt_appid, mpicom_join, mpigrp_src, mpigrp_tgt, &
         typeA, typeB, src_context, tgt_context)
      if (ierr .ne. 0) then
         write(logunit,*) subname,' error in computing comm graph for ', trim(graph_name)
         call shr_sys_abort(subname//' ERROR in computing comm graph for '//trim(graph_name))
      endif

  end subroutine cplcomp_moab_compute_comm_graph


  !-----------------------------------------------------------------------
  ! Same-grid coupler meshes.  When a data or prescribed component (ocn or
  ! ice, read from a domain file) is on the same grid as the atmosphere
  ! physics grid, its coupler mesh is built as a copy of the atmosphere
  ! coupler mesh (mbaxid): same cells, same GLOBAL_ID values and the same
  ! local order on each coupler task.  The atm-ocn, atm-ice and ocn-ice
  ! copy and rearrange maps then reduce to local copies (seq_map_map),
  ! as in MCT, where the coupler keeps identical gsmaps for same grids.
  ! Disabled by setting the environment variable E3SM_MOAB_SAMEGRID_CLONE=0.
  !-----------------------------------------------------------------------
  logical function cplcomp_moab_samegrid_clone(infodata, comp_gnam, dead_comps)

      use seq_infodata_mod, only: seq_infodata_type, seq_infodata_GetData

      type(seq_infodata_type), intent(in) :: infodata
      character(len=*),        intent(in) :: comp_gnam
      logical,                 intent(in) :: dead_comps

      character(CL) :: atm_gnam, rof_gnam, glc_gnam, wav_gnam
      character(len=32) :: envval
      integer :: envlen, envstat
      logical :: ok

      call seq_infodata_GetData(infodata, atm_gnam=atm_gnam, rof_gnam=rof_gnam, &
           glc_gnam=glc_gnam, wav_gnam=wav_gnam)
      envval = ' '
      call get_environment_variable('E3SM_MOAB_SAMEGRID_CLONE', envval, envlen, envstat)

      ok = atm_pg_active .and. (.not. mb_scm_atm) .and. &
           (.not. dead_comps) .and. (trim(atm_gnam) == trim(comp_gnam)) .and. &
           .not. (envstat == 0 .and. trim(envval) == '0')
      ! A different coupler partition changes online intersection maps with
      ! rof, glc or wav on other grids; keep the domain-file mesh then.
      ok = ok .and. (trim(rof_gnam) == 'null' .or. trim(rof_gnam) == trim(comp_gnam))
      ok = ok .and. (trim(glc_gnam) == 'null' .or. trim(glc_gnam) == trim(comp_gnam))
      ok = ok .and. (trim(wav_gnam) == 'null' .or. trim(wav_gnam) == trim(comp_gnam))
      cplcomp_moab_samegrid_clone = ok

  end function cplcomp_moab_samegrid_clone

  !-----------------------------------------------------------------------
  ! Copy the local part of the cell mesh src_appid into the empty app
  ! dst_appid, on the same tasks (collective on mpicom).  Vertices, vertex
  ! and cell GLOBAL_ID values are copied in local order; shared vertices
  ! are then resolved.  cloned is returned .false. on all tasks, with
  ! dst_appid untouched, if the source mesh is not suitable (ghost cells,
  ! mixed cell types, or missing GLOBAL_ID values on some task).
  !-----------------------------------------------------------------------
  subroutine cplcomp_moab_clone_fv_mesh(src_appid, dst_appid, mpicom, subname, cloned, keep)
      use iMOAB, only: iMOAB_GetMeshInfo, iMOAB_GetIntTagStorage, iMOAB_GetVisibleVerticesCoordinates, &
           iMOAB_GetElementConnectivity, iMOAB_CreateVertices, iMOAB_CreateElements, &
           iMOAB_SetIntTagStorage, iMOAB_ResolveSharedEntities, iMOAB_UpdateMeshInfo

      integer,          intent(in)  :: src_appid, dst_appid, mpicom
      character(len=*), intent(in)  :: subname
      logical,          intent(out) :: cloned
      logical, optional, intent(in) :: keep(:)  ! copy only the cells with keep true

      integer, parameter :: maxnv = 16
      integer :: ierr, nverts, ncells, nvpe, n, k, clen, mbtype, block_id, nvcr
      integer :: ok_l, ok_g, nvpe_l, nvpe_maxg, nvpe_ming
      integer :: nvert(3), nvise(3), nbl(3), nsurf(3), nvisBC(3), econn(maxnv)
      integer, allocatable :: vgids(:), egids(:), conn(:), vmap(:)
      real(r8), allocatable :: coords(:)
      integer :: nsrcc, nkeep, nvkeep, iv

      cloned = .false.
      ok_l   = 1
      nvpe   = 0
      ierr = iMOAB_GetMeshInfo(src_appid, nvert, nvise, nbl, nsurf, nvisBC)
      if (ierr /= 0) ok_l = 0
      nverts = nvert(3)  ! all visible vertices
      ncells = nvise(3)  ! all primary elements
      if (nvise(2) /= 0 .or. nvert(2) /= 0) ok_l = 0  ! no ghost entities

      allocate(vgids(max(nverts,1)), egids(max(ncells,1)), coords(max(3*nverts,1)))
      allocate(conn(max(maxnv*ncells,1)))
      if (ok_l == 1 .and. ncells > 0) then
         ierr = iMOAB_GetIntTagStorage(src_appid, 'GLOBAL_ID'//C_NULL_CHAR, nverts, 0, vgids)
         if (ierr /= 0) ok_l = 0
         ierr = iMOAB_GetIntTagStorage(src_appid, 'GLOBAL_ID'//C_NULL_CHAR, ncells, 1, egids)
         if (ierr /= 0) ok_l = 0
         if (ok_l == 1) then
            if (any(vgids(1:nverts) <= 0) .or. any(egids(1:ncells) <= 0)) ok_l = 0
         endif
         ierr = iMOAB_GetVisibleVerticesCoordinates(src_appid, 3*nverts, coords)
         if (ierr /= 0) ok_l = 0
         do n = 1, ncells
            if (ok_l == 0) exit
            clen = maxnv
            ierr = iMOAB_GetElementConnectivity(src_appid, n-1, clen, econn)
            if (ierr /= 0) then
               ok_l = 0
               exit
            endif
            if (n == 1) nvpe = clen
            if (clen /= nvpe) then
               ok_l = 0
               exit
            endif
            do k = 1, nvpe
               conn((n-1)*nvpe+k) = econn(k) + 1  ! 1-based, relative to first vertex
            enddo
         enddo
      endif

      ! keep only the selected cells and the vertices they use
      if (present(keep) .and. ok_l == 1 .and. ncells > 0) then
         if (size(keep) /= ncells) then
            ok_l = 0
         else
            nsrcc = ncells
            allocate(vmap(nverts))
            vmap = 0
            nkeep = 0
            do n = 1, nsrcc
               if (.not. keep(n)) cycle
               nkeep = nkeep + 1
               egids(nkeep) = egids(n)
               do k = 1, nvpe
                  conn((nkeep-1)*nvpe+k) = conn((n-1)*nvpe+k)
               enddo
            enddo
            ! renumber the used vertices in their original order
            do k = 1, nkeep*nvpe
               vmap(conn(k)) = 1
            enddo
            nvkeep = 0
            do iv = 1, nverts
               if (vmap(iv) == 0) cycle
               nvkeep = nvkeep + 1
               vmap(iv) = nvkeep
               vgids(nvkeep) = vgids(iv)
               coords(3*nvkeep-2:3*nvkeep) = coords(3*iv-2:3*iv)
            enddo
            do k = 1, nkeep*nvpe
               conn(k) = vmap(conn(k))
            enddo
            deallocate(vmap)
            ncells = nkeep
            nverts = nvkeep
            if (ncells == 0) nvpe = 0
         endif
      else if (present(keep) .and. ncells == 0) then
         if (size(keep) /= 0) ok_l = 0
      endif

      ! all tasks with cells must have the same number of vertices per cell
      nvpe_l = nvpe
      call shr_mpi_max(nvpe_l, nvpe_maxg, mpicom, subname, all=.true.)
      if (ncells == 0) nvpe_l = huge(nvpe_l)
      call shr_mpi_min(nvpe_l, nvpe_ming, mpicom, subname, all=.true.)
      call shr_mpi_min(ok_l, ok_g, mpicom, subname, all=.true.)
      if (ok_g /= 1 .or. nvpe_maxg /= nvpe_ming .or. nvpe_maxg < 3) then
         deallocate(vgids, egids, coords, conn)
         return
      endif
      nvpe = nvpe_maxg
      if (nvpe == 4) then
         mbtype = 3 ! MBQUAD
      else if (nvpe == 3) then
         mbtype = 2 ! MBTRI
      else
         mbtype = 4 ! MBPOLYGON
      endif

      ! vertices are created only on tasks that have cells
      nvcr = 0
      if (ncells > 0) nvcr = nverts
      if (nvcr > 0) then
         ierr = iMOAB_CreateVertices(dst_appid, 3*nvcr, 3, coords)
         if (ierr /= 0) call shr_sys_abort(subname//' ERROR creating vertices of same-grid coupler mesh')
      endif
      call moab_define_global_id_tag(dst_appid, subname)
      if (ncells > 0) then
         ierr = iMOAB_SetIntTagStorage(dst_appid, 'GLOBAL_ID'//C_NULL_CHAR, nverts, 0, vgids)
         if (ierr /= 0) call shr_sys_abort(subname//' ERROR setting vertex GLOBAL_ID of same-grid coupler mesh')
         block_id = 1
         ierr = iMOAB_CreateElements(dst_appid, ncells, mbtype, nvpe, conn, block_id)
         if (ierr /= 0) call shr_sys_abort(subname//' ERROR creating cells of same-grid coupler mesh')
      endif
      ierr = iMOAB_ResolveSharedEntities(dst_appid, nvcr, vgids)
      if (ierr /= 0) call shr_sys_abort(subname//' ERROR resolving shared vertices of same-grid coupler mesh')
      ierr = iMOAB_UpdateMeshInfo(dst_appid)
      if (ierr /= 0) call shr_sys_abort(subname//' ERROR updating same-grid coupler mesh')
      if (ncells > 0) then
         ierr = iMOAB_SetIntTagStorage(dst_appid, 'GLOBAL_ID'//C_NULL_CHAR, ncells, 1, egids)
         if (ierr /= 0) call shr_sys_abort(subname//' ERROR setting cell GLOBAL_ID of same-grid coupler mesh')
      endif

      ierr = iMOAB_GetMeshInfo(dst_appid, nvert, nvise, nbl, nsurf, nvisBC)
      if (ierr /= 0 .or. nvise(3) /= ncells .or. nvert(3) /= nvcr) &
         call shr_sys_abort(subname//' ERROR validating same-grid coupler mesh')
      deallocate(vgids, egids, coords, conn)
      cloned = .true.
  end subroutine cplcomp_moab_clone_fv_mesh

  !-----------------------------------------------------------------------
  ! After the domain tags have been filled from the component, check that
  ! the cell centers of the copied mesh agree with those of the atmosphere
  ! coupler mesh (same local order).  Abort if they do not.
  !-----------------------------------------------------------------------
  subroutine cplcomp_moab_check_clone_coords(atm_appid, cpl_appid, compname, subname)
      use iMOAB, only: iMOAB_GetDoubleTagStorage
      use shr_moab_mod, only: mbGetnCells

      integer,          intent(in) :: atm_appid, cpl_appid
      character(len=*), intent(in) :: compname, subname

      real(r8), parameter :: tol = 1.0e-3_r8  ! degrees
      integer :: ierr, n, nloc, nbad
      real(r8), allocatable :: lat_a(:), lon_a(:), lat_c(:), lon_c(:)
      real(r8) :: dlon

      nloc = mbGetnCells(cpl_appid)
      if (nloc /= mbGetnCells(atm_appid)) &
         call shr_sys_abort(subname//' ERROR '//trim(compname)//' same-grid mesh size differs from atm')
      if (nloc == 0) return
      allocate(lat_a(nloc), lon_a(nloc), lat_c(nloc), lon_c(nloc))
      ierr = iMOAB_GetDoubleTagStorage(atm_appid, 'lat'//C_NULL_CHAR, nloc, 1, lat_a)
      ierr = ierr + iMOAB_GetDoubleTagStorage(atm_appid, 'lon'//C_NULL_CHAR, nloc, 1, lon_a)
      ierr = ierr + iMOAB_GetDoubleTagStorage(cpl_appid, 'lat'//C_NULL_CHAR, nloc, 1, lat_c)
      ierr = ierr + iMOAB_GetDoubleTagStorage(cpl_appid, 'lon'//C_NULL_CHAR, nloc, 1, lon_c)
      if (ierr /= 0) call shr_sys_abort(subname//' ERROR reading lat/lon for same-grid check')
      nbad = 0
      do n = 1, nloc
         dlon = abs(modulo(lon_c(n) - lon_a(n) + 540.0_r8, 360.0_r8) - 180.0_r8)
         if (abs(lat_c(n) - lat_a(n)) > tol) then
            nbad = nbad + 1
         else if (abs(lat_a(n)) < 89.9_r8 .and. dlon > tol) then
            nbad = nbad + 1
         endif
      enddo
      if (nbad > 0) then
         write(logunit,*) subname, ' ', trim(compname), ' same-grid mesh: cell centers differ from atm at ', &
              nbad, ' of ', nloc, ' local cells; set E3SM_MOAB_SAMEGRID_CLONE=0'
         call shr_sys_abort(subname//' ERROR '//trim(compname)//' domain does not match atm grid')
      endif
      deallocate(lat_a, lon_a, lat_c, lon_c)
  end subroutine cplcomp_moab_check_clone_coords


  !-----------------------------------------------------------------------
  ! Opt-in (E3SM_MOAB_ATM_COMP_LAYOUT=1).
  ! The atm coupler mesh keeps the layout of the atm component (pg mesh,
  ! mhpgid) when every task of the joint communicator is both an atm and a
  ! coupler task, and every map with the atm as source or target is a
  ! rearrange (all of ocn, ice, lnd, wav are on the atm grid or absent).
  ! This is the MOAB analogue of the MCT driver keeping the component gsmap
  ! on the coupler when the PEs coincide.  Collective on mpicom_join.
  !-----------------------------------------------------------------------
  logical function cplcomp_moab_atm_comp_layout(infodata, dead_comps, atm_mesh, mpicom_old, &
       mpicom_new, mpicom_join, subname)

      use seq_infodata_mod, only: seq_infodata_type, seq_infodata_GetData

      type(seq_infodata_type), intent(in) :: infodata
      logical,                 intent(in) :: dead_comps
      character(len=*),        intent(in) :: atm_mesh
      integer,                 intent(in) :: mpicom_old, mpicom_new, mpicom_join
      character(len=*),        intent(in) :: subname

      character(CL) :: atm_gnam, ocn_gnam, ice_gnam, lnd_gnam, wav_gnam
      character(len=32) :: envval
      integer :: envlen, envstat, ilocal, iglobal
      logical :: ok

      call seq_infodata_GetData(infodata, atm_gnam=atm_gnam, ocn_gnam=ocn_gnam, &
           ice_gnam=ice_gnam, lnd_gnam=lnd_gnam, wav_gnam=wav_gnam)
      envval = ' '
      call get_environment_variable('E3SM_MOAB_SAMEGRID_CLONE', envval, envlen, envstat)

      ok = atm_pg_active .and. (.not. mb_scm_atm) .and. (.not. dead_comps) .and. &
           (trim(atm_mesh) == 'none') .and. .not. (envstat == 0 .and. trim(envval) == '0')
      ! Opt-in: on pm-gpu ne256 the local atm exchange was not faster than
      ! iMOAB send/receive (2026-11-27 measurements); set
      ! E3SM_MOAB_ATM_COMP_LAYOUT=1 to use it.
      envval = ' '
      call get_environment_variable('E3SM_MOAB_ATM_COMP_LAYOUT', envval, envlen, envstat)
      ok = ok .and. (envstat == 0 .and. trim(envval) == '1')
      ok = ok .and. (trim(ocn_gnam) == trim(atm_gnam) .or. trim(ocn_gnam) == 'null')
      ok = ok .and. (trim(ice_gnam) == trim(atm_gnam) .or. trim(ice_gnam) == 'null')
      ok = ok .and. (trim(lnd_gnam) == trim(atm_gnam) .or. trim(lnd_gnam) == 'null')
      ok = ok .and. (trim(wav_gnam) == trim(atm_gnam) .or. trim(wav_gnam) == 'null')

      ilocal = 0
      if (ok .and. mpicom_old /= MPI_COMM_NULL .and. mpicom_new /= MPI_COMM_NULL .and. mhpgid >= 0) ilocal = 1
      call shr_mpi_min(ilocal, iglobal, mpicom_join, subname, all=.true.)
      cplcomp_moab_atm_comp_layout = (iglobal == 1)

  end function cplcomp_moab_atm_comp_layout

  !-----------------------------------------------------------------------
  ! Number of entities of the given type (0 vertices, 1 cells) in an app,
  ! as used by the iMOAB tag storage routines; -1 if there are ghosts.
  !-----------------------------------------------------------------------
  integer function cplcomp_moab_app_size(appid, ent_type)
      use iMOAB, only: iMOAB_GetMeshInfo
      integer, intent(in) :: appid, ent_type
      integer :: ierr, nvert(3), nvise(3), nbl(3), nsurf(3), nvisBC(3)

      cplcomp_moab_app_size = -1
      if (appid < 0) return
      ierr = iMOAB_GetMeshInfo(appid, nvert, nvise, nbl, nsurf, nvisBC)
      if (ierr /= 0) return
      if (ent_type == 0) then
         if (nvert(2) == 0) cplcomp_moab_app_size = nvert(3)
      else
         if (nvise(2) == 0) cplcomp_moab_app_size = nvise(3)
      endif
  end function cplcomp_moab_app_size

  !-----------------------------------------------------------------------
  ! Find (or create, on the first exchange) the entry for this component
  ! exchange.  On creation, check on every task of mpicom_join that the
  ! sending and receiving apps hold the same set of GLOBAL_ID values; if
  ! so, store the local permutation so the exchange is a local copy.
  ! Collective on mpicom_join on the first call for a given entry.
  ! E3SM_MOAB_LOCAL_COPY=0 disables the local copy.
  !-----------------------------------------------------------------------
  integer function cplcomp_moab_exch_lookup(comp, appid1, appid2, ent1, ent2, idir, id_join, mpicom_join)
      use iMOAB, only: iMOAB_GetIntTagStorage
      type(component_type), intent(in) :: comp
      integer, intent(in) :: appid1, appid2, ent1, ent2, idir, id_join, mpicom_join

      integer :: k, n1, n2, ierr, ilocal, iglobal, envlen, envstat
      integer, allocatable :: g1(:), g2(:), i1(:), i2(:)
      character(len=32) :: envval
      character(len=*), parameter :: subname = '(cplcomp_moab_exch_lookup) '

      do k = 1, lc_npairs
         if (lc_join(k) == id_join .and. lc_dir(k) == idir) then
            if (lc_local(k) .and. (lc_app1(k) /= appid1 .or. lc_app2(k) /= appid2)) &
               call shr_sys_abort(subname//' local copy used with different apps for '//comp%ntype)
            cplcomp_moab_exch_lookup = k
            return
         endif
      enddo
      if (lc_npairs >= lc_maxpairs) call shr_sys_abort(subname//' too many component exchanges')
      lc_npairs = lc_npairs + 1
      k = lc_npairs
      lc_join(k)  = id_join
      lc_dir(k)   = idir
      lc_app1(k)  = appid1
      lc_app2(k)  = appid2
      lc_local(k) = .false.
      lc_ident(k) = .false.
      cplcomp_moab_exch_lookup = k

      ilocal = 1
      envval = ' '
      call get_environment_variable('E3SM_MOAB_LOCAL_COPY', envval, envlen, envstat)
      if (envstat == 0 .and. trim(envval) == '0') ilocal = 0
      if (appid1 < 0 .or. appid2 < 0) ilocal = 0
      n1 = -1
      n2 = -2
      if (ilocal == 1) then
         n1 = cplcomp_moab_app_size(appid1, ent1)
         n2 = cplcomp_moab_app_size(appid2, ent2)
         if (n1 < 0 .or. n1 /= n2) ilocal = 0
      endif
      if (ilocal == 1 .and. n1 > 0) then
         allocate(g1(n1), g2(n2), i1(n1), i2(n2))
         ierr = iMOAB_GetIntTagStorage(appid1, 'GLOBAL_ID'//C_NULL_CHAR, n1, ent1, g1)
         if (ierr /= 0) ilocal = 0
         ierr = iMOAB_GetIntTagStorage(appid2, 'GLOBAL_ID'//C_NULL_CHAR, n2, ent2, g2)
         if (ierr /= 0) ilocal = 0
         if (ilocal == 1) then
            call mct_indexset(n1, i1)
            call mct_indexsort(n1, i1, g1, descend=.false.)
            call mct_indexset(n2, i2)
            call mct_indexsort(n2, i2, g2, descend=.false.)
            if (any(g1(i1) /= g2(i2))) ilocal = 0
            if (ilocal == 1 .and. n1 > 1) then
               if (any(g1(i1(2:n1)) == g1(i1(1:n1-1)))) ilocal = 0  ! repeated GLOBAL_ID
            endif
         endif
         if (ilocal == 1) then
            allocate(lc_perm(k)%perm(n2))
            lc_perm(k)%perm(i2(:)) = i1(:)
         endif
         deallocate(g1, g2, i1, i2)
      else if (ilocal == 1) then
         allocate(lc_perm(k)%perm(0))
      endif

      call shr_mpi_min(ilocal, iglobal, mpicom_join, subname, all=.true.)
      lc_local(k) = (iglobal == 1)
      if (.not. lc_local(k) .and. allocated(lc_perm(k)%perm)) deallocate(lc_perm(k)%perm)
      if (lc_local(k)) then
         lc_ident(k) = .true.
         do n1 = 1, size(lc_perm(k)%perm)
            if (lc_perm(k)%perm(n1) /= n1) then
               lc_ident(k) = .false.
               exit
            endif
         enddo
      endif

      if (seq_comm_iamroot(CPLID)) then
         if (lc_local(k)) then
            write(logunit,'(A,I0)') subname//comp%ntype//' exchange: same entities on every task, local copy, direction ', idir
         else
            write(logunit,'(A,I0)') subname//comp%ntype//' exchange: iMOAB send/receive, direction ', idir
         endif
      endif
  end function cplcomp_moab_exch_lookup


  !-----------------------------------------------------------------------
  ! Mark the cells of the atm coupler mesh (mbaxid) that the land component
  ! holds, by GLOBAL_ID: a communication graph from the land component app
  ! (point cloud) to mbaxid carries a marker value 1.  On coupler tasks,
  ! is_land(n) is true for the n-th local cell of mbaxid.  Collective on
  ! mpicom_join.  Used once at initialization.
  !-----------------------------------------------------------------------
  subroutine cplcomp_moab_mark_land_cells(lnd_appid, atm_appid, mpicom_join, mpigrp_lnd, mpigrp_cpl, &
       lnd_compid, subname, is_land)
      use iMOAB, only: iMOAB_GetMeshInfo, iMOAB_SetDoubleTagStorage, iMOAB_GetDoubleTagStorage, &
           iMOAB_SendElementTag, iMOAB_ReceiveElementTag, iMOAB_FreeSenderBuffers
      integer, intent(in) :: lnd_appid, atm_appid, mpicom_join, mpigrp_lnd, mpigrp_cpl, lnd_compid
      character(len=*), intent(in) :: subname
      logical, allocatable, intent(out) :: is_land(:)

      integer :: ierr, nvert(3), nvise(3), nbl(3), nsurf(3), nvisBC(3), ctx_lnd, ctx_atm, n
      real(r8), allocatable :: mark(:)
      character(CXX) :: tagname

      ctx_lnd = 600 + lnd_compid  ! graph key stored on the atm coupler app
      ctx_atm = 700 + lnd_compid  ! graph key stored on the land component app
      tagname = 'lnd_cell_mark'

      if (lnd_appid >= 0) then
         call moab_define_double_tag(lnd_appid, trim(tagname), subname)
         ierr = iMOAB_GetMeshInfo(lnd_appid, nvert, nvise, nbl, nsurf, nvisBC)
         allocate(mark(max(nvert(1),1)))
         mark = 1.0_r8
         if (nvert(1) > 0) then
            ierr = iMOAB_SetDoubleTagStorage(lnd_appid, trim(tagname)//C_NULL_CHAR, nvert(1), 0, mark)
            if (ierr /= 0) call shr_sys_abort(subname//' ERROR setting land cell marker')
         endif
         deallocate(mark)
      endif
      if (atm_appid >= 0) then
         call moab_define_double_tag(atm_appid, trim(tagname), subname)
         ierr = iMOAB_GetMeshInfo(atm_appid, nvert, nvise, nbl, nsurf, nvisBC)
         allocate(mark(max(nvise(3),1)))
         mark = 0.0_r8
         if (nvise(3) > 0) then
            ierr = iMOAB_SetDoubleTagStorage(atm_appid, trim(tagname)//C_NULL_CHAR, nvise(3), 1, mark)
            if (ierr /= 0) call shr_sys_abort(subname//' ERROR initializing land cell marker on atm mesh')
         endif
         deallocate(mark)
      endif

      call cplcomp_moab_compute_comm_graph(lnd_appid, atm_appid, mpicom_join, mpigrp_lnd, mpigrp_cpl, &
           .false., .true., ctx_lnd, ctx_atm, subname, 'land cells on atm coupler mesh')

      if (lnd_appid >= 0) then
         ierr = iMOAB_SendElementTag(lnd_appid, trim(tagname)//C_NULL_CHAR, mpicom_join, ctx_atm)
         if (ierr /= 0) call shr_sys_abort(subname//' ERROR sending land cell marker')
      endif
      if (atm_appid >= 0) then
         ierr = iMOAB_ReceiveElementTag(atm_appid, trim(tagname)//C_NULL_CHAR, mpicom_join, ctx_lnd)
         if (ierr /= 0) call shr_sys_abort(subname//' ERROR receiving land cell marker')
      endif
      if (lnd_appid >= 0) then
         ierr = iMOAB_FreeSenderBuffers(lnd_appid, ctx_atm)
      endif

      if (atm_appid >= 0) then
         ierr = iMOAB_GetMeshInfo(atm_appid, nvert, nvise, nbl, nsurf, nvisBC)
         allocate(mark(max(nvise(3),1)), is_land(nvise(3)))
         if (nvise(3) > 0) then
            ierr = iMOAB_GetDoubleTagStorage(atm_appid, trim(tagname)//C_NULL_CHAR, nvise(3), 1, mark)
            if (ierr /= 0) call shr_sys_abort(subname//' ERROR reading land cell marker')
         endif
         do n = 1, nvise(3)
            is_land(n) = (mark(n) > 0.5_r8)
         enddo
         deallocate(mark)
      else
         allocate(is_land(0))
      endif
  end subroutine cplcomp_moab_mark_land_cells


  !-----------------------------------------------------------------------
  ! Make sure buf holds at least n values; it is only ever enlarged.
  !-----------------------------------------------------------------------
  subroutine cplcomp_moab_grow_buffer(buf, n)
      real(r8), allocatable, intent(inout) :: buf(:)
      integer, intent(in) :: n
      if (allocated(buf)) then
         if (size(buf) >= n) return
         deallocate(buf)
      endif
      allocate(buf(max(n,1)))
  end subroutine cplcomp_moab_grow_buffer

  subroutine cplcomp_moab_clone_point_cloud(src_appid, dst_appid, subname)
      use iMOAB, only: iMOAB_GetMeshInfo, iMOAB_GetDoubleTagStorage, iMOAB_GetIntTagStorage, &
           iMOAB_CreateVertices, iMOAB_SetIntTagStorage, iMOAB_ResolveSharedEntities, iMOAB_UpdateMeshInfo
      use shr_moab_mod, only: mbGetnCells, mbGetEntityType

      integer, intent(in) :: src_appid, dst_appid
      character(len=*), intent(in) :: subname
      integer :: ierr, nlocal, ent_type, nvert(3), nvise(3), nbl(3), nsurf(3), nvisBC(3), n
      integer, allocatable :: gids(:)
      real(r8), allocatable :: lat(:), lon(:), coords(:)
      character(CXX) :: tagname

      nlocal = mbGetnCells(src_appid)
      ent_type = mbGetEntityType(src_appid)
      allocate(gids(nlocal), lat(nlocal), lon(nlocal), coords(3*nlocal))

      ierr = iMOAB_GetIntTagStorage(src_appid, 'GLOBAL_ID'//C_NULL_CHAR, nlocal, ent_type, gids)
      if (ierr /= 0) call shr_sys_abort(subname//' ERROR reading source GLOBAL_ID')
      ierr = iMOAB_GetDoubleTagStorage(src_appid, 'lat'//C_NULL_CHAR, nlocal, ent_type, lat)
      if (ierr /= 0) call shr_sys_abort(subname//' ERROR reading source latitude')
      ierr = iMOAB_GetDoubleTagStorage(src_appid, 'lon'//C_NULL_CHAR, nlocal, ent_type, lon)
      if (ierr /= 0) call shr_sys_abort(subname//' ERROR reading source longitude')

      do n = 1, nlocal
         coords(3*n-2) = cos(lat(n)*SHR_CONST_PI/180.0_r8)*cos(lon(n)*SHR_CONST_PI/180.0_r8)
         coords(3*n-1) = cos(lat(n)*SHR_CONST_PI/180.0_r8)*sin(lon(n)*SHR_CONST_PI/180.0_r8)
         coords(3*n  ) = sin(lat(n)*SHR_CONST_PI/180.0_r8)
      enddo
      if (nlocal > 0) then
         ierr = iMOAB_CreateVertices(dst_appid, 3*nlocal, 3, coords)
         if (ierr /= 0) call shr_sys_abort(subname//' ERROR creating SCM coupler point cloud')
      endif
      call moab_define_global_id_tag(dst_appid, subname)
      if (nlocal > 0) then
         tagname = 'GLOBAL_ID'//C_NULL_CHAR
         ierr = iMOAB_SetIntTagStorage(dst_appid, tagname, nlocal, 0, gids)
         if (ierr /= 0) call shr_sys_abort(subname//' ERROR setting SCM coupler GLOBAL_ID')
      endif
      ierr = iMOAB_ResolveSharedEntities(dst_appid, nlocal, gids)
      if (ierr /= 0) call shr_sys_abort(subname//' ERROR resolving SCM coupler point cloud')
      ierr = iMOAB_UpdateMeshInfo(dst_appid)
      if (ierr /= 0) call shr_sys_abort(subname//' ERROR updating SCM coupler point cloud')

      ierr = iMOAB_GetMeshInfo(dst_appid, nvert, nvise, nbl, nsurf, nvisBC)
      if (ierr /= 0 .or. nvert(1) /= nlocal) &
         call shr_sys_abort(subname//' ERROR validating SCM coupler point cloud')
      deallocate(gids, lat, lon, coords)
  end subroutine cplcomp_moab_clone_point_cloud

  subroutine cplcomp_moab_create_scm_point_cloud(appid, mpicom, nx, ny, scmlat, scmlon, subname)
      use iMOAB, only: iMOAB_CreateVertices, iMOAB_SetIntTagStorage, &
           iMOAB_ResolveSharedEntities, iMOAB_UpdateMeshInfo
      integer, intent(in) :: appid, mpicom, nx, ny
      real(r8), intent(in) :: scmlat, scmlon
      character(len=*), intent(in) :: subname
      integer :: ierr, rank, nranks, nglobal, nlocal, first_gid, n
      integer, allocatable :: gids(:)
      real(r8), allocatable :: coords(:)
      real(r8) :: latrad, lonrad

      call MPI_Comm_rank(mpicom, rank, ierr)
      call MPI_Comm_size(mpicom, nranks, ierr)
      nglobal = nx*ny
      nlocal = nglobal/nranks
      if (rank < mod(nglobal,nranks)) nlocal = nlocal+1
      first_gid = rank*(nglobal/nranks)+min(rank,mod(nglobal,nranks))+1
      allocate(gids(nlocal),coords(3*nlocal))
      latrad=scmlat*SHR_CONST_PI/180.0_r8
      lonrad=scmlon*SHR_CONST_PI/180.0_r8
      do n=1,nlocal
         gids(n)=first_gid+n-1
         coords(3*n-2)=cos(latrad)*cos(lonrad)
         coords(3*n-1)=cos(latrad)*sin(lonrad)
         coords(3*n)=sin(latrad)
      enddo
      if (nlocal > 0) then
         ierr=iMOAB_CreateVertices(appid,3*nlocal,3,coords)
         if (ierr /= 0) call shr_sys_abort(subname//' ERROR creating atmospheric SCM point cloud')
      endif
      call moab_define_global_id_tag(appid,subname)
      if (nlocal > 0) then
         ierr=iMOAB_SetIntTagStorage(appid,'GLOBAL_ID'//C_NULL_CHAR,nlocal,0,gids)
         if (ierr /= 0) call shr_sys_abort(subname//' ERROR setting atmospheric SCM GLOBAL_ID')
      endif
      ierr=iMOAB_ResolveSharedEntities(appid,nlocal,gids)
      if (ierr /= 0) call shr_sys_abort(subname//' ERROR resolving atmospheric SCM point cloud')
      ierr=iMOAB_UpdateMeshInfo(appid)
      if (ierr /= 0) call shr_sys_abort(subname//' ERROR updating atmospheric SCM point cloud')
      deallocate(gids,coords)
  end subroutine cplcomp_moab_create_scm_point_cloud

  subroutine cplcomp_moab_init_atm(infodata, comp, id_old, id_join, mpicom_old, mpicom_new, mpicom_join, dead_comps, partMethod, subname)

      use iMOAB, only: iMOAB_WriteMesh, iMOAB_GetMeshInfo
      use seq_infodata_mod, only: seq_infodata_type, seq_infodata_GetData

      type(seq_infodata_type), intent(in)  :: infodata
      type(component_type),    intent(inout) :: comp
      integer, intent(in) :: id_old, id_join
      integer, intent(in) :: mpicom_old, mpicom_new, mpicom_join
      logical, intent(in) :: dead_comps
      integer, intent(in) :: partMethod
      character(len=*), intent(in) :: subname

      integer :: mpigrp_cplid, mpigrp_old
      integer :: ierr
      character*200 :: appname, outfile, wopts, ropts, infile
      character(CL) :: atm_mesh
      integer :: ATM_PHYS_CID
      integer :: nvert(3), nvise(3), nbl(3), nsurf(3), nvisBC(3)
      integer :: local_pg, global_pg
      logical :: single_column, scm_multcols
      logical :: atm_comp_layout ! atm coupler mesh is a copy of the atm pg mesh
      integer :: scm_nx, scm_ny
      real(r8) :: scmlat, scmlon

      call seq_comm_getinfo(cplid ,mpigrp=mpigrp_cplid)  ! receiver group
      call seq_comm_getinfo(id_old,mpigrp=mpigrp_old)   !  component group pes

      ! Propagate atm_pg_active from the atm component PEs to the coupler PEs across the joint
      ! communicator. atm_pg_active is set by semoab_mod (homme) on atm PEs when fv_nphys > 0;
      ! on disjoint coupler PEs it would otherwise stay at the seq_comm_mct default .false.,
      ! which makes the comm-graph / mesh-write branches below pick the wrong (point-cloud) path
      ! and produces a mismatched src/tgt graph for ne4pg2-style cases.
      local_pg = 0
      if (atm_pg_active) local_pg = 1
      call shr_mpi_max(local_pg, global_pg, mpicom_join, all=.true.)
      atm_pg_active = (global_pg == 1)

      ! find atm mesh/domain file if it exists; it would be for data atm model (atm_prognostic false)
      call seq_infodata_GetData(infodata, atm_mesh=atm_mesh, single_column=single_column, &
           scm_multcols=scm_multcols, scm_nx=scm_nx, scm_ny=scm_ny, scmlat=scmlat, scmlon=scmlon)
      mb_scm_atm = single_column .or. scm_multcols

!!!!!!!! ON ATM COMPONENT
      if (mphaid >= 0) then  ! component atm procs
         ierr  = iMOAB_GetMeshInfo ( mphaid, nvert, nvise, nbl, nsurf, nvisBC )
         comp%mbApCCid = mphaid ! phys atm
         ! Auto-detect: dead FV ATM creates a full RLL mesh with cells,
         ! while spectral ATM sends only a point cloud (vertices).
         if (dead_comps) then
            comp%mbGridType = 1 ! cell mesh (dead FV ATM)
            comp%mblsize = nvise(1)
         else
            comp%mbGridType = 0 ! point cloud (spectral ATM)
            comp%mblsize = nvert(1)
         endif
      endif

      ! Same PEs for atm and coupler, and only rearranges with the atm grid:
      ! the atm coupler mesh is a copy of the atm pg mesh (no repartition).
      atm_comp_layout = cplcomp_moab_atm_comp_layout(infodata, dead_comps, atm_mesh, mpicom_old, &
           mpicom_new, mpicom_join, subname)
      if (atm_comp_layout) then
         appname = "COUPLE_ATM"
         call moab_register_app(appname, mpicom_new, id_join, mbaxid, subname)
         call cplcomp_moab_clone_fv_mesh(mhpgid, mbaxid, mpicom_new, subname, atm_comp_layout)
         if (seq_comm_iamroot(CPLID)) then
            if (atm_comp_layout) then
               write(logunit,'(A)') subname//' atm coupler mesh copied from atm pg mesh (component layout)'
            else
               write(logunit,'(A)') subname//' atm pg mesh cannot be copied; migrating it'
            endif
         endif
      endif
!!!!!!!! ON ATM COMPONENT
      if (MPI_COMM_NULL /= mpicom_old .and. .not. atm_comp_layout) then ! component pes (atmosphere)
      !  send mesh to coupler
      !!!!  FULL ATM
         if (trim(atm_mesh) == 'none' .and. .not. mb_scm_atm) then ! full non-SCM model
            if (atm_pg_active) then !  change : send the point cloud phys grid mesh, not coarse mesh,
                                    !     when atm pg active
               call moab_send_mesh(mhpgid, mpicom_join, mpigrp_cplid, id_join, partMethod, subname)
            else
               ! still use the mhid, original coarse mesh
               call moab_send_mesh(mphaid, mpicom_join, mpigrp_cplid, id_join, partMethod, subname)
            endif
         endif
      endif ! atmosphere pes
!!!!!!!!  ON ATM IN CPL
      if (MPI_COMM_NULL /= mpicom_new ) then !  we are on the coupler pes
         appname = "COUPLE_ATM"
         ! migrated mesh gets another app id, moab atm to coupler (mbax)
         if (mbaxid < 0) call moab_register_app(appname, mpicom_new, id_join, mbaxid, subname)
         !!!!  FULL ATM
         if (mb_scm_atm) then
if (single_column .and. .not. scm_multcols) then
               call cplcomp_moab_create_scm_point_cloud(mbaxid, mpicom_new, 1, 1, scmlat, scmlon, subname)
            else
               call cplcomp_moab_create_scm_point_cloud(mbaxid, mpicom_new, scm_nx, scm_ny, scmlat, scmlon, subname)
            endif
            if (seq_comm_iamroot(CPLID)) &
               write(logunit,*) subname,'SCM atmosphere coupler point cloud size = ',scm_nx*scm_ny
         else if (trim(atm_mesh) == 'none') then ! full atm
            ! will receive either pg2 mesh, or point cloud mesh corresponding to GLL points
            ! (mphaid app) for spectral case
            ! this cannot be used for maps (either computed online or read)
            if (.not. atm_comp_layout) then
               call moab_receive_mesh(mbaxid, mpicom_join, mpigrp_old, id_old, subname)
            endif
         !!!!  DATA ATM
         else
           ! we need to read the atm mesh on coupler, from domain file
            infile = trim(atm_mesh)
            ropts = 'PARALLEL=READ_PART;PARTITION_METHOD=SQIJ;VARIABLE=;REPARTITION;NO_CULLING'
            if (seq_comm_iamroot(CPLID)) then
               write(logunit,'(A)') subname//' loading atm domain mesh from file '//trim(atm_mesh) &
                , ' with options ' // trim(ropts)
            endif
            call moab_load_mesh(mbaxid, infile, ropts, 0, subname)
            ! right now, turn atm_pg_active to true
            atm_pg_active = .true. ! FIXME TODO
            call moab_define_global_id_tag(mbaxid, subname)
         endif

      endif  ! on coupler pes
      !  iMOAB_FreeSenderBuffers needs to be called after receiving the mesh

!!!!!!!!  ATM COMPONENT
      if (mphaid .ge. 0) then  ! we are on component atm pes
!!!!! FULL ATM
         if (trim(atm_mesh) == 'none' .and. .not. mb_scm_atm .and. .not. atm_comp_layout) then  ! full non-SCM atmosphere
            if (atm_pg_active) then! we send mesh from mhpgid app
               call moab_free_sender_buffers(mhpgid, id_join, subname)
            else
               ! we send mesh from point cloud data
               call moab_free_sender_buffers(mphaid, id_join, subname)
            endif
         endif
      endif  ! component atm pes

!!!!!  back to joint COMPONENT and CPL procs
      ! Graph between atm phys, mphaid, and atm dyn on coupler, mbaxid.
      ! Preserve the ATM physics offset invariant in one shared helper.
      ATM_PHYS_CID = cplcomp_moab_atm_phys_cid(id_old) ! 200 + 5 for atm, see line  969   ATM_PHYS = 200 + ATMID ! in
                                 !  components/cam/src/cpl/atm_comp_mct.F90
                                 !  components/data_comps/datm/src/atm_comp_mct.F90 ! line 177 !!

      ! this is not needed for migrating point cloud to point cloud !
      ! it is needed only after migrating pg2 mesh to cpupler
      call cplcomp_moab_compute_comm_graph(mphaid, mbaxid, mpicom_join, mpigrp_old, mpigrp_cplid, &
          dead_comps, ((.not. mb_scm_atm) .and. (atm_pg_active .or. dead_comps)), &
          ATM_PHYS_CID, id_join, subname, 'atm model')

      ! we can receive those tags only on coupler pes, when mbaxid exists
      ! we have to check that before we can define the tag
!!!!!! On ATM ON CPL
      if (mbaxid .ge. 0 ) then   !  coupler pes
         call moab_define_double_tag(mbaxid, trim(seq_flds_a2x_fields), subname)
         call moab_define_double_tag(mbaxid, trim(seq_flds_x2a_fields), subname)
         call moab_define_double_tag(mbaxid, trim(seq_flds_dom_fields)//":norm8wt", subname)
      endif ! coupler pes
      ! also, frac, area,  masks has to come from atm mphaid, not from domain file reader
      ! TODO:  this should be called on the joint procs, not coupler only.
      call moab_exchange_domain_tags(comp, mphaid, mbaxid, 'lat:lon:area:frac:mask', 'doma')

#ifdef MOABDEBUG
      if (MPI_COMM_NULL /= mpicom_new ) then !  we are on the coupler pes
         ! debug test
         if (atm_pg_active) then !
            outfile = 'recMeshAtmPG.h5m'//C_NULL_CHAR
         else
            outfile = 'recMeshAtm.h5m'//C_NULL_CHAR
         endif
         wopts   = ';PARALLEL=WRITE_PART'//C_NULL_CHAR
   !      write out the mesh file to disk
         ierr = iMOAB_WriteMesh(mbaxid, trim(outfile), trim(wopts))
         if (ierr .ne. 0) then
            write(logunit,*) subname,' error in writing mesh '
            call shr_sys_abort(subname//' ERROR in writing mesh ')
         endif
      endif ! coupler pes
#endif
  end subroutine cplcomp_moab_init_atm

  subroutine cplcomp_moab_init_ocn(infodata, comp, id_old, id_join, mpicom_old, mpicom_new, mpicom_join, dead_comps, partMethod, subname)

      use iMOAB, only: iMOAB_WriteMesh, iMOAB_GetMeshInfo
      use seq_infodata_mod, only: seq_infodata_type, seq_infodata_GetData

      type(seq_infodata_type), intent(in) :: infodata
      type(component_type),    intent(inout) :: comp
      integer, intent(in) :: id_old
      integer, intent(inout) :: id_join
      integer, intent(in) :: mpicom_old, mpicom_new, mpicom_join
      logical, intent(in) :: dead_comps
      integer, intent(in) :: partMethod
      character(len=*), intent(in) :: subname

      integer :: mpigrp_cplid, mpigrp_old
      integer :: ierr
      character*200 :: appname, outfile, wopts, ropts, infile
      character(CL) :: ocn_domain, ocn_gnam
      integer :: nvert(3), nvise(3), nbl(3), nsurf(3), nvisBC(3)
      logical :: single_column, scm_multcols, migrate_ocn_component_mesh, use_atm_coupler_mesh
      logical :: samegrid_clone, cloned_from_atm

      call seq_comm_getinfo(cplid ,mpigrp=mpigrp_cplid)  ! receiver group
      call seq_comm_getinfo(id_old,mpigrp=mpigrp_old)   !  component group pes

      ! Find the ocean domain file if it exists; it would normally be used for a
      ! data ocean model (ocn_prognostic false). In SCM multicolumn mode, however,
      ! the data component expands the selected surface point onto the requested
      ! SCM grid. Preserve that expanded component mesh rather than reloading the
      ! unexpanded domain file on the coupler PEs.
      call seq_infodata_GetData(infodata, ocn_domain=ocn_domain, &
           single_column=single_column, scm_multcols=scm_multcols)
      migrate_ocn_component_mesh = trim(ocn_domain) == 'none'
      use_atm_coupler_mesh = trim(ocn_domain) /= 'none' .and. (single_column .or. scm_multcols)
      mb_scm_ocn = use_atm_coupler_mesh
      call seq_infodata_GetData(infodata, ocn_gnam=ocn_gnam)
      samegrid_clone = cplcomp_moab_samegrid_clone(infodata, ocn_gnam, dead_comps)
      cloned_from_atm = .false.

!!!!!!  OCEAN COMPONENT
      if (MPI_COMM_NULL /= mpicom_old ) then ! it means we are on the component pes (ocean)
#ifdef MOABDEBUG
         !   write out the mesh file to disk, in parallel
         !    we did it here because MOABDEBUG was not propagating with FFLAGS; we should move it
         !  now to component code, because MOABDEBUG can be propagated now with CPPDEFS
         outfile = 'wholeOcn.h5m'//C_NULL_CHAR
         wopts   = 'PARALLEL=WRITE_PART'//C_NULL_CHAR
         ierr = iMOAB_WriteMesh(MPOID, outfile, wopts)
         if (ierr .ne. 0) then
            write(logunit,*) subname,' error in writing ocean mesh '
            call shr_sys_abort(subname//' ERROR in writing ocean mesh ')
         endif
#endif

         ierr  = iMOAB_GetMeshInfo ( mpoid, nvert, nvise, nbl, nsurf, nvisBC )
         if (ierr .ne. 0) then
            write(logunit,*) subname,' error in getting mesh info on ocn '
            call shr_sys_abort(subname//' ERROR in getting mesh info on ocn  ')
         endif
         comp%mbApCCid = mpoid ! ocn comp app in moab
!!!!!  FULL OCN
         if (migrate_ocn_component_mesh) then
            !  send mesh to coupler
            call moab_send_mesh(mpoid, mpicom_join, mpigrp_cplid, id_join, partMethod, subname)
            comp%mbGridType = 1 ! active ocean uses cells
            comp%mblsize = nvise(1)
!!!!!  DATA OCN
         else
            comp%mbGridType = 0 ! vertices
            comp%mblsize = nvert(1) ! vertices
         endif
      endif
!!!!!!  OCN ON CPL
      if (MPI_COMM_NULL /= mpicom_new ) then !  we are on the coupler pes
         appname = "COUPLE_MPASO"
         ! migrated mesh gets another app id, moab ocean to coupler (mbox)
         call moab_register_app(appname, mpicom_new, id_join, mboxid, subname)
 !!!!! FULL OCN
         if (migrate_ocn_component_mesh) then
            call moab_receive_mesh(mboxid, mpicom_join, mpigrp_old, id_old, subname)
 !!!!! SCM DATA OCN
         else if (use_atm_coupler_mesh) then
            ! Point clouds contain no elements for iMOAB_SendMesh to migrate.
            ! Build an independent point cloud from the complete DP atmosphere
            ! grid, preserving a distinct ocean communication context.
            call cplcomp_moab_clone_point_cloud(mbaxid, mboxid, subname)
            if (seq_comm_iamroot(CPLID)) then
               write(logunit,*) subname, 'SCM DOCN uses atmospheric coupler mesh'
            endif
 !!!!! DATA OCN
         else
            ! same grid as atm: copy the atm coupler mesh, keeping its layout
            if (samegrid_clone) then
               call cplcomp_moab_clone_fv_mesh(mbaxid, mboxid, mpicom_new, subname, cloned_from_atm)
            endif
            if (cloned_from_atm) then
               if (seq_comm_iamroot(CPLID)) then
                  write(logunit,'(A)') subname//' ocn coupler mesh copied from atm coupler mesh (same grid '// &
                       trim(ocn_gnam)//')'
               endif
            else
           ! we need to read the ocean mesh on coupler, from domain file
            infile = trim(ocn_domain)
            ropts = 'PARALLEL=READ_PART;PARTITION_METHOD=SQIJ;VARIABLE=;NO_CULLING;REPARTITION'
            if (seq_comm_iamroot(CPLID)) then
               write(logunit,'(A)') subname//' loading ocn domain mesh from file '//trim(infile) &
                , ' with options ' // trim(ropts)
            endif
            call moab_load_mesh(mboxid, infile, ropts, 0, subname)
            call moab_define_global_id_tag(mboxid, subname)
            endif
         endif  ! end of defining couplers copy of ocean mesh
 !!!! Still on OCN ON CPL
         call moab_define_double_tag(mboxid, trim(seq_flds_o2x_fields), subname)
         call moab_define_double_tag(mboxid, trim(seq_flds_x2o_fields), subname)
         call moab_define_double_tag(mboxid, trim(seq_flds_dom_fields)//":norm8wt", subname)

#ifdef MOABDEBUG
   !      debug test
         outfile = 'recMeshOcn.h5m'//C_NULL_CHAR
         wopts   = ';PARALLEL=WRITE_PART'//C_NULL_CHAR !
   !      write out the mesh file to disk
         ierr = iMOAB_WriteMesh(mboxid, trim(outfile), trim(wopts))
         if (ierr .ne. 0) then
            write(logunit,*) subname,' error in writing ocean mesh coupler '
            call shr_sys_abort(subname//' ERROR in writing ocean mesh coupler ')
         endif
#endif
      endif
!!!!!!  OCEAN COMPONENT
      if (mpoid .ge. 0) then  ! we are on component ocn pes
         if (migrate_ocn_component_mesh) then
            call moab_free_sender_buffers(mpoid, id_join, subname)
         endif
      endif
      ! in case of domain read, we need to compute the comm graph
!!!!!! on joint OCN and CPL procs
  !!!!! DATA OCN
      if (use_atm_coupler_mesh) then
         ! SCM and multicolumn DP runs use a data ocean whose component-side
         ! representation (mpoid) is a point cloud. The coupler-side ocean
         ! point cloud (mboxid) was cloned from the complete atmospheric
         ! coupler mesh above because an element-free point cloud cannot be
         ! migrated with iMOAB_SendMesh. Build the communication graph here
         ! by matching GLOBAL_IDs so DOCN fields and domain data can be sent
         ! from mpoid to the independently registered mboxid application.
         call cplcomp_moab_compute_comm_graph(mpoid, mboxid, mpicom_join, mpigrp_old, mpigrp_cplid, &
            .false., .false., id_old, id_join, subname, 'SCM data ocn model')
      else if (trim(ocn_domain) /= 'none') then
         ! we are now on joint pes, compute comm graph between data ocn and coupler model ocn
         call cplcomp_moab_compute_comm_graph(mpoid, mboxid, mpicom_join, mpigrp_old, mpigrp_cplid, &
            dead_comps, .true., id_old, id_join, subname, 'data ocn model')
      endif
      ! The communication graph does not populate the coupler-side domain
      ! tags. Transfer them explicitly, just as the land SCM path does.
      call moab_exchange_domain_tags(comp, mpoid, mboxid, 'lat:lon:area:frac:mask', 'domo')
      if (cloned_from_atm .and. mboxid >= 0) then
         call cplcomp_moab_check_clone_coords(mbaxid, mboxid, 'ocn', subname)
      endif

!!!!!!!!! OCEAN 2nd COPY (mbofxid) -- ALIAS of mboxid (robust fix)
      ! mbofxid shares mboxid's MOAB app / mesh / local ordering instead of being an
      ! independent second load. Two independent LoadMesh (data ocn) or send/receive
      ! (full ocn) calls do NOT guarantee identical local (handle) ordering: each rank
      ! owns the same ocean cells but in a different order, which scattered every by-index
      ! mboxid<->mbofxid transfer (atm-ocn flux xao, ofrac, domain copy, albedo, budget
      ! diagnostics) whenever the PE layout changed (PEM/ERP). Sharing one mesh makes all
      ! by-index access correct by construction, for both data and active ocean.
      !
      ! The single field that lived on BOTH o2x and xao states, So_fswpen, is renamed to
      ! So_fswpen_ao on the xao side (seq_flds_mod) so the two do not collide on the shared
      ! mesh. The xao->atm second-hop map reuses mboxid's o2x->atm comm graph (prep_atm_mod);
      ! no separate app id / context offset is needed for mbofxid any more.
      if (MPI_COMM_NULL /= mpicom_new ) then !  we are on the coupler pes
         mbofxid = mboxid
      endif
#ifdef MOABDEBUG
   if (mbofxid >= 0) then
      outfile = 'recMeshOcnF.h5m'//C_NULL_CHAR
      wopts   = ';PARALLEL=WRITE_PART'//C_NULL_CHAR !
   !  write out the mesh file to disk
      ierr = iMOAB_WriteMesh(mbofxid, trim(outfile), trim(wopts))
      if (ierr .ne. 0) then
          write(logunit,*) subname,' error in writing ocean mesh coupler '
          call shr_sys_abort(subname//' ERROR in writing ocean mesh coupler ')
      endif
   endif
#endif

  end subroutine cplcomp_moab_init_ocn

  subroutine cplcomp_moab_init_lnd(infodata, comp, id_old, id_join, mpicom_old, mpicom_new, mpicom_join, dead_comps, partMethod, subname)

      use iMOAB, only: iMOAB_WriteMesh, iMOAB_GetMeshInfo, iMOAB_SetDoubleTagStorage
      use seq_infodata_mod, only: seq_infodata_type, seq_infodata_GetData

      type(seq_infodata_type), intent(in) :: infodata
      type(component_type),    intent(inout) :: comp
      integer, intent(in) :: id_old, id_join
      integer, intent(in) :: mpicom_old, mpicom_new, mpicom_join
      logical, intent(in) :: dead_comps
      integer, intent(in) :: partMethod
      character(len=*), intent(in) :: subname

      integer :: mpigrp_cplid, mpigrp_old
      integer :: ierr, nghlay
      character*200 :: appname, outfile, wopts, ropts
      character(CL) :: lnd_domain
      integer :: ent_type
      character(CXX) :: tagname, newlist
      integer :: nvert(3), nvise(3), nbl(3), nsurf(3), nvisBC(3)
      logical :: rof_present, lnd_prognostic, single_column, scm_multcols
      real(r8), allocatable :: tagValues(:)
      integer :: arrsize, nfields
      type(mct_list) :: temp_list
      character(CL) :: lnd_gnam
      logical :: samegrid_clone, cloned_from_atm
      logical, allocatable :: is_land(:)
      integer :: ilocal, iglobal

      call seq_comm_getinfo(cplid ,mpigrp=mpigrp_cplid)  ! receiver group
      call seq_comm_getinfo(id_old,mpigrp=mpigrp_old)   !  component group pes
      call seq_infodata_GetData(infodata,rof_present=rof_present, lnd_prognostic=lnd_prognostic)
      call seq_infodata_GetData(infodata,single_column=single_column, &
	 scm_multcols=scm_multcols)
      if (single_column .or. scm_multcols) then
         ! SCM land uses migrated mesh; do not read from domain file.
         mb_scm_land = .true.
      endif
      call seq_infodata_GetData(infodata,lnd_domain=lnd_domain)

      if (MPI_COMM_NULL /= mpicom_new ) then !  we are on the coupler pes
         appname = "COUPLE_LAND"
         ! migrated mesh gets another app id, moab land to coupler (mblx)
         call moab_register_app(appname, mpicom_new, id_join, mblxid, subname)
      endif

      if (mb_scm_land .or. dead_comps) then
          !  change : send the point cloud land mesh (1 point usually)
          !     when mb_scm_land
         if (MPI_COMM_NULL /= mpicom_old ) then ! it means we are on the component pes (land)
            !  send mesh to coupler then
            call moab_send_mesh(mlnid, mpicom_join, mpigrp_cplid, id_join, partMethod, subname)
         endif
         if (MPI_COMM_NULL /= mpicom_new ) then !  we are on the coupler pes
            call moab_receive_mesh(mblxid, mpicom_join, mpigrp_old, id_old, subname)
         endif
         if (MPI_COMM_NULL /= mpicom_old) then  ! we are on component lnd pes again, release buffers
            call moab_free_sender_buffers(mlnid, id_join, subname)
        endif
      else
         ! same grid as atm: the land coupler mesh is the subset of the atm
         ! coupler mesh held by the land component, with the atm distribution
         call seq_infodata_GetData(infodata, lnd_gnam=lnd_gnam)
         samegrid_clone = cplcomp_moab_samegrid_clone(infodata, lnd_gnam, dead_comps)
         ! atm_pg_active and mb_scm_atm are set only on atm and coupler tasks.  Land tasks
         ! that are neither take the decision of the coupler, since marking is collective.
         ilocal = 0
         if (MPI_COMM_NULL /= mpicom_new .and. samegrid_clone) ilocal = 1
         call shr_mpi_max(ilocal, iglobal, mpicom_join, subname, all=.true.)
         samegrid_clone = (iglobal == 1)
         cloned_from_atm = .false.
         if (samegrid_clone) then
            call cplcomp_moab_mark_land_cells(mlnid, mbaxid, mpicom_join, mpigrp_old, mpigrp_cplid, &
                 id_old, subname, is_land)
            if (MPI_COMM_NULL /= mpicom_new) then
               call cplcomp_moab_clone_fv_mesh(mbaxid, mblxid, mpicom_new, subname, cloned_from_atm, keep=is_land)
               if (seq_comm_iamroot(CPLID) .and. cloned_from_atm) then
                  write(logunit,'(A)') subname//' lnd coupler mesh is the land subset of the atm coupler mesh'// &
                       ' (same grid '//trim(lnd_gnam)//')'
               endif
            endif
            deallocate(is_land)
         endif
         ! Coupler side only: read land mesh from domain file
         if (MPI_COMM_NULL /= mpicom_new .and. .not. cloned_from_atm) then !  we are on the coupler pes
               ! do not cull in case of data land, like all other data models
               ! for regular land model, cull, because the lnd component culls too
               if (lnd_prognostic) then
                  ropts = 'PARALLEL=READ_PART;PARTITION_METHOD=SQIJ;VARIABLE=;REPARTITION'
               else
                  ropts = 'PARALLEL=READ_PART;PARTITION_METHOD=SQIJ;VARIABLE=;REPARTITION;NO_CULLING'
               endif
               outfile = trim(lnd_domain)
               nghlay = 0 ! no ghost layers
               if (seq_comm_iamroot(CPLID) ) then
                  write(logunit, *) "loading land domain file from file: ", trim(lnd_domain), &
                  " with options: ", trim(ropts)
               endif
               call moab_load_mesh(mblxid, outfile, ropts, nghlay, subname)
         endif ! end of coupler pes
      endif ! end of mb_scm_land check

      if (MPI_COMM_NULL /= mpicom_new ) then !  we are on the coupler pes
         call moab_define_global_id_tag(mblxid, subname)
         call moab_define_double_tag(mblxid, trim(seq_flds_l2x_fields), subname)
         call moab_define_double_tag(mblxid, trim(seq_flds_x2l_fields), subname)

         if (.not.rof_present) then  ! need to zero out some Flrr fields
            call shr_string_listIntersect(seq_flds_x2l_fields,seq_flds_r2x_fluxes,newlist)
            call mct_list_init(temp_list, newlist)
            nfields=mct_list_nitem (temp_list)
            if (nfields > 0) then
              ierr  = iMOAB_GetMeshInfo ( mblxid, nvert, nvise, nbl, nsurf, nvisBC )
              if (mb_scm_land) then
                 arrsize = nvert(1)*nfields
                 ent_type = 0 ! vertex
              else
                 arrsize = nvise(1)*nfields
                 ent_type = 1 ! cell
              endif
              allocate(tagValues(arrsize))
              tagValues = 0.0_r8
              ierr = iMOAB_SetDoubleTagStorage ( mblxid, trim(newlist)//C_NULL_CHAR, arrsize, ent_type, tagValues)
              if (ierr .ne. 0) then
                 write(logunit,*) subname,' error in zeroing Flrr tags on land', ierr
                 call shr_sys_abort(subname//' ERROR in zeroing Flrr tags land')
              endif
              deallocate(tagValues)
            endif
         endif

         call moab_define_double_tag(mblxid, trim(seq_flds_dom_fields)//":norm8wt", subname)

      endif ! end of coupler pes

      if (mlnid >= 0) then
         ierr  = iMOAB_GetMeshInfo ( mlnid, nvert, nvise, nbl, nsurf, nvisBC )
         if (ierr .ne. 0) then
            write(logunit,*) subname,' error in getting mesh info for lnd on coupler '
            call shr_sys_abort(subname//' ERROR in getting mesh info for lnd on coupler ')
         endif
         comp%mbApCCid = mlnid ! land
         if (dead_comps) then
            comp%mbGridType = 1 ! dead comps create full mesh
            comp%mblsize = nvise(1) ! cells
         else
            comp%mbGridType = 0 ! 0 or 1, pc or cells
            comp%mblsize = nvert(1) ! vertices
         endif
      endif
      if ( .not. mb_scm_land ) then
         ! compute comm graph for tag exchange between land component and coupler
         call cplcomp_moab_compute_comm_graph(mlnid, mblxid, mpicom_join, mpigrp_old, mpigrp_cplid, &
            dead_comps, .true., id_old, id_join, subname, 'lnd model')
      endif
      call moab_exchange_domain_tags(comp, mlnid, mblxid, 'lat:lon:area:frac:mask', 'doml')

#ifdef MOABDEBUG
      if (mblxid >= 0) then ! coupler pes only
         outfile = 'recMeshLand.h5m'//C_NULL_CHAR
         wopts   = ';PARALLEL=WRITE_PART'//C_NULL_CHAR !
   !       write out the mesh file to disk
         ierr = iMOAB_WriteMesh(mblxid, trim(outfile), trim(wopts))
         if (ierr .ne. 0) then
            write(logunit,*) subname,' error in writing land coupler mesh'
            call shr_sys_abort(subname//' ERROR in writing land coupler mesh')
         endif
      endif
#endif

  end subroutine cplcomp_moab_init_lnd

  subroutine cplcomp_moab_init_ice(infodata, comp, id_old, id_join, mpicom_old, mpicom_new, mpicom_join, dead_comps, partMethod, subname)

      use iMOAB, only: iMOAB_WriteMesh, iMOAB_GetMeshInfo
      use seq_infodata_mod, only: seq_infodata_type, seq_infodata_GetData

      type(seq_infodata_type), intent(in) :: infodata
      type(component_type),    intent(inout) :: comp
      integer, intent(in) :: id_old, id_join
      integer, intent(in) :: mpicom_old, mpicom_new, mpicom_join
      logical, intent(in) :: dead_comps
      integer, intent(in) :: partMethod
      character(len=*), intent(in) :: subname

      integer :: mpigrp_cplid, mpigrp_old
      integer :: ierr
      character*200 :: appname, outfile, wopts, ropts, infile
      character(CL) :: ice_domain, ice_gnam
      integer :: nvert(3), nvise(3), nbl(3), nsurf(3), nvisBC(3)
      logical :: single_column, scm_multcols, migrate_ice_component_mesh, use_atm_coupler_mesh
      logical :: samegrid_clone, cloned_from_atm

      call seq_comm_getinfo(cplid ,mpigrp=mpigrp_cplid)  ! receiver group
      call seq_comm_getinfo(id_old,mpigrp=mpigrp_old)   !  component group pes
      ! As for the data ocean, SCM multicolumn mode expands the selected
      ! surface point on the component PEs. Migrate that expanded mesh instead
      ! of reloading the unexpanded domain file on the coupler PEs.
      call seq_infodata_GetData(infodata, ice_domain=ice_domain, &
           single_column=single_column, scm_multcols=scm_multcols)
      migrate_ice_component_mesh = trim(ice_domain) == 'none'
      use_atm_coupler_mesh = trim(ice_domain) /= 'none' .and. (single_column .or. scm_multcols)
      mb_scm_ice = use_atm_coupler_mesh
      call seq_infodata_GetData(infodata, ice_gnam=ice_gnam)
      samegrid_clone = cplcomp_moab_samegrid_clone(infodata, ice_gnam, dead_comps)
      cloned_from_atm = .false.
      if (MPI_COMM_NULL /= mpicom_old ) then ! it means we are on the component p
#ifdef MOABDEBUG
         outfile = 'wholeSeaIce.h5m'//C_NULL_CHAR
         wopts   = 'PARALLEL=WRITE_PART'//C_NULL_CHAR
         ierr = iMOAB_WriteMesh(MPSIID, outfile, wopts)
         if (ierr .ne. 0) then
            write(logunit,*) subname,' error in writing sea-ice'
            call shr_sys_abort(subname//' ERROR in writing sea-ice')
         endif
#endif
! start copy from ocean code
         if (MPSIID >= 0) then
            ierr  = iMOAB_GetMeshInfo ( MPSIID, nvert, nvise, nbl, nsurf, nvisBC )
            comp%mbApCCid = MPSIID ! ice imoab app id
         endif
         if (migrate_ice_component_mesh) then ! regular element-based ice model
            if (dead_comps) then
               comp%mbGridType = 1 ! dead comps create full mesh
               comp%mblsize = nvise(1) ! cells
            else
               comp%mbGridType = 1
               comp%mblsize = nvise(1)
            endif
            !  send sea ice mesh to coupler
            call moab_send_mesh(MPSIID, mpicom_join, mpigrp_cplid, id_join, partMethod, subname)
         else
            ! we could be using cice model
            comp%mbGridType = 0 ! 0 or 1, pc or cells
            comp%mblsize = nvert(1) ! vertices
         endif
      endif
      if (MPI_COMM_NULL /= mpicom_new ) then !  we are on the coupler pes
         appname = "COUPLE_MPASSI"
         ! migrated mesh gets another app id, moab moab sea ice to coupler (mbix)
         call moab_register_app(appname, mpicom_new, id_join, mbixid, subname)
         if (migrate_ice_component_mesh) then ! regular element-based ice model
            call moab_receive_mesh(mbixid, mpicom_join, mpigrp_old, id_old, subname)
         else if (use_atm_coupler_mesh) then
            call cplcomp_moab_clone_point_cloud(mbaxid, mbixid, subname)
            if (seq_comm_iamroot(CPLID)) then
               write(logunit,*) subname, 'SCM CICE uses atmospheric coupler mesh'
            endif
         else
            ! same grid as atm: copy the atm coupler mesh, keeping its layout
            if (samegrid_clone) then
               call cplcomp_moab_clone_fv_mesh(mbaxid, mbixid, mpicom_new, subname, cloned_from_atm)
            endif
            if (cloned_from_atm) then
               if (seq_comm_iamroot(CPLID)) then
                  write(logunit,'(A)') subname//' ice coupler mesh copied from atm coupler mesh (same grid '// &
                       trim(ice_gnam)//')'
               endif
            else
            ! we need to read the mesh ice (domain file)
            ! we could be using cice model or data sea ice; in both cases ice_domain should be non-empty
            ropts = 'PARALLEL=READ_PART;PARTITION_METHOD=SQIJ;VARIABLE=;NO_CULLING;REPARTITION'
            infile = trim(ice_domain)
            if (seq_comm_iamroot(CPLID)) then
               write(logunit,'(A)') subname//' loading ice domain mesh from file '//trim(infile) &
                 , ' with options '//trim(ropts)
            endif
            call moab_load_mesh(mbixid, infile, ropts, 0, subname)
            call moab_define_global_id_tag(mbixid, subname)
            endif
         endif ! end data ice

         call moab_define_double_tag(mbixid, trim(seq_flds_i2x_fields), subname)
         call moab_define_double_tag(mbixid, trim(seq_flds_x2i_fields), subname)
         call moab_define_double_tag(mbixid, trim(seq_flds_dom_fields)//":norm8wt", subname)
         call moab_define_double_tag(mbixid, trim(seq_flds_a2x_fields), subname)
         call moab_define_double_tag(mbixid, trim(seq_flds_r2x_fields), subname)

      endif

      if (MPSIID .ge. 0 .and. migrate_ice_component_mesh) then  ! we are on component sea ice pes
          call moab_free_sender_buffers(MPSIID, id_join, subname)
      endif

     ! in case of ice domain read, we need to compute the comm graph
     if (use_atm_coupler_mesh) then
         call cplcomp_moab_compute_comm_graph(MPSIID, mbixid, mpicom_join, mpigrp_old, mpigrp_cplid, &
            .false., .false., id_old, id_join, subname, 'SCM ice model')
     else if (trim(ice_domain) /= 'none') then
         ! we are now on joint pes, compute comm graph between data ice and coupler model ice
         call cplcomp_moab_compute_comm_graph(MPSIID, mbixid, mpicom_join, mpigrp_old, mpigrp_cplid, &
            dead_comps, .true., id_old, id_join, subname, 'data ice model')
      endif
      ! Mesh migration does not copy the initialized domain-tag values.
      call moab_exchange_domain_tags(comp, MPSIID, mbixid, 'lat:lon:area:frac:mask', 'domi')
      if (cloned_from_atm .and. mbixid >= 0) then
         call cplcomp_moab_check_clone_coords(mbaxid, mbixid, 'ice', subname)
      endif
#ifdef MOABDEBUG
      if (mbixid >= 0) then ! coupler pes only
!      debug test
         outfile = 'recMeshSeaIce.h5m'//C_NULL_CHAR
         wopts   = ';PARALLEL=WRITE_PART'//C_NULL_CHAR !
!      write out the mesh file to disk
         ierr = iMOAB_WriteMesh(mbixid, trim(outfile), trim(wopts))
         if (ierr .ne. 0) then
             write(logunit,*) subname,' error in writing sea ice mesh on coupler '
             call shr_sys_abort(subname//' ERROR in writing sea ice mesh on coupler ')
         endif
      endif
#endif

  end subroutine cplcomp_moab_init_ice

  subroutine cplcomp_moab_init_glc(infodata, comp, id_old, id_join, mpicom_old, mpicom_new, mpicom_join, dead_comps, partMethod, subname)

      ! Migrate the MALI (land ice) MOAB mesh from glc component pes to the
      ! coupler pes, and define the coupling field tags on the coupler side.
      ! There is no data-glc variant; the glc mesh is always a real MPAS mesh
      ! created on the component pes by init_moab_mpas.

      use iMOAB, only: iMOAB_WriteMesh, iMOAB_GetMeshInfo
      use seq_infodata_mod, only: seq_infodata_type

      type(seq_infodata_type), intent(in) :: infodata
      type(component_type),    intent(inout) :: comp
      integer, intent(in) :: id_old, id_join
      integer, intent(in) :: mpicom_old, mpicom_new, mpicom_join
      logical, intent(in) :: dead_comps
      integer, intent(in) :: partMethod
      character(len=*), intent(in) :: subname

      integer :: mpigrp_cplid, mpigrp_old
      integer :: ierr
      character*200 :: appname, outfile, wopts
      integer :: nvert(3), nvise(3), nbl(3), nsurf(3), nvisBC(3)

      call seq_comm_getinfo(cplid ,mpigrp=mpigrp_cplid)  ! receiver group
      call seq_comm_getinfo(id_old,mpigrp=mpigrp_old)   !  component group pes
      if (MPI_COMM_NULL /= mpicom_old ) then ! it means we are on the component pes
#ifdef MOABDEBUG
         outfile = 'wholeGlc.h5m'//C_NULL_CHAR
         wopts   = 'PARALLEL=WRITE_PART'//C_NULL_CHAR
         ierr = iMOAB_WriteMesh(mbglid, outfile, wopts)
         if (ierr .ne. 0) then
            write(logunit,*) subname,' error in writing glc mesh'
            call shr_sys_abort(subname//' ERROR in writing glc mesh')
         endif
#endif
         if (mbglid >= 0) then
            ierr  = iMOAB_GetMeshInfo ( mbglid, nvert, nvise, nbl, nsurf, nvisBC )
            comp%mbApCCid = mbglid ! glc imoab app id
            comp%mbGridType = 1 ! 0 or 1, pc or cells
            comp%mblsize = nvise(1) ! cells
         endif
         !  send glc mesh to coupler
         call moab_send_mesh(mbglid, mpicom_join, mpigrp_cplid, id_join, partMethod, subname)
      endif
      if (MPI_COMM_NULL /= mpicom_new ) then !  we are on the coupler pes
         appname = "COUPLE_MPASLNDICE"
         ! migrated mesh gets another app id, moab glc to coupler (mbgxid)
         call moab_register_app(appname, mpicom_new, id_join, mbgxid, subname)
         call moab_receive_mesh(mbgxid, mpicom_join, mpigrp_old, id_old, subname)

         call moab_define_double_tag(mbgxid, trim(seq_flds_g2x_fields), subname)
         call moab_define_double_tag(mbgxid, trim(seq_flds_x2g_fields), subname)
         call moab_define_double_tag(mbgxid, trim(seq_flds_dom_fields)//":norm8wt", subname)
      endif

      if (mbglid .ge. 0) then  ! we are on component glc pes
          call moab_free_sender_buffers(mbglid, id_join, subname)
      endif

      ! transport the domain tags to the coupler side, and set aream = area there
      ! as a fallback; when land is present, glc aream is overwritten later from the
      ! lnd2glc map file area_b (prep_glc_init), matching the mct driver behavior
      call moab_exchange_domain_tags(comp, mbglid, mbgxid, 'lat:lon:area:frac:mask', 'domg')

#ifdef MOABDEBUG
      if (mbgxid >= 0) then ! coupler pes only
!      debug test
         outfile = 'recLndIce.h5m'//C_NULL_CHAR
         wopts   = ';PARALLEL=WRITE_PART'//C_NULL_CHAR !
!      write out the mesh file to disk
         ierr = iMOAB_WriteMesh(mbgxid, trim(outfile), trim(wopts))
         if (ierr .ne. 0) then
             write(logunit,*) subname,' error in writing glc mesh on coupler '
             call shr_sys_abort(subname//' ERROR in writing glc mesh on coupler ')
         endif
      endif
#endif

  end subroutine cplcomp_moab_init_glc

  subroutine cplcomp_moab_pick_load_options(filename, ropts, ierr)
      ! Inspect filename's netCDF contents and choose MOAB load options that match
      ! the file's grid format. MOAB's parallel readers couple format to partition
      ! method: NCHelperScrip handles SCRIP files and supports RCBZOLTAN; NCHelperDomain
      ! handles CESM domain files (xc/yc/xv/yv) and supports only SQIJ-family partitions.
      !
      ! Detection (in order):
      !   - 'grid_size' dimension present                 => SCRIP (structured or unstructured)
      !   - 'xc' or 'yc' variable, or 'ni'+'nj' dims      => CESM domain
      !     (variable names xc/yc/lon/lat vary across files, but the ni/nj dim pair
      !     is the canonical CESM/CIME domain-file layout that NCHelperDomain expects)
      ! Returns ierr /= 0 for unrecognized formats; caller decides whether to abort.
      use pio,          only: file_desc_t, iosystem_desc_t, &
                              pio_openfile, pio_closefile, pio_nowrite, &
                              pio_inq_dimid, pio_inq_varid, pio_seterrorhandling, &
                              PIO_BCAST_ERROR, PIO_INTERNAL_ERROR, PIO_NOERR
      use shr_pio_mod,  only: shr_pio_getiosys, shr_pio_getiotype

      character(len=*), intent(in)  :: filename
      character(len=*), intent(out) :: ropts
      integer,          intent(out) :: ierr

      type(file_desc_t) :: pioid
      type(iosystem_desc_t), pointer :: iosys
      integer :: rcode, iotype, dimid_grid_size, dimid_ni, dimid_nj, varid_xc, varid_yc
      logical :: is_scrip, is_cesm_domain
      logical :: has_ni, has_nj, has_xc, has_yc

      ierr = 0
      is_scrip = .false.
      is_cesm_domain = .false.

      iosys  => shr_pio_getiosys(CPLID)
      iotype =  shr_pio_getiotype(CPLID)
      rcode = pio_openfile(iosys, pioid, iotype, trim(filename), pio_nowrite)
      if (rcode /= PIO_NOERR) then
         ierr = 1
         return
      endif

      call pio_seterrorhandling(pioid, PIO_BCAST_ERROR)

      ! SCRIP marker: 'grid_size' dimension
      rcode = pio_inq_dimid(pioid, 'grid_size', dimid_grid_size)
      if (rcode == PIO_NOERR) then
         is_scrip = .true.
      else
         ! CESM domain markers: any of xc, yc variables OR ni+nj dimension pair
         has_xc = (pio_inq_varid(pioid, 'xc', varid_xc) == PIO_NOERR)
         has_yc = (pio_inq_varid(pioid, 'yc', varid_yc) == PIO_NOERR)
         has_ni = (pio_inq_dimid(pioid, 'ni', dimid_ni) == PIO_NOERR)
         has_nj = (pio_inq_dimid(pioid, 'nj', dimid_nj) == PIO_NOERR)
         if (has_xc .or. has_yc .or. (has_ni .and. has_nj)) is_cesm_domain = .true.
      endif

      call pio_seterrorhandling(pioid, PIO_INTERNAL_ERROR)
      call pio_closefile(pioid)

      if (is_scrip) then
         ropts = 'PARALLEL=READ_PART;PARTITION_METHOD=RCBZOLTAN'
      else if (is_cesm_domain) then
         ropts = 'PARALLEL=READ_PART;PARTITION_METHOD=SQIJ;VARIABLE=;REPARTITION;NO_CULLING'
      else
         ierr = 2
      endif
  end subroutine cplcomp_moab_pick_load_options

  subroutine cplcomp_moab_init_rof(infodata, comp, id_old, id_join, mpicom_old, mpicom_new, mpicom_join, dead_comps, partMethod, subname)

      use iMOAB, only: iMOAB_WriteMesh, iMOAB_GetMeshInfo
      use seq_infodata_mod, only: seq_infodata_type, seq_infodata_GetData

      type(seq_infodata_type), intent(in) :: infodata
      type(component_type),    intent(inout) :: comp
      integer, intent(in) :: id_old, id_join
      integer, intent(in) :: mpicom_old, mpicom_new, mpicom_join
      logical, intent(in) :: dead_comps
      integer, intent(in) :: partMethod
      character(len=*), intent(in) :: subname

      integer :: mpigrp_cplid, mpigrp_old
      integer :: ierr, nghlay
      character*200 :: appname, outfile, wopts, ropts
      character(CL) :: rtm_mesh, rof_domain
      integer :: nvert(3), nvise(3), nbl(3), nsurf(3), nvisBC(3)

      call seq_comm_getinfo(cplid ,mpigrp=mpigrp_cplid)  ! receiver group
      call seq_comm_getinfo(id_old,mpigrp=mpigrp_old)   !  component group pes
      call seq_infodata_GetData(infodata,rof_domain=rof_domain,rof_mesh=rtm_mesh)

      ! Component side: send mesh to coupler (BEFORE coupler registers and receives)
      if (mrofid >= 0) then  ! component pes
         ierr  = iMOAB_GetMeshInfo ( mrofid, nvert, nvise, nbl, nsurf, nvisBC )
         comp%mbApCCid = mrofid !
         if (dead_comps) then
            comp%mbGridType = 1 ! dead comps create full mesh
            comp%mblsize = nvise(1) ! cells
         else
            comp%mbGridType = 0 ! 0 or 1, pc or cells
            comp%mblsize = nvert(1) ! vertices
         endif
      endif

      if (dead_comps) then ! full river model
         if (MPI_COMM_NULL /= mpicom_old .and. mrofid >= 0) then ! component pes, send mesh to coupler
            call moab_send_mesh(mrofid, mpicom_join, mpigrp_cplid, id_join, partMethod, subname)
         endif ! component pes
      endif

      ! Coupler side: register application and receive/load mesh
      if (MPI_COMM_NULL /= mpicom_new ) then !  we are on the coupler pes
         appname = "COUPLE_MROF"
         call moab_register_app(appname, mpicom_new, id_join, mbrxid, subname)

         if (dead_comps) then
            ! migrated mesh gets another app id, moab rof to coupler (mbrx)
            ! Receive mesh from river component
            call moab_receive_mesh(mbrxid, mpicom_join, mpigrp_old, id_old, subname)
         else
            ! we will read the mesh from domain file
            ! first check if we already have elements in mbrxid
            ierr  = iMOAB_GetMeshInfo ( mbrxid, nvert, nvise, nbl, nsurf, nvisBC )
            if (ierr .ne. 0) then
               write(logunit,*) subname,' error in getting mesh info on ROF coupler '
               call shr_sys_abort(subname//' ERROR in getting mesh info on ROF coupler  ')
            endif
            if (nvert(3) .eq. 0) then
               ! load mesh from scrip file passed from river model, if domain file is not available
               call seq_infodata_GetData(infodata,rof_mesh=rtm_mesh,rof_domain=rof_domain)
               if ( trim(rof_domain) == 'none' ) then
                  outfile = trim(rtm_mesh)
               else
                  outfile = trim(rof_domain)
               endif
               ! Pick MOAB load options based on actual file format. MOSART's frivinp_mesh
               ! may be either a SCRIP-format mesh (structured or unstructured, handled by
               ! NCHelperScrip with RCBZOLTAN) or a CESM domain file (xc/yc/xv/yv, handled
               ! by NCHelperDomain with SQIJ-family partitions). The two readers don't share
               ! partition-method support, so the right options depend on the file format.
               call cplcomp_moab_pick_load_options(trim(outfile), ropts, ierr)
               if (ierr /= 0) then
                  write(logunit,*) subname,' cannot determine MOAB load options for ', trim(outfile)
                  call shr_sys_abort(subname//' ERROR: unrecognized ROF mesh file format: '//trim(outfile))
               endif
               nghlay = 0 ! no ghost layers
               if (seq_comm_iamroot(CPLID)) then
                  write(logunit,'(A)') subname//' loading rof from file '//trim(outfile) &
                     , ' with options ', trim(ropts)
               endif
               call moab_load_mesh(mbrxid, outfile, ropts, nghlay, subname)
            endif ! end of reading rof mesh from file

         end if ! end of dead_comps check

         call moab_define_global_id_tag(mbrxid, subname)

         call moab_define_double_tag(mbrxid, trim(seq_flds_r2x_fields), subname)
         call moab_define_double_tag(mbrxid, trim(seq_flds_x2r_fields), subname)
         call moab_define_double_tag(mbrxid, trim(seq_flds_dom_fields)//":norm8wt", subname)

      endif  ! coupler pes

      ! Free buffers on component side after send completes
      if (mrofid >= 0 .and. dead_comps) then
         call moab_free_sender_buffers(mrofid, id_join, subname)
      endif

      ! we are now on joint pes, compute comm graph between rof and coupler model
      ! typeA=3 for dead comps (full mesh), typeA=2 for regular rof (point cloud)
      ! typeB=3 always: coupler always has full mesh (loaded from file or received from dead comp)
      call cplcomp_moab_compute_comm_graph(mrofid, mbrxid, mpicom_join, mpigrp_old, mpigrp_cplid, &
         dead_comps, .true., id_old, id_join, subname, 'rof model')

      ! initialize aream from area; it may have different values in the end, or reset again
      call moab_exchange_domain_tags(comp, mrofid, mbrxid, 'area:lon:lat:frac:mask', 'domr')
#ifdef MOABDEBUG
      if (mbrxid >= 0) then
         outfile = 'recMeshRof.h5m'//C_NULL_CHAR
         wopts   = ';PARALLEL=WRITE_PART'//C_NULL_CHAR !
!         write out the mesh file to disk
         ierr = iMOAB_WriteMesh(mbrxid, trim(outfile), trim(wopts))
         if (ierr .ne. 0) then
           write(logunit,*) subname,' error in writing rof mesh on coupler '
            call shr_sys_abort(subname//' ERROR in writing rof mesh on coupler ')
         endif
      endif
#endif

  end subroutine cplcomp_moab_init_rof

   subroutine cplcomp_moab_Init(infodata,comp)

      ! This routine initializes iMOAB applications for each component,
      !  dispatching to component-specific helpers for mesh migration,
      !  tag setup, and comm-graph construction on coupler/component PEs.

      !-----------------------------------------------------
      !
      use seq_infodata_mod
      use shr_moab_mod
      !
      type(seq_infodata_type) ,  intent(in) :: infodata
      type(component_type), intent(inout) :: comp

      !
      ! Local Variables
      !
      integer                  :: mpicom_old
      integer                  :: mpicom_new
      integer                  :: mpicom_join
      integer                  :: ID_old
      integer                  :: ID_new
      integer                  :: ID_join

      character(len=*),parameter :: subname = "(cplcomp_moab_Init) "

      integer                  :: maxMH, maxMPO, maxMLID, maxMSID, maxMRID, maxMGID
      integer                  :: partMethod
      logical                  :: dead_comps

   !-----------------------------------------------------

      id_new  = CPLID
      id_old  = comp%compid
      id_join = comp%cplcompid

      partMethod = 2 ! RCB partitioning (requires MOAB_HAVE_ZOLTAN)

      call seq_comm_getinfo(ID_old ,mpicom=mpicom_old)
      call seq_comm_getinfo(ID_new ,mpicom=mpicom_new)
      call seq_comm_getinfo(ID_join,mpicom=mpicom_join)

      call shr_mpi_max(mphaid, maxMH, mpicom_join, all=.true.) ! if on atm / cpl joint, maxMH /= -1
      call shr_mpi_max(mpoid, maxMPO, mpicom_join, all=.true.)
      call shr_mpi_max(mlnid, maxMLID, mpicom_join, all=.true.)
      call shr_mpi_max(MPSIID, maxMSID, mpicom_join, all=.true.)
      call shr_mpi_max(mrofid, maxMRID, mpicom_join, all=.true.)
      call shr_mpi_max(mbglid, maxMGID, mpicom_join, all=.true.)

      if (seq_comm_iamroot(CPLID) ) then
         write(logunit, *) "MOAB coupling for ", comp%oneletterid,' ', comp%ntype
      endif

      call seq_infodata_GetData(infodata,dead_comps=dead_comps)
      mb_dead_comps = dead_comps

!!!!!!!!!!!!!!!! ATMOSPHERE
      if ( comp%oneletterid == 'a' .and. maxMH /= -1) then
         call cplcomp_moab_init_atm(infodata, comp, id_old, id_join, mpicom_old, mpicom_new, mpicom_join, dead_comps, partMethod, subname)
      endif  ! comp%oneletterid == 'a'

!!!!!!!!!!!!!!!! OCEAN
      ! ocean
      if (comp%oneletterid == 'o'  .and. maxMPO /= -1) then
         call cplcomp_moab_init_ocn(infodata, comp, id_old, id_join, mpicom_old, mpicom_new, mpicom_join, dead_comps, partMethod, subname)
      endif  ! end ocean

!!!!!!!!!!!!!!!! LAND
      if (comp%oneletterid == 'l'  .and. maxMLID /= -1) then
         call cplcomp_moab_init_lnd(infodata, comp, id_old, id_join, mpicom_old, mpicom_new, mpicom_join, dead_comps, partMethod, subname)
      endif  ! End of land model

!!!!!!!!!!!!!!!! SEA ICE
      if (comp%oneletterid == 'i'  .and. maxMSID /= -1) then
         call cplcomp_moab_init_ice(infodata, comp, id_old, id_join, mpicom_old, mpicom_new, mpicom_join, dead_comps, partMethod, subname)
      endif

!!!!!!!!!!!!!!!! RIVER
      if (comp%oneletterid == 'r'  .and. maxMRID /= -1) then
         call cplcomp_moab_init_rof(infodata, comp, id_old, id_join, mpicom_old, mpicom_new, mpicom_join, dead_comps, partMethod, subname)
      endif ! end for rof coupler set up

!!!!!!!!!!!!!!!! LAND ICE (GLC)
      if (comp%oneletterid == 'g'  .and. maxMGID /= -1) then
         call cplcomp_moab_init_glc(infodata, comp, id_old, id_join, mpicom_old, mpicom_new, mpicom_join, dead_comps, partMethod, subname)
      endif ! end for glc coupler set up

   end subroutine cplcomp_moab_Init


  !===============================================================================
  ! component_exch_moab
  !
  ! PURPOSE:
  !   Exchange field data (tags) between component and coupler meshes using iMOAB.
  !   This routine handles bidirectional data transfer in the first hop of a 2-hop
  !   exchange pattern for MOAB-based coupling.
  !
  ! DESCRIPTION:
  !   This subroutine coordinates MPI-based field data exchange between MOAB mesh
  !   applications on component PEs and coupler PEs. It uses iMOAB's send/receive
  !   infrastructure to transfer tagged data, manages communication buffers, and
  !   provides optional timing and debugging capabilities.
  !
  ! FLOW:
  !   1. Execute optional barrier timing
  !   2. Start exchange and map timers
  !   3. Determine source/target IDs based on direction (c2x or x2c)
  !   4. Send field tags from source mesh application
  !   5. Receive field tags at target mesh application
  !   6. Free sender communication buffers
  !   7. Stop map timer
  !   8. Exchange infodata if provided
  !   9. Stop exchange timer
  !   10. Optional debug output (if MOABDEBUG defined)
  !
  ! ARGUMENTS:
  !   comp              - component type containing MPI communicator info
  !   mbAPPid1          - iMOAB application ID for first mesh (sender or receiver)
  !   mbAppid2          - iMOAB application ID for second mesh (receiver or sender)
  !   direction         - data flow direction: 'c2x' (component->coupler) or
  !                       'x2c' (coupler->component)
  !   fields            - colon-separated list of field names to exchange
  !   context_exch      - optional context string for debugging output
  !   infodata          - optional metadata exchange object
  !   infodata_string   - optional string for infodata exchange
  !   mpicom_barrier    - optional MPI communicator for barriers
  !   run_barriers      - optional flag to enable/disable barriers
  !   timer_barrier     - optional timer name for barrier timing
  !   timer_comp_exch   - optional timer name for component exchange
  !   timer_map_exch    - optional timer name for mapping exchange
  !   timer_infodata_exch - optional timer name for infodata exchange
  !
  ! NOTES:
  !   - For atmosphere component, component-side ID is adjusted by +200 to handle
  !     point cloud representation
  !   - Sender buffers are freed after data transfer to conserve memory
  !   - Debug output writes mesh files when MOABDEBUG is defined
  !
  !===============================================================================
  subroutine component_exch_moab(comp, mbAPPid1, mbAppid2, direction, fields, context_exch, &
       infodata, infodata_string, mpicom_barrier, run_barriers, &
       timer_barrier, timer_comp_exch, timer_map_exch, timer_infodata_exch)

   use iMOAB ,  only: iMOAB_SendElementTag, iMOAB_ReceiveElementTag, iMOAB_WriteMesh, iMOAB_FreeSenderBuffers, &
        iMOAB_GetDoubleTagStorage, iMOAB_SetDoubleTagStorage
   use shr_moab_mod, only: mbGetEntityType
   use seq_comm_mct, only :  num_moab_exports ! for debugging
   use ISO_C_BINDING, only : C_NULL_CHAR
   use shr_kind_mod      , only :  CXX => shr_kind_CXX
   use seq_infodata_mod, only: seq_infodata_exchange, seq_infodata_type
   use t_drv_timers_mod
   !---------------------------------------------------------------

    type(component_type)     , intent(in)           :: comp
    ! direction 'c2x' is from component to coupler; 'x2c' is from coupler to component
    integer,                   intent(in)           :: mbAPPid1, mbAppid2
    character(len=*)         , intent(in)           :: direction
    character(len=*)         , intent(in)           :: fields
    character(len=*)        ,  intent(in), optional :: context_exch
    type(seq_infodata_type) , intent(inout), optional :: infodata
    character(len=*)        , intent(in), optional :: infodata_string
    integer                 , intent(in), optional :: mpicom_barrier
    logical                 , intent(in), optional :: run_barriers
    character(len=*)        , intent(in), optional :: timer_barrier
    character(len=*)        , intent(in), optional :: timer_comp_exch
    character(len=*)        , intent(in), optional :: timer_map_exch
    character(len=*)        , intent(in), optional :: timer_infodata_exch

    character(*), parameter :: subname = '(component_exch_moab)'
    integer :: id_join, source_id, target_id, ierr
    integer :: mpicom_join
    integer :: ent1, ent2, idir, ipair, n1, n2, nf, k
    character(CXX)              :: tagname
    character*100 outfile, wopts, lnum

    !---------------------------------------------------------------------------
    ! Optional barrier timing for performance analysis
    !---------------------------------------------------------------------------
    if (present(timer_barrier)) then
       if (present(run_barriers)) then
          if (run_barriers) then
             call t_drvstartf (trim(timer_barrier))
             call mpi_barrier(comp%mpicom_cplallcompid, ierr)
             call t_drvstopf (trim(timer_barrier))
          endif
       endif
    end if

    !---------------------------------------------------------------------------
    ! Start performance timers for component exchange and mapping
    !---------------------------------------------------------------------------
    if (present(timer_comp_exch)) then
      if (present(mpicom_barrier)) then
         call t_drvstartf (trim(timer_comp_exch), cplcom=.true., barrier=mpicom_barrier)
      end if
    end if

    if (comp%iamin_cplcompid) then
       if (present(timer_map_exch)) then
          call t_drvstartf (trim(timer_map_exch), barrier=comp%mpicom_cplcompid)
       end if

       !---------------------------------------------------------------------------
       ! Get joint communicator spanning both component and coupler PEs
       !---------------------------------------------------------------------------
       id_join = comp%cplcompid
       call seq_comm_getinfo(ID_join,mpicom=mpicom_join)

        ! Prepare tag name for iMOAB interface (C_NULL_CHAR added at each call site)
        tagName = trim(fields)

       !---------------------------------------------------------------------------
       ! Determine source and target IDs based on data flow direction
       ! c2x: component to coupler, x2c: coupler to component
       !---------------------------------------------------------------------------
       if (direction .eq. 'c2x') then
          source_id = comp%compid
          target_id = comp%cplcompid
       else if (direction .eq. 'x2c') then
          source_id = comp%cplcompid
          target_id = comp%compid
       else
          call shr_sys_abort(subname//' invalid direction in component_exch_moab: '// &
     &                         trim(direction))
       endif

       !---------------------------------------------------------------------------
       ! Special handling for atmosphere: add 200 to component-side ID
       ! This offset accounts for the point cloud representation used in
       ! atmosphere physics (vs spectral dynamics). The +200 convention matches
       ! the ATM_PHYS_CID offset used elsewhere in the coupler code.
       !---------------------------------------------------------------------------
       if (comp%oneletterid == 'a' .and. direction .eq. 'c2x' ) then
          source_id = source_id + ATM_PHYS_ID_OFFSET
       endif
       if (comp%oneletterid == 'a' .and. direction .eq. 'x2c' ) then
          target_id = target_id + ATM_PHYS_ID_OFFSET
       endif

       !---------------------------------------------------------------------------
       ! Send field tags from source mesh application
       ! Only PEs with valid mbAPPid1 participate in sending
       !---------------------------------------------------------------------------
       ! entity types of the sending (1) and receiving (2) apps
       if (direction .eq. 'c2x') then
          idir = 1
          ent1 = comp%mbGridType
          ent2 = mbGetEntityType(mbAppid2)
       else
          idir = 2
          ent1 = mbGetEntityType(mbAPPid1)
          ent2 = comp%mbGridType
       endif
       if (mbAPPid1 < 0) ent1 = 1
       if (mbAppid2 < 0) ent2 = 1
       ipair = cplcomp_moab_exch_lookup(comp, mbAPPid1, mbAppid2, ent1, ent2, idir, id_join, mpicom_join)

       if (lc_local(ipair)) then
          ! same entities on each task: local copy (no messages)
          n2 = size(lc_perm(ipair)%perm)
          nf = 1
          do k = 1, len_trim(tagName)
             if (tagName(k:k) == ':') nf = nf + 1
          enddo
          if (n2 > 0 .and. mbAPPid1 /= mbAppid2) then
             n1 = n2
             call cplcomp_moab_grow_buffer(lc_buf1, n1*nf)
             ierr = iMOAB_GetDoubleTagStorage(mbAPPid1, trim(tagName)//C_NULL_CHAR, n1*nf, ent1, lc_buf1)
             if (ierr .ne. 0) call shr_sys_abort(subname//' local copy: cannot get tags: '//trim(tagName))
             if (lc_ident(ipair)) then
                ierr = iMOAB_SetDoubleTagStorage(mbAppid2, trim(tagName)//C_NULL_CHAR, n2*nf, ent2, lc_buf1)
             else
                call cplcomp_moab_grow_buffer(lc_buf2, n2*nf)
                do k = 0, nf-1  ! gather one field (contiguous block) at a time
                   lc_buf2(k*n2+1:k*n2+n2) = lc_buf1(k*n1 + lc_perm(ipair)%perm(:))
                enddo
                ierr = iMOAB_SetDoubleTagStorage(mbAppid2, trim(tagName)//C_NULL_CHAR, n2*nf, ent2, lc_buf2)
             endif
             if (ierr .ne. 0) call shr_sys_abort(subname//' local copy: cannot set tags: '//trim(tagName))
          endif
       else
       if (mbAPPid1 .ge. 0) then !  we are on the sending pes
           ierr = iMOAB_SendElementTag(mbAPPid1, trim(tagName)//C_NULL_CHAR, mpicom_join, target_id)
          if (ierr .ne. 0) then
             call shr_sys_abort(subname//' cannot send element tag: '//trim(tagName))
          endif
       endif

       !---------------------------------------------------------------------------
       ! Receive field tags at target mesh application
       ! Only PEs with valid mbAPPid2 participate in receiving
       !---------------------------------------------------------------------------
       if ( mbAPPid2 .ge. 0 ) then !  we are on receiving end
           ierr = iMOAB_ReceiveElementTag(mbAPPid2, trim(tagName)//C_NULL_CHAR, mpicom_join, source_id)
          if (ierr .ne. 0) then
             call shr_sys_abort(subname//' cannot receive element tag: '//trim(tagName))
          endif
       endif

       !---------------------------------------------------------------------------
       ! Free sender communication buffers to conserve memory
       ! Important for large-scale runs to avoid memory buildup
       !---------------------------------------------------------------------------
       if (mbAPPid1 .ge. 0) then
          ierr = iMOAB_FreeSenderBuffers(mbAPPid1, target_id)
          if (ierr .ne. 0) then
             call shr_sys_abort(subname//' cannot free sender buffers')
          endif
       endif
       endif ! local copy or send/receive

       !---------------------------------------------------------------------------
       ! Stop map exchange timer
       !---------------------------------------------------------------------------
       if (present(timer_map_exch)) then
          call t_drvstopf (trim(timer_map_exch))
       end if
    endif

    !---------------------------------------------------------------------------
    ! Exchange infodata (metadata) if provided
    ! Infodata contains runtime configuration and state information
    !---------------------------------------------------------------------------
    if (present(timer_infodata_exch)) then
       if (present(mpicom_barrier)) then
          call t_drvstartf (trim(timer_infodata_exch), barrier=mpicom_barrier)
       end if
    end if

    if (present(infodata) .and. present(infodata_string)) then
       if (direction == 'c2x') then  ! component to coupler
          if (comp%iamin_cplcompid) then
             call seq_infodata_exchange(infodata, comp%cplcompid, trim(infodata_string))
          end if
       else  ! x2c: coupler to component
          if (comp%iamin_cplallcompid) then
             call seq_infodata_exchange(infodata, comp%cplallcompid, trim(infodata_string))
          end if
       endif
    end if

    if (present(timer_infodata_exch)) then
       call t_drvstopf (trim(timer_infodata_exch))
    end if

    !---------------------------------------------------------------------------
    ! Stop component exchange timer
    !---------------------------------------------------------------------------
    if (present(timer_comp_exch)) then
       if (present(mpicom_barrier)) then
          call t_drvstopf (trim(timer_comp_exch), cplcom=.true.)
       end if
    end if

    !---------------------------------------------------------------------------
    ! Debug output: write mesh files when MOABDEBUG is defined
    ! Useful for visualizing data exchange and debugging coupling issues
    !---------------------------------------------------------------------------
#ifdef MOABDEBUG
    write(lnum,"(I0.2)") num_moab_exports
    if (seq_comm_iamroot(CPLID) ) then
       write(logunit,'(A)') subname//' '//comp%ntype//' at moab count '//trim(lnum)//' called in direction '//trim(direction)//' for fields '//trim(tagname)
    endif

    ! Write received mesh data to HDF5 file for visualization/debugging
    if (mbAPPid2 .ge. 0 ) then !  we are on receiving pes, for sure
      if (present(context_exch)) then
         outfile = comp%ntype//'_'//trim(context_exch)//'_'//trim(direction)//'_'//trim(lnum)//'.h5m'//C_NULL_CHAR
      else
         outfile = comp%ntype//'_'//trim(direction)//'_'//trim(lnum)//'.h5m'//C_NULL_CHAR
      endif
      wopts   = ';PARALLEL=WRITE_PART'//C_NULL_CHAR
      ierr = iMOAB_WriteMesh(mbAPPid2, trim(outfile), trim(wopts))
      if (ierr .ne. 0) then
          call shr_sys_abort(subname//' cannot write file '// outfile)
       endif
    endif
#endif

  end subroutine component_exch_moab

end module cplcomp_exchange_mod
