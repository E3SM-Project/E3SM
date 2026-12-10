!BOP ===========================================================================
!
! !MODULE: shr_moab_mod -- moab-based utilities
!
! !INTERFACE: ------------------------------------------------------------------
module shr_moab_mod

 use shr_sys_mod,      only: shr_sys_abort
 use seq_comm_mct,     only: logunit
 use seq_comm_mct,     only: atm_pg_active, mbaxid, mb_scm_atm, mb_scm_land, mblxid, mb_dead_comps, &
                              mb_scm_ocn, mboxid, mb_scm_ice, mbixid, mbwxid
 use shr_kind_mod,     only: CXX => shr_kind_CXX
 use shr_kind_mod    , only: R8 => SHR_KIND_R8
 use mct_mod,          only: mct_aVect
 use iso_c_binding
 
 implicit none
 private

 public :: mbGetnCells
 public :: mbGetEntityType
 public :: mbGetCellTagVals
 public :: mbSetCellTagVals
 public :: moab_set_tag_from_av
 public :: moab_set_av_from_tag

contains

 integer function mbGetEntityType(moabid)
   integer, intent(in) :: moabid

   ! The WW3 coupler mesh is always a point cloud (vertices only).
   if (mbwxid >= 0 .and. moabid == mbwxid) then
      mbGetEntityType = 0 ! vertices
      return
   endif

   if (((mb_scm_atm .and. (mbaxid .eq. moabid)) .or. &
       (.not. atm_pg_active .and. (mbaxid .eq. moabid)) .or. &
       (mb_scm_land .and. (mblxid .eq. moabid)) .or. &
       (mb_scm_ocn  .and. (mboxid .eq. moabid)) .or. &
       (mb_scm_ice  .and. (mbixid .eq. moabid))) .and. .not. mb_dead_comps) then
      mbGetEntityType = 0 ! vertices
   else
      mbGetEntityType = 1 ! elements
   endif
 end function mbGetEntityType

!===============================================================================
! !BOP =========================================================================
!
! !IROUTINE: mbGetnCells -- return number of cells in input moab app
!
! !DESCRIPTION:
!
!     Return the number of cells in the mesh associated with the input moab app id
!
! !REVISION HISTORY:
!     2024-Jan-02 - R. Jacob - initial version
! !INTERFACE: ------------------------------------------------------------------
 integer function mbGetnCells(moabid)
   use iMOAB , only : iMOAB_GetMeshInfo

   ! Input arguments
   integer, intent(in):: moabid

   ! Local variables
   integer :: nvert(3), nvise(3), nbl(3), nsurf(3), nvisBC(3) ! for moab info
   integer :: ierr

   character(*), parameter   :: subname = '(mbGetnCells) '
!-----------------------------------------------------------------------
!
   ! An unset app id (-1) means the component/mesh is absent, so it has no
   ! cells.  Return early rather than calling into iMOAB: iMOAB_GetMeshInfo
   ! indexes context.appDatas with the id and would silently insert a default
   ! entry for -1 (appDatas is a std::map, so this is not currently an error,
   ! but it pollutes the map and would become out-of-bounds if that container
   ! ever changed).  Returning here also avoids the mbaxid/mblxid comparisons
   ! below spuriously matching when those ids are themselves unset.
   if (moabid < 0) then
      mbGetnCells = 0
      return
   endif

   ierr  = iMOAB_GetMeshInfo ( moabid, nvert, nvise, nbl, nsurf, nvisBC );

   if (ierr .ne. 0) then
       write(logunit,*) subname,' error in getting info '
       call shr_sys_abort(subname//' error in getting info ')
   endif

   ! only case on coupler side that we actually want number of vertices is when we use spectral atm
   if (mbGetEntityType(moabid) == 0) then
    mbGetnCells = nvert(1)
   else
    mbGetnCells = nvise(1)
   endif

  end function mbGetnCells

!===============================================================================
! !BOP =========================================================================
!
! !IROUTINE: mbGetCellTagVals -- get values from input tagname and mpid and return in input array
!
! !DESCRIPTION:
!
!      Get values from input tagname and mpid and return in input array
!
! !REVISION HISTORY:
!     2024-Jan-05 - R. Jacob - initial version
! !INTERFACE: ------------------------------------------------------------------

  subroutine mbGetCellTagVals(mbid, intag,inarray,nMax)
    use iMOAB , only : iMOAB_GetDoubleTagStorage

    integer,intent(in)                   :: mbid
    character(len=*),intent(in)          :: intag
    real(R8)   ,intent(inout)            :: inarray(nMax) 
    integer,intent(in)                   :: nMax

! Local variables
    integer :: ierr, ent_type
    character(CXX)           :: tagname
    character(*), parameter   :: subname = '(mbGetCellTagVals) '
!-----------------------------------------------------------------------
!
    ent_type = mbGetEntityType(mbid)
    
    tagname = trim(intag)//C_NULL_CHAR
    ierr = iMOAB_GetDoubleTagStorage (mbid, tagname, nMax , ent_type, inarray)
    if (ierr .ne. 0) then
        write(logunit,*) subname,' error in getting tag storage '
        call shr_sys_abort(subname//' error in getting tag storage ')
    endif


  end subroutine
!===============================================================================
! !BOP =========================================================================
!
! !IROUTINE: mbSetCellTagVals -- Set values to input tagname and mpid using input array
!
! !DESCRIPTION:
!
!      Set values to input tagname and mpid using input array
!
! !REVISION HISTORY:
!     2024-Jan-05 - R. Jacob - initial version
! !INTERFACE: ------------------------------------------------------------------

  subroutine mbSetCellTagVals(mbid, intag,inarray,nMax)
    use iMOAB , only : iMOAB_SetDoubleTagStorage

    integer,intent(in)                   :: mbid
    character(len=*),intent(in)          :: intag
    real(R8)   ,intent(inout)            :: inarray(nMax) 
    integer,intent(in)                   :: nMax

! Local variables
    integer :: ierr, ent_type
    character(CXX)           :: tagname
    character(*), parameter   :: subname = '(mbSetCellTagVals) '
!-----------------------------------------------------------------------
!

    ent_type = mbGetEntityType(mbid)
    tagname = trim(intag)//C_NULL_CHAR
    ierr = iMOAB_SetDoubleTagStorage (mbid, tagname, nMax , ent_type, inarray)
    if (ierr .ne. 0) then
        write(logunit,*) subname,' error in setting tag storage '
        call shr_sys_abort(subname//' error in setting tag storage ')
    endif

  end subroutine
!===============================================================================
! !BOP =========================================================================
!
! !IROUTINE: moab_set_tag_from_av -- set moab tag values from an attribute vector
!
! !DESCRIPTION:
!
!      Set field method for data models, to set moab tags from data fields in AVs
!
! !REVISION HISTORY:
!     2024-Jan-05 - R. Jacob - initial version
!     2025-Jan-18 - Moved from seq_flds_mod to shr_moab_mod
! !INTERFACE: ------------------------------------------------------------------

  subroutine moab_set_tag_from_av(tagname, avx, index, mbapid, dataarr, lsize)
    use iMOAB,        only: iMOAB_SetDoubleTagStorage

    character(len=*), intent(in) :: tagname
    type(mct_aVect), intent(in) :: avx
    integer, intent(in) :: index
    integer, intent(in) :: mbapid !  moab app id
    real(R8), intent(inout) :: dataarr(:)
    integer, intent(in) :: lsize

    ! Local variables
    integer :: ierr
    character(*), parameter :: subname = '(moab_set_tag_from_av) '
!-----------------------------------------------------------------------
!
    dataarr(:) = avx%rAttr(index, :)
    ierr = iMOAB_SetDoubleTagStorage ( mbapid, tagname, lsize, &
                                        0, & ! data on vertices
                                        dataarr )
    if (ierr > 0 )  &
        call shr_sys_abort(subname//'Error: fail to set tag values for '//tagname)

  end subroutine moab_set_tag_from_av
!===============================================================================
! !BOP =========================================================================
!
! !IROUTINE: moab_set_av_from_tag -- set attribute vector values from a moab tag
!
! !DESCRIPTION:
!
!      Get field values from moab tags and set them into an attribute vector
!
! !REVISION HISTORY:
!     2025-Jan-18 - R. Jacob - initial version
! !INTERFACE: ------------------------------------------------------------------

  subroutine moab_set_av_from_tag(tagname, avx, index, mbapid, dataarr, lsize)
    use iMOAB,        only: iMOAB_GetDoubleTagStorage

    character(len=*), intent(in) :: tagname
    type(mct_aVect), intent(inout) :: avx
    integer, intent(in) :: index
    integer, intent(in) :: mbapid !  moab app id
    real(R8), intent(inout) :: dataarr(:)
    integer, intent(in) :: lsize

    ! Local variables
    integer :: ierr
    character(*), parameter :: subname = '(moab_set_av_from_tag) '
!-----------------------------------------------------------------------
!
    ierr = iMOAB_GetDoubleTagStorage ( mbapid, tagname, lsize, &
                                        0, & ! data on vertices
                                        dataarr )
    if (ierr > 0 )  &
        call shr_sys_abort(subname//'Error: fail to get tag values for '//tagname)
    avx%rAttr(index, :) = dataarr(:)

  end subroutine moab_set_av_from_tag
end module shr_moab_mod
