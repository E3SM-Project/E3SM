!BOP ===========================================================================
!
! !MODULE: shr_moab_mod -- moab-based utilities
!
! !INTERFACE: ------------------------------------------------------------------
module shr_moab_mod

 use shr_sys_mod,      only: shr_sys_abort
 use seq_comm_mct,     only: logunit, nens
 use seq_comm_mct,     only: atm_pg_active, mbaxid, mb_scm_atm, mb_scm_land, mblxid, mb_dead_comps, &
                              mb_scm_ocn, mboxid, mb_scm_ice, mbixid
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
 public :: mbTagNcomp
 public :: mbGetTagsMember
 public :: mbSetTagsMember
 public :: mbDefineDoubleTags
 public :: mb_count_tags
 public :: moab_set_tag_from_av
 public :: moab_set_av_from_tag

contains

 integer function mbGetEntityType(moabid)
   integer, intent(in) :: moabid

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

  subroutine mbGetCellTagVals(mbid, intag,inarray,nMax, member)
    use iMOAB , only : iMOAB_GetDoubleTagStorage

    integer,intent(in)                   :: mbid
    character(len=*),intent(in)          :: intag
    real(R8)   ,intent(inout)            :: inarray(nMax) 
    integer,intent(in)                   :: nMax
    integer,intent(in), optional         :: member  ! ensemble member (1-based); default 1

! Local variables
    integer :: ierr, ent_type
    character(CXX)           :: tagname
    character(*), parameter   :: subname = '(mbGetCellTagVals) '
!-----------------------------------------------------------------------
!
    ent_type = mbGetEntityType(mbid)

    ! Multi-component (ensemble) tag: one member's values
    if (nens > 1) then
       ! intag may be a ':'-list: nMax covers all its tags
       if (present(member)) then
          call mbGetTagsMember(mbid, intag, nMax/mb_count_tags(intag), ent_type, member, inarray)
       else
          call mbGetTagsMember(mbid, intag, nMax/mb_count_tags(intag), ent_type, 1, inarray)
       endif
       return
    endif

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

  subroutine mbSetCellTagVals(mbid, intag,inarray,nMax, member)
    use iMOAB , only : iMOAB_SetDoubleTagStorage

    integer,intent(in)                   :: mbid
    character(len=*),intent(in)          :: intag
    real(R8)   ,intent(inout)            :: inarray(nMax) 
    integer,intent(in)                   :: nMax
    integer,intent(in), optional         :: member  ! ensemble member (1-based); default all

! Local variables
    integer :: ierr, ent_type
    character(CXX)           :: tagname
    character(*), parameter   :: subname = '(mbSetCellTagVals) '
!-----------------------------------------------------------------------
!

    ent_type = mbGetEntityType(mbid)

    ! Multi-component (ensemble) tag: one member, or every member
    if (nens > 1) then
       ! intag may be a ':'-list: nMax covers all its tags
       if (present(member)) then
          call mbSetTagsMember(mbid, intag, nMax/mb_count_tags(intag), ent_type, member, inarray)
       else
          call mbSetTagsMember(mbid, intag, nMax/mb_count_tags(intag), ent_type, 0, inarray)
       endif
       return
    endif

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
!===============================================================================
! Ensemble (multi-component) coupler tags
!
! With nens > 1 every coupler data tag holds nens components per entity, one per
! member; domain fields and GLOBAL_ID stay scalar. MOAB returns a tag as one block
! of n*ncomp values, component fastest. The helpers below take and return the
! layout the driver used for scalar tags (n values per tag, tags one after
! another), so callers only add a member index. With nens = 1 they make the same
! single iMOAB call as before.
!===============================================================================

 ! Components per entity of a coupler tag: 1 for domain fields and GLOBAL_ID, nens otherwise.
 integer function mbTagNcomp(tagname)
   use seq_flds_mod, only : seq_flds_dom_fields
   character(len=*), intent(in) :: tagname
   character(CXX) :: dom, nm
   integer :: k
   mbTagNcomp = 1
   if (nens <= 1) return
   nm = tagname
   k  = index(nm, C_NULL_CHAR)
   if (k > 0) nm = nm(1:k-1)
   if (trim(nm) == 'GLOBAL_ID') return
   dom = ':'//trim(seq_flds_dom_fields)//':'
   if (index(dom, ':'//trim(nm)//':') > 0) return
   mbTagNcomp = nens
 end function mbTagNcomp

 ! Next name of a ':'-separated list; pos is advanced past it. Empty when the list is done.
 subroutine mb_next_tag(list, pos, name)
   character(len=*), intent(in)    :: list
   integer,          intent(inout) :: pos
   character(len=*), intent(out)   :: name
   integer :: k, last
   name = ''
   ! lists handed to iMOAB often end with C_NULL_CHAR: stop there
   last = index(list, C_NULL_CHAR) - 1
   if (last < 0) last = len_trim(list)
   do while (pos <= last)
      k = index(list(pos:last), ':')
      if (k == 0) then
         name = list(pos:last)
         pos  = last + 1
      else
         name = list(pos:pos+k-2)
         pos  = pos + k
      endif
      if (len_trim(name) > 0) return
   enddo
 end subroutine mb_next_tag

 ! vals(n*ntags) <- member `member` (1-based) of each tag in taglist
 subroutine mbGetTagsMember(appid, taglist, n, ent_type, member, vals)
   use iMOAB, only : iMOAB_GetDoubleTagStorage
   integer,          intent(in)    :: appid, n, ent_type, member
   character(len=*), intent(in)    :: taglist
   real(R8),         intent(inout) :: vals(*)
   character(CXX) :: name
   integer :: pos, t, nc, e, ierr, arrsize
   real(R8), allocatable :: full(:)
   character(*), parameter :: subname = '(mbGetTagsMember) '

   if (n <= 0) return
   pos = 1
   t   = 0
   do
      call mb_next_tag(taglist, pos, name)
      if (len_trim(name) == 0) exit
      nc = mbTagNcomp(name)
      if (member < 1 .or. (nc > 1 .and. member > nc)) &
           call shr_sys_abort(subname//'member out of range for '//trim(name))
      if (nc == 1) then
         arrsize = n
         ierr = iMOAB_GetDoubleTagStorage(appid, trim(name)//C_NULL_CHAR, arrsize, ent_type, vals(t*n+1))
      else
         allocate(full(nc*n))
         arrsize = nc*n
         ierr = iMOAB_GetDoubleTagStorage(appid, trim(name)//C_NULL_CHAR, arrsize, ent_type, full)
         if (ierr == 0) then
            do e = 1, n
               vals(t*n+e) = full(nc*(e-1)+member)
            enddo
         endif
         deallocate(full)
      endif
      if (ierr /= 0) call shr_sys_abort(subname//'cannot get tag '//trim(name))
      t = t + 1
   enddo
 end subroutine mbGetTagsMember

 ! Member `member` (1-based) of each tag in taglist <- vals(n*ntags); member 0 sets every
 ! member to the same values. Other members are kept.
 subroutine mbSetTagsMember(appid, taglist, n, ent_type, member, vals)
   use iMOAB, only : iMOAB_GetDoubleTagStorage, iMOAB_SetDoubleTagStorage
   integer,          intent(in) :: appid, n, ent_type, member
   character(len=*), intent(in) :: taglist
   real(R8),         intent(in) :: vals(*)
   character(CXX) :: name
   integer :: pos, t, nc, e, ierr, arrsize
   real(R8), allocatable :: full(:)
   character(*), parameter :: subname = '(mbSetTagsMember) '

   if (n <= 0) return
   pos = 1
   t   = 0
   do
      call mb_next_tag(taglist, pos, name)
      if (len_trim(name) == 0) exit
      nc = mbTagNcomp(name)
      if (member < 0 .or. (nc > 1 .and. member > nc)) &
           call shr_sys_abort(subname//'member out of range for '//trim(name))
      if (nc == 1) then
         arrsize = n
         ierr = iMOAB_SetDoubleTagStorage(appid, trim(name)//C_NULL_CHAR, arrsize, ent_type, vals(t*n+1))
      else
         allocate(full(nc*n))
         arrsize = nc*n
         ierr = 0
         if (member > 0) ierr = iMOAB_GetDoubleTagStorage(appid, trim(name)//C_NULL_CHAR, arrsize, ent_type, full)
         if (ierr == 0) then
            do e = 1, n
               if (member == 0) then
                  full(nc*(e-1)+1:nc*e) = vals(t*n+e)
               else
                  full(nc*(e-1)+member) = vals(t*n+e)
               endif
            enddo
            ierr = iMOAB_SetDoubleTagStorage(appid, trim(name)//C_NULL_CHAR, arrsize, ent_type, full)
         endif
         deallocate(full)
      endif
      if (ierr /= 0) call shr_sys_abort(subname//'cannot set tag '//trim(name))
      t = t + 1
   enddo
 end subroutine mbSetTagsMember

 ! Define the dense double tags of a ':'-separated list on an application: domain fields
 ! and GLOBAL_ID with one component, everything else with nens (one per ensemble member).
 ! Returns the iMOAB error code (0 on success). With nens = 1 this is the single
 ! iMOAB_DefineTagStorage call the driver made before.
 integer function mbDefineDoubleTags(appid, taglist)
   use iMOAB, only : iMOAB_DefineTagStorage
   integer,          intent(in) :: appid
   character(len=*), intent(in) :: taglist
   character(CXX) :: name, scalars, vectors
   integer :: pos, tagtype, numco, tagindex, ierr

   mbDefineDoubleTags = 0
   tagtype = 1  ! dense, double
   if (nens <= 1) then
      numco = 1
      mbDefineDoubleTags = iMOAB_DefineTagStorage(appid, trim(taglist)//C_NULL_CHAR, tagtype, numco, tagindex)
      return
   endif
   scalars = ''
   vectors = ''
   pos = 1
   do
      call mb_next_tag(taglist, pos, name)
      if (len_trim(name) == 0) exit
      if (mbTagNcomp(name) == 1) then
         if (len_trim(scalars) > 0) scalars = trim(scalars)//':'
         scalars = trim(scalars)//trim(name)
      else
         if (len_trim(vectors) > 0) vectors = trim(vectors)//':'
         vectors = trim(vectors)//trim(name)
      endif
   enddo
   if (len_trim(scalars) > 0) then
      numco = 1
      ierr = iMOAB_DefineTagStorage(appid, trim(scalars)//C_NULL_CHAR, tagtype, numco, tagindex)
      if (ierr /= 0) mbDefineDoubleTags = ierr
   endif
   if (len_trim(vectors) > 0) then
      numco = nens
      ierr = iMOAB_DefineTagStorage(appid, trim(vectors)//C_NULL_CHAR, tagtype, numco, tagindex)
      if (ierr /= 0) mbDefineDoubleTags = ierr
   endif
 end function mbDefineDoubleTags

 ! Number of names in a ':'-separated tag list (at least 1).
 integer function mb_count_tags(list)
   character(len=*), intent(in) :: list
   character(CXX) :: name
   integer :: pos
   mb_count_tags = 0
   pos = 1
   do
      call mb_next_tag(list, pos, name)
      if (len_trim(name) == 0) exit
      mb_count_tags = mb_count_tags + 1
   enddo
   mb_count_tags = max(mb_count_tags, 1)
 end function mb_count_tags

end module shr_moab_mod
