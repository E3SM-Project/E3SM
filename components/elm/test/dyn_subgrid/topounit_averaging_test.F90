! Minimal serial adapters; averaging itself is the complete production module.
module shr_kind_mod
  integer, parameter :: shr_kind_r8=kind(1.d0)
end module
module shr_assert_mod
contains
  subroutine shr_assert_all(condition,msg)
    logical, intent(in) :: condition(:)
    character(*), intent(in) :: msg
    if (.not.all(condition)) then
       print *,msg
       error stop 'Averaging assertion failed'
    end if
  end subroutine
end module
module shr_log_mod
contains
  function shr_log_errMsg(file,line) result(msg)
    character(*), intent(in) :: file
    integer, intent(in) :: line
    character(200) :: msg
    write(msg,'(a,":",i0)') file,line
  end function
end module
module abortutils
contains
  subroutine endrun(msg,decomp_index,elmlevel)
    character(*), optional, intent(in) :: msg,elmlevel
    integer, optional, intent(in) :: decomp_index
    if (present(msg)) print *,msg
    error stop 'Unexpected model abort'
  end subroutine
end module
module decompMod
  type bounds_type
     integer :: begg=7,endg=8,begt=11,endt=15,begl=31,endl=35
     integer :: begc=21,endc=26,begp=41,endp=46
  end type
end module
module column_varcon
  integer, parameter :: icol_roof=1,icol_sunwall=2,icol_shadewall=3
  integer, parameter :: icol_road_perv=4,icol_road_imperv=5
end module
module landunit_varcon
  integer, parameter :: istsoil=1,istcrop=2,istice=3,istice_mec=4,istdlak=5
  integer, parameter :: isturb_MIN=6,isturb_MAX=8,max_lunit=8
end module
module elm_varcon
  use shr_kind_mod, only : r8=>shr_kind_r8
  real(r8), parameter :: spval=1.e36_r8
  character(*), parameter :: grlnd='gridcell',nameg='gridcell',namet='topounit'
  character(*), parameter :: namel='landunit',namec='column',namep='pft'
end module
module elm_varctl
  integer, parameter :: iulog=6
  logical :: iac_present=.false.
end module
module topology_adapters
  use shr_kind_mod, only : r8=>shr_kind_r8
  type mesh_type
     logical :: active(100)=.true.,urbpoi(100)=.false.
     integer :: gridcell(100)=0,topounit(100)=0,landunit(100)=0,column(100)=0
     integer :: itype(100)=1,pfti(100)=0,pftf(100)=0
     real(r8) :: wtgcell(100)=0._r8,wttopounit(100)=0._r8
     real(r8) :: wtlunit(100)=1._r8,wtcol(100)=1._r8,canyon_hwr(100)=1._r8
  end type
end module
module GridcellType
  use topology_adapters
  type(mesh_type) :: grc_pp
end module
module TopounitType
  use topology_adapters
  type(mesh_type) :: top_pp
end module
module LandunitType
  use topology_adapters
  type(mesh_type) :: lun_pp
end module
module ColumnType
  use topology_adapters, only : column_physical_properties=>mesh_type
  type(column_physical_properties) :: col_pp
end module
module VegetationType
  use topology_adapters
  type(mesh_type) :: veg_pp
end module

! INSERT_PRODUCTION_AVERAGING_MODULE
program test_averaging
  use subgridAveMod, only : c2t,p2t,l2t,t2g,c2g,unity,tgu_level,tgu_unity
  use elm_varcon, only : r8,spval
  use decompMod, only : bounds_type
  use TopounitType, only : top_pp
  use LandunitType, only : lun_pp
  use ColumnType, only : col_pp
  use VegetationType, only : veg_pp
  implicit none
  type(bounds_type) :: b
  real(r8) :: c(21:26),p(41:46),t(11:15),g(7:8),expected(11:15)
  real(r8) :: c2(21:26,2),p2(41:46,2),t2(11:15,2),g2(7:8,2),l(31:35)
  real(r8) :: l2(31:35,2)
  integer :: i,j,ci,ti,li,pi

  top_pp%gridcell(11:15)=[7,7,7,8,8]
  top_pp%wtgcell(11:15)=[.25_r8,.75_r8,0._r8,.6_r8,.4_r8]
  col_pp%topounit(21:26)=[11,11,12,13,14,15]
  col_pp%wttopounit(21:26)=[.2_r8,.8_r8,1._r8,0._r8,1._r8,1._r8]
  col_pp%active(24)=.false.
  do ci=21,26
     ti=col_pp%topounit(ci);li=ti+20;pi=ci+20
     col_pp%landunit(ci)=li
     col_pp%gridcell(ci)=top_pp%gridcell(ti)
     col_pp%wtgcell(ci)=col_pp%wttopounit(ci)*top_pp%wtgcell(ti)
     col_pp%wtlunit(ci)=col_pp%wttopounit(ci)
     lun_pp%gridcell(li)=top_pp%gridcell(ti)
     lun_pp%topounit(li)=ti
     lun_pp%active(li)=col_pp%active(ci)
     lun_pp%wtgcell(li)=top_pp%wtgcell(ti)
     lun_pp%wttopounit(li)=1._r8
     veg_pp%column(pi)=ci;veg_pp%landunit(pi)=li
     veg_pp%topounit(pi)=ti;veg_pp%gridcell(pi)=top_pp%gridcell(ti)
     veg_pp%wttopounit(pi)=col_pp%wttopounit(ci)
     veg_pp%wtlunit(pi)=col_pp%wtlunit(ci)
     veg_pp%wtgcell(pi)=col_pp%wtgcell(ci)
     veg_pp%active(pi)=col_pp%active(ci)
  end do
  c=[10._r8,30._r8,50._r8,999._r8,80._r8,20._r8];p=c
  expected=[26._r8,50._r8,spval,80._r8,20._r8]
  call c2t(b,c,t,'unity','unity');call check(t,expected)
  call c2t(b,c,t,unity,unity);call check(t,expected)
  call p2t(b,p,t,'unity','unity','unity');call check(t,expected)
  call p2t(b,p,t,unity,unity,unity);call check(t,expected)
  do j=1,2
     c2(:,j)=c*real(j,r8);p2(:,j)=p*real(j,r8)
  end do
  call c2t(b,2,c2,t2,'unity','unity')
  do j=1,2
     call check(t2(:,j),[26._r8*j,50._r8*j,spval,80._r8*j,20._r8*j])
  end do
  call c2t(b,2,c2,t2,unity,unity)
  call check2d(t2)
  call p2t(b,2,p2,t2,'unity','unity','unity')
  call check2d(t2)
  call p2t(b,2,p2,t2,unity,unity,unity)
  do j=1,2
     call check(t2(:,j),[26._r8*j,50._r8*j,spval,80._r8*j,20._r8*j])
  end do
  do i=1,2
     if (i==1) then
        call t2g(b,expected,g,'unity')
     else
        call t2g(b,expected,g,'topounit')
     end if
     call check(g,[44._r8,56._r8])
  end do
  call t2g(b,expected,g,tgu_level);call check(g,[44._r8,56._r8])
  call t2g(b,expected,g,tgu_unity);call check(g,[44._r8,56._r8])
  call t2g(b,2,t2,g2,'topounit')
  do j=1,2
     call check(g2(:,j),[44._r8*j,56._r8*j])
  end do
  call t2g(b,2,t2,g2,tgu_level)
  do j=1,2
     call check(g2(:,j),[44._r8*j,56._r8*j])
  end do
  call c2g(b,c,g,'unity','unity');call check(g,[44._r8,56._r8])
  call c2g(b,c,g,unity,unity);call check(g,[44._r8,56._r8])
  l=42._r8
  call l2t(b,l,t,'unity');call check(t,[42._r8,42._r8,spval,42._r8,42._r8])
  l2(:,1)=42._r8;l2(:,2)=84._r8
  call l2t(b,2,l2,t2,'unity')
  do j=1,2
     call check(t2(:,j),[42._r8*j,42._r8*j,spval,42._r8*j,42._r8*j])
  end do
  t=1._r8
  call t2g(b,t,g,'topounit');call check(g,[1._r8,1._r8])
  t=expected;t(12)=spval
  call t2g(b,t,g,'topounit');call check(g,[26._r8,56._r8])
  print *,'PASS: complete averaging module, unequal areas, zero areas, missing values, nonunit bounds and string/integer interfaces'
contains
  subroutine check2d(actual)
    real(r8), intent(in) :: actual(:,:)
    integer :: level
    do level=1,2
       call check(actual(:,level),[26._r8*level,50._r8*level,spval,80._r8*level,20._r8*level])
    end do
  end subroutine
  subroutine check(actual,want)
    real(r8), intent(in) :: actual(:),want(:)
    if (any(abs(actual-want)>1.e-11_r8)) then
       print *,'Actual:',actual
       print *,'Expected:',want
       error stop 'Weighted averaging mismatch'
    end if
  end subroutine
end program
