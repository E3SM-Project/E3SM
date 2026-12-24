module shr_kind_mod
  use iso_fortran_env, only : shr_kind_r8 => real64
end module
module elm_varctl
  integer, parameter :: iulog=6
  logical :: irrigate=.true.
end module
module abortutils
contains
  subroutine endrun(msg)
    character(*), intent(in) :: msg
    print *,trim(msg)
    error stop 1
  end subroutine
end module
module shr_log_mod
contains
  function shr_log_errMsg(file,line) result(msg)
    character(*), intent(in) :: file
    integer, intent(in) :: line
    character(512) :: msg
    write(msg,'(a,":",i0)') file,line
  end function
end module
module spmdMod
  logical, parameter :: masterproc=.true.
end module
module shr_assert_mod
contains
  subroutine shr_assert_all(condition,msg)
    logical, intent(in) :: condition(:)
    character(*), intent(in) :: msg
    if (.not.all(condition)) then
       print *,msg
       error stop 'Assertion failed'
    end if
  end subroutine
end module
module topounit_varcon
  integer, parameter :: max_topounits=12
end module
module elm_varpar
  integer, parameter :: cft_lb=1,cft_ub=4,cft_size=4
  integer, parameter :: natpft_size=3,surfpft_lb=0,surfpft_ub=2
end module
module landunit_varcon
  integer, parameter :: istsoil=1,istcrop=2
end module
module pftvarcon
  integer, parameter :: npcropmax=4
  integer :: mergetoelmpft(4)=[1,2,1,2]
  logical :: is_pft_known_to_model(4)=.true.
end module
module elm_varsur
  use shr_kind_mod, only : r8=>shr_kind_r8
  real(r8), allocatable :: wt_lunit(:,:,:),wt_nat_patch(:,:,:),wt_cft(:,:,:)
end module
! INSERT_PRODUCTION_UTILITIES
program test_fractions
  use shr_kind_mod, only : r8=>shr_kind_r8
  use surfrdUtilsMod
  use ieee_arithmetic
  use elm_varctl, only : irrigate
  implicit none
  real(r8) :: frac(7:9,12,3),scalar(7:9,12),single(7:9,1,2)
  real(r8) :: crops(7:9,12,4),nfert(7:9,12,4),pfert(7:9,12,4)
  real(r8) :: nan,fill
  integer :: counts(7:9),g,t
  character(32) :: mode
  call get_command_argument(1,mode)
  nan=ieee_value(0._r8,ieee_quiet_nan);fill=9.969209968386869e36_r8
  counts=[2,0,12]
  frac=fill;frac(7,3:,:)=nan
  do g=7,9
     do t=1,counts(g)
        frac(g,t,:)=[.2_r8,.3_r8,.5_r8]
     end do
  end do
  select case(trim(mode))
  case('nan');frac(9,12,2)=nan
  case('inf');frac(9,12,2)=ieee_value(0._r8,ieee_positive_inf)
  case('negative');frac(9,12,:)=[-.1_r8,.6_r8,.5_r8]
  case('fill');frac(9,12,1)=fill
  case('sum');frac(9,12,:)=[.1_r8,.2_r8,.3_r8]
  case('count-negative');counts(7)=-1
  case('count-large');counts(7)=13
  case('count-size')
     call check_sums_equal_1_3d(frac,7,'PFT','test',counts(7:8))
     error stop 'Accepted a count size mismatch'
  end select
  ! Checking must not access inactive padding, including NaN and positive fill.
  call check_sums_equal_1_3d(frac,7,'PFT','test',counts)
  if (trim(mode)/='valid') error stop 'Accepted invalid active fractions'
  call zero_inactive_topounits(frac,7,counts)
  scalar=nan
  do g=7,9
     scalar(g,1:counts(g))=.7_r8
  end do
  call zero_inactive_topounits(scalar,7,counts)
  do g=7,9
     if (any(frac(g,counts(g)+1:,:)/=0._r8)) error stop 'Inactive PFT storage not zero'
     if (any(scalar(g,counts(g)+1:)/=0._r8)) error stop 'Inactive scalar storage not zero'
     if (any(scalar(g,1:counts(g))/=.7_r8)) error stop 'Active scalar changed'
     do t=1,counts(g)
        if (any(frac(g,t,:)/=[.2_r8,.3_r8,.5_r8])) error stop 'Active PFT changed'
     end do
  end do
  single(:,:,1)=.4_r8;single(:,:,2)=.6_r8
  call check_sums_equal_1_3d(single,7,'legacy','test')
  crops=nan;nfert=fill;pfert=nan
  do g=7,9
     do t=1,counts(g)
        crops(g,t,:)=[.1_r8,.2_r8,.3_r8,.4_r8]
        nfert(g,t,:)=[1._r8,2._r8,3._r8,4._r8]
        pfert(g,t,:)=[10._r8,20._r8,30._r8,40._r8]
     end do
  end do
  call collapse_crop_types(crops,nfert,pfert,7,9,verbose=.false.,ntpu=counts)
  call collapse_crop_var(nfert,7,9,ntpu=counts)
  call collapse_crop_var(pfert,7,9,ntpu=counts)
  call check_sums_equal_1_3d(crops,7,'CFT','test',counts)
  do g=7,9
     if (any(crops(g,counts(g)+1:,:)/=0._r8)) error stop 'Inactive crop fractions not zero'
     if (any(nfert(g,counts(g)+1:,:)/=0._r8)) error stop 'Inactive N fertilizer not zero'
     if (any(pfert(g,counts(g)+1:,:)/=0._r8)) error stop 'Inactive P fertilizer not zero'
     do t=1,counts(g)
        if (any(abs(crops(g,t,:)-[.4_r8,.6_r8,0._r8,0._r8])>1.e-14_r8)) error stop 'Crop merge changed'
        if (abs(nfert(g,t,1)-2.5_r8)>1.e-14_r8) error stop 'N fertilizer merge changed'
        if (abs(pfert(g,t,1)-25._r8)>1.e-13_r8) error stop 'P fertilizer merge changed'
     end do
  end do
  ! Also exercise the no-irrigation preprocessing on zeroed inactive storage.
  irrigate=.false.
  call collapse_crop_types(crops,nfert,pfert,7,9,verbose=.false.,ntpu=counts)
  print *,'PASS: active fractions, inactive fill/NaN cleanup, zero-count cells, legacy single TGU and crop/fertilizer merging'
end program
