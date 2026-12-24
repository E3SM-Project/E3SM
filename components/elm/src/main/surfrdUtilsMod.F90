module surfrdUtilsMod
  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! Contains utility methods that can be used when reading surface datasets or similar
  ! datasets (such as the landuse_timeseries dataset)
  !
  ! !USES:
#include "shr_assert.h"
  use shr_kind_mod , only : r8 => shr_kind_r8
  use elm_varctl   , only : iulog
  use abortutils   , only : endrun
  use shr_log_mod  , only : errMsg => shr_log_errMsg
  use spmdMod      , only : masterproc
  !
  ! !PUBLIC TYPES:
  implicit none
  private
  save
  !
  ! !PUBLIC MEMBER FUNCTIONS:
  public :: check_sums_equal_1_3d  ! Confirm that sum(arr(n,t,:)) == 1 for all n
  public :: check_sums_equal_1_2d  ! Confirm that sum(arr(n,:)) == 1 for all n
  public :: convert_cft_to_pft  ! Conversion of crop CFT to natural veg PFT
  public :: collapse_crop_types ! Collapse unused crop types into types used in this run
  public :: collapse_crop_var   ! Collapse crop variables according to cft weights determined in previous "collapse" subroutines
  public :: convert_pft_to_cft  ! Conversion of crops from natural veg to CFT
  
  public :: zero_inactive_topounits
  interface zero_inactive_topounits
     module procedure zero_inactive_topounits_2d, zero_inactive_topounits_3d
  end interface
  !-----------------------------------------------------------------------

contains
  
  !-----------------------------------------------------------------------
  subroutine check_sums_equal_1_3d(arr, lb, name, caller, ntpu)
    ! Check fractions on active surface slots; padding is not a valid-data marker.
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    integer, intent(in) :: lb
    real(r8), intent(in) :: arr(lb:,:,:)
    character(len=*), intent(in) :: name, caller
    integer, optional, intent(in) :: ntpu(lb:)
    integer :: nl, t, counts(lb:ubound(arr,1))
    real(r8), parameter :: eps = 1.e-14_r8

    call get_topounit_counts(counts, size(arr,2), ntpu)
    do nl = lb, ubound(arr,1)
       do t = 1, counts(nl)
          if (.not. all(ieee_is_finite(arr(nl,t,:)))) then
             write(iulog,*) trim(caller), ': nonfinite ', trim(name), ' at gridcell=', nl, ' topounit=', t
             call endrun(msg='Nonfinite active topounit fractions: '//trim(name))
          end if
          if (any(arr(nl,t,:) < 0._r8) .or. any(arr(nl,t,:) > 1._r8 + eps)) then
             write(iulog,*) trim(caller), ': invalid ', trim(name), ' at gridcell=', nl, ' topounit=', t
             call endrun(msg='Out-of-range active topounit fractions: '//trim(name))
          end if
          if (abs(sum(arr(nl,t,:)) - 1._r8) > eps) then
             write(iulog,*) trim(caller), ' ERROR: sum of ', trim(name), ' not 1.0 at nl=', nl, ' and t=', t
             write(iulog,*) 'sum is: ', sum(arr(nl,t,:))
             call endrun(msg='Active topounit fractions do not sum to one: '//trim(name))
          end if
       end do
    end do
  end subroutine check_sums_equal_1_3d

  !-----------------------------------------------------------------------
  subroutine get_topounit_counts(counts, nslots, ntpu)
    ! Optional counts preserve the single-topounit and non-topological interfaces.
    integer, intent(out) :: counts(:)
    integer, intent(in) :: nslots
    integer, optional, intent(in) :: ntpu(:)

    counts = nslots
    if (present(ntpu)) then
       if (size(ntpu) /= size(counts)) call endrun(msg='topoPerGrid size mismatch')
       if (any(ntpu < 0) .or. any(ntpu > nslots)) call endrun(msg='Invalid topoPerGrid count')
       counts = ntpu
    end if
  end subroutine get_topounit_counts

  !-----------------------------------------------------------------------
  subroutine zero_inactive_topounits_2d(arr, lb, ntpu)
    integer, intent(in) :: lb
    real(r8), intent(inout) :: arr(lb:,:)
    integer, intent(in) :: ntpu(lb:)
    integer :: g, counts(lb:ubound(arr,1))

    call get_topounit_counts(counts, size(arr,2), ntpu)
    do g = lb, ubound(arr,1)
       arr(g,counts(g)+1:) = 0._r8
    end do
  end subroutine zero_inactive_topounits_2d

  !-----------------------------------------------------------------------
  subroutine zero_inactive_topounits_3d(arr, lb, ntpu)
    integer, intent(in) :: lb
    real(r8), intent(inout) :: arr(lb:,:,:)
    integer, intent(in) :: ntpu(lb:)
    integer :: g, counts(lb:ubound(arr,1))

    call get_topounit_counts(counts, size(arr,2), ntpu)
    do g = lb, ubound(arr,1)
       arr(g,counts(g)+1:,:) = 0._r8
    end do
  end subroutine zero_inactive_topounits_3d

!-----------------------------------------------------------------------
  subroutine check_sums_equal_1_2d(arr, lb, name, caller) ! Used by dyn_subgrid
    !
    ! !DESCRIPTION:
    ! Confirm that sum(arr(n,:)) == 1 for all n. If this isn't true for any n,
    ! abort with a message.
    !
    ! !ARGUMENTS:
    integer         , intent(in) :: lb           ! lower bound of the first dimension of arr
    real(r8)        , intent(in) :: arr(lb:,:)   ! array to check
    character(len=*), intent(in) :: name         ! name of array
    character(len=*), intent(in) :: caller       ! identifier of caller, for more meaningful error messages
    !
    ! !LOCAL VARIABLES:
    logical :: found
    integer :: nl
    integer :: nindx
    real(r8), parameter :: eps = 1.e-14_r8
    !-----------------------------------------------------------------------

    found = .false.

    do nl = lbound(arr, 1), ubound(arr, 1)
       if (abs(sum(arr(nl,:)) - 1._r8) > eps) then
          found = .true.
          nindx = nl
          exit
       end if
    end do

    if (found) then
       write(iulog,*) trim(caller), ' ERROR: sum of ', trim(name), ' not 1.0 at nl=', nindx
       write(iulog,*) 'sum is: ', sum(arr(nindx,:))
       call endrun(msg=errMsg(__FILE__, __LINE__))
    end if

  end subroutine check_sums_equal_1_2d

!-----------------------------------------------------------------------
  subroutine convert_cft_to_pft( begg, endg, cftsize, wt_cft, ntpu)
    !
    ! !DESCRIPTION:
    !        Convert generic crop types that were read in as seperate CFT's on
    !        a crop landunit, and put them on the vegetated landunit.
    ! !USES:
    use elm_varsur      , only : wt_lunit, wt_nat_patch
    use elm_varpar      , only : cft_size
    use elm_varpar      , only : natpft_size
    use landunit_varcon , only : istsoil, istcrop
    use topounit_varcon , only : max_topounits
    ! !ARGUMENTS:
    implicit none
    integer          , intent(in)    :: begg, endg
    integer          , intent(in)    :: cftsize          ! CFT size  ! this could be wrong if by input
    real(r8)         , intent(inout) :: wt_cft(begg:,:,:)  ! CFT weights
    !
    integer, optional, intent(in) :: ntpu(begg:)

    ! !LOCAL VARIABLES:
    integer :: counts(begg:endg)
    integer :: g, t    ! index
!-----------------------------------------------------------------------
    ! note (01-29-2024 by fmyuan@ornl.gov, cftsize --> elm_varpar:cft_size)
    SHR_ASSERT_ALL((ubound(wt_cft      ) == (/endg,max_topounits, cft_size          /)), errMsg(__FILE__, __LINE__))
    SHR_ASSERT_ALL((ubound(wt_nat_patch) == (/endg,max_topounits, natpft_size+cft_size/)), errMsg(__FILE__, __LINE__))

    call get_topounit_counts(counts, max_topounits, ntpu)
    call zero_inactive_topounits(wt_lunit, begg, counts)
    call zero_inactive_topounits(wt_nat_patch, begg, counts)
    call zero_inactive_topounits(wt_cft, begg, counts)

    do g = begg, endg
      do t = 1, counts(g)
       if ( wt_lunit(g,t,istcrop) > 0.0_r8 )then
          ! Move CFT over to PFT and do weighted average of the crop and soil parts
          wt_nat_patch(g,t,:)        = wt_nat_patch(g,t,:) * wt_lunit(g,t,istsoil)
          wt_cft(g,t,:)              = wt_cft(g,t,:) * wt_lunit(g,t,istcrop)
          wt_nat_patch(g,t,natpft_size:) = wt_cft(g,t,:)                                ! Add crop CFT's to end of natural veg PFT's
          wt_lunit(g,t,istsoil)      = (wt_lunit(g,t,istsoil) + wt_lunit(g,t,istcrop))  ! Add crop landunit to soil landunit
          wt_nat_patch(g,t,:)        =  wt_nat_patch(g,t,:) / wt_lunit(g,t,istsoil)
          wt_lunit(g,t,istcrop)      = 0.0_r8                                           ! Zero out crop CFT's
       else
          wt_nat_patch(g,t,natpft_size:) = 0.0_r8                                       ! Make sure generic crops are zeroed out
       end if
     end do
    end do

  end subroutine convert_cft_to_pft

  !-----------------------------------------------------------------------
  
  subroutine convert_pft_to_cft( begg, endg, ntpu)
   !
   ! THIS ROUTINE IS CURRENTLY NOT USED, SAVING FOR A RAINY DAY (RGK 07-2022) 
   ! 
   ! !DESCRIPTION:
   !        Moves the crops from the PFT landunit to their own landunit.
   !        The PCT of natural vegetation and crops are updated after creating
   !        the new crop landunit 
   ! !USES:
   use elm_varsur      , only : wt_lunit, wt_nat_patch, wt_cft
   use elm_varpar      , only : cft_size, cft_lb, cft_ub, surfpft_lb, surfpft_ub
   use landunit_varcon , only : istsoil, istcrop
   use topounit_varcon , only : max_topounits
   ! !ARGUMENTS:
   implicit none
   integer          , intent(in)    :: begg, endg
   !
   integer, optional, intent(in) :: ntpu(begg:)

   ! !LOCAL VARIABLES:
   integer :: counts(begg:endg)
   integer  :: g, c,t    ! index
   real(r8) :: wtpft_sum, wtcft_sum, tmp
   real(r8), parameter :: eps = 1.e-14_r8
   !-----------------------------------------------------------------------

    call get_topounit_counts(counts, max_topounits, ntpu)
    call zero_inactive_topounits(wt_lunit, begg, counts)
    call zero_inactive_topounits(wt_nat_patch, begg, counts)
    call zero_inactive_topounits(wt_cft, begg, counts)

   do g = begg, endg
      do t = 1, counts(g)
         if ( wt_lunit(g,t,istsoil) > 0.0_r8 ) then

            ! Determine the wt of CFTs
            wtcft_sum = 0.0_r8
            do c = cft_lb, cft_ub
               wtcft_sum = wtcft_sum + wt_cft(g,t,c)
            enddo

            if (wtcft_sum > 0.0_r8) then ! Crops are present in the PFTs

               ! Set the CFT landunit fraction and update the PFT landunit fraction
               wt_lunit(g,t,istcrop) = wtcft_sum/100._r8 * wt_lunit(g,t,istsoil)
               wt_lunit(g,t,istsoil) = wt_lunit(g,t,istsoil) - wt_lunit(g,t,istcrop)

            ! Update the CFT fraction w.r.t. CFT landunit
            tmp = 0._r8
            do c = cft_lb, cft_ub
               wt_cft(g,t,c) = wt_cft(g,t,c)/wtcft_sum * 100._r8
               tmp = tmp + wt_cft(g,t,c);
            enddo
            if (abs(tmp - 100._r8) > eps) then
               do c = cft_lb, cft_ub
                  wt_cft(g,t,c) = wt_cft(g,t,c) + (100._r8 - tmp)/cft_size
               enddo
            endif

            ! Determine the PFT fraction
            wtpft_sum = 0.0_r8
            do c = surfpft_lb, surfpft_ub
               wtpft_sum = wtpft_sum + wt_nat_patch(g,t,c)
            enddo

            if (wtpft_sum > 0.0_r8) then ! PFTs are present
               ! Update the PFT fraction w.r.t. new PFT landunit
               do c = surfpft_lb, surfpft_ub
                  wt_nat_patch(g,t,c) = wt_nat_patch(g,t,c)/wtpft_sum * 100._r8
               enddo
            else
               do c = surfpft_lb, surfpft_ub
                  wt_nat_patch(g,t,c) = 0._r8
               enddo
            endif
         else
            ! Crops are not present, so zero out the fraction of crops.
            ! Assign first CFT 100% and This will not have an impact because the
            ! fraction of crop landunit is zero.
            wt_cft(g,t,:) = 0.0_r8
            wt_cft(g,t,cft_lb) = 100.0_r8
         endif

      else
         ! Natural vegetation landunit is not present, so crop landunit is also
         ! not present
         wt_cft(g,t,:) = 0.0_r8
         wt_cft(g,t,cft_lb) = 100.0_r8
      end if
    end do
  end do

 end subroutine convert_pft_to_cft

 !-----------------------------------------------------------------------
  subroutine collapse_crop_var(crop_var, begg, endg, ntpu)
    !
    ! DESCRIPTION
    ! After collapse_crop_types, ensure that
    ! crop-related variables are consistent with the new crop weights (wt_cft).
    !
    ! List of crop-related variables (locally named crop_var):
    ! -
    !
    ! !USES:
    use elm_varpar, only: cft_lb, cft_ub, cft_size
    use pftvarcon , only: is_pft_known_to_model
    use topounit_varcon      , only : max_topounits   ! TKT
    !
    ! !ARGUMENTS:
    ! Use begg and endg rather than 'bounds', because bounds may not be
    ! available yet when this is called
    integer, intent(in) :: begg  ! Beginning grid cell index
    integer, intent(in) :: endg  ! Ending grid cell index

    ! Crop variable dimensioned [g, cft_lb:cft_lb+cft_size-1] modified in-place
    real(r8), intent(inout) :: crop_var(begg:, 1:,cft_lb:)

    integer, optional, intent(in) :: ntpu(begg:)

    ! !LOCAL VARIABLES:
    integer :: counts(begg:endg)
    integer :: g  ! gridcell index
    integer :: m  ! cft index
    integer :: t, t2

    character(len=*), parameter :: subname = 'collapse_crop_var'
    !-----------------------------------------------------------------------

    call get_topounit_counts(counts, max_topounits, ntpu)
    call zero_inactive_topounits(crop_var, begg, counts)

    if (cft_size > 0) then  ! The opposite applies only if use_fates

       SHR_ASSERT_ALL((ubound(crop_var) == (/endg, max_topounits, cft_ub/)),errMsg(__FILE__, __LINE__))

       do g = begg, endg
          do t2 = 1,counts(g)
             do m = cft_lb, cft_ub
                if (.not. is_pft_known_to_model(m)) then
                   crop_var(g,t2,m) = 0._r8
                end if
             end do
          end do
       end do

    end if

  end subroutine collapse_crop_var

 !-----------------------------------------------------------------------
  subroutine collapse_crop_types(wt_cft, fert_cft, fert_p_cft, begg, endg, verbose, ntpu)
    !
    ! !DESCRIPTION:
    ! Collapse unused crop types into types used in this run.
    !
    ! Should only be called if using prognostic crops - otherwise, wt_cft is meaningless
    !
    ! !USES:
    use elm_varctl , only : irrigate
    use elm_varpar , only : cft_lb, cft_ub, cft_size
    use pftvarcon  , only: is_pft_known_to_model
    use pftvarcon  , only : npcropmax, mergetoelmpft
    use topounit_varcon      , only : max_topounits
    !
    ! !ARGUMENTS:

    ! Note that we use begg and endg rather than 'bounds', because bounds may not be
    ! available yet when this is called
    integer, intent(in) :: begg     ! Beginning grid cell index
    integer, intent(in) :: endg     ! Ending grid cell index

    ! Weight and fertilizer of each CFT in each grid cell; dimensioned [g, cft_lb:cft_ub]
    ! This array is modified in-place
    real(r8), intent(inout) :: wt_cft(begg:,1:, cft_lb:)
    real(r8), intent(inout) :: fert_cft(begg:,1:, cft_lb:)
    real(r8), intent(inout) :: fert_p_cft(begg:, 1:, cft_lb:)

    logical, intent(in) :: verbose  ! If true, print some extra information
    !
    integer, optional, intent(in) :: ntpu(begg:)

    ! !LOCAL VARIABLES:
    integer :: counts(begg:endg)
    integer :: g, t,t2
    integer :: m
    real(r8) :: wt_cft_to
    real(r8) :: wt_cft_from
    real(r8) :: wt_cft_merge

    character(len=*), parameter :: subname = 'collapse_crop_types'
    !-----------------------------------------------------------------------

    SHR_ASSERT_ALL((ubound(wt_cft) == (/endg,max_topounits, cft_ub/)), errMsg(__FILE__, __LINE__))
    SHR_ASSERT_ALL((ubound(fert_cft) == (/endg,max_topounits, cft_ub/)), errMsg(__FILE__, __LINE__))
    SHR_ASSERT_ALL((ubound(fert_p_cft) == (/endg,max_topounits, cft_ub/)), errMsg(__FILE__, __LINE__))


    if (cft_size <= 0) then
       call endrun(msg = subname//' can only be called if cft_size > 0' // &
            errMsg(__FILE__, __LINE__))
    end if

    call get_topounit_counts(counts, max_topounits, ntpu)
    call zero_inactive_topounits(wt_cft, begg, counts)
    call zero_inactive_topounits(fert_cft, begg, counts)
    call zero_inactive_topounits(fert_p_cft, begg, counts)

    ! ------------------------------------------------------------------------
    ! If not using irrigation, merge irrigated CFTs into rainfed CFTs
    ! ------------------------------------------------------------------------
    if (.not. irrigate) then
       if (verbose .and. masterproc) then
          write(iulog,*) trim(subname)//' crop=.T. and irrigate=.F., so merging irrigated pfts with rainfed'
       end if
       
       do g = begg, endg
          ! Left Hand Side: merged rainfed+irrigated crop pfts from nc3crop to
          !                 npcropmax-1, stride 2
          ! Right Hand Side: rainfed crop pfts from nc3crop to npcropmax-1,
          !                  stride 2
          ! plus             irrigated crop pfts from nc3irrig to npcropmax,
          !                  stride 2
          ! where stride 2 means "every other"

          do t2 = 1, counts(g)
             wt_cft(g,t2, cft_lb:cft_ub-1:2) = &
               wt_cft(g,t2, cft_lb:cft_ub-1:2) + wt_cft(g,t2, cft_lb+1:cft_ub:2)
             wt_cft(g,t2, cft_lb+1:cft_ub:2)  = 0._r8
          end do
       end do

       call check_sums_equal_1_3d(wt_cft, begg, 'wt_cft', subname//': irrigation', counts)
    end if

    ! ------------------------------------------------------------------------
    ! Merge CFTs into the list of crops that ELM knows how to model
    ! ------------------------------------------------------------------------

    if (verbose .and. masterproc) then
       write(iulog, *) trim(subname) // ' merging wheat, barley, and rye into temperate cereals'
       write(iulog, *) trim(subname) // ' elm knows how to model corn, temperate cereals, and soybean'
       write(iulog, *) trim(subname) // ' all other crops are lumped with the generic crop pft'
    end if

    do g = begg, endg
       do t2 = 1,counts(g)
          do m = 1, npcropmax
             if (m /= mergetoelmpft(m)) then
                wt_cft_to                   = wt_cft(g,t2, mergetoelmpft(m))
                wt_cft_from                 = wt_cft(g,t2, m)
                wt_cft_merge                = wt_cft_to + wt_cft_from
                wt_cft(g,t2, mergetoelmpft(m)) = wt_cft_merge
                wt_cft(g,t2, m)                = 0._r8
                if (wt_cft_merge > 0._r8) then
                   fert_cft(g,t2,mergetoelmpft(m)) = (wt_cft_to * fert_cft(g,t2,mergetoelmpft(m)) + &
                                                   wt_cft_from * fert_cft(g,t2,m)) / wt_cft_merge
                   fert_p_cft(g,t2,mergetoelmpft(m)) = (wt_cft_to * fert_p_cft(g,t2,mergetoelmpft(m)) + &
                                                   wt_cft_from * fert_p_cft(g,t2,m)) / wt_cft_merge
                 end if
                is_pft_known_to_model(m) = .false.
             end if
          end do
       end do
    end do

    call check_sums_equal_1_3d(wt_cft, begg, 'wt_cft', subname//': mergetoelmpft', counts)
  end subroutine collapse_crop_types

end module surfrdUtilsMod
