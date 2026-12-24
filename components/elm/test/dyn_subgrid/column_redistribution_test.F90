#define SHR_ASSERT_ALL(condition, message) call assert_all(condition, message)
module redistribution_test_types
  use iso_fortran_env, only : real64
  implicit none
  integer, parameter :: r8 = real64, iulog = 6
  character(*), parameter :: namec = 'column', sourcefile = 'extracted model source'

  type bounds_type
     integer :: begg, endg, begt, endt, begc, endc
  end type

  type column_state_updater_type
     real(r8), allocatable :: cwtgcell_old(:), cwtgcell_new(:), area_gained_col(:)
     logical :: any_changes(1)
  end type

  type column_properties
     integer, allocatable :: gridcell(:), topounit(:)
  end type
  type(column_properties) :: col_pp

contains

  function errMsg(file, line) result(message)
    character(*), intent(in) :: file
    integer, intent(in) :: line
    character(256) :: message
    write(message, '(a,":",i0)') file, line
  end function

  subroutine endrun(message, decomp_index, elmlevel, msg)
    character(*), optional, intent(in) :: message, elmlevel, msg
    integer, optional, intent(in) :: decomp_index
    if (present(message)) print *, message
    if (present(msg)) print *, msg
    if (present(decomp_index)) print *, elmlevel, decomp_index
    error stop 'Unexpected model abort'
  end subroutine

  subroutine assert_all(condition, message)
    logical, intent(in) :: condition(:)
    character(*), intent(in) :: message
    if (.not. all(condition)) then
       print *, message
       error stop 'Model assertion failed'
    end if
  end subroutine

! INSERT_SOURCE_ROUTINES

end module

program column_redistribution_test
  use redistribution_test_types
  implicit none
  type(bounds_type) :: bounds
  type(column_state_updater_type) :: updater

  call test_single_topounit()
  call test_grid_based_multiple_cells()
  call test_multiple_topounits()
  call test_unequal_areas()
  call test_mixed_gridcells()
  call test_multiple_donors()
  call test_no_changes()
  call test_zero_area()
  call test_fractional_area()
  call test_special_landunits()
  print *, 'PASS: all column redistribution tests'

contains

  subroutine setup(grid, topo, old_weights, new_weights)
    integer, intent(in) :: grid(:), topo(:)
    real(r8), intent(in) :: old_weights(:), new_weights(:)
    integer :: n

    n = size(grid)
    bounds%begg = 7
    bounds%endg = bounds%begg + maxval(grid) - 1
    bounds%begt = 13
    bounds%endt = bounds%begt + maxval(topo) - 1
    bounds%begc = 21
    bounds%endc = bounds%begc + n - 1
    if (allocated(col_pp%gridcell)) then
       deallocate(col_pp%gridcell, col_pp%topounit)
       deallocate(updater%cwtgcell_old, updater%cwtgcell_new, updater%area_gained_col)
    end if
    allocate(col_pp%gridcell(bounds%begc:bounds%endc), col_pp%topounit(bounds%begc:bounds%endc))
    allocate(updater%cwtgcell_old(bounds%begc:bounds%endc), updater%cwtgcell_new(bounds%begc:bounds%endc))
    allocate(updater%area_gained_col(bounds%begc:bounds%endc))
    col_pp%gridcell = bounds%begg + grid - 1
    col_pp%topounit = bounds%begt + topo - 1
    updater%cwtgcell_old = old_weights
    updater%cwtgcell_new = new_weights
    updater%area_gained_col = new_weights - old_weights
    updater%any_changes = any(new_weights /= old_weights)
  end subroutine

  subroutine check_close(actual, expected, label)
    real(r8), intent(in) :: actual(:), expected(:)
    character(*), intent(in) :: label
    if (any(abs(actual - expected) > 1.e-12_r8 * max(1._r8, abs(expected)))) then
       print *, 'FAIL: ', label
       print *, 'actual:   ', actual
       print *, 'expected: ', expected
       error stop 1
    end if
  end subroutine

  subroutine check_mass(before, after, label, fraction_old, fraction_new)
    real(r8), intent(in) :: before(:), after(:)
    character(*), intent(in) :: label
    real(r8), optional, intent(in) :: fraction_old(:), fraction_new(:)
    real(r8) :: old_mass(size(before)), new_mass(size(after))
    real(r8) :: grid_old(bounds%begg:bounds%endg), grid_new(bounds%begg:bounds%endg)
    real(r8) :: topo_old(bounds%begt:bounds%endt), topo_new(bounds%begt:bounds%endt)
    real(r8) :: topo_area, aggregate
    integer :: g, t, c, i

    old_mass = before * updater%cwtgcell_old
    new_mass = after * updater%cwtgcell_new
    if (present(fraction_old)) old_mass = old_mass * fraction_old
    if (present(fraction_new)) new_mass = new_mass * fraction_new
    grid_old = 0._r8
    grid_new = 0._r8
    topo_old = 0._r8
    topo_new = 0._r8
    do c = bounds%begc, bounds%endc
       i = c - bounds%begc + 1
       g = col_pp%gridcell(c)
       t = col_pp%topounit(c)
       grid_old(g) = grid_old(g) + old_mass(i)
       grid_new(g) = grid_new(g) + new_mass(i)
       topo_old(t) = topo_old(t) + old_mass(i)
       topo_new(t) = topo_new(t) + new_mass(i)
    end do
    call check_close(topo_new, topo_old, label // ': topounit conservation')
    call check_close(grid_new, grid_old, label // ': gridcell conservation')

    do g = bounds%begg, bounds%endg
       aggregate = 0._r8
       do t = bounds%begt, bounds%endt
          topo_area = 0._r8
          do c = bounds%begc, bounds%endc
             if (col_pp%gridcell(c) == g .and. col_pp%topounit(c) == t) then
                topo_area = topo_area + updater%cwtgcell_new(c)
             end if
          end do
          if (topo_area > 0._r8) aggregate = aggregate + topo_area * (topo_new(t) / topo_area)
       end do
       call check_close([aggregate], [grid_new(g)], label // ': area-weighted gridcell aggregate')
    end do
    print *, 'PASS: ', label
  end subroutine

  subroutine test_single_topounit()
    real(r8) :: before(4), var(4), adjustment(4)
    call setup([1,1,1,1], [1,1,1,1], [.4_r8,.1_r8,.4_r8,.1_r8], [.3_r8,.2_r8,.3_r8,.2_r8])
    before = [10._r8,0._r8,100._r8,0._r8]
    var = before
    call update_column_state_no_special_handling(updater, bounds, 1, var, adjustment=adjustment)
    call check_close(var, [10._r8,27.5_r8,100._r8,27.5_r8], 'single topounit: legacy result')
    if (any(var /= [10._r8,27.5_r8,100._r8,27.5_r8])) error stop 'Single-topounit reference is not exact'
    call check_close(adjustment, var-before, 'single topounit: adjustments')
    call check_mass(before, var, 'single topounit')
  end subroutine

  subroutine test_grid_based_multiple_cells()
    real(r8) :: before(4), var(4)
    call setup([1,1,2,2], [1,1,2,2], [.8_r8,.2_r8,.8_r8,.2_r8], [.6_r8,.4_r8,.6_r8,.4_r8])
    before = [10._r8,0._r8,100._r8,0._r8]
    var = before
    call update_column_state_no_special_handling(updater, bounds, 1, var)
    call check_close(var, [10._r8,5._r8,100._r8,50._r8], 'grid-based configuration')
    call check_mass(before, var, 'one topounit per gridcell everywhere')
  end subroutine

  subroutine test_multiple_topounits()
    real(r8) :: before(4), var(4)
    call setup([1,1,1,1], [1,1,2,2], [.4_r8,.1_r8,.4_r8,.1_r8], [.3_r8,.2_r8,.3_r8,.2_r8])
    before = [10._r8,0._r8,100._r8,0._r8]
    var = before
    call update_column_state_no_special_handling(updater, bounds, 1, var)
    call check_close(var, [10._r8,5._r8,100._r8,50._r8], 'two topounits: no cross-topounit mixing')
    call check_mass(before, var, 'two equal-area topounits')
  end subroutine

  subroutine test_unequal_areas()
    real(r8) :: before(4), var(4)
    call setup([1,1,1,1], [1,1,2,2], [.16_r8,.04_r8,.64_r8,.16_r8], [.12_r8,.08_r8,.48_r8,.32_r8])
    before = [10._r8,0._r8,100._r8,0._r8]
    var = before
    call update_column_state_no_special_handling(updater, bounds, 1, var)
    call check_close(var, [10._r8,5._r8,100._r8,50._r8], 'unequal areas: local concentrations')
    call check_mass(before, var, '20/80 percent topounits')
  end subroutine

  subroutine test_mixed_gridcells()
    real(r8) :: before(6), var(6)
    call setup([1,1,2,2,2,2], [1,1,2,2,3,3], &
         [.8_r8,.2_r8,.16_r8,.04_r8,.64_r8,.16_r8], [.6_r8,.4_r8,.12_r8,.08_r8,.48_r8,.32_r8])
    before = [1000._r8,0._r8,10._r8,0._r8,100._r8,0._r8]
    var = before
    call update_column_state_no_special_handling(updater, bounds, 1, var)
    call check_close(var, [1000._r8,500._r8,10._r8,5._r8,100._r8,50._r8], 'mixed gridcells')
    call check_mass(before, var, 'mixed single/multiple topounits, nonunit bounds')
  end subroutine

  subroutine test_multiple_donors()
    real(r8) :: before(4), var(4)
    call setup([1,1,1,1], [1,1,1,1], [.4_r8,.4_r8,.1_r8,.1_r8], [.2_r8,.3_r8,.3_r8,.2_r8])
    before = [10._r8,40._r8,0._r8,0._r8]
    var = before
    call update_column_state_no_special_handling(updater, bounds, 1, var)
    call check_close(var, [10._r8,40._r8,40._r8/3._r8,10._r8], 'multiple donors/recipients')
    call check_mass(before, var, 'multiple donors/recipients')
  end subroutine

  subroutine test_no_changes()
    real(r8) :: before(4), var(4), adjustment(4)
    call setup([1,1,1,1], [1,1,2,2], [.4_r8,.1_r8,.4_r8,.1_r8], [.3_r8,.2_r8,.4_r8,.1_r8])
    before = [10._r8,0._r8,100._r8,30._r8]
    var = before
    call update_column_state_no_special_handling(updater, bounds, 1, var)
    if (any(var(3:4) /= before(3:4))) error stop 'Unchanged topounit was modified'
    call check_mass(before, var, 'one unchanged topounit')
    updater%cwtgcell_old = updater%cwtgcell_new
    updater%area_gained_col = 0._r8
    updater%any_changes = .false.
    before = var
    adjustment = -1._r8
    call update_column_state_no_special_handling(updater, bounds, 1, var, adjustment=adjustment)
    if (any(var /= before) .or. any(adjustment /= 0._r8)) error stop 'No-change path failed'
    print *, 'PASS: no changes'
  end subroutine

  subroutine test_zero_area()
    real(r8) :: before(4), var(4)
    call setup([1,1,1,1], [1,1,2,2], [.8_r8,.2_r8,0._r8,0._r8], [.6_r8,.4_r8,0._r8,0._r8])
    before = [10._r8,0._r8,100._r8,30._r8]
    var = before
    call update_column_state_no_special_handling(updater, bounds, 1, var)
    call check_close(var, [10._r8,5._r8,100._r8,30._r8], 'zero-area topounit')
    call check_mass(before, var, 'zero-area topounit')
    call setup([1,1], [1,1], [1._r8,0._r8], [0._r8,1._r8])
    var(1:2) = [10._r8,0._r8]
    call update_column_state_no_special_handling(updater, bounds, 1, var(1:2))
    call check_close(var(1:2), [10._r8,10._r8], 'disappearing/initiating column')
    call check_mass([10._r8,0._r8], var(1:2), 'disappearing/initiating column')
  end subroutine

  subroutine test_fractional_area()
    real(r8) :: before(4), var(4), f_old(4), f_new(4), adjustment(4)
    call setup([1,1,1,1], [1,1,2,2], [.4_r8,.1_r8,.4_r8,.1_r8], [.3_r8,.2_r8,.3_r8,.2_r8])
    f_old = [.2_r8,.8_r8,.9_r8,.1_r8]
    f_new = f_old
    call update_column_state_no_special_handling(updater, bounds, 1, f_new)
    call check_mass(f_old, f_new, 'fractional area itself')
    before = [10._r8,20._r8,100._r8,200._r8]
    var = before
    call update_column_state_no_special_handling(updater, bounds, 1, var, &
         fractional_area_old=f_old, fractional_area_new=f_new, adjustment=adjustment)
    call check_close(var, [10._r8,18._r8,100._r8,110._r8], 'fractional-area concentrations')
    call check_close(adjustment, var*f_new-before*f_old, 'fractional-area adjustments')
    call check_mass(before, var, 'fractional-area mass', f_old, f_new)

    f_old = 0._r8
    f_new = 0._r8
    var = before
    call update_column_state_no_special_handling(updater, bounds, 1, var, &
         fractional_area_old=f_old, fractional_area_new=f_new)
    call check_close(var, before, 'zero fractional area')
    print *, 'PASS: zero fractional area'
  end subroutine

  subroutine test_special_landunits()
    real(r8) :: vals(4), var(4), fractions(4), non_conserved(1)
    logical :: valid(4), prognostic(4)
    call setup([1,1,1,1], [1,1,2,2], [.16_r8,.04_r8,.64_r8,.16_r8], [.12_r8,.08_r8,.48_r8,.32_r8])
    valid = .true.
    fractions = 1._r8
    prognostic = [.false.,.true.,.true.,.false.]
    vals = [10._r8,0._r8,100._r8,0._r8]
    var = vals
    non_conserved = 7._r8
    call update_column_state(updater, bounds, vals, valid, prognostic, fractions, fractions, var, non_conserved)
    call check_close(var, [10._r8,5._r8,100._r8,0._r8], 'special donor/recipient locality')
    call check_close(non_conserved, [22.6_r8], 'gridcell-area nonconserved mass accumulation')
    print *, 'PASS: special landunit bookkeeping retains gridcell-area units'
  end subroutine

end program
