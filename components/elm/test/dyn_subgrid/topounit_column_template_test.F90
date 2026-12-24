module decompMod
  implicit none
  type bounds_type
     integer :: begc, endc
  end type
end module

module elm_varcon
  implicit none
  integer, parameter :: ispval = -999
end module

module landunit_varcon
  implicit none
  integer, parameter :: istsoil = 1
end module

module ColumnType
  implicit none
  type column_properties
     integer, allocatable :: topounit(:)
  end type
  type(column_properties) :: col_pp
end module

module TopounitType
  implicit none
  type topounit_properties
     integer, allocatable :: landunit_indices(:,:)
  end type
  type(topounit_properties) :: top_pp
end module

module LandunitType
  implicit none
  type landunit_properties
     integer, allocatable :: coli(:), colf(:)
  end type
  type(landunit_properties) :: lun_pp
end module

module topounit_column_template_test_mod
  use elm_varcon, only : ispval
  use decompMod, only : bounds_type
  use ColumnType, only : col_pp
  use TopounitType, only : top_pp
  use LandunitType, only : lun_pp
  implicit none
  integer, parameter :: TEMPLATE_NONE_FOUND = ispval
contains

! INSERT_SOURCE_ROUTINES

end module

program topounit_column_template_test
  use decompMod, only : bounds_type
  use ColumnType, only : col_pp
  use TopounitType, only : top_pp
  use LandunitType, only : lun_pp
  use elm_varcon, only : ispval
  use topounit_column_template_test_mod, only : template_col_from_natveg_array, &
       TEMPLATE_NONE_FOUND
  implicit none
  type(bounds_type) :: bounds
  logical :: active(21:25)
  integer :: templates(21:25)

  bounds%begc = 21
  bounds%endc = 25
  allocate(col_pp%topounit(21:25))
  allocate(top_pp%landunit_indices(1:1,13:14))
  allocate(lun_pp%coli(31:32), lun_pp%colf(31:32))

  col_pp%topounit(21:22) = 13
  col_pp%topounit(23:25) = 14
  top_pp%landunit_indices(1,13) = 31
  top_pp%landunit_indices(1,14) = 32
  lun_pp%coli(31) = 21
  lun_pp%colf(31) = 22
  lun_pp%coli(32) = 23
  lun_pp%colf(32) = 24

  active = [.false., .true., .true., .false., .false.]
  call template_col_from_natveg_array(bounds, active, templates)
  if (templates(25) /= 23) error stop 'Template crossed into another topounit'
  if (templates(21) /= 22 .or. templates(23) /= 23) then
     error stop 'Template lookup did not select the active column in each topounit'
  end if

  active(23) = .false.
  call template_col_from_natveg_array(bounds, active, templates)
  if (templates(25) /= TEMPLATE_NONE_FOUND .or. templates(25) /= ispval) then
     error stop 'Missing local template fell back to another topounit'
  end if

  print *, 'PASS: dynamic column templates remain within their topounit'
end program
