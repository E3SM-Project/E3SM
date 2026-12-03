! Supply the shared utility interfaces for isolated driver-wrapper tests.
! Coupled drivers use the real csm_share modules.
module shr_sys_mod
  use perf_utils, only: shr_sys_abort
  implicit none
end module

module shr_mpi_mod
  use perf_utils, only: shr_mpi_bcast, shr_sys_abort
  use mpi
  implicit none
  interface shr_mpi_bcast
    module procedure broadcast_string
  end interface
contains
  subroutine broadcast_string(value, communicator)
    character(len=*), intent(inout) :: value
    integer, intent(in) :: communicator
    integer :: ierr
    call MPI_Bcast(value, len(value), MPI_CHARACTER, 0, communicator, ierr)
    if (ierr /= MPI_SUCCESS) call shr_sys_abort('test support: string broadcast failed')
  end subroutine
end module

module shr_nl_mod
  use perf_utils, only: shr_nl_find_group_name => find_group_name
  implicit none
end module
