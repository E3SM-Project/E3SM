!> Drives an emulator through emulator_cpl7_mod with MCT-shaped attribute
!> vectors (rAttr(nflds, lsize)) on any number of ranks, with global ids
!> interleaved across ranks, and checks:
!>  - every column comes back to the rank and point it came from;
!>  - imports reach the model and exports land in the right field;
!>  - the model receives the time;
!>  - coupler fields the emulator does not produce stay zero;
!>  - a field name the coupler lacks is refused with the name.
!> Usage: test_cpl7_cap FIXTURE_DIR
program test_cpl7_cap
   use mpi
   use emulator_cpl7_mod
   implicit none

   integer, parameter :: gsize = 37
   character(len=*), parameter :: x2c_fields = 'Sx_t:Sf_ofrac:Sf_lfrac'
   character(len=*), parameter :: c2x_fields = 'Sa_z:Sa_tbot:Faxa_lwdn:Sa_pbot:Faxa_snowc'
   type(emulator_cpl7_type) :: emu
   real(8), allocatable, target :: x2c(:,:), c2x(:,:)
   integer, allocatable :: gids(:)
   integer :: ierr, rank, nranks, lsize, g, p, rc, failures
   character(len=4096) :: msg, summary
   character(len=1024) :: dir

   call MPI_Init(ierr)
   call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
   call MPI_Comm_size(MPI_COMM_WORLD, nranks, ierr)
   call get_command_argument(1, dir)
   failures = 0

   ! Interleaved: rank r holds gids r+1, r+1+nranks, ...
   lsize = 0
   do g = rank + 1, gsize, nranks
      lsize = lsize + 1
   end do
   allocate(gids(lsize), x2c(3, lsize), c2x(5, lsize))
   p = 0
   do g = rank + 1, gsize, nranks
      p = p + 1
      gids(p) = g
      x2c(1, p) = 250.0d0 + g        ! Sx_t
      x2c(2, p) = -1.0d0             ! Sf_ofrac (not an emulator input)
      x2c(3, p) = 0.01d0 * g         ! Sf_lfrac
   end do
   c2x = 0.0d0

   call emulator_cpl7_init(emu, MPI_COMM_WORLD, trim(dir)//'/cpl7_fixture_config.yaml', &
      trim(dir)//'/cpl7_fixture_plan.yaml', gids, gsize, 1800, x2c_fields, x2c, c2x_fields, c2x, &
      summary, msg, rc)
   call check(rc == 0, 'init: '//trim(msg))
   if (rank == 0) write(*,'(a)') 'summary: '//trim(summary)
   call check(index(summary, 'Sa_z') > 0 .and. index(summary, 'Faxa_snowc') > 0, &
      'summary lists the fields not produced')

   call emulator_cpl7_step(emu, 19950101, 1800, msg, rc)
   call check(rc == 0, 'step: '//trim(msg))
   do p = 1, lsize
      g = gids(p)
      call check(c2x(3, p) == dble(g - 1), 'Faxa_lwdn is the global index')
      call check(abs(c2x(2, p) - (250.0d0 + g + 10.0d0 * g)) < 1d-9, 'Sa_tbot = Sx_t + 1000 Sf_lfrac')
      call check(abs(c2x(4, p) - (19950101d0 + 1800d0 / 86400d0)) < 1d-6, 'the model got the time')
      call check(c2x(1, p) == 0.0d0 .and. c2x(5, p) == 0.0d0, 'unproduced fields stay zero')
   end do
   call emulator_cpl7_final(emu)

   ! A config naming a field the coupler does not carry
   call emulator_cpl7_init(emu, MPI_COMM_WORLD, trim(dir)//'/cpl7_fixture_badname.yaml', &
      trim(dir)//'/cpl7_fixture_plan.yaml', gids, gsize, 1800, x2c_fields, x2c, c2x_fields, c2x, &
      summary, msg, rc)
   call check(rc /= 0 .and. index(msg, "'Sf_lfrc' is not in the coupler's imports") > 0 &
      .and. index(msg, 'Sf_lfrac') > 0, 'bad name refused with near misses: '//trim(msg))

   ! Restart: three steps, save, a new emulator restores, the fourth step continues the count
   call emulator_cpl7_init(emu, MPI_COMM_WORLD, trim(dir)//'/cpl7_fixture_restart.yaml', &
      trim(dir)//'/cpl7_fixture_restart_plan.yaml', gids, gsize, 1800, x2c_fields, x2c, c2x_fields, c2x, &
      summary, msg, rc)
   call check(rc == 0, 'restart init: '//trim(msg))
   do p = 1, 3
      call emulator_cpl7_step(emu, 19950101, 1800 * p, msg, rc)
   end do
   call emulator_cpl7_write_restart(emu, 'test_cpl7_cap.r.txt', msg, rc)
   call check(rc == 0, 'write_restart: '//trim(msg))
   call emulator_cpl7_final(emu)
   call emulator_cpl7_init(emu, MPI_COMM_WORLD, trim(dir)//'/cpl7_fixture_restart.yaml', &
      trim(dir)//'/cpl7_fixture_restart_plan.yaml', gids, gsize, 1800, x2c_fields, x2c, c2x_fields, c2x, &
      summary, msg, rc)
   call emulator_cpl7_read_restart(emu, 'test_cpl7_cap.r.txt', msg, rc)
   call check(rc == 0, 'read_restart: '//trim(msg))
   call emulator_cpl7_step(emu, 19950101, 7200, msg, rc)
   call check(all(c2x(1, :) == 4.0d0), 'the restored model continues its count')
   call emulator_cpl7_read_restart(emu, 'no_such_restart.txt', msg, rc)
   call check(rc /= 0 .and. index(msg, 'no_such_restart.txt') > 0, 'a missing restart is reported: '//trim(msg))
   call emulator_cpl7_final(emu)

   call MPI_Allreduce(MPI_IN_PLACE, failures, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
   if (rank == 0) write(*,'(a,i0,a,i0,a)') 'test_cpl7_cap: ', failures, ' failures on ', nranks, ' ranks'
   call MPI_Finalize(ierr)
   if (failures > 0) stop 1

contains

   subroutine check(ok, what)
      logical, intent(in) :: ok
      character(len=*), intent(in) :: what
      if (.not. ok) then
         failures = failures + 1
         if (failures < 10) write(*,'(a,i0,2a)') 'FAIL on rank ', rank, ': ', trim(what)
      end if
   end subroutine check

end program test_cpl7_cap
