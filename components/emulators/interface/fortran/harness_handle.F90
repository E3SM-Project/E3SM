module harness_handle_mod
   use iso_c_binding, only: c_ptr, c_null_ptr, c_int, c_char, &
                            c_null_char, c_associated
   use api_functions_mod
   implicit none
   private

   public :: EMULATOR_REAL64, EMULATOR_INT32, &
             harness_handle, dimension_desc, grid_desc, process_run_opts

   enum, bind(C)
      enumerator :: EMULATOR_REAL64 = 0
      enumerator :: EMULATOR_INT32 = 1
   end enum

   type, public :: harness_handle
      private
      type(c_ptr) :: handle = c_null_ptr
   contains
      procedure :: init
      procedure :: add_bindings
      procedure :: add_process
      procedure :: register_field
      procedure :: initialize
      procedure :: import_to_external
      procedure :: export_from_external
      procedure :: run_process
      final :: finalize
   end type

   type :: field_view
     type(c_ptr) :: data
   end type

   type :: external_field
     character(len=128) :: name
     type(field_view)   :: data
   end type

   type :: external_bindings
     type(external_field), dimension(:), pointer :: to_external
     type(external_field), dimension(:), pointer :: from_external
   end type

   type :: dimension_desc
     character(len=128) :: name
     integer            :: local_extent
     integer            :: global_extent
   end type

   type :: grid_desc
     integer :: grid_type
     logical :: use_moab
     integer :: nx, ny
     integer :: num_global_columns, num_local_columns
     integer :: mpi_comm
     integer :: id

     type(dimension_desc), dimension(:), pointer :: dimensions
     integer,              dimension(:), pointer :: col_gids
     real,                 dimension(:), pointer :: lat
     real,                 dimension(:), pointer :: lon
     real,                 dimension(:), pointer :: area
   end type

   type :: process_run_opts
      real    :: dt
      integer :: coupling_interval
      integer :: ymd
      integer :: tod
   end type

contains

   subroutine init(self)
      class(harness_handle), intent(inout) :: self

      if (c_associated(self%handle)) error stop "Harness already created"

      self%handle = c_harness_create()
      if (.not. c_associated(self%handle)) error stop "Harness creation failed"
   end subroutine

   subroutine import_to_external(self)
      class(harness_handle), intent(in) :: self

      if (.not. c_associated(self%handle)) error stop "Harness not created"

      call c_harness_import_to_external(self%handle)
   end subroutine

   subroutine export_from_external(self)
      class(harness_handle), intent(in) :: self

      if (.not. c_associated(self%handle)) error stop "Harness not created"

      call c_harness_export_from_external(self%handle)
   end subroutine

   subroutine register_field(self, name, extent, dtype, ptr)
      class(harness_handle), intent(in) :: self
      character(len=*), intent(in) :: name
      integer(c_int), intent(in) :: extent, dtype
      type(c_ptr), intent(in) :: ptr

      if (.not. c_associated(self%handle)) error stop "Harness not created"

      call c_harness_register_field(self%handle, trim(name)//c_null_char, &
                                    extent, dtype, ptr)
   end subroutine

   subroutine add_bindings(self, bindings)
      class(harness_handle),   intent(in) :: self
      type(external_bindings), intent(in) :: bindings

      type(external_bindings_c) :: bindings_c

      if (.not. c_associated(self%handle)) error stop "Harness not created"

      bindings_c = external_bindings_c(               &
        to_size = size(bindings%to_external),         &
        from_size = size(bindings%from_external),     &
        to_external = c_loc(bindings%to_external),    &
        from_external = c_loc(bindings%from_external) &
      )
      call c_harness_add_bindings(self%handle, bindings_c)
   end subroutine

   subroutine add_process(self, run_opts, grid, emulator_config_path)
      class(harness_handle),  intent(in) :: self
      type(process_run_opts), intent(in) :: run_opts
      type(grid_desc),        intent(in) :: grid
      character, target,      intent(in) :: emulator_config_path(*)

      type(process_descriptor_c) :: desc_c

      if (.not. c_associated(self%handle)) error stop "Harness not created"

      desc_c = process_descriptor_c(                        &
         run_opts = process_run_opts_c(                     &
            dt = run_opts%dt,                               &
            coupling_interval = run_opts%coupling_interval, &
            ymd = run_opts%ymd,                             &
            tod = run_opts%tod                              &
         ),                                                 &
         grid = grid_desc_c(                                &
            grid_type = grid%grid_type,                     &
            use_moab = grid%use_moab,                       &
            nx = grid%nx,                                   &
            ny = grid%ny,                                   &
            num_global_columns = grid%num_global_columns,   &
            num_local_columns  = grid%num_local_columns,    &
            mpi_comm           = grid%mpi_comm,             &
            id                 = grid%id,                   &
            num_dimensions     = size(grid%dimensions),     &
            dimensions         = c_loc(grid%dimensions),    &
            col_gids           = c_loc(grid%col_gids),      &
            lat                = c_loc(grid%lat),           &
            lon                = c_loc(grid%lon),           &
            area               = c_loc(grid%area)           &
         ),                                                 &
         emulator_config_path = c_loc(emulator_config_path) &
      )

      call c_harness_add_process(self%handle, desc_c)
   end subroutine

   subroutine initialize(self, coupling_plan_path)
      class(harness_handle), intent(in) :: self
      character(len=*),      intent(in) :: coupling_plan_path
      call c_harness_initialize(self%handle, coupling_plan_path)
   end subroutine

   subroutine run_process(self, name, ymd, tod)
      class(harness_handle), intent(in) :: self
      character(len=*),      intent(in) :: name
      integer,               intent(in) :: ymd, tod
      call c_harness_run_process(self%handle, name, ymd, tod)
   end subroutine

   subroutine finalize(self)
      type(harness_handle), intent(inout) :: self

      if (c_associated(self%handle)) then
         call c_harness_destroy(self%handle)
         self%handle = c_null_ptr
      end if
   end subroutine

end module harness_handle_mod

