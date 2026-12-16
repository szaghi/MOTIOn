!< MOTIOn, XDMF/HDF5 file object class.
module motion_xh5f_file_object
!< MOTIOn, XDMF/HDF5 file object class.

use motion_error_object
use motion_file_abst_object
use motion_hdf5_file_object
use motion_xdmf_file_object
use penf
use stringifor

implicit none
private
public :: xh5f_file_object
public :: XH5F_PARAMETERS

type :: xh5f_parameters_object
   !< Global named constants (paramters) class (container) of XH5F syntax.
   character(9)  :: XH5F_BLOCK_CARTESIAN         = 'cartesian'
   character(17) :: XH5F_BLOCK_CARTESIAN_UNIFORM = 'cartesian_uniform'
   character(11) :: XH5F_BLOCK_CURVILINEAR       = 'curvilinear'
endtype xh5f_parameters_object
type(xh5f_parameters_object), parameter :: XH5F_PARAMETERS=xh5f_parameters_object() !< List of XH5F named constants.

type, extends(file_base_object) :: xh5f_file_object
   !< XDMF/HDF5 file object class.
   type(hdf5_file_object) :: hdf5             !< HDF5 file handler.
   type(xdmf_file_object) :: xdmf             !< XDMF file handler.
   logical                :: with_xdmf=.true. !< Sentinel to exclude XDMF file.
   contains
      ! file methods
      procedure, pass(self) :: close_file !< Close XH5F file.
      procedure, pass(self) :: open_file  !< Open XH5F file.
      ! data methods
      procedure, pass(self) :: close_block                !< Close block.
      procedure, pass(self) :: close_grid                 !< Close grid.
      procedure, pass(self) :: open_grid                  !< Open grid.
      procedure, pass(self) :: open_block                 !< Open block.
      procedure, pass(self) :: save_block_field_xdmf_tags !< Save field in block, only XDMF tags.
      generic               :: load_block_field =>      &
                               load_block_field_R8P_0D, &
                               load_block_field_R8P_3D, &
                               load_block_field_R8P_4D, &
                               load_block_field_R4P_0D, &
                               load_block_field_R4P_3D, &
                               load_block_field_R4P_4D, &
                               load_block_field_I8P_0D, &
                               load_block_field_I8P_3D, &
                               load_block_field_I8P_4D, &
                               load_block_field_I4P_0D, &
                               load_block_field_I4P_3D, &
                               load_block_field_I4P_4D, &
                               load_block_field_I2P_0D, &
                               load_block_field_I2P_3D, &
                               load_block_field_I2P_4D, &
                               load_block_field_I1P_0D, &
                               load_block_field_I1P_3D, &
                               load_block_field_I1P_4D    !< Load field in block.
      generic               :: save_block_field =>      &
                               save_block_field_R8P_0D, &
                               save_block_field_R8P_3D, &
                               save_block_field_R8P_4D, &
                               save_block_field_R4P_0D, &
                               save_block_field_R4P_3D, &
                               save_block_field_R4P_4D, &
                               save_block_field_I8P_0D, &
                               save_block_field_I8P_3D, &
                               save_block_field_I8P_4D, &
                               save_block_field_I4P_0D, &
                               save_block_field_I4P_3D, &
                               save_block_field_I4P_4D, &
                               save_block_field_I2P_0D, &
                               save_block_field_I2P_3D, &
                               save_block_field_I2P_4D, &
                               save_block_field_I1P_0D, &
                               save_block_field_I1P_3D, &
                               save_block_field_I1P_4D    !< Save field in block.
      ! private methods
      procedure, pass(self), private :: close_xdmf !< Close the XDMF file.
      procedure, pass(self), private :: load_block_field_R8P_0D !< Load field in block, kind R8P, rank 0D.
      procedure, pass(self), private :: load_block_field_R8P_3D !< Load field in block, kind R8P, rank 3D.
      procedure, pass(self), private :: load_block_field_R8P_4D !< Load field in block, kind R8P, rank 4D.
      procedure, pass(self), private :: load_block_field_R4P_0D !< Load field in block, kind R4P, rank 0D.
      procedure, pass(self), private :: load_block_field_R4P_3D !< Load field in block, kind R4P, rank 3D.
      procedure, pass(self), private :: load_block_field_R4P_4D !< Load field in block, kind R4P, rank 4D.
      procedure, pass(self), private :: load_block_field_I8P_0D !< Load field in block, kind I8P, rank 0D.
      procedure, pass(self), private :: load_block_field_I8P_3D !< Load field in block, kind I8P, rank 3D.
      procedure, pass(self), private :: load_block_field_I8P_4D !< Load field in block, kind I8P, rank 4D.
      procedure, pass(self), private :: load_block_field_I4P_0D !< Load field in block, kind I4P, rank 0D.
      procedure, pass(self), private :: load_block_field_I4P_3D !< Load field in block, kind I4P, rank 3D.
      procedure, pass(self), private :: load_block_field_I4P_4D !< Load field in block, kind I4P, rank 4D.
      procedure, pass(self), private :: load_block_field_I2P_0D !< Load field in block, kind I2P, rank 0D.
      procedure, pass(self), private :: load_block_field_I2P_3D !< Load field in block, kind I2P, rank 3D.
      procedure, pass(self), private :: load_block_field_I2P_4D !< Load field in block, kind I2P, rank 4D.
      procedure, pass(self), private :: load_block_field_I1P_0D !< Load field in block, kind I1P, rank 0D.
      procedure, pass(self), private :: load_block_field_I1P_3D !< Load field in block, kind I1P, rank 3D.
      procedure, pass(self), private :: load_block_field_I1P_4D !< Load field in block, kind I1P, rank 4D.
      procedure, pass(self), private :: save_block_field_R8P_0D !< Save field in block, kind R8P, rank 0D.
      procedure, pass(self), private :: save_block_field_R8P_3D !< Save field in block, kind R8P, rank 3D.
      procedure, pass(self), private :: save_block_field_R8P_4D !< Save field in block, kind R8P, rank 4D.
      procedure, pass(self), private :: save_block_field_R4P_0D !< Save field in block, kind R4P, rank 0D.
      procedure, pass(self), private :: save_block_field_R4P_3D !< Save field in block, kind R4P, rank 3D.
      procedure, pass(self), private :: save_block_field_R4P_4D !< Save field in block, kind R4P, rank 4D.
      procedure, pass(self), private :: save_block_field_I8P_0D !< Save field in block, kind I8P, rank 0D.
      procedure, pass(self), private :: save_block_field_I8P_3D !< Save field in block, kind I8P, rank 3D.
      procedure, pass(self), private :: save_block_field_I8P_4D !< Save field in block, kind I8P, rank 4D.
      procedure, pass(self), private :: save_block_field_I4P_0D !< Save field in block, kind I4P, rank 0D.
      procedure, pass(self), private :: save_block_field_I4P_3D !< Save field in block, kind I4P, rank 3D.
      procedure, pass(self), private :: save_block_field_I4P_4D !< Save field in block, kind I4P, rank 4D.
      procedure, pass(self), private :: save_block_field_I2P_0D !< Save field in block, kind I2P, rank 0D.
      procedure, pass(self), private :: save_block_field_I2P_3D !< Save field in block, kind I2P, rank 3D.
      procedure, pass(self), private :: save_block_field_I2P_4D !< Save field in block, kind I2P, rank 4D.
      procedure, pass(self), private :: save_block_field_I1P_0D !< Save field in block, kind I1P, rank 0D.
      procedure, pass(self), private :: save_block_field_I1P_3D !< Save field in block, kind I1P, rank 3D.
      procedure, pass(self), private :: save_block_field_I1P_4D !< Save field in block, kind I1P, rank 4D.
endtype xh5f_file_object

interface xh5f_file_object
   !< Overload class name with initializer function.
   module procedure new
endinterface xh5f_file_object
contains
   ! operators
   function new(hdf5,xdmf) result(xh5f)
   !< Return a new initialized class instance, overload class name.
   type(hdf5_file_object), intent(in), optional :: hdf5 !< HDF5 file handler.
   type(xdmf_file_object), intent(in), optional :: xdmf !< XDMF file handler.
   type(xh5f_file_object)                       :: xh5f !< XH5F file handler new instance.

   if (present(hdf5)) xh5f%hdf5 = hdf5
   if (present(xdmf)) then
      xh5f%xdmf = xdmf
      xh5f%with_xdmf = .true.
   else
      xh5f%with_xdmf = .false.
   endif
   endfunction new

   ! files methods
   subroutine close_file(self, error)
   !< Close XH5F file. With `error` and an XDMF file all the processes of the communicator call it, and all have the error of any
   !< of them.
   class(xh5f_file_object), intent(inout)         :: self  !< File handler.
   type(motion_error),      intent(out), optional :: error !< The error: without it a failure stops the program.
   type(motion_error)                             :: inner !< Error of a file.

   call self%hdf5%close_file(error=inner)
   call self%note(inner%code, trim(inner%message))
   if (self%with_xdmf) then
      call self%xdmf%close_domain_tag(error=inner)
      call self%note(inner%code, trim(inner%message))
      call self%close_xdmf(error)
   endif
   call self%conclude(error)
   endsubroutine close_file

   subroutine close_xdmf(self, error)
   !< Close the XDMF file, and share the errors of both files if the caller takes them.
   class(xh5f_file_object), intent(inout)        :: self  !< File handler.
   type(motion_error),      intent(in), optional :: error !< The error: only its presence counts.
   type(motion_error)                            :: inner !< Error of the file.

   if (present(error)) then
      call self%xdmf%close_file(error=inner)
      call self%note(inner%code, trim(inner%message))
      if (.not.self%xdmf%is_readonly) call self%agree
   else
      call self%xdmf%close_file
   endif
   endsubroutine close_xdmf

   subroutine open_file(self, filename_hdf5, filename_xdmf, act, comm, error)
   !< Open XH5F file. With `error` and an XDMF file to write all the processes of the communicator call it, and all have the
   !< error of any of them: then no file is open.
   !< @NOTE MPI init must be invoked before this routine.
   class(xh5f_file_object), intent(inout)         :: self          !< File handler.
   character(*),            intent(in)            :: filename_hdf5 !< File name of HDF5 file.
   character(*),            intent(in),  optional :: filename_xdmf !< File name of XDMF file.
   character(*),            intent(in),  optional :: act           !< File action ['readonly, overwrite'...].
   integer(I4P),            intent(in),  optional :: comm          !< MPI communicator, MPI_COMM_WORLD by default.
   type(motion_error),      intent(out), optional :: error         !< The error: without it a failure stops the program.
   character(:), allocatable                      :: act_          !< File action ['readonly, overwrite'...], local var.
   type(motion_error)                             :: inner         !< Error of a file.
   type(motion_error)                             :: ignored       !< Error of giving up.

   act_ = FILE_PARAMETERS%FILE_ACTION_READONLY ; if (present(act)) act_ = trim(adjustl(act))
   ! reset file handler
   select type(self)
   type is(xh5f_file_object)
      self = xh5f_file_object()
   endselect
   call self%file_base_object%initialize(comm=comm)
   self%with_xdmf = present(filename_xdmf)
   call self%hdf5%open_file(filename=filename_hdf5, act=act_, comm=comm, error=inner)
   call self%note(inner%code, trim(inner%message))
   if (.not.present(error)) then
      if (inner%failed()) call self%conclude ! it stops: no process waits for this one
      if (self%with_xdmf) call self%xdmf%open_file(filename=filename_xdmf, act=act_, comm=comm)
   elseif (self%with_xdmf) then
      call self%xdmf%open_file(filename=filename_xdmf, act=act_, comm=comm, error=inner)
      call self%note(inner%code, trim(inner%message))
      if (.not.self%xdmf%is_readonly) call self%agree
   endif
   if (self%pending_code() /= MOTION_OK) then
      call self%hdf5%close_file(error=ignored)
      if (self%with_xdmf) call self%xdmf%give_up
   elseif (self%with_xdmf) then
      call self%xdmf%open_domain_tag(error=inner)
      call self%note(inner%code, trim(inner%message))
   endif
   call self%conclude(error)
   endsubroutine open_file

   ! data methods
   subroutine close_block(self, error)
   !< Close block.
   class(xh5f_file_object), intent(inout) :: self !< File handler.
   type(motion_error),      intent(out), optional :: error !< The error: without it a failure stops the program.
   type(motion_error) :: inner !< Error of the XDMF file.

   if (self%with_xdmf) then
      call self%xdmf%close_grid_tag(error=inner)
      call self%note(inner%code, trim(inner%message))
   endif
   call self%conclude(error)
   endsubroutine close_block

   subroutine close_grid(self, grid_type, error)
   !< Close grid.
   class(xh5f_file_object), intent(inout)        :: self      !< File handler.
   type(motion_error),      intent(out), optional :: error !< The error: without it a failure stops the program.
   character(*),            intent(in), optional :: grid_type !< Grid type.
   type(motion_error) :: inner !< Error of the XDMF file.

   if (self%with_xdmf) then
      call self%xdmf%close_grid_tag(grid_type=grid_type, error=inner)
      call self%note(inner%code, trim(inner%message))
   endif
   call self%conclude(error)
   endsubroutine close_grid

   subroutine open_grid(self, grid_name, grid_type, grid_collection_type, grid_section, error)
   !< Open grid.
   class(xh5f_file_object), intent(inout)        :: self                 !< File handler.
   type(motion_error),      intent(out), optional :: error !< The error: without it a failure stops the program.
   character(*),            intent(in), optional :: grid_name            !< Grid name.
   character(*),            intent(in), optional :: grid_type            !< Grid type.
   character(*),            intent(in), optional :: grid_collection_type !< Grid collection type.
   character(*),            intent(in), optional :: grid_section         !< Grid section.
   type(motion_error) :: inner !< Error of the XDMF file.

   if (self%with_xdmf) then
      call self%xdmf%open_grid_tag(grid_name=grid_name, grid_type=grid_type, &
                                   grid_collection_type=grid_collection_type, grid_section=grid_section, error=inner)
      call self%note(inner%code, trim(inner%message))
   endif
   call self%conclude(error)
   endsubroutine open_grid

   subroutine open_block(self, block_type, block_name, nijk, emin, dxyz, x, y, z, nodes, time, error)
   !< Open block.
   class(xh5f_file_object), intent(inout)        :: self           !< File handler.
   character(*),            intent(in)           :: block_type     !< Block type.
   character(*),            intent(in), optional :: block_name     !< Block name.
   integer(I8P),            intent(in), optional :: nijk(3)        !< Cells number.
   real(R8P),               intent(in), optional :: emin(3)        !< Block minimum extents.
   real(R8P),               intent(in), optional :: dxyz(3)        !< Space steps for cartesian unform grid.
   real(R8P),               intent(in), optional :: x(:),y(:),z(:) !< Nodes coordinates for cartesian grid [1:nijk(ijk)+1].
   real(R8P),               intent(in), optional :: nodes(:,:,:,:) !< Nodes coordinates for curvilinear grid [3,nijk+1].
   real(R8P),               intent(in), optional :: time           !< Current time.
   type(motion_error),      intent(out), optional :: error         !< The error: without it a failure stops the program.
   type(motion_error)                            :: inner          !< Error of a file.
   integer(I8P), allocatable                     :: nd(:)          !< Dataspece dimensions.
   type(string)                                  :: block_name_    !< Block name, local var.

   block_name_ = block_name_%tempname(prefix='block-') ; if (present(block_name)) block_name_ = trim(adjustl(block_name))
   select case(trim(adjustl(block_type)))
   case(XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN)
      if ((.not.present(nijk)).or.(.not.present(x)).or.(.not.present(y)).or.(.not.present(z))) then
         call self%note(MOTION_ERROR_ARGUMENT, 'opening XH5F block of type "'//trim(adjustl(block_type))//&
                              '" needs "nijk", "x", "y", "z" dummy arguments')
         call self%conclude(error)
         return
      endif
      call self%hdf5%open_dspace(dataspace_type=HDF5_PARAMETERS%HDF5_DATASPACE_TYPE_SIMPLE, nd=[nijk(1)+1])
      call self%hdf5%save_dataset(dset_name=block_name_%chars()//'-x', nd=nijk(1)+1, dset=x, error=inner)
      call self%note(inner%code, trim(inner%message))
      call self%hdf5%close_dspace
      call self%hdf5%open_dspace(dataspace_type=HDF5_PARAMETERS%HDF5_DATASPACE_TYPE_SIMPLE, nd=[nijk(2)+1])
      call self%hdf5%save_dataset(dset_name=block_name_%chars()//'-y', nd=nijk(2)+1, dset=y, error=inner)
      call self%note(inner%code, trim(inner%message))
      call self%hdf5%close_dspace
      call self%hdf5%open_dspace(dataspace_type=HDF5_PARAMETERS%HDF5_DATASPACE_TYPE_SIMPLE, nd=[nijk(3)+1])
      call self%hdf5%save_dataset(dset_name=block_name_%chars()//'-z', nd=nijk(3)+1, dset=z, error=inner)
      call self%note(inner%code, trim(inner%message))
      call self%hdf5%close_dspace
      if (self%with_xdmf) then
         call self%xdmf%open_grid_tag(grid_name=block_name_%chars(), error=inner)
         call self%note(inner%code, trim(inner%message))
         call self%xdmf%open_geometry_tag(geometry_type=XDMF_PARAMETERS%XDMF_GEOMETRY_TYPE_VXVYVZ, error=inner)
         call self%note(inner%code, trim(inner%message))
         if (present(time)) call self%xdmf%write_time_tag(time_value=trim(str(time)), error=inner)
         call self%note(inner%code, trim(inner%message))
         call self%xdmf%write_dataitem_tag(content          = self%hdf5%filename//':'//block_name_%chars()//'-x', &
                                           item_dimensions  = trim(adjustl(str(nijk(1)+1))),                      &
                                           number_type      = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_TYPE_FLOAT,    &
                                           number_precision = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_PRECISION_8,   &
                                           number_format    = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_FORMAT_HDF, error=inner)
         call self%note(inner%code, trim(inner%message))
         call self%xdmf%write_dataitem_tag(content          = self%hdf5%filename//':'//block_name_%chars()//'-y', &
                                           item_dimensions  = trim(adjustl(str(nijk(2)+1))),                      &
                                           number_type      = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_TYPE_FLOAT,    &
                                           number_precision = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_PRECISION_8,   &
                                           number_format    = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_FORMAT_HDF, error=inner)
         call self%note(inner%code, trim(inner%message))
         call self%xdmf%write_dataitem_tag(content          = self%hdf5%filename//':'//block_name_%chars()//'-z', &
                                           item_dimensions  = trim(adjustl(str(nijk(3)+1))),                      &
                                           number_type      = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_TYPE_FLOAT,    &
                                           number_precision = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_PRECISION_8,   &
                                           number_format    = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_FORMAT_HDF, error=inner)
         call self%note(inner%code, trim(inner%message))
         call self%xdmf%close_geometry_tag(error=inner)
         call self%note(inner%code, trim(inner%message))
         call self%xdmf%write_topology_tag(topology_type=XDMF_PARAMETERS%XDMF_TOPOLOGY_TYPE_3DRECTMESH, &
                                           topology_dimensions=trim(str([nijk(3)+1,nijk(2)+1,nijk(1)+1],separator=' ')), &
                                           error=inner)
         call self%note(inner%code, trim(inner%message))
      endif
   case(XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM)
      if ((.not.present(nijk)).or.(.not.present(emin)).or.(.not.present(dxyz))) then
         call self%note(MOTION_ERROR_ARGUMENT, 'opening XH5F block of type "'//trim(adjustl(block_type))//&
                              '" needs "nijk", "emin", "dxyz" dummy arguments')
         call self%conclude(error)
         return
      endif
      call self%hdf5%open_dspace(dataspace_type=HDF5_PARAMETERS%HDF5_DATASPACE_TYPE_SIMPLE, nd=[3_I8P])
      call self%hdf5%save_dataset(dset_name=block_name_%chars()//'-origin', nd=3_I8P, dset=[emin(3),emin(2),emin(1)], error=inner)
      call self%note(inner%code, trim(inner%message))
      call self%hdf5%save_dataset(dset_name=block_name_%chars()//'-dxdydz', nd=3_I8P, dset=[dxyz(3),dxyz(2),dxyz(1)], error=inner)
      call self%note(inner%code, trim(inner%message))
      call self%hdf5%close_dspace
      if (self%with_xdmf) then
         call self%xdmf%open_grid_tag(grid_name=block_name_%chars(), error=inner)
         call self%note(inner%code, trim(inner%message))
         call self%xdmf%open_geometry_tag(geometry_type=XDMF_PARAMETERS%XDMF_GEOMETRY_TYPE_ODXYZ, error=inner)
         call self%note(inner%code, trim(inner%message))
         if (present(time)) call self%xdmf%write_time_tag(time_value=trim(str(time)), error=inner)
         call self%note(inner%code, trim(inner%message))
         call self%xdmf%write_dataitem_tag(content          = self%hdf5%filename//':'//block_name_%chars()//'-origin', &
                                           item_dimensions  = '3',                                                     &
                                           number_type      = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_TYPE_FLOAT,         &
                                           number_precision = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_PRECISION_8,        &
                                           number_format    = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_FORMAT_HDF, error=inner)
         call self%note(inner%code, trim(inner%message))
         call self%xdmf%write_dataitem_tag(content          = self%hdf5%filename//':'//block_name_%chars()//'-dxdydz', &
                                           item_dimensions  = '3',                                                     &
                                           number_type      = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_TYPE_FLOAT,         &
                                           number_precision = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_PRECISION_8,        &
                                           number_format    = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_FORMAT_HDF, error=inner)
         call self%note(inner%code, trim(inner%message))
         call self%xdmf%close_geometry_tag(error=inner)
         call self%note(inner%code, trim(inner%message))
         call self%xdmf%write_topology_tag(topology_type=XDMF_PARAMETERS%XDMF_TOPOLOGY_TYPE_3DCORECTMESH, &
                                           topology_dimensions=trim(str([nijk(3)+1,nijk(2)+1,nijk(1)+1],separator=' ')), &
                                           error=inner)
         call self%note(inner%code, trim(inner%message))
      endif
   case(XH5F_PARAMETERS%XH5F_BLOCK_CURVILINEAR)
      if ((.not.present(nijk)).or.(.not.present(nodes))) then
         call self%note(MOTION_ERROR_ARGUMENT, 'opening XH5F block of type "'//trim(adjustl(block_type))//&
                              '" needs "nijk", "nodes" dummy arguments')
         call self%conclude(error)
         return
      endif
      nd = [3_I8P,nijk(1)+1,nijk(2)+1,nijk(3)+1]
      call self%hdf5%open_dspace(dataspace_type=HDF5_PARAMETERS%HDF5_DATASPACE_TYPE_SIMPLE, nd=nd)
      call self%hdf5%save_dataset(dset_name=block_name_%chars()//'-nodes', nd=nd, dset=nodes, error=inner)
      call self%note(inner%code, trim(inner%message))
      call self%hdf5%close_dspace
      if (self%with_xdmf) then
         call self%xdmf%open_grid_tag(grid_name=block_name_%chars(), error=inner)
         call self%note(inner%code, trim(inner%message))
         call self%xdmf%open_geometry_tag(geometry_type=XDMF_PARAMETERS%XDMF_GEOMETRY_TYPE_XYZ, error=inner)
         call self%note(inner%code, trim(inner%message))
         if (present(time)) call self%xdmf%write_time_tag(time_value=trim(str(time)), error=inner)
         call self%note(inner%code, trim(inner%message))
         call self%xdmf%write_dataitem_tag(content          = self%hdf5%filename//':'//block_name_%chars()//'-nodes',      &
                                           item_dimensions  = trim(adjustl(str([nd(4),nd(3),nd(2),nd(1)],separator=' '))), &
                                           number_type      = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_TYPE_FLOAT,             &
                                           number_precision = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_PRECISION_8,            &
                                           number_format    = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_FORMAT_HDF, error=inner)
         call self%note(inner%code, trim(inner%message))
         call self%xdmf%close_geometry_tag(error=inner)
         call self%note(inner%code, trim(inner%message))
         call self%xdmf%write_topology_tag(topology_type=XDMF_PARAMETERS%XDMF_TOPOLOGY_TYPE_3DSMESH, &
                                           topology_dimensions=trim(str([nd(4),nd(3),nd(2)],separator=' ')), error=inner)
         call self%note(inner%code, trim(inner%message))
      endif
   case default
      call self%note(MOTION_ERROR_ARGUMENT, 'block of type "'//trim(adjustl(block_type))//'" is unknown')
      call self%conclude(error)
      return
   endselect
   call self%conclude(error)
   endsubroutine open_block

   ! load/save block field
   subroutine resolve_load_dataset(self, xdmf_field_name, hdf5_field_name, field_format, dataset_name)
   !< Resolve the HDF5 dataset name for a block field, blank for an invalid request, which is noted.
   class(xh5f_file_object),   intent(inout)        :: self            !< File handler.
   character(*),              intent(in), optional :: xdmf_field_name !< Field name in XDMF file.
   character(*),              intent(in), optional :: hdf5_field_name !< Field name in HDF5 file.
   character(*),              intent(in), optional :: field_format    !< Field format.
   character(:), allocatable, intent(out)          :: dataset_name    !< Name of the dataset.

   dataset_name = ''
   if (present(field_format)) then
      if (trim(adjustl(field_format))/=XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_FORMAT_HDF) then
         call self%note(MOTION_ERROR_ARGUMENT, 'a field of format '//trim(adjustl(field_format))//' cannot be loaded')
         return
      endif
   endif
   if (present(hdf5_field_name)) then
      dataset_name = trim(adjustl(hdf5_field_name))
   elseif (present(xdmf_field_name)) then
      dataset_name = trim(adjustl(xdmf_field_name))
   endif
   if (dataset_name == '') call self%note(MOTION_ERROR_ARGUMENT, 'a field to load needs a name')
   endsubroutine resolve_load_dataset

   subroutine save_block_field_xdmf_tags(self,number_type,number_precision,dataitem_content, &
                                         xdmf_field_name,field_format,nd,field_center,error)
   !< Save field in block, only XDMF tags.
   class(xh5f_file_object),   intent(inout)        :: self             !< File handler.
   character(*),              intent(in)           :: number_type      !< Number type.
   character(*),              intent(in)           :: number_precision !< Number precision.
   character(*),              intent(in)           :: xdmf_field_name  !< Field name in XDMF file.
   character(*),              intent(in)           :: dataitem_content !< Field content.
   character(*),              intent(in)           :: field_format     !< Field format, HDF, XML, Binary.
   integer(I8P),              intent(in), optional :: nd(:)            !< Dataspace datasets dimensions.
   character(*),              intent(in), optional :: field_center     !< Field center (Cell, Node, Grid...).
   type(motion_error),        intent(out), optional :: error           !< The error: without it a failure stops the program.
   type(motion_error)                              :: inner            !< Error of the XDMF file.
   character(:), allocatable                       :: field_center_    !< Field center, local var.
   character(:), allocatable                       :: item_dimensions  !< Field dimensions.
   character(:), allocatable                       :: attribute_type   !< Field type (scalar, vector, tensor, matrix).
   integer(I4P)                                    :: i                !< Counter.

   if (self%with_xdmf) then
      field_center_ = XDMF_PARAMETERS%XDMF_ATTR_CENTER_CELL ; if (present(field_center)) field_center_ = trim(adjustl(field_center))
      item_dimensions = '1' ; if (present(nd)) item_dimensions = trim(str([(nd(i),i=size(nd),1,-1)],separator=' '))
      attribute_type = XDMF_PARAMETERS%XDMF_ATTR_TYPE_SCALAR
      if (present(nd)) then
         if (size(nd)>3) then
            select case(nd(1))
            case(2:3)
               attribute_type = XDMF_PARAMETERS%XDMF_ATTR_TYPE_VECTOR
            case(6)
               attribute_type = XDMF_PARAMETERS%XDMF_ATTR_TYPE_TENSOR6
            case(4:5, 7:9)
               attribute_type = XDMF_PARAMETERS%XDMF_ATTR_TYPE_TENSOR
            case(10:)
               attribute_type = XDMF_PARAMETERS%XDMF_ATTR_TYPE_MATRIX
            endselect
         endif
      endif
      call self%xdmf%open_attribute_tag(attribute_name   = trim(adjustl(xdmf_field_name)), &
                                        attribute_center = field_center_,                  &
                                        attribute_type   = attribute_type, error=inner)
      call self%note(inner%code, trim(inner%message))
      call self%xdmf%write_dataitem_tag(content          = trim(adjustl(dataitem_content)), &
                                        item_dimensions  = item_dimensions,                 &
                                        number_type      = trim(adjustl(number_type)),      &
                                        number_precision = trim(adjustl(number_precision)), &
                                        number_format    = trim(adjustl(field_format)), error=inner)
      call self%note(inner%code, trim(inner%message))
      call self%xdmf%close_attribute_tag(error=inner)
      call self%note(inner%code, trim(inner%message))
   endif
   call self%conclude(error)
   endsubroutine save_block_field_xdmf_tags

#define KKP R8P
#define VARTYPE real
#define XDMF_DATAITEM_NUMBER_TYPE_VARTYPE XDMF_DATAITEM_NUMBER_TYPE_FLOAT
#define XDMF_DATAITEM_NUMBER_PRECISION_KKP XDMF_DATAITEM_NUMBER_PRECISION_8
#define LOAD_BLOCK_FIELD_KKP_0D load_block_field_R8P_0D
#define LOAD_BLOCK_FIELD_KKP_3D load_block_field_R8P_3D
#define LOAD_BLOCK_FIELD_KKP_4D load_block_field_R8P_4D
#define SAVE_BLOCK_FIELD_KKP_0D save_block_field_R8P_0D
#define SAVE_BLOCK_FIELD_KKP_3D save_block_field_R8P_3D
#define SAVE_BLOCK_FIELD_KKP_4D save_block_field_R8P_4D
#include "motion_xh5f_load_save_block_field_agnostic.INC"

#define KKP R4P
#define VARTYPE real
#define XDMF_DATAITEM_NUMBER_TYPE_VARTYPE XDMF_DATAITEM_NUMBER_TYPE_FLOAT
#define XDMF_DATAITEM_NUMBER_PRECISION_KKP XDMF_DATAITEM_NUMBER_PRECISION_4
#define LOAD_BLOCK_FIELD_KKP_0D load_block_field_R4P_0D
#define LOAD_BLOCK_FIELD_KKP_3D load_block_field_R4P_3D
#define LOAD_BLOCK_FIELD_KKP_4D load_block_field_R4P_4D
#define SAVE_BLOCK_FIELD_KKP_0D save_block_field_R4P_0D
#define SAVE_BLOCK_FIELD_KKP_3D save_block_field_R4P_3D
#define SAVE_BLOCK_FIELD_KKP_4D save_block_field_R4P_4D
#include "motion_xh5f_load_save_block_field_agnostic.INC"

#define KKP I8P
#define VARTYPE integer
#define XDMF_DATAITEM_NUMBER_TYPE_VARTYPE XDMF_DATAITEM_NUMBER_TYPE_INT
#define XDMF_DATAITEM_NUMBER_PRECISION_KKP XDMF_DATAITEM_NUMBER_PRECISION_8
#define LOAD_BLOCK_FIELD_KKP_0D load_block_field_I8P_0D
#define LOAD_BLOCK_FIELD_KKP_3D load_block_field_I8P_3D
#define LOAD_BLOCK_FIELD_KKP_4D load_block_field_I8P_4D
#define SAVE_BLOCK_FIELD_KKP_0D save_block_field_I8P_0D
#define SAVE_BLOCK_FIELD_KKP_3D save_block_field_I8P_3D
#define SAVE_BLOCK_FIELD_KKP_4D save_block_field_I8P_4D
#include "motion_xh5f_load_save_block_field_agnostic.INC"

#define KKP I4P
#define VARTYPE integer
#define XDMF_DATAITEM_NUMBER_TYPE_VARTYPE XDMF_DATAITEM_NUMBER_TYPE_INT
#define XDMF_DATAITEM_NUMBER_PRECISION_KKP XDMF_DATAITEM_NUMBER_PRECISION_4
#define LOAD_BLOCK_FIELD_KKP_0D load_block_field_I4P_0D
#define LOAD_BLOCK_FIELD_KKP_3D load_block_field_I4P_3D
#define LOAD_BLOCK_FIELD_KKP_4D load_block_field_I4P_4D
#define SAVE_BLOCK_FIELD_KKP_0D save_block_field_I4P_0D
#define SAVE_BLOCK_FIELD_KKP_3D save_block_field_I4P_3D
#define SAVE_BLOCK_FIELD_KKP_4D save_block_field_I4P_4D
#include "motion_xh5f_load_save_block_field_agnostic.INC"

#define KKP I2P
#define VARTYPE integer
#define XDMF_DATAITEM_NUMBER_TYPE_VARTYPE XDMF_DATAITEM_NUMBER_TYPE_INT
#define XDMF_DATAITEM_NUMBER_PRECISION_KKP XDMF_DATAITEM_NUMBER_PRECISION_2
#define LOAD_BLOCK_FIELD_KKP_0D load_block_field_I2P_0D
#define LOAD_BLOCK_FIELD_KKP_3D load_block_field_I2P_3D
#define LOAD_BLOCK_FIELD_KKP_4D load_block_field_I2P_4D
#define SAVE_BLOCK_FIELD_KKP_0D save_block_field_I2P_0D
#define SAVE_BLOCK_FIELD_KKP_3D save_block_field_I2P_3D
#define SAVE_BLOCK_FIELD_KKP_4D save_block_field_I2P_4D
#include "motion_xh5f_load_save_block_field_agnostic.INC"

#define KKP I1P
#define VARTYPE integer
#define XDMF_DATAITEM_NUMBER_TYPE_VARTYPE XDMF_DATAITEM_NUMBER_TYPE_INT
#define XDMF_DATAITEM_NUMBER_PRECISION_KKP XDMF_DATAITEM_NUMBER_PRECISION_1
#define LOAD_BLOCK_FIELD_KKP_0D load_block_field_I1P_0D
#define LOAD_BLOCK_FIELD_KKP_3D load_block_field_I1P_3D
#define LOAD_BLOCK_FIELD_KKP_4D load_block_field_I1P_4D
#define SAVE_BLOCK_FIELD_KKP_0D save_block_field_I1P_0D
#define SAVE_BLOCK_FIELD_KKP_3D save_block_field_I1P_3D
#define SAVE_BLOCK_FIELD_KKP_4D save_block_field_I1P_4D
#include "motion_xh5f_load_save_block_field_agnostic.INC"
endmodule motion_xh5f_file_object
