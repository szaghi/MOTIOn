!< MOTIOn, XDMF/HDF5 file object class.
module motion_xh5f_file_object
!< MOTIOn, XDMF/HDF5 file object class.

use motion_error_object
use motion_file_abst_object
use motion_hdf5_file_object
use motion_xdmf_file_object
use motion_xh5f_blocks_object
use motion_xh5f_header_object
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
   type(xh5f_blocks_object) :: blocks         !< The blocks of all the processes, filled by `declare_blocks`.
   type(xh5f_header_object), private :: header !< What the file will say of its data, if `set_metadata` is called.
   type(string), private    :: block_name     !< Name of the open block.
   logical, private         :: is_block_saved=.false. !< The geometry of the open block is in the file.
   contains
      ! file methods
      procedure, pass(self) :: close_file !< Close XH5F file.
      procedure, pass(self) :: open_file  !< Open XH5F file.
      ! data methods
      procedure, pass(self) :: close_block                !< Close block.
      procedure, pass(self) :: close_grid                 !< Close grid.
      procedure, pass(self) :: declare_blocks             !< Declare the blocks of all the processes.
      procedure, pass(self) :: declare_field              !< Declare a field of all the blocks.
      procedure, pass(self) :: open_grid                  !< Open grid.
      procedure, pass(self) :: open_block                 !< Open block.
      procedure, pass(self) :: save_block_field_xdmf_tags !< Save field in block, only XDMF tags.
      procedure, pass(self) :: set_metadata               !< Set what the file says of its data.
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
      procedure, pass(self), private :: dataset_name_of !< Return the name of the dataset of a field, if the caller gives none.
      procedure, pass(self), private :: note_field !< Note a field that is saved, for the header of the file.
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
   !< Close XH5F file. With `error` and an XDMF file, or with a file written by all of them, all the processes of the communicator
   !< call it, and all have the error of any of them. The header is written here, if `set_metadata` was called.
   class(xh5f_file_object), intent(inout)         :: self  !< File handler.
   type(motion_error),      intent(out), optional :: error !< The error: without it a failure stops the program.
   type(motion_error)                             :: inner !< Error of a file.

   if (self%hdf5%is_writing()) then
      call self%header%save(hdf5=self%hdf5, declared=self%blocks, error=inner)
      call self%note(inner%code, trim(inner%message))
   endif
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

   subroutine open_file(self, filename_hdf5, filename_xdmf, act, comm, error, shared, compression, info, align, threshold, gather)
   !< Open XH5F file. With `error` and an XDMF file to write all the processes of the communicator call it, and all have the
   !< error of any of them: then no file is open.
   !<
   !< With `shared` the HDF5 file to write is one for all the processes of the communicator, not one for each: they all open it
   !< with the same name and close it, and declare all the blocks and the fields (`declare_blocks`, `declare_field`) before
   !< each saves its own. A file to read is opened by each process alone, `shared` or not.
   !<
   !< With `compression` the fields and the nodes in the HDF5 file are shuffled and deflated; the XDMF file is the same.
   !<
   !< `info`, `align`, `threshold` and `gather` are the options of the file system for a shared HDF5 file (`hdf5_file_object`).
   !< @NOTE MPI init must be invoked before this routine.
   class(xh5f_file_object), intent(inout)         :: self          !< File handler.
   character(*),            intent(in)            :: filename_hdf5 !< File name of HDF5 file.
   character(*),            intent(in),  optional :: filename_xdmf !< File name of XDMF file.
   character(*),            intent(in),  optional :: act           !< File action ['readonly, overwrite'...].
   integer(I4P),            intent(in),  optional :: comm          !< MPI communicator, MPI_COMM_WORLD by default.
   type(motion_error),      intent(out), optional :: error         !< The error: without it a failure stops the program.
   logical,                 intent(in),  optional :: shared        !< One HDF5 file for all the processes, .false. by default.
   integer(I4P),            intent(in),  optional :: compression   !< Level of compression, from 0, none, the default, to 9.
   integer(I4P),            intent(in),  optional :: info          !< MPI info object, hints to MPI-IO: a shared file.
   integer(I4P),            intent(in),  optional :: align         !< Bytes: the data start at a multiple of them; a shared file.
   integer(I4P),            intent(in),  optional :: threshold     !< Bytes of the smallest data aligned; a shared file.
   integer(I4P),            intent(in),  optional :: gather        !< Bytes: writes held and written as one; a shared file.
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
   self%blocks = xh5f_blocks_object()
   self%header = xh5f_header_object()
   self%block_name = ''
   self%with_xdmf = present(filename_xdmf)
   call self%hdf5%open_file(filename=filename_hdf5, act=act_, comm=comm, shared=shared, compression=compression, info=info, &
                            align=align, threshold=threshold, gather=gather, error=inner)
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
   self%block_name = ''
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

   subroutine declare_blocks(self, block_name, block_type, nijk, emin, dxyz, level, ghosts, error)
   !< Declare the blocks of all the processes: they all call it once, after opening the file, each with its own blocks, or none.
   !<
   !< `self%blocks` is then the table of all of them, the same on every process. In a file written by all the processes their
   !< nodes, or origin and spacing, are declared too: each process saves its own with `open_block`.
   class(xh5f_file_object), intent(inout)         :: self          !< File handler.
   character(*),            intent(in)            :: block_name(:) !< Names of the blocks of this process [nb].
   character(*),            intent(in)            :: block_type(:) !< Their types [nb].
   integer(I8P),            intent(in)            :: nijk(:,:)     !< Their cells number [3,nb].
   real(R8P),               intent(in),  optional :: emin(:,:)     !< Their minimum extents, if uniform [3,nb].
   real(R8P),               intent(in),  optional :: dxyz(:,:)     !< Their space steps, if uniform [3,nb].
   integer(I4P),            intent(in),  optional :: level(:)      !< Their AMR level [nb].
   integer(I4P),            intent(in),  optional :: ghosts(:,:,:) !< Their ghost layers, low and high side of x, y, z [2,3,nb].
   type(motion_error),      intent(out), optional :: error         !< The error, of any process; without it a failure stops.
   type(motion_error)                             :: inner         !< Error of the HDF5 file.
   integer(I4P), allocatable                      :: kind_(:)      !< Kinds of the blocks.
   integer(I8P)                                   :: nodes(3)      !< Nodes of a block along x, y, z.
   integer(I4P)                                   :: owner         !< The process that has it.
   character(:), allocatable                      :: name          !< Name of a block.
   integer(I4P)                                   :: code          !< Error of the table.
   integer(I4P)                                   :: nb            !< Blocks of this process.
   integer(I4P)                                   :: b             !< Counter.
   logical                                        :: is_whole      !< The arrays have an element for each block.

   nb = size(block_name, kind=I4P)
   is_whole = size(block_type) == nb .and. size(nijk, dim=1) == 3 .and. size(nijk, dim=2) == nb
   if (present(emin)) is_whole = is_whole .and. size(emin, dim=1) == 3 .and. size(emin, dim=2) == nb
   if (present(dxyz)) is_whole = is_whole .and. size(dxyz, dim=1) == 3 .and. size(dxyz, dim=2) == nb
   if (present(level)) is_whole = is_whole .and. size(level) == nb
   if (present(ghosts)) is_whole = is_whole .and. size(ghosts, dim=1) == 2 .and. size(ghosts, dim=2) == 3 .and. &
                                   size(ghosts, dim=3) == nb
   allocate(kind_(nb))
   if (allocated(self%blocks%name)) then
      call self%note(MOTION_ERROR_STATE, 'the blocks of a file are declared once')
   elseif (.not.is_whole) then
      call self%note(MOTION_ERROR_ARGUMENT, 'declaring '//trim(str(nb, .true.))//' blocks needs arrays with an element for each')
   else
      do b=1, nb
         select case(trim(adjustl(block_type(b))))
         case(XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM)
            kind_(b) = XH5F_KIND_UNIFORM
         case(XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN)
            kind_(b) = XH5F_KIND_RECTILINEAR
         case(XH5F_PARAMETERS%XH5F_BLOCK_CURVILINEAR)
            kind_(b) = XH5F_KIND_CURVILINEAR
         case default
            call self%note(MOTION_ERROR_ARGUMENT, 'block of type "'//trim(adjustl(block_type(b)))//'" is unknown')
         endselect
         if (block_name(b) == '') call self%note(MOTION_ERROR_ARGUMENT, 'a block to declare needs a name')
         if (any(nijk(:,b) < 1_I8P)) call self%note(MOTION_ERROR_ARGUMENT, 'block '//trim(adjustl(block_name(b)))//' has no cells')
      enddo
   endif
   if (present(error)) call self%agree
   if (self%pending_code() /= MOTION_OK) then
      call self%conclude(error)
      return
   endif
   call self%blocks%gather(comm=self%comm, name=block_name, kind=kind_, cells=nijk, level=level, ghosts=ghosts, &
                           origin=emin, spacing=dxyz, code=code)
   if (code /= MOTION_OK) call self%note(code, 'the table of the blocks is more than MPI can gather')
   if (code == MOTION_OK .and. self%hdf5%is_shared) then
      do b=1, self%blocks%n
         name = self%blocks%name(b)%chars()
         owner = self%blocks%owner(b)
         nodes = self%blocks%cells(:,b) + 1_I8P
         select case(self%blocks%kind(b))
         case(XH5F_KIND_UNIFORM)
            call declare(name//'-origin', [3_I8P], owner)
            call declare(name//'-dxdydz', [3_I8P], owner)
         case(XH5F_KIND_RECTILINEAR)
            call declare(name//'-x', nodes(1:1), owner)
            call declare(name//'-y', nodes(2:2), owner)
            call declare(name//'-z', nodes(3:3), owner)
         case(XH5F_KIND_CURVILINEAR)
            call declare(name//'-nodes', [3_I8P, nodes(1), nodes(2), nodes(3)], owner)
         endselect
         if (self%pending_code() /= MOTION_OK) exit
      enddo
   endif
   if (present(error)) call self%agree
   call self%conclude(error)
   contains
      subroutine declare(dset_name, nd, owner)
      !< Declare a dataset of the geometry.
      character(*), intent(in) :: dset_name !< Name of the dataset.
      integer(I8P), intent(in) :: nd(:)     !< Its dimensions.
      integer(I4P), intent(in) :: owner     !< The process that saves it.

      call self%hdf5%declare_dataset(dset_name=dset_name, dset_kind='R8P', nd=nd, owner=owner, error=inner)
      call self%note(inner%code, trim(inner%message))
      endsubroutine declare
   endsubroutine declare_blocks

   subroutine declare_field(self, field_name, field_kind, components, field_center, error)
   !< Declare a field of all the blocks of all the processes: they all call it, for the same fields in the same order, after
   !< `declare_blocks`.
   !<
   !< In a file written by all the processes the dataset `<block>-<field>` of every block is declared, with the dimensions
   !< `nijk`, or `components, nijk` if they are given. Otherwise nothing is done: the dataset is made when it is saved.
   class(xh5f_file_object), intent(inout)         :: self          !< File handler.
   character(*),            intent(in)            :: field_name    !< Name of the field.
   character(*),            intent(in)            :: field_kind    !< Kind of its elements: R8P, R4P, I8P, I4P, I2P, I1P.
   integer(I8P),            intent(in),  optional :: components    !< Components, for a field saved as a 4D array.
   character(*),            intent(in),  optional :: field_center  !< Field center: Cell (default), Node, or Grid for a number.
   type(motion_error),      intent(out), optional :: error         !< The error, of any process; without it a failure stops.
   type(motion_error)                             :: inner         !< Error of the HDF5 file.
   character(:), allocatable                      :: field_center_ !< Field center, local var.
   integer(I8P), allocatable                      :: nd(:)         !< Dimensions of the dataset.
   integer(I4P)                                   :: components_   !< Components, 0 without.
   integer(I4P)                                   :: b             !< Counter.

   field_center_ = XDMF_PARAMETERS%XDMF_ATTR_CENTER_CELL ; if (present(field_center)) field_center_ = trim(adjustl(field_center))
   if (.not.allocated(self%blocks%name)) then
      call self%note(MOTION_ERROR_STATE, 'the blocks are declared before the field '//trim(adjustl(field_name)))
   elseif (field_name == '') then
      call self%note(MOTION_ERROR_ARGUMENT, 'a field to declare needs a name')
   elseif (field_center_ /= XDMF_PARAMETERS%XDMF_ATTR_CENTER_CELL .and. field_center_ /= XDMF_PARAMETERS%XDMF_ATTR_CENTER_NODE &
           .and. field_center_ /= XDMF_PARAMETERS%XDMF_ATTR_CENTER_GRID) then
      call self%note(MOTION_ERROR_ARGUMENT, 'the field '//trim(adjustl(field_name))//' is declared with the center "'// &
                                            field_center_//'", not Cell, Node or Grid')
   elseif (present(components) .and. field_center_ == XDMF_PARAMETERS%XDMF_ATTR_CENTER_GRID) then
      call self%note(MOTION_ERROR_ARGUMENT, 'the field '//trim(adjustl(field_name))//' is one number: it has no components')
   elseif (self%hdf5%is_shared) then
      do b=1, self%blocks%n
         if (field_center_ == XDMF_PARAMETERS%XDMF_ATTR_CENTER_GRID) then
            nd = [1_I8P]
         else
            nd = self%blocks%cells(:,b)
            if (field_center_ == XDMF_PARAMETERS%XDMF_ATTR_CENTER_NODE) nd = nd + 1_I8P
            if (present(components)) nd = [components, nd]
         endif
         call self%hdf5%declare_dataset(dset_name=self%blocks%name(b)%chars()//'-'//trim(adjustl(field_name)), &
                                        dset_kind=field_kind, nd=nd, owner=self%blocks%owner(b), error=inner)
         call self%note(inner%code, trim(inner%message))
         if (inner%failed()) exit
      enddo
      components_ = 0_I4P ; if (present(components)) components_ = int(components, I4P)
      if (self%pending_code() == MOTION_OK) &
         call self%header%declare_field(field=trim(adjustl(field_name)), center=field_center_, components=components_, &
                                        is_declared=.true.)
   endif
   if (present(error)) call self%agree
   call self%conclude(error)
   endsubroutine declare_field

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

   subroutine open_block(self, block_type, block_name, nijk, emin, dxyz, x, y, z, nodes, time, error, ghosts, level)
   !< Open block. The ghost layers and the level go in the header of the file, see `set_metadata`.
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
   integer(I4P),            intent(in), optional :: ghosts(2,3)    !< Ghost layers among the cells, low and high side of x, y, z.
   integer(I4P),            intent(in), optional :: level          !< AMR level, larger is finer.
   type(motion_error)                            :: inner          !< Error of a file.
   integer(I8P), allocatable                     :: nd(:)          !< Dataspece dimensions.
   type(string)                                  :: block_name_    !< Block name, local var.

   block_name_ = block_name_%tempname(prefix='block-') ; if (present(block_name)) block_name_ = trim(adjustl(block_name))
   self%block_name = block_name_
   self%is_block_saved = .false.
   select case(trim(adjustl(block_type)))
   case(XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN)
      if ((.not.present(nijk)).or.(.not.present(x)).or.(.not.present(y)).or.(.not.present(z))) then
         call self%note(MOTION_ERROR_ARGUMENT, 'opening XH5F block of type "'//trim(adjustl(block_type))//&
                              '" needs "nijk", "x", "y", "z" dummy arguments')
         call self%hdf5%spoil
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
      self%is_block_saved = self%pending_code() == MOTION_OK
      if (self%is_block_saved) &
         call self%header%add_block(name=block_name_%chars(), owner=self%myrank, kind=XH5F_KIND_RECTILINEAR, cells=nijk, &
                                    level=level, ghosts=ghosts, time=time)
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
         call self%hdf5%spoil
         call self%conclude(error)
         return
      endif
      call self%hdf5%open_dspace(dataspace_type=HDF5_PARAMETERS%HDF5_DATASPACE_TYPE_SIMPLE, nd=[3_I8P])
      call self%hdf5%save_dataset(dset_name=block_name_%chars()//'-origin', nd=3_I8P, dset=[emin(3),emin(2),emin(1)], error=inner)
      call self%note(inner%code, trim(inner%message))
      call self%hdf5%save_dataset(dset_name=block_name_%chars()//'-dxdydz', nd=3_I8P, dset=[dxyz(3),dxyz(2),dxyz(1)], error=inner)
      call self%note(inner%code, trim(inner%message))
      call self%hdf5%close_dspace
      self%is_block_saved = self%pending_code() == MOTION_OK
      if (self%is_block_saved) &
         call self%header%add_block(name=block_name_%chars(), owner=self%myrank, kind=XH5F_KIND_UNIFORM, cells=nijk, &
                                    level=level, ghosts=ghosts, origin=emin, spacing=dxyz, time=time)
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
         call self%hdf5%spoil
         call self%conclude(error)
         return
      endif
      nd = [3_I8P,nijk(1)+1,nijk(2)+1,nijk(3)+1]
      call self%hdf5%open_dspace(dataspace_type=HDF5_PARAMETERS%HDF5_DATASPACE_TYPE_SIMPLE, nd=nd)
      call self%hdf5%save_dataset(dset_name=block_name_%chars()//'-nodes', nd=nd, dset=nodes, error=inner)
      call self%note(inner%code, trim(inner%message))
      call self%hdf5%close_dspace
      self%is_block_saved = self%pending_code() == MOTION_OK
      if (self%is_block_saved) &
         call self%header%add_block(name=block_name_%chars(), owner=self%myrank, kind=XH5F_KIND_CURVILINEAR, cells=nijk, &
                                    level=level, ghosts=ghosts, time=time)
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
      call self%hdf5%spoil
      call self%conclude(error)
      return
   endselect
   call self%conclude(error)
   endsubroutine open_block

   subroutine set_metadata(self, null_axes, time_iteration, time_unit, length_unit, constant_name, constant_value, field_name, &
                           field_unit, error)
   !< Set what the file says of its data, beyond what `open_block` and `save_block_field` know: from here on the file has a header,
   !< the group `/xh5f` of the XH5F v1 layout, written when it is closed. Without this call there is none.
   !<
   !< It is called while a file is open to be written, also more than once: what is given replaces what was there. Nothing is asked:
   !< what is not given is written as such. With a file written by all the processes they all call it, with the same values.
   class(xh5f_file_object), intent(inout)         :: self              !< File handler.
   logical,                 intent(in),  optional :: null_axes(3)      !< Nothing varies along x, y, z.
   integer(I8P),            intent(in),  optional :: time_iteration    !< The iteration.
   character(*),            intent(in),  optional :: time_unit         !< Unit of time.
   character(*),            intent(in),  optional :: length_unit       !< Unit of length.
   character(*),            intent(in),  optional :: constant_name(:)  !< Names of the constants of the run, such as gamma [nc].
   real(R8P),               intent(in),  optional :: constant_value(:) !< Their values [nc].
   character(*),            intent(in),  optional :: field_name(:)     !< Names of the fields that have a unit [nu].
   character(*),            intent(in),  optional :: field_unit(:)     !< Their units [nu].
   type(motion_error),      intent(out), optional :: error             !< The error: without it a failure stops the program.
   type(motion_error)                             :: inner             !< Error of the header.

   if (.not.self%hdf5%is_writing()) then
      call self%note(MOTION_ERROR_STATE, 'the metadata of a file are set while it is open to be written')
   else
      call self%header%set(null_axes=null_axes, time_iteration=time_iteration, time_unit=time_unit, length_unit=length_unit, &
                           constant_name=constant_name, constant_value=constant_value, field_name=field_name, &
                           field_unit=field_unit, error=inner)
      call self%note(inner%code, self%hdf5%filename%chars()//': '//trim(inner%message))
   endif
   call self%conclude(error)
   endsubroutine set_metadata

   ! load/save block field
   function dataset_name_of(self, field_name) result(dataset_name)
   !< Return the name of the dataset of a field to save, if the caller gives none: that of the field or, in a file written by all
   !< the processes, that of the open block and of the field, as `declare_field` names it.
   class(xh5f_file_object), intent(in) :: self         !< File handler.
   character(*),            intent(in) :: field_name   !< Name of the field.
   character(:), allocatable           :: dataset_name !< Name of the dataset.

   dataset_name = trim(adjustl(field_name))
   if (self%hdf5%is_shared .and. self%block_name /= '') dataset_name = self%block_name%chars()//'-'//dataset_name
   endfunction dataset_name_of

   subroutine note_field(self, field_name, dataset_name, nd, field_center)
   !< Note a field that is saved, for the header of the file. One saved outside a block, or in a block whose geometry has not been
   !< saved, has no place there.
   class(xh5f_file_object), intent(inout)        :: self         !< File handler.
   character(*),            intent(in)           :: field_name   !< Name of the field.
   character(*),            intent(in)           :: dataset_name !< Name of its dataset.
   integer(I8P),            intent(in)           :: nd(:)        !< Dimensions of the dataset.
   character(*),            intent(in), optional :: field_center !< Its center, Cell by default.
   character(:), allocatable                     :: center       !< Its center, local var.
   integer(I4P)                                  :: components   !< Its components, 0 without an axis for them.

   if (self%block_name == '' .or. .not.self%is_block_saved) return
   components = 0_I4P ; if (size(nd) > 3) components = int(nd(1), I4P)
   center = XDMF_PARAMETERS%XDMF_ATTR_CENTER_CELL ; if (present(field_center)) center = trim(adjustl(field_center))
   call self%header%add_field(block=self%block_name%chars(), field=trim(adjustl(field_name)), dataset=dataset_name, &
                              center=center, components=components)
   endsubroutine note_field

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
