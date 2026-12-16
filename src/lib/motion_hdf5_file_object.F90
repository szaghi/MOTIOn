!< MOTIOn, HDF5 file object class.
module motion_hdf5_file_object
!< MOTIOn, HDF5 file object class.
!<
!< The HDF5 files are read and written by HDFor, in Fortran: there is no HDF5 library below.

use hdfor, only : hdf5_error, hdf5_file, HDF5_ERROR_ARGUMENT, HDF5_ERROR_EXISTS, HDF5_ERROR_SHAPE, HDF5_ERROR_STATE
use motion_error_object
use motion_file_abst_object
use penf
use stringifor

implicit none
private
public :: hdf5_file_object
public :: HDF5_PARAMETERS

type :: hdf5_parameters_object
   !< Global named constants (paramters) class (container) of HDF5 syntax.
   character(6) :: HDF5_DATASPACE_TYPE_SIMPLE = 'simple' !< Create simple type dataspace.
endtype hdf5_parameters_object
type(hdf5_parameters_object), parameter :: HDF5_PARAMETERS=hdf5_parameters_object() !< List of HDF5 named constants.

type, extends(file_base_object) :: hdf5_file_object
   !< HDF5 file object class.
   type(hdf5_file), pointer, private  :: hdf5=>null() !< The file: copies of a handler share it, until one closes it.
   integer(I8P), allocatable, private :: nd(:)        !< Dimensions of the open dataspace.
   contains
      ! public methods
      procedure, pass(self) :: h5f_initialize !< Initialize HDF5 fortran interface.
      procedure, pass(self) :: h5f_finalize   !< Finalize   HDF5 fortran interface.
      ! file methods
      procedure, pass(self) :: close_file !< Close HDF5 file.
      procedure, pass(self) :: open_file  !< Open HDF5 file.
      ! data methods
      procedure, pass(self) :: close_dspace !< Close HDF5 dataspace.
      procedure, pass(self) :: open_dspace  !< Open HDF5 dataspace.
      ! inquire dataset
      procedure, pass(self) :: does_dataset_exist !< Return true if dataset exist in file.
      procedure, pass(self) :: get_dataset_dims   !< Get dataset dimensions.
      ! load/save dataset
      generic               :: load_dataset =>      &
                               load_dataset_R8P_7D, &
                               load_dataset_R8P_6D, &
                               load_dataset_R8P_5D, &
                               load_dataset_R8P_4D, &
                               load_dataset_R8P_3D, &
                               load_dataset_R8P_2D, &
                               load_dataset_R8P_1D, &
                               load_dataset_R8P_0D, &
                               load_dataset_R4P_7D, &
                               load_dataset_R4P_6D, &
                               load_dataset_R4P_5D, &
                               load_dataset_R4P_4D, &
                               load_dataset_R4P_3D, &
                               load_dataset_R4P_2D, &
                               load_dataset_R4P_1D, &
                               load_dataset_R4P_0D, &
                               load_dataset_I8P_7D, &
                               load_dataset_I8P_6D, &
                               load_dataset_I8P_5D, &
                               load_dataset_I8P_4D, &
                               load_dataset_I8P_3D, &
                               load_dataset_I8P_2D, &
                               load_dataset_I8P_1D, &
                               load_dataset_I8P_0D, &
                               load_dataset_I4P_7D, &
                               load_dataset_I4P_6D, &
                               load_dataset_I4P_5D, &
                               load_dataset_I4P_4D, &
                               load_dataset_I4P_3D, &
                               load_dataset_I4P_2D, &
                               load_dataset_I4P_1D, &
                               load_dataset_I4P_0D, &
                               load_dataset_I2P_7D, &
                               load_dataset_I2P_6D, &
                               load_dataset_I2P_5D, &
                               load_dataset_I2P_4D, &
                               load_dataset_I2P_3D, &
                               load_dataset_I2P_2D, &
                               load_dataset_I2P_1D, &
                               load_dataset_I2P_0D, &
                               load_dataset_I1P_7D, &
                               load_dataset_I1P_6D, &
                               load_dataset_I1P_5D, &
                               load_dataset_I1P_4D, &
                               load_dataset_I1P_3D, &
                               load_dataset_I1P_2D, &
                               load_dataset_I1P_1D, &
                               load_dataset_I1P_0D !< Load dataset in dataspace.
      generic               :: save_dataset =>      &
                               save_dataset_R8P_7D, &
                               save_dataset_R8P_6D, &
                               save_dataset_R8P_5D, &
                               save_dataset_R8P_4D, &
                               save_dataset_R8P_3D, &
                               save_dataset_R8P_2D, &
                               save_dataset_R8P_1D, &
                               save_dataset_R8P_0D, &
                               save_dataset_R4P_7D, &
                               save_dataset_R4P_6D, &
                               save_dataset_R4P_5D, &
                               save_dataset_R4P_4D, &
                               save_dataset_R4P_3D, &
                               save_dataset_R4P_2D, &
                               save_dataset_R4P_1D, &
                               save_dataset_R4P_0D, &
                               save_dataset_I8P_7D, &
                               save_dataset_I8P_6D, &
                               save_dataset_I8P_5D, &
                               save_dataset_I8P_4D, &
                               save_dataset_I8P_3D, &
                               save_dataset_I8P_2D, &
                               save_dataset_I8P_1D, &
                               save_dataset_I8P_0D, &
                               save_dataset_I4P_7D, &
                               save_dataset_I4P_6D, &
                               save_dataset_I4P_5D, &
                               save_dataset_I4P_4D, &
                               save_dataset_I4P_3D, &
                               save_dataset_I4P_2D, &
                               save_dataset_I4P_1D, &
                               save_dataset_I4P_0D, &
                               save_dataset_I2P_7D, &
                               save_dataset_I2P_6D, &
                               save_dataset_I2P_5D, &
                               save_dataset_I2P_4D, &
                               save_dataset_I2P_3D, &
                               save_dataset_I2P_2D, &
                               save_dataset_I2P_1D, &
                               save_dataset_I2P_0D, &
                               save_dataset_I1P_7D, &
                               save_dataset_I1P_6D, &
                               save_dataset_I1P_5D, &
                               save_dataset_I1P_4D, &
                               save_dataset_I1P_3D, &
                               save_dataset_I1P_2D, &
                               save_dataset_I1P_1D, &
                               save_dataset_I1P_0D !< Save dataset in dataspace.
      ! private methods
      procedure, pass(self), private :: report              !< End an operation with the error of HDFor.
      procedure, pass(self), private :: load_dataset_R8P_7D !< Load dataset in dataspace, kind R8P, rank 7D.
      procedure, pass(self), private :: load_dataset_R8P_6D !< Load dataset in dataspace, kind R8P, rank 6D.
      procedure, pass(self), private :: load_dataset_R8P_5D !< Load dataset in dataspace, kind R8P, rank 5D.
      procedure, pass(self), private :: load_dataset_R8P_4D !< Load dataset in dataspace, kind R8P, rank 4D.
      procedure, pass(self), private :: load_dataset_R8P_3D !< Load dataset in dataspace, kind R8P, rank 3D.
      procedure, pass(self), private :: load_dataset_R8P_2D !< Load dataset in dataspace, kind R8P, rank 2D.
      procedure, pass(self), private :: load_dataset_R8P_1D !< Load dataset in dataspace, kind R8P, rank 1D.
      procedure, pass(self), private :: load_dataset_R8P_0D !< Load dataset in dataspace, kind R8P, rank 0D.
      procedure, pass(self), private :: load_dataset_R4P_7D !< Load dataset in dataspace, kind R4P, rank 7D.
      procedure, pass(self), private :: load_dataset_R4P_6D !< Load dataset in dataspace, kind R4P, rank 6D.
      procedure, pass(self), private :: load_dataset_R4P_5D !< Load dataset in dataspace, kind R4P, rank 5D.
      procedure, pass(self), private :: load_dataset_R4P_4D !< Load dataset in dataspace, kind R4P, rank 4D.
      procedure, pass(self), private :: load_dataset_R4P_3D !< Load dataset in dataspace, kind R4P, rank 3D.
      procedure, pass(self), private :: load_dataset_R4P_2D !< Load dataset in dataspace, kind R4P, rank 2D.
      procedure, pass(self), private :: load_dataset_R4P_1D !< Load dataset in dataspace, kind R4P, rank 1D.
      procedure, pass(self), private :: load_dataset_R4P_0D !< Load dataset in dataspace, kind R4P, rank 0D.
      procedure, pass(self), private :: load_dataset_I8P_7D !< Load dataset in dataspace, kind I8P, rank 7D.
      procedure, pass(self), private :: load_dataset_I8P_6D !< Load dataset in dataspace, kind I8P, rank 6D.
      procedure, pass(self), private :: load_dataset_I8P_5D !< Load dataset in dataspace, kind I8P, rank 5D.
      procedure, pass(self), private :: load_dataset_I8P_4D !< Load dataset in dataspace, kind I8P, rank 4D.
      procedure, pass(self), private :: load_dataset_I8P_3D !< Load dataset in dataspace, kind I8P, rank 3D.
      procedure, pass(self), private :: load_dataset_I8P_2D !< Load dataset in dataspace, kind I8P, rank 2D.
      procedure, pass(self), private :: load_dataset_I8P_1D !< Load dataset in dataspace, kind I8P, rank 1D.
      procedure, pass(self), private :: load_dataset_I8P_0D !< Load dataset in dataspace, kind I8P, rank 0D.
      procedure, pass(self), private :: load_dataset_I4P_7D !< Load dataset in dataspace, kind I4P, rank 7D.
      procedure, pass(self), private :: load_dataset_I4P_6D !< Load dataset in dataspace, kind I4P, rank 6D.
      procedure, pass(self), private :: load_dataset_I4P_5D !< Load dataset in dataspace, kind I4P, rank 5D.
      procedure, pass(self), private :: load_dataset_I4P_4D !< Load dataset in dataspace, kind I4P, rank 4D.
      procedure, pass(self), private :: load_dataset_I4P_3D !< Load dataset in dataspace, kind I4P, rank 3D.
      procedure, pass(self), private :: load_dataset_I4P_2D !< Load dataset in dataspace, kind I4P, rank 2D.
      procedure, pass(self), private :: load_dataset_I4P_1D !< Load dataset in dataspace, kind I4P, rank 1D.
      procedure, pass(self), private :: load_dataset_I4P_0D !< Load dataset in dataspace, kind I4P, rank 0D.
      procedure, pass(self), private :: load_dataset_I2P_7D !< Load dataset in dataspace, kind I2P, rank 7D.
      procedure, pass(self), private :: load_dataset_I2P_6D !< Load dataset in dataspace, kind I2P, rank 6D.
      procedure, pass(self), private :: load_dataset_I2P_5D !< Load dataset in dataspace, kind I2P, rank 5D.
      procedure, pass(self), private :: load_dataset_I2P_4D !< Load dataset in dataspace, kind I2P, rank 4D.
      procedure, pass(self), private :: load_dataset_I2P_3D !< Load dataset in dataspace, kind I2P, rank 3D.
      procedure, pass(self), private :: load_dataset_I2P_2D !< Load dataset in dataspace, kind I2P, rank 2D.
      procedure, pass(self), private :: load_dataset_I2P_1D !< Load dataset in dataspace, kind I2P, rank 1D.
      procedure, pass(self), private :: load_dataset_I2P_0D !< Load dataset in dataspace, kind I2P, rank 0D.
      procedure, pass(self), private :: load_dataset_I1P_7D !< Load dataset in dataspace, kind I1P, rank 7D.
      procedure, pass(self), private :: load_dataset_I1P_6D !< Load dataset in dataspace, kind I1P, rank 6D.
      procedure, pass(self), private :: load_dataset_I1P_5D !< Load dataset in dataspace, kind I1P, rank 5D.
      procedure, pass(self), private :: load_dataset_I1P_4D !< Load dataset in dataspace, kind I1P, rank 4D.
      procedure, pass(self), private :: load_dataset_I1P_3D !< Load dataset in dataspace, kind I1P, rank 3D.
      procedure, pass(self), private :: load_dataset_I1P_2D !< Load dataset in dataspace, kind I1P, rank 2D.
      procedure, pass(self), private :: load_dataset_I1P_1D !< Load dataset in dataspace, kind I1P, rank 1D.
      procedure, pass(self), private :: load_dataset_I1P_0D !< Load dataset in dataspace, kind I1P, rank 0D.
      procedure, pass(self), private :: save_dataset_R8P_7D !< Save dataset in dataspace, kind R8P, rank 7D.
      procedure, pass(self), private :: save_dataset_R8P_6D !< Save dataset in dataspace, kind R8P, rank 6D.
      procedure, pass(self), private :: save_dataset_R8P_5D !< Save dataset in dataspace, kind R8P, rank 5D.
      procedure, pass(self), private :: save_dataset_R8P_4D !< Save dataset in dataspace, kind R8P, rank 4D.
      procedure, pass(self), private :: save_dataset_R8P_3D !< Save dataset in dataspace, kind R8P, rank 3D.
      procedure, pass(self), private :: save_dataset_R8P_2D !< Save dataset in dataspace, kind R8P, rank 2D.
      procedure, pass(self), private :: save_dataset_R8P_1D !< Save dataset in dataspace, kind R8P, rank 1D.
      procedure, pass(self), private :: save_dataset_R8P_0D !< Save dataset in dataspace, kind R8P, rank 0D.
      procedure, pass(self), private :: save_dataset_R4P_7D !< Save dataset in dataspace, kind R4P, rank 7D.
      procedure, pass(self), private :: save_dataset_R4P_6D !< Save dataset in dataspace, kind R4P, rank 6D.
      procedure, pass(self), private :: save_dataset_R4P_5D !< Save dataset in dataspace, kind R4P, rank 5D.
      procedure, pass(self), private :: save_dataset_R4P_4D !< Save dataset in dataspace, kind R4P, rank 4D.
      procedure, pass(self), private :: save_dataset_R4P_3D !< Save dataset in dataspace, kind R4P, rank 3D.
      procedure, pass(self), private :: save_dataset_R4P_2D !< Save dataset in dataspace, kind R4P, rank 2D.
      procedure, pass(self), private :: save_dataset_R4P_1D !< Save dataset in dataspace, kind R4P, rank 1D.
      procedure, pass(self), private :: save_dataset_R4P_0D !< Save dataset in dataspace, kind R4P, rank 0D.
      procedure, pass(self), private :: save_dataset_I8P_7D !< Save dataset in dataspace, kind I8P, rank 7D.
      procedure, pass(self), private :: save_dataset_I8P_6D !< Save dataset in dataspace, kind I8P, rank 6D.
      procedure, pass(self), private :: save_dataset_I8P_5D !< Save dataset in dataspace, kind I8P, rank 5D.
      procedure, pass(self), private :: save_dataset_I8P_4D !< Save dataset in dataspace, kind I8P, rank 4D.
      procedure, pass(self), private :: save_dataset_I8P_3D !< Save dataset in dataspace, kind I8P, rank 3D.
      procedure, pass(self), private :: save_dataset_I8P_2D !< Save dataset in dataspace, kind I8P, rank 2D.
      procedure, pass(self), private :: save_dataset_I8P_1D !< Save dataset in dataspace, kind I8P, rank 1D.
      procedure, pass(self), private :: save_dataset_I8P_0D !< Save dataset in dataspace, kind I8P, rank 0D.
      procedure, pass(self), private :: save_dataset_I4P_7D !< Save dataset in dataspace, kind I4P, rank 7D.
      procedure, pass(self), private :: save_dataset_I4P_6D !< Save dataset in dataspace, kind I4P, rank 6D.
      procedure, pass(self), private :: save_dataset_I4P_5D !< Save dataset in dataspace, kind I4P, rank 5D.
      procedure, pass(self), private :: save_dataset_I4P_4D !< Save dataset in dataspace, kind I4P, rank 4D.
      procedure, pass(self), private :: save_dataset_I4P_3D !< Save dataset in dataspace, kind I4P, rank 3D.
      procedure, pass(self), private :: save_dataset_I4P_2D !< Save dataset in dataspace, kind I4P, rank 2D.
      procedure, pass(self), private :: save_dataset_I4P_1D !< Save dataset in dataspace, kind I4P, rank 1D.
      procedure, pass(self), private :: save_dataset_I4P_0D !< Save dataset in dataspace, kind I4P, rank 0D.
      procedure, pass(self), private :: save_dataset_I2P_7D !< Save dataset in dataspace, kind I2P, rank 7D.
      procedure, pass(self), private :: save_dataset_I2P_6D !< Save dataset in dataspace, kind I2P, rank 6D.
      procedure, pass(self), private :: save_dataset_I2P_5D !< Save dataset in dataspace, kind I2P, rank 5D.
      procedure, pass(self), private :: save_dataset_I2P_4D !< Save dataset in dataspace, kind I2P, rank 4D.
      procedure, pass(self), private :: save_dataset_I2P_3D !< Save dataset in dataspace, kind I2P, rank 3D.
      procedure, pass(self), private :: save_dataset_I2P_2D !< Save dataset in dataspace, kind I2P, rank 2D.
      procedure, pass(self), private :: save_dataset_I2P_1D !< Save dataset in dataspace, kind I2P, rank 1D.
      procedure, pass(self), private :: save_dataset_I2P_0D !< Save dataset in dataspace, kind I2P, rank 0D.
      procedure, pass(self), private :: save_dataset_I1P_7D !< Save dataset in dataspace, kind I1P, rank 7D.
      procedure, pass(self), private :: save_dataset_I1P_6D !< Save dataset in dataspace, kind I1P, rank 6D.
      procedure, pass(self), private :: save_dataset_I1P_5D !< Save dataset in dataspace, kind I1P, rank 5D.
      procedure, pass(self), private :: save_dataset_I1P_4D !< Save dataset in dataspace, kind I1P, rank 4D.
      procedure, pass(self), private :: save_dataset_I1P_3D !< Save dataset in dataspace, kind I1P, rank 3D.
      procedure, pass(self), private :: save_dataset_I1P_2D !< Save dataset in dataspace, kind I1P, rank 2D.
      procedure, pass(self), private :: save_dataset_I1P_1D !< Save dataset in dataspace, kind I1P, rank 1D.
      procedure, pass(self), private :: save_dataset_I1P_0D !< Save dataset in dataspace, kind I1P, rank 0D.
endtype hdf5_file_object

interface hdf5_file_object
   !< Overload class name with initializer function.
   module procedure new
endinterface hdf5_file_object
contains
   ! operators
   function new() result(hdf5)
   !< Return a new initialized class instance, overload class name.
   type(hdf5_file_object) :: hdf5 !< HDF5 file handler new instance.
   endfunction new

   ! public methods
   subroutine h5f_initialize(self, verbose, prefix)
   !< Initialize HDF5 fortran interface: kept for the programs that call it, HDFor needs no initialization.
   class(hdf5_file_object), intent(inout)        :: self    !< File handler.
   logical,                 intent(in), optional :: verbose !< Verbose output.
   character(*),            intent(in), optional :: prefix  !< Output prefix.
   character(:), allocatable                     :: prefix_ !< Output prefix, local var.

   self%error = 0_I4P
   if (present(verbose)) then
      if (verbose) then
         prefix_ = '' ; if (present(prefix)) prefix_ = trim(adjustl(prefix))
         print '(A)', prefix_//'HDF5 files by HDFor, kinds R8P, R4P, I8P, I4P, I2P, I1P'
      endif
   endif
   endsubroutine h5f_initialize

   subroutine h5f_finalize(self)
   !< Finalize HDF5 fortran interface: kept for the programs that call it, there is nothing to finalize.
   class(hdf5_file_object), intent(inout) :: self !< File handler.

   self%error = 0_I4P
   endsubroutine h5f_finalize

   ! files methods
   subroutine close_file(self, error)
   !< Close HDF5 file. What was written is an HDF5 file from here on.
   class(hdf5_file_object), intent(inout)         :: self    !< File handler.
   type(motion_error),      intent(out), optional :: error   !< The error: without it a failure stops the program.
   type(hdf5_error)                               :: failure !< The error, local var.

   if (associated(self%hdf5)) then
      call self%hdf5%close(failure)
      deallocate(self%hdf5)
   else
      call failure%set(HDF5_ERROR_STATE, 'the file is not open')
   endif
   nullify(self%hdf5)
   call self%report(failure, error)
   endsubroutine close_file

   subroutine open_file(self, filename, act, comm, error)
   !< Open HDF5 file.
   class(hdf5_file_object), intent(inout)        :: self     !< File handler.
   character(*),            intent(in)           :: filename !< File name.
   character(*),            intent(in), optional :: act      !< File action ['readonly, overwrite'...].
   integer(I4P),            intent(in), optional :: comm     !< MPI communicator, MPI_COMM_WORLD by default.
   type(motion_error),      intent(out), optional :: error   !< The error: without it a failure stops the program.
   character(:), allocatable                     :: act_     !< File action, local var.
   type(hdf5_error)                              :: failure  !< The error.
   logical                                       :: is_there !< The file exists.

   act_ = FILE_PARAMETERS%FILE_ACTION_READONLY ; if (present(act)) act_ = trim(adjustl(act))
   ! reset file handler
   select type(self)
   type is(hdf5_file_object)
      self = hdf5_file_object()
   endselect
   call self%file_base_object%initialize(comm=comm)
   self%filename = trim(adjustl(filename))
   allocate(self%hdf5)
   ! open file
   select case(act_)
   case(FILE_PARAMETERS%FILE_ACTION_READONLY)
      ! open file in readonly, exit fail if it does not exist
      call self%hdf5%open(self%filename%chars(), failure)
   case(FILE_PARAMETERS%FILE_ACTION_OVERWRITE)
      ! create new file, overwrite if already exist
      call self%hdf5%create(self%filename%chars(), failure)
   case(FILE_PARAMETERS%FILE_ACTION_NEWFILE)
      ! create new file, exit fail if already exist
      inquire(file=self%filename%chars(), exist=is_there)
      if (is_there) then
         call failure%set(HDF5_ERROR_EXISTS, 'the file exists')
      else
         call self%hdf5%create(self%filename%chars(), failure)
      endif
   case default
      call failure%set(HDF5_ERROR_ARGUMENT, 'file action "'//act_//'" is unknown')
   endselect
   if (failure%failed()) then
      deallocate(self%hdf5)
      nullify(self%hdf5)
   endif
   call self%report(failure, error)
   endsubroutine open_file

   ! data methods
   subroutine close_dspace(self)
   !< Close HDF5 dataspace.
   class(hdf5_file_object), intent(inout) :: self !< File handler.

   if (allocated(self%nd)) deallocate(self%nd)
   endsubroutine close_dspace

   subroutine open_dspace(self, dataspace_type, nd)
   !< Open HDF5 dataspace: the dimensions of the datasets saved from here on, whatever the shape of the arrays.
   !< @NOTE Currently only simple dataspace is supported.
   class(hdf5_file_object), intent(inout)        :: self           !< File handler.
   character(*),            intent(in)           :: dataspace_type !< Dataspace type.
   integer(I8P),            intent(in), optional :: nd(:)          !< Dataspace datasets dimensions.

   ! create the dataspace for fields
   select case(trim(adjustl(dataspace_type)))
   case(HDF5_PARAMETERS%HDF5_DATASPACE_TYPE_SIMPLE)
      if (present(nd)) self%nd = nd
   endselect
   endsubroutine open_dspace

   ! inquire dataset
   function does_dataset_exist(self, dset_name, error) result(does_exist)
   !< Return true if dataset exist in file.
   class(hdf5_file_object), intent(inout) :: self       !< File handler.
   character(*),            intent(in)    :: dset_name  !< Dataset name.
   type(motion_error), intent(out), optional :: error    !< The error: without it a failure stops the program.
   logical                                :: does_exist !< Inquire result.
   type(hdf5_error)                       :: failure    !< The error.

   does_exist = .false.
   if (associated(self%hdf5)) then
      does_exist = self%hdf5%has(trim(adjustl(dset_name)), failure)
   else
      call failure%set(HDF5_ERROR_STATE, 'the file is not open')
   endif
   call self%report(failure, error)
   endfunction does_dataset_exist

   subroutine get_dataset_dims(self, dset_name, nd, nd_max, error)
   !< Get dataset dimensions: not allocated if there is no such dataset.
   !< @NOTE The file is open to be read: a file being written is read back once it is closed.
   class(hdf5_file_object),   intent(inout)         :: self      !< File handler.
   character(*),              intent(in)            :: dset_name !< Dataset name.
   integer(I8P), allocatable, intent(out)           :: nd(:)     !< Dataspace datasets dimensions.
   integer(I8P), allocatable, intent(out), optional :: nd_max(:) !< The same: MOTIOn writes no dataset that can grow.
   type(motion_error),        intent(out), optional :: error     !< The error: without it a failure stops the program.
   type(motion_error)                               :: inner     !< The error of the inquiry.
   type(hdf5_error)                                 :: failure   !< The error, local var.

   if (self%does_dataset_exist(dset_name, inner)) then
      call self%hdf5%dims(trim(adjustl(dset_name)), nd, failure)
      if (failure%failed()) deallocate(nd)
      if (present(nd_max) .and. allocated(nd)) nd_max = nd
   endif
   call self%note(inner%code, trim(inner%message))
   call self%report(failure, error)
   endsubroutine get_dataset_dims

   subroutine report(self, failure, error)
   !< End an operation with the error of HDFor.
   class(hdf5_file_object), intent(inout)         :: self    !< File handler.
   type(hdf5_error),        intent(in)            :: failure !< The error of HDFor.
   type(motion_error),      intent(out), optional :: error   !< The error.

   call self%note(failure%code, self%filename%chars()//': '//trim(failure%message))
   call self%conclude(error)
   endsubroutine report

   subroutine find_dims(self, dset_name, n, nd, failure)
   !< Find the dimensions of a dataset to load into an array of `n` elements.
   class(hdf5_file_object),   intent(inout) :: self      !< File handler.
   character(*),              intent(in)    :: dset_name !< Dataset name.
   integer(I8P),              intent(in)    :: n         !< Elements of the array.
   integer(I8P), allocatable, intent(out)   :: nd(:)     !< Dimensions of the dataset.
   type(hdf5_error),          intent(out)   :: failure   !< The error.

   if (.not.associated(self%hdf5)) then
      call failure%set(HDF5_ERROR_STATE, 'the file is not open')
      return
   endif
   call self%hdf5%dims(trim(adjustl(dset_name)), nd, failure)
   if (failure%failed()) return
   if (product(nd) /= n) call failure%set(HDF5_ERROR_SHAPE, trim(adjustl(dset_name))//' has '//trim(str(product(nd), .true.))// &
                                          ' elements, the array '//trim(str(n, .true.)))
   endsubroutine find_dims

   subroutine save_dims(self, shape_, nd, failure)
   !< Find the dimensions of a dataset to save: those of the open dataspace, or without one those of the array.
   class(hdf5_file_object),   intent(in)  :: self      !< File handler.
   integer(I8P),              intent(in)  :: shape_(:) !< Shape of the array.
   integer(I8P), allocatable, intent(out) :: nd(:)     !< Dimensions of the dataset.
   type(hdf5_error),          intent(out) :: failure   !< The error.

   nd = shape_
   if (.not.associated(self%hdf5)) then
      call failure%set(HDF5_ERROR_STATE, 'the file is not open')
      return
   endif
   if (allocated(self%nd)) nd = self%nd
   if (product(nd) > product(shape_)) then
      call failure%set(HDF5_ERROR_SHAPE, 'the array has '//trim(str(product(shape_), .true.))//' elements, the dataspace '// &
                                         trim(str(product(nd), .true.)))
   elseif (size(nd) < 1 .or. size(nd) > 7) then
      call failure%set(HDF5_ERROR_SHAPE, 'a dataspace of '//trim(str(size(nd), .true.))//' dimensions')
   endif
   endsubroutine save_dims

   pure function is_same(a, b)
   !< Return true if two lists of dimensions are the same.
   integer(I8P), intent(in) :: a(:)    !< Dimensions.
   integer(I8P), intent(in) :: b(:)    !< Dimensions.
   logical                  :: is_same !< They are the same.

   is_same = size(a) == size(b)
   if (is_same) is_same = all(a == b)
   endfunction is_same

   ! load/save dataset
#define KKP R8P
#define VARTYPE real
#define LOAD_DATASET_KKP_0D load_dataset_R8P_0D
#define LOAD_DATASET_KKP_1D load_dataset_R8P_1D
#define LOAD_DATASET_KKP_2D load_dataset_R8P_2D
#define LOAD_DATASET_KKP_3D load_dataset_R8P_3D
#define LOAD_DATASET_KKP_4D load_dataset_R8P_4D
#define LOAD_DATASET_KKP_5D load_dataset_R8P_5D
#define LOAD_DATASET_KKP_6D load_dataset_R8P_6D
#define LOAD_DATASET_KKP_7D load_dataset_R8P_7D
#define SAVE_DATASET_KKP_0D save_dataset_R8P_0D
#define SAVE_DATASET_KKP_1D save_dataset_R8P_1D
#define SAVE_DATASET_KKP_2D save_dataset_R8P_2D
#define SAVE_DATASET_KKP_3D save_dataset_R8P_3D
#define SAVE_DATASET_KKP_4D save_dataset_R8P_4D
#define SAVE_DATASET_KKP_5D save_dataset_R8P_5D
#define SAVE_DATASET_KKP_6D save_dataset_R8P_6D
#define SAVE_DATASET_KKP_7D save_dataset_R8P_7D
#define LOAD_KKP load_R8P
#define SAVE_KKP save_R8P
#include "motion_hdf5_load_save_dataset_agnostic.INC"

#define KKP R4P
#define VARTYPE real
#define LOAD_DATASET_KKP_0D load_dataset_R4P_0D
#define LOAD_DATASET_KKP_1D load_dataset_R4P_1D
#define LOAD_DATASET_KKP_2D load_dataset_R4P_2D
#define LOAD_DATASET_KKP_3D load_dataset_R4P_3D
#define LOAD_DATASET_KKP_4D load_dataset_R4P_4D
#define LOAD_DATASET_KKP_5D load_dataset_R4P_5D
#define LOAD_DATASET_KKP_6D load_dataset_R4P_6D
#define LOAD_DATASET_KKP_7D load_dataset_R4P_7D
#define SAVE_DATASET_KKP_0D save_dataset_R4P_0D
#define SAVE_DATASET_KKP_1D save_dataset_R4P_1D
#define SAVE_DATASET_KKP_2D save_dataset_R4P_2D
#define SAVE_DATASET_KKP_3D save_dataset_R4P_3D
#define SAVE_DATASET_KKP_4D save_dataset_R4P_4D
#define SAVE_DATASET_KKP_5D save_dataset_R4P_5D
#define SAVE_DATASET_KKP_6D save_dataset_R4P_6D
#define SAVE_DATASET_KKP_7D save_dataset_R4P_7D
#define LOAD_KKP load_R4P
#define SAVE_KKP save_R4P
#include "motion_hdf5_load_save_dataset_agnostic.INC"

#define KKP I8P
#define VARTYPE integer
#define LOAD_DATASET_KKP_0D load_dataset_I8P_0D
#define LOAD_DATASET_KKP_1D load_dataset_I8P_1D
#define LOAD_DATASET_KKP_2D load_dataset_I8P_2D
#define LOAD_DATASET_KKP_3D load_dataset_I8P_3D
#define LOAD_DATASET_KKP_4D load_dataset_I8P_4D
#define LOAD_DATASET_KKP_5D load_dataset_I8P_5D
#define LOAD_DATASET_KKP_6D load_dataset_I8P_6D
#define LOAD_DATASET_KKP_7D load_dataset_I8P_7D
#define SAVE_DATASET_KKP_0D save_dataset_I8P_0D
#define SAVE_DATASET_KKP_1D save_dataset_I8P_1D
#define SAVE_DATASET_KKP_2D save_dataset_I8P_2D
#define SAVE_DATASET_KKP_3D save_dataset_I8P_3D
#define SAVE_DATASET_KKP_4D save_dataset_I8P_4D
#define SAVE_DATASET_KKP_5D save_dataset_I8P_5D
#define SAVE_DATASET_KKP_6D save_dataset_I8P_6D
#define SAVE_DATASET_KKP_7D save_dataset_I8P_7D
#define LOAD_KKP load_I8P
#define SAVE_KKP save_I8P
#include "motion_hdf5_load_save_dataset_agnostic.INC"

#define KKP I4P
#define VARTYPE integer
#define LOAD_DATASET_KKP_0D load_dataset_I4P_0D
#define LOAD_DATASET_KKP_1D load_dataset_I4P_1D
#define LOAD_DATASET_KKP_2D load_dataset_I4P_2D
#define LOAD_DATASET_KKP_3D load_dataset_I4P_3D
#define LOAD_DATASET_KKP_4D load_dataset_I4P_4D
#define LOAD_DATASET_KKP_5D load_dataset_I4P_5D
#define LOAD_DATASET_KKP_6D load_dataset_I4P_6D
#define LOAD_DATASET_KKP_7D load_dataset_I4P_7D
#define SAVE_DATASET_KKP_0D save_dataset_I4P_0D
#define SAVE_DATASET_KKP_1D save_dataset_I4P_1D
#define SAVE_DATASET_KKP_2D save_dataset_I4P_2D
#define SAVE_DATASET_KKP_3D save_dataset_I4P_3D
#define SAVE_DATASET_KKP_4D save_dataset_I4P_4D
#define SAVE_DATASET_KKP_5D save_dataset_I4P_5D
#define SAVE_DATASET_KKP_6D save_dataset_I4P_6D
#define SAVE_DATASET_KKP_7D save_dataset_I4P_7D
#define LOAD_KKP load_I4P
#define SAVE_KKP save_I4P
#include "motion_hdf5_load_save_dataset_agnostic.INC"

#define KKP I2P
#define VARTYPE integer
#define LOAD_DATASET_KKP_0D load_dataset_I2P_0D
#define LOAD_DATASET_KKP_1D load_dataset_I2P_1D
#define LOAD_DATASET_KKP_2D load_dataset_I2P_2D
#define LOAD_DATASET_KKP_3D load_dataset_I2P_3D
#define LOAD_DATASET_KKP_4D load_dataset_I2P_4D
#define LOAD_DATASET_KKP_5D load_dataset_I2P_5D
#define LOAD_DATASET_KKP_6D load_dataset_I2P_6D
#define LOAD_DATASET_KKP_7D load_dataset_I2P_7D
#define SAVE_DATASET_KKP_0D save_dataset_I2P_0D
#define SAVE_DATASET_KKP_1D save_dataset_I2P_1D
#define SAVE_DATASET_KKP_2D save_dataset_I2P_2D
#define SAVE_DATASET_KKP_3D save_dataset_I2P_3D
#define SAVE_DATASET_KKP_4D save_dataset_I2P_4D
#define SAVE_DATASET_KKP_5D save_dataset_I2P_5D
#define SAVE_DATASET_KKP_6D save_dataset_I2P_6D
#define SAVE_DATASET_KKP_7D save_dataset_I2P_7D
#define LOAD_KKP load_I2P
#define SAVE_KKP save_I2P
#include "motion_hdf5_load_save_dataset_agnostic.INC"

#define KKP I1P
#define VARTYPE integer
#define LOAD_DATASET_KKP_0D load_dataset_I1P_0D
#define LOAD_DATASET_KKP_1D load_dataset_I1P_1D
#define LOAD_DATASET_KKP_2D load_dataset_I1P_2D
#define LOAD_DATASET_KKP_3D load_dataset_I1P_3D
#define LOAD_DATASET_KKP_4D load_dataset_I1P_4D
#define LOAD_DATASET_KKP_5D load_dataset_I1P_5D
#define LOAD_DATASET_KKP_6D load_dataset_I1P_6D
#define LOAD_DATASET_KKP_7D load_dataset_I1P_7D
#define SAVE_DATASET_KKP_0D save_dataset_I1P_0D
#define SAVE_DATASET_KKP_1D save_dataset_I1P_1D
#define SAVE_DATASET_KKP_2D save_dataset_I1P_2D
#define SAVE_DATASET_KKP_3D save_dataset_I1P_3D
#define SAVE_DATASET_KKP_4D save_dataset_I1P_4D
#define SAVE_DATASET_KKP_5D save_dataset_I1P_5D
#define SAVE_DATASET_KKP_6D save_dataset_I1P_6D
#define SAVE_DATASET_KKP_7D save_dataset_I1P_7D
#define LOAD_KKP load_I1P
#define SAVE_KKP save_I1P
#include "motion_hdf5_load_save_dataset_agnostic.INC"
endmodule motion_hdf5_file_object
