!< MOTIOn, HDF5 file object class.
module motion_hdf5_file_object
!< MOTIOn, HDF5 file object class.
!<
!< The HDF5 files are read and written by HDFor, in Fortran: there is no HDF5 library below.
!<
!< One file written by all the processes (`shared`) needs HDFor's `src/mpi/`, compiled only with the macro `MOTION_SHARED_FILE`:
!< without it asking for such a file is an error.

use hdfor, only : hdf5_error, hdf5_file, HDF5_ERROR_ARGUMENT, HDF5_ERROR_EXISTS, HDF5_ERROR_SHAPE, HDF5_ERROR_STATE, &
                  HDF5_ERROR_UNSUPPORTED
#ifdef MOTION_SHARED_FILE
use hdfor_mpi, only : mpi_store
#endif
use motion_error_object
use motion_file_abst_object
use mpi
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
character(*), parameter :: SHARED_READ='a file that all the processes write is read once it is closed' !< Error of a read.

type, extends(file_base_object) :: hdf5_file_object
   !< HDF5 file object class.
   type(hdf5_file), pointer, private  :: hdf5=>null() !< The file: copies of a handler share it, until one closes it.
   integer(I8P), allocatable, private :: nd(:)        !< Dimensions of the open dataspace.
   logical                            :: is_shared=.false. !< All the processes of the communicator write this one file.
   logical, private                   :: is_new=.false.    !< The file is open to be written.
   integer(I4P), private              :: compression=0_I4P !< Level of compression of the datasets, 0 (none) to 9.
   contains
      ! public methods
      procedure, pass(self) :: h5f_initialize !< Initialize HDF5 fortran interface.
      procedure, pass(self) :: h5f_finalize   !< Finalize   HDF5 fortran interface.
      ! file methods
      procedure, pass(self) :: close_file !< Close HDF5 file.
      procedure, pass(self) :: open_file  !< Open HDF5 file.
      procedure, pass(self) :: spoil      !< Give up a file written by all the processes, after an error of one.
      ! data methods
      procedure, pass(self) :: close_dspace !< Close HDF5 dataspace.
      procedure, pass(self) :: open_dspace  !< Open HDF5 dataspace.
      procedure, pass(self) :: declare_dataset !< Declare a dataset of a file written by all the processes.
      ! inquire dataset
      procedure, pass(self) :: does_dataset_exist !< Return true if dataset exist in file.
      procedure, pass(self) :: get_dataset_dims   !< Get dataset dimensions.
      procedure, pass(self) :: is_writing         !< Return true if the file is open to be written.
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
      generic               :: save_once =>   &
                               save_once_R8P, &
                               save_once_R4P, &
                               save_once_I8P, &
                               save_once_I4P, &
                               save_once_I2P, &
                               save_once_I1P, &
                               save_once_text !< Save a dataset that the file has once: in a file of all they all call it.
      ! private methods
      procedure, pass(self), private :: save_once_R8P       !< Save a dataset that the file has once, kind R8P.
      procedure, pass(self), private :: save_once_R4P       !< Save a dataset that the file has once, kind R4P.
      procedure, pass(self), private :: save_once_I8P       !< Save a dataset that the file has once, kind I8P.
      procedure, pass(self), private :: save_once_I4P       !< Save a dataset that the file has once, kind I4P.
      procedure, pass(self), private :: save_once_I2P       !< Save a dataset that the file has once, kind I2P.
      procedure, pass(self), private :: save_once_I1P       !< Save a dataset that the file has once, kind I1P.
      procedure, pass(self), private :: save_once_text      !< Save a dataset that the file has once, text.
      procedure, pass(self), private :: level_of            !< Return the level of compression of a dataset.
      procedure, pass(self), private :: report              !< End an operation with the error of HDFor.
      procedure, pass(self), private :: report_save         !< End a save with its error.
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
   !< Close HDF5 file. What was written is an HDF5 file from here on. A file written by all the processes is closed by all of
   !< them: with `error` they all have the error of any of them.
   class(hdf5_file_object), intent(inout)         :: self    !< File handler.
   type(motion_error),      intent(out), optional :: error   !< The error: without it a failure stops the program.
   type(hdf5_error)                               :: failure !< The error, local var.
   logical                                        :: is_shared !< A file written by all the processes is open.

   is_shared = self%is_shared .and. associated(self%hdf5)
   self%is_shared = .false.
   self%is_new = .false.
   if (associated(self%hdf5)) then
      call self%hdf5%close(failure)
      deallocate(self%hdf5)
   else
      call failure%set(HDF5_ERROR_STATE, 'the file is not open')
   endif
   nullify(self%hdf5)
   call self%note(failure%code, self%filename%chars()//': '//trim(failure%message))
   if (is_shared .and. present(error)) call self%agree ! the first process writes the metadata after HDFor agrees: its error too
   call self%conclude(error)
   endsubroutine close_file

   subroutine spoil(self)
   !< Give up a file written by all the processes, after an error that HDFor has not seen: something declared will not be saved, or
   !< not well, so every process has an error when the file is closed, and no superblock is written. Nothing for other files.
   class(hdf5_file_object), intent(inout) :: self    !< File handler.
#ifdef MOTION_SHARED_FILE
   type(hdf5_error)                       :: ignored !< The error of a file that is not open to be written.

   if (self%is_shared .and. associated(self%hdf5)) call self%hdf5%abandon(ignored)
#endif
   endsubroutine spoil

   subroutine create_shared(self, act, is_error_taken, failure, info, align, threshold, gather)
   !< Create the file that all the processes of the communicator write: they all call it, and all have the error of any of them.
   !< The options of the file system go to HDFor's store as they are (`open_file`).
   class(hdf5_file_object), intent(inout)        :: self           !< File handler.
   character(*),            intent(in)           :: act            !< File action.
   logical,                 intent(in)           :: is_error_taken !< The caller takes the error.
   type(hdf5_error),        intent(inout)        :: failure        !< The error.
   integer(I4P),            intent(in), optional :: info           !< MPI info object: hints to MPI-IO.
   integer(I4P),            intent(in), optional :: align          !< Bytes: the data start at a multiple of them.
   integer(I4P),            intent(in), optional :: threshold      !< Bytes of the smallest data aligned.
   integer(I4P),            intent(in), optional :: gather         !< Bytes: writes of a process that follow one another, as one.
#ifdef MOTION_SHARED_FILE
   character(:), allocatable              :: mine           !< Name of the file for this process.
   character(:), allocatable              :: first          !< Name of the file for the first process.
   integer(I4P)                           :: n              !< Its length.
   integer(I4P)                           :: level          !< Level of compression of the first process.
   logical                                :: is_there       !< A new file exists already.
   integer(I4P)                           :: mpi_error_     !< MPI status.

   mine = self%filename%chars()
   n = len(mine)
   call MPI_BCAST(n, 1_I4P, MPI_INTEGER, 0_I4P, self%comm, mpi_error_)
   allocate(character(len=n) :: first)
   is_there = .false.
   if (self%myrank == 0_I4P) then
      first = mine
      if (act == FILE_PARAMETERS%FILE_ACTION_NEWFILE) inquire(file=mine, exist=is_there)
   endif
   call MPI_BCAST(first, n, MPI_CHARACTER, 0_I4P, self%comm, mpi_error_)
   call MPI_BCAST(is_there, 1_I4P, MPI_LOGICAL, 0_I4P, self%comm, mpi_error_)
   level = self%compression
   call MPI_BCAST(level, 1_I4P, MPI_INTEGER, 0_I4P, self%comm, mpi_error_)
   if (act /= FILE_PARAMETERS%FILE_ACTION_NEWFILE .and. act /= FILE_PARAMETERS%FILE_ACTION_OVERWRITE) then
      call self%note(HDF5_ERROR_ARGUMENT, 'file action "'//act//'" is unknown')
   elseif (mine /= first) then
      call self%note(HDF5_ERROR_ARGUMENT, mine//': a file written by all the processes has one name, the first process has '//first)
   elseif (is_there) then
      call self%note(HDF5_ERROR_EXISTS, mine//': the file exists')
   elseif (self%compression /= level) then
      call self%note(HDF5_ERROR_ARGUMENT, mine//': a file written by all the processes has one level of compression')
   endif
   ! creating the file is collective: no process goes there if one has an error
   if (is_error_taken) then
      call self%agree
   elseif (self%pending_code() /= MOTION_OK) then
      call self%conclude
   endif
   if (self%pending_code() == MOTION_OK) &
      call self%hdf5%create(mine, failure, store=mpi_store(self%comm, info=info, align=align, threshold=threshold, gather=gather))
#else
   call failure%set(HDF5_ERROR_UNSUPPORTED, 'MOTIOn is compiled without the files written by all the processes: it needs '// &
                                            'HDFor''s src/mpi and the macro MOTION_SHARED_FILE')
#endif
   endsubroutine create_shared

   subroutine open_file(self, filename, act, comm, error, shared, compression, info, align, threshold, gather)
   !< Open HDF5 file.
   !<
   !< With `shared` a file to write is one for all the processes of the communicator, which all open and close it; each dataset
   !< is declared by all of them, with `declare_dataset`, and saved by its owner. A file to read is opened by each process alone.
   !<
   !< With `compression` the datasets to write are shuffled and deflated, but those so small that it would not pay.
   !<
   !< The options of the file system are for a file that all the processes write, and go to HDFor's `mpi_store`: `info`
   !< an MPI info object, its hints passed to `MPI_File_open`; `align` bytes, at a multiple of which the data of at least
   !< `threshold` bytes (1 if not given) start, as the stripes of a parallel file system ask; `gather` bytes, up to which
   !< the writes of a process that follow one another are held and written as one, the file the same byte for byte.
   !< Without them nothing changes.
   class(hdf5_file_object), intent(inout)        :: self     !< File handler.
   character(*),            intent(in)           :: filename !< File name.
   character(*),            intent(in), optional :: act      !< File action ['readonly, overwrite'...].
   integer(I4P),            intent(in), optional :: comm     !< MPI communicator, MPI_COMM_WORLD by default.
   type(motion_error),      intent(out), optional :: error   !< The error: without it a failure stops the program.
   logical,                 intent(in), optional :: shared   !< One file for all the processes, .false. by default.
   integer(I4P),            intent(in), optional :: compression !< Level of compression, from 0, none, the default, to 9.
   integer(I4P),            intent(in), optional :: info     !< MPI info object, hints to MPI-IO: a file of all the processes.
   integer(I4P),            intent(in), optional :: align    !< Bytes: the data start at a multiple of them; a file of all.
   integer(I4P),            intent(in), optional :: threshold !< Bytes of the smallest data aligned, 1 by default; a file of all.
   integer(I4P),            intent(in), optional :: gather   !< Bytes: writes that follow one another held as one; a file of all.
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
   self%is_shared = .false. ; if (present(shared)) self%is_shared = shared .and. act_ /= FILE_PARAMETERS%FILE_ACTION_READONLY
   self%compression = 0_I4P ; if (present(compression)) self%compression = compression
   if (self%compression < 0_I4P .or. self%compression > 9_I4P) &
      call self%note(HDF5_ERROR_ARGUMENT, self%filename%chars()//': compression '//trim(str(self%compression, .true.))// &
                                          ' is not a level from 0, none, to 9')
   if (.not.self%is_shared .and. (present(info) .or. present(align) .or. present(threshold) .or. present(gather))) &
      call self%note(HDF5_ERROR_ARGUMENT, self%filename%chars()//': info, align, threshold and gather are for a file to write '// &
                                          'that all the processes share')
   allocate(self%hdf5)
   ! open file
   if (self%is_shared) then
      call create_shared(self, act_, present(error), failure, info=info, align=align, threshold=threshold, gather=gather)
   elseif (self%pending_code() == MOTION_OK) then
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
   endif
   if (failure%failed() .or. self%pending_code() /= MOTION_OK) then
      deallocate(self%hdf5)
      nullify(self%hdf5)
   endif
   self%is_new = associated(self%hdf5) .and. act_ /= FILE_PARAMETERS%FILE_ACTION_READONLY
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

   subroutine declare_dataset(self, dset_name, dset_kind, nd, owner, error)
   !< Declare a dataset of a file written by all the processes, one of which, the owner, saves it later.
   !<
   !< Every process declares every dataset, in the same order and with the same arguments: so each knows where its own go. If they
   !< do not, all of them have the error when the file is closed. An error of one process does not reach the others before.
   class(hdf5_file_object), intent(inout)         :: self      !< File handler.
   character(*),            intent(in)            :: dset_name !< Dataset name.
   character(*),            intent(in)            :: dset_kind !< Kind of its elements: R8P, R4P, I8P, I4P, I2P, I1P.
   integer(I8P),            intent(in)            :: nd(:)     !< Its dimensions.
   integer(I4P),            intent(in)            :: owner     !< The process that saves it, its rank in the communicator.
   type(motion_error),      intent(out), optional :: error     !< The error: without it a failure stops the program.
   type(hdf5_error)                               :: failure   !< The error, local var.

   if (.not.associated(self%hdf5) .or. .not.self%is_shared) then
      call failure%set(HDF5_ERROR_STATE, 'a dataset is declared in an open file that all the processes write')
   else
#ifdef MOTION_SHARED_FILE
      select case(trim(adjustl(dset_kind)))
      case('R8P')
         call self%hdf5%declare(trim(adjustl(dset_name)), 0._R8P, nd, failure, owner=owner, &
                                compression=self%level_of(nd, 8_I4P))
      case('R4P')
         call self%hdf5%declare(trim(adjustl(dset_name)), 0._R4P, nd, failure, owner=owner, &
                                compression=self%level_of(nd, 4_I4P))
      case('I8P')
         call self%hdf5%declare(trim(adjustl(dset_name)), 0_I8P, nd, failure, owner=owner, &
                                compression=self%level_of(nd, 8_I4P))
      case('I4P')
         call self%hdf5%declare(trim(adjustl(dset_name)), 0_I4P, nd, failure, owner=owner, &
                                compression=self%level_of(nd, 4_I4P))
      case('I2P')
         call self%hdf5%declare(trim(adjustl(dset_name)), 0_I2P, nd, failure, owner=owner, &
                                compression=self%level_of(nd, 2_I4P))
      case('I1P')
         call self%hdf5%declare(trim(adjustl(dset_name)), 0_I1P, nd, failure, owner=owner, &
                                compression=self%level_of(nd, 1_I4P))
      case default
         call failure%set(HDF5_ERROR_ARGUMENT, trim(adjustl(dset_name))//': the kind "'//trim(adjustl(dset_kind))// &
                                               '" is none of R8P, R4P, I8P, I4P, I2P, I1P')
      endselect
#endif
   endif
   call self%report(failure, error)
   endsubroutine declare_dataset

   ! inquire dataset
   function does_dataset_exist(self, dset_name, error) result(does_exist)
   !< Return true if dataset exist in file.
   class(hdf5_file_object), intent(inout) :: self       !< File handler.
   character(*),            intent(in)    :: dset_name  !< Dataset name.
   type(motion_error), intent(out), optional :: error    !< The error: without it a failure stops the program.
   logical                                :: does_exist !< Inquire result.
   type(hdf5_error)                       :: failure    !< The error.

   does_exist = .false.
   if (.not.associated(self%hdf5)) then
      call failure%set(HDF5_ERROR_STATE, 'the file is not open')
   elseif (self%is_shared) then
      call failure%set(HDF5_ERROR_STATE, SHARED_READ)
   else
      does_exist = self%hdf5%has(trim(adjustl(dset_name)), failure)
   endif
   call self%report(failure, error)
   endfunction does_dataset_exist

   subroutine get_dataset_dims(self, dset_name, nd, nd_max, error)
   !< Get dataset dimensions: not allocated if there is no such dataset.
   !< @NOTE A file being written is read too, but one that all the processes write is read once it is closed.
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

   pure function is_writing(self)
   !< Return true if the file is open to be written.
   class(hdf5_file_object), intent(in) :: self       !< File handler.
   logical                             :: is_writing !< It is.

   is_writing = self%is_new
   endfunction is_writing

   pure function level_of(self, nd, bytes) result(level)
   !< Return the level of compression of a dataset: that of the file, or 0 for a small one, which compressed would be larger.
   class(hdf5_file_object), intent(in) :: self           !< File handler.
   integer(I8P),            intent(in) :: nd(:)          !< Its dimensions.
   integer(I4P),            intent(in) :: bytes          !< Bytes of an element.
   integer(I4P)                        :: level          !< The level.
   integer(I8P), parameter             :: SMALL=1024_I8P !< Bytes of the smallest dataset that is compressed.

   level = self%compression ; if (product(nd) * bytes < SMALL) level = 0_I4P
   endfunction level_of

   subroutine save_once_text(self, dset_name, nd, dset, error)
   !< Save a dataset that the file has once, not one for each block: text. In a file written by all the processes they all call it,
   !< with the same values, and the first one writes them.
   class(hdf5_file_object), intent(inout)         :: self      !< File handler.
   character(*),            intent(in)            :: dset_name !< Dataset name.
   integer(I8P),            intent(in)            :: nd(:)     !< Its dimension: none for a scalar.
   character(*),            intent(in)            :: dset(:)   !< Its texts.
   type(motion_error),      intent(out), optional :: error     !< The error: without it a failure stops the program.
   type(hdf5_error)                               :: failure   !< The error, local var.
#ifdef MOTION_SHARED_FILE
   character(:), allocatable                      :: mold      !< A text as long as these.
#endif

   if (.not.self%is_writing()) then
      call failure%set(HDF5_ERROR_STATE, 'the file is not open to be written')
   elseif (size(nd) > 1 .or. product(nd) /= size(dset, kind=I8P)) then
      call failure%set(HDF5_ERROR_SHAPE, dset_name//': '//trim(str(size(dset), .true.))//' texts do not fill '// &
                                         trim(str(size(nd), .true.))//' dimensions, 1 at most, of '// &
                                         trim(str(product(nd), .true.)))
   else
#ifdef MOTION_SHARED_FILE
      mold = repeat(' ', len(dset)) ! a variable: nvfortran 26.9 gives the expression to a class(*) with length 1
      if (self%is_shared) call self%hdf5%declare(dset_name, mold, nd, failure, owner=0_I4P)
#endif
      if (.not.failure%failed() .and. (.not.self%is_shared .or. self%myrank == 0_I4P)) then
         if (size(nd) == 0) then
            call self%hdf5%write(dset_name, dset(1), failure)
         else
            call self%hdf5%write(dset_name, dset, failure)
         endif
      endif
   endif
   call self%report_save(failure, error)
   endsubroutine save_once_text

   subroutine report(self, failure, error)
   !< End an operation with the error of HDFor.
   class(hdf5_file_object), intent(inout)         :: self    !< File handler.
   type(hdf5_error),        intent(in)            :: failure !< The error of HDFor.
   type(motion_error),      intent(out), optional :: error   !< The error.

   call self%note(failure%code, self%filename%chars()//': '//trim(failure%message))
   call self%conclude(error)
   endsubroutine report

   subroutine report_save(self, failure, error)
   !< End a save with its error. A file of all the processes is then given up, whoever found the error: the dataset is declared, and
   !< would be there with zeros. HDFor gives it up only for what fails while it writes, not for what it refuses.
   class(hdf5_file_object), intent(inout)         :: self    !< File handler.
   type(hdf5_error),        intent(in)            :: failure !< The error of the save.
   type(motion_error),      intent(out), optional :: error   !< The error.

   if (failure%failed()) call self%spoil
   call self%report(failure, error)
   endsubroutine report_save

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
   elseif (self%is_shared) then
      call failure%set(HDF5_ERROR_STATE, SHARED_READ)
      return
   endif
   call self%hdf5%dims(trim(adjustl(dset_name)), nd, failure)
   if (failure%failed()) return
   if (product(nd) /= n) call failure%set(HDF5_ERROR_SHAPE, trim(adjustl(dset_name))//' has '//trim(str(product(nd), .true.))// &
                                          ' elements, the array '//trim(str(n, .true.)))
   endsubroutine find_dims

   subroutine save_dims(self, shape_, bytes, nd, level, failure)
   !< Find the dimensions of a dataset to save, those of the open dataspace or without one those of the array, and its level of
   !< compression.
   class(hdf5_file_object),   intent(inout) :: self      !< File handler.
   integer(I8P),              intent(in)    :: shape_(:) !< Shape of the array.
   integer(I4P),              intent(in)    :: bytes     !< Bytes of an element.
   integer(I8P), allocatable, intent(out)   :: nd(:)     !< Dimensions of the dataset.
   integer(I4P),              intent(out)   :: level     !< Level of compression.
   type(hdf5_error),          intent(out)   :: failure   !< The error.

   nd = shape_
   level = 0_I4P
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
   level = self%level_of(nd, bytes)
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
#define SAVE_ONCE_KKP save_once_R8P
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
#define SAVE_ONCE_KKP save_once_R4P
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
#define SAVE_ONCE_KKP save_once_I8P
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
#define SAVE_ONCE_KKP save_once_I4P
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
#define SAVE_ONCE_KKP save_once_I2P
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
#define SAVE_ONCE_KKP save_once_I1P
#include "motion_hdf5_load_save_dataset_agnostic.INC"
endmodule motion_hdf5_file_object
