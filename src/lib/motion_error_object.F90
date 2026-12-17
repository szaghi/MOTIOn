!< MOTIOn, the outcome of an operation.
module motion_error_object
!< MOTIOn, the outcome of an operation.
use hdfor, only : HDF5_ERROR_ARGUMENT, HDF5_ERROR_CHECKSUM, HDF5_ERROR_EXISTS, HDF5_ERROR_FORMAT, HDF5_ERROR_IO, &
                  HDF5_ERROR_KIND, HDF5_ERROR_MEMORY, HDF5_ERROR_NOT_FOUND, HDF5_ERROR_OPEN, HDF5_ERROR_RANK, &
                  HDF5_ERROR_SHAPE, HDF5_ERROR_SIGNATURE, HDF5_ERROR_STATE, HDF5_ERROR_UNSUPPORTED, HDF5_OK
use penf, only : I4P

implicit none
private
public :: motion_error
public :: MOTION_OK
public :: MOTION_ERROR_ARGUMENT, MOTION_ERROR_CHECKSUM, MOTION_ERROR_EXISTS, MOTION_ERROR_FORMAT, MOTION_ERROR_IO
public :: MOTION_ERROR_KIND, MOTION_ERROR_MEMORY, MOTION_ERROR_NOT_FOUND, MOTION_ERROR_OPEN, MOTION_ERROR_RANK
public :: MOTION_ERROR_SHAPE, MOTION_ERROR_SIGNATURE, MOTION_ERROR_STATE, MOTION_ERROR_TOO_LARGE, MOTION_ERROR_UNSUPPORTED

! the codes are those of HDFor, so that an error of an HDF5 file keeps its own, and one more
integer(I4P), parameter :: MOTION_OK                = HDF5_OK                !< Nothing went wrong.
integer(I4P), parameter :: MOTION_ERROR_OPEN        = HDF5_ERROR_OPEN        !< A file cannot be opened or created.
integer(I4P), parameter :: MOTION_ERROR_IO          = HDF5_ERROR_IO          !< The system refused a read or a write.
integer(I4P), parameter :: MOTION_ERROR_SIGNATURE   = HDF5_ERROR_SIGNATURE   !< Not an HDF5 file.
integer(I4P), parameter :: MOTION_ERROR_FORMAT      = HDF5_ERROR_FORMAT      !< A damaged file.
integer(I4P), parameter :: MOTION_ERROR_CHECKSUM    = HDF5_ERROR_CHECKSUM    !< A checksum does not match.
integer(I4P), parameter :: MOTION_ERROR_UNSUPPORTED = HDF5_ERROR_UNSUPPORTED !< Something that MOTIOn does not read.
integer(I4P), parameter :: MOTION_ERROR_NOT_FOUND   = HDF5_ERROR_NOT_FOUND   !< No dataset of that name.
integer(I4P), parameter :: MOTION_ERROR_KIND        = HDF5_ERROR_KIND        !< The kind of the variable does not hold the values.
integer(I4P), parameter :: MOTION_ERROR_RANK        = HDF5_ERROR_RANK        !< The variable is of another rank.
integer(I4P), parameter :: MOTION_ERROR_SHAPE       = HDF5_ERROR_SHAPE       !< The array has another number of elements.
integer(I4P), parameter :: MOTION_ERROR_STATE       = HDF5_ERROR_STATE       !< The file is not open, or is given up.
integer(I4P), parameter :: MOTION_ERROR_ARGUMENT    = HDF5_ERROR_ARGUMENT    !< An argument missing or unknown.
integer(I4P), parameter :: MOTION_ERROR_EXISTS      = HDF5_ERROR_EXISTS      !< The file, or the dataset, exists.
integer(I4P), parameter :: MOTION_ERROR_MEMORY      = HDF5_ERROR_MEMORY      !< Memory cannot be allocated.
integer(I4P), parameter :: MOTION_ERROR_TOO_LARGE   = 101_I4P                !< More XDMF tags than MPI can gather.

type :: motion_error
   !< The outcome of an operation.
   integer(I4P)   :: code = MOTION_OK !< One of the codes, `MOTION_OK` if nothing went wrong.
   character(256) :: message = ''     !< What happened.
   contains
      procedure, pass(self) :: failed !< Return true if there is an error.
endtype motion_error
contains
   elemental function failed(self)
   !< Return true if there is an error.
   class(motion_error), intent(in) :: self   !< The outcome.
   logical                         :: failed !< There is an error.

   failed = self%code /= MOTION_OK
   endfunction failed
endmodule motion_error_object
