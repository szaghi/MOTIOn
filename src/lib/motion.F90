!< MOTIOn, Modular (HPC) Optimized Toolkit (for) IO (in fortra)n.
module motion
!< MOTIOn, Modular (HPC) Optimized Toolkit (for) IO (in fortra)n.

use motion_error_object
use motion_file_abst_object
use motion_hdf5_file_object
use motion_xdmf_file_object
use motion_xh5f_blocks_object
use motion_xh5f_file_object

implicit none
private
public :: file_base_object, FILE_PARAMETERS
public :: motion_error, MOTION_OK
public :: MOTION_ERROR_ARGUMENT, MOTION_ERROR_CHECKSUM, MOTION_ERROR_EXISTS, MOTION_ERROR_FORMAT, MOTION_ERROR_IO
public :: MOTION_ERROR_KIND, MOTION_ERROR_MEMORY, MOTION_ERROR_NOT_FOUND, MOTION_ERROR_OPEN, MOTION_ERROR_RANK
public :: MOTION_ERROR_SHAPE, MOTION_ERROR_SIGNATURE, MOTION_ERROR_STATE, MOTION_ERROR_TOO_LARGE, MOTION_ERROR_UNSUPPORTED
public :: hdf5_file_object, HDF5_PARAMETERS
public :: xdmf_file_object, XDMF_PARAMETERS
public :: xh5f_file_object, XH5F_PARAMETERS
public :: xh5f_blocks_object, XH5F_KIND_UNIFORM, XH5F_KIND_RECTILINEAR, XH5F_KIND_CURVILINEAR
endmodule motion
