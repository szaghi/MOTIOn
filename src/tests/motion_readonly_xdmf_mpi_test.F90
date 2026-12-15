!< Check read-only XDMF open and close through both public interfaces.
program motion_readonly_xdmf_mpi_test
use iso_fortran_env, only: int32
use motion, only: FILE_PARAMETERS, xdmf_file_object, xh5f_file_object
use mpi, only: MPI_COMM_WORLD, MPI_COMM_RANK, MPI_FINALIZE, MPI_INIT
implicit none

character(*), parameter :: xdmf_name = 'motion_readonly_xdmf_mpi_test.xdmf'
character(48) :: hdf5_name
character(:), allocatable :: original
integer(int32) :: ierr, rank
type(xdmf_file_object) :: xdmf
type(xh5f_file_object) :: xh5f

call MPI_INIT(ierr)
call MPI_COMM_RANK(MPI_COMM_WORLD, rank, ierr)
write(hdf5_name, '(a,i0,a)') 'motion_readonly_xdmf_mpi_test-', rank, '.h5'

call xh5f%open_file(filename_hdf5=trim(hdf5_name), filename_xdmf=xdmf_name, act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE)
call xh5f%close_file()
if (rank == 0_int32) original = read_bytes(xdmf_name)

call xh5f%open_file(filename_hdf5=trim(hdf5_name), filename_xdmf=xdmf_name)
if (xh5f%xdmf%error /= 0_int32) error stop 'XH5F read-only XDMF open failed'
call xh5f%close_file()
if (xh5f%xdmf%error /= 0_int32) error stop 'XH5F read-only XDMF close failed'

call xdmf%open_file(filename=xdmf_name)
if (xdmf%error /= 0_int32) error stop 'read-only XDMF open failed'
call xdmf%close_file()
if (xdmf%error /= 0_int32) error stop 'read-only XDMF close failed'

if (rank == 0_int32) then
   if (read_bytes(xdmf_name) /= original) error stop 'read-only open/close modified the XDMF file'
   print '(a)', 'Read-only XDMF open and close passed'
endif
call MPI_FINALIZE(ierr)

contains

   function read_bytes(filename) result(bytes)
   character(*), intent(in) :: filename
   character(:), allocatable :: bytes
   integer(int32) :: unit, nbytes

   inquire(file=filename, size=nbytes)
   if (nbytes <= 0_int32) error stop 'test XDMF file is missing or empty'
   allocate(character(nbytes) :: bytes)
   open(newunit=unit, file=filename, status='old', access='stream', form='unformatted', action='read')
   read(unit) bytes
   close(unit)
   endfunction read_bytes

endprogram motion_readonly_xdmf_mpi_test
