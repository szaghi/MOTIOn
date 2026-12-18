!< MOTIOn test: the errors that the caller takes, on every process, and two groups of processes that write at the same time.
program motion_errors_mpi_test
!< MOTIOn test: the errors that the caller takes, on every process, and two groups of processes that write at the same time.
!<
!< With the environment variable MOTION_TEST_SMALL_DISK, a directory on a disk of some MB, a full disk is tried too.
use motion
use mpi
use penf, only : I4P, I8P, R4P, R8P
implicit none
integer(I8P), parameter :: CELLS(3) = [4_I8P, 3_I8P, 2_I8P] !< Cells of a block.
type(hdf5_file_object)  :: h5           !< An HDF5 file.
type(xh5f_file_object)  :: xh5f         !< An XH5F file.
type(motion_error)      :: error        !< The error.
real(R8P)               :: p(4,3,2)     !< A field.
real(R8P)               :: q(5,3,2)     !< A field of another shape.
real(R4P)               :: r(4,3,2)     !< A field of another kind.
integer(I8P), allocatable :: dims(:)   !< Dimensions of a dataset.
real(R8P), allocatable  :: large(:,:,:) !< A field that does not fit in a small disk.
character(64)           :: filename     !< Name of the HDF5 file of the process.
character(512)          :: disk         !< Directory of a small disk.
integer(I4P)            :: rank         !< Rank of the process.
integer(I4P)            :: np           !< Number of processes.
integer(I4P)            :: failed       !< Checks failed.
integer(I4P)            :: all_failed   !< Checks failed by all the processes.
integer(I4P)            :: ierr         !< MPI status.

call MPI_INIT(ierr)
call MPI_COMM_RANK(MPI_COMM_WORLD, rank, ierr)
call MPI_COMM_SIZE(MPI_COMM_WORLD, np, ierr)
failed = 0
p = real(rank, R8P)
write(filename, '(A,I0,A)') 'motion_errors_mpi_test-', rank, '.h5'

! an HDF5 file
call h5%open_file(filename='no_such_file.h5', error=error)
call check(MOTION_ERROR_OPEN, 'a missing file')
call h5%save_dataset(dset_name='p', nd=CELLS, dset=p, error=error)
call check(MOTION_ERROR_STATE, 'a file that is not open')
call h5%open_file(filename='no_such_directory/a.h5', act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, error=error)
call check(MOTION_ERROR_OPEN, 'a missing directory')
call h5%open_file(filename=trim(filename), act='sometimes', error=error)
call check(MOTION_ERROR_ARGUMENT, 'an unknown action')
call h5%open_file(filename=trim(filename), act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, error=error)
call check(MOTION_OK, 'a file created')
call h5%save_dataset(dset_name='p', nd=CELLS, dset=p, error=error)
call check(MOTION_OK, 'a dataset')
call h5%save_dataset(dset_name='p', nd=CELLS, dset=p, error=error)
call check(MOTION_ERROR_EXISTS, 'the same dataset again')
q = 7._R8P
call h5%load_dataset(dset_name='p', nd=shape(q, kind=I8P), dset=q, error=error)
call check(MOTION_ERROR_SHAPE, 'a wrong shape, the file still open to be written')
call require(h5%does_dataset_exist(dset_name='p', error=error), 'a dataset there before the file is closed')
call h5%get_dataset_dims(dset_name='p', nd=dims, error=error)
call require(all(dims == CELLS), 'its dimensions before the file is closed')
p = -1._R8P
call h5%load_dataset(dset_name='p', nd=CELLS, dset=p, error=error)
call check(MOTION_OK, 'a dataset read back before the file is closed')
call require(all(p == real(rank, R8P)), 'its values before the file is closed')
r = real(rank, R4P) + 0.1_R4P
call h5%save_dataset(dset_name='r', nd=CELLS, dset=r, error=error)
call check(MOTION_OK, 'a dataset of another kind')
call h5%open_dspace(dataspace_type=HDF5_PARAMETERS%HDF5_DATASPACE_TYPE_SIMPLE, nd=[100_I8P])
call h5%save_dataset(dset_name='small', nd=CELLS, dset=p, error=error)
call check(MOTION_ERROR_SHAPE, 'an array smaller than its dataset')
call h5%close_dspace
call h5%close_file(error=error)
call check(MOTION_OK, 'the file closed after some errors')
call h5%close_file(error=error)
call check(MOTION_ERROR_STATE, 'a file closed again')
call h5%open_file(filename=trim(filename), act=FILE_PARAMETERS%FILE_ACTION_NEWFILE, error=error)
call check(MOTION_ERROR_EXISTS, 'a new file that exists')
call h5%open_file(filename=trim(filename), error=error)
call check(MOTION_OK, 'the file opened')
call h5%load_dataset(dset_name='nothing', nd=CELLS, dset=p, error=error)
call check(MOTION_ERROR_NOT_FOUND, 'a missing dataset')
q = 7._R8P
call h5%load_dataset(dset_name='p', nd=shape(q, kind=I8P), dset=q, error=error)
call check(MOTION_ERROR_SHAPE, 'a wrong shape')
call require(all(q == 7._R8P), 'a wrong shape leaves the array as it was')
r = 7._R4P
call h5%load_dataset(dset_name='p', nd=CELLS, dset=r, error=error)
call check(MOTION_ERROR_KIND, 'a wrong kind')
call h5%load_dataset(dset_name='r', nd=CELLS, dset=p, error=error)
call check(MOTION_OK, 'a dataset loaded into a wider kind')
call require(all(p == real(real(rank, R4P) + 0.1_R4P, R8P)), 'its values in the wider kind')
call h5%load_dataset(dset_name='p', nd=CELLS, dset=p, error=error)
call check(MOTION_OK, 'the dataset loaded after some errors')
call require(all(p == real(rank, R8P)), 'its values')
call h5%close_file(error=error)

! an XDMF file too: the processes share the error
call xh5f%open_file(filename_hdf5='no_such_directory/a.h5', filename_xdmf='no_such_directory/a.xdmf', &
                    act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, error=error)
call check(MOTION_ERROR_OPEN, 'both files in a missing directory')
call xh5f%open_file(filename_hdf5=trim(filename), filename_xdmf='no_such_directory/a.xdmf', &
                    act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, error=error)
call check(MOTION_ERROR_OPEN, 'the XDMF file, of the first process, in a missing directory')
if (rank == np - 1_I4P) filename = 'no_such_directory/'//filename
call xh5f%open_file(filename_hdf5=trim(filename), filename_xdmf='motion_errors_mpi_test.xdmf', &
                    act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, error=error)
call check(MOTION_ERROR_OPEN, 'the HDF5 file of the last process in a missing directory')
call xh5f%open_grid(grid_name='nowhere', error=error)
call check(merge(MOTION_ERROR_STATE, MOTION_OK, rank == 0_I4P), 'a tag for a file that is not open') ! the first one writes it
call xh5f%close_file(error=error)
call check(MOTION_ERROR_STATE, 'files closed that were not opened')
write(filename, '(A,I0,A)') 'motion_errors_mpi_test-', rank, '.h5'
call xh5f%open_file(filename_hdf5=trim(filename), filename_xdmf='motion_errors_mpi_test.xdmf', &
                    act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, error=error)
call check(MOTION_OK, 'good files after the bad ones')
call xh5f%open_block(block_type=XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM, nijk=CELLS, error=error)
call check(MOTION_ERROR_ARGUMENT, 'a block without its origin')
call xh5f%open_block(block_type='round', error=error)
call check(MOTION_ERROR_ARGUMENT, 'a block of an unknown type')
call xh5f%close_file(error=error)
call check(MOTION_OK, 'files closed')

call write_together('motion_errors_mpi_test-all', MPI_COMM_WORLD, 0_I4P)
call test_groups
call get_environment_variable('MOTION_TEST_SMALL_DISK', disk)
if (disk /= '') call test_full_disk(trim(disk))

call MPI_ALLREDUCE(failed, all_failed, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
if (rank == 0_I4P .and. all_failed == 0_I4P) print '(A)', 'errors on every process, two groups of processes: passed'
call MPI_FINALIZE(ierr)
if (all_failed > 0_I4P) error stop 'motion_errors_mpi_test: failed'
contains
   subroutine require(passed, what)
   !< Count a failed check, and tell which one.
   logical,      intent(in) :: passed !< The check holds.
   character(*), intent(in) :: what   !< What is checked.

   if (passed) return
   failed = failed + 1_I4P
   print '(A,I0,A)', 'process ', rank, ', failed: '//what
   endsubroutine require

   subroutine check(code, what)
   !< Check the code of the last error.
   integer(I4P), intent(in) :: code !< The code expected.
   character(*), intent(in) :: what !< What is checked.
   character(16)            :: got  !< The code found.

   write(got, '(I0)') error%code
   call require(error%code == code .and. (error%failed() .eqv. error%message /= ''), &
                what//': '//trim(got)//' '//trim(error%message))
   endsubroutine check

   subroutine write_together(basename, comm, color)
   !< Write a block for each process of a communicator, and count them in the XDMF file.
   character(*), intent(in)  :: basename !< Base of the names of the files.
   integer(I4P), intent(in)  :: comm     !< The communicator.
   integer(I4P), intent(in)  :: color    !< Its number.
   character(64)             :: h5name   !< Name of the HDF5 file.
   character(8)              :: name     !< Name of the block.
   character(:), allocatable :: xml      !< The XDMF file.
   integer(I4P)              :: me, n    !< Rank and number of processes in the communicator.
   integer(I4P)              :: unit     !< Logical unit.
   integer(I4P)              :: bytes    !< Size of the XDMF file.
   integer(I4P)              :: found    !< Blocks found in it.
   integer(I4P)              :: at       !< Place of a block.

   call MPI_COMM_RANK(comm, me, ierr)
   call MPI_COMM_SIZE(comm, n, ierr)
   write(h5name, '(A,I0,A,I0,A)') basename//'-', color, '-', me, '.h5'
   write(name, '(A,I0.3)') 'b', me
   write(filename, '(A,I0,A)') basename//'-', color, '.xdmf'
   call xh5f%open_file(filename_hdf5=trim(h5name), filename_xdmf=trim(filename), comm=comm, &
                       act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, error=error)
   call check(MOTION_OK, 'open '//trim(filename))
   call xh5f%open_grid(grid_name='all', grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION_ASYNC, error=error)
   call check(MOTION_OK, 'open grid')
   call xh5f%open_grid(grid_name='mine', grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION, error=error)
   call check(MOTION_OK, 'open my grid')
   call xh5f%open_block(block_type=XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM, block_name=trim(name), nijk=CELLS, &
                        emin=[0._R8P, 0._R8P, 0._R8P], dxyz=[1._R8P, 1._R8P, 1._R8P], error=error)
   call check(MOTION_OK, 'open block')
   call xh5f%save_block_field(xdmf_field_name='p', nd=shape(p, kind=I8P), field=p, error=error)
   call check(MOTION_OK, 'save field')
   call xh5f%close_block(error=error)
   call check(MOTION_OK, 'close block')
   call xh5f%close_grid(error=error)
   call check(MOTION_OK, 'close my grid')
   call xh5f%close_grid(grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION_ASYNC, error=error)
   call check(MOTION_OK, 'close grid')
   call xh5f%close_file(error=error)
   call check(MOTION_OK, 'close '//trim(filename))
   if (me /= 0_I4P) return
   open(newunit=unit, file=trim(filename), access='stream', form='unformatted', status='old', action='read')
   inquire(unit=unit, size=bytes)
   allocate(character(bytes) :: xml)
   read(unit) xml
   close(unit)
   found = 0
   at = index(xml, '<Grid Name="b')
   do while (at > 0_I4P)
      found = found + 1_I4P
      xml = xml(at+1:)
      at = index(xml, '<Grid Name="b')
   enddo
   call require(found == n, trim(filename)//' has a block of each process of its communicator')
   endsubroutine write_together

   subroutine test_groups
   !< Two halves of the processes write two files at once.
   integer(I4P) :: color !< The half.
   integer(I4P) :: comm  !< Its communicator.

   color = merge(1_I4P, 2_I4P, rank < (np + 1_I4P) / 2_I4P)
   call MPI_COMM_SPLIT(MPI_COMM_WORLD, color, -rank, comm, ierr) ! the order of the ranks is not that of the world
   call write_together('motion_errors_mpi_test-half', comm, color)
   call MPI_COMM_FREE(comm, ierr)
   endsubroutine test_groups

   subroutine test_full_disk(directory)
   !< Write more than the disk holds: the error comes from the write or from the close, and all the processes have it.
   character(*), intent(in) :: directory !< A directory on a small disk.
   logical                  :: is_full   !< An error was found.

   allocate(large(200,200,200))
   large = 1._R8P
   write(filename, '(A,I0,A)') directory//'/full-', rank, '.h5'
   call xh5f%open_file(filename_hdf5=trim(filename), filename_xdmf=directory//'/full.xdmf', &
                       act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, error=error)
   call check(MOTION_OK, 'files on a small disk')
   call xh5f%open_block(block_type=XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM, block_name='b', nijk=[200_I8P, 200_I8P, 200_I8P], &
                        emin=[0._R8P, 0._R8P, 0._R8P], dxyz=[1._R8P, 1._R8P, 1._R8P], error=error)
   call xh5f%save_block_field(xdmf_field_name='large', nd=[200_I8P, 200_I8P, 200_I8P], field=large, error=error)
   is_full = error%code == MOTION_ERROR_IO
   call xh5f%close_block(error=error)
   call xh5f%close_file(error=error)
   if (is_full) error = motion_error(MOTION_ERROR_IO, 'found by the write')
   call check(MOTION_ERROR_IO, 'a full disk')
   endsubroutine test_full_disk
endprogram motion_errors_mpi_test
