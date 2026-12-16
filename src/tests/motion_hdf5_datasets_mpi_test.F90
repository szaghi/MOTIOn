!< MOTIOn test: datasets of every kind and rank, written to a file of each rank and loaded back.
program motion_hdf5_datasets_mpi_test
!< MOTIOn test: datasets of every kind and rank, written to a file of each rank and loaded back.
use, intrinsic :: iso_fortran_env, only : int64
use motion, only : FILE_PARAMETERS, HDF5_PARAMETERS, hdf5_file_object
use mpi
use penf, only : I1P, I2P, I4P, I8P, R4P, R8P
implicit none
integer(int64), parameter   :: N(7) = [2_int64, 3_int64, 4_int64, 2_int64, 1_int64, 3_int64, 2_int64] !< Dimensions.
type(hdf5_file_object)      :: file_        !< The file.
type(hdf5_file_object)      :: copy         !< Another handler of the same file.
integer(int64), allocatable :: nd(:)        !< Dimensions of a dataset.
character(64)               :: filename     !< Name of the file.
integer(I4P)                :: rank         !< Rank of the process.
integer(I4P)                :: failed       !< Checks failed.
integer(I4P)                :: all_failed   !< Checks failed by all the ranks.
integer(I4P)                :: ierr         !< MPI status.
integer(I4P)                :: i            !< Counter.
real(R8P)                   :: wide(5,6)    !< An array larger than its dataset.
real(R8P)                   :: flat(24)     !< The elements of an array of another rank.
real(R8P)                   :: cube(2,3,4)  !< The same elements, with their shape.

call MPI_INIT(ierr)
call MPI_COMM_RANK(MPI_COMM_WORLD, rank, ierr)
failed = 0
flat = [(real(i, R8P) / 3._R8P + rank, i=1, 24)]
wide = reshape([(real(i, R8P), i=1, 30)], [5, 6])
write(filename, '(A,I0,A)') 'motion_hdf5_datasets_mpi_test-', rank, '.h5'
call file_%open_file(filename=trim(filename), act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE)
call check(file_%error == 0_I4P, 'the file is created')
call save_R8P
call save_R4P
call save_I8P
call save_I4P
call save_I2P
call save_I1P
! the dimensions of a dataset are those given, whatever the shape of the array
call file_%open_dspace(dataspace_type=HDF5_PARAMETERS%HDF5_DATASPACE_TYPE_SIMPLE, nd=N(1:3))
call file_%save_dataset(dset_name='from_rank_1', nd=24_int64, dset=flat)
call file_%close_dspace
call file_%open_dspace(dataspace_type=HDF5_PARAMETERS%HDF5_DATASPACE_TYPE_SIMPLE, nd=[3_int64, 4_int64])
call file_%save_dataset(dset_name='from_a_larger_one', nd=[3_int64, 4_int64], dset=wide)
call file_%close_dspace
! two handlers of a file, as two copies of an identifier
copy = file_
call copy%open_dspace(dataspace_type=HDF5_PARAMETERS%HDF5_DATASPACE_TYPE_SIMPLE, nd=[24_int64])
call copy%save_dataset(dset_name='from_a_copy', nd=24_int64, dset=flat)
call copy%close_dspace
call check(file_%does_dataset_exist('from_a_copy'), 'what a copy of the handler wrote is there')
call check(.not.file_%does_dataset_exist('nothing'), 'what was not written is not there')
call file_%close_file
call check(file_%error == 0_I4P, 'the file is closed')

call file_%open_file(filename=trim(filename), act=FILE_PARAMETERS%FILE_ACTION_READONLY)
call check(file_%error == 0_I4P, 'the file is opened')
call load_R8P
call load_R4P
call load_I8P
call load_I4P
call load_I2P
call load_I1P
call file_%get_dataset_dims(dset_name='from_rank_1', nd=nd)
call check(size(nd) == 3, 'rank of a dataset')
if (size(nd) == 3) call check(all(nd == N(1:3)), 'dimensions of a dataset')
call file_%load_dataset(dset_name='from_rank_1', nd=N(1:3), dset=cube)
call check(all(reshape(cube, [24]) == flat), 'an array written from another rank')
flat = 0._R8P
call file_%load_dataset(dset_name='from_rank_1', nd=[24_int64], dset=flat)
call check(all(reshape(cube, [24]) == flat), 'and loaded into another rank')
call file_%load_dataset(dset_name='from_a_larger_one', nd=[12_int64], dset=flat(1:12))
call check(all(flat(1:12) == [(real(i, R8P), i=1, 12)]), 'the first elements of a larger array')
call check(file_%does_dataset_exist('R8P_0'), 'a dataset is there')
call check(.not.file_%does_dataset_exist('nothing'), 'another is not')
call file_%close_file

call MPI_ALLREDUCE(failed, all_failed, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
if (rank == 0_I4P .and. all_failed == 0_I4P) print '(A)', 'datasets of every kind and rank: passed'
call MPI_FINALIZE(ierr)
if (all_failed > 0_I4P) error stop 'motion_hdf5_datasets_mpi_test: failed'
contains
   subroutine check(passed, what)
   !< Count a failed check, and tell which one.
   logical,      intent(in) :: passed !< The check holds.
   character(*), intent(in) :: what   !< What is checked.

   if (passed) return
   failed = failed + 1_I4P
   print '(A,I0,A)', 'rank ', rank, ', failed: '//what
   endsubroutine check

#define KKP R8P
#define VARTYPE real
#define CONVERT real
#define NAME 'R8P'
#define SAVE_ALL save_R8P
#define LOAD_ALL load_R8P
#include "motion_hdf5_datasets_test.INC"

#define KKP R4P
#define VARTYPE real
#define CONVERT real
#define NAME 'R4P'
#define SAVE_ALL save_R4P
#define LOAD_ALL load_R4P
#include "motion_hdf5_datasets_test.INC"

#define KKP I8P
#define VARTYPE integer
#define CONVERT int
#define NAME 'I8P'
#define SAVE_ALL save_I8P
#define LOAD_ALL load_I8P
#include "motion_hdf5_datasets_test.INC"

#define KKP I4P
#define VARTYPE integer
#define CONVERT int
#define NAME 'I4P'
#define SAVE_ALL save_I4P
#define LOAD_ALL load_I4P
#include "motion_hdf5_datasets_test.INC"

#define KKP I2P
#define VARTYPE integer
#define CONVERT int
#define NAME 'I2P'
#define SAVE_ALL save_I2P
#define LOAD_ALL load_I2P
#include "motion_hdf5_datasets_test.INC"

#define KKP I1P
#define VARTYPE integer
#define CONVERT int
#define NAME 'I1P'
#define SAVE_ALL save_I1P
#define LOAD_ALL load_I1P
#include "motion_hdf5_datasets_test.INC"
endprogram motion_hdf5_datasets_mpi_test
