!< MOTIOn test: without `error` a failure of one process stops them all (expected failure).
program motion_xfail_stop_mpi_test
!< MOTIOn test: without `error` a failure of one process stops them all (expected failure).
!<
!< The last process cannot create its HDF5 file; the others would wait for it forever when the XDMF file is closed.
use motion
use mpi
use penf, only : I4P
implicit none
type(xh5f_file_object) :: xh5f     !< An XH5F file.
character(64)          :: filename !< Name of the HDF5 file of the process.
integer(I4P)           :: rank     !< Rank of the process.
integer(I4P)           :: np       !< Number of processes.
integer(I4P)           :: ierr     !< MPI status.

call MPI_INIT(ierr)
call MPI_COMM_RANK(MPI_COMM_WORLD, rank, ierr)
call MPI_COMM_SIZE(MPI_COMM_WORLD, np, ierr)
write(filename, '(A,I0,A)') 'motion_xfail_stop_mpi_test-', rank, '.h5'
if (rank == np - 1_I4P) filename = 'no_such_directory/'//filename
call xh5f%open_file(filename_hdf5=trim(filename), filename_xdmf='motion_xfail_stop_mpi_test.xdmf', &
                    act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE)
call xh5f%open_grid(grid_name='all', grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION_ASYNC)
call xh5f%close_grid(grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION_ASYNC)
call xh5f%close_file
call MPI_FINALIZE(ierr)
endprogram motion_xfail_stop_mpi_test
