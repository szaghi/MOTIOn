---
title: Performance
---

# Performance

MOTIOn wrote its HDF5 files with the HDF5 library until it moved to [HDFor](https://github.com/szaghi/HDFor). This page compares the time
of a checkpoint before and after.

## A checkpoint, with the HDF5 library and with HDFor

Each process writes its own HDF5 file, and the first one the XDMF file. A block has 24³ cells and 6 variables in double precision, each
saved as a section that is not contiguous, `q(v,1:ni,1:nj,1:nk,b)`, of an array that also holds 3 layers of ghost cells.

| Processes × blocks | Data | HDF5 library | HDFor | Difference |
|---|---|---|---|---|
| 1 × 800 | 0.53 GB | 5.721 s | 5.531 s | −3.3 % |
| 32 × 100 | 2.12 GB | 4.809 s | 4.810 s | +0.0 % |

Medians of 21 checkpoints each, the two versions in turn, 2026-12-16. The minima are 5.363 s and 5.060 s on 1 process, 4.614 s and 4.436 s
on 32.

- **Machine:** one node of a cluster (Intel Xeon Ice Lake, 64 cores, shared with a light load), files on NFS 4.2.
- **Software:** gfortran 16.2.0 with `-O2`, Open MPI 5.0.11; HDF5 2.3.0 (development version, static, `-O3 -DNDEBUG`); HDFor v0.1.2.

Here the file system takes most of the time, so the table says that a checkpoint costs the same, not that the two libraries are equally
fast. With the files in memory the library counts for more:

| Compiler | Processes × blocks | HDF5 library | HDFor | Difference |
|---|---|---|---|---|
| gfortran 16.2 | 1 × 800 | 0.365 s | 0.332 s | −9.1 % |
| gfortran 16.2 | 4 × 200 | 0.106 s | 0.099 s | −6.8 % |
| nvfortran 26.9 | 1 × 800 | 0.484 s | 0.386 s | −20.3 % |
| nvfortran 26.9 | 4 × 200 | 0.205 s | 0.142 s | −30.7 % |

Medians of 21 as above, on a workstation in use (Intel Core i9-13900KF), the same versions of the libraries. Two sessions of the gfortran
cases differ by up to 10 points: read them as "not slower". The nvfortran ones repeat within 2.

## Run it

The program takes the directory to write to, the blocks of each process and the number of checkpoints, and prints the seconds of each:

```bash
mpirun -np 32 ./checkpoint /path/to/directory 100 3
```

::: details checkpoint.F90
```fortran
program checkpoint
!< Write a checkpoint of NB blocks per process, REPS times, and print the seconds each one takes: checkpoint DIR NB REPS
use motion
use mpi
use penf
implicit none
integer(I4P), parameter       :: NV=6, NI=24, NG=3                     !< Variables, cells per side, ghost cells.
integer(I8P), parameter       :: NIJK(3)=[24_I8P,24_I8P,24_I8P]        !< Cells saved.
type(xh5f_file_object)        :: xh5f                                  !< File handler.
real(R8P),        allocatable :: q(:,:,:,:,:)                          !< Variables, ghost cells included.
real(R8P),        allocatable :: seconds(:)                            !< Time of each checkpoint.
real(R8P)                     :: start                                 !< Starting time.
character(:),     allocatable :: block_name                            !< Name of a block.
character(200)                :: directory, argument                   !< Command line arguments.
integer(I4P)                  :: nb, reps, b, v, i, j, k, r, me, ierr  !< Counters, process, error.

call MPI_INIT(ierr)
call MPI_COMM_RANK(MPI_COMM_WORLD, me, ierr)
call get_command_argument(1, directory)
call get_command_argument(2, argument) ; read(argument, *) nb
call get_command_argument(3, argument) ; read(argument, *) reps
allocate(q(NV,1-NG:NI+NG,1-NG:NI+NG,1-NG:NI+NG,nb), seconds(reps))
do b=1, nb ; do k=1-NG, NI+NG ; do j=1-NG, NI+NG ; do i=1-NG, NI+NG ; do v=1, NV
   q(v,i,j,k,b) = sin(0.1_R8P*i)*cos(0.2_R8P*j) + 0.01_R8P*k + v + 10*b + 1000*me
enddo ; enddo ; enddo ; enddo ; enddo
do r=1, reps
   if (me==0) call execute_command_line('sync -f '//trim(directory))
   call MPI_BARRIER(MPI_COMM_WORLD, ierr)
   start = MPI_WTIME()
   call xh5f%open_file(filename_hdf5=trim(directory)//'/checkpoint-'//trim(strz(me,6))//'.h5', &
                       filename_xdmf=trim(directory)//'/checkpoint.xdmf', act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE)
   call xh5f%open_grid(grid_name='blocks', grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION_ASYNC)
   call xh5f%open_grid(grid_name='mpi_'//trim(strz(me,6)), grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION)
   do b=1, nb
      block_name = 'block_'//trim(strz(b,9))//'-proc'//trim(strz(me,6))
      call xh5f%open_block(block_type=XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM, block_name=block_name, nijk=NIJK, &
                           emin=[0._R8P,1._R8P,2._R8P], dxyz=[0.1_R8P,0.2_R8P,0.3_R8P], time=1._R8P)
      call xh5f%save_block_field(xdmf_field_name='time_iteration', field=7_I8P,          &
                                 field_center=XDMF_PARAMETERS%XDMF_ATTR_CENTER_GRID,     &
                                 hdf5_field_name=block_name//'-time_iteration')
      do v=1, NV
         call xh5f%save_block_field(xdmf_field_name='q'//trim(str(v,.true.)), nd=NIJK, field=q(v,1:NI,1:NI,1:NI,b), &
                                    hdf5_field_name=block_name//'-q'//trim(str(v,.true.)))
      enddo
      call xh5f%close_block
   enddo
   call xh5f%close_grid
   call xh5f%close_grid(grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION_ASYNC)
   call xh5f%close_file
   call MPI_BARRIER(MPI_COMM_WORLD, ierr)
   seconds(r) = MPI_WTIME() - start
enddo
if (me==0) print '(*(F8.4))', seconds
call MPI_FINALIZE(ierr)
endprogram checkpoint
```
:::
