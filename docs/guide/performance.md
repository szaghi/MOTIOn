---
title: Performance
---

# Performance

MOTIOn wrote its HDF5 files with the HDF5 library until it moved to [HDFor](https://github.com/szaghi/HDFor). This page compares the time
of a checkpoint before and after, and says what compression gives and costs.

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

## Compressed checkpoints

What [`compression`](usage.md#compressed-files) gives depends on the data. Two sets of fields in double precision, read from files that a
flow solver wrote, are saved by 4 processes, each in its own file:

- **smooth**: a supersonic flow over a wedge, 1280 fields of 47 kB, 59.9 MB. Much of the domain is a uniform flow.
- **turbulent**: a turbulent boundary layer, 320 fields of 1.3 MB, 407 MB.

| Data | Level | Size | Write, NFS | Read, NFS | Write, memory | Read, memory |
|---|---|---|---|---|---|---|
| smooth | 0 | 100 % | 0.090 s | 0.047 s | 0.008 s | 0.006 s |
| smooth | 1 | 13.6 % | 0.075 s | 0.043 s | 0.055 s | 0.039 s |
| smooth | 3 | 13.3 % | 0.074 s | 0.042 s | 0.055 s | 0.039 s |
| smooth | 6 | 13.0 % | 0.127 s | 0.043 s | 0.108 s | 0.039 s |
| smooth | 9 | 12.9 % | 0.148 s | 0.043 s | 0.134 s | 0.039 s |
| turbulent | 0 | 100 % | 1.203 s | 0.167 s | 0.046 s | 0.027 s |
| turbulent | 1 | 74.5 % | 3.032 s | 0.923 s | 2.252 s | 0.787 s |
| turbulent | 3 | 74.1 % | 3.079 s | 0.911 s | 2.309 s | 0.775 s |
| turbulent | 6 | 73.6 % | 3.623 s | 0.918 s | 2.864 s | 0.782 s |
| turbulent | 9 | 73.5 % | 6.545 s | 0.917 s | 5.863 s | 0.781 s |

Medians of 11, 2026-12-17; every value read back is the one saved, bit by bit. The files were read just after they were written, so the
reading times are those of files that the system still holds in memory.

- **Use level 1 to 3.** Above 3 the files shrink by less than 1 % of the data, and at level 9 the writing takes twice as long.
- **Smooth fields** take an eighth of the space, and on NFS they are not slower to write.
- **Turbulent fields** keep three quarters of their size: the last digits of a double are noise, which no lossless filter makes smaller.
  Here the writing took 2.5 times as long: compress them to save space, not time.

- **Machine:** one node of a cluster (Intel Xeon Gold 6338, shared with other jobs), files on NFS 4.2, and in memory (`/dev/shm`).
- **Software:** gfortran 16.2.0 with `-O2`, Open MPI 5.0.11, HDFor v0.4.0.

## One file on NFS

With [`shared=.true.`](usage.md#one-file-or-many) the writing on NFS is much slower than with a file for each process, compressed or not, and
the more so the smaller the fields are. The same data, machine and software as above, level 0:

| Data | A file each | One file |
|---|---|---|
| smooth, 1280 fields of 47 kB | 0.090 s | 7.9 s |
| turbulent, 320 fields of 1.3 MB | 1.2 s | 7.8 s |

In memory one file of the smooth fields takes 0.028 s, and both are read in the same time. What costs most is that MPI locks the file at each
write, which on NFS is a request to the server. The smooth fields again, medians of 3, with the settings of Open MPI 5.0.11:

| Setting | One file |
|---|---|
| default | 7.9 s |
| `OMPI_MCA_fs_ufs_lock_algorithm=3`, lock only the range written | 3.1 s |
| `OMPI_MCA_io=romio341`, the other MPI-IO of Open MPI | 3.2 s |
| `OMPI_MCA_fs_ufs_lock_algorithm=1`, no lock | 1.1 s |

All gave the right files on one node. **On several nodes, never `OMPI_MCA_fs_ufs_lock_algorithm=1` without `align`.** Without the lock the files
are damaged: NFS clients write back whole pages of their cache, and a page with the bytes of processes of two nodes goes back
with a stale copy of the other's. Measured on the same NFS, 4 nodes of 64 processes, a file of all of 1.7 GB, read back bit by
bit (2026-12-19, jobs 1374802, 1374817, 1374818, HDFor 8487c98):

| Settings | One file | One file, compressed |
|---|---|---|
| `lock_algorithm=1` | wrong values at the processes on the edges of the nodes, twice of two | damaged, twice of two |
| `lock_algorithm=1`, `align=4096` | right, twice of two, but 93 and 137 s, against 1.4 to 3.2 s for a file each | damaged, twice of two |
| default | not done in an hour | |

Since HDFor b3be403, `align` places the chunk indexes and the start of the metadata on its boundaries too, and one aligned file is
right, compressed as well. The same NFS, 4 nodes of 64 processes, `lock_algorithm=1`, 10 blocks a process (20,480 datasets), written by
HDFor's own benchmark with the blocks of MOTIOn; medians of 7, the slowest in brackets (2026-12-20, job 1376940,
[HDFor's guide](https://szaghi.github.io/HDFor/guide/mpi-io#one-file-against-a-file-for-each-rank)):

| Settings | Plain | Compressed |
|---|---|---|
| a file each | 1.07 s (1.49), right 7 of 7 | 0.42 s (0.57), right 7 of 7 |
| one file, `align=4096`, `threshold=1` | 15.5 s (231), right 7 of 7 | 85.6 s (274), right 7 of 7 |
| one file, not aligned (job 1376560) | damaged 7 of 7 | damaged 7 of 7 |

The aligned file was right in 28 runs of 28, these and those of job 1376560
([alignment on NFS](https://szaghi.github.io/HDFor/guide/mpi-io#the-alignment-on-nfs)), but by the median it is 14 to 200 times
slower than a file each. In 9 runs of 14 it waited 41 to 274 s, and the file not aligned waits as often: the waits come from one file
written by several nodes, not from the alignment, and the 93 and 137 s above fit such waits. Without them, in its quickest runs, it is
still 10 to 40 times slower.

The HDF5 library is no safer there: in the same case, its contiguous datasets not aligned were all wrong, 8,192 of 8,192, and its
compressed ones were not written, or the writing hung; aligned contiguous ones were right, as HDFor's
([HDFor#6](https://github.com/szaghi/HDFor/issues/6#issuecomment-7873811876), jobs 1375251 and 1375349).

On Lustre one file of all written from several nodes was right without the lock: 2 nodes of 96 processes, contiguous, compressed,
and compressed aligned, every dataset read back right; there `align` pays, as compressed datasets not aligned took 5 times as long
([HDFor#6](https://github.com/szaghi/HDFor/issues/6#issuecomment-7874063639), ESA SpaceHPC, stripe count 7).

On NFS, and on several nodes above all, write a file for each process. Where one file is required, open it with
`shared=.true., align=4096, threshold=1` under `OMPI_MCA_fs_ufs_lock_algorithm=1`: right, but 14 to 200 times slower. It is
right because each dataset of MOTIOn's file is written by the one process that owns its block; alignment would not protect a dataset
written in parts by several processes, whose parts share pages
([HDFor's best practice](https://szaghi.github.io/HDFor/guide/mpi-io#best-practice)). `OMPI_MCA_sharedfp=individual` takes no lock file at each
`MPI_File_open`, which on several nodes once waited 13 minutes ([HDFor's guide](https://github.com/szaghi/HDFor/blob/main/docs/guide/parallel.md#on-nfs)),
and it changes no byte of the files.

## A checkpoint on a cluster

Each process writes 100 blocks of 24³ cells and 6 fields in double precision, 66 MB, with the five writers in turn: a file for each
process and one file of all, each plain and at compression level 1, and the HDF5 library writing one file with MPI-IO. Then each
process reads its blocks back with MOTIOn and compares the bits. Medians of 21 checkpoints, seconds to write:

| Processes | Data | A file each | A file each, level 1 | One file | One file, level 1 | HDF5 library, one file |
|---|---|---|---|---|---|---|
| 1 | 66 MB | 0.186 | 1.174 | 0.277 | 1.200 | 0.209 |
| 32, one node | 2.1 GB | 2.19 | 2.32 | 9.61 | 11.51 | 49.11 |

Every bit was read back right. Level 1 makes the files 64 to 71 % as large. The data were read back in 0.06 to 0.30 s on one process,
0.5 to 2.9 s on 32.

- **A file for each process is the fastest**, on one process and on 32.
- **One file of all is 5 times faster than the HDF5 library's** on 32 processes. On one process it is 0.07 s slower: there write a
  file for each.
- **On several nodes of NFS one file is slow**, [above](#one-file-on-nfs): damaged without the lock of Open MPI unless aligned, and 14
  to 200 times slower than a file each when aligned. 256 processes on 4 nodes were not measured with this benchmark for that.

- **Machine:** medooza, nodes of two Intel Xeon Gold 6338 (64 cores), files on NFS 4.2 (an Isilon server), 2026-12-19, jobs 1374597
  and 1374802.
- **Software:** gfortran 16.2.0 with `-O2`, Open MPI 5.0.11 with `OMPI_MCA_fs_ufs_lock_algorithm=1` (on one node only) and
  `OMPI_MCA_sharedfp=individual`; MOTIOn 6d36478, HDFor 8487c98; the HDF5 library 2.3.0 with MPI.
- **Run it:** `scripts/bench_checkpoint.slurm` and `scripts/bench/bench_checkpoint.F90`; the script says how.

## Run it

The program of the first comparison takes the directory to write to, the blocks of each process and the number of checkpoints, and prints the seconds of each:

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
