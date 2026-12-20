---
title: Usage
---

# Usage

The examples below are adapted from `src/tests/motion_write_xdmf_file_test.F90`.

## Quick start — XH5F (high-level API)

Import the library and declare a handler:

```fortran
use motion
use penf ! the kinds, str and strz
implicit none
type(xh5f_file_object) :: xh5f
```

### Write a Cartesian uniform domain

The following writes one HDF5 file per MPI rank plus a single XDMF descriptor assembled by the master rank. All MPI coordination is internal — no explicit `if (myrank == 0)` branches needed.

```fortran
integer(I8P) :: nijk(3)
real(R8P)    :: emin(3), dxyz(3), time
integer(I4P) :: b, myrank

nijk  = [16_I8P, 16_I8P, 16_I8P]
dxyz  = [1._R8P, 1._R8P, 1._R8P]
emin  = [0._R8P, 0._R8P, 0._R8P]
time  = 0.56_R8P

call xh5f%open_file(filename_hdf5='sim-mpi_'//trim(strz(myrank,2))//'.h5', &
                    filename_xdmf='sim-mpi_procs_02.xdmf',                 &
                    act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE)

call xh5f%open_grid(grid_name='blocks', grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION_ASYNC)
call xh5f%open_grid(grid_name='mpi_'//trim(strz(myrank,2)), &
                    grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION)

do b = 1, nb_proc  ! blocks owned by this rank
   call xh5f%open_block(block_type = XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM, &
                        block_name = 'block_'//trim(strz(global_b,2)),              &
                        nijk       = nijk,                                          &
                        emin       = emin,                                          &
                        dxyz       = dxyz,                                          &
                        time       = time)

   ! Grid-centered scalar stored inline (small value → XML)
   call xh5f%save_block_field(xdmf_field_name = 'Time',                                &
                              field           = time,                                  &
                              field_center    = XDMF_PARAMETERS%XDMF_ATTR_CENTER_GRID, &
                              field_format    = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_FORMAT_XML)

   ! Cell-centered scalar 3D stored in HDF5
   call xh5f%save_block_field(xdmf_field_name = 'pressure',                              &
                              nd              = nijk,                                    &
                              field           = pressure(1:nijk(1),1:nijk(2),1:nijk(3)), &
                              field_center    = XDMF_PARAMETERS%XDMF_ATTR_CENTER_CELL,   &
                              field_format    = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_FORMAT_HDF, &
                              hdf5_field_name = 'block_01-pressure')

   call xh5f%close_block
enddo

call xh5f%close_grid
call xh5f%close_grid(grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION_ASYNC)
call xh5f%close_file
```

### Vector, tensor6, tensor, and matrix fields

The leading dimension of `nd` selects the XDMF attribute type automatically:

```fortran
! Vector (3 components)
call xh5f%save_block_field(xdmf_field_name = 'velocity',                                       &
                           nd              = [3_I8P, nijk(1), nijk(2), nijk(3)],               &
                           field           = vel(1:3, 1:nijk(1), 1:nijk(2), 1:nijk(3)),        &
                           field_center    = XDMF_PARAMETERS%XDMF_ATTR_CENTER_CELL,            &
                           field_format    = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_FORMAT_HDF,  &
                           hdf5_field_name = 'block_01-velocity')

! Symmetric tensor (6 components)
call xh5f%save_block_field(xdmf_field_name = 'stress6',                                        &
                           nd              = [6_I8P, nijk(1), nijk(2), nijk(3)],               &
                           field           = sig6(1:6, 1:nijk(1), 1:nijk(2), 1:nijk(3)),       &
                           field_center    = XDMF_PARAMETERS%XDMF_ATTR_CENTER_CELL,            &
                           field_format    = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_FORMAT_HDF,  &
                           hdf5_field_name = 'block_01-stress6')

! Full tensor (9 components)
call xh5f%save_block_field(xdmf_field_name = 'stress',                                         &
                           nd              = [9_I8P, nijk(1), nijk(2), nijk(3)],               &
                           field           = sig(1:9, 1:nijk(1), 1:nijk(2), 1:nijk(3)),        &
                           field_center    = XDMF_PARAMETERS%XDMF_ATTR_CENTER_CELL,            &
                           field_format    = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_FORMAT_HDF,  &
                           hdf5_field_name = 'block_01-stress')

! General matrix (m components)
call xh5f%save_block_field(xdmf_field_name = 'matrix',                                         &
                           nd              = [12_I8P, nijk(1), nijk(2), nijk(3)],              &
                           field           = mat(1:12, 1:nijk(1), 1:nijk(2), 1:nijk(3)),       &
                           field_center    = XDMF_PARAMETERS%XDMF_ATTR_CENTER_CELL,            &
                           field_format    = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_FORMAT_HDF,  &
                           hdf5_field_name = 'block_01-matrix')
```

### Other Fortran kinds

The same method works for `R4P`, `I8P`, `I4P`, `I2P`, `I1P`:

```fortran
real(R4P) :: pressure_r4p(nijk(1), nijk(2), nijk(3))

call xh5f%save_block_field(xdmf_field_name = 'pressure-R4P',                             &
                           nd              = nijk,                                       &
                           field           = pressure_r4p,                               &
                           field_center    = XDMF_PARAMETERS%XDMF_ATTR_CENTER_CELL,     &
                           field_format    = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_FORMAT_HDF, &
                           hdf5_field_name = 'block_01-pressure-R4P')
```

### Cartesian and curvilinear blocks

```fortran
! Cartesian (variable spacing) — pass per-axis node coordinate arrays
call xh5f%open_block(block_type = XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN, &
                     block_name = 'block_01',                            &
                     nijk       = nijk,                                  &
                     x          = x(0:nijk(1)),                          &
                     y          = y(0:nijk(2)),                          &
                     z          = z(0:nijk(3)),                          &
                     time       = time)

! Curvilinear — pass full node coordinate array [3, 0:ni, 0:nj, 0:nk]
call xh5f%open_block(block_type = XH5F_PARAMETERS%XH5F_BLOCK_CURVILINEAR, &
                     block_name = 'block_01',                              &
                     nijk       = nijk,                                    &
                     nodes      = nodes(1:3, 0:nijk(1), 0:nijk(2), 0:nijk(3)), &
                     time       = time)
```

---

## One file or many

Without more, each process writes its own HDF5 file, and waits for nobody. With `shared=.true.` all the processes of the communicator write one file:
easier to move, to archive and to restart from with another number of processes. The datasets are the same, with the same names, and the XDMF file names
one HDF5 file in place of many.

Every process must then know the datasets of the others before the first is written, so the blocks and the fields are declared:

- `declare_blocks`, once after `open_file`: every process calls it with its own blocks, or with none;
- `declare_field`, once for each field saved in the HDF5 file: every process calls it, for the same fields in the same order. It makes the dataset
  `<block>-<field>` of every block of every process.

Then each process opens and saves its own blocks, in any order, as in a file of its own:

```fortran
program one_file
use motion
use mpi
use penf, only : I4P, I8P, R8P
implicit none
type(xh5f_file_object)  :: xh5f
integer(I8P), parameter :: nijk(3) = [16_I8P, 16_I8P, 16_I8P]
real(R8P)               :: pressure(16,16,16), velocity(3,16,16,16)
integer(I4P)            :: myrank, ierr
character(8)            :: name

call MPI_INIT(ierr)
call MPI_COMM_RANK(MPI_COMM_WORLD, myrank, ierr)
write(name, '(A,I2.2)') 'block_', myrank
pressure = real(myrank, R8P)
velocity = 1._R8P

call xh5f%open_file(filename_hdf5='sim.h5', filename_xdmf='sim.xdmf', act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, shared=.true.)
call xh5f%declare_blocks(block_name=[name], block_type=[XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM], nijk=reshape(nijk, [3,1]))
call xh5f%declare_field(field_name='pressure', field_kind='R8P')
call xh5f%declare_field(field_name='velocity', field_kind='R8P', components=3_I8P)

call xh5f%open_grid(grid_name='blocks', grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION_ASYNC)
call xh5f%open_block(block_type=XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM, block_name=name, nijk=nijk, &
                     emin=[16._R8P * myrank, 0._R8P, 0._R8P], dxyz=[1._R8P, 1._R8P, 1._R8P])
call xh5f%save_block_field(xdmf_field_name='pressure', nd=nijk, field=pressure)
call xh5f%save_block_field(xdmf_field_name='velocity', nd=[3_I8P, nijk], field=velocity)
call xh5f%close_block
call xh5f%close_grid(grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION_ASYNC)
call xh5f%close_file
call MPI_FINALIZE(ierr)
end program one_file
```

- **The name of the file is the same on every process**: a name with the rank in it, left from a file for each, is an error.
- **`open_file`, `declare_blocks`, `declare_field` and `close_file` are called by every process**, also by one without blocks.
- **The name of a dataset** is `<block>-<field>` if `save_block_field` gets no `hdf5_field_name`; one given must be that too.
- **A field of the nodes** is declared with `field_center=XDMF_PARAMETERS%XDMF_ATTR_CENTER_NODE`, a number for each block with
  `XDMF_ATTR_CENTER_GRID`. What goes in the XDMF file (`XDMF_DATAITEM_NUMBER_FORMAT_XML`) is not declared.
- **On NFS it is slow** with many small fields, tens of times slower than a file for each process: see [the measures](performance.md#one-file-on-nfs),
  and on several nodes never without the lock of Open MPI unless the file is aligned (`align=4096, threshold=1`): it is damaged.
- **The file system's options** go to `open_file` with `shared=.true.`, all off by default:

  ```fortran
  call xh5f%open_file(filename_hdf5='sim.h5', filename_xdmf='sim.xdmf', act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, shared=.true., &
                      info=info, align=1048576, threshold=65536, gather=4194304)
  ```

  `info` is an MPI info object (`MPI_INFO_CREATE`, `MPI_INFO_SET`), whose hints go to `MPI_File_open`; with `align` every dataset
  of `threshold` bytes or more starts at a multiple of `align` bytes, as the stripes of a parallel file system ask, and the file
  is larger; with `gather` the writes of a process that follow one another are held up to that many bytes and written as one,
  and the file is the same, byte for byte. They are [HDFor's](https://github.com/szaghi/HDFor), as the HDF5 library's
  `h5pset_fapl_mpio_f` and `h5pset_alignment_f` give them.
- **A declared dataset that nobody saves** stays in the file, with zeros; in a [compressed](#compressed-files) file it is an error. A block that nobody opens is not in the [header](#files-that-say-what-they-hold), if there is one.
- **An error of one process**, such as a dataset that is not declared or a full disk, is an error for all when the file is closed, also if the
  process is alone: the file is not finished, and no reader opens it. So is a declaration that is not the same on all. After a save that
  failed, write the file again from the start.
- **The same program writes both**: in a file for each process the two declarations only fill `xh5f%blocks`, the table of the blocks of all the processes.
- **To read it** each process opens the file by itself, as any other.

It needs the part of HDFor that uses MPI, which the modes of MOTIOn's `fobos` compile; see
[Installation](installation.md#one-file-for-all-the-processes) for your project. Without it `shared=.true.` is the error `MOTION_ERROR_UNSUPPORTED`.

## Compressed files

With `compression` the HDF5 file is smaller: the fields, and the nodes of curvilinear blocks, go through the shuffle and deflate filters of HDF5, which every
HDF5 reader undoes by itself. Nothing is lost: what is read back has the same bits.

```fortran
call xh5f%open_file(filename_hdf5=rank_filename, filename_xdmf='sim.xdmf', act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, compression=3)
```

- **The level** goes from 0, no compression, the default, to 9. It costs time: see [what it gives and what it costs](performance.md#compressed-checkpoints).
- **The rest of the program does not change**, and neither does the XDMF file. `load_block_field` and `load_dataset` read compressed files as the others.
- **A dataset under 1 kB is not compressed**, because it would be larger, and neither is the [header](#files-that-say-what-they-hold).
- **With `shared=.true.`** all the processes ask for the same level. Each compresses what it saves, and keeps it in memory, compressed, until the file is closed,
  because the place of a block depends on the size of those before it. A compressed field that is declared must be saved: if it is not, all have the error
  `MOTION_ERROR_STATE` when the file is closed, where without compression it would read as zeros.

`hdf5%open_file` takes `compression` too: there every dataset of 1 kB or more is compressed.

## Files that say what they hold

An HDF5 file of blocks and fields does not say by itself which are its ghost layers, its iteration or its units. With a call to `set_metadata` MOTIOn adds a
header to the file, the group `/xh5f`, so that a program reads it without the XDMF file and without the input of the run. What is in it, and a reader in
Python: [XH5F v1 layout](xh5f-v1.md).

```fortran
call xh5f%open_file(filename_hdf5=filename, filename_xdmf='sim.xdmf', act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE)
call xh5f%set_metadata(null_axes      = [.false., .false., .true.], & ! nothing varies along z
                       time_iteration = 1200_I8P,                   &
                       time_unit      = 's',                        &
                       length_unit    = 'm',                        &
                       constant_name  = ['gamma', 'R    '],         &
                       constant_value = [1.4_R8P, 287.05_R8P],      &
                       field_name     = ['pressure', 'velocity'],   &
                       field_unit     = ['Pa ', 'm/s'])

! the ghost layers among the cells of the block, at the low and at the high side of x, y, z, and its level of refinement
call xh5f%open_block(block_type = XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM,                  &
                     block_name = 'block_01', nijk = nijk, emin = emin, dxyz = dxyz, time = time, &
                     ghosts     = reshape([3, 3,  3, 3,  3, 3], [2,3]), level = 2)
```

- **Nothing is asked**: what is not given is written as such (-1, NaN, a blank), and `call xh5f%set_metadata` alone is enough for a header. The names, kinds
  and cells of the blocks, their origins and spacings, the time and the fields come from `open_block` and `save_block_field`.
- **It is called while the file is open**, before or after the blocks, also more than once: what is given replaces what was there.
- **`nijk` counts the ghost layers**, and `emin` is the corner of the first cell stored, a ghost if there are any: `ghosts` says how many they are.
- **`ghosts` and `level`** may be given to `declare_blocks` instead; what `open_block` gives counts more.
- **In a file written by all the processes** they all call it, with the same values, and those of the first process are written. If some do not call it, all
  have an error when the file is closed.
- **Without the call** there is no header: the files are, byte by byte, those of before.

## Low-level API — HDF5 + XDMF separately

When you need full control over the XDMF structure, use `hdf5_file_object` and `xdmf_file_object` independently:

```fortran
type(hdf5_file_object) :: hdf5
type(xdmf_file_object) :: xdmf

call hdf5%open_file(filename='out.h5', act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE)
call xdmf%open_file(filename='out.xdmf', act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE)

call xdmf%open_domain_tag
call xdmf%open_grid_tag(grid_name='blocks', grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION_ASYNC)
call xdmf%open_grid_tag(grid_name='mpi_00', grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION)

do b = 1, nb_proc
   call hdf5%open_dspace(dataspace_type=HDF5_PARAMETERS%HDF5_DATASPACE_TYPE_SIMPLE, nd=nijk)

   call xdmf%open_grid_tag(grid_name='block_'//trim(strz(b,2)))
   call xdmf%open_geometry_tag(geometry_type=XDMF_PARAMETERS%XDMF_GEOMETRY_TYPE_ODXYZ)
   call xdmf%write_dataitem_tag(content          = trim(str([emin(3),emin(2),emin(1)], separator=' ')), &
                                item_dimensions  = '3',                                                &
                                number_type      = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_TYPE_FLOAT,    &
                                number_precision = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_PRECISION_8,   &
                                number_format    = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_FORMAT_XML)
   call xdmf%write_dataitem_tag(content          = trim(str([dxyz(3),dxyz(2),dxyz(1)], separator=' ')), &
                                item_dimensions  = '3',                                                  &
                                number_type      = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_TYPE_FLOAT,      &
                                number_precision = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_PRECISION_8,     &
                                number_format    = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_FORMAT_XML)
   call xdmf%close_geometry_tag
   call xdmf%write_topology_tag(topology_type       = XDMF_PARAMETERS%XDMF_TOPOLOGY_TYPE_3DCORECTMESH, &
                                topology_dimensions = trim(str([nijk(3),nijk(2),nijk(1)], separator=' ')))
   call xdmf%write_time_tag(time_value=trim(str(time)))

   ! Save data to HDF5 and reference it from XDMF
   call hdf5%save_dataset(dset_name='block_01-pressure', nd=nijk, dset=pressure)
   call xdmf%open_attribute_tag(attribute_name   = 'pressure',                              &
                                attribute_center = XDMF_PARAMETERS%XDMF_ATTR_CENTER_CELL,  &
                                attribute_type   = XDMF_PARAMETERS%XDMF_ATTR_TYPE_SCALAR)
   call xdmf%write_dataitem_tag(content          = hdf5%filename//':block_01-pressure',       &
                                item_dimensions  = trim(str([nijk(3),nijk(2),nijk(1)], separator=' ')), &
                                number_type      = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_TYPE_FLOAT,     &
                                number_precision = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_PRECISION_8,    &
                                number_format    = XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_FORMAT_HDF)
   call xdmf%close_attribute_tag
   call hdf5%close_dspace
   call xdmf%close_grid_tag
enddo

call xdmf%close_grid_tag
call xdmf%close_grid_tag(grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION_ASYNC)
call xdmf%close_domain_tag

call hdf5%close_file
call xdmf%close_file
```

---

## Reading back XH5F fields

Reopen the HDF5 file written by the current rank. The default action is read-only. You can also pass
`filename_xdmf` to parse the descriptor on rank 0.

```fortran
integer(I8P), parameter :: cells(3) = [2_I8P, 3_I8P, 4_I8P]
integer(I8P), parameter :: vector_dims(4) = [3_I8P, cells]
real(R8P)    :: pressure(2,3,4)
integer(I4P) :: velocity(3,2,3,4)

call xh5f%open_file(filename_hdf5=rank_filename)

! The dataset uses the field name when save_block_field was called without an HDF5 name.
call xh5f%load_block_field(nd=cells, field=pressure, xdmf_field_name='pressure')
if (xh5f%error /= 0_I4P) error stop 'could not read pressure'

! Use the exact dataset name when the writer supplied hdf5_field_name.
call xh5f%load_block_field(nd=vector_dims, field=velocity, hdf5_field_name='block_01-velocity')
if (xh5f%error /= 0_I4P) error stop 'could not read velocity'

call xh5f%close_file()
```

For scalar fields, omit `nd`. For 4-D fields, the first dimension holds the components.
Read-back supports HDF5-backed fields.

## Reading back HDF5 datasets

```fortran
type(hdf5_file_object)    :: hdf5
real(R8P)                 :: time
integer(I8P), allocatable :: dims(:)

call hdf5%open_file(filename='out.h5', act=FILE_PARAMETERS%FILE_ACTION_READONLY)

! Load a scalar
call hdf5%load_dataset(dset_name='block_01-time', dset=time)

! Check existence
if (hdf5%does_dataset_exist(dset_name='block_01-pressure')) then
   ! Query dimensions before allocating
   call hdf5%get_dataset_dims(dset_name='block_01-pressure', nd=dims)
   ! ... allocate and load ...
endif

call hdf5%close_file
```

## Errors

Without more, a failure stops the program: a message on the standard error names the process and the file, and all the processes end, so none waits for
the one that failed. To go on, take the error: every procedure has an optional argument `error`, of type `motion_error`.

```fortran
use motion
type(xh5f_file_object) :: xh5f
type(motion_error)     :: error

call xh5f%open_file(filename_hdf5=rank_filename, filename_xdmf='sim.xdmf', &
                    act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, error=error)
if (error%failed()) then
   if (myrank == 0) print '(A)', trim(error%message)
   ! every process is here: no file is open, choose another directory
endif
```

| Code | When |
|---|---|
| `MOTION_OK` | nothing went wrong |
| `MOTION_ERROR_OPEN` | a file does not exist, or cannot be opened or created |
| `MOTION_ERROR_EXISTS` | the file of `newfile`, or a dataset of that name, exists |
| `MOTION_ERROR_IO` | the system refused a read or a write: a full disk |
| `MOTION_ERROR_STATE` | the file is not open; a file of all the processes is read before it is closed; or, closing such a file, this process had an error before and the file is given up |
| `MOTION_ERROR_ARGUMENT` | an argument is missing or unknown |
| `MOTION_ERROR_NOT_FOUND` | there is no dataset of that name |
| `MOTION_ERROR_KIND`, `MOTION_ERROR_SHAPE` | the array is of a kind that does not hold all the values of the dataset, as `R4P` for `R8P`, or has another number of elements; it is left as it was |
| `MOTION_ERROR_SIGNATURE`, `MOTION_ERROR_FORMAT`, `MOTION_ERROR_CHECKSUM`, `MOTION_ERROR_UNSUPPORTED` | the file is not HDF5, is damaged, or holds something that is not read |
| `MOTION_ERROR_UNSUPPORTED` | one file for all the processes is asked to a MOTIOn compiled without it |
| `MOTION_ERROR_TOO_LARGE` | the XDMF tags of all the processes exceed the 2 GB that MPI gathers |
| `MOTION_ERROR_MEMORY`, `MOTION_ERROR_RANK` | memory cannot be allocated; a rank that HDF5 does not have |

Who has the error:

- **Opening to write and closing files with an XDMF, or [one HDF5 file for all](#one-file-or-many)**, and `declare_blocks` and `declare_field`, with `error`: every process of the communicator, if any of them failed. They all
  have to call the procedure, and all with `error` or all without.
- **Everything else**: the process where it happened. Blocks and fields are of each process, and the others may be writing more or fewer.
- A full disk can show at the write or when the file is closed: check both.

## Communicators

`open_file` takes a communicator, `MPI_COMM_WORLD` if there is none. Its first process writes the XDMF file, for the processes of the communicator only,
so two groups can write two files at the same time:

```fortran
call MPI_COMM_SPLIT(MPI_COMM_WORLD, color, rank, comm, ierr)
call xh5f%open_file(filename_hdf5=rank_filename, filename_xdmf=group_filename, comm=comm, &
                    act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE)
```

The names of the HDF5 files are the caller's: use the rank in `MPI_COMM_WORLD`, or the color too, to keep them distinct.
