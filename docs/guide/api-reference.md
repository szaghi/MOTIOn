---
title: API Reference
---

# API Reference

The `motion` module re-exports all public types and parameter objects. Use a single `use` statement:

```fortran
use motion
```

---

## `file_base_object`

Abstract base type extended by all file handlers. Initializes MPI and exposes:

| Member | Type | Description |
|--------|------|-------------|
| `myrank` | `integer(I4P)` | Rank of the calling process in the communicator |
| `procs_number` | `integer(I4P)` | Number of processes of the communicator |
| `comm` | `integer(I4P)` | The communicator, `MPI_COMM_WORLD` by default |
| `error` | `integer(I4P)` | Code of the last operation, 0 if nothing went wrong |

Constants object: `FILE_PARAMETERS`

| Constant | Value | Description |
|----------|-------|-------------|
| `FILE_ACTION_OVERWRITE` | `'overwrite'` | Open file for writing, truncate if exists |
| `FILE_ACTION_READONLY` | `'readonly'` | Open file for reading |

---

## `xh5f_file_object`

High-level combined HDF5 + XDMF handler. Extends `file_base_object`.

Constants object: `XH5F_PARAMETERS`

| Constant | Value |
|----------|-------|
| `XH5F_BLOCK_CARTESIAN_UNIFORM` | `'cartesian_uniform'` |
| `XH5F_BLOCK_CARTESIAN` | `'cartesian'` |
| `XH5F_BLOCK_CURVILINEAR` | `'curvilinear'` |

### File lifecycle

```fortran
call xh5f%open_file(filename_hdf5='out.h5', filename_xdmf='out.xdmf', &
                    act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE)
call xh5f%close_file
```

With `shared=.true.` the HDF5 file to write is [one for all the processes](usage.md#one-file-or-many), which all open and close it. With `compression=level`, from
0, the default, to 9, it is [compressed](usage.md#compressed-files).
A shared file takes the options of the file system too, all off by default: `info`, an MPI info object whose hints go to
`MPI_File_open`; `align` and `threshold`, the data of `threshold` bytes or more (1 if not given) starting at a multiple of
`align` bytes; `gather`, the writes of a process that follow one another held up to that many bytes and written as one. They
are integers, as `use mpi` gives them, and for a file of one process they are `MOTION_ERROR_ARGUMENT`.

### `declare_blocks`, `declare_field`

Called by every process after `open_file`, before the first block. In a file written by all the processes they declare its datasets; in a file for
each they only fill the table.

```fortran
call xh5f%declare_blocks(block_name=names, block_type=types, nijk=nijk, &  ! of this process: [nb], [nb], [3,nb]; nb may be 0
                         emin=emin, dxyz=dxyz, level=level, ghosts=ghosts)  ! optional: [3,nb], [3,nb], [nb], [2,3,nb]
call xh5f%declare_field(field_name='pressure', field_kind='R8P')                         ! nijk
call xh5f%declare_field(field_name='velocity', field_kind='R8P', components=3_I8P)       ! 3, nijk
call xh5f%declare_field(field_name='phi', field_kind='R4P', field_center=XDMF_PARAMETERS%XDMF_ATTR_CENTER_NODE) ! nijk + 1
```

`field_kind` is `R8P`, `R4P`, `I8P`, `I4P`, `I2P` or `I1P`. `xh5f%blocks`, of type `xh5f_blocks_object`, has then a row for each block of every process,
the same on all:

| Member | Content |
|--------|---------|
| `n` | number of blocks |
| `name(n)`, `owner(n)` | name (a `string`), and rank of the process that has it |
| `kind(n)` | `XH5F_KIND_UNIFORM`, `XH5F_KIND_RECTILINEAR` or `XH5F_KIND_CURVILINEAR` |
| `level(n)` | AMR level, -1 if not given |
| `cells(3,n)` | `nijk` |
| `ghosts(2,3,n)` | ghost layers at the low and high side of x, y, z, -1 if not given |
| `origin(3,n)`, `spacing(3,n)` | `emin` and `dxyz`, NaN if not given |

### Grid / block lifecycle

```fortran
call xh5f%open_grid(grid_name='blocks', grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION_ASYNC)
call xh5f%open_grid(grid_name='mpi_00', grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION)

! Cartesian uniform block
call xh5f%open_block(block_type=XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM, &
                     block_name='block_01', nijk=nijk, emin=emin, dxyz=dxyz, time=t)

! Cartesian block (variable spacing)
call xh5f%open_block(block_type=XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN, &
                     block_name='block_01', nijk=nijk, x=x, y=y, z=z, time=t)

! Curvilinear block
call xh5f%open_block(block_type=XH5F_PARAMETERS%XH5F_BLOCK_CURVILINEAR, &
                     block_name='block_01', nijk=nijk, nodes=nodes, time=t)

call xh5f%close_block
call xh5f%close_grid
call xh5f%close_grid(grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION_ASYNC)
```

`open_block` also takes `ghosts(2,3)`, the ghost layers among the cells at the low and high side of x, y, z, and `level`, for the header below.

### `set_metadata`

Gives the HDF5 file a [header](usage.md#files-that-say-what-they-hold), written by `close_file`. Every argument is optional.

| Argument | Content |
|---|---|
| `null_axes(3)` | logical: nothing varies along x, y, z |
| `time_iteration` | the iteration, `I8P` |
| `time_unit`, `length_unit` | units of the time and of the geometry |
| `constant_name(:)`, `constant_value(:)` | constants of the run, such as `gamma`: names and `R8P` values, together |
| `field_name(:)`, `field_unit(:)` | fields that have a unit, and their units, together |
| `error` | `MOTION_ERROR_STATE` if no file is open to be written, `MOTION_ERROR_ARGUMENT` if two lists are not together or not as long |

### `save_block_field`

Overloaded for scalar 0D (`field` is a scalar), 3-D arrays, and 4-D arrays (vector/tensor). Each variant accepts all PENF kinds.

```fortran
! Grid-centered scalar (0D), stored inline in XML
call xh5f%save_block_field(xdmf_field_name='Time', field=t, &
                           field_center=XDMF_PARAMETERS%XDMF_ATTR_CENTER_GRID, &
                           field_format=XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_FORMAT_XML)

! Cell-centered scalar 3D, stored in HDF5
call xh5f%save_block_field(xdmf_field_name='pressure', nd=nijk, &
                           field=pressure(1:ni,1:nj,1:nk), &
                           field_center=XDMF_PARAMETERS%XDMF_ATTR_CENTER_CELL, &
                           field_format=XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_FORMAT_HDF, &
                           hdf5_field_name='block_01-pressure')

! Cell-centered vector 3D
call xh5f%save_block_field(xdmf_field_name='velocity', nd=[3_I8P,ni,nj,nk], &
                           field=vel(1:3,1:ni,1:nj,1:nk), &
                           field_center=XDMF_PARAMETERS%XDMF_ATTR_CENTER_CELL, &
                           field_format=XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_FORMAT_HDF, &
                           hdf5_field_name='block_01-velocity')
```

### `load_block_field`

Loads an HDF5-backed scalar, 3-D field, or 4-D field into caller-provided storage. Pass
`hdf5_field_name` when the writer supplied a custom dataset name, or pass `xdmf_field_name` to
use the field name as the dataset name. An explicit HDF5 name takes precedence.

`field_format` defaults to `XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_FORMAT_HDF`. An unsupported format, a missing
name or a failed read is an [error](usage.md#errors): take it with `error=`, or the program stops. See [Reading back XH5F fields](usage.md#reading-back-xh5f-fields) for an example.

---

## `motion_error`

The outcome of an operation: `code`, one of the `MOTION_ERROR_*` constants or `MOTION_OK`; `message`; `failed()`. Every procedure of the
file objects takes one as its optional argument `error`; the communicator is the argument `comm` of `open_file`. See
[Errors](usage.md#errors) and [Communicators](usage.md#communicators).

---

## `hdf5_file_object`

Low-level HDF5 handler. Extends `file_base_object`.

Constants object: `HDF5_PARAMETERS`

| Constant | Value |
|----------|-------|
| `HDF5_DATASPACE_TYPE_SIMPLE` | `'simple'` |

### File and dataspace

```fortran
call hdf5%open_file(filename='out.h5', act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE) ! also comm, shared, compression, info, align, ...
call hdf5%open_dspace(dataspace_type=HDF5_PARAMETERS%HDF5_DATASPACE_TYPE_SIMPLE, nd=nijk)
! ... save/load datasets ...
call hdf5%close_dspace
call hdf5%close_file
```

### Dataset I/O

```fortran
! Save (overloaded: ranks 0-7, kinds R8P R4P I8P I4P I2P I1P)
call hdf5%save_dataset(dset_name='pressure', nd=nijk, dset=pressure(1:ni,1:nj,1:nk))

! Load
call hdf5%load_dataset(dset_name='pressure', nd=nijk, dset=pressure)

! Scalar (0D)
call hdf5%save_dataset(dset_name='time', dset=t)

! In a file written by all the processes (open_file with shared=.true.): every process declares every dataset, then the owner saves it
call hdf5%declare_dataset(dset_name='block_7', dset_kind='R8P', nd=nijk, owner=3_I4P)
call hdf5%load_dataset(dset_name='time', dset=t)
```

`save_once(dset_name, nd, dset)` saves a dataset that the file has once, not one for each block, also text, also without dimensions (`nd` of size 0): `dset` has
one dimension, and `nd` those of the dataset, 7 at most and 1 for text: if they do not hold as many elements, the error is `MOTION_ERROR_SHAPE`. In a file written by all the processes they all call it, with the same values, and the first one writes them.
`is_writing()` is true while a file is open to be written. Such a file is read too: `load_dataset`, `does_dataset_exist` and `get_dataset_dims` find
what has been saved in it so far. A file that all the processes write is read once it is closed: before, they return `MOTION_ERROR_STATE`.

### Introspection

```fortran
logical :: exists
integer(I8P), allocatable :: dims(:)

exists = hdf5%does_dataset_exist(dset_name='pressure')
call hdf5%get_dataset_dims(dset_name='pressure', nd=dims)
```

---

## `xdmf_file_object`

Low-level XDMF XML generator. Extends `file_base_object`.

Constants object: `XDMF_PARAMETERS` — contains all XDMF string constants (grid types, topology types, attribute centers, attribute types, geometry types, dataitem formats/types/precisions, time types).

### File lifecycle

```fortran
call xdmf%open_file(filename='out.xdmf', act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE)
call xdmf%open_domain_tag
! ... write tags ...
call xdmf%close_domain_tag
call xdmf%close_file
```

### Grid / attribute tags

```fortran
call xdmf%open_grid_tag(grid_name='blocks', grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION_ASYNC)
call xdmf%open_grid_tag(grid_name='block_01')
call xdmf%write_topology_tag(topology_type=XDMF_PARAMETERS%XDMF_TOPOLOGY_TYPE_3DCORECTMESH, &
                              topology_dimensions='16 16 16')
call xdmf%open_geometry_tag(geometry_type=XDMF_PARAMETERS%XDMF_GEOMETRY_TYPE_ODXYZ)
call xdmf%write_dataitem_tag(content='0.0 0.0 0.0', item_dimensions='3', &
                              number_type=XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_TYPE_FLOAT, &
                              number_precision=XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_PRECISION_8, &
                              number_format=XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_FORMAT_XML)
call xdmf%close_geometry_tag
call xdmf%write_time_tag(time_value='0.56')
call xdmf%open_attribute_tag(attribute_name='pressure', &
                              attribute_center=XDMF_PARAMETERS%XDMF_ATTR_CENTER_CELL, &
                              attribute_type=XDMF_PARAMETERS%XDMF_ATTR_TYPE_SCALAR)
call xdmf%write_dataitem_tag(content='out.h5:/block_01-pressure', &
                              item_dimensions='16 16 16', &
                              number_type=XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_TYPE_FLOAT, &
                              number_precision=XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_PRECISION_8, &
                              number_format=XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_FORMAT_HDF)
call xdmf%close_attribute_tag
call xdmf%close_grid_tag
call xdmf%close_grid_tag(grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION_ASYNC)
```

### Reading an XDMF file

```fortran
call xdmf%open_file(filename='out.xdmf', act=FILE_PARAMETERS%FILE_ACTION_READONLY)
call xdmf%parse_file
call xdmf%close_file
```
