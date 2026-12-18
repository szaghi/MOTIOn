---
title: XH5F v1 layout
---

# XH5F files, version 1

What an HDF5 file written by `xh5f_file_object` holds, so that a program can read it without MOTIOn, without the XDMF file and without the input of the
run. An XH5F file is an HDF5 file with two things in it:

- the **data**: the geometry and the fields of each block, datasets in the root group, as MOTIOn has always written them;
- the **header**: the group `/xh5f`, which says what the data are. It is there if the program calls
  [`set_metadata`](usage.md#files-that-say-what-they-hold); without that call a file has the data alone, as before.

## Conventions

- **Arrays are described as HDF5 tools show them**: the slowest dimension first, as in h5dump, h5py and C. In Fortran the dimensions are the other way
  round: a table of `(n, 3)` here is an array `(3, n)` there.
- **Axes are in the order x, y, z in the header.** In the data they are not, see [Axis order](#axis-order).
- **Types**: `int32`, `int64` and `float64`, little-endian; `text` is of fixed length, padded with blanks, as long as the longest of its dataset. Strip the
  blanks at the end.
- **Not given** is written, never guessed: `-1` for an integer, NaN for a real, a blank for a text. A reader that needs such a value must ask for it,
  not take 0.
- **Every object below is always there.** A table with nothing in it has no rows.

## The header

`nb` is the number of blocks in the file, `nf` that of the fields, `na` that of the aliases, `nc` that of the constants.

| Object | Type, shape | Content |
|---|---|---|
| `/xh5f/version` | `int32` | 1 |
| `/xh5f/time` | `float64` | the time given to the blocks; NaN if none has one, or they are not the same |
| `/xh5f/time_iteration` | `int64` | the iteration; -1 if not given |
| `/xh5f/time_unit` | `text` | unit of the time; blank if not given |
| `/xh5f/length_unit` | `text` | unit of the geometry: origins, spacings, nodes; blank if not given |
| `/xh5f/rank` | `int32` | the MPI process that wrote the file, from 0; -1 for [one file written by all](usage.md#one-file-or-many) |
| `/xh5f/ranks` | `int32` | the processes that wrote together |
| `/xh5f/null_axes` | `int32` `(3)` | for x, y, z: 1 if nothing varies along the axis, 0 if it does; -1 if not given |
| `/xh5f/dataset_rule` | `text` | `<block>-<field>`: the name of the dataset of a field |
| `/xh5f/blocks/name` | `text` `(nb)` | names of the blocks |
| `/xh5f/blocks/kind` | `int32` `(nb)` | 1 uniform, 2 rectilinear, 3 curvilinear |
| `/xh5f/blocks/level` | `int32` `(nb)` | level of refinement, larger is finer; -1 if not given |
| `/xh5f/blocks/cells` | `int64` `(nb, 3)` | cells stored along x, y, z, ghost layers included |
| `/xh5f/blocks/ghosts` | `int32` `(nb, 3, 2)` | for x, y, z: ghost layers stored at the low and at the high side; -1 if not given |
| `/xh5f/blocks/origin` | `float64` `(nb, 3)` | uniform blocks: x, y, z of the low corner of the first *stored* cell; NaN for the others |
| `/xh5f/blocks/spacing` | `float64` `(nb, 3)` | uniform blocks: size of a cell along x, y, z; NaN for the others |
| `/xh5f/fields/name` | `text` `(nf)` | names of the fields |
| `/xh5f/fields/center` | `text` `(nf)` | `Cell`, `Node` or `Grid` (a value for the block, or one for each component) |
| `/xh5f/fields/components` | `int32` `(nf)` | components; 0 if the dataset has no axis for them |
| `/xh5f/fields/unit` | `text` `(nf)` | unit; blank if not given |
| `/xh5f/fields/alias/block`, `field`, `dataset` | `text` `(na)` each | a field of a block whose dataset does not follow the rule: the name of the block, of the field, of the dataset |
| `/xh5f/constants/name` | `text` `(nc)` | names of the constants of the run, such as `gamma` |
| `/xh5f/constants/value` | `float64` `(nc)` | their values |

- **The blocks are those of the file.** With a file for each process, a set is complete with `ranks` files of the same `time_iteration`; with
  `rank` -1 the one file has them all. A process without blocks writes a file with `nb` 0.
- **A block is in the table if its geometry was saved.** In a file written by all the processes, one declared and never opened is not: its datasets are there,
  with zeros.
- **The fields are those of the file, once each.** A block may lack some of them: look for the dataset. A field that a program saves with different centers
  or components has a row for each.
- **The name of a field is used once in a block**: an alias is found by block and field.
- **A field saved from a single number** has the center `Grid`, whatever the program says. One with another center of XDMF (`Edge`, `Face`, `Other`) has that
  name here, and this page does not say its shape.
- **What is not here**: what went in the XDMF file only (`XDMF_DATAITEM_NUMBER_FORMAT_XML`), and what was saved outside a block, or in a block whose
  geometry could not be saved.

## The data

### Geometry

The datasets of a block are named after it: `<block>` below is its name, `ni`, `nj`, `nk` its `cells`.

| Kind | Dataset | Type, shape | Content |
|---|---|---|---|
| 1 uniform | `<block>-origin` | `float64` `(3)` | the corner of the first stored cell, **z, y, x** |
| | `<block>-dxdydz` | `float64` `(3)` | the size of a cell, **z, y, x** |
| 2 rectilinear | `<block>-x`, `<block>-y`, `<block>-z` | `float64` `(ni+1)`, `(nj+1)`, `(nk+1)` | the nodes along each axis |
| 3 curvilinear | `<block>-nodes` | `float64` `(nk+1, nj+1, ni+1, 3)` | x, y, z of every node |

For a uniform block the first two say the same as `origin` and `spacing` in the header, in the order that XDMF wants.

### Fields

The dataset of a field is `<block>-<field>`, unless an alias gives another name. Its type is that of the program's array: `float64`, `float32`, `int64`,
`int32`, `int16` or `int8`.

| Center | No components (0) | With components (`c`) |
|---|---|---|
| `Cell` | `(nk, nj, ni)` | `(nk, nj, ni, c)` |
| `Node` | `(nk+1, nj+1, ni+1)` | `(nk+1, nj+1, ni+1, c)` |
| `Grid` | `(1)`, or `(1, 1, 1)` | `(1, 1, 1, c)` |

**Do not split the name of a dataset to find its block and its field**: both may have a `-` in them, as in `block_000000001-proc000000-q-01`. Join the names
of the header instead.

### Axis order

Version 1 fixes it, so there is no object for it: **in a dataset x is the fastest axis and z the slowest**, the components faster than x. With h5py
`a[k, j, i]` is the cell `i` along x, `j` along y, `k` along z. The header tells whether a file keeps to it: the shape of a `Cell` field is its row of
`cells` reversed.

### Ghost layers and null axes

- **The interior** of a block, along an axis, goes from its low `ghosts` to `cells` less its high `ghosts`. Its low corner is `origin + ghosts * spacing`.
- **The centre of the stored cell** `i`, from 0, of a uniform block is at `origin + (i + 0.5) * spacing`.
- **Along a null axis** the layers are stored as along the others, ghosts included: take the middle of the interior, and no derivative.

## A reader

All the blocks of a file, with h5py:

```python
import h5py
import numpy as np


def text(x):
    """Texts of the header, without the blanks."""
    return [t.decode().rstrip() for t in np.atleast_1d(x)]


def read_xh5f(filename):
    """The header's scalars, and the blocks: their geometry and fields without the ghost cells, arrays [x, y, z]."""
    with h5py.File(filename, "r") as h5:
        if "xh5f" not in h5:
            raise ValueError(f"{filename}: no XH5F header")
        head = h5["xh5f"]
        if head["version"][()] != 1:
            raise ValueError(f"{filename}: XH5F version {head['version'][()]}, not 1")
        run = {k: head[k][()] for k in ("time", "time_iteration", "rank", "ranks", "null_axes")}
        run["time_unit"], run["length_unit"] = text(head["time_unit"][()]) + text(head["length_unit"][()])
        run["constants"] = dict(zip(text(head["constants/name"][()]), head["constants/value"][()]))
        table = {k: head["blocks"][k][()] for k in ("kind", "level", "cells", "ghosts", "origin", "spacing")}
        alias = {(b, f): d for b, f, d in zip(*(text(head["fields/alias"][k][()]) for k in ("block", "field", "dataset")))}
        fields = list(zip(text(head["fields/name"][()]), text(head["fields/center"][()]), head["fields/components"][()]))
        blocks = []
        for b, name in enumerate(text(head["blocks/name"][()])):
            ghosts = table["ghosts"][b]
            if (ghosts < 0).any():
                raise ValueError(f"{filename}: the ghost layers of {name} are not given")
            inner = tuple(slice(lo, n - hi) for (lo, hi), n in zip(ghosts, table["cells"][b]))
            block = {"name": name, "level": table["level"][b], "fields": {}}
            if table["kind"][b] == 1:
                block["corner"] = table["origin"][b] + ghosts[:, 0] * table["spacing"][b]
                block["spacing"] = table["spacing"][b]
            for field, center, _ in fields:
                dataset = alias.get((name, field), f"{name}-{field}")
                if center == "Cell" and dataset in h5:
                    a = h5[dataset][()]
                    block["fields"][field] = np.moveaxis(a, (0, 1, 2), (2, 1, 0))[inner]  # x first
            blocks.append(block)
    return run, blocks
```

The geometry takes the same few reads whatever the number of blocks.

## Checking a file

`scripts/check_xh5f.py`, in MOTIOn's repository, checks files against this page: every object, its type, its shape, its values, and that they agree with
the data. It needs h5py.

```bash
python3 scripts/check_xh5f.py sim-*.h5
```

The test `motion_xh5f_header_mpi_test` writes small files of every sort: the three kinds of block, with all the metadata and with none, a process without
blocks, one file for all the processes. They serve to test other readers too.

## Versions

- A file **without `/xh5f`** was written before this version, or by a program that does not call `set_metadata`: it has the data of this page, and nothing to
  say how many ghost layers they have.
- **`version` changes when a reader of the version before would go wrong.** New objects may come under `/xh5f` without a new version: ignore those you do not
  know.
- A reader of older files that goes through the names of the root group now finds `xh5f` among them, a group and not a dataset: skip it, or look for the names
  ending in `-origin`.

## Compatibility

The header changes nothing for a reader of the data. Measured on the files of ADAM, `wedge-oblique` at level 2 on 4 processes, written before and after
the header (szaghi/adam@91d84126, 2026-12-17):

| Reader | Result |
|---|---|
| `iris/scripts/shadowgraph.py --kind schlieren` and `--kind shadowgraph`, `--npy` | the same arrays, `numpy.array_equal`, at both steps saved |
| ParaView 6.1.1, the default XDMF reader | the same arrays of all the fields; every field shown |
| the XDMF files | the same bytes |
| the other datasets, the histories, the restart files | the same bytes |

The header made each HDF5 file 7.9 kB larger, 0.83 % of a file of 4 blocks. Each block adds 130 bytes of data to it, so a process with 64 blocks at
level 4, a file of 15 MB, grows by about 0.1 % (computed, not measured).

ParaView's Xdmf3 reader does not open these files, with the header or without.

## From the files of before

Where a reader finds today what is not in the data, after the scripts of ADAM's
[IRIS](https://github.com/szaghi/adam/tree/develop/iris/scripts), and where version 1 has it:

| Fact | Today | Version 1 |
|---|---|---|
| the blocks of a file | names of datasets ending in `-origin` | `blocks/name` |
| their kind | nowhere: uniform, for a reader of `-origin` | `blocks/kind` |
| origin, spacing | `<block>-origin`, `<block>-dxdydz`, reversed | `blocks/origin`, `blocks/spacing` |
| cells stored | shape of a field, reversed | `blocks/cells` |
| ghost layers | `ngc` in the INI file, the same for all and 0 for a restart | `blocks/ghosts` |
| null axes | `null_x`, `null_y`, `null_z` in the INI file | `null_axes` |
| level of refinement | from the spacings | `blocks/level` |
| axis order of the arrays | in the script, `transpose(2, 1, 0)` | `version`: [fixed](#axis-order) |
| the fields | a list in the script | `fields/name`, `fields/components` |
| dataset of a field | `<block>-<field>`, in the script | `dataset_rule`, `fields/alias` |
| time | `<Time Value=` in the XDMF file | `time` |
| units of time and length | nowhere | `time_unit`, `length_unit` |
| iteration | nine digits in the name of the file | `time_iteration` |
| the files of an iteration | `-proc` and six digits in their names | `rank`, `ranks` |
| gamma | in the script, 1.4 | `constants/name`, `constants/value` |
| box of the domain | `emin_*`, `emax_*` in the INI file | the least and the greatest corner of the interiors of all the blocks |
| restart or output | `restart` in the name of the file | not there: the name of the file |
| inflow, final time | `[bc_x_min]`, `time_max` in the INI file | not there: inputs of the run, unless the program writes them as constants |
