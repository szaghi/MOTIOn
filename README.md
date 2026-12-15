<div align="center">

<picture>
  <source media="(prefers-color-scheme: dark)"  srcset="docs/public/logo-dark.svg">
  <source media="(prefers-color-scheme: light)" srcset="docs/public/logo.svg">
  <img src="docs/public/logo.svg" alt="MOTIOn, three commas turning round one centre" width="320">
</picture>

#### *Parallel HDF5/XDMF I/O for MPI Fortran codes*

### **M**odular HPC **O**ptimized **T**oolkit for **IO** in Fortra**n**

> A pure Fortran 2003+ library for the output of block-structured grids and fields in MPI codes: each rank writes its
> blocks to its own HDF5 file, rank 0 writes the one XDMF file that describes them all, and your code holds no rank test.

[![Version](https://img.shields.io/github/v/release/szaghi/MOTIOn?label=version)](https://github.com/szaghi/MOTIOn/releases)
[![CI](https://github.com/szaghi/MOTIOn/actions/workflows/ci.yml/badge.svg)](https://github.com/szaghi/MOTIOn/actions/workflows/ci.yml)
[![Fortran](https://img.shields.io/badge/Fortran-modern-734f96?logo=fortran&logoColor=white)](https://fortran-lang.org/)
[![License: GPL v3](https://img.shields.io/badge/license-GPL%20v3-blue)](LICENSE.gpl3.md)
[![License: BSD-2](https://img.shields.io/badge/license-BSD--2--Clause-blue)](LICENSE.bsd-2.md)
[![License: BSD-3](https://img.shields.io/badge/license-BSD--3--Clause-blue)](LICENSE.bsd-3.md)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue)](LICENSE.mit.md)

<div>
<table>
<tr>
<td><b>💾 High-level XH5F API</b><br><sub><code>xh5f_file_object</code> writes the HDF5 data and the XDMF description in the same calls: open a file, a grid, a block, save its fields, close. <a href="https://szaghi.github.io/MOTIOn/guide/usage">Usage</a></sub></td>
<td><b>📂 One file per rank</b><br><sub>Each MPI rank writes the blocks it owns to its own HDF5 file, without waiting for the others; MOTIOn starts MPI if your code has not. <a href="https://szaghi.github.io/MOTIOn/guide/features">Features</a></sub></td>
</tr>
<tr>
<td><b>🧭 XDMF gathered by the master</b><br><sub>Every rank builds the XDMF tags of its blocks; closing the asynchronous collection gathers them on rank 0 with one <code>MPI_GATHERV</code>, and rank 0 writes the single XDMF file. <a href="https://szaghi.github.io/MOTIOn/guide/usage">Usage</a></sub></td>
<td><b>🧱 Three grid topologies</b><br><sub>Cartesian uniform (origin and spacing), Cartesian (node coordinates per axis) and curvilinear (the coordinates of every node): XDMF's 3DCoRectMesh, 3DRectMesh and 3DSMesh. <a href="https://szaghi.github.io/MOTIOn/guide/features">Features</a></sub></td>
</tr>
<tr>
<td><b>🔢 All Fortran kinds</b><br><sub><code>save_block_field</code> is one generic name for R8P, R4P, I8P, I4P, I2P and I1P, and for 0-D values, 3-D fields and 4-D vectors, tensors and matrices. <a href="https://szaghi.github.io/MOTIOn/guide/features">Features</a></sub></td>
<td><b>⚙️ Low-level HDF5 and XDMF APIs</b><br><sub><code>hdf5_file_object</code> (dataspaces, datasets of rank 0 to 7, their dimensions) and <code>xdmf_file_object</code> (grids, geometries, topologies, attributes), for when XH5F is not enough. <a href="https://szaghi.github.io/MOTIOn/guide/api-reference">API reference</a></sub></td>
</tr>
<tr>
<td><b>🏗️ OOP / TDD designed</b><br><sub>Three layers: <code>file_base_object</code>, the format objects <code>hdf5_file_object</code> and <code>xdmf_file_object</code>, and <code>xh5f_file_object</code> over both; the test writes the same domain through the format objects and through XH5F, and reads a file back. <a href="https://szaghi.github.io/MOTIOn/guide/api-reference">API reference</a></sub></td>
<td><b>🔓 Free &amp; Open Source</b><br><sub>GPL v3, BSD 2-Clause, BSD 3-Clause or MIT, your choice; built with FoBiS or fpm against the toolchain's parallel HDF5 with Fortran support. <a href="https://szaghi.github.io/MOTIOn/guide/installation">Installation</a></sub></td>
</tr>
</table>
</div>

<table>
<tr>
<td width="33%"><a href="https://szaghi.github.io/MOTIOn/guide/usage"><picture><source media="(prefers-color-scheme: dark)" srcset="docs/public/gallery/run-dark.svg"><img src="docs/public/gallery/run.svg" alt="The test run on two ranks passes and leaves, for its curvilinear domain, one HDF5 file per rank and one XDMF file"></picture></a><br><sub><b>Two ranks, three files</b>: one HDF5 file per rank, one XDMF file</sub></td>
<td width="33%"><a href="https://szaghi.github.io/MOTIOn/guide/features"><picture><source media="(prefers-color-scheme: dark)" srcset="docs/public/gallery/datasets-dark.svg"><img src="docs/public/gallery/datasets.svg" alt="h5ls and h5dump on the HDF5 file of rank 0: 132 datasets, the velocity of block 1 in six kinds, the time 0.56"></picture></a><br><sub><b>The HDF5 file of rank 0</b>: one field in six kinds, as h5ls lists it</sub></td>
<td width="33%"><a href="https://szaghi.github.io/MOTIOn/guide/usage"><picture><source media="(prefers-color-scheme: dark)" srcset="docs/public/gallery/xdmf-dark.svg"><img src="docs/public/gallery/xdmf.svg" alt="The grids of the XDMF file: the collections of rank 0 and rank 1 with their blocks, 132 data items in the HDF5 file of rank 1"></picture></a><br><sub><b>The XDMF file of the master</b>: the blocks of both ranks</sub></td>
</tr>
</table>

**[Full documentation](https://szaghi.github.io/MOTIOn/)**: [start](https://szaghi.github.io/MOTIOn/guide/) · [usage](https://szaghi.github.io/MOTIOn/guide/usage) · [features](https://szaghi.github.io/MOTIOn/guide/features) · [installation](https://szaghi.github.io/MOTIOn/guide/installation) · [API reference](https://szaghi.github.io/MOTIOn/guide/api-reference) · [API](https://szaghi.github.io/MOTIOn/api/)

</div>

---

## Quick start

```bash
git clone https://github.com/szaghi/MOTIOn && cd MOTIOn
fobis fetch                                                   # PENF, StringiFor, FoXy, BeFoR64, FACE
fobis rule --ex configure-hdf5                                 # HDF5 of the active compiler and MPI
fobis build --mode static-gnu                                  # static/libmotion.a
fobis build --mode tests-gnu && bash scripts/run_tests.sh     # the test programs
```

or install the latest release into `~/.local` with one line (a menu asks for the build system, fobis or fpm; the
[installation page](https://szaghi.github.io/MOTIOn/guide/installation) has the options and the pkg-config link line):

```bash
curl -fsSL https://github.com/szaghi/MOTIOn/releases/latest/download/install.sh | bash
```

as a FoBiS dependency, in the `fobos` of your project (then `fobis fetch && fobis build`; MPI and a parallel HDF5 with
the Fortran API are yours):

```ini
[dependencies]
deps_dir   = src/third_party
PENF       = https://github.com/szaghi/PENF :: branch=master         # MOTIOn's own dependencies: fobis fetch is not transitive
StringiFor = https://github.com/szaghi/StringiFor :: branch=master
FoXy       = https://github.com/szaghi/FoXy :: branch=master
BeFoR64    = https://github.com/szaghi/BeFoR64 :: branch=master
FACE       = https://github.com/szaghi/FACE :: branch=master
MOTIOn     = https://github.com/szaghi/MOTIOn :: branch=main
```

or as an fpm dependency, in your `fpm.toml` (MOTIOn asks fpm for the `mpi` and `hdf5` metapackages: a parallel HDF5
that pkg-config finds as `hdf5_fortran`):

```toml
[dependencies]
MOTIOn = { git = "https://github.com/szaghi/MOTIOn", branch = "main" }
```

Cartesian uniform blocks with a cell-centred pressure, each rank writing the blocks it owns (as the test
[`motion_write_xdmf_file_test`](src/tests/motion_write_xdmf_file_test.F90) does):

```fortran
use motion
use penf, only : strz
type(xh5f_file_object) :: xh5f

call xh5f%open_file(filename_hdf5='out-mpi_'//trim(strz(myrank,2))//'.h5',       & ! one HDF5 file per rank
                    filename_xdmf='out-mpi_procs_'//trim(strz(nprocs,2))//'.xdmf', & ! one XDMF file, the master's
                    act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE)
call xh5f%open_grid(grid_name='blocks', grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION_ASYNC)
call xh5f%open_grid(grid_name='mpi_'//trim(strz(myrank,2)), grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION)
do b=1, nb_proc
   gb = mynb(1)-1+b ! global block numeration
   call xh5f%open_block(block_type = XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM, &
                        block_name = 'block_'//trim(strz(gb,2)),                   &
                        nijk=nijk, emin=emin(:,b), dxyz=dxyz, time=time)
   call xh5f%save_block_field(xdmf_field_name = 'pressure',                                &
                              nd              = nijk,                                      &
                              field           = pressure(1:nijk(1),1:nijk(2),1:nijk(3),b), &
                              field_center    = XDMF_PARAMETERS%XDMF_ATTR_CENTER_CELL,     &
                              hdf5_field_name = 'block_'//trim(strz(gb,2))//'-pressure')
   call xh5f%close_block
enddo
call xh5f%close_grid
call xh5f%close_grid(grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION_ASYNC) ! the master gathers the ranks' grids
call xh5f%close_file
```

The [usage guide](https://szaghi.github.io/MOTIOn/guide/usage) goes through the vector, tensor and matrix fields, the
other kinds and topologies, the low-level objects and the reading back; the
[API reference](https://szaghi.github.io/MOTIOn/guide/api-reference) lists every method, and the
[generated API](https://szaghi.github.io/MOTIOn/api/) every module and procedure.

## Authors

**[Stefano Zaghi](https://github.com/szaghi)**
> *Chief Yak Shaver & Serial Library Resurrector* — lets every rank write its own HDF5 file, then has rank 0 file everyone's paperwork in one XDMF

## License

MOTIOn is available under your choice of license:

| License | SPDX | File |
|---|---|---|
| GNU General Public License v3 | `GPL-3.0-or-later` | [LICENSE.gpl3.md](LICENSE.gpl3.md) |
| BSD 2-Clause | `BSD-2-Clause` | [LICENSE.bsd-2.md](LICENSE.bsd-2.md) |
| BSD 3-Clause | `BSD-3-Clause` | [LICENSE.bsd-3.md](LICENSE.bsd-3.md) |
| MIT | `MIT` | [LICENSE.mit.md](LICENSE.mit.md) |

© [Stefano Zaghi](https://github.com/szaghi)
