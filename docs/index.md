---
layout: home

hero:
  name: MOTIOn
  text: Parallel HDF5/XDMF I/O for MPI Fortran codes
  tagline: "Modular HPC Optimized Toolkit for IO in Fortran: A pure Fortran 2003+ library for the output of block-structured grids and fields in MPI codes: each rank writes its blocks to its own HDF5 file, rank 0 writes the one XDMF file that describes them all, and your code holds no rank test."
  image:
    light: /logo.svg
    dark: /logo-dark.svg
    alt: MOTIOn (Modular HPC Optimized Toolkit for IO in Fortran), three commas turning round one centre
  actions:
    - theme: brand
      text: Quick start
      link: /guide/usage
    - theme: alt
      text: Reference
      link: /guide/api-reference
    - theme: alt
      text: API
      link: /api/
    - theme: alt
      text: View on GitHub
      link: https://github.com/szaghi/MOTIOn

features:
  - icon:
      light: /icons/xh5f.svg
      dark: /icons/xh5f-dark.svg
      width: 44
      height: 44
    title: High-level XH5F API
    details: "xh5f_file_object writes the HDF5 data and the XDMF description in the same calls: open a file, a grid, a block, save its fields, close."
    link: /guide/usage
    linkText: Usage
  - icon:
      light: /icons/parallel.svg
      dark: /icons/parallel-dark.svg
      width: 44
      height: 44
    title: One file per rank
    details: Each MPI rank writes the blocks it owns to its own HDF5 file, without waiting for the others; MOTIOn starts MPI if your code has not.
    link: /guide/features
    linkText: Features
  - icon:
      light: /icons/gather.svg
      dark: /icons/gather-dark.svg
      width: 44
      height: 44
    title: XDMF gathered by the master
    details: Every rank builds the XDMF tags of its blocks; closing the asynchronous collection gathers them on rank 0 with one MPI_GATHERV, and rank 0 writes the single XDMF file.
    link: /guide/usage
    linkText: Usage
  - icon:
      light: /icons/grids.svg
      dark: /icons/grids-dark.svg
      width: 44
      height: 44
    title: Three grid topologies
    details: "Cartesian uniform (origin and spacing), Cartesian (node coordinates per axis) and curvilinear (the coordinates of every node): XDMF's 3DCoRectMesh, 3DRectMesh and 3DSMesh."
    link: /guide/features
    linkText: Features
  - icon:
      light: /icons/kinds.svg
      dark: /icons/kinds-dark.svg
      width: 44
      height: 44
    title: All Fortran kinds
    details: save_block_field is one generic name for R8P, R4P, I8P, I4P, I2P and I1P, and for 0-D values, 3-D fields and 4-D vectors, tensors and matrices.
    link: /guide/features
    linkText: Features
  - icon:
      light: /icons/lowlevel.svg
      dark: /icons/lowlevel-dark.svg
      width: 44
      height: 44
    title: Low-level HDF5 and XDMF APIs
    details: hdf5_file_object (dataspaces, datasets of rank 0 to 7, their dimensions) and xdmf_file_object (grids, geometries, topologies, attributes), for when XH5F is not enough.
    link: /guide/api-reference
    linkText: API reference
  - icon:
      light: /icons/layers.svg
      dark: /icons/layers-dark.svg
      width: 44
      height: 44
    title: OOP / TDD designed
    details: "Three layers: file_base_object, the format objects hdf5_file_object and xdmf_file_object, and xh5f_file_object over both; the test writes the same domain through the format objects and through XH5F, and reads a file back."
    link: /guide/api-reference
    linkText: API reference
  - icon:
      light: /icons/foss.svg
      dark: /icons/foss-dark.svg
      width: 44
      height: 44
    title: Free & Open Source
    details: GPL v3, BSD 2-Clause, BSD 3-Clause or MIT, your choice; built with FoBiS or fpm, against a parallel HDF5 1.14.6 that the repository carries for gfortran and nvfortran.
    link: /guide/installation
    linkText: Installation
---

<script setup>
import { VPTeamMembers } from 'vitepress/theme-without-fonts'

const authors = [
  {
    avatar: 'https://github.com/szaghi.png',
    name: 'Stefano Zaghi',
    title: 'Chief Yak Shaver & Serial Library Resurrector',
    desc: "Lets every rank write its own HDF5 file, then has rank 0 file everyone's paperwork in one XDMF.",
    links: [{ icon: 'github', link: 'https://github.com/szaghi' }],
  },
]
</script>

## Quick start

::: code-group

```bash [FoBiS]
git clone https://github.com/szaghi/MOTIOn && cd MOTIOn
fobis fetch                                                   # PENF, StringiFor, FoXy, BeFoR64, FACE
fobis build --mode static-gnu                                 # static/libmotion.a, against the HDF5 in lib/hdf5/
fobis build --mode tests-gnu && bash scripts/run_tests.sh     # the test programs
```

```bash [installer]
# the latest release, into ~/.local: a menu asks for the build system, fobis or fpm
curl -fsSL https://github.com/szaghi/MOTIOn/releases/latest/download/install.sh | bash
```

```ini [fobos]
# MPI and a parallel HDF5 with the Fortran API are yours; fobis fetch is not transitive
[dependencies]
deps_dir   = src/third_party
PENF       = https://github.com/szaghi/PENF :: branch=master
StringiFor = https://github.com/szaghi/StringiFor :: branch=master
FoXy       = https://github.com/szaghi/FoXy :: branch=master
BeFoR64    = https://github.com/szaghi/BeFoR64 :: branch=master
FACE       = https://github.com/szaghi/FACE :: branch=master
MOTIOn     = https://github.com/szaghi/MOTIOn :: branch=main
```

```toml [fpm.toml]
# MOTIOn asks fpm for the mpi and hdf5 metapackages: a parallel HDF5 that pkg-config finds as hdf5_fortran
[dependencies]
MOTIOn = { git = "https://github.com/szaghi/MOTIOn", branch = "main" }
```

:::

Cartesian uniform blocks with a cell-centred pressure, each rank writing the blocks it owns (as the test
[`motion_write_xdmf_file_test`](https://github.com/szaghi/MOTIOn/blob/main/src/tests/motion_write_xdmf_file_test.F90)
does):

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

The [usage guide](/guide/usage) goes through the vector, tensor and matrix fields, the other kinds and topologies, the
low-level objects and the reading back; the [API reference](/guide/api-reference) lists every method, and the
[generated API](/api/) every module and procedure; every build mode, the NVIDIA one included, is in
[Installation](/guide/installation).

## Gallery

What the test `motion_write_xdmf_file_test` writes on two ranks, run on the CPU with gfortran and Open MPI, and what
the HDF5 tools and `grep` read back from the files of its curvilinear domain: `scripts/gallery.sh` runs it and renders
these windows from the captures.

<div class="motion-gallery">

<figure>

[![The test run on two ranks passes and leaves, for its curvilinear domain, one HDF5 file per rank and one XDMF file](/gallery/run.svg){.light-only}![The test run on two ranks passes and leaves, for its curvilinear domain, one HDF5 file per rank and one XDMF file](/gallery/run-dark.svg){.dark-only}](/guide/usage)

<figcaption>

**Two ranks, three files**: the test passes and leaves, for each domain, one HDF5 file per rank and one XDMF file.

</figcaption>
</figure>

<figure>

[![h5ls and h5dump on the HDF5 file of rank 0: 132 datasets, the velocity of block 1 in six kinds, the time 0.56](/gallery/datasets.svg){.light-only}![h5ls and h5dump on the HDF5 file of rank 0: 132 datasets, the velocity of block 1 in six kinds, the time 0.56](/gallery/datasets-dark.svg){.dark-only}](/guide/features)

<figcaption>

**The HDF5 file of rank 0**: the velocity of block 1 in six kinds, each a 4-D dataset; the time reads back as 0.56.

</figcaption>
</figure>

<figure>

[![The grids of the XDMF file: the collections of rank 0 and rank 1 with their blocks, 132 data items in the HDF5 file of rank 1](/gallery/xdmf.svg){.light-only}![The grids of the XDMF file: the collections of rank 0 and rank 1 with their blocks, 132 data items in the HDF5 file of rank 1](/gallery/xdmf-dark.svg){.dark-only}](/guide/usage)

<figcaption>

**The XDMF file of the master**: the blocks of both ranks, the data of rank 1 read from rank 1's HDF5 file.

</figcaption>
</figure>

</div>

## How the ranks share the work

In the example above each MPI rank creates its own HDF5 file and writes the data of the blocks it owns, in parallel and
without waiting for the others. Each rank also builds the XDMF description of its blocks, but only the master (rank 0)
creates a real XDMF file: when the asynchronous collection is closed, MOTIOn gathers the descriptions of all the ranks
on the master with one `MPI_GATHERV`, and the master writes them into its file next to its own. The gathering happens
only on the last calls.

The example also shows three traits of the API:

- named constants (parameters) for the HDF5/XDMF vocabulary, e.g. `XDMF_ATTR_CENTER_CELL`,
  `XDMF_DATAITEM_NUMBER_FORMAT_HDF`, `XDMF_GRID_TYPE_COLLECTION_ASYNC`;
- the branching between the master and the other ranks happens inside MOTIOn, not in your code;
- `xh5f_file_object` has a small set of methods: the same `save_block_field` saves a 0-D value and a 3-D field.

## Authors

<VPTeamMembers size="medium" :members="authors" />

Contributions are welcome: see [Contributing](/guide/contributing).

## License

MOTIOn is available under your choice of license:

| License | SPDX | File |
|---|---|---|
| GNU General Public License v3 | `GPL-3.0-or-later` | [LICENSE.gpl3.md](https://github.com/szaghi/MOTIOn/blob/main/LICENSE.gpl3.md) |
| BSD 2-Clause | `BSD-2-Clause` | [LICENSE.bsd-2.md](https://github.com/szaghi/MOTIOn/blob/main/LICENSE.bsd-2.md) |
| BSD 3-Clause | `BSD-3-Clause` | [LICENSE.bsd-3.md](https://github.com/szaghi/MOTIOn/blob/main/LICENSE.bsd-3.md) |
| MIT | `MIT` | [LICENSE.mit.md](https://github.com/szaghi/MOTIOn/blob/main/LICENSE.mit.md) |

© [Stefano Zaghi](https://github.com/szaghi)
