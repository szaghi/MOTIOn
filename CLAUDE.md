# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

**MOTIOn** (Modular HPC Optimized Toolkit for IO in Fortran) is a pure Fortran library providing an agnostic, high-level API for efficient parallel I/O in HPC applications. It wraps HDF5 and XDMF file formats for use in MPI-parallel CFD solvers and structured/unstructured grid codes.

## Build System

The project uses **FoBiS.py** (Fortran Building System). All build modes are defined in the `fobos` file at the project root.

```bash
# Build shared library (GNU)
FoBiS.py build -mode shared-gnu

# Build static library (GNU)
FoBiS.py build -mode static-gnu

# Build test executables (GNU)
FoBiS.py build -mode tests-gnu

# Debug variants
FoBiS.py build -mode tests-gnu-debug
FoBiS.py build -mode tests-nvf          # NVIDIA Fortran compiler
FoBiS.py build -mode tests-nvf-debug

# Documentation (requires FORD)
FoBiS.py rule -ex makedoc

# Clean build artifacts
FoBiS.py rule -ex clean
```

Compiled test executables go to `exe/`, object files to `obj/`, `.mod` files to `mod/`.

## Running Tests

Tests require MPI. After building with `tests-gnu`:

```bash
bash scripts/run_tests.sh --np 2
mpirun -np 2 ./exe/motion_write_xdmf_file_test
```

The runner launches test executables containing `mpi` in their name with MPI. The XDMF writer smoke
test can also be launched directly with multiple ranks to exercise the metadata gather. `motion_shared_file_mpi_test` compares the file of
all the processes with those of each (run it with `--np 7` too; `MOTION_TEST_LARGE=DIR` for a file above 4 GB, `MOTION_TEST_SMALL_DISK=DIR`
for a full disk); built without the macro it only checks the refusal. `motion_xh5f_header_mpi_test` reads back every value of the header;
`python3 scripts/check_xh5f.py FILES` (h5py) checks its files, and any other, against the specification.

## CI

`ci.yml` (`fobis rule --ex makecoverage-analysis`: tests on 1 rank, coverage) and the build job of `docs.yml` run in the
container `ghcr.io/szaghi/fortran-toolchains:gnu-16.2` (gfortran 16.2, Open MPI 5.0.11, FoBiS, formal), set by
`[scaffold] toolchain` in `fobos`. The image supplies Open MPI.
`install.yml` and `release.yml` run on the bare runner.
`matrix.yml` (`matrix = linux-lfortran`) runs `scripts/ci/matrix.sh` with LFortran (mode `tests-lfortran`) in the
`lfortran-0.69` image, whose Open MPI is built with LFortran:
blocking like any other compiler.

## Dependencies

**External:** MPI only. There is no HDF5 library: HDFor reads and writes the HDF5 files.

**Fortran dependencies** (fetched into `src/third_party/`):
- **PENF** — portable Fortran kind parameters (`R8P`, `R4P`, `I8P`, `I4P`, etc.)
- **StringiFor** — string handling
- **FoXy** — XML generation (used for XDMF output)
- **BeFoR64** — Base64 encoding
- **FACE** — ANSI terminal colors
- **HDFor** — HDF5 files in pure Fortran, from its main branch like the other dependencies (owner, 2026-12-18): a change of HDFor can change the bytes of the files

To fetch or update dependencies, use `fobis fetch` or `fobis fetch --update`.

## Code Architecture

The library is organized in a three-layer hierarchy in `src/lib/`:

### Layer 1 — Base (`motion_file_base_object.F90`)
Abstract type `file_base_object` that handles MPI initialization and exposes `myrank`/`procs_number`. All file types extend this. It holds the communicator and the error of the operation going on: the procedures
`note` the errors, and the public ones end with `conclude(error)`, which returns the error or aborts; `agree` shares it, only where the caller
passes `error` (a process that aborts leaves nobody waiting). The type and the codes are in `motion_error_object.F90`.

### Layer 2 — Format-specific objects
- **`motion_hdf5_file_object.F90`** — Type `hdf5_file_object` + `HDF5_PARAMETERS`. Low-level HDF5 file and dataset handling, over HDFor's `hdf5_file` (a pointer: copies of a handler share the file). A dataset takes the dimensions of the open dataspace, not of the array. Arrays that are not contiguous are copied before HDFor sees them: nvfortran 26.9 does not pack them. `open_file(shared=.true.)` makes one file for all the processes, over HDFor's `src/mpi` (`mpi_store`), compiled only with `-DMOTION_SHARED_FILE` (`$SHARED` in `fobos`): not by fpm, nor with LFortran (no `mpi_f08`), nor by projects that take MOTIOn's sources without it, which must keep building. `open_file(compression=level)`: `level_of` decides, with the same rule, what `declare_dataset` and the saves compress (nothing under 1 kB, never `save_once`); level 0 must give the bytes of a file without the argument.
- **`motion_xdmf_file_object.F90`** — Type `xdmf_file_object` + `XDMF_PARAMETERS`. XML/XDMF metadata generation via FoXy. Handles grid types, attribute centers, and data item formats.

### Layer 3 — High-level unified API (`motion_xh5f_file_object.F90`)
Type `xh5f_file_object` + `XH5F_PARAMETERS`. Combines HDF5 and XDMF into a single interface. Supports block types: `cartesian`, `cartesian_uniform`, `curvilinear`. This is the primary user-facing API. `declare_blocks` gathers the table of the blocks of all the processes (`motion_xh5f_blocks_object.F90`, the columns of `/xh5f/blocks` of the v1 layout) and, with `declare_field`, declares the datasets of a shared file: both are collective, like every call that every process must make. `set_metadata` gives the file its header, `/xh5f` (`motion_xh5f_header_object.F90`, specified in `docs/guide/xh5f-v1.md`): blocks and fields are noted while they are saved, the header is written by `close_file`, and only if `set_metadata` was called: otherwise the files stay byte by byte as they were (26 scripts of ADAM take every root name as a dataset of a block).

### Entry point (`motion.F90`)
Thin wrapper that re-exports all public types and parameter constants from the four modules above.

### Template includes (`.INC` files)
- `motion_hdf5_load_save_dataset_agnostic.INC` — Expands into overloaded procedures for each Fortran kind.
- `motion_xh5f_load_save_block_field_agnostic.INC` — Same pattern for block field I/O.

These are `#include`d inside modules to generate kind-specific overloads without code duplication.

## Preprocessor Flags

The standard build uses:
```
-D_ASCII_SUPPORTED -D_UCS4_SUPPORTED -D_R16P
```
`-DPENF_R16P` enables 128-bit real support via PENF. The NVF templates do not define these (compiler differences).

## Compiler Support

| Compiler     | Status      |
|-------------|-------------|
| gfortran 16.2 | CI |
| nvfortran 26.9 | Supported |
| LFortran 0.69 | CI |
| Intel/IBM     | Not tested |

The debug GNU mode uses `-std=f2018 -fimplicit-none -fbacktrace -finit-real=nan` among other strict flags — useful for catching regressions.
