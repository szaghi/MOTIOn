---
title: Installation
---

# Installation

## Prerequisites

| Requirement | Version |
|-------------|----------------|
| GNU gfortran | 16.2.0 (CI) |
| NVIDIA nvfortran | 26.9 (tested) |
| MPI implementation | any standard |

No HDF5 library is needed: MOTIOn's HDF5 files are read and written by [HDFor](https://github.com/szaghi/HDFor), in Fortran, compiled with
it. The files are the same as before, for h5dump, h5py and ParaView.

## One-line install

```bash
curl -fsSL https://github.com/szaghi/MOTIOn/releases/latest/download/install.sh | bash
```

It installs the latest release into `~/.local` with the build system you choose among those MOTIOn ships
(`--build fobis|fpm`: a menu asks when you do not say), one install per compiler (`lib/motion/<compiler>-<version>/`,
`include/motion/<compiler>-<version>/`), and makes it usable through pkg-config (`motion`, with
`PKG_CONFIG_PATH=$HOME/.local/lib/pkgconfig`). The release carries the Fortran dependencies (PENF, StringiFor, FoXy,
BeFoR64, FACE, HDFor). Then:

```bash
mpifort my_program.F90 $(pkg-config --cflags --libs motion) -o my_program
```

Pass options after `bash -s --`, e.g. `... | bash -s -- --build fpm --prefix /opt/motion`; `--help` lists them all,
`--uninstall` removes the install. The installer is FoBiS's
([One-line installer](https://szaghi.github.io/FoBiS/cookbook/installer)).

## Download

Clone the repository, then fetch the third-party dependencies via FoBiS.py:

```bash
git clone https://github.com/szaghi/MOTIOn
cd MOTIOn
FoBiS.py fetch
```

`FoBiS.py fetch` reads `src/third_party/.deps_config.ini` and downloads the required libraries into `src/third_party/`.

### Third-party dependencies

The dependencies are placed under `src/third_party/`:

| Library | Purpose |
|---------|---------|
| [PENF](https://github.com/szaghi/PENF) | Portable numeric kind parameters (`R8P`, `I4P`, …) |
| [StringiFor](https://github.com/szaghi/StringiFor) | String utilities |
| [FoXy](https://github.com/szaghi/FoXy) | Fortran XML generation (used by the XDMF layer) |
| [BeFoR64](https://github.com/szaghi/BeFoR64) | Base64 encoding |
| [FACE](https://github.com/szaghi/FACE) | ANSI terminal colors |
| [HDFor](https://github.com/szaghi/HDFor) | HDF5 files, without the HDF5 library |

## As a FoBiS dependency

Declare MOTIOn and its own dependencies (`fobis fetch` is not transitive) in the `fobos` of your project; MPI is
yours:

```ini
[dependencies]
deps_dir   = src/third_party
PENF       = https://github.com/szaghi/PENF :: branch=master
StringiFor = https://github.com/szaghi/StringiFor :: branch=master
FoXy       = https://github.com/szaghi/FoXy :: branch=master
BeFoR64    = https://github.com/szaghi/BeFoR64 :: branch=master
FACE       = https://github.com/szaghi/FACE :: branch=master
HDFor      = https://github.com/szaghi/HDFor :: tag=v0.2.0 :: src=src/lib
MOTIOn     = https://github.com/szaghi/MOTIOn :: branch=main
```

```bash
fobis fetch            # fetch and build the dependencies
fobis fetch --update   # update the fetched ones (git fetch and checkout again), then build
```

### One file for all the processes

An HDF5 file [written by all the processes](usage.md#one-file-or-many) needs the part of HDFor that uses MPI. Add its directory to HDFor's line, and the
macro `MOTION_SHARED_FILE` to the modes of your project:

```ini
HDFor      = https://github.com/szaghi/HDFor :: tag=v0.2.0 :: src=src/lib,src/mpi
...
preproc    = -DMOTION_SHARED_FILE
```

It uses the module `mpi_f08` of your MPI, which must be compiled by your compiler; LFortran's has none yet. Without the macro nothing changes, and such a
file is refused with an error. The fpm package is without it.

## As an fpm dependency

```toml
[dependencies]
MOTIOn = { git = "https://github.com/szaghi/MOTIOn", branch = "main" }
```

MOTIOn's `fpm.toml` asks fpm for the `mpi` metapackage, and fetches HDFor by itself.

## Build with FoBiS.py

Load the compiler and its MPI wrapper.

[FoBiS.py](https://github.com/szaghi/FoBiS) is the build system. Install it with pip if not already present:

```bash
pip install FoBiS.py
```

### List all build modes

```bash
FoBiS.py build -lmodes
```

### Build the library

```bash
# Shared library — GNU gfortran (release)
FoBiS.py build -mode shared-gnu

# Static library — GNU gfortran (release)
FoBiS.py build -mode static-gnu

# Shared library — GNU gfortran (debug)
FoBiS.py build -mode shared-gnu-debug

# Static library — GNU gfortran (debug)
FoBiS.py build -mode static-gnu-debug
```

Outputs are placed in `./shared/` or `./static/` respectively.

### Build and run the test suite

```bash
# Build tests (GNU, release)
FoBiS.py build -mode tests-gnu

# Build tests (GNU, debug — strict flags, NaN-initialised reals)
FoBiS.py build -mode tests-gnu-debug

# Build tests (NVIDIA Fortran, release)
FoBiS.py build -mode tests-nvf

# Run MPI tests on one rank and run the other tests directly
./scripts/run_tests.sh --np 1

# Run the MPI tests on two ranks
./scripts/run_tests.sh --np 2
```

Compiled test executables are placed in `./exe/`.

### NVIDIA Fortran

With the MPI wrapper of nvfortran in `PATH`, select an `nvf` mode:

```bash
FoBiS.py build -mode tests-nvf
FoBiS.py build -mode tests-nvf-debug
```

### Documentation

```bash
FoBiS.py rule -ex makedoc   # build FORD HTML docs → doc/html/
FoBiS.py rule -ex deldoc    # delete generated docs
```

### Coverage analysis

```bash
FoBiS.py rule -ex makecoverage          # build + run + gcov
FoBiS.py rule -ex makecoverage-analysis # also save markdown reports
```
