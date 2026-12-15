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
| HDF5 (Fortran + parallel) | 2.3.0 in CI, 1.10.10 in the Ubuntu 24.04 installer test |

Use HDF5 built with the same Fortran compiler and MPI as MOTIOn. The full
[`fortran-toolchains` images](https://szaghi.github.io/fortran-toolchains/reference/images) provide it under
`/opt/hdf5`. On other systems, select the HDF5 installation as described below.

## One-line install

```bash
curl -fsSL https://github.com/szaghi/MOTIOn/releases/latest/download/install.sh | bash
```

It installs the latest release into `~/.local` with the build system you choose among those MOTIOn ships
(`--build fobis|fpm`: a menu asks when you do not say), one install per compiler (`lib/motion/<compiler>-<version>/`,
`include/motion/<compiler>-<version>/`), and makes it usable through pkg-config (`motion`, with
`PKG_CONFIG_PATH=$HOME/.local/lib/pkgconfig`). The release carries the Fortran dependencies (PENF, StringiFor, FoXy,
BeFoR64, FACE). The FoBiS installer discovers the toolchain's HDF5 through `HDF5_ROOT`, `hdf5_fortran.pc`,
or the parallel HDF5 wrapper `h5pfc`. For fpm with a custom HDF5, put its pkg-config directory on
`PKG_CONFIG_PATH` before installing. Use the same HDF5 when linking your program:

```bash
mpifort my_program.F90 $(pkg-config --static --cflags --libs motion hdf5_fortran) -o my_program
```

On Debian or Ubuntu systems where the HDF5 Fortran flags come from the wrapper, use
`h5pfc -shlib my_program.F90 $(pkg-config --cflags --libs motion) -o my_program`.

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

## As a FoBiS dependency

Declare MOTIOn and its own dependencies (`fobis fetch` is not transitive) in the `fobos` of your project; MPI and a
parallel HDF5 with the Fortran API are yours:

```ini
[dependencies]
deps_dir   = src/third_party
PENF       = https://github.com/szaghi/PENF :: branch=master
StringiFor = https://github.com/szaghi/StringiFor :: branch=master
FoXy       = https://github.com/szaghi/FoXy :: branch=master
BeFoR64    = https://github.com/szaghi/BeFoR64 :: branch=master
FACE       = https://github.com/szaghi/FACE :: branch=master
MOTIOn     = https://github.com/szaghi/MOTIOn :: branch=main
```

```bash
fobis fetch            # fetch and build the dependencies
fobis fetch --update   # update the fetched ones (git fetch and checkout again), then build
```

## As an fpm dependency

```toml
[dependencies]
MOTIOn = { git = "https://github.com/szaghi/MOTIOn", branch = "main" }
```

MOTIOn's `fpm.toml` asks fpm for the `mpi` and `hdf5` metapackages: a parallel HDF5 that pkg-config finds as
`hdf5_fortran`.

## Build with FoBiS.py

The toolchain images already match the FoBiS defaults. Elsewhere, load the compiler and MPI wrapper, then run:

```bash
fobis rule --ex configure-hdf5
```

Set `HDF5_ROOT` to select an installation explicitly. With no prefix, discovery uses `hdf5_fortran.pc`
from `PKG_CONFIG_PATH` or `h5pfc` from `PATH`. The command saves the flags in `fobos-hdf5.local`.
Regenerate it and start from a clean build directory when changing compiler or HDF5.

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

Use HDF5 built with nvfortran and the corresponding MPI wrapper, then select an `nvf` mode:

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

### Building HDF5 from source

If you need a custom HDF5 build (different compiler version, different options), use the provided helper:

```bash
./scripts/hdf5_build.sh -get -build -sdk GNU
# Options: -sdk GNU | NVF
#          -hdf5 <path>   override HDF5 source path
#          -lsrc <path>   override library source path
```
