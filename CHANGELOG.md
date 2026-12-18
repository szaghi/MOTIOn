# Changelog

All notable changes to this project are documented here.
Versions follow [Semantic Versioning](https://semver.org/).
Format follows [Keep a Changelog](https://keepachangelog.com/).

## [0.3.0] — 2026-12-18
### Added
- **xh5f**: One file written by all ranks

- **xh5f**: Files describe their blocks, fields and time (v1)

- **xh5f**: Compressed fields


### Documentation
- Kinds and members of the examples as they are

- **xh5f**: Specify the v1 layout

- **xh5f**: Readers of before see no change (G3)


### Fixed
- **xdmf**: A full disk does not abort a program built by nvfortran


### Performance
- **xdmf**: Tags of many blocks in linear time with nvfortran


## [0.2.0] — 2026-12-17
### Added
- **build**: Fpm support

- **install**: The one-line installer

- Errors returned to the caller, any communicator


### Changed
- **hdf5**: HDF5 files without the HDF5 library


### Documentation
- Adopt the Mitsudomoe identity in the Kujaku palette

- **og**: Add the Open Graph card and meta tags of the documentation site

- **fonts**: The family's fonts, IBM Plex Sans and IBM Plex Mono, self-hosted

- **og**: The Open Graph card in the family's fonts

- **landing**: The family's common landing elements

- **guide**: Performance page


### Fixed
- **ci**: Run install smoke test from the release workflow

- **docs**: Exclude dependency docs and tests from the API scan

- **tests**: Share the blocks out over any number of MPI processes

- **fpm**: Fpm install installs the library

- **xdmf**: Open and close descriptors silently in read-only mode

- **xh5f**: Round trip HDF5 block fields

- **build**: Use compiler-matched HDF5 from the toolchain


## [0.1.2] — 2026-10-06
### Fixed
- **install**: Make the release smoke test exercise the real build


## [0.1.1] — 2026-10-06
### Fixed
- **xdmf**: Append async tags into a growing buffer instead of reallocating

- **build**: Exclude dependency docs/ from source scan


## [0.1.0] — 2026-10-02
### Fixed
- **xdmf**: Allocate MPI gather receive buffers on all ranks

- **build**: Use FoBiS 3.8 --gcov-analyzer flag in coverage-analysis rule

- **docs**: Untrack package-lock and pin esbuild for lock-free vite build

- **build**: Define PENF_R16P so GNU builds enable 128-bit reals


## [0.0.10] — 2026-03-04
### Fixed
- **ci**: Sparse-checkout action files so local action resolves without full clone


## [0.0.7] — 2026-03-04
### Documentation
- Overhaul README to match FOSSIL style conventions


## [0.0.6] — 2026-02-22
### Documentation
- Overhaul README, add landing page icons, fix release workflow


## [0.0.5] — 2026-02-22
### Fixed
- **docs**: Replace dead relative link with absolute github url


## [0.0.3] — 2026-02-22
### Fixed
- **ci**: Skip artifact download when coverage job fails


## [0.0.2] — 2026-02-22
### Fixed
- **ci**: Add openmpi to setup-build-env action


## [0.0.1] — 2026-02-22
### Fixed
- Fix bug on dataitem number type/precision



