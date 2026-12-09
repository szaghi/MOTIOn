#!/usr/bin/env bash
# Render the gallery of the landing pages: terminal captures of a run of the test suite, as SVG images.
#
#   docs/public/gallery/<name>.svg and <name>-dark.svg    generated here, never edited by hand
#
# MOTIOn draws no figures: the gallery shows what it writes. This script builds src/tests/motion_write_xdmf_file_test
# with fobis (gfortran through the MPI wrapper, on the CPU) against a parallel HDF5 with the Fortran API, runs it on two
# ranks in a scratch directory and captures, command by command, what the run prints and what the HDF5 tools and grep
# read back from the files of its curvilinear domain. The outputs are free of timings and dates. Each image is a
# terminal window of 76 columns and at least 9 lines, rendered by scripts/ansi2svg.py in the documentation's colours
# (light and dark). Running it twice gives the same bytes.
#
# Usage: bash scripts/gallery.sh
#   HDF5_DIR=/path/to/hdf5   the HDF5 to build against (default: the one of the fobos, lib/hdf5/1.14.6/gnu/14.2.0);
#                            it must be built by the gfortran in PATH, with its MPI; its bin/ gives h5ls and h5dump
set -euo pipefail
root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
hdf5=${HDF5_DIR:-$root/lib/hdf5/1.14.6/gnu/14.2.0}
gallery=$root/docs/public/gallery
export CUDA_VISIBLE_DEVICES= # the gallery shows CPU runs
export PATH=$hdf5/bin:$PATH
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT

# the build: the flags of the fobos' tests-gnu mode, the HDF5 of HDF5_DIR, out of the source tree
exdirs=''
for dep in BeFoR64 FACE FoXy PENF StringiFor; do
  for dir in src/tests src/third_party docs; do exdirs+=" $root/src/third_party/$dep/$dir/"; done
done
exdirs+=" $root/src/third_party/FoXy/benchmarks/ $root/src/third_party/StringiFor/scripts/"
libs="$hdf5/lib/libhdf5_fortran.a"
[[ -f $hdf5/lib/libhdf5_f90cstub.a ]] && libs+=" $hdf5/lib/libhdf5_f90cstub.a" # CMake builds of HDF5 split it out
libs+=" $hdf5/lib/libhdf5.a"
cat > "$scratch/fobos" << EOF
[default]
compiler     = gnu
mpi          = True
src          = $root/src/
exclude_dirs = $exdirs
build_dir    = $scratch/exe/
mod_dir      = mod/
obj_dir      = obj/
cflags       = -c -frealloc-lhs -O2
lflags       = -O2
preproc      = -D_ASCII_SUPPORTED -D_UCS4_SUPPORTED -DPENF_R16P -w
include      = $hdf5/include
libs         = $libs
ext_libs     = z
target       = $root/src/tests/motion_write_xdmf_file_test.F90
jobs         = 4
quiet        = True
EOF
(cd "$scratch" && fobis build > build.log 2>&1) || { cat "$scratch/build.log"; exit 1; }
mkdir -p "$scratch/run" "$scratch/captures"
cp "$scratch/exe/motion_write_xdmf_file_test" "$scratch/run/"

capture() { # capture ID COMMAND...: each command as typed, then what it prints, run in the scratch run directory
  local id=$1; shift
  local command
  for command in "$@"; do
    printf '$ %s\n' "$command"
    (cd "$scratch/run" && bash -o pipefail -c "$command" 2>> "$scratch/stderr.log")
  done > "$scratch/captures/$id.txt"
}
capture run 'mpirun -np 2 ./motion_write_xdmf_file_test | tail -n 1' \
            'ls *curvilinear*'
capture datasets 'h5ls *curvilinear*_00.h5 | grep -c Dataset' \
                 'h5ls *curvilinear*_00.h5 | grep block_01-velocity' \
                 'h5dump -d block_01-time *curvilinear*_00.h5'
capture xdmf "grep '<Grid' *curvilinear*.xdmf" \
             "grep -c 'mpi_01.h5:block_0[456]' *curvilinear*.xdmf"

mkdir -p "$gallery"
rm -f -- "$gallery"/*.svg
image() { # image NAME TITLE CAPTURE
  python3 "$root/scripts/ansi2svg.py" --theme light --cols 76 --rows 9 --title "$2" "$scratch/captures/$3.txt" \
          "$gallery/$1.svg"
  python3 "$root/scripts/ansi2svg.py" --theme dark --cols 76 --rows 9 --title "$2" "$scratch/captures/$3.txt" \
          "$gallery/$1-dark.svg"
}
image run      'motion_write_xdmf_file_test: 2 ranks' run
image datasets 'the HDF5 file of rank 0'              datasets
image xdmf     'the XDMF file of the master'          xdmf
echo "gallery: $(ls "$gallery"/*.svg | wc -l) images in docs/public/gallery"
