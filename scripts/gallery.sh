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
#   HDF5_ROOT=/path/to/hdf5   select the HDF5 built by the gfortran and MPI in PATH.
#                            Its bin/ supplies h5ls and h5dump.
set -euo pipefail
root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
gallery=$root/docs/public/gallery
export CUDA_VISIBLE_DEVICES= # the gallery shows CPU runs
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT

# Use the standard test mode, with an independent build directory and HDF5 configuration.
export HDF5_ROOT=${HDF5_ROOT:-${HDF5_DIR:-}}
if [[ -n "$HDF5_ROOT" ]]; then export PATH="$HDF5_ROOT/bin:$PATH"; fi
export MOTION_HDF5_CONFIG="$scratch/fobos-hdf5.local"
bash "$root/scripts/configure-hdf5.sh" "$MOTION_HDF5_CONFIG"
(cd "$root" && fobis build --mode tests-gnu --build-dir "$scratch/exe" \
  --target src/tests/motion_write_xdmf_file_test.F90 > "$scratch/build.log" 2>&1) || { cat "$scratch/build.log"; exit 1; }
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
capture run 'mpirun -np 2 ./motion_write_xdmf_file_test' \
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
