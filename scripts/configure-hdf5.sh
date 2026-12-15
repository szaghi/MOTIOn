#!/usr/bin/env bash
# Resolve the compiler's HDF5 in the same shell as its MPI wrapper.
set -eo pipefail

output=${1:-fobos-hdf5.local}
root=${HDF5_ROOT:-}
package=hdf5_fortran
wrapper=h5pfc
use_pkg_config=true
if [[ -n "$root" ]]; then
  root=$(cd "$root" && pwd)
  wrapper="$root/bin/h5pfc"
  if [[ -f "$root/lib/pkgconfig/$package.pc" || -f "$root/lib64/pkgconfig/$package.pc" ]]; then
    export PKG_CONFIG_PATH="$root/lib/pkgconfig:$root/lib64/pkgconfig${PKG_CONFIG_PATH:+:$PKG_CONFIG_PATH}"
  else
    use_pkg_config=false
  fi
fi

if "$use_pkg_config" && command -v pkg-config >/dev/null && pkg-config --exists "$package"; then
  compile_flags=$(pkg-config --cflags "$package")
  link_flags=$(pkg-config --static --libs "$package")
elif command -v "$wrapper" >/dev/null; then
  # The Debian and Ubuntu parallel HDF5 packages supply h5pfc without hdf5_fortran.pc.
  shown=$("$wrapper" -shlib -show)
  compile_flags=${shown#* }
  link_flags=
else
  printf '%s\n' 'MOTIOn needs a compiler-matched parallel HDF5 with Fortran support.' \
    'Set HDF5_ROOT or make hdf5_fortran.pc or h5pfc available on the toolchain search paths.' >&2
  exit 1
fi

includes=() lib_dirs=() archives=() libs=() cflags=() lflags=()
read -r -a flags <<< "$compile_flags $link_flags"
for flag in "${flags[@]}"; do
  case "$flag" in
    -I*) includes+=("${flag#-I}") ;;
    -L*) lib_dirs+=("${flag#-L}") ;;
    -l*) libs+=("${flag#-l}") ;;
    /*.a|/*.so|/*.so.*|/*.dylib) archives+=("$flag") ;;
    -D*) cflags+=("$flag") ;;
    *) lflags+=("$flag") ;;
  esac
done
if [[ ${#includes[@]} -eq 0 || $(printf '%s\n' "${libs[@]}" "${archives[@]}") != *hdf5_fortran* ]]; then
  printf '%s\n' 'HDF5 discovery did not return Fortran module and library flags.' >&2
  exit 1
fi

temporary=$(mktemp "${output}.XXXXXX")
trap 'rm -f -- "$temporary"' EXIT
{
  printf '%s\n' '[common-variables]'
  printf '$%s = %s\n' \
    MOTION_HDF5_INCLUDE "${includes[*]}" \
    MOTION_HDF5_LIB_DIR "${lib_dirs[*]}" \
    MOTION_HDF5_LIBS "${archives[*]}" \
    MOTION_HDF5_EXT_LIBS "${libs[*]}" \
    MOTION_HDF5_CFLAGS "${cflags[*]}" \
    MOTION_HDF5_LFLAGS "${lflags[*]}"
} > "$temporary"
mv -- "$temporary" "$output"
printf 'HDF5 includes: %s\n' "${includes[*]}"
