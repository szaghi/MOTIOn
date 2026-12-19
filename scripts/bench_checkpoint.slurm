#!/bin/bash
# MOTIOn#6 G4: scripts/bench/bench_checkpoint.F90 on a cluster. From the root of a MOTIOn checkout with its dependencies fetched:
#
#   HDF5_PREFIX=/path/to/hdf5 sbatch -A ACCOUNT -p PARTITION -N NODES --ntasks-per-node=TASKS --mem=MEMORY -t TIME \
#       scripts/bench_checkpoint.slurm DIR [NB] [REPS] [NP...]
#
# DIR is on the file system to measure, NB the blocks a process (100: 66 MB), REPS the repetitions (21). NP the numbers of
# processes to run in turn (default all the tasks): `1 32` measures both in one job. HDF5_PREFIX is a build of the HDF5 library
# with MPI, for the writer hdf5-lib; without it that writer is left out. The files of each repetition are deleted after it.
#
# No shared file pointer (OMPI_MCA_sharedfp=individual): on several nodes of NFS its lock file once waited 13 minutes. The lock at
# each write stays: without it (OMPI_MCA_fs_ufs_lock_algorithm=1) a file of all written by several nodes of NFS is damaged.
#SBATCH -J bench-checkpoint
#SBATCH -o %x.%j.out
set -o pipefail
DIR=${1:?the directory to write to}
NB=${2:-100}
REPS=${3:-21}
NPS=${*:4}
NPS=${NPS:-$SLURM_NTASKS}
export OMPI_MCA_sharedfp=${OMPI_MCA_sharedfp:-individual}
echo "start $(date +%T), job ${SLURM_JOB_ID:-none}, nodes ${SLURM_JOB_NODELIST:-$(hostname)}, $(lscpu | grep 'Model name' | cut -d: -f2 | xargs)"
echo "MOTIOn $(git log -1 --format=%h 2> /dev/null), HDFor $(git -C src/third_party/HDFor log -1 --format=%h 2> /dev/null), $(mpif90 --version | head -1)"
mkdir -p exe
fobis build --mode tests-gnu > exe/bench-build.log 2>&1 || { echo "build failed: exe/bench-build.log"; exit 1; }
OBJ=$(ls exe/obj/*.o | grep -vE '_test\.o$|use_module_basic\.o$')
if [[ -n "${HDF5_PREFIX:-}" ]]; then
   H="-DBENCH_HDF5 -I$HDF5_PREFIX/include -L$HDF5_PREFIX/lib -lhdf5_fortran -lhdf5_f90cstub -lhdf5"
   for z in zlib szip; do [[ -d $HDF5_PREFIX/$z/lib ]] && H="$H -L$HDF5_PREFIX/$z/lib"; done
   ls "$HDF5_PREFIX"/zlib/lib/libz.* > /dev/null 2>&1 && H="$H -lz"
   ls "$HDF5_PREFIX"/szip/lib/libsz.* > /dev/null 2>&1 && H="$H -lsz"
fi
mpif90 -O2 -cpp -DMOTION_SHARED_FILE -ffree-line-length-none scripts/bench/bench_checkpoint.F90 -Iexe/mod $OBJ $H -ldl -lm \
   -o exe/bench_checkpoint || { echo "the benchmark does not build"; exit 1; }
for np in $NPS; do
   W=$DIR/run-${SLURM_JOB_ID:-$$}-$np
   mkdir -p "$W"
   echo "== $np processes, $(date +%T), in $W"
   srun --mpi=pmix -n "$np" exe/bench_checkpoint "$W" "$NB" "$REPS"
   echo "rc $?"
   rmdir "$W"
done
echo "JOB-DONE $(date +%T)"
