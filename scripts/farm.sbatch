#!/bin/bash
# LIST=<file, one run folder per line> NPAR NMPI NOMP: farm of small runs on one whole Noctua 2 node; folders taken by another farm are skipped
#SBATCH -p normal -N 1 --exclusive --ntasks-per-node=16 --cpus-per-task=8 --no-requeue
export B=$SLURM_SUBMIT_DIR D=${RUNTIME:-/scratch/.../runtime_dev4}; cd $B
source /etc/profile >/dev/null 2>&1; module --force purge >/dev/null 2>&1; module load DefaultModules toolchain foss/2025b >/dev/null 2>&1
export NMPI CP2K_DATA_DIR=$D/data OMP_NUM_THREADS=$NOMP SRUN_CPUS_PER_TASK=$NOMP OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_STACKSIZE=256M LD_LIBRARY_PATH=$D:$LD_LIBRARY_PATH; ulimit -s unlimited
one() { cd $B/$1 || exit; mkdir taken 2>/dev/null || exit; srun --exact -N1 -n $NMPI -c $OMP_NUM_THREADS --mem-per-cpu=1875M $D/cp2k.psmp -i run.inp -o run.out > run.err 2>&1 < /dev/null
  grep -q "PROGRAM ENDED" run.out && ! grep -q "SCF run NOT converged" run.out && s=ok || s=FAILED; echo "$(date +%H:%M:%S) $1 $s $(grep -E '^ CP2K +1 ' run.out | awk '{print $NF}')"; }
export -f one; xargs -a $LIST -P $NPAR -I{} bash -c 'one {}'; echo "finished $(date)"
