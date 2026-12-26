#!/bin/bash
# worker.sbatch: takes run folders from the files "queue_ae" (all-electron) and "queue" (one per line, first line first) until none is left; one run at a time on the whole Otus node (24 MPI x 8 OpenMP). The file is read again before every run.
# LAST_START=<s>: no new run after this time, so that a job with a short time limit (starts earlier) loses no run. A folder waits until the restart files named in its run.inp exist. ae_pbe0/...: all-electron build runtime_ae6, gth/...: newest development build. Several workers may read the same queue.
# JOB=<id> ./worker.sbatch (login node, nohup): the same for a running job of this study whose own runs are finished and which waits at the pipe run.out of its last folder (HOLD); it ends when the queue is empty
#SBATCH -p normal -N 1 --exclusive --ntasks-per-node=24 --cpus-per-task=8 --no-requeue
B=${SLURM_SUBMIT_DIR:-$PWD}; P=/scratch/.../user_Jan; AE=$P/40_gw_p45_rirs_hartree_fock_kp/0201_all_electron_hf/runtime_ae6; DEV=$P/39_gw_p44/0138_dsyevd_failure
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_STACKSIZE=256M SRUN_CPUS_PER_TASK=8 OMPI_MCA_coll=^han; ulimit -s unlimited
L=/scratch/.../lib
finished() { grep -q "PROGRAM ENDED" $1/run.out 2>/dev/null; }
ready() { for f in $(grep -oE "\.\./[^ ]*(RESTART.kp|HF_RI_RS.restart)" $1/run.inp); do finished $1/$(dirname $f) || return 1; done; }
run() { cd $B/$1; source /etc/profile >/dev/null 2>&1; module load chem CP2K/2026.2-foss-2025b-cpu >/dev/null 2>&1; case $1 in
  ae_pbe0/*) export CP2K_DATA_DIR=$AE/data LD_LIBRARY_PATH=$AE:$L:$LD_LIBRARY_PATH; X=$AE;;
  *) X=$DEV/runtime_dev7446; export CP2K_DATA_DIR=$DEV/source/data LD_LIBRARY_PATH=$X:$L:$LD_LIBRARY_PATH;; esac
  srun ${JOB:+--jobid=$JOB -N 1 -n 24 -c 8} -m block,nopack $X/cp2k.psmp -i run.inp -o run.out > run.err 2>&1 < /dev/null; }
busy() { squeue -s -h -j $JOB -o %i | grep -qvE 'batch|extern'; }
if [ -n "$JOB" ]; then n=0; while [ $n -lt 3 ]; do squeue -h -j $JOB -o %T | grep -q RUNNING || exit; busy && n=0 || n=$((n+1)); sleep 20; done; echo "$(date +%H:%M:%S) job $JOB is free"; fi
idle=0; while [ $idle -lt 40 ] && [ $SECONDS -lt ${LAST_START:-100000} ]; do next=""; waiting=0; [ -n "$JOB" ] && { s=$(squeue -h -j $JOB -o %L); case $s in *:*:*) ;; *) echo "less than one hour left"; break;; esac; }
  for d in $(cat $B/queue_ae $B/queue); do [ -d $B/$d ] && ! finished $B/$d && [ ! -e $B/$d/taken ] || continue; waiting=1; ready $B/$d && mkdir $B/$d/taken 2>/dev/null && { next=$d; break; }; done
  [ $waiting = 0 ] && break; [ -z "$next" ] && { sleep 30; idle=$((idle+1)); continue; }; idle=0; (run $next)
  finished $B/$next && ! grep -q "SCF run NOT converged" $B/$next/run.out && k=ok || k=FAILED; echo "$(date +%H:%M:%S) $next $k $(grep 'ENERGY|' $B/$next/run.out | awk '{print $NF}') $(grep -E '^ CP2K +1 ' $B/$next/run.out | awk '{print $NF}') s"; done
[ -n "$JOB" ] && echo 'PROGRAM ENDED' > $HOLD || true
