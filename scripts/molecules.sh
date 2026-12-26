#!/bin/bash
# molecules.sh <list with lines "molecule Hamiltonian"> <runs at a time> <threads>: molecules_mixed.py for every line that is not taken yet (login node, nice)
cd $(dirname $0); source /etc/profile >/dev/null 2>&1; . /scratch/.../activate; export OMP_NUM_THREADS=$3 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; ulimit -v 40000000; mkdir -p molecules
one() { mkdir molecules/taken_$1_$2 2>/dev/null || return 0; nice -n 10 python3 molecules_mixed.py $1 $2 > molecules/$1_$2.log 2>&1 && echo "$(date +%H:%M:%S) $1 $2 ok" || echo "$(date +%H:%M:%S) $1 $2 FAILED"; }; export -f one
xargs -P $2 -L1 bash -c 'one $0 $1' < $1
