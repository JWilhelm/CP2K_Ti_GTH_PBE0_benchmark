#!/bin/bash
# training.sh <list> <at the same time> <ranks>: reference orbitals of the training molecules
one() { cd $1; grep -q "outer SCF loop converged\|SCF run converged" ref.out 2>/dev/null && exit; t=$SECONDS; timeout 3000 mpirun --bind-to none -n $2 $CP2K_BINARY -i ref.inp -o ref.out > ref.err 2>&1; grep -q "SCF run converged" ref.out && s=ok || s=FAILED; echo "$1 $s $((SECONDS - t)) s"; }; export -f one
xargs -a $1 -P $2 -I{} bash -c "one {} $3"
