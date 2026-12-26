#!/bin/bash
# optimise_all.sh <ranks> <limit per rank in kB> <variant> ...: optimise_basis.sh one after the other; ends an own run when less than 150 GB of the login node are free, prints the smallest free memory
n=$1; ulimit -v $2; shift 2
for v in "$@"; do setsid ./optimise_basis.sh $v $n & p=$!; low=999
  while kill -0 $p 2>/dev/null; do a=$(awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo); [ $a -lt $low ] && low=$a; [ $a -lt 150 ] && { kill -TERM -- -$p; echo "$v stopped: only $a GB free"; }; sleep 2; done
  echo "$(date +%H:%M:%S) $v ended, smallest free memory $low GB, $(grep -c 'PROGRAM ENDED' basis_opt/$v/opt.out) finished"; done
