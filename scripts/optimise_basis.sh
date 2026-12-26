#!/bin/bash
# optimise_basis.sh <folder in basis_opt> <ranks>: CP2K's basis optimiser on opt.inp (one rank per training molecule and basis level is the most it can use well)
cd basis_opt/$1 && rm -f opt.out && mpirun --bind-to none -n $2 $CP2K_BINARY -i opt.inp -o opt.out > opt.err 2>&1
