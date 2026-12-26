#!/usr/bin/env python3
"""loss_map.py <cores> <label=file:entry> ...: energy (meV) that every Ti q12 basis set of CP2K loses against the large even-tempered basis in the PBE0 pseudo atom, for each potential.
Columns: neutral atom, Ti4+, and the largest change of the loss between five configurations (only this change can alter energy differences)."""
import os, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import basis_loss as b, gth_atom as g
DATA = os.path.dirname(b.FILE); CONF = ["4s2 3d2", "4s1 3d2", "3d2", "3d1", ""]
SETS = [("BASIS_MOLOPT_UZH", f"{z}-MOLOPT-{x}-GTH-q12") for x in ("PBE0", "PBE") for z in ("DZVP", "TZVP", "TZV2P")] + [("BASIS_MOLOPT", "DZVP-MOLOPT-SR-GTH-q12"), ("BASIS_MOLOPT_UCL", "TZVP-MOLOPT-SR-GTH-q12"), ("BASIS_MOLOPT_UCL", "TZV2P-MOLOPT-SR-GTH-q12")] \
     + [("BASIS_AUG_MOLOPT_GTH", f"aug-{z}-MOLOPT-GTH-q12-tier-{t}") for z in ("DZVP", "TZVP") for t in (1, 2)] + [("BASIS_ccGRB_UZH", f"ccGRB-{z}-q12") for z in "DTQ"]
pots = {a.split("=")[0]: g.read_gth(*(a.split("=")[1].split(":")[0], "Ti", a.split("=")[1].split(":")[1])) for a in sys.argv[2:]}
def one(j):
    p, s = j; t = g.deck("Ti_q12", "PBE0", False, CONF, None, pots[p]); return g.run(t if s is None else b.contracted(t, s[1], f"{DATA}/{s[0]}"))
jobs = [(p, s) for p in pots for s in [None] + SETS]
with ThreadPoolExecutor(int(sys.argv[1])) as ex: res = dict(zip(jobs, ex.map(one, jobs)))
print(f"{'basis set':34s}" + "".join(f"{p:>22s}" for p in pots))
for s in SETS:
    line = f"{s[1]:34s}"
    for p in pots:
        x, y = res[(p, None)], res[(p, s)]
        if len(x) != 5 or len(y) != 5 or None in x or None in y: line += f"{'not converged':>22s}"; continue
        d = 1000 * np.array([q[0] - r[0] for q, r in zip(y, x)]); line += f"{d[0]:8.0f}{d[-1]:7.0f}{np.ptp(d):7.0f}"
    print(line)
