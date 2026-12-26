#!/usr/bin/env python3
"""check.py <variant> <functional> <label=file:entry>...: errors (meV) of several potentials against the all-electron atom, fitted and never-fitted cases"""
import sys, json
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import gth_atom as g, fit
variant, functional = sys.argv[1:3]; ref = fit.reference(variant, functional); v = g.VARIANTS[variant]
pots = {a.split("=")[0]: a.split("=")[1].split(":") for a in sys.argv[3:]}
conf = v["fit"] + v["test"]; jobs = [(k, c) for k in pots for c in g.CONFINEMENT]
def one(j):
    k, c = j; return fit.compare(variant, ref, c, conf, g.run(g.deck(variant, functional, False, conf, g.CONFINEMENT[c], g.read_gth(pots[k][0], variant[:2], pots[k][1]))))
with ThreadPoolExecutor(12) as ex: rows = dict(zip(jobs, ex.map(one, jobs)))
json.dump({f"{k}|{c}": r for (k, c), r in rows.items()}, open(f"check_{variant}_{functional}.json", "w"))
print(f"{variant} {functional}: root mean square (largest) error in meV; fitted = fit configurations, free/r5/r3.5; new = other configurations and r4.2")
classes = ("deep", "semicore", "valence", "empty", "energy")
print(" " * 26 + "".join(f"{c:>20s}" for c in classes) + f"{'3d all':>20s}")
for k in pots:
    for part in ("fitted", "new"):
        sel = [(q, c, 1000 * (b - a)) for cn in g.CONFINEMENT for x, q, c, a, b in rows[(k, cn)] if ((x in v["fit"] and cn != "r4.2") == (part == "fitted"))]
        f = lambda e: f"{np.sqrt(np.mean(np.square(e))):8.1f} ({max(e, key=abs):7.1f})" if e else "-"
        print(f"{k:18s} {part:7s}" + "".join(f"{f([e for q, c, e in sel if c == cl]):>20s}" for cl in classes) + f"{f([e for q, c, e in sel if q == '3d']):>20s}")
