#!/usr/bin/env python3
"""eos.py <pattern with {s}> ...: lattice constant relative to the experimental one (%) from energies at the scales 0.97 ... 1.03 (parabola and cubic in the scale), largest distance of a point from the cubic (meV)"""
import glob, os, re, sys
import numpy as np
S = [0.97, 0.985, 1.0, 1.015, 1.03]; HA = 27211.386
def energy(f):
    if not os.path.isfile(f): f = f.replace("/run.out", "_moved/run.out")      # a pipe holds the job of a finished chain, the run itself is in <scale>_moved
    if not os.path.isfile(f): return None
    t = open(f, errors="replace").read(); m = re.findall(r"ENERGY\| Total FORCE_EVAL.*?(-?\d+\.\d+)\s*$", t, re.M)
    return float(m[-1]) if m and "PROGRAM ENDED" in t and "SCF run NOT converged" not in t else None
def minimum(e):
    x = np.array(S) - 1; y = (np.array(e) - min(e)) * HA; c = np.polyfit(x, y, 3); q = np.polyfit(x, y, 2)
    r = [z.real for z in np.roots(np.polyder(c)) if abs(z.imag) < 1e-9 and np.polyval(np.polyder(c, 2), z.real) > 0]
    return (100 * min(r, key=abs) if r else float("nan")), -100 * q[1] / (2 * q[0]), max(abs(np.polyval(c, x) - y)), y
if __name__ == "__main__":
    for p in sys.argv[1:]:
        e = [energy(p.replace("{s}", str(s)) + "/run.out") for s in S]
        if None in e: print(f"{p:55s} {sum(v is not None for v in e)} of 5 runs finished"); continue
        a, b, d, y = minimum(e); print(f"{p:55s} da/a cubic {a:+.3f} % parabola {b:+.3f} %  off the cubic {d:6.2f} meV  E {np.round(y, 1)}")
