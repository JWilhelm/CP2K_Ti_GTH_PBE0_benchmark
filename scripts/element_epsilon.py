#!/usr/bin/env python3
"""element_epsilon.py (in the run folder): epsilon of the UZH protocol for elements/ against the published all-electron curves; Birch-Murnaghan fits of the seven energies, energies relative to the fitted minimum"""
import os, re
import numpy as np
from element_crystals import CELLS, POTENTIALS, Q, REF, SCALES
def birch_murnaghan(v, v0, b0, b1): y = (v0 / v) ** (2 / 3); return 9 * v0 * b0 / 16 * ((y - 1) ** 3 * b1 + (y - 1) ** 2 * (6 - 4 * y))
def energy(folder):
    try: t = open(f"{folder}/run.out").read()
    except FileNotFoundError: return None
    e = re.findall(r"ENERGY\|.*?(-\d+\.\d+)", t); return float(e[-1]) * 27.211386 if e and "PROGRAM ENDED" in t and "SCF run converged" in t else None
def epsilon(a, b): return np.sqrt(np.sum((a - b) ** 2) / np.sqrt(np.sum((a - a.mean()) ** 2) * np.sum((b - b.mean()) ** 2)))
for element in Q:
    for crystal in CELLS:
        r = REF[f"{element}-X/{crystal}"]; v0 = r["min_volume"]; v = v0 * np.array(SCALES); reference = birch_murnaghan(v, v0, r["bulk_modulus_ev_ang3"], r["bulk_deriv"]); line = f"{element} {crystal:8s}"
        for p in POTENTIALS:
            e = [energy(f"elements/{element}_{crystal}_{p}_{x}") for x in SCALES]
            if None in e: line += f" | {p}: {sum(x is not None for x in e)} of 7 finished"; continue
            e = np.array(e); c = np.polyfit(v ** (-2 / 3), e, 3); fine = v0 * np.linspace(.85, 1.15, 60001); f = np.polyval(c, fine ** (-2 / 3)); i = np.argmin(f)
            line += f" | {p}: eps {epsilon(reference, np.polyval(c, v ** (-2 / 3)) - f[i]):.2f} a {100 * ((fine[i] / v0) ** (1 / 3) - 1):+.2f} % (fit residual {1000 * np.abs(np.polyval(c, v ** (-2 / 3)) - e).max():.2f} meV)"
        print(line)
