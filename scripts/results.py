#!/usr/bin/env python3
"""results.py (run in 0211_...): lattice constants (minimum of a cubic polynomial through five energies) and band gaps of the five Ti crystals, errors against all-electron -> crystals.csv
all-electron: ae_pbe0/<crystal>_r3_eps12 (lattice constants), ae_pbe0/gap/<crystal> (band gaps); GTH: gth/<crystal>/<basis>_<potential>. Both functionals, every crystal, basis set and potential; what is not finished is listed as missing."""
import csv, glob, os, sys
import numpy as np
sys.path.insert(0, "../0210_ca_ti_pbe0_pseudopotentials")
from eos import S, energy, minimum
from parse_bs import band_gaps
A0 = {"TiO2_rutile": 4.593, "TiO2_anatase": 3.785, "CaTiO3": 3.84, "MgTiO3": 5.055, "TiS2": 3.407}      # the scale 1.0 of the runs
def lattice(root, functional):
    e = [energy(f"{root}/{s}{'_start' if functional == 'PBE' else ''}/run.out") for s in S]
    if None in e: return None
    a, _, off, _ = minimum(e); return a, off
def gap(f):
    try: t = open(os.path.dirname(f) + "/run.out", errors="replace").read()
    except OSError: return None
    if "PROGRAM ENDED" not in t or "SCF run NOT converged" in t: return None
    g = band_gaps(f); return g["path"][0] if "path" in g else next(iter(g.values()))[0]
rows = []
for x in A0:
    ref = {(q, f): (lattice(f"ae_pbe0/{x}_r3_eps12", f) if q == "a" else gap(f"ae_pbe0/gap/{x}/{f}/run.bs")) for q in "ag" for f in ("PBE", "PBE0")}
    for f in ("PBE", "PBE0"): print(f"{x:13s} all-electron {f:4s} lattice constant {'-' if ref['a', f] is None else '%+.3f %% (off the cubic %.2f meV)' % ref['a', f]}  gap {'-' if ref['g', f] is None else '%.4f eV' % ref['g', f]}")
    for d in sorted(glob.glob(f"gth/{x}/*")):
        b, p = os.path.basename(d).split("_", 1); coarse = os.path.isdir(d + "_r3"); p = p.replace("old_r3", "old")      # TiS2 and anatase, old potential: lattice constants from <name>_r3 (RI/RS 3/8 as everywhere)
        for f in ("PBE", "PBE0"):
            a, g = None if coarse else lattice(d, f), gap(f"{d}/gap_{f}/run.bs")
            if a: rows.append((x, f, "lattice constant", b, p, f"{a[0]:+.3f}", f"{ref['a', f][0]:+.3f}" if ref["a", f] else "", f"{a[0] - ref['a', f][0]:+.3f}" if ref["a", f] else "", f"{10 * A0[x] * (a[0] - ref['a', f][0]):+.1f}" if ref["a", f] else "", f"{a[1]:.2f}"))
            if g is not None: rows.append((x, f, "band gap", b, p, f"{g:.4f}", f"{ref['g', f]:.4f}" if ref["g", f] is not None else "", "", f"{1000 * (g - ref['g', f]):+.0f}" if ref["g", f] is not None else "", ""))
csv.writer(open("crystals.csv", "w")).writerows([("crystal", "functional", "quantity", "basis set", "Ti potential", "value (% of a relative to experiment, or eV)", "all-electron", "error (%)", "error (mA or meV)", "largest distance from the cubic polynomial (meV)")] + rows)
for q in ("lattice constant", "band gap"):
    for f in ("PBE", "PBE0"):
        k = sorted({(r[3], r[4]) for r in rows if r[1] == f and r[2] == q})
        if k: print(f"\n{q} {f}, error in {'%' if q[0] == 'l' else 'meV'}\n{'':28s}" + "".join(f"{x:>14s}" for x in A0))
        for b, p in k:
            v = {r[0]: r[7] if q[0] == "l" else r[8] for r in rows if r[1:5] == (f, q, b, p)}; print(f"{b + ' ' + p:28s}" + "".join(f"{v.get(x) or '-':>14s}" for x in A0))
