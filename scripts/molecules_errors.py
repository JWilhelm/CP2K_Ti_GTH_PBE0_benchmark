#!/usr/bin/env python3
"""molecules_errors.py: molecules of the UZH protocol with PBE0 (molecules_mixed.py): metal-ligand distance, harmonic frequency of the symmetric metal-ligand stretch (relative error from the curvature)
and HOMO-LUMO gap, errors of the GTH potentials against the scalar-relativistic all-electron (X2C) calculation -> molecules.csv"""
import csv, json, os
import numpy as np
M = "TiH4 TiF4 TiCl4 TiF3 TiO TiO2 TiS2 TiCO4".split()
H = ("X2C", "published", "GTH-PBE", "loss_20", "aug_10"); rows = []; O = "/scratch/.../mixed"
def properties(m, h):
    f = f"molecules/mixed/{m}_{h}.json"; f = f if os.path.exists(f) or m == "TiO" else f"{O}/{m}_{h}.json"      # X2C, published, GTH-PBE from the first study, except TiO
    if not os.path.exists(f): return None
    j = json.load(open(f)); x = np.array(sorted(map(float, j["energies"]))); e = np.array([j["energies"][k] for k in sorted(j["energies"], key=float)]); c = np.polyfit(x, e, 6)
    t = np.linspace(-.08, .08, 160001); i = int(np.argmin(np.polyval(c, t))); assert 0 < i < len(t) - 1, f; noise = 27211.386 * np.abs(np.polyval(c, x) - e).max()
    return j["reference_distance"] + t[i], float(np.polyval(np.polyder(c, 2), t[i])), 27211.386 * j["gap_ha"], noise
for m in M:
    r = properties(m, "X2C")
    if not r: print(m, "reference not finished"); continue
    line = f"{m:6s} {r[0]:.4f} A gap {r[2] / 1000:.3f} eV"
    for h in H[1:]:
        p = properties(m, h)
        if not p: line += f" | {h} -"; continue
        d = (1000 * (p[0] - r[0]), 100 * (np.sqrt(p[1] / r[1]) - 1), p[2] - r[2]); line += f" | {h} {d[0]:+.1f} mA {d[1]:+.2f} % {d[2]:+.0f} meV ({p[3]:.2f})"
        rows += [(q, m, h, ref, v) for q, ref, v in zip(("bond length (mA)", "stretching frequency (%)", "HOMO-LUMO gap (meV)"), (f"{r[0]:.4f} A", "", f"{r[2] / 1000:.3f} eV"), d)]
    print(line)
for q in ("bond length (mA)", "stretching frequency (%)", "HOMO-LUMO gap (meV)"):
    for e in ("Ti",):
        for h in H[1:]:
            d = [r[4] for r in rows if r[0] == q and r[2] == h and r[1][:2] == e]
            if d: print(f"{q:25s} {e} {h:17s} N={len(d)} mean abs. {np.mean(np.abs(d)):.2f} largest {max(d, key=abs):+.2f}")
csv.writer(open("molecules.csv", "w")).writerows([("quantity", "molecule", "potential", "all-electron", "error")] + rows)
