#!/usr/bin/env python3
"""figure_pr.py <old basis> <new basis> <output.png>: PBE0 lattice constants and band gaps of the five Ti crystals, error against all-electron, old and new Ti data (crystals.csv of results.py)"""
import csv, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "axes.linewidth": 0.8, "axes.axisbelow": True, "mathtext.fontset": "dejavusans"})
old, new, out = sys.argv[1:]
v = {(r["crystal"], r["quantity"], r["basis set"], r["Ti potential"]): r["error (mA or meV)"] for r in csv.DictReader(open("crystals.csv")) if r["functional"] == "PBE0"}
T = {"TiO2_rutile": "TiO$_2$\nrutile", "TiO2_anatase": "TiO$_2$\nanatase", "CaTiO3": "CaTiO$_3$", "MgTiO3": "MgTiO$_3$", "TiS2": "TiS$_2$"}
fig, ax = plt.subplots(1, 2, figsize=(9, 3.9), constrained_layout=True)
for a, letter, q, ylabel, steps in ((ax[0], "a", "lattice constant", "Error of the PBE0 lattice constant (mÅ)", (1, 2, 5, 10, 20)), (ax[1], "b", "band gap", "Error of the PBE0 band gap (meV)", (5, 10, 20, 50, 100))):
    bars = [[float(v[x, q, b, p]) for x in T] for b, p in ((old, "old"), (new, "aug_10"))]
    for i, (y, c, n) in enumerate(zip(bars, ("#c1272d", "#0072b2"), ("old Ti data", "new Ti data"))):
        a.bar([k + 0.38 * (i - 0.5) for k in range(5)], y, 0.36, color=c, edgecolor="black", linewidth=0.5, label=n)
    lo, hi = min(0, *bars[0], *bars[1]), max(0, *bars[0], *bars[1]); r = hi - lo; a.set_ylim(lo - 0.12 * r, hi + 0.35 * r); a.yaxis.set_major_locator(MultipleLocator(next((s for s in steps if r / s < 7), steps[-1])))
    a.axhline(0, color="black", lw=0.8); a.set_xticks(range(5)); a.set_xticklabels(T.values()); a.set_ylabel(ylabel); a.grid(True, color="0.85", linewidth=0.5); a.tick_params(direction="in", top=True, right=True)
    a.text(0.02, 0.97, f"({letter})", transform=a.transAxes, va="top", ha="left", bbox=dict(facecolor="white", edgecolor="none", pad=1))
ax[0].legend(loc="upper right", frameon=True, fancybox=False, edgecolor="black", facecolor="white", framealpha=1)
fig.savefig(out, dpi=200)
