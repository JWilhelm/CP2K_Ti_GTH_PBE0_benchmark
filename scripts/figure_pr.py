#!/usr/bin/env python3
"""figure_pr.py <output.png>: PBE0 lattice constants and band gaps of the five Ti crystals, error against all-electron, old and new Ti data, two basis sets (crystals.csv of results.py)"""
import csv, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "axes.linewidth": 0.8, "axes.axisbelow": True, "mathtext.fontset": "dejavusans"})
v = {(r["crystal"], r["quantity"], r["basis set"], r["Ti potential"]): r["error (mA or meV)"] for r in csv.DictReader(open("crystals.csv")) if r["functional"] == "PBE0"}
T = {"TiO2_rutile": "TiO$_2$\nrutile", "TiO2_anatase": "TiO$_2$\nanatase", "CaTiO3": "CaTiO$_3$", "MgTiO3": "MgTiO$_3$", "TiS2": "TiS$_2$"}
fig, ax = plt.subplots(2, 2, figsize=(9, 7), constrained_layout=True, sharex=True)
for row, (old, new, title) in enumerate((("TZV2P", "new-TZV2P", "TZV2P-MOLOPT-PBE0-GTH"), ("aug-TZVP", "aug-TZVP", "aug-TZVP-MOLOPT-GTH"))):
    for col, (q, ylabel, limits, step) in enumerate((("lattice constant", "Error of lattice constant (mÅ)", (-20, 50), 10), ("band gap", "Error of band gap (meV)", (-100, 80), 20))):
        a = ax[row, col]
        for i, (b, p, c, n) in enumerate(((old, "old", "#c1272d", "before"), (new, "aug_10", "#0072b2", "this pull request"))):
            y = [float(v[x, q, b, p]) for x in T]; assert limits[0] < min(y) and max(y) < limits[1]
            a.bar([k + 0.38 * (i - 0.5) for k in range(5)], y, 0.36, color=c, edgecolor="black", linewidth=0.5, label=n)
        a.set_ylim(*limits); a.yaxis.set_major_locator(MultipleLocator(step)); a.axhline(0, color="black", lw=0.8); a.set_xticks(range(5)); a.set_xticklabels(T.values()); a.set_ylabel(ylabel)
        a.grid(True, color="0.85", linewidth=0.5); a.tick_params(direction="in", top=True, right=True, labelbottom=True); a.set_title(title, fontsize=11)
        a.text(0.02, 0.97, f"({'abcd'[2 * row + col]})", transform=a.transAxes, va="top", ha="left", bbox=dict(facecolor="white", edgecolor="none", pad=1))
ax[0, 1].legend(loc="upper right", frameon=True, fancybox=False, edgecolor="black", facecolor="white", framealpha=1)
fig.savefig(sys.argv[1], dpi=200)
