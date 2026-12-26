#!/usr/bin/env python3
"""figure_basis_sets.py <output.png>: the MOLOPT-PBE0-GTH basis sets of Ti, old against new; mean absolute error of the PBE0 lattice constants and band gaps of five Ti crystals (points: single crystals), from crystals.csv of results.py"""
import csv, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "axes.linewidth": 0.8, "axes.axisbelow": True, "mathtext.fontset": "dejavusans"})
v = {}
for r in csv.DictReader(open("crystals.csv")):
    if r["functional"] == "PBE0": v.setdefault((r["quantity"], r["basis set"], r["Ti potential"]), []).append(abs(float(r["error (mA or meV)"])))
SETS = ("DZVP", "TZVP", "TZV2P")
BARS = (("", "old", "#c1272d", "old pseudopotential, old basis set"), ("", "aug_10", "#eda100", "new pseudopotential, old basis set"), ("new-", "aug_10", "#0072b2", "new pseudopotential, new basis set"))
fig, ax = plt.subplots(1, 2, figsize=(9, 4.4), constrained_layout=True)
for col, (q, ylabel, major) in enumerate((("lattice constant", "Mean absolute error of lattice constant (mÅ)", 10), ("band gap", "Mean absolute error of band gap (meV)", 50))):
    a = ax[col]; top = 0
    for i, (new, p, c, n) in enumerate(BARS):
        for k, b in enumerate(SETS):
            e = v[q, new + b, p]; assert len(e) == 5, (q, b, p, len(e)); x = k + 0.27 * (i - 1); top = max(top, *e); print(f"{q:17s} {b:6s} {n:36s} {sum(e) / 5:6.1f}  {e}")
            a.bar(x, sum(e) / 5, 0.25, color=c, edgecolor="black", linewidth=0.5, label=n if k == 0 else None); a.plot([x] * 5, e, "o", ms=3, mfc="white", mec="black", mew=0.7, zorder=3)
    a.set_ylim(0, 1.12 * top); a.yaxis.set_major_locator(MultipleLocator(major)); a.set_xticks(range(3)); a.set_xticklabels(SETS); a.set_xlabel("Basis set (…-MOLOPT-PBE0-GTH)"); a.set_ylabel(ylabel)
    a.grid(True, color="0.85", linewidth=0.5); a.tick_params(direction="in", top=True, right=True)
    a.text(0.02, 0.97, f"({'ab'[col]})", transform=a.transAxes, va="top", ha="left", bbox=dict(facecolor="white", edgecolor="none", pad=1))
fig.legend(*ax[0].get_legend_handles_labels(), loc="outside upper center", ncols=3, fontsize=9, frameon=True, fancybox=False, edgecolor="black", facecolor="white", framealpha=1)
fig.savefig(sys.argv[1], dpi=200)
