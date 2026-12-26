#!/usr/bin/env python3
"""figure_basis_sets.py <output.png> <augmented basis set in crystals.csv> <its tier>: errors against all-electron PBE0 (crystals.csv of results.py). (a) lattice constants, TZVP- and TZV2P-MOLOPT-PBE0-GTH, old and new Ti pseudopotential and
basis set, mean absolute error of five crystals (points: single crystals); (b) band gaps with aug-TZVP-MOLOPT-GTH (not changed), old and new Ti pseudopotential, every crystal"""
import csv, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "axes.linewidth": 0.8, "axes.axisbelow": True, "mathtext.fontset": "dejavusans"})
v = {(r["crystal"], r["quantity"], r["basis set"], r["Ti potential"]): float(r["error (mA or meV)"]) for r in csv.DictReader(open("crystals.csv")) if r["functional"] == "PBE0" and r["error (mA or meV)"]}
T = {"TiO2_rutile": "TiO$_2$\nrutile", "TiO2_anatase": "TiO$_2$\nanatase", "CaTiO3": "CaTiO$_3$", "MgTiO3": "MgTiO$_3$", "TiS2": "TiS$_2$"}; RED, ORANGE, BLUE = "#c1272d", "#eda100", "#0072b2"
fig, ax = plt.subplots(1, 2, figsize=(9.6, 4.4), constrained_layout=True); a, b = ax
for i, (new, p, c, n) in enumerate((("", "old", RED, "old pseudopotential, old basis set"), ("", "aug_10", ORANGE, "new pseudopotential, old basis set"), ("new-", "aug_10", BLUE, "new pseudopotential, new basis set"))):
    for k, s in enumerate(("TZVP", "TZV2P")):
        e = [abs(v[x, "lattice constant", new + s, p]) for x in T]; x = k + 0.27 * (i - 1); print("lattice", s, n, round(sum(e) / 5, 1))
        a.bar(x, sum(e) / 5, 0.25, color=c, edgecolor="black", linewidth=0.5, label=n if k == 0 else None); a.plot([x + 0.035 * (j - 2) for j in range(5)], e, "o", ms=3, mfc="white", mec="black", mew=0.7, zorder=3)
a.set_ylim(0, 100); a.yaxis.set_major_locator(MultipleLocator(20)); a.set_xticks((0, 1)); a.set_xticklabels(("TZVP-MOLOPT-\nPBE0-GTH", "TZV2P-MOLOPT-\nPBE0-GTH")); a.set_ylabel("Mean absolute error of lattice constant (mÅ)")
for i, (p, c, n) in enumerate((("old", RED, "old pseudopotential"), ("aug_10", BLUE, "new pseudopotential"))):
    e = [v[x, "band gap", sys.argv[2], p] for x in T]; print("gap", n, e, round(sum(map(abs, e)) / 5, 1)); b.bar([k + 0.38 * (i - 0.5) for k in range(5)], e, 0.36, color=c, edgecolor="black", linewidth=0.5, label=n)
b.set_ylim(-100, 60); b.yaxis.set_major_locator(MultipleLocator(20)); b.axhline(0, color="black", lw=0.8); b.set_xticks(range(5)); b.set_xticklabels(T.values()); b.set_ylabel("Error of band gap (meV)"); b.set_title(f"aug-TZVP-MOLOPT-GTH, tier {sys.argv[3]}", fontsize=11); a.set_title("MOLOPT basis sets for PBE0", fontsize=11)
for x, l in zip(ax, "ab"):
    x.grid(True, color="0.85", linewidth=0.5); x.tick_params(direction="in", top=True, right=True); x.text(0.02, 0.97, f"({l})", transform=x.transAxes, va="top", ha="left", bbox=dict(facecolor="white", edgecolor="none", pad=1))
    x.legend(loc="upper right", fontsize=9, frameon=True, fancybox=False, edgecolor="black", facecolor="white", framealpha=1)
fig.savefig(sys.argv[1], dpi=200)
