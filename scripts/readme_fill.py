#!/usr/bin/env python3
"""readme_fill.py: writes the tables into benchmark_repository/README.md"""
f = "benchmark_repository/README.md"; r = open(f).read()
def put(k, v):
    global r
    if k in r: r = r.replace(k, v.strip(), 1)
put("LATTICE_TABLE", open("lattice_table.md").read())
put("CUTOFF_TABLE", """### Plane-wave cutoff

`crystals/plane_wave_cutoff`: PBE lattice constant of CaTiO₃ with TZV2P-MOLOPT-PBE0-GTH, relative to 3.84 Å, in %. The old and the new pseudopotential need the same cutoff.

| CUTOFF (Ry) | 300 | 400 | 500 | 600 | 800 | 1200 |
|---|---|---|---|---|---|---|
| old | 1.70 | 1.77 | 1.75 | 1.74 | 1.74 | 1.74 |
| new | 1.10 | 1.31 | 1.23 | 1.22 | CUT8 | CUT12 |""")
put("NOT_FAVOURABLE", """- PBE0 band gaps with TZV2P-MOLOPT-PBE0-GTH: about as accurate as before (mean absolute error 17 meV, before 23 meV); larger errors for TiS₂ (+30 meV, before -23 meV).
- Ti in the diamond structure: ε = 0.30, with `GTH-PBE` 0.09 (old pseudopotential 0.74).
- TiF₃ molecule: HOMO-LUMO gap 101 meV too large, with `GTH-PBE` 99 meV, with the old pseudopotential 88 meV. TiF₄, TiCl₄, TiH₄ and TiS₂ have larger gap errors than with `GTH-PBE` (by 3 to 10 meV), but the bonds of all eight molecules are more accurate.
- DZVP-MOLOPT-PBE0-GTH and ccGRB-D: with the new pseudopotential, the old contraction gives a smaller mean error of the lattice constants than the new one (0.34 and 0.18 % against 0.45 and 0.28 %). The old contractions make the lattice constants too small and the small basis sets make them too large; the two errors partly cancel. The new contractions of all six sets are made in the same way, so that the errors decrease from DZVP to TZV2P and from ccGRB-D to ccGRB-Q.
- aug-TZVP-MOLOPT-GTH for TiS₂: error of the PBE lattice constant -0.30 % (old pseudopotential -0.29 %).""")
open(f, "w").write(r)
