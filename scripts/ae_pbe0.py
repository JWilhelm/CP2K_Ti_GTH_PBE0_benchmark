#!/usr/bin/env python3
"""ae_pbe0.py (run in 0211_... on Otus): all-electron PBE0 energies of five lattice constants -> ae_pbe0/<crystal>_r<RI_AO_RATIO>/<scale>, PBE start density in <scale>_start.
The run at scale 1.0 makes the RI basis and the RI-RS grid; the other four read them (RESTART_FILE_NAME), so that all five energies belong to one energy surface."""
import os, re, sys
import crystals as c
O = c.P0 + "/0210_ca_ti_pbe0_pseudopotentials"
MESH = {"TiO2_rutile": (3, 3, 4), "TiO2_anatase": (3, 3, 3), "CaTiO3": (3, 3, 3), "MgTiO3": (2, 2, 2), "TiS2": (4, 4, 3)}
SCALES = (1.0, 0.985, 1.015, 0.97, 1.03)
for a in sys.argv[1:] if __name__ == "__main__" else []:
    x, r = a.rsplit("_r", 1); grid = {"3": 10, "5": 15, "8": 20}[r]
    for s in SCALES:
        d = f"ae_pbe0/{a}/{s}"; c.make(d + "_start", x, "PBE", "ae", mesh=MESH[x], scale=s, bands=False)
        c.make(d, x, "PBE0", "ae", mesh=MESH[x], scale=s, bands=False, restart=f"../{s}_start/run-RESTART.kp")
        t = open(d + "/run.inp").read().replace("RI_AO_RATIO 3", f"RI_AO_RATIO {r}").replace("RS_AO_RATIO 10", f"RS_AO_RATIO {grid}")
        if s != 1.0: t = t.replace("        &RI_RS\n", "        &RI_RS\n          RESTART_FILE_NAME ../1.0/run-HF_RI_RS.restart\n")
        open(d + "/run.inp", "w").write(t)
        if x == "TiS2":     # sulfides need diffuse functions on both atoms (CaS, CaSe in the study of Ca): QZ-DIFFUSE = QZ-AE-RADII + s, p, d
            for q in (d + "_start", d):
                t = open(q + "/run.inp").read(); t = re.sub(r"    BASIS_SET_FILE_NAME .*\n", f"    BASIS_SET_FILE_NAME {O}/ae_diffuse/BASIS_2\n    BASIS_SET_FILE_NAME {O}/ae_diffuse/BASIS\n", t, count=1)
                t = t.replace("QZ-AE-RADII", "QZ-DIFFUSE").replace("EPS_EIGVAL 1.0E-8", "CHOLESKY OFF\n      EPS_EIGVAL 1.0E-6"); open(q + "/run.inp", "w").write(t)
