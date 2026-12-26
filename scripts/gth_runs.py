#!/usr/bin/env python3
"""gth_runs.py <list file> <crystal>:<basis>:<Ti potential>[:gap|:lattice|:pbe|:all] ... (run in 0211_... on Otus): GTH runs gth/<crystal>/<basis>_<potential>/, one chain per argument in <list file>.
gap: gap_PBE, gap_PBE0 (meshes of crystals.py, as the all-electron gaps in 0210_.../ae); lattice: PBE0 energies at five lattice constants with the meshes of ae_pbe0.py; <scale>_start = PBE energy; pbe: only these, every run a line of its own.
The run at 1.0 makes RI basis and RI-RS grid, the others read them. Basis: large (single Gaussians, limit), DZVP, TZVP, TZV2P (= -MOLOPT-PBE0-GTH), TZV2P-PBE, TZV2P-SR, aug-TZVP (tier 1), aug-TZVP-tier-2, ccGRB-D/T/Q; "new-" in front: new Ti contraction (BASIS_NEW); "opt-": Ti set optimised on molecules for this potential (BASIS_OPT_<potential>, names OPT-...).
Ca: the potential of cp2k/cp2k#7433 (GTH-FINAL-PBE0-q10), all other atoms GTH-PBE0 of CP2K."""
import os, re, sys
import crystals as c
from ae_pbe0 import MESH, SCALES
here = os.getcwd(); O = c.P0 + "/0210_ca_ti_pbe0_pseudopotentials"; Q = c.ELECTRONS
FAMILY = {"DZVP": ("DZVP-MOLOPT-PBE0-GTH-q{}", "BASIS_MOLOPT_UZH"), "TZVP": ("TZVP-MOLOPT-PBE0-GTH-q{}", "BASIS_MOLOPT_UZH"), "TZV2P": ("TZV2P-MOLOPT-PBE0-GTH-q{}", "BASIS_MOLOPT_UZH"), "TZV2P-PBE": ("TZV2P-MOLOPT-PBE-GTH-q{}", "BASIS_MOLOPT_UZH"),
          "TZV2P-SR": ("TZV2P-MOLOPT-SR-GTH-q{}", "BASIS_MOLOPT_UCL"), "aug-TZVP": ("aug-TZVP-MOLOPT-GTH-q{}-tier-1", "BASIS_AUG_MOLOPT_GTH"), "aug-TZVP-tier-2": ("aug-TZVP-MOLOPT-GTH-q{}-tier-2", "BASIS_AUG_MOLOPT_GTH"), "ccGRB-D": ("ccGRB-D-q{}", "BASIS_ccGRB_UZH"), "ccGRB-T": ("ccGRB-T-q{}", "BASIS_ccGRB_UZH"), "ccGRB-Q": ("ccGRB-Q-q{}", "BASIS_ccGRB_UZH")}
POTENTIAL = {"old": "GTH-PBE0-q12", "GTH-PBE": "GTH-PBE-q12"}      # others: entry GTH-<label> of POTENTIAL_NEW
def ti_potential(p): return (f"{here}/POTENTIAL_NEW", f"GTH-{p}") if p not in POTENTIAL else ("POTENTIAL_UZH", POTENTIAL[p])
def write(d, x, functional, basis, p, **kw):
    c.make(d, x, functional, "gth", {"Ca": (0, "GTH-FINAL-PBE0-q10"), "Ti": ti_potential(p)}, **kw); t = open(d + "/run.inp").read(); new = basis[:4] in ("new-", "opt-"); b = basis[4:] if new else basis
    def kind(m):
        e, q = m[1], Q[m[1]]
        if b == "large": name = "large"
        elif new and e == "Ti": name = basis[:4].upper() + FAMILY[b][0].format(12)
        elif b == "TZV2P-SR" and e != "Ti": name = f"TZV2P-MOLOPT-PBE-GTH-q{q}"      # the SR family has transition metals only
        else: name = FAMILY[b][0].format(q)
        return f"&KIND {e}\n      ELEMENT {e}\n      BASIS_SET {name}\n"
    t = re.sub(r"&KIND (\w+)\n      ELEMENT \w+\n      BASIS_SET \S+\n", kind, t)
    files = [f"{O}/BASIS_LIMIT"] if b == "large" else [FAMILY[b][1]] + ([f"{here}/BASIS_" + ("NEW" if basis[0] == "n" else "OPT_" + p.replace("_", ""))] if new else []) + (["BASIS_MOLOPT_UZH"] if b == "TZV2P-SR" else [])
    t = re.sub(r"(    BASIS_SET_FILE_NAME .*\n)+", "".join(f"    BASIS_SET_FILE_NAME {f}\n" for f in files), t, count=1)
    t = re.sub(r"    POTENTIAL_FILE_NAME .*\n", f"    POTENTIAL_FILE_NAME {O}/POTENTIAL_FINAL\n    POTENTIAL_FILE_NAME POTENTIAL_UZH\n" + (f"    POTENTIAL_FILE_NAME {here}/POTENTIAL_NEW\n" if p not in POTENTIAL else ""), t, count=1)

    if b == "large": t = t.replace(" CUTOFF 800", " CUTOFF 1200").replace("EPS_EIGVAL 1.0E-9", "CHOLESKY OFF\n      EPS_EIGVAL 1.0E-7")
    return t
def put(d, t): open(d + "/run.inp", "w").write(t)
if __name__ == "__main__":
    chains = []
    for a in sys.argv[2:]:
        x, b, p, what = (a.split(":") + ["all"])[:4]; root = f"gth/{x}/{b}_{p}"; chain = []
        if what in ("gap", "all"):
            put(f"{root}/gap_PBE", write(f"{root}/gap_PBE", x, "PBE", b, p)); put(f"{root}/gap_PBE0", write(f"{root}/gap_PBE0", x, "PBE0", b, p, restart="../gap_PBE/run-RESTART.kp")); chain += [f"{root}/gap_PBE", f"{root}/gap_PBE0"]
        if what in ("lattice", "all"):
            for s in SCALES:
                put(f"{root}/{s}_start", write(f"{root}/{s}_start", x, "PBE", b, p, mesh=MESH[x], scale=s, bands=False))
                t = write(f"{root}/{s}", x, "PBE0", b, p, mesh=MESH[x], scale=s, bands=False, restart=f"../{s}_start/run-RESTART.kp")
                if s != 1.0: t = t.replace("        &RI_RS\n", "        &RI_RS\n          RESTART_FILE_NAME ../1.0/run-HF_RI_RS.restart\n")
                put(f"{root}/{s}", t); chain += [f"{root}/{s}_start", f"{root}/{s}"]
        if what == "pbe":
            for s in SCALES: put(f"{root}/{s}_start", write(f"{root}/{s}_start", x, "PBE", b, p, mesh=MESH[x], scale=s, bands=False)); chains.append(f"{root}/{s}_start")
        else: chains.append(" ".join(chain))
    open(sys.argv[1], "w").write("\n".join(chains) + "\n"); print(len(chains), "chains", sum(len(x.split()) for x in chains), "runs")
