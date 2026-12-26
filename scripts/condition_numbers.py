#!/usr/bin/env python3
"""condition_numbers.py <crystal> <CP2K data folder>: condition number of the overlap matrix (normalised functions, Gamma point) with the present and the new Ti contractions; the other atoms have the same family (PySCF)"""
import re, sys
import numpy as np
from pyscf.gto import mole
from pyscf.gto.basis import parse_cp2k
from pyscf.pbc import gto
import crystals as c
x, D = sys.argv[1:]; cell_vectors, atoms, _, _ = c.CRYSTALS[x] if hasattr(c, "CRYSTALS") else c.STRUCTURES[x]
Q = c.ELECTRONS
def entry(path, name):
    b = next(b for b in re.split(r"\n(?=\s*[A-Z][a-z]?\s+\S)", "\n" + open(path).read()) if name in b.split("\n")[0].split()); return "\n".join(l for l in b.split("\n") if l.strip() and not l.startswith("#"))
F = {"DZVP-MOLOPT-PBE0-GTH": "BASIS_MOLOPT_UZH", "TZVP-MOLOPT-PBE0-GTH": "BASIS_MOLOPT_UZH", "TZV2P-MOLOPT-PBE0-GTH": "BASIS_MOLOPT_UZH", "TZV2P-MOLOPT-PBE-GTH": "BASIS_MOLOPT_UZH", "ccGRB-D": "BASIS_ccGRB_UZH", "ccGRB-T": "BASIS_ccGRB_UZH", "ccGRB-Q": "BASIS_ccGRB_UZH", "aug-TZVP-MOLOPT-GTH": "BASIS_AUG_MOLOPT_GTH"}
for f, file in F.items():
    line = f"{x} {f:24s}"
    for new in (False, True):
        if new and not ("PBE0" in f or "ccGRB" in f): continue
        basis = {}
        for e in {a[0] for a in atoms}:
            n = f"{f}-q{Q[e]}" + ("-tier-1" if "aug" in f else ""); basis[e] = parse_cp2k.parse(entry(f"{'BASIS_NEW' if new and e == 'Ti' else D + '/' + file}", ("NEW-" if new and e == "Ti" else "") + n))
        m = gto.Cell(); m.a = np.array(cell_vectors); m.unit = "A"; r = [(a[0], np.dot(a[1:4], m.a)) for a in atoms]; m.atom = r; m.basis = basis; m.pseudo = {e: "gth-pbe" for e in basis}; m.verbose = 0; m.precision = 1e-12
        m.build(); s = m.pbc_intor("int1e_ovlp", hermi=1); d = np.diag(s) ** -.5; w = np.linalg.eigvalsh(s * d[:, None] * d); line += f"  {'new' if new else 'present'}: {len(w)} functions, condition number {w[-1] / w[0]:.1e}"
    print(line, flush=True)
