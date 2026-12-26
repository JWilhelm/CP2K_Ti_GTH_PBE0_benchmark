#!/usr/bin/env python3
"""basis_loss.py <variant> <functional> <label=file:entry>...: error of the published contracted basis sets in the pseudo atom, i.e. eigenvalues and total energies
with aug-DZVP-/aug-TZVP-MOLOPT-GTH tier 1 minus those in the large even-tempered basis, for the same potential (meV)"""
import re, sys
from concurrent.futures import ThreadPoolExecutor
import gth_atom as g
FILE = "/scratch/.../BASIS_AUG_MOLOPT_GTH"
def contracted(text, name, file=FILE):
    return re.sub(r"    BASIS_TYPE GEOMETRICAL_GTO\n.*?(    GRID_POINTS)", f"    BASIS_TYPE CONTRACTED_GTO\n    BASIS_SET_FILE_NAME {file}\n    BASIS_SET {name}\n\\1", text, flags=re.S)
def loss(variant, functional, potential, configurations, name, confinement=None, file=FILE):
    t = g.deck(variant, functional, False, configurations, confinement, potential); return g.run(t), g.run(contracted(t, name, file))
if __name__ == "__main__":
    variant, functional = sys.argv[1:3]; e, q = variant.split("_"); conf = {"Ca": ["4s2", ""], "Ti": ["4s2 3d2", ""]}[e]
    jobs = [(a.split("=")[0], b, a.split("=")[1].split(":")) for a in sys.argv[3:] for b in ("aug-DZVP", "aug-TZVP")]
    def one(j): return loss(variant, functional, g.read_gth(j[2][0], e, j[2][1]), conf, f"{j[1]}-MOLOPT-GTH-{q}-tier-1")
    with ThreadPoolExecutor(6) as ex:
        for (l, b, _), (full, small) in zip(jobs, ex.map(one, jobs)):
            for c, x, y in zip(conf, full, small):
                if x is None or y is None: print(l, b, c or "ion", "not converged"); continue
                print(f"{l:12s} {b} {c or 'ion':8s} total {1000 * (y[0] - x[0]):7.1f} | " + " ".join(f"{'spdf'[k[0]]}{k[1]} {1000 * (y[1][k][1] - x[1][k][1]):+.0f}" for k in sorted(x[1]) if k in y[1] and x[1][k][1] < 1))
