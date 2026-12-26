#!/usr/bin/env python3
"""new_contractions.py <potential file:entry> <output file> <cores> <basis set> ...: new contractions of the six Ti q12 basis sets of CP2K that belong to GTH-PBE0-q12 (BASIS_MOLOPT_UZH, BASIS_ccGRB_UZH).
Exponents, number of functions and polarisation functions stay. The first functions of s, p, d are natural orbitals of the PBE0 pseudo atom (recontract.py), the others the part of the present set that is
orthogonal to them. Every split between natural orbitals and present functions is tried; printed: energy (meV) lost in Ti, Ti+ (4s1 3d2), Ti2+, Ti3+, Ti4+ and with the uncontracted exponents (limit of the exponents)."""
import itertools, os, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import basis_loss as b, gth_atom as g, recontract as r
DATA = os.path.dirname(b.FILE); CONF = ["4s2 3d2", "4s1 3d2", "3d2", "3d1", ""]
SETS = [("BASIS_MOLOPT_UZH", f"{z}-MOLOPT-PBE0-GTH-q12") for z in ("DZVP", "TZVP", "TZV2P")] + [("BASIS_MOLOPT_UZH", f"{z}-MOLOPT-PBE-GTH-q12") for z in ("DZVP", "TZVP", "TZV2P")] + [("BASIS_ccGRB_UZH", f"ccGRB-{z}-q12") for z in "DTQ"]
def read(file, name):
    """(exponents, {l: contractions}) of the first set and the lines of the further sets"""
    lines = open(f"{DATA}/{file}").read().split("\n"); i = next(k for k, l in enumerate(lines) if l.split()[:1] == ["Ti"] and name in l.split()[1:]); n = int(lines[i + 1])
    h = list(map(int, lines[i + 2].split())); m = h[3]; data = np.array([[float(x) for x in l.split()] for l in lines[i + 3:i + 3 + m]]); sets = {}; k = 1
    for l, c in zip(range(h[1], h[2] + 1), h[4:]): sets[l] = data[:, k:k + c]; k += c
    rest = []; p = i + 3 + m
    for _ in range(n - 1): q = int(lines[p].split()[3]); rest += lines[p:p + 1 + q]; p += 1 + q
    return n, h[0], data[:, 0], sets, rest
def text(name, n, first, a, sets, rest):
    out = [f"Ti {name}", f" {n}", f" {first} {min(sets)} {max(sets)} {len(a)} " + " ".join(str(c.shape[1]) for c in sets.values())]
    return "\n".join(out + [f"{x:24.14f}" + "".join(f"{v:25.14E}" for c in sets.values() for v in c[i]) for i, x in enumerate(a)] + rest) + "\n\n"
def primitives(a, rest, lmax=2): return text("UNCONTRACTED", 1 + len(rest and [l for l in rest if len(l.split()) > 3 and "." not in l]), 1, a, {l: np.eye(len(a)) for l in range(lmax + 1)}, rest)
if __name__ == "__main__":
    path, entry = sys.argv[1].split(":"); pot = g.read_gth(path, "Ti", entry); pool = ThreadPoolExecutor(int(sys.argv[3])); trials = {}; folder = f"/dev/shm/new_contractions_{os.getpid()}"; os.makedirs(folder)
    def loss(name, t):
        f = f"{folder}/{name}"; open(f, "w").write(t); y = g.run(b.contracted(g.deck("Ti_q12", "PBE0", False, CONF, None, pot), t.split()[1], f))
        return np.array([1000 * (q[0] - x[0]) for q, x in zip(y, full)]) if len(y) == 5 and None not in y else np.full(5, np.nan)
    full = g.run(g.deck("Ti_q12", "PBE0", False, CONF, None, pot)); jobs = {}
    for file, name in [x for x in SETS if x[1] in sys.argv[4:]]:
        n, first, a, sets, rest = read(file, name); keep = rest if "ccGRB" in name else []
        jobs[(name, "present")] = text(name, n, first, a, sets, rest); jobs[(name, "exponents")] = primitives(a, [])
        found = [r.orbitals("Ti_q12", pot, c, a) for c in r.CONFINEMENTS]
        for m in itertools.product(*[range(1 if l == 2 else 2 if l == 0 else 1, sets[l].shape[1] + 1) for l in range(3)]):
            new = {}
            for l, old in sets.items():
                if l > 2: new[l] = old; continue
                s = r.overlap(a, l); half = np.linalg.cholesky(s).T; old = old / np.sqrt(np.einsum("ik,ij,jk->k", old, s, old)); atom = np.array([w * c for o in found for state, w in r.STATES[l] for c in o[(l, state)]]).T
                q = np.linalg.svd(half @ atom, full_matrices=False)[0][:, :m[l]]; left = half @ old; left = left - q @ (q.T @ left); u = np.linalg.svd(left, full_matrices=False)[0]
                new[l] = np.linalg.solve(half, np.hstack([q, u[:, :old.shape[1] - m[l]]]))
            jobs[(name, "".join(map(str, m)))] = text(name, n, first, a, new, rest)
    keys = list(jobs); res = {}; best = {}
    for k, y in zip(keys, pool.map(lambda k: loss("_".join(k), jobs[k]), keys)):
        res[k] = y; spread = np.ptp(y); print(f"{k[0]:28s} {k[1]:10s} " + " ".join(f"{x:8.0f}" for x in res[k]) + f"   change {spread:6.0f}", flush=True)
        if k[1] not in ("present", "exponents"): v = np.nanmean(res[k]) + 2 * spread; best[k[0]] = min(best.get(k[0], (1e99, "")), (v if v == v else 1e98, k[1]))
    with open(sys.argv[2], "w") as f:
        for name, (_, m) in best.items(): print("smallest loss + change:", name, m); f.write(jobs[(name, m)])
