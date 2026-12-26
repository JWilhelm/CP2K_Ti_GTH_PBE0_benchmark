#!/usr/bin/env python3
"""recontract.py <variant> <potential file> <entry> <output file> <numbers>: the published aug-DZVP- and aug-TZVP-MOLOPT-GTH tier 1 basis sets with contractions that match a new pseudopotential.
Exponents and number of functions stay. <numbers>, e.g. 332,433: natural orbitals of the pseudo atom for s, p, d in aug-DZVP and in aug-TZVP (average over the configurations and
confinements below, PBE0, in the same primitives). The other functions are the part of the published set that is orthogonal to the natural orbitals (largest singular values first)."""
import os, re, sys, tempfile
import numpy as np
import gth_atom as g, basis_loss
CONFIGURATIONS = {"Ca": ["4s2", "4s1 3d1", "4s1 4p1", "3d1", ""], "Ti": ["4s2 3d2", "4s1 4p1 3d2", "3d2", "3d1", ""]}
CONFINEMENTS = ("free", "r5", "r3.5")
STATES = {0: ((1, 1.0), (2, 0.7)), 1: ((1, 1.0), (2, 0.5)), 2: ((1, 1.0),)}     # (state, weight): semicore, valence or lowest empty level
def read_basis(name, element):
    lines = open(basis_loss.FILE).read().split("\n"); i = next(k for k, l in enumerate(lines) if l.split()[:1] == [element] and name in l.split()[1:])
    n, lmin, lmax, m, *per_l = map(int, lines[i + 2].split()); data = np.array([[float(x) for x in l.split()] for l in lines[i + 3:i + 3 + m]]); sets = {}; k = 1
    for l, c in zip(range(lmin, lmax + 1), per_l): sets[l] = data[:, k:k + c]; k += c
    return data[:, 0], sets
def orbitals(variant, potential, confinement, exponents):
    """{(l, state): [coefficients for normalised primitives, one vector per configuration]}"""
    t = g.deck(variant, "PBE0", False, CONFIGURATIONS[variant[:2]], g.CONFINEMENT[confinement], potential); ex = " ".join(f"{x:.6f}" for x in exponents)
    t = re.sub(r"    BASIS_TYPE GEOMETRICAL_GTO\n.*?(    GRID_POINTS)", f"    BASIS_TYPE GAUSSIAN\n    NUM_GTO {(str(len(exponents)) + chr(32)) * 4}\n" + "".join(f"    {q}_EXPONENTS {ex}\n" for q in "SPDF") + r"\1", t, flags=re.S)
    t = re.sub(r"CALCULATE_STATES.*", "CALCULATE_STATES 3 3 2 1", t).replace("  &POTENTIAL\n", "  &PRINT\n    &ORBITALS\n    &END ORBITALS\n  &END PRINT\n  &POTENTIAL\n")
    keep = tempfile.mktemp(dir="/dev/shm", prefix="recontract_"); g.run(t, keep); out = open(keep + ".out").read(); os.remove(keep + ".out"); os.remove(keep + ".inp")
    found = {}
    for l, state, c in re.findall(r"ORBITAL\s+L = (\d)\s+State =\s+(\d+)\s*\n((?:\s+-?[\d.]+E[+-]\d+\s*\n)+)", out):
        l = int(l); c = np.array([float(x) for x in c.split()]) / exponents ** ((2 * l + 3) / 4); found.setdefault((l, int(state)), []).append(c / np.sqrt(c @ overlap(exponents, l) @ c))
    return found
def overlap(a, l): return (2 * np.sqrt(np.outer(a, a)) / np.add.outer(a, a)) ** (l + 1.5)
def recontract(variant, potential, name, numbers):
    a, sets = read_basis(name, variant[:2]); new = {}; found = [orbitals(variant, potential, c, a) for c in CONFINEMENTS]
    for l, old in sets.items():
        n = old.shape[1]; s = overlap(a, l); old = old / np.sqrt(np.einsum("ik,ij,jk->k", old, s, old)); half = np.linalg.cholesky(s).T
        if l > 2: new[l] = old; continue
        m = int(numbers[l]); atom = np.array([w * c for o in found for state, w in STATES[l] for c in o[(l, state)]]).T
        q, weight, _ = np.linalg.svd(half @ atom, full_matrices=False); q = q[:, :m]; rest = half @ old; rest = rest - q @ (q.T @ rest); u, sv, _ = np.linalg.svd(rest, full_matrices=False)
        print(name, "spd"[l], "natural orbitals", m, "of", n, np.round(weight / weight[0], 3), "| published rest", np.round(sv, 3)); new[l] = np.linalg.solve(half, np.hstack([q, u[:, :n - m]]))
    return a, new
def write(f, element, name, a, sets):
    f.write(f"{element} {name}\n1\n2 {min(sets)} {max(sets)} {len(a)} " + " ".join(str(c.shape[1]) for c in sets.values()) + "\n")
    for i, x in enumerate(a): f.write(f"{x:12.6f} " + " ".join(f"{v:12.8f}" for c in sets.values() for v in c[i]) + "\n")
    f.write("\n")
if __name__ == "__main__":
    variant, path, entry, output, numbers = sys.argv[1:6]; numbers = numbers.split(","); element, q = variant.split("_"); potential = g.read_gth(path, element, entry)
    with open(output, "w") as f:
        for b, m in zip(("aug-DZVP", "aug-TZVP"), numbers): write(f, element, f"{b}-REV-{q}", *recontract(variant, potential, f"{b}-MOLOPT-GTH-{q}-tier-1", m))
    conf = {"Ca": ["4s2", ""], "Ti": ["4s2 3d2", ""]}[element]
    basis_loss.FILE = os.path.abspath(output)
    for b in ("aug-DZVP", "aug-TZVP"):
        for c, x, y in zip(conf, *basis_loss.loss(variant, "PBE0", potential, conf, f"{b}-REV-{q}")):
            print(b, c or "ion", "not converged" if x is None or y is None else f"total {1000 * (y[0] - x[0]):.1f} | " + " ".join(f"{'spdf'[k[0]]}{k[1]} {1000 * (y[1][k][1] - x[1][k][1]):+.0f}" for k in sorted(x[1]) if k in y[1] and x[1][k][1] < 1))
