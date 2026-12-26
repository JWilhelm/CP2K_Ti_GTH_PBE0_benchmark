#!/usr/bin/env python3
"""fit.py <variant> <functional> <run name> <start file> <start name> <cores> [perturbation seed]
Least-squares fit of ALL parameters of a GTH potential to the all-electron atom: eigenvalues and total-energy differences of the
'fit' configurations, free and in two confining potentials. The 'test' configurations and the third confinement are never fitted."""
import json, sys, os
import numpy as np
from concurrent.futures import ThreadPoolExecutor
from scipy.optimize import least_squares
import gth_atom as g
import basis_loss
FIT_CONFINEMENT = ("free", "r5", "r3.5")
# accepted error in meV: 2s and 2p of the potentials with 18 and 20 electrons (400-600 eV below the valence levels), 3s and 3p, occupied valence level, lowest empty level of each l, further empty levels, total-energy difference
TOLERANCE = dict(deep=300.0, semicore=20.0, valence=5.0, empty=10.0, higher=60.0, energy=5.0)
UNBOUND = 1.0        # eV; free atoms: levels above are states of the finite basis and are not compared

def reference(variant, functional): return json.load(open(f"{os.path.dirname(os.path.abspath(__file__))}/reference_{variant}_{functional}.json"))
def pack(p): return np.array([p[1], *p[2], *[x for r, n, h in p[3] for x in (r, *h)]])
def unpack(x, shape):
    k = 1 + len(shape[2]); proj = []
    for _, n, h in shape[3]: proj.append((x[k], n, list(x[k + 1:k + 1 + len(h)]))); k += 1 + len(h)
    return [shape[0], x[0], list(x[1:1 + len(shape[2])]), proj]

def compare(variant, ref, confinement, configurations, result, fixed_reference="first"):
    """[(configuration, quantity, class, all-electron, pseudo)] in eV"""
    v = g.VARIANTS[variant]; rows = []; zero = None
    n_semi = {0: 2 if v["first"][0] == 2 else 1, 1: 2 if v["first"][0] == 2 else 1, 2: 0, 3: 0}
    for conf, r in zip(configurations, result):
        a = ref.get(f"{confinement}|{conf}")
        if a is None: continue
        if r is None: rows.append((conf, "not converged", "energy", 0.0, 1.0)); continue
        if zero is None: zero = (a[0], r[0])
        else: rows.append((conf, "total energy", "energy", a[0] - zero[0], r[0] - zero[1]))
        empty_seen = {}
        for (l, n), (occ, ev) in sorted(r[1].items()):
            below = v["below"][l] if l < 3 else 0
            if f"{l},{n + below}" not in a[1]: continue
            ae = a[1][f"{l},{n + below}"][1]
            if n == 1 and n_semi[l] == 2: cl = "deep"
            elif n <= n_semi[l]: cl = "semicore"
            elif occ > 0: cl = "valence"
            else: cl = "higher" if l in empty_seen or l == 3 else "empty"; empty_seen[l] = 1
            if confinement == "free" and ae > UNBOUND: continue
            first = v["first"][l] if l < 3 else 4
            rows.append((conf, f"{first + n - 1}{'spdf'[l]}", cl, ae, ev))
    return rows

if __name__ == "__main__":
    variant, functional, name, path, entry, cores = sys.argv[1:7]; seed = int(sys.argv[7]) if len(sys.argv) > 7 else 0
    ref = reference(variant, functional); configurations = g.VARIANTS[variant]["fit"]
    start = g.read_gth(path, variant[:2], entry); x0 = pack(start)
    if seed: x0 = x0 * (1 + 0.05 * np.random.default_rng(seed).standard_normal(len(x0)))
    scale = np.maximum(np.abs(x0), 0.02); pool = ThreadPoolExecutor(int(cores)); best = [1e99]
    lower, upper = np.full(len(x0), -np.inf), np.full(len(x0), np.inf)
    k = 1 + len(start[2]); radii = [0]
    for _, n, h in start[3]: radii.append(k); k += 1 + len(h)
    # RADIUS_FREEDOM=0.1: every radius stays within 10 % of the start potential, so that basis sets optimised for that potential still fit
    free = os.environ.get("RADIUS_FREEDOM"); low, high = (1 - float(free), 1 + float(free)) if free else (0.7, 1.6)
    for i in radii: lower[i], upper[i] = low * pack(start)[i], high * pack(start)[i]
    x0 = np.clip(x0, lower + 1e-6, upper - 1e-6)
    def one(a):
        z, c = a; return compare(variant, ref, c, configurations, g.run(g.deck(variant, functional, False, configurations, g.CONFINEMENT[c], unpack(z * scale, start))))
    # BASIS_LOSS=50: the total energy that the published aug-TZVP-MOLOPT-GTH tier 1 basis loses against the large basis (neutral atom and closed-shell ion) counts one tolerance per 50 meV;
    # BASIS_LOSS_3D=100: the same for the 3d level
    # BASIS_SETS="aug-TZVP TZV2P": which basis sets of CP2K are checked (default aug-TZVP; TZV2P = TZV2P-MOLOPT-PBE0-GTH of BASIS_MOLOPT_UZH)
    q = variant[3:]; names = {"aug-TZVP": (basis_loss.FILE, f"aug-TZVP-MOLOPT-GTH-{q}-tier-1"), "TZV2P": (os.path.dirname(basis_loss.FILE) + "/BASIS_MOLOPT_UZH", f"TZV2P-MOLOPT-PBE0-GTH-{q}"),
        "TZV2P-PBE": (os.path.dirname(basis_loss.FILE) + "/BASIS_MOLOPT_UZH", f"TZV2P-MOLOPT-PBE-GTH-{q}"), "TZV2P-SR": (os.path.dirname(basis_loss.FILE) + "/BASIS_MOLOPT_UCL", f"TZV2P-MOLOPT-SR-GTH-{q}")}
    basis_sets = [names[b] for b in os.environ.get("BASIS_SETS", "aug-TZVP").split()]; closed = [configurations[0], ""]
    def lost(z):
        out = []
        for file, basis in basis_sets:
            full, small = basis_loss.loss(variant, functional, unpack(z * scale, start), closed, basis, file=file); pairs = list(zip(full, small))
            if not all(x and y for x, y in pairs): out += [1e3] * (4 if d_level_tolerance else 2); continue
            out += [1000 * (y[0] - x[0]) / loss_tolerance for x, y in pairs] + ([1000 * (y[1][(2, 1)][1] - x[1][(2, 1)][1]) / d_level_tolerance for x, y in pairs] if d_level_tolerance else [])
        return out
    def residual_many(zs):
        rows = list(pool.map(one, [(z, c) for z in zs for c in FIT_CONFINEMENT])); m = len(FIT_CONFINEMENT); extra = list(pool.map(lost, zs)) if loss_tolerance else [[]] * len(zs)
        # PULL_TO_START=5: a change of one parameter by 20 % counts like one tolerance, so that the potential stays similar to the start potential
        return [np.array([1000 * (r[4] - r[3]) / TOLERANCE[r[2]] for part in rows[i * m:(i + 1) * m] for r in part] + extra[i] + ([*(pull * (zs[i] - x0 / scale))] if pull else [])) for i in range(len(zs))]
    keep = {}; pull = float(os.environ.get("PULL_TO_START", "0")); loss_tolerance = float(os.environ.get("BASIS_LOSS", "0")); d_level_tolerance = float(os.environ.get("BASIS_LOSS_3D", "0"))
    def f(z):
        r = residual_many([z])[0]
        if keep and len(r) != len(keep["r"]): return np.full(len(keep["r"]), 1e3)
        r = np.clip(r, -1e4, 1e4); keep["r"] = r; rms = np.sqrt(np.mean(r ** 2))
        if rms < best[0]:
            best[0] = rms; print(f"{name} rms/tolerance {rms:.4f}", flush=True)
            open(f"fits/{name}.pot", "w").write(f"{variant[:2]} GTH-{functional}-{variant[3:]}\n" + "\n".join(g.gth_lines(unpack(z * scale, start))) + "\n")
        return r
    def jacobian(z):
        h = 1e-3; rs = residual_many([z] + [z + h * e for e in np.eye(len(z))]); n = min(map(len, rs))
        return np.array([(r[:n] - rs[0][:n]) / h for r in rs[1:]]).T
    os.makedirs("fits", exist_ok=True)
    s = least_squares(f, x0 / scale, jac=jacobian, bounds=(lower / scale, upper / scale), loss="soft_l1", f_scale=3.0, x_scale=1.0, xtol=1e-6, ftol=1e-5, max_nfev=int(os.environ.get("STEPS", "60")))
    print(f"{name} FINISHED {s.message} best {best[0]:.4f}", flush=True)
