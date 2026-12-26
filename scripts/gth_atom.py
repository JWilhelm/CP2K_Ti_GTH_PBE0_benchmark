#!/usr/bin/env python3
"""All-electron and GTH pseudo atoms with CP2K's ATOM code: inputs, runs, comparison, and reading/writing of GTH parameters.
One input holds all configurations of one confinement. Eigenvalues in eV, total energies relative to the first configuration in eV."""
import os, re, subprocess, tempfile, shutil
HA = 27.211386245988
BINARY = os.environ.get("CP2K_BINARY", "/scratch/.../cp2k.psmp")
# confining potential V0 (r/r0)^4 with V0 in Ha, r0 in bohr
CONFINEMENT = {"free": None, "r5": (0.5, 5.0, 4.0), "r3.5": (0.5, 3.5, 4.0), "r4.2": (0.5, 4.2, 4.0)}
XC = {f: f"&XC_FUNCTIONAL {f}\n      &END XC_FUNCTIONAL" for f in ("PBE", "PBE0")}
# core: electrons inside the pseudopotential; semi: semicore shells; below: number of all-electron core orbitals per l; first: main quantum number of the first pseudo orbital per l
CA = dict(fit=["4s2", "4s1 4p1", "4s1 3d1", "4s1", "4p1", "3d1", ""], test=["3d2", "4p2", "4p1 3d1", "4s1 5s1"])   # "4s1 4d1" and "4d1" were removed on 24 Dec 2026: the ATOM code fills 3d instead of 4d, so they repeat the fitted "4s1 3d1" and "3d1"
TI = dict(fit=["4s2 3d2", "4s1 3d3", "4s1 4p1 3d2", "4s1 3d2", "3d3", "3d2", "4s1 3d1", "3d1", "4s1", "4p1", ""], test=["3d4", "4s2 3d1", "4s2 4p1 3d1", "4p1 3d1", "4s2", "4s1 4p1 3d1"])
VARIANTS = {
 "Ca_q10": dict(element="Ca", core="[Ne]", semi="3s2 3p6", below=(2, 1, 0), first=(3, 3, 3), **CA),
 "Ca_q18": dict(element="Ca", core="[He]", semi="2s2 2p6 3s2 3p6", below=(1, 0, 0), first=(2, 2, 3), **CA),
 "Ti_q12": dict(element="Ti", core="[Ne]", semi="3s2 3p6", below=(2, 1, 0), first=(3, 3, 3), **TI),
 "Ti_q20": dict(element="Ti", core="[He]", semi="2s2 2p6 3s2 3p6", below=(1, 0, 0), first=(2, 2, 3), **TI),
}
ALL_ELECTRON_BASIS = ((45, 41, 34, 20), 1.6, 0.01)
PSEUDO_BASIS = {"q10": ((21, 21, 21, 16), 1.6, 0.01), "q12": ((22, 22, 22, 16), 1.6, 0.01), "q18": ((26, 26, 22, 16), 1.6, 0.01), "q20": ((26, 26, 22, 16), 1.6, 0.01)}

def read_gth(path, element, name):
    """[electrons per l, r_loc, [C1..], [(r_l, n, upper triangle of h)]] of one entry"""
    lines = open(path).read().split("\n")
    i = next(k for k, l in enumerate(lines) if l.split()[:1] == [element] and name in l.split()[1:])
    words = []
    for l in lines[i + 1:]:
        if not l.strip() or l.lstrip()[0] == "#" or l[0].isalpha(): break
        words.append(l.split())
    flat = [w for l in words[1:] for w in l]
    r_loc, nc = float(flat[0]), int(flat[1]); c = [float(x) for x in flat[2:2 + nc]]; k = 2 + nc
    nl = int(flat[k]); k += 1; projectors = []
    for _ in range(nl):
        r, n = float(flat[k]), int(flat[k + 1]); m = n * (n + 1) // 2
        projectors.append((r, n, [float(x) for x in flat[k + 2:k + 2 + m]])); k += 2 + m
    return [[int(x) for x in words[0]], r_loc, c, projectors]

def gth_lines(p):
    out = ["".join(f"{x:5d}" for x in p[0]), f"    {p[1]:.14f}  {len(p[2]):4d}" + "".join(f"  {x:18.14f}" for x in p[2]), f"    {len(p[3]):4d}"]
    for r, n, h in p[3]:
        k = 0
        for i in range(n):
            row = "".join(f"  {x:18.14f}" for x in h[k:k + n - i]); k += n - i
            out.append((f"    {r:.14f}  {n:4d}" if i == 0 else " " * 26) + " " * 20 * i + row)
    return out

def deck(variant, functional, all_electron, configurations, confinement, pseudo=None, relativistic="DKH(3)", method="KOHN-SHAM"):
    v = VARIANTS[variant]; kind = "AE" if all_electron else "PP"
    number, factor, start = ALL_ELECTRON_BASIS if all_electron else PSEUDO_BASIS[variant.split("_")[1]]
    states = [s + (b if all_electron else 0) for s, b in zip([4, 4, 3] if v["first"][0] == 2 else [3, 3, 2], v["below"])]
    head = f'{v["core"]} {v["semi"]}' if all_electron else f'CORE {v["semi"]}'
    conf = "\n".join(f"  ELECTRON_CONFIGURATION {head} {c}" for c in configurations)
    if all_electron: potential = ""
    else: potential = "    PSEUDO_TYPE GTH\n    &GTH_POTENTIAL\n" + "\n".join("      " + l.strip() for l in gth_lines(pseudo)) + "\n    &END GTH_POTENTIAL\n"
    if confinement: potential += f"    CONFINEMENT {confinement[0]} {confinement[1]} {confinement[2]}\n    CONFINEMENT_TYPE POLYNOM\n"
    return f"""&GLOBAL
  PROGRAM_NAME ATOM
  PRINT_LEVEL MEDIUM
&END GLOBAL
&ATOM
  ELEMENT {v["element"]}
  CORE {v["core"]}
{conf}
  RUN_TYPE ENERGY
  MAX_ANGULAR_MOMENTUM 3
  CALCULATE_STATES {states[0]} {states[1]} {states[2]} 1
  COULOMB_INTEGRALS ANALYTIC
  EXCHANGE_INTEGRALS ANALYTIC
  &METHOD
    METHOD_TYPE {method}
{"    RELATIVISTIC " + relativistic + chr(10) if all_electron and relativistic else ""}    &XC
      {XC[functional]}
    &END XC
  &END METHOD
  &OPTIMIZATION
    EPS_SCF 1.0E-8
    MAX_ITER 500
  &END OPTIMIZATION
  &{kind}_BASIS
    BASIS_TYPE GEOMETRICAL_GTO
    NUM_GTO {" ".join(map(str, number))}
    GEOMETRICAL_FACTOR {factor}
    GEO_START_VALUE {start}
    GRID_POINTS {500 if all_electron else 300}
  &END {kind}_BASIS
  &POTENTIAL
{potential}  &END POTENTIAL
&END ATOM
"""

def run(text, keep=None):
    """runs one input; returns [(total energy, {(l, n): (occupation, eigenvalue)}) or None] per configuration"""
    folder = tempfile.mkdtemp(dir="/dev/shm", prefix="ca_ti_atom_")
    try:
        open(f"{folder}/a.inp", "w").write(text)
        try: subprocess.run([BINARY, "-i", "a.inp", "-o", "a.out"], cwd=folder, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, stdin=subprocess.DEVNULL, timeout=180)
        except subprocess.TimeoutExpired: pass
        out = open(f"{folder}/a.out").read() if os.path.exists(f"{folder}/a.out") else ""
        if keep: shutil.copy(f"{folder}/a.out", keep + ".out"); open(keep + ".inp", "w").write(text)
    finally: shutil.rmtree(folder, ignore_errors=True)
    result = []
    for block in re.split(r"Electronic structure|Electron structure", out)[1:]:
        e = re.findall(r"Total Energy ::\s+(-?[\d.]+)", block)
        if "Orbital energies" not in block or not e or "No convergence" in block: result.append(None); continue
        orbitals = {(int(l), int(n)): (float(occ), float(ev)) for n, l, occ, _, ev in
                    re.findall(r"^\s+(\d+)\s+(\d)\s+([\d.]+)\s+(-?[\d.]+)\s+(-?[\d.]+)\s*$", block.split("Orbital energies")[1], re.M)}
        result.append((float(e[-1]) * HA, orbitals))
    return result
