#!/usr/bin/env python3
"""molecules_mixed.py <molecule> <Hamiltonian>: PBE0 energy of a molecule of the UZH protocol for nine metal-ligand distances (angles and CO groups as in its all-electron reference), PySCF with density fitting.
Hamiltonian: X2C (all electrons, scalar-relativistic), non-relativistic (all electrons), or published / GTH-PBE / a label of POTENTIAL_NEW (this GTH potential on Ti, all electrons on every other atom).
TiO: occupations fixed by symmetry (closed shell of sigma and pi orbitals, no delta electrons, as in the all-electron reference), so that every distance and every Hamiltonian has the same electronic state.
Uncontracted def2-QZVPP functions on every atom and the same grid for all five, so that only the potential of Ca or Ti differs. Writes molecules/mixed/<molecule>_<Hamiltonian>.json."""
import sys, re, os, json, numpy as np
from pyscf import gto, dft
from pyscf.pbc.gto import pseudo
m, name = sys.argv[1:3]; SYMBOL = {1: "H", 6: "C", 8: "O", 9: "F", 16: "S", 17: "Cl", 20: "Ca", 22: "Ti"}
ENTRY = {"published": "GTH-PBE0-q12", "GTH-PBE": "GTH-PBE-q12"}; O = "/scratch/.../0210_ca_ti_pbe0_pseudopotentials"
t = open(f"{O}/molecules/g16/{m}.log").read(); block = re.findall(r"(?:Standard|Input) orientation:.*?-{20,}.*?-{20,}\n(.*?)\n -{20,}", t, re.S)[-1]
a = [(SYMBOL[int(l.split()[1])], np.array(l.split()[3:], float)) for l in block.split("\n")]
e = m[:2]; metal = next(r for s, r in a if s == e); near = [r for s, r in a if 0 < np.linalg.norm(r - metal) < 2.75]; r0 = float(np.linalg.norm(near[0] - metal))
def direction(r): b = near[int(np.argmax([np.dot(r - metal, n - metal) / np.linalg.norm(r - metal) for n in near]))] - metal; return b / np.linalg.norm(b)
def geometry(d): return [(s, r if np.linalg.norm(r - metal) < 1e-6 else r + d * direction(r)) for s, r in a]
basis = {s: gto.uncontract(gto.basis.load("def2-qzvpp", s)) for s in {s for s, _ in a}}; pp = None
if name not in ("X2C", "non-relativistic"):
    f = open(f"{O}/POTENTIAL_FINAL").read() if name in ENTRY else open("POTENTIAL_NEW").read(); i = f.index(f"Ti {ENTRY.get(name, 'GTH-' + name)}\n"); pp = {e: pseudo.parse(f[i:].split("\n\n")[0])}
    basis[e] = [b for b in basis[e] if b[1][0] < 200]     # functions that only describe 1s, 2s, 2p
spin = int(re.search(r"Multiplicity = (\d)", t).group(1)) - 1; steps = [round(x, 3) for x in np.arange(-.08, .081, .02)]; energies, dm = {}, None
for d in sorted(steps, key=abs):
    mol = gto.M(atom=geometry(d), basis=basis, pseudo=pp, spin=spin, verbose=0, symmetry="Coov" if m == "TiO" else False)
    mf = dft.UKS(mol) if spin else dft.RKS(mol); mf.xc = "PBE0"; mf = mf.density_fit(); mf = mf.sfx2c1e() if name == "X2C" else mf
    mf.grids.level = 5; mf.conv_tol = 1e-9; mf.max_cycle = 100; mf.irrep_nelec = {"E2x": 0, "E2y": 0} if m == "TiO" else {}; mf.kernel(dm0=dm)
    if not mf.converged: mf = mf.newton(); mf.kernel(dm0=mf.make_rdm1())
    assert mf.converged, (m, name, d); energies[d] = mf.e_tot; dm = mf.make_rdm1()
    if d == 0: gap = float(min(np.ravel(mf.mo_energy)[np.ravel(mf.mo_occ) == 0]) - max(np.ravel(mf.mo_energy)[np.ravel(mf.mo_occ) > 0]))
    print(m, name, d, mf.e_tot, flush=True)
os.makedirs("molecules/mixed", exist_ok=True); json.dump(dict(reference_distance=r0, electrons=mol.nelectron, gap_ha=gap, energies=energies), open(f"molecules/mixed/{m}_{name}.json", "w"))
