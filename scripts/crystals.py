#!/usr/bin/env python3
"""crystals.py: CP2K inputs of the validation crystals. The list was fixed on 24 Dec 2026 before any run; every system is reported.
make(folder, crystal, functional, scheme, potentials, basis, mesh, scale): scheme "ae" (GAPW, X2C, QZ-AE-RADII) or "gth"."""
import os
P0 = "/scratch/.../40_gw_p45_rirs_hartree_fock_kp"
def fcc(a): return [[0, a / 2, a / 2], [a / 2, 0, a / 2], [a / 2, a / 2, 0]]
def cubic(a, c=None): return [[a, 0, 0], [0, a, 0], [0, 0, c or a]]
FCC = "GAMMA 0 0 0;X .5 0 .5;W .5 .25 .75;K .375 .375 .75;GAMMA 0 0 0;L .5 .5 .5"
SC = "GAMMA 0 0 0;X 0 .5 0;M .5 .5 0;GAMMA 0 0 0;R .5 .5 .5;X 0 .5 0"
TET = "GAMMA 0 0 0;X 0 .5 0;M .5 .5 0;GAMMA 0 0 0;Z 0 0 .5;R 0 .5 .5;A .5 .5 .5;Z 0 0 .5"
BCT = "GAMMA 0 0 0;X 0 0 .5;P .25 .25 .25;N 0 .5 0;GAMMA 0 0 0;M .5 .5 -.5"
HEX = "GAMMA 0 0 0;M .5 0 0;K .333333 .333333 0;GAMMA 0 0 0;A 0 0 .5;L .5 0 .5;H .333333 .333333 .5"
RHL = "GAMMA 0 0 0;Z .5 .5 .5;F .5 .5 0;GAMMA 0 0 0;L .5 0 0"
u = 0.3057; ua = 0.2081; ha, hc = 5.0548, 13.8992     # rutile (geometry of the LAPW paper), anatase, ilmenite (Wechsler and Von Dreele)
def rhombohedral(a, c): r = 3 ** -.5 * a; return [[a / 2, r / 2, c / 3], [-a / 2, r / 2, c / 3], [0, -r, c / 3]]
def ilmenite():
    v = [("Mg", 0, 0, .3555), ("Ti", 0, 0, .1451)]; x, y, z = .3155, .0222, .2463; at = []
    for e, a, b, c in v: at += [(e, a, b, c), (e, -a, -b, -c)]
    for a, b in ((x, y), (-y, x - y), (y - x, -x)): at += [("O", a, b, z), ("O", -a, -b, -z)]
    # hexagonal fractional coordinates -> Cartesian
    return [(e, "cart", ha * (a - b / 2), ha * b * 3 ** .5 / 2, hc * c) for e, a, b, c in at]
aa, ac = 3.785, 9.514
CRYSTALS = {   # cell, atoms (fractional unless "cart"), special points, mesh for gaps
 "CaO":   (fcc(4.803), [("Ca", 0, 0, 0), ("O", .5, .5, .5)], FCC, (6, 6, 6)),
 "CaS":   (fcc(5.695), [("Ca", 0, 0, 0), ("S", .5, .5, .5)], FCC, (6, 6, 6)),
 "CaSe":  (fcc(5.916), [("Ca", 0, 0, 0), ("Se", .5, .5, .5)], FCC, (6, 6, 6)),
 "CaF2":  (fcc(5.463), [("Ca", 0, 0, 0), ("F", .25, .25, .25), ("F", .75, .75, .75)], FCC, (6, 6, 6)),
 "CaTiO3": (cubic(3.84), [("Ca", 0, 0, 0), ("Ti", .5, .5, .5), ("O", .5, .5, 0), ("O", .5, 0, .5), ("O", 0, .5, .5)], SC, (4, 4, 4)),
 "TiO2_rutile": (cubic(4.593, 3.05005054), [("Ti", 0, 0, 0), ("Ti", .5, .5, .5), ("O", u, u, 0), ("O", 1 - u, 1 - u, 0), ("O", .5 - u, .5 + u, .5), ("O", .5 + u, .5 - u, .5)], TET, (4, 4, 6)),
 "TiO2_anatase": ([[-aa / 2, aa / 2, ac / 2], [aa / 2, -aa / 2, ac / 2], [aa / 2, aa / 2, -ac / 2]],
        [("Ti", "cart", 0, 0, 0), ("Ti", "cart", 0, aa / 2, ac / 4), ("O", "cart", 0, 0, ua * ac), ("O", "cart", 0, 0, -ua * ac), ("O", "cart", 0, aa / 2, (.25 + ua) * ac), ("O", "cart", 0, aa / 2, (.25 - ua) * ac)], BCT, (4, 4, 4)),
 "MgTiO3": (rhombohedral(ha, hc), ilmenite(), RHL, (3, 3, 3)),
 "TiS2":  ([[3.407, 0, 0], [-1.7035, 3.407 * 3 ** .5 / 2, 0], [0, 0, 5.695]], [("Ti", 0, 0, 0), ("S", 1 / 3, 2 / 3, .25), ("S", 2 / 3, 1 / 3, .75)], HEX, (6, 6, 4)),
 # equations of state only (metals, PBE)
 "Ca_fcc": (fcc(5.53), [("Ca", 0, 0, 0)], FCC, (12, 12, 12)),
 "TiN":   (fcc(4.24), [("Ti", 0, 0, 0), ("N", .5, .5, .5)], FCC, (12, 12, 12)),
}
ELECTRONS = {"Ca": 10, "Ti": 12, "O": 6, "S": 6, "Se": 6, "F": 7, "Mg": 10, "N": 5}
def even(low, ratio, high): 
    e = [low]
    while e[-1] * ratio <= high * 1.001: e.append(e[-1] * ratio)
    return e
# single primitives, the same for every potential, so that differences between potentials contain no basis-set error; smallest exponents as in the all-electron sets
PRIMITIVES = {"Ca": (even(.111, 1.9, 9.), even(.111, 1.9, 9.), even(.167, 2.2, 9.), [.25, .9]), "Ti": (even(.15, 1.9, 13.), even(.15, 1.9, 13.), even(.12, 2.0, 16.), [.36, 1.2]),
              "O": (even(.2, 2.1, 18.), even(.17, 2.0, 11.), [.35, 1.1, 3.2], [1.4]), "S": (even(.11, 2.0, 7.5), even(.11, 2.0, 7.5), [.2, .55, 1.5], [.6]), "Se": (even(.11, 2.0, 7.5), even(.11, 2.0, 7.5), [.2, .55, 1.5], [.5]),
              "F": (even(.2, 2.1, 20.), even(.18, 2.0, 12.), [.45, 1.5, 4.5], [1.9]), "Mg": (even(.12, 2.0, 16.), even(.12, 2.0, 16.), [.2, .6, 1.8], [.6]), "N": (even(.17, 2.1, 15.), even(.14, 2.0, 9.), [.28, .9, 2.6], [1.1])}
def primitive_basis_file(path):
    with open(path, "w") as f:
        for e, sets in PRIMITIVES.items():
            f.write(f"{e} PRIMITIVES\n {sum(map(len, sets))}\n")
            for l, ex in enumerate(sets):
                for x in ex: f.write(f" {max(l + 1, 1)} {l} {l} 1 1\n  {x:16.10f} 1.0\n")
            f.write("\n")
def xc(functional, all_electron):
    if functional == "PBE": return "      &XC_FUNCTIONAL PBE\n      &END XC_FUNCTIONAL"
    short = functional == "HSE06"
    ri = "SEPARATE_CORE_VALENCE_BASIS 5\n          " if all_electron else "D_LP_COMPUTATION AUTO\n          "
    return f"""      &HF
        FRACTION 0.25
        &INTERACTION_POTENTIAL
          POTENTIAL_TYPE {"SHORTRANGE" + chr(10) + "          OMEGA 0.106" if short else "COULOMB"}
        &END INTERACTION_POTENTIAL
        &RI_RS
          {ri}&AUTO_RI
            RI_AO_RATIO 3
          &END AUTO_RI
          &GRID_OPTIMIZATION
            MAX_ITER 20
            RS_AO_RATIO {10 if all_electron else 8}
          &END GRID_OPTIMIZATION
        &END RI_RS
      &END HF
      &XC_FUNCTIONAL
        &PBE
          SCALE_X {1.0 if short else 0.75}
          SCALE_C 1.0
        &END PBE{(chr(10) + "        &XWPBE" + chr(10) + "          SCALE_X -0.25" + chr(10) + "          SCALE_X0 0.0" + chr(10) + "          OMEGA 0.106" + chr(10) + "        &END XWPBE") if short else ""}
      &END XC_FUNCTIONAL"""
def make(folder, crystal, functional, scheme, potentials=None, basis="aug-TZVP", mesh=None, scale=1.0, restart=None, bands=True, smear=False):
    """potentials: {element: (file, name)} for elements that do not use the published GTH-PBE0 potential"""
    cell, atoms, path, m0 = CRYSTALS[crystal]; mesh = mesh or m0; ae = scheme == "ae"; potentials = potentials or {}; os.makedirs(folder, exist_ok=True)
    cell = [[x * scale for x in v] for v in cell]; coord = []
    for a in atoms:
        r = [x * scale for x in a[2:]] if a[1] == "cart" else [sum(a[1 + k] * cell[k][i] for k in range(3)) for i in range(3)]
        coord.append(f"      {a[0]:3s} " + " ".join(f"{x:.10f}" for x in r))
    kinds = ""
    for e in dict.fromkeys(a[0] for a in atoms):
        q = ELECTRONS[e]; pot = f"GTH-PBE0-q{q}"; pf = ""
        if e in potentials: pf, pot = potentials[e]
        if ae: kinds += f"    &KIND {e}\n      ELEMENT {e}\n      BASIS_SET QZ-AE-RADII\n      POTENTIAL ALL\n      LEBEDEV_GRID 194\n      RADIAL_GRID 100\n    &END KIND\n"
        else:
            b = "PRIMITIVES" if basis == "primitives" else f"{basis}-MOLOPT-GTH-q{q}-tier-1"
            kinds += f"    &KIND {e}\n      ELEMENT {e}\n      BASIS_SET {b}\n      POTENTIAL {pot}\n    &END KIND\n"
    files = "    BASIS_SET_FILE_NAME " + (f"{P0}/0200_jctc_paper/0023_all_electron_pbe/BASIS_QZ_AE_FINAL" if ae else f"{P0}/0210_ca_ti_pbe0_pseudopotentials/BASIS_PRIMITIVES\n    BASIS_SET_FILE_NAME BASIS_AUG_MOLOPT_GTH")
    potfile = "ALL_POTENTIALS" if ae else f"{P0}/0210_ca_ti_pbe0_pseudopotentials/POTENTIAL_TESTS"
    points = "\n".join("          SPECIAL_POINT " + p for p in path.split(";"))
    band = f"""    &PRINT
      &BAND_STRUCTURE
        ADDED_MOS 8
        FILE_NAME run.bs
        &KPOINT_SET
          NPOINTS 4
          UNITS B_VECTOR
{points}
        &END KPOINT_SET
      &END BAND_STRUCTURE
    &END PRINT
""" if bands else ""
    sm = "      ADDED_MOS 10\n      &SMEAR\n        METHOD FERMI_DIRAC\n        ELECTRONIC_TEMPERATURE 1000\n      &END SMEAR\n" if smear else ""
    x = xc(functional, ae); guess = f"      SCF_GUESS {'RESTART' if restart else 'ATOMIC'}\n"
    open(f"{folder}/run.inp", "w").write(f"""&GLOBAL
  PRINT_LEVEL MEDIUM
  PROJECT run
  RUN_TYPE ENERGY
&END GLOBAL
&FORCE_EVAL
  METHOD Quickstep
  &DFT
{files}
    POTENTIAL_FILE_NAME {potfile}
{"    WFN_RESTART_FILE_NAME " + restart + chr(10) if restart else ""}    SORT_BASIS EXP
    &KPOINTS
      SCHEME MONKHORST-PACK {mesh[0]} {mesh[1]} {mesh[2]}
      GAMMA_CENTERED T
      SYMMETRY F
    &END KPOINTS
    &MGRID
      CUTOFF {600 if ae else 800}
      REL_CUTOFF {60 if ae else 80}
    &END MGRID
    &QS
      EPS_DEFAULT 1.0E-14
      METHOD {"GAPW" if ae else "GPW"}
    &END QS
{"    &RELATIVISTIC" + chr(10) + "      METHOD X2C" + chr(10) + "    &END RELATIVISTIC" + chr(10) if ae else ""}    &SCF
      EPS_EIGVAL {"1.0E-8" if ae else "1.0E-9"}
      EPS_SCF 1.0E-6
      MAX_SCF 200
{guess}{sm}      &MIXING
        ALPHA 0.2
        BETA 0.5
{"        GMIX_P T" + chr(10) if ae else ""}        METHOD BROYDEN_MIXING
      &END MIXING
      &PRINT
        &RESTART ON
          BACKUP_COPIES 0
        &END RESTART
      &END PRINT
    &END SCF
    &XC
{x}
    &END XC
{band}  &END DFT
  &SUBSYS
    &CELL
""" + "\n".join(f"      {n} " + " ".join(f"{x:.8f}" for x in v) for n, v in zip("ABC", cell)) + "\n    &END CELL\n    &COORD\n" + "\n".join(coord) + "\n    &END COORD\n" + kinds + "  &END SUBSYS\n&END FORCE_EVAL\n")
if __name__ == "__main__": primitive_basis_file("BASIS_PRIMITIVES")
