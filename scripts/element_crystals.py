#!/usr/bin/env python3
"""element_crystals.py: crystal test of the UZH protocol (arXiv 2606.11064) for Ca and Ti with PBE: fcc, bcc, sc and diamond, seven volumes from 94 to 106 % of the all-electron equilibrium volume
(published average of FLEUR and WIEN2k, acwf_all_electron_PBE_elements.json); Fermi-Dirac smearing of 710.5 K (0.0045 Ry) as in the reference. Writes inputs, BASIS_ELEMENTS and the list for farm_noctua.sbatch."""
import json, math, os
B = "/scratch/.../0210_ca_ti_pbe0_pseudopotentials"
REF = json.load(open("acwf_all_electron_PBE_elements.json"))["BM_fit_data"]
CELLS = {"FCC": ([[0, .5, .5], [.5, 0, .5], [.5, .5, 0]], .25, 3 ** .5, [(0, 0, 0)]), "BCC": ([[-.5, .5, .5], [.5, -.5, .5], [.5, .5, -.5]], .5, 2 ** .5, [(0, 0, 0)]),
         "SC": ([[1, 0, 0], [0, 1, 0], [0, 0, 1]], 1., 1., [(0, 0, 0)]), "Diamond": ([[0, .5, .5], [.5, 0, .5], [.5, .5, 0]], .25, 3 ** .5, [(0, 0, 0), (.25, .25, .25)])}
POTENTIALS = {"published": "GTH-PBE0-q{}", "GTH-PBE": "GTH-PBE-q{}", "aug_10": "GTH-aug_10"}; Q = {"Ti": 12}
SCALES = [round(.94 + .02 * i, 2) for i in range(7)]
def write_input(folder, element, crystal, potential, x):
    vectors, volume, reciprocal, atoms = CELLS[crystal]; v0 = REF[f"{element}-X/{crystal}"]["min_volume"]; a0 = (v0 / volume) ** (1 / 3); a = a0 * x ** (1 / 3)
    n = 2 * math.ceil(2 * math.pi * reciprocal / a0 / .1 / 2); os.makedirs(folder, exist_ok=True)
    cell = "\n".join(f"      {k} " + " ".join(f"{a * c:.10f}" for c in v) for k, v in zip("ABC", vectors)); coord = "\n".join(f"      {element} " + " ".join(f"{a * c:.10f}" for c in p) for p in atoms)
    open(f"{folder}/run.inp", "w").write(f"""&GLOBAL
  PRINT_LEVEL MEDIUM
  PROJECT run
  RUN_TYPE ENERGY
&END GLOBAL
&FORCE_EVAL
  METHOD Quickstep
  &DFT
    BASIS_SET_FILE_NAME {B}/BASIS_ELEMENTS
    POTENTIAL_FILE_NAME {B}/POTENTIAL_FINAL
    SORT_BASIS EXP
    &KPOINTS
      SCHEME MONKHORST-PACK {n} {n} {n}
      GAMMA_CENTERED T
      SYMMETRY F
    &END KPOINTS
    &MGRID
      CUTOFF 800
      REL_CUTOFF 80
    &END MGRID
    &QS
      EPS_DEFAULT 1.0E-14
      METHOD GPW
    &END QS
    &SCF
      EPS_EIGVAL 1.0E-6
      CHOLESKY OFF
      EPS_SCF 1.0E-6
      MAX_SCF 200
      SCF_GUESS ATOMIC
      ADDED_MOS {10 * len(atoms)}
      &SMEAR
        METHOD FERMI_DIRAC
        ELECTRONIC_TEMPERATURE 710.5
      &END SMEAR
      &MIXING
        ALPHA 0.2
        BETA 0.5
        METHOD BROYDEN_MIXING
      &END MIXING
      &PRINT
        &RESTART OFF
        &END RESTART
      &END PRINT
    &END SCF
    &XC
      &XC_FUNCTIONAL PBE
      &END XC_FUNCTIONAL
    &END XC
  &END DFT
  &SUBSYS
    &CELL
{cell}
    &END CELL
    &COORD
{coord}
    &END COORD
    &KIND {element}
      ELEMENT {element}
      BASIS_SET PRIMITIVES-DIFFUSE
      POTENTIAL {POTENTIALS[potential].format(Q[element])}
    &END KIND
  &END SUBSYS
&END FORCE_EVAL
""")
if __name__ == "__main__":
    calcium = open("ca_metal/BASIS").read(); calcium = calcium[calcium.index("Ca PRIMITIVES-DIFFUSE"):]
    sets = open("BASIS_PRIMITIVES").read(); titanium = sets[sets.index("Ti PRIMITIVES"):].split("\n\n")[0].split("\n")
    more = [f" {max(l + 1, 1)} {l} {l} 1 1\n  {x} 1.0" for l, x in ((0, .07), (1, .07), (3, .13))]      # diffuse functions as for Ca; g function for d electrons
    more.append(" 5 4 4 1 1\n  0.8 1.0"); titanium[0] = "Ti PRIMITIVES-DIFFUSE"; titanium[1] = f" {int(titanium[1]) + len(more)}"
    open("BASIS_ELEMENTS", "w").write(calcium.rstrip() + "\n\n" + "\n".join(titanium + more) + "\n"); folders = []
    for x in [1.0] + [s for s in SCALES if s != 1.0]:
        for element in Q:
            for crystal in CELLS:
                for potential in POTENTIALS: folders.append(f"elements/{element}_{crystal}_{potential}_{x}"); write_input(folders[-1], element, crystal, potential, x)
    open("list_elements", "w").write("\n".join(folders) + "\n")
