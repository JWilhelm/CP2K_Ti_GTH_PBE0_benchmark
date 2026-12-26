#!/usr/bin/env python3
"""(copy of basis_training.py of the study of Cr, Tc, Ru, Rh, Pd, for Ti) LABEL=<potential> basis_training.py <variant> [weight of ln(condition number)] [steps]: optimisation of the TZV2P-, TZVP- and DZVP-MOLOPT-PBE0-GTH sets of one element for a new pseudopotential, as in the UZH protocol
(arXiv 2606.11064, Sec. II A and III C; CP2K program OPTIMIZE_BASIS). Exponents and coefficients are free, the three sets share the exponents.
Training: PBE0 orbitals of small molecules in a nearly complete set of single Gaussians; the ligands are described by their present set of the same level. No crystal is used here (independent test).
Writes basis_opt/<variant>/<molecule>/{ref,fit}.inp, list_training and basis_opt/<variant>/opt.inp."""
import os, re, sys
import numpy as np
B = os.getcwd(); DATA = os.environ["CP2K_DATA_DIR"]; Q = {"Ti": 12, "H": 1, "O": 6, "F": 7, "Cl": 7, "S": 6, "Se": 6}
CONTRACTIONS = {"TZV2P": (4, 3, 2, 2), "TZVP": (4, 3, 2, 1), "DZVP": (3, 2, 2)}
LIGANDS = {"H": ((3, 2, 1), (3, 1), (2, 1)), "O": ((3, 3, 2, 1), (3, 3, 1), (2, 2, 1)), "F": ((3, 3, 2, 1), (3, 3, 1), (2, 2, 1)), "Cl": ((3, 3, 2, 1), (3, 3, 1), (2, 2, 1)), "S": ((3, 3, 2, 1), (3, 3, 1), (2, 2, 1)), "Se": ((3, 3, 2, 1), (3, 3, 1), (2, 2, 1))}
# single Gaussians: smallest exponent, ratio, number for s, p, d, f, g
METAL = ((.03, 1.9, 11), (.03, 1.9, 11), (.045, 2., 9), (.25, 2.6, 3), (.8, 2., 1))
LIGHT = {"H": ((.05, 2.4, 6), (.15, 2.8, 3), (.8, 2., 1)), "O": ((.07, 2.2, 7), (.06, 2.2, 7), (.25, 2.8, 3), (.9, 2., 1)), "F": ((.09, 2.2, 7), (.08, 2.2, 7), (.3, 2.8, 3), (1.1, 2., 1)), "Cl": ((.05, 2.2, 6), (.045, 2.2, 6), (.18, 2.6, 3), (.6, 2., 1)), "S": ((.045, 2.2, 6), (.04, 2.2, 6), (.16, 2.6, 3), (.55, 2., 1)), "Se": ((.045, 2.2, 6), (.035, 2.2, 6), (.14, 2.6, 3), (.45, 2., 1))}
# diatomic molecules (bond length in angstrom, multiplicity) and molecules of the UZH protocol (geometry of its Gaussian reference)
BONDS = {"Ti": {"TiH": (1.78, 4), "TiF": (1.83, 4), "Ti2": (1.95, 3)}}
PROTOCOL = {"Ti": ("TiH4", "TiO", "TiO2", "TiF3", "TiCl4", "TiS2")}
SYMBOL = {1: "H", 8: "O", 9: "F", 16: "S", 17: "Cl", 22: "Ti"}
def molecule(name, e):
    if name in BONDS[e]: d, s = BONDS[e][name]; other = e if name.endswith("2") else name[len(e):]; return [(e, np.zeros(3)), (other, np.array([0, 0, d]))], s
    t = open(f"../0210_ca_ti_pbe0_pseudopotentials/molecules/g16/{name}.log").read(); block = re.findall(r"(?:Standard|Input) orientation:.*?-{20,}.*?-{20,}\n(.*?)\n -{20,}", t, re.S)[-1]
    return [(SYMBOL[int(l.split()[1])], np.array(l.split()[3:], float)) for l in block.split("\n")], int(re.search(r"Multiplicity = (\d)", t).group(1))
def single_gaussians(s, sizes): f = [(l, a * r ** i) for l, (a, r, n) in enumerate(sizes) for i in range(n)]; return f"{s} SINGLE\n {len(f)}\n" + "".join(f" {l + 1} {l} {l} 1 1\n  {x:.8f} 1.0\n" for l, x in f) + "\n"
def write_input(folder, atoms, multiplicity, potential, guess, steps):
    r = np.array([x for _, x in atoms]); side = np.ceil(np.ptp(r, axis=0).max() + 13); kinds = "".join(f"""    &KIND {s}
      BASIS_SET SINGLE
      POTENTIAL GTH-PBE0-q{Q[s]}
      POTENTIAL_FILE_NAME {potential if s in SYMBOL.values() and s not in LIGANDS else DATA + "/POTENTIAL_UZH"}
    &END KIND
""" for s in dict.fromkeys(s for s, _ in atoms))
    kinds = re.sub(r"      POTENTIAL_FILE_NAME.*\n", "", kinds); coord = "\n".join(f"      {s} {x[0]:.8f} {x[1]:.8f} {x[2]:.8f}" for s, x in atoms); os.makedirs(folder, exist_ok=True)
    open(f"{folder}/{'ref' if guess == 'ATOMIC' else 'fit'}.inp", "w").write(f"""&GLOBAL
  PRINT_LEVEL {"MEDIUM" if guess == "ATOMIC" else "LOW"}
  PROJECT ref
  RUN_TYPE ENERGY
&END GLOBAL
&FORCE_EVAL
  METHOD Quickstep
  &DFT
    BASIS_SET_FILE_NAME {B}/basis_opt/BASIS_SINGLE
    POTENTIAL_FILE_NAME {potential}
    MULTIPLICITY {multiplicity}
    UKS {"T" if multiplicity > 1 else "F"}
    &MGRID
      CUTOFF 700
      REL_CUTOFF 70
    &END MGRID
    &POISSON
      PERIODIC NONE
      POISSON_SOLVER MT
    &END POISSON
    &QS
      EPS_DEFAULT 1.0E-12
      EPS_PGF_ORB 1.0E-14
    &END QS
    &SCF
      EPS_SCF 1.0E-6
      MAX_SCF {steps}
      SCF_GUESS {guess}
      &OT
        ENERGY_GAP 0.02
        MINIMIZER CG
        PRECONDITIONER FULL_ALL
      &END OT
      &OUTER_SCF
        EPS_SCF 1.0E-6
        MAX_SCF 15
      &END OUTER_SCF
    &END SCF
    &XC
      &HF
        FRACTION 0.25
        &INTERACTION_POTENTIAL
          POTENTIAL_TYPE COULOMB
        &END INTERACTION_POTENTIAL
        &MEMORY
          MAX_MEMORY 3000
        &END MEMORY
        &SCREENING
          EPS_SCHWARZ 1.0E-9
        &END SCREENING
      &END HF
      &XC_FUNCTIONAL
        &PBE
          SCALE_C 1.0
          SCALE_X 0.75
        &END PBE
      &END XC_FUNCTIONAL
    &END XC
  &END DFT
  &SUBSYS
    &CELL
      ABC {side} {side} {side}
      PERIODIC NONE
    &END CELL
    &COORD
{coord}
    &END COORD
{kinds}    &TOPOLOGY
      &CENTER_COORDINATES
      &END CENTER_COORDINATES
    &END TOPOLOGY
  &END SUBSYS
&END FORCE_EVAL
""")
def fit_kind(s, name, full, smaller, free):
    out = f"  &FIT_KIND {s}\n    BASIS_SET {name}\n    INITIAL_DEGREES_OF_FREEDOM {'ALL' if free else 'NONE'}\n"
    # no CONSTRAIN_EXPONENTS: CP2K applies the constraints of the first FIT_KIND to all kinds (setup_exp_constraints, 26 Dec 2026); the exponents are checked in the result
    for level, small in zip(("TZVP", "DZVP"), smaller):
        out += f"    &DERIVED_BASIS_SETS\n      BASIS_SET_NAME {level}-NEW-q{Q[s]}\n      REFERENCE_SET 0\n"
        out += "".join(f"      REMOVE_CONTRACTION 1 {l} {c}\n" for l, n in enumerate(full) for c in range(n, (small[l] if l < len(small) else 0), -1)) + "    &END DERIVED_BASIS_SETS\n"
    return out + "  &END FIT_KIND\n"
if __name__ == "__main__":
    variant = sys.argv[1]; e, q = variant.split("_"); variant += "_" + os.environ["LABEL"]; weight = float(sys.argv[2]) if len(sys.argv) > 2 else 1e-3; steps = int(sys.argv[3]) if len(sys.argv) > 3 else 20000; folder = f"basis_opt/{variant}"; os.makedirs(folder, exist_ok=True)
    open("basis_opt/BASIS_SINGLE", "w").write("".join(single_gaussians(s, METAL) for s in ("Ti",)) + "".join(single_gaussians(s, x) for s, x in LIGHT.items()))
    light = open(f"{DATA}/POTENTIAL_UZH").read().split("\n"); pot = open(f"basis_opt/{variant}.pot").read()
    for s in LIGANDS:
        i = next(k for k, l in enumerate(light) if l.split()[:1] == [s] and f"GTH-PBE0-q{Q[s]}" in l.split()[1:]); j = next(k for k in range(i + 1, len(light)) if not light[k].strip() or light[k][0] in "#ABCDEFGHIJKLMNOPQRSTUVWXYZ"); pot += "\n".join(light[i:j]) + "\n"
    open(f"{folder}/POTENTIAL", "w").write(pot); names = list(BONDS[e]) + list(PROTOCOL[e]); used = set()
    for m in names:
        atoms, mult = molecule(m, e); used |= {s for s, _ in atoms}
        for guess, n in (("ATOMIC", 40), ("RESTART", 40)): write_input(f"{folder}/{m}", atoms, mult, f"{B}/{folder}/POTENTIAL", guess, n)
    start = open(f"basis_opt/{variant}_start").read(); present = open(f"{DATA}/BASIS_MOLOPT_UZH").read().split("\n"); template = start; used.discard(e);
    for s in used:
        i = next(k for k, l in enumerate(present) if l.split()[:1] == [s] and f"TZV2P-MOLOPT-PBE0-GTH-q{Q[s]}" in l.split()[1:]); template += "\n".join(present[i:i + 3 + int(present[i + 2].split()[3])]) + "\n\n"
    open(f"{folder}/BASIS_TEMPLATE", "w").write(template)
    open(f"{folder}/opt.inp", "w").write(f"""&GLOBAL
  PROGRAM_NAME OPTIMIZE_BASIS
  PROJECT opt
&END GLOBAL
&OPTIMIZE_BASIS
""" + "".join(f"  BASIS_COMBINATIONS {' '.join([str(k)] * (1 + len(used)))}\n" for k in range(3)) + f"""  BASIS_OUTPUT_FILE BASIS_OPTIMISED
  BASIS_TEMPLATE_FILE BASIS_TEMPLATE
  BASIS_WORK_FILE BASIS_WORK
""" + f"  CONDITION_WEIGHT {weight}\n" * 3 + "  RESIDUUM_WEIGHT 1.0\n" * 3 + """  USE_CONDITION_NUMBER
  WRITE_FREQUENCY 200
""" + fit_kind(e, f"TZV2P-NEW-{q}", CONTRACTIONS["TZV2P"], (CONTRACTIONS["TZVP"], CONTRACTIONS["DZVP"]), True) + "".join(fit_kind(s, f"TZV2P-MOLOPT-PBE0-GTH-q{Q[s]}", LIGANDS[s][0], LIGANDS[s][1:], False) for s in used) + f"""  &OPTIMIZATION
    ACCURACY 1.0E-6
    MAX_FUN {steps}
    STEP_SIZE 0.05
  &END OPTIMIZATION
""" + "".join(f"  &TRAINING_FILES\n    DIRECTORY {B}/{folder}/{m}\n    INPUT_FILE_NAME fit.inp\n  &END TRAINING_FILES\n" for m in names) + "&END OPTIMIZE_BASIS\n")
    open("list_training_" + variant, "w").write("\n".join(f"{folder}/{m}" for m in names) + "\n")
