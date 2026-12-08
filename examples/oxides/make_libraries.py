"""Write the libraries bks, pedone and matsui_akaogi (src/envff/libraries/<name>.txt and <name>/*.extxyz) from the
parameters of their papers.

These force fields give every atom of an element the same type and charge.  The references carry no bonds, so envff types
each atom by its element ([bond_lengths] is empty); what envff adds is the LAMMPS files written from a structure with one
command.  Their pairs are not made by a mixing rule: each pair of elements has its own Buckingham or Morse term, written as
rows of [pairs].

The parameters are written here as the papers give them (eV, A) and converted to kcal/mol (units real) with EV.

    python make_libraries.py [../../src/envff/libraries]
        the references: crystals of structures/ (fetch.py) and the glasses of glass/ (run.py glass), when they exist"""
import os
import sys

import ase.io
import numpy as np
from ase.data import atomic_masses, atomic_numbers

from envff.molecular import write_reference

HERE = os.path.dirname(os.path.abspath(__file__))
EV = 23.060548                 # kcal/mol per eV (96.485332 kJ/mol / 4.184)
J_EV = 1.602176634e-19         # J per eV

# --------------------------------------------------------------------------------------------- BKS
# van Beest, Kramer, van Santen, Phys. Rev. Lett. 64, 1955 (1990): E = A exp(-b r) - C / r^6 (+ Coulomb).  The same
# numbers in J and nm in Table I of Saika-Voivod, Sciortino, Grande, Poole, Phys. Rev. E 70, 061507 (2004)
# (arXiv cond-mat/0309481): A_SiO 28.845422e-16 J, b 48.7318 nm^-1, C 2.1395327e-23 J nm^6; A_OO 2.2250768e-16 J, b 27.6 nm^-1,
# C 2.8038308e-23 J nm^6.  No Si-Si term.
BKS_CHARGES = {"Si": 2.4, "O": -1.2}
BKS = {("Si", "O"): (18003.7572, 4.87318, 133.5381), ("O", "O"): (1388.7730, 2.76000, 175.0000)}       # A (eV), b (1/A), C (eV A^6)
# the wall of Saika-Voivod et al. (2004, Table I): 4 eps [(sig/r)^30 - (sig/r)^6], which keeps Si-O and O-O from falling
# into the r^-6 divergence of the Buckingham form at high temperature
BKS_WALL = {("Si", "O"): (4.963460e-22, 1.313635), ("O", "O"): (1.6839685e-22, 1.779239)}              # eps (J), sigma (A)
# the short-range terms (Buckingham and wall) cut and shifted at 10 A.  Saika-Voivod et al. take them to zero between 7.7476
# and 10 A with a polynomial; the cut at 5.5 A of Vollmayr, Kob and Binder (PRB 54, 15808, 1996) leaves out the r^-6 tail and
# makes the crystals too light (alpha-quartz at 300 K and 1 atm: 2.40 g/cm3 with 5.5 A, 2.57 with 10 A, measured 2.65)
BKS_CUT = 10.0                 # A

# --------------------------------------------------------------------------------------------- Pedone
# Pedone, Malavasi, Menziani, Cormack, Segre, J. Phys. Chem. B 110, 11780 (2006):
# E = D [(1 - exp(-a (r - r0)))^2 - 1] + C / r^12 (+ Coulomb), each cation with O, and O with O; no cation-cation term.
# The numbers as in amorphouspy (pmmcs_potential.py, Apache-2.0).  The same Ca-O and O-O on the pair_style pedone page of
# LAMMPS, and the same Na-O, Al-O, Si-O and O-O in Table S1 of arXiv 2605.11604 (Chen, He, Gong).  Li-O, K-O and Mg-O have
# no second open source here: the crystals Li2O, K2O and periclase check them (run.py crystals).
# D (eV), a (1/A), r0 (A), C (eV A^12)
PEDONE_CHARGES = {"Li": 0.6, "Na": 0.6, "K": 0.6, "Mg": 1.2, "Ca": 1.2, "Al": 1.8, "Si": 2.4, "O": -1.2}
PEDONE = {
    "Li": (0.001114, 3.429506, 2.681360, 1.0),
    "Na": (0.023363, 1.763867, 3.006315, 5.0),
    "K": (0.011612, 2.062605, 3.305308, 5.0),
    "Mg": (0.038908, 2.281000, 2.586153, 5.0),
    "Ca": (0.030211, 2.241334, 2.923245, 5.0),
    "Al": (0.361581, 1.900442, 2.164818, 0.9),
    "Si": (0.340554, 2.006700, 2.100000, 1.0),
    "O": (0.042395, 1.379316, 3.618701, 22.0),
}
# the short-range terms cut at 10 A (the LAMMPS example of pair_style pedone: 15 A).  The O-O Morse term is long: cut at 5.5 A (the
# default of amorphouspy) it leaves out -0.06 eV per O and -1.5 GPa in alpha-quartz; at 10 A, -0.0004 eV and -0.015 GPa
PEDONE_CUT = 10.0              # A

# --------------------------------------------------------------------------------------------- Matsui-Akaogi
# Matsui and Akaogi, Mol. Simul. 6, 239 (1991), TiO2: E = A exp(-r / rho) - C / r^6 (+ Coulomb), as in Table I of
# A. Reinhardt, "Phase behaviour of empirical potentials of titanium dioxide" (2019), arXiv 1908.03497
# (A eV, rho A, C eV A^6); the same in kcal/mol in the OpenKIM model SM_690504433912_000
# (717654, 391053, 271719 kcal/mol; 120.997, 290.392, 696.941 kcal/mol A^6)
MA_CHARGES = {"Ti": 2.196, "O": -1.098}
MA = {("Ti", "Ti"): (31120.4, 0.154, 5.247), ("Ti", "O"): (16957.7, 0.194, 12.593), ("O", "O"): (11782.8, 0.234, 30.222)}
MA_CUT = 12.0                  # A: Buckingham and real-space Coulomb, as in arXiv 1908.03497

REFS = {"bks": ["quartz", "cristobalite"], "pedone": ["quartz", "corundum", "periclase", "lime", "Na2O", "Li2O", "K2O"],
        "matsui_akaogi": ["rutile", "anatase"]}
CHARGES = {"bks": BKS_CHARGES, "pedone": PEDONE_CHARGES, "matsui_akaogi": MA_CHARGES}


def mie_eps(eps, n=30, m=6):
    """the epsilon of LAMMPS mie/cut (E = C eps [(s/r)^n - (s/r)^m], C = n/(n-m) (n/m)^(m/(n-m))) that gives 4 eps' [...]"""
    return 4.0 * eps / (n / (n - m) * (n / m) ** (m / (n - m)))


def g(x):
    return f"{x:.10g}"


def pairs(name):
    """the rows of [pairs] (kcal/mol, A)"""
    if name == "bks":
        L = ["*  *   coul/long"]
        for (a, b), (A, bb, C) in BKS.items():
            L.append(f"{a:2s} {b:2s}  buck     {g(A * EV)} {g(1.0 / bb)} {g(C * EV)}")
        for (a, b), (e, s) in BKS_WALL.items():
            L.append(f"{a:2s} {b:2s}  mie/cut  {g(mie_eps(e / J_EV) * EV)} {g(s)} 30 6")
        return L
    if name == "pedone":
        L = ["*  *   coul/long"]
        for el, (D, a, r0, C) in PEDONE.items():
            L.append(f"{el:2s} O   pedone   {g(D * EV)} {g(a)} {g(r0)} {g(C * EV)}")
        return L
    return [f"{a:2s} {b:2s}  {g(A * EV)} {g(rho)} {g(C * EV)}" for (a, b), (A, rho, C) in MA.items()]


HEAD = {
    "bks": dict(
        reference="B. W. H. van Beest, G. J. Kramer, R. A. van Santen, Phys. Rev. Lett. 64, 1955 (1990); the 30-6 wall of "
                  "I. Saika-Voivod, F. Sciortino, T. Grande, P. H. Poole, Phys. Rev. E 70, 061507 (2004); the short-range "
                  "terms cut at 10 A as in that paper",
        pair_style=f"hybrid/overlay coul/long 10.0 buck {BKS_CUT} mie/cut {BKS_CUT}", pair_modify="shift yes",
        notes=["BKS for SiO2: Buckingham Si-O and O-O, no Si-Si term, charges Si +2.4 and O -1.2.  The 30-6 term of "
               "Saika-Voivod et al. (mie/cut 30 6: E = 4 e [(s/r)^30 - (s/r)^6], its epsilon = 4 e / 1.869186) keeps the",
               "atoms out of the r^-6 divergence; the short-range terms are cut and shifted at 10 A."]),
    "pedone": dict(
        reference="A. Pedone, G. Malavasi, M. C. Menziani, A. N. Cormack, U. Segre, J. Phys. Chem. B 110, 11780 (2006)",
        pair_style=f"hybrid/overlay coul/long 10.0 pedone {PEDONE_CUT}", pair_modify=None,
        notes=["Pedone (PMMCS) for oxides, silicates and silica-based glasses: each cation with O and O with O by Morse + C/r^12 "
               "(LAMMPS pair_style pedone, since 17Apr2024),", "no cation-cation term; partial charges, O -1.2; the short-range terms cut at 10 A."]),
    "matsui_akaogi": dict(
        reference="M. Matsui, M. Akaogi, Mol. Simul. 6, 239 (1991)",
        pair_style=f"buck/coul/long {MA_CUT}", pair_modify=None,
        notes=["Matsui-Akaogi for TiO2: Buckingham for every pair, charges Ti +2.196 and O -1.098."]),
}


def write(libdir, name):
    h = HEAD[name]
    q = CHARGES[name]
    folder = os.path.join(libdir, name)
    os.makedirs(folder, exist_ok=True)
    refs = []
    srcs = [(c, os.path.join(HERE, "structures", c + ".extxyz")) for c in REFS[name]]
    srcs.append(("glass", os.path.join(HERE, "glass", f"{name}.extxyz")))
    for ref, path in srcs:
        if not os.path.isfile(path):
            continue
        at = ase.io.read(path)
        el = at.get_chemical_symbols()
        write_reference(os.path.join(folder, ref + ".extxyz"), at, el, [q[e] for e in el], bonds=[])
        refs.append(f"{name}/{ref}.extxyz")
    L = [f"# {name}: written by examples/oxides/make_libraries.py from the parameters of the papers (eV x {EV} = kcal/mol)"]
    L += ["# " + x for x in h["notes"]]
    L += ["# Every atom is typed by its element: the references have no bonds and [bond_lengths] is empty.", "",
          "[library]", f"name      = {name}", f"reference = {h['reference']}", "",
          "[soap]",
          "# the charges are partial: an atom alone is a 'molecule' whose charge is not a whole number, so that check is off",
          "charge_tolerance = 0.5", "",
          "[lammps]", f"pair_style   = {h['pair_style']}"]
    if h["pair_modify"]:
        L.append(f"pair_modify  = {h['pair_modify']}")
    L += ["kspace_style = pppm 1.0e-5", "timestep     = 1.0", "",
          "[types]", "# type element mass epsilon sigma  (epsilon and sigma are not used: the pairs are those of [pairs])"]
    for e in sorted(q, key=lambda x: atomic_numbers[x]):
        L.append(f"{e:3s} {e:3s} {atomic_masses[atomic_numbers[e]]:.4f}  0 0     # charge {q[e]:+g}")
    L += ["", "[pairs]", "# t1 t2 [substyle] coefficients as LAMMPS takes them (kcal/mol, A); * = every type"] + pairs(name)
    L += ["", "[references]"] + refs
    open(os.path.join(libdir, name + ".txt"), "w").write("\n".join(L) + "\n")
    print(f"{name}: {len(refs)} references")


if __name__ == "__main__":
    libdir = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "..", "src", "envff", "libraries")
    for n in ("bks", "pedone", "matsui_akaogi"):
        write(libdir, n)
