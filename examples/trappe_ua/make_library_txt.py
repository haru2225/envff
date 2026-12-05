"""The parameters of the envff library trappe_ua from Foyer's TraPPE-UA (foyer/forcefields/xml/trappe-ua.xml), as text.

    python make_library_txt.py ../../src/envff/libraries/trappe_ua.txt       (needs foyer; the references are added by
                                                                              make_refs.py)
The hydrocarbon types of the file only (CH4, CH3, CH2, CH and C, the united atoms of alkanes; the alcohol types are left
out, so the force field has no charges and no long-range Coulomb):
- [types]: element C (a united atom is written as the C it is centred on), the mass of the group, the LJ parameters of
  NonbondedForce (kJ/mol, nm -> kcal/mol, A) and the class (the bonded terms are given by class);
- [bonds], [angles]: harmonic, E = K (x - x0)^2 with K = k / 2 (kJ/mol/nm^2 -> kcal/mol/A^2).  TraPPE fixes the bond
  lengths at 1.54 A; Foyer gives them a stiff harmonic bond (K = 600 kcal/mol/A^2), and so does this library (SHAKE can
  be added in LAMMPS: fix shake ... b 1);
- [dihedrals]: the Ryckaert-Bellemans torsions E = sum_n C_n cos^n(psi), psi = phi - 180 deg, written exactly as the Fourier
  series sum_m K_m [1 + cos(m phi - d_m)] (as in ../oplsaa/make_library_txt.py; checked at random angles below).
TraPPE-UA: Lorentz-Berthelot mixing, no LJ between atoms 1, 2 or 3 bonds apart (special_bonds lj 0 0 0), LJ cut at 14 A with
the tail correction (Martin & Siepmann 1998)."""
import os
import re
import sys
import xml.etree.ElementTree as ET

import numpy as np
import foyer

KJ = 4.184
XML = os.path.join(os.path.dirname(foyer.__file__), "forcefields", "xml", "trappe-ua.xml")
out = sys.argv[1]
root = ET.parse(XML).getroot()
assert root.get("combining_rule") == "lorentz"
nbf = root.find("NonbondedForce")
assert (nbf.get("coulomb14scale"), nbf.get("lj14scale")) == ("0", "0")
lj = {a.get("type"): (float(a.get("sigma")) * 10.0, float(a.get("epsilon")) / KJ, float(a.get("charge"))) for a in nbf
      if a.tag == "Atom"}
assert root.find("PeriodicTorsionForce") is None and not root.find("RBTorsionForce").findall("Improper")

UNITED = ("_CH4", "_CH3", "_CH2", "_HC", "C")             # the united atoms of the alkanes (and the quaternary C)
types, classes = [], set()
for t in root.find("AtomTypes"):
    el = t.get("element")
    if el not in UNITED or "_O" in t.get("name"):           # CH3_O, CH2_O, CH_O, C_O: bonded to the O of an alcohol
        continue
    s, e, q = lj[t.get("name")]
    assert q == 0.0, t.get("name")
    types.append((t.get("name"), "C", float(t.get("mass")), e, s, t.get("class")))
    classes.add(t.get("class"))
assert "X" not in classes, "a class named X would be read as the wildcard"


def fourier(C):
    """RB coefficients C0..C5 (kcal/mol, psi = phi - 180) -> [(K, m, d)] with sum_m K [1 + cos(m phi - d)] + const"""
    a = [C[n] * (-1) ** n for n in range(6)]                       # in cos(phi)
    b = {1: a[1] + 0.75 * a[3] + 0.625 * a[5], 2: 0.5 * a[2] + 0.5 * a[4], 3: 0.25 * a[3] + 0.3125 * a[5], 4: 0.125 * a[4],
         5: 0.0625 * a[5]}
    return [(abs(v), m, 0.0 if v > 0 else 180.0) for m, v in b.items() if abs(v) > 1e-12]


rng = np.random.default_rng(0)
phi = rng.uniform(-np.pi, np.pi, 50)


def check(C, terms):
    rb = sum(C[n] * np.cos(phi - np.pi) ** n for n in range(6))
    fo = sum(K * (1 + np.cos(m * phi - np.radians(d))) for K, m, d in terms) if terms else 0 * phi
    diff = rb - fo
    assert np.ptp(diff) < 1e-9 * max(1.0, np.abs(rb).max()), (C, terms)


def ours(*cls):
    return all(c in classes for c in cls)


L = ["# envff library: TraPPE-UA (united atom) for alkanes and polyolefins, as distributed with Foyer (trappe-ua.xml).",
     f"# Parameters converted from foyer {foyer.__version__} forcefields/xml/trappe-ua.xml by examples/trappe_ua/make_library_txt.py.",
     "#",
     "# A united atom is a C with its H: CH3, CH2, CH (and CH4, and the C of a quaternary carbon).  The structure gives the",
     "# united atoms as C atoms at the positions of the carbons, without H (an all-atom structure with its H removed); the",
     "# mass of each type is that of its group.  Types in two steps, as in every library: the bonds from the distance and the",
     "# bond length of C-C ([bond_lengths]), and the type from the SOAP of the atoms within 4 bonds (it sees how many C each",
     "# C is bonded to).  References: oligomers of PE, PP, PIB and poly(1-butene) typed by Foyer (examples/trappe_ua).",
     "# Only the alkane types of the file: no charges, so no long-range Coulomb.  Bonds, angles and dihedrals by class.",
     "# TraPPE-UA: Lorentz-Berthelot mixing, no LJ within 3 bonds, LJ cut at 14 A with the tail correction.  TraPPE fixes",
     "# the bond lengths at 1.54 A; this library keeps Foyer's stiff harmonic bonds (add SHAKE in LAMMPS for fixed bonds).",
     "# Foyer's file has no torsion for CHX-C-C-CHY and CHX-CH-C-CHY (a quaternary C bonded to a C or CH): like Foyer, envff",
     "# leaves them out and reports them in report.json.",
     "",
     "[library]",
     "name      = trappe_ua",
     "reference = M. G. Martin, J. I. Siepmann, J. Phys. Chem. B 102, 2569 (1998); 103, 4508 (1999); "
     "types by SMARTS: C. Klein et al., Comput. Mater. Sci. 167, 215 (2019)",
     "",
     "[soap]", "r_cut = 5.0", "n_max = 4", "l_max = 3", "sigma = 0.4", "depth = 4", "prune = 0.999", "threshold = 0.9", "",
     "[bond_lengths]",
     "# E1 E2 r(A): written by make_refs.py from the references (halfway between the longest bond and the shortest",
     "# distance of two C not bonded)",
     "",
     "[lammps]",
     "pair_style     = lj/cut 14.0",
     "pair_modify    = mix arithmetic tail yes",
     "bond_style     = harmonic",
     "angle_style    = harmonic",
     "dihedral_style = fourier",
     "special_bonds  = lj/coul 0.0 0.0 0.0",
     "timestep       = 1.0",
     "",
     "[types]",
     "# type  element  mass  epsilon(kcal/mol)  sigma(A)  class"]
L += [f"{n:10s} {el:3s} {m:9.4f} {e:12.8g} {s:12.8g}  {k}" for n, el, m, e, s, k in types]
L += ["", "[bonds]", "# c1 c2  K(kcal/mol/A^2)  r0(A)       E = K (r - r0)^2"]
nb = na = nd = 0
for b in root.find("HarmonicBondForce"):
    if not ours(b.get("class1"), b.get("class2")):
        continue
    L.append(f"{b.get('class1'):5s} {b.get('class2'):5s} {float(b.get('k')) / 2 / KJ / 100:12.8g} "
             f"{float(b.get('length')) * 10:10.6g}")
    nb += 1
L += ["", "[angles]", "# c1 c2 c3  K(kcal/mol/rad^2)  theta0(deg)       E = K (theta - theta0)^2"]
for a in root.find("HarmonicAngleForce"):
    if not ours(a.get("class1"), a.get("class2"), a.get("class3")):
        continue
    L.append(f"{a.get('class1'):5s} {a.get('class2'):5s} {a.get('class3'):5s} "
             f"{float(a.get('k')) / 2 / KJ:12.8g} {np.degrees(float(a.get('angle'))):12.8g}")
    na += 1
L += ["", "[dihedrals]", "# c1 c2 c3 c4  K1 n1 d1 [K2 n2 d2 ...]   E = sum K [1 + cos(n phi - d)] (kcal/mol, deg); from the "
      "Ryckaert-Bellemans C0..C5 of Foyer"]
for p in root.find("RBTorsionForce").findall("Proper"):
    cls = [p.get(f"class{i}") for i in range(1, 5)]
    if not ours(*cls):
        continue
    C = [float(p.get(f"c{n}")) / KJ for n in range(6)]
    terms = fourier(C)
    check(C, terms)
    t = terms or [(0.0, 1, 0.0)]
    L.append(" ".join(f"{c:5s}" for c in cls) + "  " + "  ".join(f"{K:.10g} {m} {d:g}" for K, m, d in t))
    nd += 1
# the bond lengths and references written by make_refs.py (kept when the file exists)
text = open(out).read() if os.path.isfile(out) else ""
m_bl = re.search(r"^\[bond_lengths\]\n(.*?)^\[lammps\]", text, flags=re.S | re.M)       # the section headers, at the
m_ref = re.search(r"^\[references\].*", text, flags=re.S | re.M)                        # start of a line
if m_bl and m_ref:
    i = L.index("[bond_lengths]")
    L[i + 1:i + 3] = m_bl.group(1).strip().splitlines()
    tail = m_ref.group(0)
else:
    tail = "[references]\n# oligomers typed by Foyer (make_refs.py)\n"
open(out, "w").write("\n".join(L) + "\n\n" + tail)
print(f"{out}: {len(types)} types, {len(classes)} classes, {nb} bonds, {na} angles, {nd} dihedrals")
