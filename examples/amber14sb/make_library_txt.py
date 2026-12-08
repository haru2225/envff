"""The library file amber14sb.txt (AMBER ff14SB for proteins; water and ions from the library tip3p, which it extends),
written from the files tleap loads for leaprc.protein.ff14SB (parm10.dat and frcmod.ff14SB of AmberTools, read by ParmEd),
for the atom types of the residues of amino12.lib, aminoct12.lib and aminont12.lib.  Every value is checked against
OpenMM's conversion of the same force field (amber14/protein.ff14SB.xml): results/parameters_check.json.

Units: kcal/mol, A, degrees.  AMBER bonds and angles E = K (x - x0)^2 (as LAMMPS harmonic); torsions
E = sum PK/IDIVF [1 + cos(n phi - phase)] (dihedral_style charmm with weight 0: the 1-4 pairs come from special_bonds
amber); impropers E = K [1 + d cos(n phi)] (improper_style cvff), d = cos(phase); the third atom of an improper row is the
central one, as in AMBER.  LJ: sigma = 2 R* / 2^(1/6), from R* = R_min / 2 of the file.

    python make_library_txt.py LIBDIR       (AmberTools, ParmEd, OpenMM) -> LIBDIR/amber14sb.txt"""
import glob
import json
import math
import os
import sys
import xml.etree.ElementTree as ET

import parmed
from openmm import app

from protein import amberhome

OUT = sys.argv[1] if len(sys.argv) > 1 else "."
HERE = os.path.dirname(os.path.abspath(__file__))
LEAP = os.path.join(amberhome(), "dat", "leap")
ELEMENT = {"C": "C", "N": "N", "O": "O", "S": "S", "H": "H"}
g = lambda x: f"{x:.10g}"                                                           # noqa: E731


def leap_params():
    p = parmed.amber.AmberParameterSet(os.path.join(LEAP, "parm", "parm10.dat"), os.path.join(LEAP, "parm", "frcmod.ff14SB"))
    lib = {}
    for f in ("amino12.lib", "aminoct12.lib", "aminont12.lib"):
        lib.update(parmed.amber.AmberOFFLibrary.parse(os.path.join(LEAP, "lib", f)))
    used = sorted({a.type for r in lib.values() for a in r.atoms})
    return p, used, lib


def element(t, mass):
    for e, m in (("H", 1.008), ("C", 12.01), ("N", 14.01), ("O", 16.0), ("S", 32.06)):
        if abs(mass - m) < 0.1:
            return e
    raise ValueError(f"type {t}: mass {mass}")


def tables(p, used):
    """the rows of the library from the parameter set: only the terms whose types are all used by the residues (or X)"""
    ok = set(used) | {"X"}
    T = {t: dict(element=element(t, p.atom_types[t].mass), mass=p.atom_types[t].mass, epsilon=p.atom_types[t].epsilon,
                 sigma=2 * p.atom_types[t].rmin / 2 ** (1 / 6)) for t in used}
    B, A, D, I = {}, {}, {}, {}
    for k, v in p.bond_types.items():
        if set(k) <= ok and tuple(reversed(k)) not in B:
            B[k] = (v.k, v.req)
    for k, v in p.angle_types.items():
        if set(k) <= ok and tuple(reversed(k)) not in A:
            A[k] = (v.k, v.theteq)
    for k, v in p.dihedral_types.items():
        if set(k) <= ok and tuple(reversed(k)) not in D:
            terms = [(t.phi_k, int(t.per), t.phase) for t in v]
            if any(t[0] != 0.0 for t in terms):
                D[k] = terms
    for k, (pk, phase, per) in improper_rows().items():
        if set(k) <= ok:
            v = p.improper_periodic_types[(*sorted((k[0], k[1], k[3]))[:2], k[2], sorted((k[0], k[1], k[3]))[2])]
            assert abs(v.phi_k - pk) < 1e-9 and abs(v.phase - phase) < 1e-9 and int(v.per) == per, (k, v)
            assert abs(phase - 180) < 1e-6 or abs(phase) < 1e-6, (k, phase)
            if pk != 0.0:                       # a row with K = 0 gives no term (tleap writes it with K = 0)
                I[k] = (pk, -1 if abs(phase - 180) < 1e-6 else 1, per)
    for t, v in T.items():
        if v["epsilon"] == 0.0 and v["sigma"] == 0.0:
            v["sigma"] = 1.0                    # HO: no LJ (epsilon 0); LAMMPS needs a sigma > 0
    return T, B, A, D, I


def improper_rows():
    """the improper rows of parm10.dat and frcmod.ff14SB in the order of their atoms (the frcmod wins): {(t1, t2, tc, t4):
    (PK, phase, PN)}"""
    out = {}
    L = open(os.path.join(LEAP, "parm", "parm10.dat")).read().splitlines()
    k, blocks = 1, {}
    for sec in ("mass", "-", "bond", "angle", "dihe", "impr"):
        if sec == "-":
            k += 1
            continue
        rows = []
        while k < len(L) and L[k].strip():
            rows.append(L[k])
            k += 1
        k += 1
        blocks[sec] = rows
    rows = blocks["impr"]
    sec = None
    for line in open(os.path.join(LEAP, "parm", "frcmod.ff14SB")).read().splitlines()[1:]:
        if len(line.split()) == 1 and line.strip()[:4] in ("MASS", "BOND", "ANGL", "DIHE", "IMPR", "NONB"):
            sec = line.strip()[:4]                # the headers: MASS BOND ANGL(E) DIHE(DRAL) IMPR(OPER) NONB(ON)
        elif line.strip() and sec == "IMPR":
            rows.append(line)
    for line in rows:
        w = line[11:].split()
        out[tuple(x.strip() for x in line[:11].split("-"))] = (float(w[0]), float(w[1]), int(float(w[2])))
    return out


def openmm_tables():
    """the same from OpenMM's amber14/protein.ff14SB.xml (kJ/mol, nm, rad; harmonic k/2)"""
    root = ET.parse(os.path.join(os.path.dirname(app.__file__), "data", "amber14", "protein.ff14SB.xml")).getroot()
    nm = lambda t: t[len("protein-"):] if t.startswith("protein-") else (t or "X")      # noqa: E731
    cls = {t.get("name"): t.get("class") for t in root.find("AtomTypes")}
    T = {}
    for a in root.find("NonbondedForce").findall("Atom"):
        T[nm(cls.get(a.get("type"), a.get("type")))] = (float(a.get("epsilon")) / 4.184, float(a.get("sigma")) * 10)
    at = lambda e, i: nm(cls.get(e.get(f"type{i}"), e.get(f"type{i}")) if e.get(f"type{i}") else e.get(f"class{i}") or "")  # noqa: E731
    B = {(at(b, 1), at(b, 2)): (float(b.get("k")) / 2 / 4.184 / 100, float(b.get("length")) * 10)
         for b in root.find("HarmonicBondForce")}
    A = {(at(a, 1), at(a, 2), at(a, 3)): (float(a.get("k")) / 2 / 4.184, math.degrees(float(a.get("angle"))))
         for a in root.find("HarmonicAngleForce")}
    D, I = {}, {}
    for p in root.find("PeriodicTorsionForce"):
        k = tuple(at(p, i) for i in range(1, 5))
        terms, i = [], 1
        while p.get(f"k{i}") is not None:
            terms.append((float(p.get(f"k{i}")) / 4.184, int(p.get(f"periodicity{i}")), math.degrees(float(p.get(f"phase{i}")))))
            i += 1
        if p.tag == "Proper":
            D[k] = terms
        else:                                     # OpenMM: class1 is the central atom: (class2, class3, central, class4)
            I[(k[1], k[2], k[0], k[3])] = terms
    return T, B, A, D, I


def check(T, B, A, D, I):
    """every value of the library against OpenMM's conversion: the differences (relative 1e-6, or 1e-6 absolute)"""
    oT, oB, oA, oD, oI = openmm_tables()
    close = lambda a, b: abs(a - b) <= 1e-6 * max(1.0, abs(a), abs(b))                     # noqa: E731
    out = dict(types=[], bonds=[], angles=[], dihedrals=[], impropers=[], counts={})
    for t, v in T.items():
        o = oT.get(t)
        if o is None or not (close(v["epsilon"], o[0]) and (v["epsilon"] == 0.0 or close(v["sigma"], o[1]))):
            out["types"].append(f"{t}: {v['epsilon']} {v['sigma']} / {o}")
    for name, mine, theirs in (("bonds", B, oB), ("angles", A, oA)):
        for k, v in mine.items():
            o = theirs.get(k) or theirs.get(tuple(reversed(k)))
            if o is None or not all(close(x, y) for x, y in zip(v, o)):
                out[name].append(f"{'-'.join(k)}: {v} / {o}")
    for k, v in D.items():
        o = oD.get(k) or oD.get(tuple(reversed(k)))
        o = sorted(t for t in (o or []) if t[0] != 0.0)
        v = sorted(t for t in v if t[0] != 0.0)
        if len(o) != len(v) or not all(close(a[0], b[0]) and a[1] == b[1] and close(a[2], b[2]) for a, b in zip(v, o)):
            out["dihedrals"].append(f"{'-'.join(k)}: {v} / {o}")
    out["impropers_other_order_in_openmm"] = []
    for k, v in I.items():
        o = oI.get(k)
        if o is None:                             # OpenMM may list the outer atoms in another order
            same = [x for x in oI if x[2] == k[2] and sorted((x[0], x[1], x[3])) == sorted((k[0], k[1], k[3]))]
            o = oI[same[0]] if len(same) == 1 else None
            if o is not None:
                out["impropers_other_order_in_openmm"].append(f"{'-'.join(k)} / {'-'.join(same[0])}")
        if o is None or len(o) != 1 or not (close(v[0], o[0][0]) and v[2] == o[0][1]
                                          and v[1] == (-1 if abs(o[0][2] - 180) < 1e-6 else 1)):
            out["impropers"].append(f"{'-'.join(k)}: {v} / {o}")
    # and the other way: every row of OpenMM with a non-zero term must be in the library
    out["openmm_rows_not_in_library"] = miss = []
    for name, mine, theirs in (("types", T, oT), ("bonds", B, oB), ("angles", A, oA), ("dihedrals", D, oD)):
        for k, v in theirs.items():
            if name == "dihedrals" and all(t[0] == 0.0 for t in v):
                continue
            if k not in mine and (name == "types" or tuple(reversed(k)) not in mine):
                miss.append(f"{name}: {k if name == 'types' else '-'.join(k)} {v}")
    for k, v in oI.items():
        if any(t[0] != 0.0 for t in v) and not any(x[2] == k[2] and sorted((x[0], x[1], x[3])) == sorted((k[0], k[1], k[3]))
                                                   for x in I):
            miss.append(f"impropers: {'-'.join(k)} {v}")
    out["counts"] = dict(library=dict(types=len(T), bonds=len(B), angles=len(A), dihedrals=len(D), impropers=len(I)),
                         openmm=dict(types=len(oT), bonds=len(oB), angles=len(oA), dihedrals=len(oD), impropers=len(oI)))
    return out


HEADER = """# envff library: AMBER ff14SB for proteins (Maier et al. 2015), with TIP3P water and ions (it extends tip3p).
# The parameters are those tleap loads for leaprc.protein.ff14SB: parm10.dat and frcmod.ff14SB of AmberTools 26, read by
# ParmEd (examples/amber14sb/make_library_txt.py), for the atom types of the residues of amino12.lib, aminoct12.lib and
# aminont12.lib.  The rows are those of OpenMM's amber14/protein.ff14SB.xml (checked both ways, every value).  The improper
# rows keep the order of the atoms of the files, as tleap uses them.  HO has no LJ (epsilon 0; its sigma 1 is a placeholder).
#
# The types come from the SOAP of every atom (its atoms within 4 bonds).  The charges of ff14SB belong to the residue,
# so the molecules are cut at the peptide bonds ([fragments] cut = C N): every atom takes the type and charge of the
# reference atom whose residue is the same (its atoms of each type at each bond distance, up to 12 bonds).
# References: hen egg-white lysozyme (1AKI) and T4 lysozyme (2LZM), every amino acid and HID, HIE, HIP at an N and a
# C terminus, ACE / NME caps, HID HIE HIP ASH GLH LYN CYS in capped fragments, disulfides (CYX), all typed by tleap
# (examples/amber14sb/make_refs.py).  Not included: CYM, HYP, NHE caps, an N-terminal CYX, other residues, ligands.
# 1-4 pairs: special_bonds amber (LJ 1/2, Coulomb 1/1.2); LJ mixing: Lorentz-Berthelot (from tip3p).

[library]
name      = amber14sb
extends   = tip3p
reference = J. A. Maier, C. Martinez, K. Kasavajhala, L. Wickstrom, K. E. Hauser, C. Simmerling, J. Chem. Theory Comput. 11, 3696 (2015); TIP3P and ions: see tip3p

[fragments]
cut   = C N
depth = 12

"""

if __name__ == "__main__":
    p, used, lib = leap_params()
    T, B, A, D, I = tables(p, used)
    chk = check(T, B, A, D, I)
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    json.dump(chk, open(os.path.join(HERE, "results", "parameters_check.json"), "w"), indent=1)
    print("differences from OpenMM:", {k: len(v) for k, v in chk.items() if k != "counts"}, chk["counts"],
          chk["impropers_other_order_in_openmm"])
    old = open(os.path.join(OUT, "amber14sb.txt")).read() if os.path.isfile(os.path.join(OUT, "amber14sb.txt")) else ""
    bl = old.split("[bond_lengths]")[1].split("\n[")[0] if "[bond_lengths]" in old else "\n"
    refs = sorted(os.path.basename(f) for f in glob.glob(os.path.join(OUT, "amber14sb", "*.extxyz")))
    with open(os.path.join(OUT, "amber14sb.txt"), "w") as f:
        f.write(HEADER)
        f.write("[bond_lengths]" + bl.rstrip("\n") + "\n\n")
        f.write("[types]\n# type  element  mass  epsilon(kcal/mol)  sigma(A)\n")
        for t, v in T.items():
            f.write(f"{t:6s} {v['element']:3s} {g(v['mass']):>9s} {g(v['epsilon']):>14s} {g(v['sigma']):>14s}\n")
        f.write("\n[bonds]\n# t1 t2  K(kcal/mol/A^2)  r0(A)       E = K (r - r0)^2\n")
        for k, v in sorted(B.items()):
            f.write(f"{k[0]:5s} {k[1]:5s} {g(v[0]):>12s} {g(v[1]):>10s}\n")
        f.write("\n[angles]\n# t1 t2 t3  K(kcal/mol/rad^2)  theta0(deg)       E = K (theta - theta0)^2\n")
        for k, v in sorted(A.items()):
            f.write(f"{k[0]:5s} {k[1]:5s} {k[2]:5s} {g(v[0]):>12s} {g(v[1]):>12s}\n")
        f.write("\n[dihedrals]\n# t1 t2 t3 t4  K1 n1 d1 [K2 n2 d2 ...]   E = sum K [1 + cos(n phi - d)] (kcal/mol, deg); "
                "X = any type; terms with K = 0 left out\n")
        for k, terms in D.items():
            terms = [t for t in terms if t[0] != 0.0]
            f.write(" ".join(f"{x:5s}" for x in k) + "  " + "  ".join(f"{g(K)} {n} {g(d)}" for K, n, d in terms) + "\n")
        f.write("\n[impropers]\n# t1 t2 tc t4  K d n   tc = the central atom; E = K [1 + d cos(n phi)]\n")
        for k, v in I.items():
            f.write(" ".join(f"{x:5s}" for x in k) + f"  {g(v[0])} {v[1]} {v[2]}\n")
        f.write("\n[references]\n" + "".join(f"amber14sb/{r}\n" for r in refs))
    print(f"wrote {OUT}/amber14sb.txt: {len(T)} types, {len(B)} bonds, {len(A)} angles, {len(D)} dihedrals, {len(I)} "
          f"impropers, {len(refs)} references")
