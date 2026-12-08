"""The references of the library gaff2 and the test structures, with their GAFF2 types (antechamber) and charges (the bond
charge increments of bci.json).

    python make_refs.py LIBDIR TESTDIR [P ...]     (AmberTools, ParmEd, OpenMM, rdkit, openbabel; LIBDIR = ../../src/envff/libraries)

References (LIBDIR/gaff2/*.extxyz, listed in [references] of LIBDIR/gaff2.txt), for each polymer of polymers.POLYMERS: a
5-mer as built (Open Babel, an extended chain, then minimised with GAFF2), another 5-mer (another tacticity) after 10 ps of
MD at 413 K in vacuum, an 8-mer as built, and 5 frames (10 to 50 ps) of MD at 413 K in vacuum of another 8-mer (the chain
folds up: the conformations of a melt).  PET, PC, PEEK, PIM and PU, whose repeat units have 22 to 49 atoms, have 3-mers
and 5-mers in place of the 5-mers and 8-mers.  With EPOXY (or no polymer given), the references of the epoxy network:
capped fragments of epoxy/network_A.extxyz and the two monomers, with MD frames (epoxy.references).  With EXTRA (or no
polymer given), 38 extra references for environments that the oligomers miss (turned esters of PLA and PET, PAM at
600 K and turned OH of cellulose and PVA; see below).  For each of the 4 pairs of polymers of the test copolymers, 6 copolymer
8-mers whose sequences hold every triad of units and every pair of units at each end (COPOLY_REFS).
Test structures (TESTDIR/*.extxyz with the GAFF2 types and charges, and *.json with the molecules), none of them a reference:
a long chain of each polymer (PE C100, PET and PC 8 repeat units, PA6 and PCL 12, the others 20; another tacticity), four
random copolymers, and the last frame of 10 ps of MD at 413 K and at 600 K in vacuum of each long chain.  The amorphous
cells are made by make_cells.py.  The types of a test structure come from antechamber on the whole test molecule, and its
charges from the increments, not from the references.  Open Babel's --gen3d is not deterministic: a new run gives other
(equally good) structures; a structure with a bond through a ring is built again (amber.built).

The rows that parmchk2 adds to gaff2.dat for the references are written to frcmod.polymers, and the whole library file is
written again (make_library_txt.py) with the new [references].  With polymers P given, only their references and long
chains, and the copolymers with one of them, are made; the [references] lines of the other polymers are kept."""
import collections
import json
import os
import re

import numpy as np

import amber
import make_library_txt as ML
import polymers as P

ARGS = amber.args()
LIB, T = (os.path.abspath(x) for x in ARGS[0:2])
SEL = ARGS[2:] or list(P.POLYMERS) + ["EPOXY", "EXTRA"]
EPOXY = "EPOXY" in SEL                                          # the references cut from the epoxy network (epoxy.py)
EXTRA = "EXTRA" in SEL                                          # the extra references (below)
SEL = [p for p in SEL if p not in ("EPOXY", "EXTRA")]
assert set(SEL) <= set(P.POLYMERS), sorted(set(SEL) - set(P.POLYMERS))
FF, DAT = amber.FF, amber.FF + ".dat"
REF = os.path.join(LIB, FF)
os.makedirs(REF, exist_ok=True)
os.makedirs(T, exist_ok=True)
BIG = ("PET", "PC", "PEEK", "PIM", "PU")                          # the polymers with big repeat units
SHORT, LONG = dict.fromkeys(BIG, 3), dict.fromkeys(BIG, 5)       # their 5-mers and 8-mers
CHAIN = {"PE": 50, "PET": 8, "PC": 8, "PA6": 12, "PCL": 12,      # repeat units of the long chains (test), default 20
         "PEEK": 6, "PIM": 5, "PU": 5, "CEL": 10, "CHI": 10}
frcmod = collections.defaultdict(dict)                          # section -> {parameter line: polymer}


def report(kind, name, q, box=None):
    print(f"{kind} {name:20s} {len(q):5d} atoms  net {np.sum(q):+.6f}" + (f"  box {box[0]:.2f} A" if box is not None else ""),
          flush=True)


def collect(p, mol, xyz, types, q):
    """the rows parmchk2 adds for this molecule (-> frcmod.polymers)"""
    for s, rows in amber.frcmod_rows(amber.parmchk2(*mol, xyz, types, q)).items():
        for r in rows:
            frcmod[s].setdefault(r, p)


def chain(smi, temp=None, n=1, seed=0):
    """a chain from its SMILES, minimised, and n frames (every 10 ps) of MD at temp: (elements, bonds), positions, SMILES of
    the 3D structure, types, charges, frames.  A broken structure (a bond through a ring) is built again."""
    for k in range(5):
        mol, xyz, smi3, types, q = amber.built(smi)
        try:
            frames = amber.md(mol, xyz, types, q, temp=temp, every_ps=10.0, n=n, seed=seed) if temp else []
            return mol, xyz, smi3, types, q, frames
        except amber.Broken as e:
            print(f"  built again ({e})", flush=True)
    raise amber.Broken(smi)


# ------------------------------------------------------------------ references
refs = {}
for p in SEL:
    refs[p] = []
    n5, n8 = SHORT.get(p, 5), LONG.get(p, 8)
    for n, seed, md in ((n5, 1, False), (n5, 2, True), (n8, 3, False)):
        mol, xyz, smi3, types, q, frames = chain(P.chain_smiles(p, n, seed=seed), temp=413.0 if md else None, seed=seed)
        xyz = frames[0] if md else xyz
        name = f"{p}_{n}mer" + ("_md413K" if md else "")
        P.save(os.path.join(REF, name + ".extxyz"), [mol], xyz, types, q, comment=f"{P.POLYMERS[p]}, {n}-mer"
               + (", 10 ps at 413 K" if md else ""), smiles=[smi3])
        collect(p, mol, xyz, types, q)
        refs[p].append(f"{FF}/{name}.extxyz")
        report("ref ", name, q)
    # the conformations of a melt: 5 frames (10 to 50 ps) of MD at 413 K in vacuum of another 8-mer, which folds up
    mol, xyz, smi3, types, q, frames = chain(P.chain_smiles(p, n8, seed=4), temp=413.0, n=5, seed=4)
    for k, x in enumerate(frames):
        name = f"{p}_{n8}mer_md413K_{k + 1}"
        P.save(os.path.join(REF, name + ".extxyz"), [mol], x, types, q,
               comment=f"{P.POLYMERS[p]}, {n8}-mer, {10 * (k + 1)} ps at 413 K", smiles=[smi3])
        refs[p].append(f"{FF}/{name}.extxyz")
        report("ref ", name, q)
    collect(p, mol, xyz, types, q)

# the epoxy network: capped fragments of a network made by epoxy.py (epoxy/network_A.extxyz) and the two monomers
if EPOXY:
    import epoxy
    refs["epoxy"] = []
    for name, mols, xyz, types, q, comment in epoxy.references(os.path.join(epoxy.HERE, "epoxy", "network_A.extxyz")):
        P.save(os.path.join(REF, name + ".extxyz"), mols, xyz, types, q, comment=comment)
        if not re.search(r"_md413K_[2-9]$", name):
            off = 0
            for el, b in mols:
                collect("epoxy", (el, b), xyz[off:off + len(el)], types[off:off + len(el)], q[off:off + len(el)])
                off += len(el)
        refs["epoxy"].append(f"{FF}/{name}.extxyz")
        report("ref ", name, q)

# extra references (since 2.2.0), for environments that the oligomers above miss and that the typing test found (it
# stopped there on a molecule whose charge was not a whole number): an ester turned out of its plane, which Open Babel
# builds now and then (the long PLA chain of the test has one, with O=C-O-C at 124 degrees), PAM at 600 K, and the OH of
# cellulose and PVA turned (the cellulose cell).
def dihedral(x, a, b, c, d):
    """the dihedral a-b-c-d (degrees)"""
    b0, b1, b2 = x[a] - x[b], x[c] - x[b], x[d] - x[c]
    b1 = b1 / np.linalg.norm(b1)
    v, w = b0 - (b0 @ b1) * b1, b2 - (b2 @ b1) * b1
    return float(np.degrees(np.arctan2(np.cross(b1, v) @ w, v @ w)))


def ester_twisted(mol, xyz, types, q, phi1, phi2, which=2):
    """xyz with an ester turned about its C-O bond to O=C-O-C = phi1 and about its O-C bond to C-O-C-C = phi2 (degrees),
    minimised with GAFF2 with these two torsions held (held): the ester with the which-th fewest atoms on one side of its
    C-O bond (that side is turned)"""
    el, bonds = mol
    nb = amber.neighbours(len(el), bonds)
    esters = []
    for o in (a for a, t in enumerate(types) if t == "os"):
        for c in (c for c in nb[o] if types[c] == "c"):
            ca = next(x for x in nb[o] if x != c)
            oc = next(x for x in nb[c] if types[x] == "o")
            cp = next((x for x in nb[ca] if x != o and el[x] != "H"), None)
            seen, todo = {o}, [o]                                # the side of o when the bond c-o is cut
            while todo:
                for y in nb[todo.pop()]:
                    if y not in seen and y != c:
                        seen.add(y)
                        todo.append(y)
            side = seen if len(seen) <= len(el) / 2 else set(range(len(el))) - seen
            esters.append((len(side), oc, c, o, ca, cp, side))
    _, oc, c, o, ca, cp, side = sorted(esters, key=lambda e: e[0])[which]
    assert cp is not None, "an ester of the backbone"
    x = np.array(xyz, dtype=float)
    axis = (x[o] - x[c]) / np.linalg.norm(x[o] - x[c])
    k = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    best = None
    for sign in (1.0, -1.0):                                    # the turn that gives phi1
        a = np.radians(phi1 - dihedral(x, oc, c, o, ca)) * sign
        R = np.eye(3) + np.sin(a) * k + (1 - np.cos(a)) * k @ k
        y = x.copy()
        idx = sorted(side)
        y[idx] = (y[idx] - x[o]) @ R.T + x[o]
        err = abs((dihedral(y, oc, c, o, ca) - phi1 + 180.0) % 360.0 - 180.0)
        if best is None or err < best[0]:
            best = (err, y)
    y = held(mol, best[1], types, q, [((oc, c, o, ca), phi1), ((c, o, ca, cp), phi2)])
    return y, (None if y is None else (dihedral(y, oc, c, o, ca), dihedral(y, c, o, ca, cp)))


def held(mol, xyz, types, q, torsions):
    """xyz minimised with GAFF2 with the torsions held at their angles: [((a, b, c, d), degrees)], 1000 kJ/mol [1 - cos];
    None if a bond came out more than 0.1 A longer or shorter than in xyz"""
    import openmm as mm
    from openmm import unit
    s, _, _ = amber.prmtop(*mol, xyz, types, q)
    sysm = amber.system(s)
    f = mm.CustomTorsionForce("1000*(1-cos(theta-theta0))")
    f.addPerTorsionParameter("theta0")
    for t4, phi in torsions:
        f.addTorsion(*t4, [np.radians(phi)])
    sysm.addForce(f)
    ctx = amber._context(sysm, mm.VerletIntegrator(0.001))
    ctx.setPositions(np.asarray(xyz) * 0.1)
    mm.LocalEnergyMinimizer.minimize(ctx, 1.0, 5000)
    y = np.array(ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.angstrom))
    x = np.asarray(xyz)
    stretch = max(abs(np.linalg.norm(y[i] - y[j]) - np.linalg.norm(x[i] - x[j])) for i, j in mol[1])
    return None if stretch > 0.1 else y           # None: a bond stretched by 0.1 A (the torsions held against a clash)


if EXTRA:
    refs["extra"] = []

    def extra(name, mol, x, types, q, comment, smi3):
        P.save(os.path.join(REF, name + ".extxyz"), [mol], x, types, q, comment=comment, smiles=[smi3])
        refs["extra"].append(f"{FF}/{name}.extxyz")
        report("ref ", name, q)

    # PLA and PET: a 5-mer (PET: 3-mer) with an ester of the backbone turned: O=C-O-C at 60 to 300 degrees (0 is the
    # usual cis ester of the other references) and C-O-C-C at 60, 180 and 300 degrees, each minimised with the two
    # torsions held (15 structures each).  With PLA alone, an ester of the PET cell, bent in its 600 K MD, came out nearer
    # a turned PLA ester than any PET ester.
    for p, n in (("PLA", 5), ("PET", 3)):
        mol, xyz, smi3, types, q, _ = chain(P.chain_smiles(p, n, seed=5))
        for p1 in (60, 120, 180, 240, 300):
            for p2 in (60, 180, 300):
                x, d = ester_twisted(mol, xyz, types, q, p1, p2)
                if x is None:
                    print(f"  {p} {p1} {p2}: left out (a bond stretched by the torsions held)", flush=True)
                    continue
                extra(f"extra_{p}_{n}mer_ester_{p1}_{p2}", mol, x, types, q,
                      f"{P.POLYMERS[p]}, {n}-mer, an ester turned to O=C-O-C {p1} and C-O-C-C {p2} degrees", smi3)
                print(f"  O=C-O-C {d[0]:.0f}, C-O-C-C {d[1]:.0f} degrees", flush=True)
        collect("extra", mol, xyz, types, q)
    # PAM: 3 frames (10, 20 and 30 ps) of MD at 600 K in vacuum of a 20-mer
    mol, xyz, smi3, types, q, frames = chain(P.chain_smiles("PAM", 20, seed=7), temp=600.0, n=3, seed=7)
    for k, f in enumerate(frames):
        extra(f"extra_PAM_20mer_md600K_{k + 1}", mol, f, types, q,
              f"{P.POLYMERS['PAM']}, 20-mer, {10 * (k + 1)} ps at 600 K", smi3)
    collect("extra", mol, xyz, types, q)
    # cellulose and PVA: a 5-mer of cellulose and an 8-mer of PVA with every OH turned to H-O-C-H 60, 180 and 300
    # degrees, minimised with these torsions held (3 structures each).  An OH of the cellulose cell was nearer the OH of
    # PVA than any cellulose OH; with the turned OH of cellulose alone, an OH of the PVA cell went the other way.
    for p, n in (("CEL", 5), ("PVA", 8)):
        mol, xyz, smi3, types, q, _ = chain(P.chain_smiles(p, n, seed=6))
        el, bonds = mol
        nb = amber.neighbours(len(el), bonds)
        oh = [(next(h for h in nb[o] if types[h] == "ho"), o, c, next(h for h in nb[c] if el[h] == "H"))
              for o in range(len(el)) if types[o] == "oh"
              for c in nb[o] if el[c] == "C" and any(el[h] == "H" for h in nb[c])]
        for phi in (60, 180, 300):
            x = held(mol, xyz, types, q, [(t4, phi) for t4 in oh])
            if x is None:
                print(f"  {p} OH {phi}: left out (a bond stretched by the torsions held)", flush=True)
                continue
            extra(f"extra_{p}_{n}mer_OH_{phi}", mol, x, types, q,
                  f"{P.POLYMERS[p]}, {n}-mer, every OH turned to H-O-C-H {phi} degrees", smi3)
        collect("extra", mol, xyz, types, q)

# copolymers: the charge of an atom depends on the atoms within 3 bonds, so an atom near a junction of two kinds of units
# has its own charge.  For each pair of the test copolymers, 8-mers whose sequences hold every triad of units and every
# pair of units at each end: one as built, one after 10 ps at 413 K, 3 frames of MD at 413 K of one, one more as built.
COPOLY_REFS = {"copoly_EP": ("PE", "PP"), "copoly_MMA_MA": ("PMMA", "PMA"), "copoly_S_MMA": ("PS", "PMMA"),
               "copoly_VC_VAc": ("PVC", "PVAc")}
SEQUENCES = ("AABABBBA", "BBABAAAB", "ABBAABAA", "BAABBABB")   # (as built, 10 ps MD, 3 MD frames, as built)
for c, (pa, pb) in COPOLY_REFS.items():
    if not {pa, pb} & set(SEL):
        continue
    refs[c] = []
    for k, seq in enumerate(SEQUENCES):
        units = [pa if x == "A" else pb for x in seq]
        mol, xyz, smi3, types, q, frames = chain(P.chain_smiles(None, len(units), seed=100 + k, units=units),
                                                 temp=None if k in (0, 3) else 413.0, n=1 if k == 1 else 3, seed=100 + k)
        frames = frames or [xyz]
        for f, x in enumerate(frames):
            name = f"{c}_8mer_{seq}" + ("" if k in (0, 3) else "_md413K" if k == 1 else f"_md413K_{f + 1}")
            P.save(os.path.join(REF, name + ".extxyz"), [mol], x, types, q, smiles=[smi3],
                   comment=f"{pa}-{pb} copolymer {seq.replace('A', pa[1:] + ' ').replace('B', pb[1:] + ' ').strip()}"
                   + ("" if k in (0, 3) else f", {10 * (f + 1)} ps at 413 K"))
            refs[c].append(f"{FF}/{name}.extxyz")
            report("ref ", name, q)
        collect(c, mol, xyz, types, q)

# frcmod.polymers: the rows of parmchk2 for the references (with those of the polymers not made now, from the file)
FRCMOD = ML.FRCMOD()
old = ML.read_parm(FRCMOD, frcmod=True) if os.path.isfile(FRCMOD) and set(SEL) != set(P.POLYMERS) else None
L = [f"parmchk2 (-s {FF}) for the references of the library {FF} (examples/gaff2/make_refs.py): the rows not in {DAT}"]
for s, name in (("MASS", "mass"), ("BOND", "bond"), ("ANGLE", "angle"), ("DIHE", "dihe"), ("IMPROPER", "impr"),
                ("NONBON", "nonbon")):
    L.append(s)
    rows = dict.fromkeys(frcmod.get(s, {}))
    if old:                                                # keep the rows of the file (other polymers)
        txt = amber.frcmod_rows(open(FRCMOD).read())
        rows.update(dict.fromkeys(txt.get(s, [])))
    # sorted by their types; the rows of one torsion with several terms stay in their order (PN < 0 but the last)
    L += sorted(rows, key=lambda r: r.split("  ")[0].replace(" ", ""))
    L.append("")
open(FRCMOD, "w").write("\n".join(L) + "\n")
print("frcmod.polymers:", {s: len(v) for s, v in frcmod.items()})

# [references]: the lines of the polymers made now, and those of the others as they were, in the order of polymers.POLYMERS
txt = os.path.join(LIB, f"{FF}.txt")
lib = open(txt).read() if os.path.isfile(txt) else ""
old_refs = {}
m = re.search(r"^\[references\](.*)", lib, flags=re.S | re.M)
if m:
    for line in m.group(1).splitlines():
        line = line.split("#", 1)[0].strip()
        if line:
            base = os.path.basename(line.split()[0])
            g = re.match(r"(.+?)_\d+mer", base)
            old_refs.setdefault("extra" if base.startswith("extra_") else g.group(1) if g else base.split("_")[0],
                                []).append(line)
lines = [x for p in list(P.POLYMERS) + list(COPOLY_REFS) + ["epoxy", "extra"]
         for x in (refs[p] if p in refs else old_refs.get(p, []))]
if "[bond_lengths]" in lib:                                # keep the bond lengths of the file
    ML.BOND_LENGTHS[:] = lib.split("[bond_lengths]", 1)[1].split("\n[", 1)[0].strip("\n").splitlines()
open(txt, "w").write(ML.library(f"\n# oligomers with the {ML.HEADER[FF][1]} types of antechamber and the charges of the "
                                "increments (examples/gaff2/make_refs.py)\n" + "\n".join(lines) + "\n"))

# ------------------------------------------------------------------ test structures
test_frcmod = collections.defaultdict(set)
chains = {f"chain_{p}": P.chain_smiles(p, CHAIN.get(p, 20), seed=11) for p in SEL}
seeds = {f"chain_{p}": k for k, p in enumerate(P.POLYMERS)}
COPOLYMERS = {                                         # name -> (polymers, number of units, seed of the units)
    "copoly_EP": (("PE", "PP"), 30, 5), "copoly_MMA_MA": (("PMMA", "PMA"), 20, 6),
    "copoly_S_MMA": (("PS", "PMMA"), 16, 7), "copoly_VC_VAc": (("PVC", "PVAc"), 20, 8)}
for k, (name, (ps, n, s)) in enumerate(COPOLYMERS.items()):
    if set(ps) & set(SEL):
        chains[name] = P.chain_smiles(None, n, seed=12 + k, units=list(np.random.default_rng(s).choice(ps, n)))
for name, smi in chains.items():
    mol, xyz, smi3, types, q, _ = chain(smi)
    P.save(os.path.join(T, name + ".extxyz"), [mol], xyz, types, q, comment=name, smiles=[smi3])
    for s, rows in amber.frcmod_rows(amber.parmchk2(*mol, xyz, types, q)).items():
        test_frcmod[s] |= set(rows)
    report("test", name, q)
    if name.startswith("chain_"):
        k = seeds[name]
        for temp, seed in ((413.0, 30 + k), (600.0, 60 + k)):           # MD frames: the melt temperature, and hot
            x = amber.md(mol, xyz, types, q, temp=temp, every_ps=10.0, n=1, seed=seed)[0]
            md = f"md{temp:.0f}K_" + name[6:]
            P.save(os.path.join(T, md + ".extxyz"), [mol], x, types, q, comment=f"{name} after 10 ps at {temp:.0f} K",
                   smiles=[smi3])
            report("test", md, q)
ref_rows = amber.frcmod_rows(open(FRCMOD).read())
extra = {s: sorted(v - set(ref_rows.get(s, []))) for s, v in test_frcmod.items() if v - set(ref_rows.get(s, []))}
print("parmchk2 rows of the test molecules that the references do not have:", json.dumps(extra) if extra else "none")
