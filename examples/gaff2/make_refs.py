"""The references of the library gaff2 and the test structures, with their GAFF2 types (antechamber) and charges (the bond
charge increments of bci.json).

    python make_refs.py LIBDIR TESTDIR [P ...]     (AmberTools, ParmEd, OpenMM, rdkit, openbabel; LIBDIR = ../../src/envff/libraries)

References (LIBDIR/gaff2/*.extxyz, listed in [references] of LIBDIR/gaff2.txt), for each polymer of polymers.POLYMERS: a
5-mer as built (Open Babel, an extended chain, then minimised with GAFF2), another 5-mer (another tacticity) after 10 ps of
MD at 413 K in vacuum, an 8-mer as built, and 5 frames (10 to 50 ps) of MD at 413 K in vacuum of another 8-mer (the chain
folds up: the conformations of a melt).  PET and PC, whose repeat units have 22 and 33 atoms, have 3-mers and 5-mers in
place of the 5-mers and 8-mers.  For each of the 4 pairs of polymers of the test copolymers, 6 copolymer 8-mers whose
sequences hold every triad of units and every pair of units at each end (COPOLY_REFS).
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
SEL = ARGS[2:] or list(P.POLYMERS)
assert set(SEL) <= set(P.POLYMERS), sorted(set(SEL) - set(P.POLYMERS))
FF, DAT = amber.FF, amber.FF + ".dat"
REF = os.path.join(LIB, FF)
os.makedirs(REF, exist_ok=True)
os.makedirs(T, exist_ok=True)
SHORT, LONG = {"PET": 3, "PC": 3}, {"PET": 5, "PC": 5}          # the 5-mers and 8-mers of the polymers with big units
CHAIN = {"PE": 50, "PET": 8, "PC": 8, "PA6": 12, "PCL": 12}      # repeat units of the long chains (test), default 20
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
            old_refs.setdefault(re.match(r"(.+?)_\d+mer", os.path.basename(line.split()[0])).group(1), []).append(line)
lines = [x for p in list(P.POLYMERS) + list(COPOLY_REFS) for x in (refs[p] if p in refs else old_refs.get(p, []))]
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
