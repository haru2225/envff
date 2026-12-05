"""The references of the library trappe_ua and the test structures, typed by Foyer (TraPPE-UA, trappe-ua.xml).

    python make_refs.py LIBDIR TESTDIR        (rdkit, openbabel, foyer, openmm; LIBDIR = ../../src/envff/libraries)

The chains are those of ../oplsaa/make_refs.py (the same SMILES) as united atoms: the all-atom chain of Open
Babel without its H (uapolymers.united), minimised and run with Foyer's TraPPE-UA in OpenMM.
References (LIBDIR/trappe_ua/*.extxyz, listed in [references] of LIBDIR/trappe_ua.txt), for PE, PP, PIB and poly(1-butene):
a 5-mer as built and minimised, another 5-mer (another tacticity) after 10 ps of MD at 413 K in vacuum, an 8-mer as built,
and 5 frames (10 to 50 ps) of MD at 413 K in vacuum of another 8-mer.
Test structures (TESTDIR/*.extxyz with Foyer's types and charges, and *.json with the molecules), none of them a reference:
a long chain of each polymer (PE C100, the others 20 repeat units, another tacticity), two random copolymers
(ethylene-propylene and ethylene-1-butene, those of ../oplsaa), and the last frame of 10 ps of MD at 413 K and at 600 K in
vacuum of each long chain.  The amorphous cells are made by make_cells.py.  The bond length of C-C written in
[bond_lengths] is halfway between the longest bond and the shortest distance of two C not bonded in the references."""
import os
import re
import sys

import numpy as np

import uapolymers as U

LIB, T = (os.path.abspath(x) for x in sys.argv[1:3])
REF = os.path.join(LIB, "trappe_ua")
os.makedirs(REF, exist_ok=True)
os.makedirs(T, exist_ok=True)


def report(kind, name, s):
    q = np.array([a.charge for a in s.atoms])
    miss = U.missing_dihedrals(s)
    print(f"{kind} {name:18s} {len(q):5d} sites  net {q.sum():+.4f}" + (f"  no torsion: {dict(miss)}" if miss else ""),
          flush=True)


# ------------------------------------------------------------------ references
refs = []
for p in U.POLYMERS:
    for n, seed, md in ((5, 1, False), (5, 2, True), (8, 3, False)):
        mol, xyz, smi3 = U.united(U.chain_smiles(p, n, seed=seed))
        xyz = U.relax(mol, xyz)
        if md:
            xyz = U.shake_up(mol, xyz, temp=413.0, ps=10.0, seed=seed)
        name = f"{p}_{n}mer" + ("_md413K" if md else "")
        s = U.save(os.path.join(REF, name + ".extxyz"), [mol], xyz, comment=f"{U.POLYMERS[p]}, {n}-mer, united atoms"
                   + (", 10 ps at 413 K" if md else ""), smiles=[smi3])
        refs.append(f"trappe_ua/{name}.extxyz")
        report("ref ", name, s)
    mol, xyz, smi3 = U.united(U.chain_smiles(p, 8, seed=4))
    for k, x in enumerate(U.frames(mol, U.relax(mol, xyz), temp=413.0, every_ps=10.0, n=5, seed=4)):
        name = f"{p}_8mer_md413K_{k + 1}"
        s = U.save(os.path.join(REF, name + ".extxyz"), [mol], x,
                   comment=f"{U.POLYMERS[p]}, 8-mer, united atoms, {10 * (k + 1)} ps at 413 K", smiles=[smi3])
        refs.append(f"trappe_ua/{name}.extxyz")
        report("ref ", name, s)

# the C-C bond length: halfway between the longest bond and the shortest distance of two C not bonded (within 4 A)
longest, shortest = 0.0, np.inf
for r in refs:
    mols, xyz, _, _, _ = U.load(os.path.join(LIB, r))
    b = mols[0][1]
    d = np.linalg.norm(xyz[:, None] - xyz[None], axis=-1)
    bonded = np.zeros(d.shape, bool)
    for i, j in b:
        bonded[i, j] = bonded[j, i] = True
    longest = max(longest, float(d[bonded].max()))
    np.fill_diagonal(d, np.inf)
    shortest = min(shortest, float(d[~bonded].min()))
assert longest < shortest
row = f"C  C   {0.5 * (longest + shortest):.2f}   # {longest:.3f}  {shortest:.3f}"
print(f"C-C: longest bond {longest:.3f} A, shortest distance not bonded {shortest:.3f} A -> {row}")

txt = os.path.join(LIB, "trappe_ua.txt")
lib = open(txt).read()
lib = re.sub(r"^\[bond_lengths\].*?^\[lammps\]",
             "[bond_lengths]\n# E1 E2 r(A): two atoms of these elements nearer than r are bonded (step 1): halfway between the"
             "\n# longest bond (d_b) and the shortest distance of two atoms not bonded (d_n) in the references.\n"
             "# E1 E2  r       d_b    d_n\n" + row + "\n\n[lammps]", lib, flags=re.S | re.M)
lib = re.sub(r"^\[references\].*", "[references]\n# oligomers typed by Foyer (examples/trappe_ua/make_refs.py)\n"
             + "\n".join(refs) + "\n", lib, flags=re.S | re.M)
open(txt, "w").write(lib)

# ------------------------------------------------------------------ test structures
chains = {f"chain_{p}": U.chain_smiles(p, 50 if p == "PE" else 20, seed=11) for p in U.POLYMERS}
rng = np.random.default_rng(5)                                 # the copolymers of ../oplsaa/make_refs.py
chains["copoly_EP"] = U.chain_smiles(None, 30, seed=12, units=list(rng.choice(["PE", "PP"], 30)))
chains["copoly_E_1B"] = U.chain_smiles(None, 30, seed=14, units=list(np.random.default_rng(6).choice(["PE", "P1B"], 30)))
for k, (name, smi) in enumerate(chains.items()):
    mol, xyz, smi3 = U.united(smi)
    xyz = U.relax(mol, xyz)
    report("test", name, U.save(os.path.join(T, name + ".extxyz"), [mol], xyz, comment=name, smiles=[smi3]))
    if name.startswith("chain_"):
        for temp, seed in ((413.0, 30 + k), (600.0, 60 + k)):           # MD frames: the melt temperature, and hot
            x = U.shake_up(mol, xyz, temp=temp, ps=10.0, seed=seed)
            md = f"md{temp:.0f}K_" + name[6:]
            report("test", md, U.save(os.path.join(T, md + ".extxyz"), [mol], x,
                                      comment=f"{name} after 10 ps at {temp:.0f} K", smiles=[smi3]))
