"""Amorphous cells of polymer chains (test structures) with their GAFF2 types and charges.

    python make_cells.py TESTDIR [P ...]       (AmberTools, ParmEd, OpenMM, rdkit, openbabel, packmol) -> TESTDIR/cell_<p>.extxyz
    python make_cells.py --ff=gaff gaff/test [P ...]          (the same with GAFF)

Chains of PE (6 x C100), atactic PP (6 x 40 units), atactic PS (6 x 20), atactic PMMA (6 x 15), PET (6 x 6), nylon 6 (6 x
10) and atactic PVA (6 x 30), and since 2.2.0 atactic PAM (6 x 20), PEEK (6 x 4) and cellulose (6 x 8): every chain
built as in make_refs.py (Open Babel, typed by antechamber, the charges of the increments, minimised with GAFF2), made compact by 15 ps of MD at 600 K in a sphere, packed by packmol with periodic
boundaries at 0.25 g/cm3, and the cell minimised with GAFF2 (PME; the bonds and angles of the 600 K MD relax, the compact
shapes stay).  A cell that exists is kept.  The chains are whole (they may stick out of the box)."""
import os

import numpy as np

import amber
import polymers as P

ARGS = amber.args()
T = os.path.abspath(ARGS[0])
CELLS = {"PE": (50, 6), "PP": (40, 6), "PS": (20, 6), "PMMA": (15, 6), "PET": (6, 6), "PA6": (10, 6), "PVA": (30, 6),
         "PAM": (20, 6), "PEEK": (4, 6), "CEL": (8, 6)}                       # the last three added in 2.2.0
for p in ARGS[1:] or CELLS:
    n, k = CELLS[p]
    name = f"cell_{p}"
    if os.path.isfile(os.path.join(T, name + ".extxyz")):
        continue
    mols, confs, smi3, types, charges = [], [], [], [], []
    for i in range(k):
        mol, xyz, s3, t, q = amber.built(P.chain_smiles(p, n, seed=20 + i))
        r = 1.15 * (3.0 * P.mass([mol]) / (0.8 * 0.60221408) / (4.0 * np.pi)) ** (1 / 3)     # its radius at 0.8 g/cm3
        x = amber.md(mol, xyz, t, q, temp=600.0, every_ps=15.0, n=1, seed=20 * 100 + i, radius=r)[0]
        mols.append(mol)
        confs.append(x)
        smi3.append(s3)
        types += t
        charges += list(q)
    L = (P.mass(mols) / 0.25 / 0.60221408) ** (1 / 3)
    box = np.array([L, L, L])
    xyz = amber.minimise(mols, P.pack(mols, confs, box, seed=20), types, np.array(charges), box)
    P.save(os.path.join(T, name + ".extxyz"), mols, xyz, types, charges, box=box, comment=f"{k} chains of {n} repeat units",
           smiles=smi3)
    print(f"test {name:18s} {len(types):5d} atoms  net {np.sum(charges):+.6f}  box {L:.2f} A", flush=True)
