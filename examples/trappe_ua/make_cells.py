"""Amorphous cells of united-atom chains (test structures, and the start of the melt MD), typed by Foyer (TraPPE-UA).

    python make_cells.py TESTDIR [P ...]       (rdkit, openbabel, foyer, openmm, packmol) -> TESTDIR/cell_<p>.extxyz (+ .json)

Chains of PE (16 x C100), atactic PP (12 x 50 units), PIB (10 x 40) and atactic poly(1-butene) (10 x 40), enough for a box
wider than twice the LJ cutoff of TraPPE-UA (14 A) at the melt density: every chain built as in make_refs.py, made compact
by 15 ps of MD at 600 K in a sphere (uapolymers.cell), packed by packmol with periodic boundaries at 0.25 g/cm3, and the
cell minimised with Foyer's TraPPE-UA.  md_prepare.py compresses the cell to the melt.  A cell that exists is kept."""
import os
import sys

import numpy as np

import uapolymers as U

T = os.path.abspath(sys.argv[1])
os.makedirs(T, exist_ok=True)
CELLS = {"PE": (50, 16), "PP": (50, 12), "PIB": (40, 10), "P1B": (40, 10)}     # repeat units, chains
for p in sys.argv[2:] or CELLS:
    n, k = CELLS[p]
    name = f"cell_{p}"
    if os.path.isfile(os.path.join(T, name + ".extxyz")):
        continue
    mols, xyz, box, smi3 = U.cell([U.chain_smiles(p, n, seed=20 + i) for i in range(k)], 0.25, seed=20)
    s = U.save(os.path.join(T, name + ".extxyz"), mols, xyz, box=box, comment=f"{k} chains of {n} repeat units, united atoms",
               smiles=smi3)
    q = np.array([a.charge for a in s.atoms])
    print(f"test {name:18s} {len(q):5d} sites  net {q.sum():+.4f}  box {box[0]:.2f} A", flush=True)
