"""Give the structures of the given folders the charges of bci.json again (after a new fit of make_charges.py), keeping
their positions, types and bonds.  The charges follow from the types and bonds alone, so this gives the same files as a
new run of make_refs.py and make_cells.py would, without building the structures again.

    python set_charges.py ../../src/envff/libraries/gaff2 test       (--ff=gaff: the increments of gaff/bci.json)"""
import glob
import json
import os

import numpy as np

import amber
import polymers as P

table = None
for d in amber.args():
    n = 0
    for f in sorted(glob.glob(os.path.join(d, "*.extxyz"))):
        table = table or amber.load_bci()
        mols, xyz, box, types, q, smiles = P.load(f)
        new, off = [], 0
        for el, bonds in mols:
            new += list(amber.bci_charges(types[off:off + len(el)], bonds, table))
            off += len(el)
        if np.abs(np.array(new) - q).max() > 1e-9:
            P.save(f, mols, xyz, types, new, box=box, comment=json.load(open(f[:-7] + ".json")).get("comment", ""),
                   smiles=smiles)
            n += 1
    print(d, n, "files with new charges")
