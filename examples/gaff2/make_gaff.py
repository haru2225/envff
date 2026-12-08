"""The library gaff (GAFF 1, gaff.dat) from the structures of the library gaff2: the same references and test structures,
typed again by antechamber (-at gaff) and given the charges of gaff/bci.json (make_charges.py --ff=gaff).  The GAFF and
GAFF2 types of these polymers differ only at the amide N of nylon 6 (n in GAFF, ns in GAFF2), so the structures need not
be built again.

    python make_gaff.py LIBDIR       (AmberTools, rdkit; LIBDIR = ../../src/envff/libraries)
        -> LIBDIR/gaff/*.extxyz, LIBDIR/gaff.txt, gaff/frcmod.polymers, gaff/test/*.extxyz

The rows that parmchk2 (-s gaff) adds to gaff.dat for the references are written to gaff/frcmod.polymers, and the library
file is written by make_library_txt.py, with the bond lengths of gaff2.txt (the same structures)."""
import collections
import glob
import json
import os
import sys

import amber
import make_library_txt as ML
import polymers as P

HERE = os.path.dirname(os.path.abspath(__file__))
LIB = os.path.abspath(sys.argv[1])
amber.use("gaff")
table = amber.load_bci()
cache = {}                                      # (elements, bonds) -> GAFF types: the MD frames of a chain share them
changed = collections.Counter()
frcmod = collections.defaultdict(dict)


def retype(src, dst):
    mols, xyz, box, t2, _, smiles = P.load(src)
    meta = json.load(open(src[:-7] + ".json"))
    if meta.get("network"):                     # a periodic network: the types of its capped fragments (epoxy.py)
        import epoxy
        el, bonds, xyz, box, res, t2, _ = epoxy.load_network(src)
        types, charges, diff = epoxy.save_network(dst, el, bonds, xyz, box, res, comment=meta.get("comment", ""))
        changed.update(f"{a}->{b}" for a, b in zip(t2, types) if a != b)
        return mols, xyz, types, charges
    types, charges, off = [], [], 0
    for el, bonds in mols:
        key = (" ".join(el), tuple(bonds))
        if key not in cache:
            cache[key] = amber.types_of(el, bonds, xyz[off:off + len(el)])
        t = cache[key]
        types += t
        charges += list(amber.bci_charges(t, bonds, table))
        off += len(el)
    changed.update(f"{a}->{b}" for a, b in zip(t2, types) if a != b)
    P.save(dst, mols, xyz, types, charges, box=box, comment=json.load(open(src[:-7] + ".json")).get("comment", ""),
           smiles=smiles)
    return mols, xyz, types, charges


# references, with the parmchk2 rows of each molecule
os.makedirs(os.path.join(LIB, "gaff"), exist_ok=True)
lib2 = open(os.path.join(LIB, "gaff2.txt")).read()
refs = [l.split("#", 1)[0].strip() for l in lib2.split("[references]", 1)[1].splitlines()]
refs = [l for l in refs if l]
for r in refs:
    name = os.path.basename(r)
    mols, xyz, types, q = retype(os.path.join(LIB, r), os.path.join(LIB, "gaff", name))
    if "_md413K_" in name and not name.endswith("_1.extxyz"):
        continue                                # the frames of one chain have the rows of its first frame
    off = 0
    for el, bonds in mols:
        n = len(el)
        for s, rows in amber.frcmod_rows(amber.parmchk2(el, bonds, xyz[off:off + n], types[off:off + n],
                                                        q[off:off + n])).items():
            for row in rows:
                frcmod[s].setdefault(row)
        off += n
print("references:", len(refs), " types changed:", dict(changed))
L = ["parmchk2 (-s gaff) for the references of the library gaff (examples/gaff2/make_gaff.py): the rows not in gaff.dat"]
for s in ("MASS", "BOND", "ANGLE", "DIHE", "IMPROPER", "NONBON"):
    L += [s] + sorted(frcmod.get(s, {}), key=lambda r: r.split("  ")[0].replace(" ", "")) + [""]
open(ML.FRCMOD(), "w").write("\n".join(L) + "\n")
print("frcmod.polymers:", {s: len(v) for s, v in frcmod.items()})

# the library file: the bond lengths of gaff2.txt, the references in gaff/
ML.BOND_LENGTHS[:] = lib2.split("[bond_lengths]", 1)[1].split("\n[", 1)[0].strip("\n").splitlines()
open(os.path.join(LIB, "gaff.txt"), "w").write(ML.library(
    "\n# the structures of the library gaff2, with the GAFF types of antechamber and the charges of the increments "
    "(examples/gaff2/make_gaff.py)\n" + "\n".join(f"gaff/{os.path.basename(r)}" for r in refs) + "\n"))

# test structures
changed.clear()
T = os.path.join(amber.DIR, "test")
os.makedirs(T, exist_ok=True)
for f in sorted(glob.glob(os.path.join(HERE, "test", "*.extxyz"))):
    retype(f, os.path.join(T, os.path.basename(f)))
print("test structures:", len(glob.glob(os.path.join(T, "*.extxyz"))), " types changed:", dict(changed))
