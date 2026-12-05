"""envff (library trappe_ua) on the test structures, which are not references of the library, against the types and charges
Foyer gives them (the columns fftype / ffcharge of test/*.extxyz, written by make_refs.py and make_cells.py).

    python test_typing.py test WORKDIR results/typing.json          (envff)

Each structure is given to envff as the united atoms only: every site the element C at its position (and the box of a
cell).  Also compared: the bonds envff makes from the distances against Foyer's bonds (the .json of each structure), and
the dihedrals envff writes without parameters against those Foyer has none for."""
import glob
import json
import os
import sys
import time

import ase.io
import numpy as np

import envff

T, W, OUT = sys.argv[1:4]
quiet = lambda *a: None                                                          # noqa: E731
t0 = time.time()
lib = envff.load_library("trappe_ua")
lib.table_path(log=quiet)
res = dict(library=f"{lib.name} ({len(lib.references)} references)", table_seconds=round(time.time() - t0, 1), structures={})
for f in sorted(glob.glob(os.path.join(T, "*.extxyz"))):
    name = os.path.basename(f)[:-7]
    ref = ase.io.read(f)
    js = json.load(open(f[:-7] + ".json"))
    B, off = set(), 0
    for m in js["molecules"]:
        b = m["bonds"]
        B |= {(min(off + b[i], off + b[i + 1]), max(off + b[i], off + b[i + 1])) for i in range(0, len(b), 2)}
        off += len(m["sites"].split())
    t1 = time.time()
    try:
        s = envff.build("trappe_ua", f, os.path.join(W, name), log=quiet)
    except envff.TypingError as e:
        res["structures"][name] = dict(atoms=len(ref), stopped=str(e)[:600])
        print(f"{name:16s} {len(ref):5d} sites  stopped: {str(e)[:300]}", flush=True)
        continue
    tt, qq = np.array(s.types), s.charges
    wt = tt != ref.arrays["fftype"]
    bonds = {(i, int(j) - 1) for i, r in enumerate(s.table()) for j in r["bonded_to"].split() if i < int(j) - 1}
    r = dict(atoms=len(ref), wrong_type=int(wt.sum()), wrong_charge=int((np.abs(qq - ref.arrays["ffcharge"]) > 1e-6).sum()),
             bonds_differing=len(bonds ^ B), types=len(set(tt)), min_similarity_soap=round(s.report["min_similarity_soap"], 4),
             terms=s.report["terms"], dihedrals_without_parameters=s.report.get("dihedrals_without_parameters"),
             foyer_dihedrals_without_parameters=js.get("missing_dihedrals"), seconds=round(time.time() - t1, 2))
    if wt.any():
        r["confused"] = sorted({f"{a}->{b}" for a, b in zip(ref.arrays["fftype"][wt], tt[wt])})
    res["structures"][name] = r
    print(f"{name:16s} {r['atoms']:5d} sites  wrong type {r['wrong_type']}  wrong charge {r['wrong_charge']}  bonds differing "
          f"{r['bonds_differing']}  types {r['types']}  min similarity {r['min_similarity_soap']:.3f}  {r['seconds']:.1f} s",
          flush=True)
os.makedirs(os.path.dirname(os.path.abspath(OUT)), exist_ok=True)
json.dump(res, open(OUT, "w"), indent=1)
