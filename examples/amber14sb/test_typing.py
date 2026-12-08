"""envff (library amber14sb) on the test structures, given only their elements, coordinates and (for the solvated one)
the box, against the types and charges of tleap (the columns fftype and ffcharge written by make_refs.py).

    python test_typing.py WORK results/typing.json [LIBRARY]      (envff; LIBRARY: amber14sb or the path of its .txt)"""
import glob
import json
import os
import sys
import time

import ase.io
import numpy as np

import envff

HERE = os.path.dirname(os.path.abspath(__file__))
W, OUT = sys.argv[1:3]
LIB = sys.argv[3] if len(sys.argv) > 3 else "amber14sb"
quiet = lambda *a: None                                                             # noqa: E731
t0 = time.time()
lib = envff.load_library(LIB)
lib.table_path(log=quiet)
res = dict(library=f"{lib.name} ({len(lib.references)} references)", table_seconds=round(time.time() - t0, 1), structures={})
for f in sorted(glob.glob(os.path.join(HERE, "test", "*.extxyz"))):
    name = os.path.basename(f)[:-7]
    ref = ase.io.read(f)
    at = ref.copy()
    for k in list(at.arrays):
        if k not in ("numbers", "positions"):
            del at.arrays[k]
    t1 = time.time()
    try:
        s = envff.build(lib, at, os.path.join(W, name), log=quiet)
    except envff.TypingError as e:
        res["structures"][name] = dict(atoms=len(ref), stopped=str(e)[:600])
        print(f"{name:22s} {len(ref):6d} atoms  stopped: {str(e)[:300]}", flush=True)
        continue
    tt, qq = np.array(s.types), np.array(s.charges)
    wt = tt != ref.arrays["fftype"]
    wq = np.abs(qq - ref.arrays["ffcharge"]) > 1e-6
    r = dict(atoms=len(ref), residues=len(set(ref.arrays["template"])), wrong_type=int(wt.sum()), wrong_charge=int(wq.sum()),
             types=len(set(tt)), min_similarity_soap=round(s.report["min_similarity_soap"], 4),
             min_similarity_fragment=round(s.report["min_similarity_fragment"], 6), net_charge=round(float(qq.sum()), 6),
             sources=s.report["sources"], terms=s.report["terms"], seconds=round(time.time() - t1, 2))
    if wt.any() or wq.any():
        idx = np.nonzero(wt | wq)[0]
        r["wrong"] = [f"{ref.arrays['template'][i]}:{ref.arrays['atomname'][i]} {ref.arrays['fftype'][i]} "
                      f"{ref.arrays['ffcharge'][i]:+.4f} -> {tt[i]} {qq[i]:+.4f}" for i in idx[:20]]
    res["structures"][name] = r
    print(f"{name:22s} {r['atoms']:6d} atoms  wrong type {r['wrong_type']}  wrong charge {r['wrong_charge']}  min SOAP "
          f"{r['min_similarity_soap']:.3f}  min fragment {r['min_similarity_fragment']:.4f}  net {r['net_charge']:+.4f}  "
          f"{r['seconds']:.1f} s", flush=True)
os.makedirs(os.path.dirname(os.path.abspath(OUT)), exist_ok=True)
json.dump(res, open(OUT, "w"), indent=1)
