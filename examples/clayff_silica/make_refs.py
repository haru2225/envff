"""Write the silica references that this example adds to the clayff and clayff_oplsaa libraries: each slab of
make_surfaces.py (REFERENCES) with the ClayFF types of the bond-graph rule and the charges of Table 1, as a LAMMPS data file
like the other references (src/envff/libraries/<library>/silica/<name>.data).

    python make_refs.py [name ...]        default: make_surfaces.REFERENCES"""
import os
import sys
import tempfile

import numpy as np

import silica
from make_surfaces import REFERENCES

LIBRARIES = ("clayff", "clayff_oplsaa")


def write(at, name, comment):
    t, q = silica.answer(at)
    assert abs(q.sum()) < 1e-6, f"{name}: net charge {q.sum():+.6f}"
    with tempfile.TemporaryDirectory() as d:
        silica.core.write_system(at, q, list(t), d)
        L = open(os.path.join(d, "system.data")).read().splitlines()
    L[0] = comment
    for lib in LIBRARIES:
        out = os.path.join(silica.LIBDIR, lib, "silica")
        os.makedirs(out, exist_ok=True)
        open(os.path.join(out, f"{name}.data"), "w").write("\n".join(L) + "\n")
    kinds = {x: int(n) for x, n in zip(*np.unique(t, return_counts=True))}
    print(f"{name}: {len(at)} atoms {kinds}, charge {q.sum():+.4f}", flush=True)


if __name__ == "__main__":
    for name in sys.argv[1:] or REFERENCES:
        at = silica.structure(name)
        write(at, name, f"{name}: hydroxylated silica slab in vacuum, ClayFF ({at.info.get('source', '')}; "
                        f"{at.info.get('oh_per_nm2')} OH/nm2; the types of the bond-graph rule, Table 1 charges)")
