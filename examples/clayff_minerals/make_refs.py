"""Write the references that this example adds to the clayff library: the supercell of each mineral with the ClayFF types
of the bond-graph rule and the charges of Table 1, as a LAMMPS data file like the other bulk references
(src/envff/libraries/clayff/bulk/<name>_bulk.data).

    python make_refs.py [name ...]        default: REFERENCES"""
import os
import sys
import tempfile

import numpy as np

from envff_cui import core
from minerals import LIBDIR, answer, structure, supercell

REFERENCES = ["boehmite", "diaspore", "corundum", "goethite", "hematite", "nontronite", "smectite_Fe2"]


def write(name, out_dir):
    at0 = structure(name)
    at = supercell(at0)
    t, q = answer(at)
    with tempfile.TemporaryDirectory() as d:
        core.write_system(at, q, list(t), d)
        L = open(os.path.join(d, "system.data")).read().splitlines()
    L[0] = f"{name} bulk crystal, ClayFF ({at0.info.get('source', '')}, the types of the bond-graph rule, Table 1 charges)"
    path = os.path.join(out_dir, f"{name}_bulk.data")
    open(path, "w").write("\n".join(L) + "\n")
    kinds = {x: int(n) for x, n in zip(*np.unique(t, return_counts=True))}
    print(f"{name}: {len(at)} atoms {kinds}, charge {q.sum():+.4f} -> {os.path.basename(path)}")
    return path


if __name__ == "__main__":
    for name in sys.argv[1:] or REFERENCES:
        write(name, os.path.join(LIBDIR, "clayff", "bulk"))
