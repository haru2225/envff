"""The silica slabs of this example: faces of quartz and cristobalite and slabs of the BKS glasses (make_glass.py), cut and
their broken Si-O bonds hydrolysed (silica.py), the H then minimised with ClayFF (the types of the bond-graph rule; the Si
and O held where they are), written to structures/<name>.extxyz.

    python make_surfaces.py [name ...]        default: all of SLABS

A crystal face is cut at the plane that breaks the fewest Si-O bonds (the first such plane along c).  The coordination
defects of a glass are mended first (silica.repair: a Si with 5 O, and for an O with 3 Si its farthest Si, is taken out;
the O it leaves with one Si get an H, silanols inside the slab).  A glass is then cut at c = 0 (or 0.5) of its cube: as the
plane falls (an atom goes with its side of the plane; an O whose Si all lie across it, or a Si with 3 or 4 of its O across
it, goes over to them), or with the fewest broken bonds (a minimum cut of the Si-O bond graph, the atoms within 3 A of the
plane free to go to either face).  Each broken bond becomes two silanols (Si-OH + HO-Si).  A glass slab is then relaxed
with ClayFF (all atoms; minimised, 20 ps of NVT at 300 K in vacuum, minimised): ClayFF has no Si-O bond, and a strained
Si-O-Si bridge of the glass can open; the slab is mended again (silica.repair) and relaxed, until no bridge opens.  Each slab is repeated in the plane to at least 20 A and is at
least 15 A thick, with 15 A of vacuum."""
import os
import sys

import ase.io
import numpy as np

import silica

WIDTH, THICK, VACUUM = 20.0, 15.0, 15.0
# name: (bulk, face, the minimum cut (glass only), plane at c = 0.5 instead of 0 (glass only)); the references first
SLABS = {
    "quartz_001": ("quartz", (0, 0, 1), None, 0),             # geminal (Q2) silanols, 9.6 per nm2
    "quartz_101": ("quartz", (1, 0, 1), None, 0),             # the r face: Q3, 5.9 per nm2
    "cristobalite_101": ("cristobalite", (1, 0, 1), None, 0),  # Q3, 4.7 per nm2
    "glass_1_a": ("glass_1", None, True, 1),                  # the fewest silanols a cut leaves
    # not references (the tests)
    "quartz_100": ("quartz", (1, 0, 0), None, 0),
    "quartz_011": ("quartz", (0, 1, 1), None, 0),             # the z face
    "quartz_110": ("quartz", (1, 1, 0), None, 0),
    "cristobalite_001": ("cristobalite", (0, 0, 1), None, 0),
    "cristobalite_100": ("cristobalite", (1, 0, 0), None, 0),
    "glass_2_a": ("glass_2", None, True, 1),
    "glass_2_b": ("glass_2", None, False, 0),                 # the plane as it falls
    "glass_1_b": ("glass_1", None, False, 0),                 # glass 1 at another plane, as it falls
}
REFERENCES = ["quartz_001", "quartz_101", "cristobalite_101", "glass_1_a"]


def make(name):
    src, face, minimal, seed = SLABS[name]
    if face is not None:
        unit = silica.oriented(silica.crystal(src), face, 1)
        widths = 1.0 / np.linalg.norm(np.linalg.inv(unit.cell.array), axis=0)
        rep = [max(1, int(np.ceil(WIDTH / widths[0]))), max(1, int(np.ceil(WIDTH / widths[1]))),
               max(1, int(np.ceil(THICK / widths[2])))]
        at = unit.repeat(rep)
        i, j, S = silica.sio_bonds(at)
        f = at.get_scaled_positions(wrap=True)[:, 2]
        grid = np.linspace(0, 1.0 / rep[2], 200, endpoint=False)
        nb = [silica._broken((f < f0).astype(int), i, j, S).sum() for f0 in grid]
        f0 = float(grid[int(np.argmin(nb))])
        k, info = silica.cut(at, f0)
    else:
        at, mended = silica.repair(silica.structure(src))       # the coordination defects of the quench
        f0 = 0.5 if seed else 0.0
        k, info = silica.cut(at, f0, minimal=minimal)
        rep = [max(1, int(np.ceil(WIDTH / L))) for L in at.cell.lengths()[:2]] + [1]
    sl, info = silica.slab(at, k, VACUUM)
    if face is None:
        info.update(mended)
        sl = sl.repeat(rep)
        info.update(atoms=len(sl), silanols=info["silanols"] * rep[0] * rep[1], per_face=info["per_face"] * rep[0] * rep[1],
                    **silica.qn(sl))
    t, q = silica.answer(sl)
    assert abs(q.sum()) < 1e-6, f"{name}: net charge {q.sum()}"
    work = os.path.join(silica.HERE, "work", "surfaces", name)
    if face is None:                 # a glass slab: relaxed with ClayFF and mended until no Si-O bridge opens
        sl, relaxed = silica.relax_mended(sl, os.path.join(work, "relax"))
        info.update(relaxed=relaxed, **silica.qn(sl), **{x: info[x] + sum(m[x] for m in relaxed["mended"])
                                                         for x in ("si_removed", "inner_silanols")})
        t, q = silica.answer(sl)
        assert abs(q.sum()) < 1e-6, f"{name}: net charge {q.sum()}"
    # the H minimised with ClayFF (Si and O held)
    tid = sorted(set(t), key=lambda x: (silica.core.ELEMENT[x], x))
    silica.lammps_run(sl, ["group h type " + str(tid.index("ho") + 1), "group rest subtract all h",
                           "fix hold rest setforce 0.0 0.0 0.0", "min_style cg",
                           "minimize 1.0e-6 1.0e-6 5000 50000", "write_data {d}/h_min.data"], d=work, types=t, charges=q)
    sl = silica.read_data(os.path.join(work, "h_min.data"), sl)
    sl.info.update(source=f"{src} {'face ' + str(face) if face else 'glass'} (make_surfaces.py)", **{
        x: v for x, v in info.items() if x in ("silanols", "per_face", "oh_per_nm2", "Q2", "Q3", "Q4", "Q1", "si_removed",
                                                "inner_silanols")}, relaxed=str(info.get("relaxed", "")))
    ase.io.write(os.path.join(silica.STRUCT, name + ".extxyz"), sl, format="extxyz")
    kinds = {x: int(n) for x, n in zip(*np.unique(t, return_counts=True))}
    print(f"{name}: {len(sl)} atoms, {info['oh_per_nm2']} OH/nm2, {silica.qn(sl)}, {kinds}", flush=True)
    return sl


if __name__ == "__main__":
    os.makedirs(silica.STRUCT, exist_ok=True)
    for n in sys.argv[1:] or list(SLABS):
        make(n)
