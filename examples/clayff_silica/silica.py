"""Code shared by the scripts of this example: the silica crystals, the cut of a slab and its silanols, the right answer,
and LAMMPS runs with the ClayFF types of the bond-graph rule (to build and relax the slabs before envff types them).

A slab is cut from a periodic structure (a crystal turned so that the face is its ab plane, or the glass) at a plane of
constant c: each atom is put on one side of the plane, and a Si-O bond that crosses the plane is broken.  A broken bond is
hydrolysed, as by a water molecule: the O stays with the Si on its own side and gets an H, and the Si on the other side gets
a new O (where the old one was, seen from this Si) with an H.  So every Si keeps its 4 O, every O is bridging (2 Si) or a
silanol (1 Si, 1 H), and the slab is neutral with the charges of ClayFF (st 2.1, ob -1.05, oh -0.95, ho 0.425).  Each broken
bond gives one silanol on each face.  The H is put 1.0 A from its O (r0 of the ClayFF O-H bond), at a Si-O-H angle of
115 degrees, turned to where it is farthest from the other atoms."""
import os
import tempfile

import ase.io
import numpy as np
from ase.geometry import find_mic
from ase.neighborlist import neighbor_list

from envff_cui import core, water

HERE = os.path.dirname(os.path.abspath(__file__))
LIBDIR = os.path.join(HERE, "..", "..", "src", "envff", "libraries")
STRUCT = os.path.join(HERE, "structures")
CRYSTALS = os.path.join(HERE, "..", "clayff_minerals", "structures")   # quartz mp-7000, cristobalite mp-7029
SIO_CUT = 2.0            # A: a Si-O bond (the bond-graph rule of envff_cui, CUT["Si"])
OH, SIOH = 1.0, 115.0    # the new O-H (A) and Si-O-H angle (degrees)


def crystal(name):
    return ase.io.read(os.path.join(CRYSTALS, name + ".extxyz"))


def structure(name):
    return ase.io.read(os.path.join(STRUCT, name + ".extxyz"))


def oriented(at, miller, layers):
    """the crystal with the plane `miller` (of its own cell) as the ab plane: a and b the smallest cell of the plane, c the
    shortest lattice vector out of it (the same volume as the cell), repeated `layers` times; standard orientation"""
    import itertools
    from ase.build import make_supercell
    h = np.array(miller)
    cell = at.cell.array
    vs = [np.array(v) for v in itertools.product(range(-3, 4), repeat=3) if any(v)]
    plane = sorted([v for v in vs if v @ h == 0], key=lambda v: np.linalg.norm(v @ cell))
    best = None
    for v1, v2 in itertools.combinations(plane[:30], 2):
        area = np.linalg.norm(np.cross(v1 @ cell, v2 @ cell))
        if area > 1e-6 and (best is None or area < best[0] - 1e-6):
            best = (area, v1, v2)
    v3 = min((v for v in vs if v @ h == 1), key=lambda v: np.linalg.norm(v @ cell))
    P = np.array([best[1], best[2], v3])
    if np.linalg.det(P) < 0:
        P[[0, 1]] = P[[1, 0]]
    s = make_supercell(at, P).repeat((1, 1, layers))
    s.pbc = True
    return water.standard(s)


def sio_bonds(at):
    """the Si-O bonds: arrays i (Si), j (O), S (cell shifts; r_j + S @ cell - r_i is the bond vector)"""
    el = np.array(at.get_chemical_symbols())
    I, J, S = neighbor_list("ijS", at, SIO_CUT)
    m = (el[I] == "Si") & (el[J] == "O")
    return I[m], J[m], S[m]


def check_network(at):
    """every Si bonded to 4 O and every O to 2 Si (a crystal or glass without defects): the counts of the others"""
    el = np.array(at.get_chemical_symbols())
    i, j, _ = sio_bonds(at)
    cs = np.bincount(i, minlength=len(at))
    co = np.bincount(j, minlength=len(at))
    return dict(si_not_4=int(((el == "Si") & (cs != 4)).sum()), o_not_2=int(((el == "O") & (co != 2)).sum()))


def _broken(k, i, j, S):
    """the bonds that cross the plane: the c images k of their atoms do not match the cell shift of the bond"""
    return (k[j] - k[i]) != S[:, 2]


def cut(at, f0=0.0, minimal=False, window=3.0):
    """the periodic structure `at` cut at the plane c = f0 (fractional): returns (k, info), k the image (0 or 1) along c of
    each atom so that its fractional c lies in [f0, f0 + 1) (an H stays with its O).  minimal: the atoms within `window` A
    of the plane may go to the other face, so that the fewest Si-O bonds are broken (a minimum cut of the bond graph,
    scipy's maximum flow); else an O with all its bonds broken and a Si with 3 or 4 broken bonds go to the other face."""
    el = np.array(at.get_chemical_symbols())
    f = at.get_scaled_positions(wrap=True)[:, 2]
    k = (f < f0).astype(int)
    i, j, S = sio_bonds(at)
    u = f + k - f0                                     # in [0, 1): 0 at the bottom face, 1 at the top face
    w = window / (at.cell.volume / np.linalg.norm(np.cross(at.cell[0], at.cell[1])))
    if minimal:
        from scipy.sparse import csr_matrix
        from scipy.sparse.csgraph import breadth_first_order, maximum_flow
        n = len(at)
        src, snk = n, n + 1
        rows, cols, cap = list(i) + list(j), list(j) + list(i), [1] * (2 * len(i))
        for a in range(n):                             # the atoms away from the plane stay: the upper half with the top face
            if w <= u[a] <= 1 - w:
                rows.append(src if u[a] >= 0.5 else a)
                cols.append(a if u[a] >= 0.5 else snk)
                cap.append(10 ** 6)
        G = csr_matrix((cap, (rows, cols)), shape=(n + 2, n + 2), dtype=np.int32)
        G.sum_duplicates()
        R = (G - maximum_flow(G, src, snk).flow).tocsr()
        R.data[R.data <= 0] = 0
        R.eliminate_zeros()
        top = set(breadth_first_order(R, src, directed=True, return_predecessors=False))
        for a in range(n):
            if u[a] < w and a in top:
                k[a] += 1
            elif u[a] > 1 - w and a not in top:
                k[a] -= 1
    else:
        co = np.bincount(j, minlength=len(at))
        while True:
            br = _broken(k, i, j, S)
            nb = np.bincount(np.concatenate([i[br], j[br]]), minlength=len(at))
            bad = [a for a in range(len(at)) if (el[a] == "O" and nb[a] and nb[a] >= co[a]) or (el[a] == "Si" and nb[a] >= 3)]
            if not bad:
                break
            a = bad[0]
            k[a] += -1 if (f[a] + k[a] - f0) > 0.5 else 1
    for h, o in _oh_pairs(at):                      # an H stays with its O
        k[h] = k[o] + int(round(f[o] - f[h]))
    br = _broken(k, i, j, S)
    return k, dict(broken=int(br.sum()))


def _oh_pairs(at):
    """(H, its O) of the hydroxyls already in the structure"""
    el = np.array(at.get_chemical_symbols())
    I, J, D = neighbor_list("ijd", at, 1.2)
    m = (el[I] == "H") & (el[J] == "O")
    return list(zip(I[m], J[m]))


def repair(at):
    """the coordination defects of a glass mended, so that every Si has 4 O and every O has 2 Si or 1 Si and 1 H: a Si with
    5 O (or 3) is taken out, and for an O with 3 Si (or 2 Si and an H), the one of its Si that is farthest from it; the O
    left with 1 Si get an H (an O left with none is taken out, with its H).  -> (Atoms, dict of what was done)"""
    from ase import Atoms
    removed_si, removed_o = 0, 0
    while True:
        el = np.array(at.get_chemical_symbols())
        i, j, S = sio_bonds(at)
        cs = np.bincount(i, minlength=len(at))
        co = np.bincount(j, minlength=len(at))
        nh = np.zeros(len(at), int)
        for _, o in _oh_pairs(at):
            nh[o] += 1
        out = None
        over = np.nonzero((el == "Si") & (cs != 4))[0]
        if len(over):
            out = over[0]
        else:
            o3 = np.nonzero((el == "O") & (co > 0) & (co + nh > 2))[0]
            if len(o3):
                o = o3[0]
                d = [np.linalg.norm(at.positions[o] + s @ at.cell.array - at.positions[a]) for a, s in zip(i[j == o], S[j == o])]
                out = i[j == o][int(np.argmax(d))]
        if out is None:
            lone = set(np.nonzero((el == "O") & (co == 0))[0])      # an O left with no Si goes, with its H
            lone |= {h for h, o in _oh_pairs(at) if o in lone}
            if lone:
                at = at[[x for x in range(len(at)) if x not in lone]]
                removed_o += sum(el[x] == "O" for x in lone)
            break
        at = at[[x for x in range(len(at)) if x != out]]
        removed_si += 1
    el = np.array(at.get_chemical_symbols())
    i, j, S = sio_bonds(at)
    co = np.bincount(j, minlength=len(at))
    has_h = {o for _, o in _oh_pairs(at)}
    nbo = [o for o in np.nonzero((el == "O") & (co == 1))[0] if o not in has_h]
    H = []
    for o in nbo:
        a, s = i[j == o][0], S[j == o][0]
        si = at.positions[o] - (at.positions[o] + s @ at.cell.array - at.positions[a])
        X = np.vstack([at.positions] + ([np.array(H)] if H else []))
        H.append(_place_h(at.positions[o], si, X, np.zeros(3), at.cell.array, pbc=(True, True, True)))
    out = at.copy()
    if H:
        out += Atoms(["H"] * len(H), positions=H)
    out.wrap()
    info = dict(si_removed=removed_si, o_removed=removed_o, inner_silanols=len(nbo))
    net = check_network_h(out)
    if any(net.values()):
        raise ValueError(f"the glass is not mended: {net} ({info})")
    return out, info


def check_network_h(at):
    """like check_network, an O with 1 Si and 1 H being right too"""
    el = np.array(at.get_chemical_symbols())
    i, j, _ = sio_bonds(at)
    cs = np.bincount(i, minlength=len(at))
    co = np.bincount(j, minlength=len(at))
    nh = np.zeros(len(at), int)
    for _, o in _oh_pairs(at):
        nh[o] += 1
    ok_o = ((co == 2) & (nh == 0)) | ((co == 1) & (nh == 1))
    return dict(si_not_4=int(((el == "Si") & (cs != 4)).sum()), o_wrong=int(((el == "O") & ~ok_o).sum()))


def slab(at, k, vacuum):
    """the slab of the cut (k from cut()): the broken Si-O bonds hydrolysed (see the module docstring), `vacuum` A of
    empty space along the normal of the ab plane; the slab in the standard orientation (a along x, b in xy, the normal
    along z).  Returns (Atoms, info: silanols per face, per nm2, Q2/Q3/Q4)"""
    at = water.standard(at)
    cell = at.cell.array.copy()
    pos = at.get_scaled_positions(wrap=True)
    pos[:, 2] += k
    xyz = pos @ cell
    el = list(at.get_chemical_symbols())
    i, j, S = sio_bonds(at)
    br = _broken(k, i, j, S)
    new_o, si_of_new = [], []
    for a, b, s in zip(i[br], j[br], S[br]):
        d = at.positions[b] + s @ cell - at.positions[a]          # the bond as it was: the new O of Si a
        new_o.append(xyz[a] + d)
        si_of_new.append(a)
    # the O that keep one Si (the broken bond's own O) and the new ones get an H
    intact = ~br
    nsi = np.bincount(j[intact], minlength=len(at))
    has_h = {o for _, o in _oh_pairs(at)}
    o_si = {}                                                      # silanol O -> its Si (position of the Si as bonded)
    for a, b, s in zip(i[intact], j[intact], S[intact]):
        if nsi[b] == 1 and b not in has_h:
            o_si[b] = xyz[b] - (at.positions[b] - (at.positions[a] - s @ cell))   # the Si seen from the O
    sym = el + ["O"] * len(new_o)
    X = np.vstack([xyz] + ([np.array(new_o)] if new_o else []))
    for n, a in enumerate(si_of_new):
        o_si[len(el) + n] = xyz[a]
    normal = np.cross(cell[0], cell[1])
    normal /= np.linalg.norm(normal)
    c2 = cell.copy()
    c2[2] = cell[2] + vacuum * normal
    zc = X @ normal
    mid = 0.5 * (zc.min() + zc.max())
    H = []
    for o in sorted(o_si):
        H.append(_place_h(X[o], o_si[o], np.vstack([X] + ([np.array(H)] if H else [])), np.sign(X[o] @ normal - mid) * normal,
                          c2))
    from ase import Atoms
    out = Atoms(sym + ["H"] * len(H), positions=np.vstack([X, np.array(H)]), cell=c2, pbc=True)
    out.translate(-(zc.min() - 0.5 * vacuum) * normal)            # the slab in the middle of the cell
    out.wrap()
    out = water.standard(out)
    nfaces = len(H) / 2.0
    area = np.linalg.norm(np.cross(cell[0], cell[1])) / 100.0     # nm2
    return out, dict(atoms=len(out), silanols=len(H), per_face=nfaces, oh_per_nm2=round(nfaces / area, 2),
                     area_nm2=round(area, 3), **qn(out))


def _place_h(o, si, X, out_dir, cell, n_phi=72, pbc=(True, True, False)):
    """the H of the silanol O at o (Si at si): on the cone of the Si-O-H angle, where its nearest atom (periodic in the ab
    plane) is farthest, with a small preference for pointing out of the slab"""
    u = (o - si) / np.linalg.norm(o - si)
    e1 = np.cross(u, [0.0, 0.0, 1.0] if abs(u[2]) < 0.9 else [1.0, 0.0, 0.0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(u, e1)
    th = np.radians(180.0 - SIOH)
    best, hb = -1e9, None
    v0, _ = find_mic(X - o, cell, pbc=list(pbc))
    far = v0[np.linalg.norm(v0, axis=1) > 0.1]
    for p in np.linspace(0, 2 * np.pi, n_phi, endpoint=False):
        h = OH * (np.cos(th) * u + np.sin(th) * (np.cos(p) * e1 + np.sin(p) * e2))
        d = np.linalg.norm(far - h, axis=1)
        d = d[d > 0.5] if (d > 0.5).any() else d
        score = d.min() + 0.3 * float(h @ out_dir)
        if score > best:
            best, hb = score, o + h
    return hb


def qn(at):
    """the Si by their number of OH: Q4 (none), Q3 (one), Q2 (two), Q1 (three)"""
    el = np.array(at.get_chemical_symbols())
    i, j, _ = sio_bonds(at)
    I, J = neighbor_list("ij", at, 1.2)
    hasH = np.zeros(len(at), bool)
    hasH[I[(el[I] == "O") & (el[J] == "H")]] = True
    noh = np.zeros(len(at), int)
    np.add.at(noh, i, hasH[j].astype(int))
    si = el == "Si"
    return {f"Q{4 - n}": int((si & (noh == n)).sum()) for n in range(4) if (si & (noh == n)).any()}


def answer(at):
    """the right answer: the ClayFF types of the bond-graph rule and the charges of Table 1 (envff_cui.core.clayff_answer)"""
    return core.clayff_answer(at)


def lammps_run(at, commands, d=None, types=None, charges=None, kspace="pppm 1.0e-5", log="log.lammps"):
    """run LAMMPS (Python module) on `at` with the ClayFF force field of the bond-graph types (envff_cui.core.write_system,
    or the given types and charges); `commands` after the force field ({d}: the folder).  Returns the folder."""
    from lammps import lammps
    d = d or tempfile.mkdtemp()
    os.makedirs(d, exist_ok=True)
    if types is None:
        types, charges = answer(at)
    core.write_system(at, charges, list(types), d, kspace=kspace)
    cwd = os.getcwd()
    os.chdir(d)
    try:
        lmp = lammps(cmdargs=["-log", log, "-screen", "none"])
        lmp.command("include system.settings")
        lmp.commands_list([c.format(d=d) for c in commands])
        lmp.close()
    finally:
        os.chdir(cwd)
    return d


def read_data(path, like):
    """the positions of a LAMMPS data file written by lammps_run, as a copy of `like` (same atoms, same order)"""
    fr, _, _ = core.read_lammps_data(path)
    at = like.copy()
    at.set_cell(fr.cell)
    at.positions = fr.positions
    at.wrap()
    return at


def relax_mended(at, d, md_ps=20.0, rounds=8):
    """`at` relaxed with ClayFF (the bond-graph types, all atoms: minimised, `md_ps` ps of NVT at 300 K, minimised) and
    mended (repair) until the relaxation opens no Si-O bridge: ClayFF has no Si-O bond, and a strained bridge of a glass
    slab can open (an O left with one Si, a Si with three O).  -> (Atoms, dict: the rounds and what each mended)"""
    log = []
    for r in range(rounds):
        mini = ["min_style cg", "min_modify dmax 0.05", "minimize 1.0e-6 1.0e-6 5000 50000", "reset_timestep 0"]
        lammps_run(at, mini + [f"velocity all create 300 {4321 + r} mom yes rot no dist gaussian", "timestep 0.5",
                               "fix md all nvt temp 300 300 50.0", f"run {int(round(md_ps * 2000))}", "unfix md"]
                   + mini + ["write_data {d}/relaxed.data"], d=d, kspace="pppm 1.0e-4", log=f"log.relax{r + 1}")
        at = read_data(os.path.join(d, "relaxed.data"), at)
        net = check_network_h(at)
        if not any(net.values()):
            return at, dict(md_ps=md_ps, rounds=r + 1, mended=log)
        at, info = repair(at)
        log.append(dict(found=net, **info))
    raise ValueError(f"the slab still opens bridges after {rounds} rounds: {log}")
