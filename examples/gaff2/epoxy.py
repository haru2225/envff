"""An epoxy network for the library gaff2: DGEBA cured with diethylenetriamine (DETA), 5:2 (every N-H with one epoxide), the
system of the open cross-linking protocol of Provenzano, Bellussi, Fasano and Chavez Thielemann, ACS Appl. Polym. Mater. 7
(2025), doi 10.1021/acsapm.4c04208.  A periodic network has no finite molecule and no SMILES; envff types it from its
elements, positions and box.  The references are capped fragments of one network (network A, epoxy/network_A.extxyz,
made with seed 1); the test is another network (seed 2, test/network_epoxy.extxyz).

    python epoxy.py build SEED OUT.extxyz [N_DGEBA]      (AmberTools, ParmEd, OpenMM, rdkit, openbabel, packmol)
        the network: N_DGEBA (default 20) DGEBA and 2/5 as many DETA packed by packmol, then cross-linked by MD (below);
        written with the GAFF2 types of the answer (answer_types) and the charges of the increments
    python epoxy.py answer NETWORK.extxyz                 the answer of a network again, by fragments and as a whole
    python epoxy.py md NETWORK.extxyz WORK PS RESULTS.json    (envff, the LAMMPS Python module)
        envff on the network, NPT MD in LAMMPS (100 ps at 500 K, cooled to 300 K in 100 ps, PS ps at 300 K; 1 atm), the
        density, and frames typed again
The references are made by make_refs.py (EPOXY), which calls references().

Cross-linking (as in the protocols of Varshney et al., Macromolecules 41, 6837 (2008) and Provenzano et al.): the mixture,
packed at 0.8 g/cm3, is compressed by NPT MD at 500 K (30 ps at 1000 atm, 30 ps at 1 atm); then, step by step, an
epoxide CH2 C and an amine N with an H that are nearer than r_c are bonded (the epoxide opens: its C-O bond is broken,
the H of the N goes to the O, which becomes an OH), at most 8 bonds per step, each C and each N once per step, the
nearest pairs first; the new bonds are first pulled in with a hundredth of their force constant, then minimised and run
for 2 ps at 500 K.  r_c starts at 4 A and grows by 0.5 A when no pair is found, up to 9 A; the run stops at CONVERSION
of the epoxides.  Then 50 ps of NPT at 500 K, cooling to 300 K in 50 ps and 50 ps of NPT at 300 K (GAFF2 of tleap in
OpenMM, Ewald, flexible bonds, 1 fs).

The answer (the GAFF2 type of each atom): antechamber on a capped fragment of each residue (a DGEBA or a DETA): the
residue and the atoms within 3 bonds of it, every bond that leaves the fragment replaced by an H on the inside atom (all
these bonds are single bonds between sp3 atoms, and no ring is cut).  A type depends on the atom and its near neighbours
only, so a fragment gives the residue the types of the network.  As a check, antechamber also types the network as one
molecule from its bonds (the bonds through the periodic boundary are bonds like the others).  The charges follow from the
types and bonds (the increments of bci.json)."""
import json
import os
import sys
import tempfile

import numpy as np

import amber
import polymers as P

HERE = os.path.dirname(os.path.abspath(__file__))
DGEBA = "CC(C)(c1ccc(OCC2CO2)cc1)c1ccc(OCC2CO2)cc1"
DETA = "NCCNCCN"
CONVERSION = 0.90
# the molecules of the AM1-BCC fit of the increments (make_charges.py): the monomers, and DETA and DGEBA after the
# reaction, with phenyl glycidyl ether (PGE) for an arm of DGEBA and dimethylamine for an amine
ARM = "CC(O)COc1ccccc1"                                  # the opened PGE: N-CH2-CH(OH)-CH2-O-Ph
MODELS = {
    "EPX_DGEBA": ("fit", DGEBA),
    "EPX_DETA": ("fit", DETA),
    "EPX_DETA_t1": ("fit", "NCCNCCN" + ARM),                               # a terminal N reacted once
    "EPX_DETA_m1": ("fit", f"NCCN({ARM})CCN"),                            # the middle N reacted
    "EPX_DETA_t2": ("fit", f"NCCNCCN({ARM}){ARM}"),                       # a terminal N reacted twice
    "EPX_DGEBA_NMe2": ("fit", "CC(C)(c1ccc(OCC(O)CN(C)C)cc1)c1ccc(OCC(O)CN(C)C)cc1"),
    "EPX_DGEBA_DETA": ("check", "CC(C)(c1ccc(OCC(O)CNCCNCCN)cc1)c1ccc(OCC2CO2)cc1"),
    "EPX_DETA_3": ("check", f"NCCN({ARM})CCN({ARM}){ARM}"),
}
V2000 = 999                                              # the most atoms of an MDL mol block (V2000)
D_H = {"C": 1.09, "N": 1.01, "O": 0.96}                  # the bond length of an H that caps a fragment


# ------------------------------------------------------------------ graph helpers
def neighbours(n, bonds):
    return amber.neighbours(n, bonds)


def mic(v, box):
    """the minimum image of vectors v (orthorhombic box)"""
    return v - box * np.round(v / box)


def components(n, bonds):
    """the connected components (sorted atom lists) of a graph"""
    nb = neighbours(n, bonds)
    seen, out = np.zeros(n, bool), []
    for s in range(n):
        if seen[s]:
            continue
        stack, comp = [s], []
        seen[s] = True
        while stack:
            i = stack.pop()
            comp.append(i)
            for j in nb[i]:
                if not seen[j]:
                    seen[j] = True
                    stack.append(j)
        out.append(sorted(comp))
    return out


def fragment(el, bonds, xyz, box, centre, depth=3):
    """the capped fragment of the atoms centre (connected): the atoms within depth bonds, whole (unwrapped along its bonds),
    every bond that leaves it replaced by an H on the inside atom.  -> elements, bonds, positions, the fragment index of
    each centre atom"""
    nb = neighbours(len(el), bonds)
    dist = {i: 0 for i in centre}
    frontier = list(centre)
    for d in range(1, depth + 1):
        nxt = []
        for i in frontier:
            for j in nb[i]:
                if j not in dist:
                    dist[j] = d
                    nxt.append(j)
        frontier = nxt
    pos = {centre[0]: np.asarray(xyz[centre[0]], float)}
    queue = [centre[0]]
    for i in queue:                                         # breadth-first over the bonds of the fragment
        for j in nb[i]:
            if j in dist and j not in pos:
                pos[j] = pos[i] + mic(np.asarray(xyz[j]) - np.asarray(xyz[i]), box)
                queue.append(j)
    keep = sorted(dist)
    assert len(pos) == len(keep), "the fragment is not connected"
    idx = {a: m for m, a in enumerate(keep)}
    fel, fx, fb = [el[a] for a in keep], [pos[a] for a in keep], []
    for i, j in bonds:
        if i in idx and j in idx:
            fb.append((idx[i], idx[j]))
        elif i in idx or j in idx:
            a, b = (i, j) if i in idx else (j, i)
            assert len(nb[a]) == {"C": 4, "N": 3, "O": 2}.get(el[a], -1), \
                f"a fragment cut at atom {a} ({el[a]} with {len(nb[a])} bonds): not a single bond of an sp3 atom"
            v = mic(np.asarray(xyz[b]) - np.asarray(xyz[a]), box)
            fel.append("H")
            fx.append(pos[a] + v / np.linalg.norm(v) * D_H[el[a]])
            fb.append((idx[a], len(fel) - 1))
    return fel, fb, np.array(fx), [idx[a] for a in centre]


# ------------------------------------------------------------------ the answer: GAFF2 types of a network
def residues(el, bonds, res):
    """the atoms of each residue (res: the residue of each atom)"""
    out = {}
    for i, r in enumerate(res):
        out.setdefault(int(r), []).append(i)
    return [out[k] for k in sorted(out)]


def answer_types(el, bonds, xyz, box, res, cache=None, only=None):
    """the GAFF2 (or GAFF: amber.use) types of every atom: antechamber on the capped fragment of each residue (only: these
    residues; the other atoms get None)"""
    types = [None] * len(el)
    for atoms in residues(el, bonds, res):
        if only is not None and res[atoms[0]] not in only:
            continue
        fel, fb, fx, ci = fragment(el, bonds, xyz, box, atoms)
        key = (amber.FF, tuple(fel), tuple(sorted(fb)))
        if cache is not None and key in cache:
            t = cache[key]
        else:
            t = amber.types_of(fel, fb, fx)
            if cache is not None:
                cache[key] = t
        for a, m in zip(atoms, ci):
            types[a] = t[m]
    return types


def types_of(el, bonds, xyz):
    """amber.types_of, also for more than 999 atoms (an MDL mol block of V2000 holds at most 999, and antechamber does not
    read V3000): a mol2 file with every bond single and the element as the atom type, whose bond orders antechamber
    finds itself (-j 4)"""
    if len(el) <= V2000:
        return amber.types_of(el, bonds, xyz)
    with tempfile.TemporaryDirectory() as d:
        L = ["@<TRIPOS>MOLECULE", "NET", f"{len(el)} {len(bonds)} 1 0 0", "SMALL", "NO_CHARGES", "", "@<TRIPOS>ATOM"]
        L += [f"{k + 1:7d} {e + str(k + 1):8s} {p[0]:12.6f} {p[1]:12.6f} {p[2]:12.6f} {e:4s} 1 NET 0.0"
              for k, (e, p) in enumerate(zip(el, np.asarray(xyz)))]
        L += ["@<TRIPOS>BOND"] + [f"{k + 1:7d} {i + 1:6d} {j + 1:6d} 1" for k, (i, j) in enumerate(bonds)]
        L += ["@<TRIPOS>SUBSTRUCTURE", "     1 NET         1 TEMP              0 ****  ****    0 ROOT"]
        open(os.path.join(d, "m.mol2"), "w").write("\n".join(L) + "\n")
        r = amber._run(["antechamber", "-i", "m.mol2", "-fi", "mol2", "-o", "out.mol2", "-fo", "mol2", "-at", amber.FF,
                        "-pf", "y", "-dr", "no", "-j", "4"], d)
        if not os.path.isfile(os.path.join(d, "out.mol2")):
            raise RuntimeError(f"antechamber failed:\n{r.stdout[-1500:]}\n{r.stderr[-1500:]}")
        _, x, types, _ = amber.read_mol2(os.path.join(d, "out.mol2"))
    assert len(types) == len(el) and np.abs(x - np.asarray(xyz)).max() < 2e-3, "antechamber changed the atom order"
    return types


def whole_types(el, bonds, xyz, box):
    """antechamber on the network as one molecule (its bonds through the boundary too), each component on its own;
    positions unwrapped along the bonds where they can be (antechamber takes the bonds as given)"""
    types = [None] * len(el)
    for comp in components(len(el), bonds):
        idx = {a: m for m, a in enumerate(comp)}
        cb = [(idx[i], idx[j]) for i, j in bonds if i in idx]
        x = np.asarray(xyz)[comp]
        t = types_of([el[a] for a in comp], cb, x)
        for a, m in idx.items():
            types[a] = t[m]
    return types


def charges_of(types, bonds, table=None, lenient=False):
    """the charges of the increments; lenient: a pair of types without an increment gets none (while cross-linking, before
    the increments of the new pairs are fitted)"""
    if not lenient:
        return amber.bci_charges(types, bonds, table)
    table = amber.load_bci() if table is None else table
    q = np.zeros(len(types))
    for i, j, key, s in amber.bci_terms(types, bonds, 0):
        b = table[0].get(key, 0.0)
        q[i] += s * b
        q[j] -= s * b
    return q


# ------------------------------------------------------------------ GAFF2 in OpenMM for a periodic system
_FRCMOD = {}


def frcmod():
    """the rows parmchk2 adds (without impropers) for the molecules of MODELS (am1bcc.json; for GAFF with the types of
    gaff/types.json): they have every kind of atom of the network, so one frcmod serves every component while
    cross-linking, and the network in forces.py (parmchk2 on a component of hundreds of atoms takes minutes)"""
    if amber.FF not in _FRCMOD:
        d = json.load(open(os.path.join(HERE, "am1bcc.json")))
        tj = os.path.join(amber.DIR, "types.json")              # GAFF: the types of make_charges.py --ff=gaff
        other = json.load(open(tj)) if amber.FF != "gaff2" else {}
        rows = {}
        for n in MODELS:
            m = d[n]
            txt = amber.parmchk2(m["elements"].split(), list(zip(m["bonds"][::2], m["bonds"][1::2])),
                                 np.array(m["positions"]), other.get(n, m["types"]) if other else m["types"])
            for sec, rs in amber.frcmod_rows(txt).items():
                rows.setdefault(sec, {}).update(dict.fromkeys(rs))
        _FRCMOD[amber.FF] = "\n".join([f"parmchk2 for epoxy.MODELS"] + [x for sec in ("MASS", "BOND", "ANGLE", "DIHE",
                                       "IMPROPER", "NONBON") for x in [sec] + list(rows.get(sec, {})) + [""]]) + "\n"
    return _FRCMOD[amber.FF]


def prmtop(el, bonds, xyz, types, q):
    """the ParmEd structure of one component from tleap, as amber.prmtop, with frcmod() in place of parmchk2"""
    import parmed as pmd
    with tempfile.TemporaryDirectory() as d:
        amber.write_mol2(os.path.join(d, "m.mol2"), el, bonds, xyz, types, q)
        open(os.path.join(d, "m.frcmod"), "w").write(frcmod())
        open(os.path.join(d, "leap.in"), "w").write(f"source leaprc.{amber.FF}\nloadamberparams m.frcmod\n"
                                                    "m = loadmol2 m.mol2\nsaveamberparm m m.prmtop m.inpcrd\nquit\n")
        r = amber._run(["tleap", "-f", "leap.in"], d)
        top = os.path.join(d, "m.prmtop")
        if not os.path.isfile(top) or os.path.getsize(top) == 0:
            raise RuntimeError(f"tleap failed:\n{r.stdout[-3000:]}")
        s = pmd.load_file(top, os.path.join(d, "m.inpcrd"))
    assert [a.type for a in s.atoms] == list(types)
    return s


def omm_system(el, bonds, xyz, types, q, box, cache):
    """the OpenMM System of tleap's GAFF2 for the periodic system (each component from amber.prmtop, cached by its
    types and bonds), with the bonded terms through the periodic boundary"""
    import openmm as mm
    import parmed
    parts = []
    for comp in components(len(el), bonds):
        idx = {a: m for m, a in enumerate(comp)}
        cb = tuple(sorted((idx[i], idx[j]) if idx[i] < idx[j] else (idx[j], idx[i]) for i, j in bonds if i in idx))
        key = (tuple(el[a] for a in comp), cb, tuple(types[a] for a in comp), tuple(np.round(np.asarray(q)[comp], 6)))
        if key not in cache:
            x = np.asarray(xyz)[comp]
            cache[key] = prmtop([el[a] for a in comp], list(cb), x, [types[a] for a in comp], np.asarray(q)[comp])
        parts.append((comp, cache[key]))
    s, order = None, []
    for comp, p in parts:
        s = p.copy(parmed.Structure) if s is None else s + p
        order += comp
    perm = np.argsort(order)                      # system index of each atom
    s.coordinates = np.asarray(xyz)[order]
    s.box = [box[0], box[1], box[2], 90, 90, 90]
    sysm = amber.system(s, box, cutoff=min(1.2, 0.038 * float(min(box))))       # nm; below half the box, also after
                                                                                # the NPT compression (to 0.8 L)
    for f in sysm.getForces():          # Ewald (5e-4): OpenMM's PME on the CPU runs on every core, whatever Threads says
        if isinstance(f, mm.NonbondedForce):
            f.setNonbondedMethod(mm.NonbondedForce.Ewald)
            f.setEwaldErrorTolerance(5e-4)
    return sysm, np.array(order), perm


def _ctx(sysm, integ):
    import openmm as mm
    plat = mm.Platform.getPlatformByName("CPU")
    return mm.Context(sysm, integ, plat, {"Threads": os.environ.get("OPENMM_CPU_THREADS", "2")})


def run_md(el, bonds, xyz, types, q, box, cache, temp, ps, npt=False, new_bonds=(), minimise=True, seed=0, bar=1.0):
    """minimisation (the new bonds first with K/100) and Langevin MD at temp (NPT at bar atm with npt) -> positions, box"""
    import openmm as mm
    from openmm import unit
    sysm, order, perm = omm_system(el, bonds, xyz, types, q, box, cache)
    if npt:
        sysm.addForce(mm.MonteCarloBarostat(bar * unit.atmosphere, temp * unit.kelvin, 25))
    bf = next(f for f in sysm.getForces() if isinstance(f, mm.HarmonicBondForce))
    weak = []
    if new_bonds:
        want = {(min(perm[i], perm[j]), max(perm[i], perm[j])) for i, j in new_bonds}
        for k in range(bf.getNumBonds()):
            a, b, r0, kk = bf.getBondParameters(k)
            if (min(a, b), max(a, b)) in want:
                weak.append((k, a, b, r0, kk))
                bf.setBondParameters(k, a, b, r0, kk * 0.01)
    integ = mm.LangevinMiddleIntegrator(temp * unit.kelvin, 1.0 / unit.picosecond, 1.0 * unit.femtoseconds)
    integ.setRandomNumberSeed(seed + 1)
    ctx = _ctx(sysm, integ)
    ctx.setPeriodicBoxVectors(*(mm.Vec3(*(np.eye(3)[i] * box[i] * 0.1)) for i in range(3)))
    ctx.setPositions(np.asarray(xyz)[order] * 0.1)
    if minimise:
        mm.LocalEnergyMinimizer.minimize(ctx, 10.0, 2000)
        if weak:
            for k, a, b, r0, kk in weak:
                bf.setBondParameters(k, a, b, r0, kk)
            bf.updateParametersInContext(ctx)
            mm.LocalEnergyMinimizer.minimize(ctx, 10.0, 2000)
    ctx.setVelocitiesToTemperature(temp * unit.kelvin, seed + 1)
    integ.step(int(ps * 1000))
    st = ctx.getState(getPositions=True, enforcePeriodicBox=True)
    x = st.getPositions(asNumpy=True).value_in_unit(unit.angstrom)[perm]
    b = np.diag(st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.angstrom))
    return np.array(x), np.array(b)


def ramp(el, bonds, xyz, types, q, box, cache, t0, t1, ps, seed=0, steps=10):
    """NPT from t0 to t1 in steps"""
    for k, t in enumerate(np.linspace(t0, t1, steps)):
        xyz, box = run_md(el, bonds, xyz, types, q, box, cache, float(t), ps / steps, npt=True, minimise=(k == 0),
                          seed=seed + k)
    return xyz, box


# ------------------------------------------------------------------ build
def monomer(smi):
    mol, xyz, smi3, mb = P.embed(smi)
    types, _ = amber.antechamber(mb, xyz)
    return mol, amber.relax(mol, xyz, types, charges_of(types, mol[1], lenient=True)), types


def build(seed, n_dgeba=20, log=lambda *a: print(*a, flush=True)):
    n_deta = n_dgeba * 2 // 5
    (de, db), dx, dt = monomer(DGEBA)
    (ae, ab), ax, at = monomer(DETA)
    mols, confs, types, res = [], [], [], []
    for k in range(n_dgeba + n_deta):
        e, b, x, t = (de, db, dx, dt) if k < n_dgeba else (ae, ab, ax, at)
        mols.append((e, b))
        confs.append(x)
        types += list(t)
        res += [k] * len(e)
    el = [e for m in mols for e in m[0]]
    bonds, off = [], 0
    for e, b in mols:
        bonds += [(i + off, j + off) for i, j in b]
        off += len(e)
    L = (P.mass(mols) / 0.8 / 0.60221408) ** (1 / 3)        # packed at 0.8 g/cm3
    box = np.array([L, L, L])
    xyz = P.pack(mols, confs, box, seed=seed)
    # the epoxides: (the C of the CH2, the O, the C of the CH)
    ring, dnb = [], neighbours(len(de), db)
    for o_ in (a for a, e in enumerate(de) if e == "O"):
        cs = dnb[o_]
        if len(cs) == 2 and cs[1] in dnb[cs[0]]:
            ch2 = next(c for c in cs if sum(de[h] == "H" for h in dnb[c]) == 2)
            ring.append((ch2, o_, next(c for c in cs if c != ch2)))
    ring = [(m * len(de) + a, m * len(de) + b, m * len(de) + c) for m in range(n_dgeba) for a, b, c in ring]
    amines = [i for i, e in enumerate(el) if e == "N"]
    cache = {}
    q = charges_of(types, bonds, lenient=True)
    log(f"packed: {len(el)} atoms, {len(ring)} epoxides, {len(amines)} N, box {L:.1f} A")
    xyz, box = run_md(el, bonds, xyz, types, q, box, cache, 500.0, 30.0, npt=True, seed=seed, bar=1000.0)
    xyz, box = run_md(el, bonds, xyz, types, q, box, cache, 500.0, 30.0, npt=True, minimise=False, seed=seed)
    log(f"compressed: box {box[0]:.2f} A, density {P.mass(mols) / 0.60221408 / np.prod(box):.3f}")
    reacted, rc, step, ftypes = set(), 4.0, 0, {}
    while len(reacted) < CONVERSION * len(ring):
        nb = neighbours(len(el), bonds)
        nh = {n: [h for h in nb[n] if el[h] == "H"] for n in amines}
        cand = []
        for r, (c, o, cx) in enumerate(ring):
            if r in reacted:
                continue
            for n in amines:
                if nh[n]:
                    d = np.linalg.norm(mic(xyz[n] - xyz[c], box))
                    if d < rc:
                        cand.append((d, r, n))
        cand.sort()
        used_r, used_n, new = set(), set(), []
        for d, r, n in cand:
            if r in used_r or n in used_n or len(new) >= 8:
                continue
            used_r.add(r)
            used_n.add(n)
            new.append((r, n))
        if not new:
            rc += 0.5
            if rc > 9.0:
                break
            continue
        touched, new_bonds = set(), []
        for r, n in new:
            c, o, cx = ring[r]
            h = min(nh[n], key=lambda a: np.linalg.norm(mic(xyz[a] - xyz[o], box)))
            bonds = [b for b in bonds if set(b) not in ({c, o}, {n, h})] + [(n, c), (o, h)]
            v = mic(xyz[o] - xyz[cx], box)
            v /= np.linalg.norm(v)
            w = np.cross(v, [1.0, 0.0, 0.0] if abs(v[0]) < 0.9 else [0.0, 1.0, 0.0])
            w /= np.linalg.norm(w)                      # the H at 109 degrees from the C (in line, a torsion is singular)
            xyz[h] = xyz[o] + 0.97 * (v * np.cos(np.radians(71.0)) + w * np.sin(np.radians(71.0)))
            res[h] = res[c]                                # the H now belongs to the DGEBA (its OH)
            new_bonds.append((n, c))
            reacted.add(r)
            touched |= {res[c], res[n]}
        # the types of the residues touched (fragments); every other residue keeps its types
        t_new = answer_types(el, bonds, xyz, box, res, cache=ftypes, only=touched)
        types = [t_new[i] if res[i] in touched else types[i] for i in range(len(el))]
        q = charges_of(types, bonds, lenient=True)
        step += 1
        xyz, box = run_md(el, bonds, xyz, types, q, box, cache, 500.0, 2.0, new_bonds=new_bonds, seed=seed + step)
        log(f"step {step}: {len(new)} bonds (r_c {rc:.1f} A), conversion {len(reacted) / len(ring):.3f}")
    xyz, box = run_md(el, bonds, xyz, types, q, box, cache, 500.0, 50.0, npt=True, seed=seed + 900)
    xyz, box = ramp(el, bonds, xyz, types, q, box, cache, 500.0, 300.0, 50.0, seed=seed + 910)
    xyz, box = run_md(el, bonds, xyz, types, q, box, cache, 300.0, 50.0, npt=True, minimise=False, seed=seed + 950)
    return el, bonds, xyz, box, res, len(reacted) / len(ring)


def save_network(path, el, bonds, xyz, box, res, comment, ff=None):
    """the network with the answer: the types of the fragments (checked against antechamber on the whole network) and the
    charges of the increments; one molecule per component"""
    xyz = np.asarray(xyz) % np.asarray(box)                  # the atoms in the box
    types = answer_types(el, bonds, xyz, box, res, cache={})
    try:
        whole = whole_types(el, bonds, xyz, box)
        diff = sum(a != b for a, b in zip(types, whole))
    except (RuntimeError, AssertionError) as e:              # the check failed to run: the answer is still written
        print("antechamber on the whole network:", str(e)[:300], flush=True)
        diff = None
    q = charges_of(types, bonds)
    comps = components(len(el), bonds)
    order = [a for c in comps for a in c]
    mols = []
    for c in comps:
        idx = {a: m for m, a in enumerate(c)}
        mols.append(([el[a] for a in c], [(idx[i], idx[j]) for i, j in bonds if i in idx]))
    P.save(path, mols, np.asarray(xyz)[order], [types[a] for a in order], q[order], box=box, comment=comment)
    d = json.load(open(path[:-7] + ".json"))
    d.update(network=True, residues=[int(res[a]) for a in order],
             whole_antechamber_differs=None if diff is None else int(diff))
    json.dump(d, open(path[:-7] + ".json", "w"))
    return types, q, diff


def load_network(path):
    """elements, bonds, positions, box, residues of a network file"""
    mols, xyz, box, types, q, _ = P.load(path)
    d = json.load(open(path[:-7] + ".json"))
    el = [e for m in mols for e in m[0]]
    bonds, off = [], 0
    for e, b in mols:
        bonds += [(i + off, j + off) for i, j in b]
        off += len(e)
    return el, bonds, xyz, box, d["residues"], types, q


def signature(types, el, bonds, atoms):
    """what tells two residues apart for the references: the sorted types of their atoms and of the atoms bonded to them"""
    nb = neighbours(len(el), bonds)
    inside = set(atoms)
    return (tuple(sorted(types[a] for a in atoms)),
            tuple(sorted(f"{types[a]}-{types[b]}" for a in atoms for b in nb[a] if b not in inside)))


def references(network, frames=3, seed=0):
    """the references cut from a network (its residues with the atoms within 3 bonds, capped: fragment), one per kind of
    residue (signature), each as cut and after 10, 20, ... ps of MD at 413 K in vacuum (frames), and the two monomers as
    built and after MD; their types from antechamber on the whole fragment, their charges from the increments.
    -> [(name, molecules, positions, types, charges, comment)]"""
    el, bonds, xyz, box, res, t_net, _ = load_network(network)
    out, seen, more = [], {}, {}
    for atoms in residues(el, bonds, res):
        kind = "DGEBA" if len(atoms) > 30 else "DETA"
        sig = signature(t_net, el, bonds, atoms)
        fel, fb, fx, _ = fragment(el, bonds, xyz, box, atoms)
        types = amber.types_of(fel, fb, fx)
        q = charges_of(types, fb)
        if sig in seen:                                  # another residue of a kind already seen: as cut only
            more[sig] = more.get(sig, 0) + 1
            out.append((f"epoxy_{kind}_{seen[sig] + 1:02d}_cut{more[sig]}", [(fel, fb)], fx, types, q,
                        f"{kind} of the network with the atoms within 3 bonds, capped"))
            continue
        seen[sig] = len(seen)
        name = f"epoxy_{kind}_{seen[sig] + 1:02d}"
        mol = (fel, fb)
        out.append((name, [mol], fx, types, q, f"{kind} of the network with the atoms within 3 bonds, capped"))
        x = amber.relax(mol, fx, types, q)
        for k, f in enumerate(amber.md(mol, x, types, q, temp=413.0, every_ps=10.0, n=frames, seed=seed + seen[sig])):
            out.append((f"{name}_md413K_{k + 1}", [mol], f, types, q,
                        f"{kind} of the network with the atoms within 3 bonds, capped, {10 * (k + 1)} ps at 413 K"))
    for kind, smi in (("DGEBA", DGEBA), ("DETA", DETA)):
        mol, x, smi3, types, q = amber.built(smi)
        out.append((f"epoxy_{kind}_monomer", [mol], x, types, q, f"{kind} monomer"))
        for k, f in enumerate(amber.md(mol, x, types, q, temp=413.0, every_ps=10.0, n=frames, seed=seed + 77)):
            out.append((f"epoxy_{kind}_monomer_md413K_{k + 1}", [mol], f, types, q,
                        f"{kind} monomer, {10 * (k + 1)} ps at 413 K"))
    return out


if __name__ == "__main__":
    args = amber.args()
    if args[0] == "build":
        seed, out = int(args[1]), os.path.abspath(args[2])
        n = int(args[3]) if len(args) > 3 else 20
        el, bonds, xyz, box, res, conv = build(seed, n)
        import pickle
        pickle.dump((el, bonds, xyz, box, res, conv), open(out[:-7] + ".build.pkl", "wb"))     # until it is saved
        types, q, diff = save_network(out, el, bonds, xyz, box, res,
                                      comment=f"DGEBA-DETA network, {n} DGEBA, {n * 2 // 5} DETA, conversion {conv:.3f}")
        print(f"{out}: {len(el)} atoms, conversion {conv:.3f}, density "
              f"{sum(P.MASS[e] for e in el) / 0.60221408 / np.prod(box):.4f}, box {box[0]:.2f} A, "
              f"whole antechamber differs at {diff} atoms, net {q.sum():+.6f}")
        os.remove(out[:-7] + ".build.pkl")
    elif args[0] == "md":
        # python epoxy.py md NETWORK.extxyz WORK PS RESULTS.json: envff (gaff2) on the network from its elements,
        # positions and box; NPT MD at 1 atm in LAMMPS with the files of envff (PPPM 1e-5, LJ cut at 12 A with the tail
        # correction, 1 fs, Nose-Hoover; minimised first): 100 ps at 500 K, cooled to 300 K in 100 ps, then PS ps at
        # 300 K, whose second half gives the density; a frame every 20 ps of these PS typed again by envff
        import ase.io
        from ase import Atoms
        from lammps import lammps
        from lammps.formats import LogFile
        import envff
        f, W, PS, OUT = os.path.abspath(args[1]), os.path.abspath(args[2]), float(args[3]), os.path.abspath(args[4])
        el, bonds, xyz, box, res, T0, Q0 = load_network(f)
        out = os.path.join(W, "lammps_epoxy")
        os.makedirs(out, exist_ok=True)
        quiet = lambda *a: None                                                  # noqa: E731
        s = envff.build(amber.FF, f, out, log=quiet)
        wrong_start = int((np.array(s.types) != np.array(T0)).sum() + (np.abs(np.array(s.charges) - Q0) > 1e-6).sum())
        log = os.path.join(out, "log.lammps")
        if not os.path.isfile(os.path.join(out, "final.data")):
            lmp = lammps(cmdargs=["-log", log, "-screen", "none"])
            lmp.commands_list(s.commands())
            lmp.commands_string(f"""
                thermo_style custom step temp press pe vol density
                thermo 1000
                minimize 1.0e-6 1.0e-6 1000 10000
                reset_timestep 0
                thermo 100
                velocity all create 500 4928459 mom yes rot no dist gaussian
                timestep 1.0
                fix npt all npt temp 500 500 100 iso 1.0 1.0 1000
                run 100000
                unfix npt
                fix npt all npt temp 500 300 100 iso 1.0 1.0 1000
                run 100000
                unfix npt
                reset_timestep 0
                fix npt all npt temp 300 300 100 iso 1.0 1.0 1000
                dump d all custom 20000 {os.path.join(out, "traj.lammpstrj")} id element x y z
                dump_modify d sort id element {" ".join(s.elements)}
                run {int(round(PS * 1000))}
                write_data {os.path.join(out, "final.data")}
            """)
            lmp.close()
        run = LogFile(log).runs[-1]
        rows = np.column_stack([np.array(run["Step"]) / 1000.0, run["Density"], run["Temp"]])
        late = rows[rows[:, 0] > PS / 2]
        blocks = np.array_split(late[:, 1], 5)
        frames = ase.io.read(os.path.join(out, "traj.lammpstrj"), index=":", format="lammps-dump-text")
        import tempfile
        per = []
        for k, fr in enumerate(frames):
            at = Atoms(fr.get_chemical_symbols(), positions=fr.positions, cell=fr.cell, pbc=True)
            with tempfile.TemporaryDirectory(dir=W) as d:
                try:
                    sf = envff.build(amber.FF, at, d, log=quiet)
                except envff.TypingError as e:
                    per.append(dict(frame=k, stopped=str(e)[:300]))
                    continue
                wrong = int((np.array(sf.types) != np.array(T0)).sum() + (np.abs(np.array(sf.charges) - Q0) > 1e-6).sum())
                per.append(dict(frame=k, wrong=wrong, min_similarity=round(sf.report["min_similarity_soap"], 4)))
        r = dict(atoms=len(el), wrong_start=wrong_start, ps=PS, density=round(float(late[:, 1].mean()), 4),
                 stderr=round(float(np.std([b.mean() for b in blocks], ddof=1) / np.sqrt(len(blocks))), 4),
                 temperature=round(float(late[:, 2].mean()), 1), frames=len(frames),
                 frames_typed=sum("wrong" in x for x in per), frames_wrong=sum(x.get("wrong", 0) for x in per),
                 min_similarity=min((x["min_similarity"] for x in per if "min_similarity" in x), default=None),
                 per_frame=per)
        os.makedirs(os.path.dirname(OUT), exist_ok=True)
        np.savetxt(os.path.join(os.path.dirname(OUT), "..", "md", "lammps_epoxy.csv"), rows, delimiter=",",
                   fmt=["%.1f", "%.5f", "%.1f"], header="time_ps,density,temperature", comments="")
        res_all = json.load(open(OUT)) if os.path.isfile(OUT) else {}
        res_all["epoxy_network"] = r
        json.dump(res_all, open(OUT, "w"), indent=1)
        print(json.dumps({k: v for k, v in r.items() if k != "per_frame"}))
    elif args[0] == "answer":
        el, bonds, xyz, box, res, t0, q0 = load_network(args[1])
        t = answer_types(el, bonds, xyz, box, res, cache={})
        w = whole_types(el, bonds, xyz, box)
        print("fragments vs file:", sum(a != b for a, b in zip(t, t0)), " whole vs fragments:",
              sum(a != b for a, b in zip(t, w)))
