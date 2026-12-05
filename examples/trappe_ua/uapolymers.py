"""United-atom chains for the library trappe_ua and its tests: the all-atom chains of ../oplsaa/polymers.py (SMILES, Open
Babel) with their H taken out, typed by Foyer's TraPPE-UA (trappe-ua.xml), and Foyer's TraPPE-UA in OpenMM for the
minimisation, the MD and the forces.  Needs rdkit, openbabel, foyer, parmed, openmm and packmol (conda-forge).

A united atom is a C with its H, at the position of the C.  Foyer names them by their H: _CH4, _CH3, _CH2, _HC (CH) and C
(a quaternary C).  A molecule is kept as (sites, bonds) with these names, so that Foyer's topology is rebuilt exactly; the
structure files (extxyz) give every site as the element C, which is what envff reads."""
import collections
import json
import logging
import os
import subprocess
import sys
import tempfile
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "oplsaa"))
import polymers as AA  # noqa: E402  (SMILES, Open Babel, extxyz)

warnings.filterwarnings("ignore")
logging.getLogger("foyer").setLevel(logging.ERROR)

POLYMERS = {
    "PE":  "polyethylene",
    "PP":  "atactic polypropylene",
    "PIB": "polyisobutylene",
    "P1B": "atactic poly(1-butene)",
}
SITE = {4: "_CH4", 3: "_CH3", 2: "_CH2", 1: "_HC", 0: "C"}       # Foyer's united atoms, by the number of H on the C
MASS = {"_CH4": 16.043, "_CH3": 15.035, "_CH2": 14.027, "_HC": 13.019, "C": 12.011}


def chain_smiles(p, n, seed=0, units=None):
    """the all-atom SMILES of the chain (../oplsaa/polymers.py)"""
    return AA.chain_smiles(p, n, seed=seed, units=units)


def united(smi):
    """(sites, bonds), positions (A) and the SMILES of the 3D structure: the all-atom chain of Open Babel (polymers.embed)
    with its H taken out"""
    (el, bonds), xyz, smi3 = AA.embed(smi)
    nh = collections.Counter()
    for i, j in bonds:
        if el[i] == "H":
            nh[j] += 1
        if el[j] == "H":
            nh[i] += 1
    keep = [i for i, e in enumerate(el) if e != "H"]
    assert all(el[i] == "C" for i in keep), "only hydrocarbons"
    idx = {i: k for k, i in enumerate(keep)}
    sites = [SITE[nh[i]] for i in keep]
    return (sites, [(idx[i], idx[j]) for i, j in bonds if i in idx and j in idx]), np.asarray(xyz)[keep], smi3


def structure(mols, xyz, box=None):
    """a parmed structure of the united-atom molecules (one residue each), untyped"""
    import parmed as pmd
    s = pmd.Structure()
    off = 0
    for k, (sites, bonds) in enumerate(mols):
        for n in sites:
            s.add_atom(pmd.Atom(name=n, atomic_number=6 if n == "C" else 0, mass=MASS[n]), resname=f"M{k:03d}", resnum=k)
        for i, j in bonds:
            s.bonds.append(pmd.Bond(s.atoms[off + i], s.atoms[off + j]))
        off += len(sites)
    s.coordinates = np.asarray(xyz)
    if box is not None:
        s.box = [box[0], box[1], box[2], 90, 90, 90]
    return s


def foyer_types(mols, xyz, box=None):
    """the parmed structure typed by Foyer's TraPPE-UA (types, charges and parameters)"""
    import foyer
    ff = foyer.Forcefield(name="trappe-ua")
    return ff.apply(structure(mols, xyz, box), assert_dihedral_params=False, verbose=False)


def missing_dihedrals(s):
    """the proper dihedrals of the bonds that Foyer gave no torsion (by class: Foyer's file has none for CHX-C-C-CHY and
    CHX-CH-C-CHY)"""
    nb = collections.defaultdict(set)
    for b in s.bonds:
        nb[b.atom1.idx].add(b.atom2.idx)
        nb[b.atom2.idx].add(b.atom1.idx)
    key = lambda t: min(t, t[::-1])                                                  # noqa: E731
    props = {key((i, j, k, l)) for b in s.bonds for j, k in ((b.atom1.idx, b.atom2.idx),) for i in nb[j] - {k}
             for l in nb[k] - {i, j}}
    have = {key((d.atom1.idx, d.atom2.idx, d.atom3.idx, d.atom4.idx)) for d in s.rb_torsions}
    cls = lambda i: s.atoms[i].atom_type.atom_class if s.atoms[i].atom_type else s.atoms[i].type    # noqa: E731
    return collections.Counter("-".join(cls(i) for i in t) for t in props - have)


# ------------------------------------------------------------------ files
def save(path, mols, xyz, box=None, comment="", smiles=None):
    """type the structure with Foyer and write path (.extxyz: every site as C, with the columns fftype, ffcharge and bonds)
    and its molecules (.json: the site names and bonds); returns the parmed structure"""
    s = foyer_types(mols, xyz, box)
    n = sum(len(m[0]) for m in mols)
    pairs, off = [], 0
    for sites, bonds in mols:
        pairs += [(off + i, off + j) for i, j in bonds]
        off += len(sites)
    AA.write_extxyz(path, ["C"] * n, xyz, [a.type for a in s.atoms], [a.charge for a in s.atoms], box, comment, bonds=pairs)
    json.dump(dict(molecules=[dict(sites=" ".join(m[0]), bonds=[int(x) for b in m[1] for x in b]) for m in mols],
                   smiles=smiles, box=None if box is None else [float(x) for x in box], comment=comment,
                   missing_dihedrals=dict(missing_dihedrals(s))),
              open(path[:-7] + ".json", "w"))
    return s


def load(path):
    """molecules, positions (A), box (A or None), types, charges of a structure written by save"""
    d = json.load(open(path[:-7] + ".json"))
    mols = [(m["sites"].split(), list(zip(m["bonds"][::2], m["bonds"][1::2]))) for m in d["molecules"]]
    L = open(path).read().splitlines()
    t = [l.split() for l in L[2:2 + int(L[0])]]
    return (mols, np.array([[float(v) for v in x[1:4]] for x in t]), None if d["box"] is None else np.array(d["box"]),
            [x[4] for x in t], np.array([float(x[5]) for x in t]))


def mass(mols):
    return sum(MASS[n] for sites, _ in mols for n in sites)


# ------------------------------------------------------------------ Foyer's TraPPE-UA in OpenMM
def system(mols, xyz, box=None, cutoff=1.4, dispersion=False):
    """the OpenMM System of Foyer's TraPPE-UA (ParmEd; Lorentz-Berthelot, no LJ within 3 bonds): no cutoff in vacuum, the LJ
    cut at `cutoff` (nm, no switching) with a box; no charges; flexible (harmonic) bonds.
    TraPPE has no LJ within 3 bonds (Foyer's file: lj14scale 0).  ParmEd excludes the pairs within 3 bonds, but then gives
    the two end atoms of every torsion the full LJ (scaled by the scnb of the torsion type, 1), because the structure has
    no 1-4 pairs of its own.  So every exception is set to zero here."""
    import openmm as mm
    from openmm import app, unit
    s = foyer_types(mols, xyz, box)
    if box is None:
        sysm = s.createSystem(nonbondedMethod=app.NoCutoff, constraints=None, removeCMMotion=False)
    else:
        sysm = s.createSystem(nonbondedMethod=app.CutoffPeriodic, nonbondedCutoff=cutoff * unit.nanometer, constraints=None,
                              removeCMMotion=False)
    for f in sysm.getForces():
        if isinstance(f, mm.NonbondedForce):
            for k in range(f.getNumExceptions()):
                i, j, _, sig, _ = f.getExceptionParameters(k)
                f.setExceptionParameters(k, i, j, 0.0, sig, 0.0)
            if box is not None:
                f.setUseDispersionCorrection(dispersion)
                f.setUseSwitchingFunction(False)
                f.setReactionFieldDielectric(1.0)                 # no charges: the reaction field adds nothing
        elif isinstance(f, mm.CustomNonbondedForce):
            raise ValueError("TraPPE-UA with Lorentz-Berthelot needs no CustomNonbondedForce")
    return s, sysm


def _context(sysm, xyz, box=None, integ=None, platform="CPU"):
    import openmm as mm
    ctx = mm.Context(sysm, integ or mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName(platform))
    if box is not None:
        ctx.setPeriodicBoxVectors(*(mm.Vec3(*(np.eye(3)[i] * box[i] * 0.1)) for i in range(3)))
    ctx.setPositions(np.asarray(xyz) * 0.1)
    return ctx


def _positions(ctx):
    from openmm import unit
    return ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.angstrom)


def relax(mol, xyz, tol=0.1):
    """the energy minimum (Foyer's TraPPE-UA, OpenMM, vacuum) next to xyz"""
    import openmm as mm
    _, sysm = system([mol], xyz)
    ctx = _context(sysm, xyz)
    mm.LocalEnergyMinimizer.minimize(ctx, tol, 0)
    x = _positions(ctx)
    c = AA.clash(mol, x)
    assert c is None, f"sites {c:.2f} A apart after the minimisation"
    return x


def minimise(mols, xyz, box, tol=10.0):
    """the energy minimum of a periodic cell (the box fixed) next to xyz; the chains stay whole"""
    import openmm as mm
    _, sysm = system(mols, xyz, box)
    ctx = _context(sysm, xyz, box)
    mm.LocalEnergyMinimizer.minimize(ctx, tol, 0)
    return _positions(ctx)


def _langevin(temp, seed):
    import openmm as mm
    from openmm import unit
    integ = mm.LangevinMiddleIntegrator(temp * unit.kelvin, 1.0 / unit.picosecond, 1.0 * unit.femtoseconds)
    integ.setRandomNumberSeed(seed + 1)
    return integ


def shake_up(mol, xyz, temp=600.0, ps=30.0, seed=0, radius=None):
    """a random conformation of a chain: Langevin MD in vacuum (Foyer's TraPPE-UA) from xyz; with radius (A), the sites are
    kept within that distance of the centre (flat-bottom restraint), so that the chain becomes compact"""
    import openmm as mm
    from openmm import unit
    _, sysm = system([mol], xyz)
    if radius:
        c = np.asarray(xyz).mean(0) * 0.1
        f = mm.CustomExternalForce("k*step(d-R)*(d-R)^2; d=sqrt((x-cx)^2+(y-cy)^2+(z-cz)^2)")
        for k, v in (("k", 500.0), ("R", radius * 0.1), ("cx", c[0]), ("cy", c[1]), ("cz", c[2])):
            f.addGlobalParameter(k, v)
        for i in range(len(xyz)):
            f.addParticle(i, [])
        sysm.addForce(f)
    integ = _langevin(temp, seed)
    ctx = _context(sysm, xyz, integ=integ)
    mm.LocalEnergyMinimizer.minimize(ctx, 10.0, 500)
    ctx.setVelocitiesToTemperature(temp * unit.kelvin, seed + 1)
    integ.step(int(ps * 1000))
    x = _positions(ctx)
    return x - x.mean(0)


def frames(mol, xyz, temp=413.0, every_ps=10.0, n=5, seed=0):
    """n frames, every every_ps, of Langevin MD in vacuum (Foyer's TraPPE-UA) from a minimised chain"""
    from openmm import unit
    _, sysm = system([mol], xyz)
    integ = _langevin(temp, seed)
    ctx = _context(sysm, xyz, integ=integ)
    ctx.setVelocitiesToTemperature(temp * unit.kelvin, seed + 1)
    out = []
    for _ in range(n):
        integ.step(int(every_ps * 1000))
        x = _positions(ctx)
        out.append(x - x.mean(0))
    return out


def cell(smiles, density, seed=0, tol=2.5, temp=600.0, ps=15.0):
    """an amorphous cell of the united-atom chains `smiles` (one copy each) at the density (g/cm3): each chain made compact
    by shake_up (within a sphere of 1.15 x the radius it has at 0.8 g/cm3), packed by packmol with periodic boundaries, and
    the cell minimised.  Returns mols, xyz (A, every chain whole), box (A), smiles of the 3D structures"""
    mols, confs, smi3 = [], [], []
    for k, smi in enumerate(smiles):
        mol, xyz, s3 = united(smi)
        r = 1.15 * (3.0 * mass([mol]) / (0.8 * 0.60221408) / (4.0 * np.pi)) ** (1 / 3)
        mols.append(mol)
        confs.append(shake_up(mol, relax(mol, xyz), temp, ps, seed=seed * 100 + k, radius=r))
        smi3.append(s3)
    L = (mass(mols) / density / 0.60221408) ** (1 / 3)
    with tempfile.TemporaryDirectory() as d:
        inp = [f"tolerance {tol}", "filetype xyz", "output out.xyz", f"seed {seed + 1}", f"pbc 0. 0. 0. {L:.4f} {L:.4f} {L:.4f}"]
        for i, ((sites, _), x) in enumerate(zip(mols, confs)):
            open(os.path.join(d, f"m{i}.xyz"), "w").write(
                f"{len(sites)}\n\n" + "".join(f"C {p[0]:.5f} {p[1]:.5f} {p[2]:.5f}\n" for p in x))
            inp += [f"structure m{i}.xyz", "  number 1", "end structure"]
        open(os.path.join(d, "in.inp"), "w").write("\n".join(inp) + "\n")
        with open(os.path.join(d, "in.inp")) as f:
            r = subprocess.run(["packmol"], stdin=f, cwd=d, capture_output=True, text=True)
        if not os.path.isfile(os.path.join(d, "out.xyz")):
            raise RuntimeError("packmol failed:\n" + r.stdout[-2000:])
        xyz = np.array([[float(v) for v in l.split()[1:4]] for l in open(os.path.join(d, "out.xyz")).read().splitlines()[2:]])
    box = np.array([L, L, L])
    return mols, minimise(mols, xyz, box), box, smi3
