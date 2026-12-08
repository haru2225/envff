"""GAFF2 (and GAFF) for the example gaff2: the types of antechamber, AM1-BCC charges, the bond charge increments (BCI) that
make the charges of any polymer chain from its types, and the force field of tleap in OpenMM (the right answer of the tests).
Needs AmberTools (antechamber, sqm, parmchk2, tleap), ParmEd, OpenMM and RDKit; $AMBERHOME or the AmberTools of this Python
environment.

Charges.  AM1-BCC charges are made for a whole molecule, so the same group gets other charges in a chain of another length.
Here they are made a function of the local environment: each bond carries a charge increment that depends on the two atoms
it joins, and the charge of an atom is the sum of the increments of its bonds (as in MMFF94),
    q_i = sum_j s_ij b(l_i, l_j),     s_ij = +1 if l_i < l_j else -1,   b = 0 when l_i = l_j,
where l_i, the label of atom i, is its GAFF2 type (DEPTHS = (0,); labels of depth 1 add the types of the bonded atoms,
c3(c3,c3,hc,hc) for the C of a CH2 in a chain).  Every molecule is then exactly neutral, whatever its length, ends and
units, and the charge of an atom depends on its type and the types of its bonded atoms only.  The increments are fitted by
least squares to the AM1-BCC charges of capped oligomers (make_charges.py, bci.json) and rounded to 1e-6 e."""
import collections
import json
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
FF = "gaff2"               # the force field of the functions below (use)
DIR = HERE                 # the folder of its files: bci.json, frcmod.polymers, test/, results/, md/
BCI = os.path.join(DIR, "bci.json")


def use(ff):
    """gaff2 (the default) or gaff: the atom types, parameter files and charge increments of the functions below, and the
    folder of their files (this one for gaff2, gaff/ for gaff)"""
    global FF, DIR, BCI
    assert ff in ("gaff2", "gaff"), ff
    FF, DIR = ff, HERE if ff == "gaff2" else os.path.join(HERE, ff)
    BCI = os.path.join(DIR, "bci.json")


def args(argv=None):
    """the command line without its options; --ff=gaff selects GAFF (use)"""
    argv = sys.argv[1:] if argv is None else argv
    for a in argv:
        if a.startswith("--ff="):
            use(a.split("=", 1)[1])
    return [a for a in argv if not a.startswith("--")]


def amberhome():
    for d in (os.environ.get("AMBERHOME"), sys.prefix):
        if d and os.path.isdir(os.path.join(d, "dat", "leap")):
            return d
    raise RuntimeError("AmberTools not found: set AMBERHOME")


def _run(args, cwd):
    home = amberhome()
    exe = os.path.join(home, "bin", args[0])
    r = subprocess.run([exe if os.path.isfile(exe) else args[0]] + args[1:], cwd=cwd, capture_output=True, text=True,
                       env=dict(os.environ, AMBERHOME=home))
    return r


def parm_dat():
    """gaff2.dat (or gaff.dat) of AmberTools"""
    return os.path.join(amberhome(), "dat", "leap", "parm", f"{FF}.dat")


# ------------------------------------------------------------------ antechamber
def read_mol2(path):
    """names, positions, types, charges of the atoms of a mol2 file"""
    L = open(path).read().split("@<TRIPOS>ATOM")[1].split("@<TRIPOS>")[0].strip().splitlines()
    f = [l.split() for l in L]
    return ([x[1] for x in f], np.array([[float(v) for v in x[2:5]] for x in f]), [x[5] for x in f],
            np.array([float(x[8]) for x in f]))


def antechamber(molblock, xyz, bcc=False, keep=None):
    """the GAFF2 types (and with bcc the AM1-BCC charges: AM1 geometry optimisation by sqm, as antechamber does by default)
    of one neutral molecule given as an MDL mol block with its bond orders; the atoms stay in their order (checked by their
    positions).  keep: a folder for the files of antechamber"""
    with tempfile.TemporaryDirectory() as d:
        open(os.path.join(d, "m.sdf"), "w").write(molblock)
        args = ["antechamber", "-i", "m.sdf", "-fi", "sdf", "-o", "out.mol2", "-fo", "mol2", "-at", FF, "-pf", "y",
                "-dr", "no"] + (["-c", "bcc", "-nc", "0"] if bcc else [])
        r = _run(args, d)
        if not os.path.isfile(os.path.join(d, "out.mol2")):
            raise RuntimeError(f"antechamber failed:\n{r.stdout[-1500:]}\n{r.stderr[-1500:]}")
        if keep:
            os.makedirs(keep, exist_ok=True)
            for f in os.listdir(d):
                shutil.copy(os.path.join(d, f), keep)
        _, x, types, q = read_mol2(os.path.join(d, "out.mol2"))
    assert len(types) == len(xyz) and np.abs(x - np.asarray(xyz)).max() < 2e-3, "antechamber changed the atom order"
    return types, (q if bcc else None)


def types_of(el, bonds, xyz):
    """the types of antechamber for one molecule given by its elements, bonds and positions only: every bond is written as
    single, and antechamber finds the bond orders itself (its default -j 4)"""
    from rdkit import Chem
    m = Chem.RWMol()
    for e in el:
        m.AddAtom(Chem.Atom(e))
    for i, j in bonds:
        m.AddBond(int(i), int(j), Chem.BondType.SINGLE)
    Chem.SanitizeMol(m)
    conf = Chem.Conformer(len(el))
    for i, x in enumerate(np.asarray(xyz)):
        conf.SetAtomPosition(i, [float(v) for v in x])
    m.AddConformer(conf)
    return antechamber(Chem.MolToMolBlock(m), xyz)[0]


# ------------------------------------------------------------------ bond charge increments
def neighbours(n, bonds):
    nb = [[] for _ in range(n)]
    for i, j in bonds:
        nb[i].append(j)
        nb[j].append(i)
    return nb


DEPTHS = (0,)              # the labels of the increments: the types themselves (labels of depth 1 or 2 fit AM1-BCC better,
                           # but make a charge depend on atoms 2 or 3 bonds away, which the SOAP of envff does not resolve
                           # well enough: README)


def labels(types, bonds, depth=2):
    """the label of every atom: depth 0, its type; depth 1, its type and the sorted types of its bonded atoms,
    'c3(c3,hc,hc,hc)'; depth 2, its type and the sorted labels of depth 1 of its bonded atoms, 'hc(c3(c3,hc,hc,hc))'"""
    nb = neighbours(len(types), bonds)
    lab = list(types)
    for _ in range(depth):
        lab = [f"{t}({','.join(sorted(lab[j] for j in nb[i]))})" for i, t in enumerate(types)]
    return lab


def bci_terms(types, bonds, depth=2):
    """[(i, j, key, sign)]: the bonds whose two labels differ, the key (the two labels sorted) of their increment and the
    sign of the increment on atom i (atom j gets the opposite)"""
    lab = labels(types, bonds, depth)
    out = []
    for i, j in bonds:
        a, b = lab[i], lab[j]
        if a != b:
            out.append((i, j, (a, b) if a < b else (b, a), 1.0 if a < b else -1.0))
    return out


def load_bci(path=None):
    """{depth: {(label, label): increment}} of bci.json"""
    d = json.load(open(path or BCI))
    return {int(n): {tuple(k.split(" ")): v for k, v in t.items()} for n, t in d["increments"].items()}


def bci_charges(types, bonds, table=None, count=None):
    """the charges of a molecule from its types and bonds: the sum of the increments of the bonds of each atom.  The
    increment of a bond is that of the labels of its atoms of the first depth of DEPTHS, else (a bond that the fit molecules
    do not have) of the next; a bond with two equal labels has none.  KeyError for a bond without any.  count: a dict that
    gets the number of bonds of each depth"""
    table = load_bci() if table is None else table
    terms = {d: {(min(i, j), max(i, j)): (i, j, k, s) for i, j, k, s in bci_terms(types, bonds, d)} for d in DEPTHS}
    q = np.zeros(len(types))
    missing = set()
    for i, j in bonds:
        for d in DEPTHS:
            t = terms[d].get((min(i, j), max(i, j)))
            if t is None:                          # equal labels (then those of depth 1 too): no increment
                break
            if t[2] in table[d]:
                q[t[0]] += t[3] * table[d][t[2]]
                q[t[1]] -= t[3] * table[d][t[2]]
                if count is not None:
                    count[d] = count.get(d, 0) + 1
                break
        else:
            missing.add(" ".join(terms[DEPTHS[-1]][(min(i, j), max(i, j))][2]))
    if missing:
        raise KeyError(f"no charge increment for the bonds {', '.join(sorted(missing))}")
    return np.round(q, 6)


def fit_bci(data, decimals=6, fixed=None):
    """the increments {depth: {key: b}} fitted by least squares, for each depth of labels on its own, to the charges of the
    molecules data = [(types, bonds, charges)]: the least-norm solution (a ring of increments that adds nothing to any
    charge is left at zero), rounded.  fixed {depth: {key: b}}: increments that are kept as they are (their part of the
    charges is taken out first); the result holds them and the new ones"""
    out = {}
    for depth in DEPTHS:
        hold = (fixed or {}).get(depth, {})
        keys, rows, cols, vals, y = {}, [], [], [], []
        off = 0
        for types, bonds, q in data:
            q = np.array(q, dtype=float)
            for i, j, key, s in bci_terms(types, bonds, depth):
                if key in hold:
                    q[i] -= s * hold[key]
                    q[j] += s * hold[key]
                    continue
                c = keys.setdefault(key, len(keys))
                rows += [off + i, off + j]
                cols += [c, c]
                vals += [s, -s]
            y += list(q)
            off += len(types)
        A = np.zeros((off, len(keys)))
        np.add.at(A, (rows, cols), vals)
        b, *_ = np.linalg.lstsq(A, np.array(y), rcond=None) if keys else (np.zeros(0),)
        out[depth] = {**hold, **{k: round(float(b[c]), decimals) for k, c in keys.items()}}
    return out


# ------------------------------------------------------------------ tleap, ParmEd, OpenMM
def write_mol2(path, el, bonds, xyz, types, charges, name="MOL"):
    """a mol2 file of one molecule (one residue) with the GAFF2 types and the charges, for tleap"""
    L = ["@<TRIPOS>MOLECULE", name, f"{len(el)} {len(bonds)} 1 0 0", "SMALL", "USER_CHARGES", "", "@<TRIPOS>ATOM"]
    for k, (e, p, t, q) in enumerate(zip(el, xyz, types, charges)):
        L.append(f"{k + 1:7d} {(e + np.base_repr(k + 1, 36))[:4]:6s} {p[0]:12.6f} {p[1]:12.6f} {p[2]:12.6f} {t:6s} 1 {name} "
                 f"{q:10.6f}")
    L.append("@<TRIPOS>BOND")              # in increasing order of the atoms (the order of improper atoms in tleap follows it)
    L += [f"{k + 1:7d} {i + 1:6d} {j + 1:6d} 1" for k, (i, j) in enumerate(sorted((min(b), max(b)) for b in bonds))]
    L += ["@<TRIPOS>SUBSTRUCTURE", f"     1 {name}         1 TEMP              0 ****  ****    0 ROOT"]
    open(path, "w").write("\n".join(L) + "\n")


def parmchk2(el, bonds, xyz, types, charges=None):
    """the frcmod of parmchk2 (-s gaff2, the defaults otherwise) of one molecule without its impropers, as text"""
    with tempfile.TemporaryDirectory() as d:
        write_mol2(os.path.join(d, "m.mol2"), el, bonds, xyz, types, np.zeros(len(el)) if charges is None else charges)
        r = _run(["parmchk2", "-i", "m.mol2", "-f", "mol2", "-o", "m.frcmod", "-s", FF], d)
        if not os.path.isfile(os.path.join(d, "m.frcmod")):
            raise RuntimeError(f"parmchk2 failed:\n{r.stdout[-1500:]}\n{r.stderr[-1500:]}")
        return no_impropers(open(os.path.join(d, "m.frcmod")).read())


def frcmod_rows(text):
    """the parameter lines of a frcmod file: {section: [line]} (MASS, BOND, ANGLE, DIHE, IMPROPER, NONBON)"""
    out, sec = collections.defaultdict(list), None
    for l in text.splitlines()[1:]:
        w = l.strip()
        if w in ("MASS", "BOND", "ANGLE", "DIHE", "IMPROPER", "NONBON"):
            sec = w
        elif w and sec:
            out[sec].append(l.rstrip())
    return dict(out)


def no_impropers(frcmod):
    """a frcmod file without its IMPROPER rows.  parmchk2 suggests an improper for many trivalent atoms, by analogy with
    a row of gaff2.dat; the analogy depends on the order of the atoms in the molecule (the four types c3 o c os of an ester
    got 1.1 kcal/mol in one polymer and 10.5 in another), so the impropers here are those of gaff2.dat alone, as tleap
    gives them without a frcmod"""
    out, skip = [], False
    for l in frcmod.splitlines():
        if l.strip() in ("MASS", "BOND", "ANGLE", "DIHE", "NONBON"):
            skip = False
        elif l.strip() == "IMPROPER":
            out.append(l)
            skip = True
            continue
        if not skip:
            out.append(l)
    return "\n".join(out) + "\n"


def prmtop(el, bonds, xyz, types, charges, keep=None):
    """the ParmEd structure of one molecule from tleap: leaprc.gaff2 (gaff2.dat), the frcmod of parmchk2 for this molecule
    without its impropers (no_impropers), and the mol2 with the types and charges.  Also returns the frcmod (text) and
    tleap's log"""
    import parmed as pmd
    with tempfile.TemporaryDirectory() as d:
        write_mol2(os.path.join(d, "m.mol2"), el, bonds, xyz, types, charges)
        r = _run(["parmchk2", "-i", "m.mol2", "-f", "mol2", "-o", "m.frcmod", "-s", FF], d)
        frc = no_impropers(open(os.path.join(d, "m.frcmod")).read())
        open(os.path.join(d, "m.frcmod"), "w").write(frc)
        open(os.path.join(d, "leap.in"), "w").write(f"source leaprc.{FF}\nloadamberparams m.frcmod\nm = loadmol2 m.mol2\n"
                                                    "saveamberparm m m.prmtop m.inpcrd\nquit\n")
        r = _run(["tleap", "-f", "leap.in"], d)
        log = open(os.path.join(d, "leap.log")).read() if os.path.isfile(os.path.join(d, "leap.log")) else r.stdout
        if not os.path.isfile(os.path.join(d, "m.prmtop")) or os.path.getsize(os.path.join(d, "m.prmtop")) == 0:
            raise RuntimeError(f"tleap failed:\n{r.stdout[-3000:]}")
        if keep:
            os.makedirs(keep, exist_ok=True)
            for f in os.listdir(d):
                shutil.copy(os.path.join(d, f), keep)
        s = pmd.load_file(os.path.join(d, "m.prmtop"), os.path.join(d, "m.inpcrd"))
    assert [a.type for a in s.atoms] == list(types)
    assert np.abs(np.array([a.charge for a in s.atoms]) - np.asarray(charges)).max() < 1e-6
    return s, frc, log


def structure(mols, xyz, types, charges, box=None):
    """the ParmEd structure of several molecules (each from prmtop), at the positions xyz (A) and with the box (A)"""
    parts, off = [], 0
    for el, bonds in mols:
        n = len(el)
        s, _, _ = prmtop(el, bonds, xyz[off:off + n], types[off:off + n], charges[off:off + n])
        parts.append(s)
        off += n
    s = parts[0]
    for p in parts[1:]:
        s = s + p
    s.coordinates = np.asarray(xyz)
    if box is not None:
        s.box = [box[0], box[1], box[2], 90, 90, 90]
    return s


def tleap_extra(s, frcmods=()):
    """the proper torsion terms of a ParmEd structure of tleap that are not in the specific row of their types in parm_dat()
    and the frcmod files, for the torsions that have one: tleap adds the term of the generic row (X-b-c-X) to some copies
    of a torsion whose specific row has another periodicity (f-c3-c3-f of PTFE, c3-c3-c3-ns of nylon 6), and not to
    others (README).  -> [Dihedral]"""
    import parmed
    ps = parmed.amber.AmberParameterSet(parm_dat(), *frcmods)
    out = []
    for d in s.dihedrals:
        if d.improper:
            continue
        k = tuple(a.type for a in (d.atom1, d.atom2, d.atom3, d.atom4))
        spec = ps.dihedral_types.get(k) or ps.dihedral_types.get(k[::-1])
        if spec is None:
            continue
        terms = {(round(t.phi_k, 6), t.per, round(t.phase, 3)) for t in spec}
        for t in (d.type if isinstance(d.type, list) else [d.type]):
            if (round(t.phi_k, 6), t.per, round(t.phase, 3)) not in terms and t.phi_k != 0:
                out.append(d)
                break
    return out


def system(s, box=None, cutoff=1.2, pme_tol=1e-6, dispersion=False):
    """the OpenMM System of a ParmEd structure of tleap: no cutoff in vacuum, PME and an LJ cutoff (nm) with a box (no
    switching; the dispersion correction as given; the bonded terms by the minimum image, for the bonds of a network
    through the boundary); flexible bonds.  The torsions with K = 0 add nothing; they are left out
    (OpenMM's force of a torsion is NaN when three of its atoms are on a line, as in a nitrile)"""
    import openmm as mm
    from openmm import app, unit
    if box is None:
        sysm = s.createSystem(nonbondedMethod=app.NoCutoff, constraints=None, removeCMMotion=False)
    else:
        sysm = s.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=cutoff * unit.nanometer, constraints=None,
                              ewaldErrorTolerance=pme_tol, removeCMMotion=False)
        for f in sysm.getForces():
            if isinstance(f, mm.NonbondedForce):
                f.setUseDispersionCorrection(dispersion)
                f.setUseSwitchingFunction(False)
                f.setExceptionsUsePeriodicBoundaryConditions(True)
            elif isinstance(f, (mm.HarmonicBondForce, mm.HarmonicAngleForce, mm.PeriodicTorsionForce)):
                f.setUsesPeriodicBoundaryConditions(True)          # a network has bonds through the boundary
    for k, f in enumerate(sysm.getForces()):
        if isinstance(f, mm.PeriodicTorsionForce):
            g = mm.PeriodicTorsionForce()
            g.setUsesPeriodicBoundaryConditions(f.usesPeriodicBoundaryConditions())
            for i in range(f.getNumTorsions()):
                p = f.getTorsionParameters(i)
                if p[6].value_in_unit(unit.kilojoule_per_mole) != 0.0:
                    g.addTorsion(*p)
            sysm.removeForce(k)
            sysm.addForce(g)
            break
    return sysm


# ------------------------------------------------------------------ minimisation and MD with GAFF2 (OpenMM)
def _context(sysm, integ, platform="CPU"):
    import openmm as mm
    return mm.Context(sysm, integ, mm.Platform.getPlatformByName(platform))


def clash(mol, xyz, limit=1.2):
    """the shortest distance (A) between two atoms more than 2 bonds apart, if below limit (else None)"""
    el, bonds = mol
    nb = neighbours(len(el), bonds)
    d = np.linalg.norm(np.asarray(xyz)[:, None] - np.asarray(xyz)[None], axis=-1)
    for i in range(len(el)):
        near = set(nb[i]) | {k for j in nb[i] for k in nb[j]} | {i}
        d[i, list(near)] = np.inf
    return float(d.min()) if d.min() < limit else None


def long_bonds(mol, xyz):
    """the bonds longer than 1.3 A (with an H) or 2.0 A (between heavy atoms): a broken structure, as when Open Babel
    builds a bond through a ring and the minimisation cannot pull it back"""
    el, bonds = mol
    x = np.asarray(xyz)
    return [(i, j, round(float(np.linalg.norm(x[i] - x[j])), 2)) for i, j in bonds
            if np.linalg.norm(x[i] - x[j]) > (1.3 if "H" in (el[i], el[j]) else 2.0)]


class Broken(AssertionError):
    """a structure with atoms on top of each other or a bond stretched (build it again)"""


def relax(mol, xyz, types, charges, tol=0.1):
    """the energy minimum (GAFF2, OpenMM, vacuum) next to xyz; stops if atoms are left on top of each other"""
    import openmm as mm
    from openmm import unit
    s, _, _ = prmtop(*mol, xyz, types, charges)
    ctx = _context(system(s), mm.VerletIntegrator(0.001))
    ctx.setPositions(np.asarray(xyz) * 0.1)
    mm.LocalEnergyMinimizer.minimize(ctx, tol, 0)
    x = ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.angstrom)
    c, lb = clash(mol, x), long_bonds(mol, x)
    if c is not None or lb:
        raise Broken(f"after the minimisation: atoms {c} A apart, bonds stretched {lb[:3]}")
    return x


def md(mol, xyz, types, charges, temp, every_ps, n=1, seed=0, radius=None):
    """n frames, every every_ps, of Langevin MD in vacuum (GAFF2, 1 fs, friction 1/ps) from xyz minimised (10 kJ/mol/nm):
    the conformations a chain takes at temp (it folds up in vacuum, as in a melt); with radius (A), the atoms are kept within
    that distance of the centre (a flat-bottom restraint), so that the chain becomes compact"""
    import openmm as mm
    from openmm import unit
    s, _, _ = prmtop(*mol, xyz, types, charges)
    sysm = system(s)
    if radius:
        c = np.asarray(xyz).mean(0) * 0.1
        f = mm.CustomExternalForce("k*step(d-R)*(d-R)^2; d=sqrt((x-cx)^2+(y-cy)^2+(z-cz)^2)")
        for k, v in (("k", 500.0), ("R", radius * 0.1), ("cx", c[0]), ("cy", c[1]), ("cz", c[2])):
            f.addGlobalParameter(k, v)
        for i in range(len(xyz)):
            f.addParticle(i, [])
        sysm.addForce(f)
    integ = mm.LangevinMiddleIntegrator(temp * unit.kelvin, 1.0 / unit.picosecond, 1.0 * unit.femtoseconds)
    integ.setRandomNumberSeed(seed + 1)
    ctx = _context(sysm, integ)
    ctx.setPositions(np.asarray(xyz) * 0.1)
    mm.LocalEnergyMinimizer.minimize(ctx, 10.0, 500)
    ctx.setVelocitiesToTemperature(temp * unit.kelvin, seed + 1)
    out = []
    for _ in range(n):
        integ.step(int(every_ps * 1000))
        x = ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.angstrom)
        if long_bonds(mol, x):
            raise Broken(f"bonds stretched in the MD: {long_bonds(mol, x)[:3]}")
        out.append(x - x.mean(0))
    return out


def minimise(mols, xyz, types, charges, box, tol=10.0):
    """the energy minimum of a periodic cell (GAFF2, PME; the box fixed) next to xyz; the chains stay whole"""
    import openmm as mm
    from openmm import unit
    s = structure(mols, xyz, types, charges, box)
    ctx = _context(system(s, box), mm.VerletIntegrator(0.001))
    ctx.setPeriodicBoxVectors(*(mm.Vec3(*(np.eye(3)[i] * box[i] * 0.1)) for i in range(3)))
    ctx.setPositions(np.asarray(xyz) * 0.1)
    mm.LocalEnergyMinimizer.minimize(ctx, tol, 0)
    return ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.angstrom)


def built(smi, tries=5):
    """typed(smi) relaxed: (elements, bonds), positions, SMILES of the 3D structure, types, charges; a broken structure
    (Broken) is built again by Open Babel"""
    for k in range(tries):
        mol, xyz, smi3, types, q = typed(smi)
        try:
            return mol, relax(mol, xyz, types, q), smi3, types, q
        except Broken as e:
            print(f"  built again ({e})", flush=True)
    raise Broken(f"{smi}: no good structure in {tries} tries")


def typed(smi):
    """a chain from its SMILES: (elements, bonds), positions (Open Babel), SMILES of the 3D structure, GAFF2 types
    (antechamber) and charges (bond charge increments)"""
    from polymers import embed
    mol, xyz, smi3, mb = embed(smi)
    types, _ = antechamber(mb, xyz)
    return mol, xyz, smi3, types, bci_charges(types, mol[1])
