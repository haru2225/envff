"""Proteins for the amber14sb library: PDB -> pdbfixer -> hydrogens at pH 7 (OpenMM) -> tleap (leaprc.protein.ff14SB,
leaprc.water.tip3p) -> the AMBER type and charge of every atom and the bonds, from tleap's prmtop (read by ParmEd).

tleap is the right answer here: the references of the library and the test structures carry the types and charges of
its prmtop, and the forces are compared with OpenMM on the same prmtop.  OpenMM's own template matching (amber14-all.xml)
is a second check (omm_check)."""
import io
import os
import subprocess
import sys
import urllib.request

import numpy as np
import parmed
from openmm import app, unit
from pdbfixer import PDBFixer

from envff.molecular import write_reference

HERE = os.path.dirname(os.path.abspath(__file__))
PDB = os.path.join(HERE, "pdb")
OMM = app.ForceField("amber14-all.xml", "amber14/tip3p.xml")
LEAPRC = ("leaprc.protein.ff14SB", "leaprc.water.tip3p")
TERMINAL = {"ALA", "ARG", "ASN", "ASP", "CYS", "CYX", "GLN", "GLU", "GLY", "HID", "HIE", "HIP", "ILE", "LEU", "LYS", "MET",
            "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"}
ION_NAME = {"NA": "Na+", "CL": "Cl-", "K": "K+"}


def amberhome():
    """$AMBERHOME, or the AmberTools of this Python (conda-forge)"""
    for d in (os.environ.get("AMBERHOME"), sys.prefix):
        if d and os.path.isdir(os.path.join(d, "dat", "leap")):
            return d
    raise RuntimeError("AmberTools not found: set AMBERHOME")


def pdb_file(pdbid):
    """pdb/<ID>/<ID>.pdb, downloaded from the RCSB PDB the first time (each download in its own folder)"""
    path = os.path.join(PDB, pdbid, pdbid + ".pdb")
    if not os.path.isfile(path):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        urllib.request.urlretrieve(f"https://files.rcsb.org/download/{pdbid}.pdb", path)
    return path


def atom_lines(pdbid, chain="A"):
    """the ATOM records of the first model of a chain, altloc ' ' or 'A', without hydrogens (OpenMM adds them with its
    own names), heterogens and water"""
    out = []
    for line in open(pdb_file(pdbid)):
        if line.startswith("ENDMDL"):
            break
        if line.startswith("ATOM") and line[21] == chain and line[16] in " A" and line[76:78].strip() not in ("H", "D"):
            out.append(line[:16] + " " + line[17:])
    return out


def residue_numbers(lines):
    seen = []
    for line in lines:
        r = int(line[22:26])
        if not seen or seen[-1][0] != r:
            seen.append((r, line[17:20]))
    return seen


def fragment(lines, first, last, ace=False, nme=False):
    """the residues first..last; ace: residue first-1 kept as an ACE cap (its CA -> CH3, C, O); nme: residue last+1 kept
    as an NME cap (its N, CA -> C)"""
    out = []
    for line in lines:
        r, name = int(line[22:26]), line[12:16].strip()
        if first <= r <= last:
            out.append(line)
        elif ace and r == first - 1 and name in ("CA", "C", "O"):
            out.append(line[:12] + (" CH3" if name == "CA" else line[12:16]) + line[16:17] + "ACE" + line[20:])
        elif nme and r == last + 1 and name in ("N", "CA"):
            out.append(line[:12] + (" C  " if name == "CA" else line[12:16]) + line[16:17] + "NME" + line[20:])
    return "".join(out) + "END\n"


def prepare(pdb_text, variant=None, pH=7.0):
    """pdbfixer (missing heavy atoms; no missing loops) and the hydrogens of OpenMM at pH 7.  variant: {residue name:
    variant}, e.g. {"HIS": "HID"}, for every residue of that name (a disulfide stays CYX)"""
    fx = PDBFixer(pdbfile=io.StringIO(pdb_text))
    fx.findMissingResidues()
    fx.missingResidues = {}
    fx.findNonstandardResidues()
    fx.replaceNonstandardResidues()
    fx.findMissingAtoms()
    fx.addMissingAtoms()
    mod = app.Modeller(fx.topology, fx.positions)
    var = None
    if variant:
        var = [variant.get(r.name) for r in mod.topology.residues()]
        ss = {a.residue for b in mod.topology.bonds() for a in b if b[0].name == "SG" and b[1].name == "SG"}
        var = [None if (r in ss and v in ("CYM", "CYS")) else v for r, v in zip(mod.topology.residues(), var)]
    mod.addHydrogens(OMM, pH=pH, variants=var)
    return mod.topology, mod.positions


def leap_names(top):
    """the residue names tleap needs: the OpenMM template (HID, CYX, ASH, ...) without its terminal N / C (tleap makes the
    first and last residue of a chain terminal), WAT for water, Na+ / Cl- for the ions; and the name of every atom in its
    template (the AMBER names: OpenMM calls some hydrogens otherwise, e.g. H of an N terminus, H1 in AMBER, and HZ1 of LYN;
    the ACE and NME caps keep the names of the topology)"""
    out, names = [], {}
    bonded = OMM._buildBondedToAtomList(top)
    for res in top.residues():
        t, match = OMM._getResidueTemplateMatches(res, bonded)
        if match is None:
            raise ValueError(f"no template for residue {res.name} {res.index + 1}")
        for a, k in zip(res.atoms(), match):
            # the caps keep their names: OpenMM's ACE / NME templates have the older names (HH31, ...), which tleap maps
            names[a.index] = a.name if t.name in ("ACE", "NME") else t.atoms[k].name
        n = t.name
        if len(n) == 4 and n[0] in "NC" and n[1:] in TERMINAL:
            n = n[1:]
        out.append({"HOH": "WAT"}.get(n, ION_NAME.get(n, n)))
    return out, names


def tleap(top, pos, work, name, box=None):
    """the prmtop and inpcrd of tleap for an OpenMM topology (the residue names of leap_names, numbered 1..N; disulfides
    from the SG-SG bonds of the topology; box: the orthogonal box in A, else none) -> ParmEd structure.  Stops when tleap
    adds, renames or misses an atom"""
    os.makedirs(work, exist_ok=True)
    names, aname = leap_names(top)
    xyz = np.array(pos.value_in_unit(unit.angstrom))
    L, k = [], 0
    rl = list(top.residues())
    next_chain = {i: rl[i + 1].chain.index != rl[i].chain.index for i in range(len(rl) - 1)}
    for r, (res, rn) in enumerate(zip(top.residues(), names), 1):
        for a in res.atoms():
            an = rn if rn in ION_NAME.values() else aname[a.index]
            an = an if len(an) == 4 else " " + an
            x, y, z = xyz[a.index]
            k += 1
            L.append(f"ATOM  {k % 100000:5d} {an:<4s} {rn:>3s} A{r % 10000:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00")
        last = res.index == top.getNumResidues() - 1 or next_chain.get(res.index)
        if rn in ("WAT", "Na+", "Cl-") or last:
            L.append("TER")                    # the end of a chain: tleap makes its last residue the C terminus
    L.append("END")
    pdb = os.path.join(work, name + ".pdb")
    open(pdb, "w").write("\n".join(L) + "\n")
    rid = {res: i for i, res in enumerate(top.residues(), 1)}
    ss = [(rid[b[0].residue], rid[b[1].residue]) for b in top.bonds() if b[0].name == "SG" and b[1].name == "SG"]
    cmd = [f"source {x}" for x in LEAPRC] + [f"m = loadPdb {name}.pdb"] + [f"bond m.{i}.SG m.{j}.SG" for i, j in ss]
    if box is not None:
        cmd.append("set m box {" + " ".join(f"{b:.6f}" for b in box) + "}")
    cmd += [f"saveAmberParm m {name}.prmtop {name}.inpcrd", "quit"]
    open(os.path.join(work, name + ".leap"), "w").write("\n".join(cmd) + "\n")
    home = amberhome()
    out = subprocess.run([os.path.join(home, "bin", "tleap"), "-f", name + ".leap"], cwd=work, capture_output=True,
                         text=True, env=dict(os.environ, AMBERHOME=home)).stdout
    open(os.path.join(work, name + ".leaplog"), "w").write(out)
    bad = [x for x in out.splitlines() if any(w in x for w in ("Created a new atom", "Added missing", "FATAL", "Could not find",
                                                                "does not have a type", "Failed"))]
    if bad or not os.path.isfile(os.path.join(work, name + ".prmtop")):
        raise RuntimeError(f"tleap {name}: " + " | ".join(bad[:5]))
    s = parmed.load_file(os.path.join(work, name + ".prmtop"), os.path.join(work, name + ".inpcrd"))
    if len(s.atoms) != top.getNumAtoms():
        raise RuntimeError(f"tleap {name}: {len(s.atoms)} atoms, the topology has {top.getNumAtoms()}")
    return s


def labels(s):
    """the elements, positions (A), AMBER types, charges (6 decimals: the prmtop stores charge x 18.2223) and bonds of a
    ParmEd structure"""
    return dict(symbols=[parmed.periodic_table.Element[a.element] for a in s.atoms], positions=np.array(s.coordinates),
                types=[a.type for a in s.atoms], charges=np.round([a.charge for a in s.atoms], 6),
                bonds=[(b.atom1.idx, b.atom2.idx) for b in s.bonds if b.atom1.element != 1 or b.atom2.element != 1],
                atomname=[a.name for a in s.atoms],
                resname=[a.residue.name for a in s.atoms], resid=[a.residue.idx + 1 for a in s.atoms])


def write(path, s, comment="", box=None):
    """the structure as a reference / test file of envff (extxyz with fftype, ffcharge, bonds, and the residue and atom
    name for the reader)"""
    from ase import Atoms
    d = labels(s)
    at = Atoms(d["symbols"], positions=d["positions"])
    if box is not None:
        at.cell = np.diag(box)
        at.pbc = True
    at.info["comment"] = comment
    write_reference(path, at, d["types"], d["charges"], bonds=d["bonds"],
                    extra=dict(template=np.array([f"{r}{i}" for r, i in zip(d["resname"], d["resid"])]),
                               atomname=np.array(d["atomname"])))
    return d


def omm_check(top, pos, s):
    """OpenMM's template matching (amber14-all.xml, amber14/tip3p.xml) against tleap: the atoms whose class or charge
    differ, matched by residue and atom name"""
    data = OMM._SystemData(top)
    OMM._matchAllResiduesToTemplates(data, top, {}, False)
    from scipy.spatial import cKDTree
    # matched by position: tleap puts the ions before the water, so the order of the residues may differ
    xyz = np.array(pos.value_in_unit(unit.angstrom))
    lx = np.array(s.coordinates)
    xyz = xyz + (lx.mean(0) - xyz.mean(0))     # tleap moves a system with a box into the box
    dist, idx = cKDTree(lx).query(xyz)
    aname = leap_names(top)[1]
    diff = []
    for a in top.atoms():
        at = OMM._atomTypes[data.atomType[a]]
        cls = {"tip3p-O": "OW", "tip3p-H": "HW"}.get(at.atomClass, at.atomClass.split("-", 1)[-1])
        q = float(data.atomParameters[a]["charge"])
        name = ION_NAME[a.residue.name] if a.residue.name in ION_NAME else aname[a.index]
        b = s.atoms[int(idx[a.index])] if dist[a.index] < 0.01 else None
        b = b if b is not None and b.name == name else None
        if b is None or b.type != cls or abs(b.charge - q) > 1e-6:
            diff.append(f"{a.residue.name}{a.residue.index + 1}:{a.name} openmm {cls} {q:+.4f} tleap "
                        f"{None if b is None else (b.type, round(b.charge, 4))}")
    return diff


def exact_positions(pos, s):
    """the coordinates of s, which tleap read from a PDB file (to 1e-3 A), replaced by OpenMM's (full precision), in the
    order of tleap and moved as tleap moved them: the rigid water keeps the geometry of TIP3P"""
    from scipy.spatial import cKDTree
    xyz = np.array(pos.value_in_unit(unit.angstrom))
    lx = np.array(s.coordinates)
    xyz = xyz + (lx.mean(0) - xyz.mean(0))
    dist, idx = cKDTree(lx).query(xyz)
    if dist.max() > 0.01 or len(set(idx.tolist())) != len(idx):
        raise RuntimeError(f"the atoms of OpenMM and tleap do not match by position (largest distance {dist.max():.4f} A)")
    new = np.empty_like(lx)
    new[idx] = xyz
    s.coordinates = new
