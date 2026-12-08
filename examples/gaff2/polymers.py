"""Polymer chains for the library gaff2 and its tests: SMILES of the chains, 3D structures (Open Babel), files and
amorphous cells (packmol).  The GAFF2 types, charges and force field of a structure (the right answer) come from amber.py.
Needs rdkit, openbabel and packmol (conda-forge); amber.py needs AmberTools, ParmEd and OpenMM.

A chain is H-[repeat unit]_n-H written as SMILES (a random tacticity for the vinyl polymers), or has the ends given in
chain_smiles.  A molecule is kept as (elements, bonds) in the atom order of its structure, and a structure file (extxyz) has
a .json next to it with its molecules and the SMILES of each, so that the GAFF2 answer can be made again exactly.
The SMILES code of the first 11 polymers is that of ../oplsaa/polymers.py."""
import json
import os
import subprocess
import sys
import tempfile

import numpy as np

POLYMERS = {
    "PE":   "polyethylene",
    "PP":   "atactic polypropylene",
    "PIB":  "polyisobutylene",
    "PB":   "cis-1,4-polybutadiene",
    "PI":   "cis-1,4-polyisoprene",
    "PEO":  "poly(ethylene oxide), CH3O- ends",
    "PMMA": "atactic poly(methyl methacrylate)",
    "PMA":  "atactic poly(methyl acrylate)",
    "PVA":  "atactic poly(vinyl alcohol)",
    "PAN":  "atactic polyacrylonitrile",
    "PTFE": "polytetrafluoroethylene",
    "PS":   "atactic polystyrene",
    "PVC":  "atactic poly(vinyl chloride)",
    "PVAc": "atactic poly(vinyl acetate)",
    "PVDF": "poly(vinylidene fluoride), CH3 ends",
    "POM":  "polyoxymethylene, CH3O- ends",
    "PLA":  "poly(L-lactic acid), acetyl and methyl ester ends",
    "PCL":  "poly(epsilon-caprolactone), acetyl and methyl ester ends",
    "PET":  "poly(ethylene terephthalate), CH3O- and methyl ester ends",
    "PA6":  "nylon 6, acetyl and N-methyl amide ends",
    "PC":   "bisphenol A polycarbonate, CH3O- and methyl carbonate ends",
    # added in 2.2.0
    "PAM":  "atactic polyacrylamide",
    "PAA":  "atactic poly(acrylic acid), the acid form",
    "PVP":  "atactic poly(N-vinylpyrrolidone)",
    "PEEK": "poly(ether ether ketone), CH3O- ends",
    "PIM":  "Kapton polyimide (PMDA-ODA), N-methyl and phenyl ends",
    "PU":   "polyurethane of MDI and 1,4-butanediol, CH3O- ends",
    "CEL":  "cellulose (beta-1,4-D-glucan), a methyl glycoside end",
    "CHI":  "chitosan (beta-1,4-D-glucosamine, the amine neutral), a methyl glycoside end",
}
V210 = list(POLYMERS)[:21]                                                      # the polymers of envff 2.1.0
VINYL = {"PP": "C", "PMA": "C(=O)OC", "PVA": "O", "PAN": "C#N",                 # -CH2-CH(R)-
         "PS": "c1ccccc1", "PVC": "Cl", "PVAc": "OC(C)=O", "PAM": "C(N)=O", "PAA": "C(=O)O", "PVP": "N1CCCC1=O"}
METHACRYLATE = {"PMMA": "C(=O)OC"}                                              # -CH2-C(CH3)(R)-
# polymers written as a whole: head + unit * n + tail
WHOLE = {"PEO": ("CO", "CCO", "C"), "POM": ("CO", "CO", "C"), "PTFE": ("F", "C(F)(F)C(F)(F)", "F"),
         "PLA": ("CC(=O)", "O[C@@H](C)C(=O)", "OC"), "PCL": ("CC(=O)", "OCCCCCC(=O)", "OC"),
         "PET": ("C", "OCCOC(=O)c1ccc(cc1)C(=O)", "OC"), "PA6": ("CC(=O)", "NCCCCCC(=O)", "NC"),
         "PC": ("C", "Oc1ccc(cc1)C(C)(C)c1ccc(cc1)OC(=O)", "OC"),
         "PEEK": ("C", "Oc1ccc(cc1)Oc1ccc(cc1)C(=O)c1ccc(cc1)", "OC"),
         # PMDA-ODA: the pyromellitic diimide (its second N carries the oxydianiline), then the oxydianiline
         "PIM": ("C", "N1C(=O)c2cc3C(=O)N(C(=O)c3cc2C1=O)c1ccc(cc1)Oc1ccc(cc1)", ""),
         "PU": ("CO", "C(=O)Nc1ccc(cc1)Cc1ccc(cc1)NC(=O)OCCCCO", "C")}
# polysaccharides: beta-1,4 links of pyranose rings (sugar_smiles): the unit of methyl beta-D-glucopyranoside
# CO[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O, and its C2 substituent (O: glucose, N: glucosamine)
SUGARS = {"CEL": "O", "CHI": "N"}


def _stereo(rng):
    return "@" if rng.random() < 0.5 else "@@"


def unit(p, rng, last=False):
    """SMILES of one repeat unit of polymer p (the last unit of the chain without a stereo mark)"""
    if p == "PE":
        return "CC"
    if p in VINYL:
        r = VINYL[p]
        return f"CC({r})" if last else f"C[C{_stereo(rng)}H]({r})"
    if p in METHACRYLATE:
        r = METHACRYLATE[p]
        return f"CC(C)({r})" if last else f"C[C{_stereo(rng)}](C)({r})"
    if p == "PIB":
        return "CC(C)(C)"
    if p == "PB":
        return "C/C=C\\C"
    if p == "PI":
        return "C/C(C)=C\\C"
    if p == "PVDF":
        return "CC(F)(F)"
    raise KeyError(p)


def chain_smiles(p, n, seed=0, units=None):
    """SMILES of a chain of n repeat units of polymer p: H-[unit]_n-H, or head + unit * n + tail for the polymers of WHOLE;
    units: the polymer of each unit (a random copolymer of the polymers written as H-[unit]_n-H).  PVDF has CH3 ends
    (CH3-CF2-[CH2-CF2]-CH3)."""
    rng = np.random.default_rng(seed)
    if p in SUGARS:
        return sugar_smiles(SUGARS[p], n)
    if p in WHOLE:
        head, u, tail = WHOLE[p]
        return head + u * n + tail
    units = units or [p] * n
    s = "".join(unit(u, rng, last=(i == len(units) - 1)) for i, u in enumerate(units))
    return s + "C" if units[-1] == "PVDF" else s


def sugar_smiles(x, n):
    """SMILES of a beta-1,4 chain of n pyranose units with the C2 substituent x (O or N), from the non-reducing end (O4-H)
    to the reducing end (a methyl glycoside): C1 of each unit bonded to O4 of the next (RDKit molzip keeps the stereo)"""
    from rdkit import Chem
    parts = []
    for k in range(n):
        c1 = "CO" if k == n - 1 else f"[*:{k + 1}]"                       # the reducing end: the methyl glycoside
        o4 = "O" if k == 0 else f"O[*:{k}]"                                 # the non-reducing end: O4-H
        parts.append(f"{c1}[C@@H]1O[C@H](CO)[C@@H]({o4})[C@H](O)[C@H]1{x}")
    m = Chem.molzip(Chem.MolFromSmiles(".".join(parts)))
    return Chem.MolToSmiles(m)


# ------------------------------------------------------------------ molecules
def obabel():
    """the obabel executable of this Python environment and the environment variables of its plugins"""
    d = os.path.dirname(sys.executable)
    exe = os.path.join(d, "obabel") if os.path.isfile(os.path.join(d, "obabel")) else "obabel"
    env = dict(os.environ)
    root = os.path.dirname(d)
    for var, sub in (("BABEL_LIBDIR", "lib"), ("BABEL_DATADIR", "share")):
        base = os.path.join(root, sub, "openbabel")
        if os.path.isdir(base):
            env[var] = os.path.join(base, sorted(os.listdir(base))[-1])
    return exe, env


def embed(smi):
    """(elements, bonds), positions (A), the SMILES of the 3D structure (its stereo) and its MDL mol block (with the bond
    orders, for antechamber) of a chain: Open Babel --gen3d (rule-based, an extended chain).  The connectivity is checked
    against the SMILES."""
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    exe, env = obabel()
    r = subprocess.run([exe, f"-:{smi}", "-osdf", "--gen3d"], capture_output=True, text=True, env=env)
    m = Chem.MolFromMolBlock(r.stdout, removeHs=False)
    assert m is not None and m.GetNumConformers(), r.stderr[-500:]
    flat = lambda x: Chem.MolToSmiles(x, isomericSmiles=False)                    # noqa: E731
    assert flat(Chem.RemoveHs(m)) == flat(Chem.MolFromSmiles(smi)), f"connectivity changed: {smi}"
    Chem.AssignStereochemistryFrom3D(m)
    mol = ([a.GetSymbol() for a in m.GetAtoms()], [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds()])
    return mol, m.GetConformer().GetPositions(), Chem.MolToSmiles(Chem.RemoveHs(m)), Chem.MolToMolBlock(m)


# ------------------------------------------------------------------ files
def write_extxyz(path, sym, xyz, types, charges, box=None, comment="", bonds=None):
    """extxyz with the per-atom columns fftype and ffcharge (what envff reads in a reference, and the right answer of a
    test) and, with bonds (0-based pairs), the column bonds (the 1-based ids of the bonded atoms) that a reference needs"""
    lat = (f'Lattice="{box[0]:.6f} 0 0 0 {box[1]:.6f} 0 0 0 {box[2]:.6f}" pbc="T T T"' if box is not None
           else 'pbc="F F F"')
    col = [""] * len(sym)
    if bonds is not None:
        nbr = [[] for _ in sym]
        for i, j in bonds:
            nbr[i].append(j + 1)
            nbr[j].append(i + 1)
        col = ["  " + (",".join(str(x) for x in sorted(b)) or "-") for b in nbr]
    L = [str(len(sym)), f'{lat} Properties=species:S:1:pos:R:3:fftype:S:1:ffcharge:R:1{":bonds:S:1" if bonds is not None else ""} '
                        f'comment="{comment}"']
    L += [f"{e:2s} {x:14.8f} {y:14.8f} {z:14.8f} {t:6s} {q:10.6f}{c}" for e, (x, y, z), t, q, c in zip(sym, xyz, types, charges, col)]
    open(path, "w").write("\n".join(L) + "\n")


def save(path, mols, xyz, types, charges, box=None, comment="", smiles=None):
    """write path (.extxyz: the types and charges, and the bonds) and its molecules (.json)"""
    sym = [e for el, _ in mols for e in el]
    pairs, off = [], 0
    for el, bonds in mols:
        pairs += [(off + i, off + j) for i, j in bonds]
        off += len(el)
    write_extxyz(path, sym, xyz, types, charges, box, comment, bonds=pairs)
    json.dump(dict(molecules=[dict(elements=" ".join(el), bonds=[int(x) for b in bonds for x in b]) for el, bonds in mols],
                   smiles=smiles, box=None if box is None else [float(x) for x in box], comment=comment),
              open(path[:-7] + ".json", "w"))


def load(path):
    """molecules, positions (A), box (A or None), types, charges and the SMILES of the molecules of a structure written by
    save"""
    d = json.load(open(path[:-7] + ".json"))
    mols = [(m["elements"].split(), list(zip(m["bonds"][::2], m["bonds"][1::2]))) for m in d["molecules"]]
    L = open(path).read().splitlines()
    t = [l.split() for l in L[2:2 + int(L[0])]]
    return (mols, np.array([[float(v) for v in x[1:4]] for x in t]), None if d["box"] is None else np.array(d["box"]),
            [x[4] for x in t], np.array([float(x[5]) for x in t]), d.get("smiles"))


MASS = dict(H=1.008, C=12.011, N=14.007, O=15.999, F=18.998, Cl=35.45)


def mass(mols):
    return sum(MASS[e] for el, _ in mols for e in el)


def pack(mols, confs, box, seed=0, tol=2.0):
    """packmol: the molecules (each in its conformation) in a periodic box (A) -> positions (A)"""
    with tempfile.TemporaryDirectory() as d:
        inp = [f"tolerance {tol}", "filetype xyz", "output out.xyz", f"seed {seed + 1}",
               f"pbc 0. 0. 0. {box[0]:.4f} {box[1]:.4f} {box[2]:.4f}"]
        for i, ((el, _), x) in enumerate(zip(mols, confs)):
            open(os.path.join(d, f"m{i}.xyz"), "w").write(
                f"{len(el)}\n\n" + "".join(f"{e} {p[0]:.5f} {p[1]:.5f} {p[2]:.5f}\n" for e, p in zip(el, x)))
            inp += [f"structure m{i}.xyz", "  number 1", "end structure"]
        open(os.path.join(d, "in.inp"), "w").write("\n".join(inp) + "\n")
        with open(os.path.join(d, "in.inp")) as f:
            r = subprocess.run(["packmol"], stdin=f, cwd=d, capture_output=True, text=True)
        if not os.path.isfile(os.path.join(d, "out.xyz")):
            raise RuntimeError("packmol failed:\n" + r.stdout[-2000:])
        return np.array([[float(v) for v in l.split()[1:4]] for l in open(os.path.join(d, "out.xyz")).read().splitlines()[2:]])
