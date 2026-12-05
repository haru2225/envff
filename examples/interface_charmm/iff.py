"""Read the files of the INTERFACE force field (IFF) v1.5 of the Heinz group: the models of its database (.car/.mdf of
Materials Studio) and its CHARMM parameter file (charmm27_interface_v1_5.prm).

The IFF files carry no license, so envff does not ship them or anything made from them.  build_library.py downloads them
from the authors' site into download/ and writes the library into library/ (both left out of git).  The files are read
as text only."""
import hashlib
import os
import re
import urllib.request
import zipfile

import numpy as np
from ase import Atoms
from ase.geometry import cellpar_to_cell

HERE = os.path.dirname(os.path.abspath(__file__))
DOWNLOAD = os.path.join(HERE, "download")
LIBDIR = os.path.join(HERE, "library")
URL = "https://bionanostructures.com/wp-content/uploads/2016/02/interface_ff_1_5.zip"
SHA256 = "42b26c36ee91254eb83b2e87f8ac4dd8258dd59b4d7aa966c5fd8123410a2086"
ROOT = "INTERFACE_FF_1_5/"
PRM = ROOT + "FORCE_FIELDS/charmm27_interface_v1_5.prm"
SILICA = ROOT + "MODEL_DATABASE/SILICA/"


# ------------------------------------------------------------------------------------------------- the download
def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def get_zip(path=None):
    """the zip of IFF v1.5: `path` if given, else download/interface_ff_1_5.zip (downloaded once).  Its sha256 must be
    the one of the file this example was made with."""
    if path is None:
        path = os.path.join(DOWNLOAD, "interface_ff_1_5.zip")
        if not os.path.isfile(path):
            os.makedirs(DOWNLOAD, exist_ok=True)
            req = urllib.request.Request(URL, headers={"User-Agent": "envff-example"})
            with urllib.request.urlopen(req, timeout=300) as r, open(path + ".part", "wb") as f:
                f.write(r.read())
            os.replace(path + ".part", path)
    got = sha256(path)
    if got != SHA256:
        raise ValueError(f"{path}: sha256 {got}, expected {SHA256} (the IFF v1.5 zip of {URL})")
    return path


def silica_members(zip_path):
    """the .car, .mdf and .psf files of the silica models in the zip"""
    with zipfile.ZipFile(zip_path) as z:
        return sorted(n for n in z.namelist() if n.startswith(SILICA) and n.endswith((".car", ".mdf", ".psf")))


def silica_models():
    """the names of the silica models in download/ (each with its .car, .mdf and .psf)"""
    have = set(os.listdir(DOWNLOAD)) if os.path.isdir(DOWNLOAD) else set()
    return sorted(f[:-4] for f in have if f.endswith(".car") and f[:-4] + ".mdf" in have)


def extract(zip_path, members):
    """the members of the zip (names under INTERFACE_FF_1_5/) written into download/ under their base names; -> paths.
    Only these names are read, nothing in the zip is run."""
    out = []
    os.makedirs(DOWNLOAD, exist_ok=True)
    with zipfile.ZipFile(zip_path) as z:
        names = set(z.namelist())
        for m in members:
            if m not in names:
                raise KeyError(f"{m} is not in {zip_path}")
            dest = os.path.join(DOWNLOAD, os.path.basename(m))
            if not os.path.isfile(dest):
                with z.open(m) as src, open(dest, "wb") as f:
                    f.write(src.read())
            out.append(dest)
    return out


# ------------------------------------------------------------------------------------------------- models (.car/.mdf)
def _image(spec):
    """'%0-10#1' -> (0, -1, 0): the periodic image of a connection in an .mdf file"""
    m = re.fullmatch(r"%(-?\d)(-?\d)(-?\d)#\d+", spec)
    if not m:
        raise ValueError(f"periodic image {spec!r} not understood")
    return tuple(int(x) for x in m.groups())


def read_car(path):
    """.car -> (cell parameters or None, molecules: [[(name, resname_resnum, xyz, type, element, charge)]])"""
    cellpar, mols, cur = None, [], []
    for line in open(path, errors="replace"):
        f = line.split()
        if not f or line.startswith("!") or line.startswith("PBC="):
            continue
        if f[0] == "PBC":
            cellpar = [float(x) for x in f[1:7]]
            continue
        if f[0] == "end":
            if cur:
                mols.append(cur)
            cur = []
            continue
        if len(f) >= 9:
            try:
                xyz = [float(x) for x in f[1:4]]
                q = float(f[8])
            except ValueError:
                continue                              # the title line
            cur.append((f[0], f"{f[4]}_{f[5]}", xyz, f[6], f[7], q))
    if cur:
        mols.append(cur)
    return cellpar, mols


def read_mdf(path):
    """.mdf -> molecules: [{'RES_N:NAME': (element, type, charge, [('RES_N:NAME', image)])}]"""
    mols, cur, topo = [], None, False
    for line in open(path, errors="replace"):
        s = line.strip()
        if s.startswith("#"):                         # a section: #topology holds the atoms, the others (#symmetry,
            topo = s.split()[0] == "#topology"       # groups, #end) are not read
            cur = None
            continue
        if s.startswith("@molecule") and topo:
            cur = {}
            mols.append(cur)
            continue
        if not s or s.startswith(("!", "@")) or cur is None:
            continue
        f = s.split()
        if ":" not in f[0] or len(f) < 12:
            continue
        res, name = f[0].split(":", 1)
        con = []
        for c in f[12:]:
            c = c.split("/")[0]                       # a bond order
            img = (0, 0, 0)
            if "%" in c:
                c, spec = c.split("%", 1)
                img = _image("%" + spec)
            key = c if ":" in c else f"{res}:{c}"
            con.append((key, img))
        cur[f"{res}:{name}"] = (f[1], f[2], float(f[6]), con)
    return mols


def read_model(car, mdf=None):
    """a model of the IFF database -> ase.Atoms with the arrays fftype (the IFF type in capitals, as in the CHARMM file),
    ffcharge and the bonds of the .mdf (info: bonds as (i, j, image) triples, 0-based)"""
    mdf = mdf or car[:-4] + ".mdf"
    cellpar, cmols = read_car(car)
    mmols = read_mdf(mdf)
    if len(cmols) != len(mmols):
        raise ValueError(f"{car}: {len(cmols)} molecules in the .car, {len(mmols)} in the .mdf")
    el, pos, typ, q, index = [], [], [], [], {}
    for k, mol in enumerate(cmols):
        for name, res, xyz, t, e, c in mol:
            index[(k, f"{res}:{name}")] = len(el)
            el.append(e)
            pos.append(xyz)
            typ.append(t.upper())
            q.append(c)
    bonds = set()
    for k, mol in enumerate(mmols):
        for key, (e, t, c, con) in mol.items():
            i = index[(k, key)]
            if el[i] != e or typ[i] != t.upper() or abs(q[i] - c) > 1e-4:
                raise ValueError(f"{car}: atom {key} differs between the .car and the .mdf")
            for other, img in con:
                j = index[(k, other)]
                a, b, im = (i, j, img) if i < j else (j, i, tuple(-x for x in img))
                bonds.add((a, b, im))
    at = Atoms(el, positions=pos, cell=cellpar_to_cell(cellpar) if cellpar else None, pbc=cellpar is not None)
    at.set_array("fftype", np.array(typ))
    at.set_array("ffcharge", np.array(q))
    at.info["bond_list"] = sorted(bonds)
    return at


def bond_vectors(at):
    """the length of every bond of read_model, through its periodic image"""
    b = np.array([(i, j) for i, j, _ in at.info["bond_list"]], int)
    img = np.array([im for _, _, im in at.info["bond_list"]], float)
    d = at.positions[b[:, 1]] + img @ at.cell.array - at.positions[b[:, 0]]
    return b, np.linalg.norm(d, axis=1)


def supercell(at, width=10.5):
    """the model repeated until the cell is at least `width` A across in every direction; info pairs: its bonds (0-based)"""
    h = at.cell.volume / np.array([np.linalg.norm(np.cross(at.cell[(k + 1) % 3], at.cell[(k + 2) % 3])) for k in range(3)])
    n = np.maximum(1, np.ceil(width / h).astype(int))
    reps = [(a, b, c) for a in range(n[0]) for b in range(n[1]) for c in range(n[2])]
    rank = {r: k for k, r in enumerate(reps)}
    N = len(at)
    big = Atoms(list(at.get_chemical_symbols()) * len(reps),
                positions=np.vstack([at.positions + np.array(r) @ at.cell.array for r in reps]),
                cell=at.cell.array * n[:, None], pbc=True)
    for k in ("fftype", "ffcharge"):
        big.set_array(k, np.tile(at.arrays[k], len(reps)))
    pairs = []
    for r in reps:
        for i, j, im in at.info["bond_list"]:
            t = np.array(r) + np.array(im)
            pairs.append((rank[r] * N + i, rank[tuple(int(x) for x in np.mod(t, n))] * N + j))
    big.info.update({k: v for k, v in at.info.items() if k != "bond_list"}, supercell=[int(x) for x in n], pairs=pairs)
    return big
