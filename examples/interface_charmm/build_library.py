"""Build the envff library interface_charmm: the INTERFACE force field (IFF) v1.5 of the Heinz group, CHARMM version, for
silica (Emami et al. 2014), with the TIP3P water of CHARMM, the Na+ of IFF and the Cl- of CHARMM 27.

    python build_library.py [--zip=PATH] [--install]

It downloads the zip of IFF v1.5 (12 MB) from the authors' site, unless --zip gives it, and checks its sha256.  The
parameters come from its charmm27_interface_v1_5.prm; the types, charges and bonds of the references from its silica
models (.car/.mdf).  It writes library/interface_charmm.txt and the references in library/interface_charmm/.  With
--install it also copies them into ~/.envff/libraries, where envff.build("interface_charmm", ...) finds the library by
name.

The IFF files carry no license.  So this repository holds no IFF file, parameter or model, nor anything made from them:
download/ and library/ are left out of git."""
import os
import shutil
import sys

import numpy as np

import envff
from envff import molecular as M

import iff

NAME = "interface_charmm"
# the references: bulk alpha-quartz (repeated to 10.5 A), the Q4 surface, and an ionized model of each kind of surface:
# Q2, Q2/Q3, Q3 and amorphous Q3 at 18%, Q3/Q4 at 15%, and Q3 also at 50%.  The other IFF silica models are the tests of
# run.py.
REFERENCES = ["a_quartz_001_rectangular_cell", "silica_Q4_0_0OH", "silica_Q2_9_4OH_18pct_ion", "silica_Q2_Q3_6_9OH_18pct_ion",
              "silica_Q3_4_7OH_18pct_ion", "silica_Q3_4_7OH_50pct_ion", "silica_Q3_Q4_2_4OH_15pct_ion",
              "silica_Q3_amorph_4_7OH_18pct_ion"]
SILICA_TYPES = ("SC4", "OC23", "OC24", "HOY", "NA+")
# the water and the ions: their charges and masses are those of the CHARMM 27 topology (the .prm has none)
WATER_TYPES = {"OT": ("O", 15.9994, -0.834), "HT": ("H", 1.008, 0.417), "CLA": ("Cl", 35.45, -1.0)}
WATER_FILE = os.path.join(os.path.dirname(envff.__file__), "libraries", "tip3p", "tip3p_NaCl.extxyz")
HEADS = {"BONDS": "BONDS", "ANGLES": "ANGLES", "THETAS": "ANGLES", "DIHEDRALS": "DIHEDRALS", "PHI": "DIHEDRALS",
         "IMPROPER": "IMPROPER", "IMPHI": "IMPROPER", "NONBONDED": "NONBONDED", "NBFIX": "NBFIX", "CMAP": "CMAP",
         "HBOND": "HBOND", "END": "END"}


# ------------------------------------------------------------------------------------------------- the CHARMM file
def read_prm(path):
    """charmm27_interface_v1_5.prm -> {section: [tokens of each row]} (comments after '!' left out)"""
    out = {s: [] for s in set(HEADS.values())}
    sec, header = None, False
    for raw in open(path, errors="replace"):
        line = raw.split("!")[0].rstrip()
        if not line.strip() or line.startswith("*"):
            continue
        w = line.split()
        if w[0].upper() in HEADS:
            sec = HEADS[w[0].upper()]
            header = line.endswith("-")               # the NONBONDED options go on to the next line
            continue
        if header:
            header = line.endswith("-")
            continue
        if sec:
            out[sec].append(w)
    return out


def parameters(prm, types):
    """the rows of the .prm for `types` (X: any type) -> dict(lj, bonds, angles, dihedrals, impropers)"""
    ok = lambda key: all(t in types or t == "X" for t in key)            # noqa: E731
    lj = {}
    for w in prm["NONBONDED"]:
        if w[0] in types:
            row = (abs(float(w[2])), float(w[3]))
            if len(w) >= 7 and (abs(float(w[5])), float(w[6])) != row:
                raise ValueError(f"{w[0]}: special 1-4 LJ in the .prm; the library has one LJ per type")
            if lj.setdefault(w[0], row) != row:
                raise ValueError(f"{w[0]}: two different LJ rows in the .prm")
    bonds = [(tuple(w[:2]), float(w[2]), float(w[3])) for w in prm["BONDS"] if ok(w[:2]) and float(w[2]) > 0]
    angles = []
    for w in prm["ANGLES"]:
        if ok(w[:3]):
            if len(w) >= 7 and float(w[5]) != 0.0:
                raise ValueError(f"{' '.join(w[:3])}: a Urey-Bradley term; the library has harmonic angles only")
            angles.append((tuple(w[:3]), float(w[3]), float(w[4])))
    dihedrals = {}
    for w in prm["DIHEDRALS"]:
        if ok(w[:4]):
            dihedrals.setdefault(tuple(w[:4]), []).append((float(w[4]), int(w[5]), float(w[6])))
    impropers = [(tuple(w[:4]), float(w[4]), float(w[6])) for w in prm["IMPROPER"] if ok(w[:4])]
    return dict(lj=lj, bonds=bonds, angles=angles, dihedrals=dihedrals, impropers=impropers)


def psf_masses(path):
    """{type: mass} of a .psf"""
    L = open(path, errors="replace").read().splitlines()
    k = next(i for i, l in enumerate(L) if "!NATOM" in l)
    n = int(L[k].split()[0])
    return {w[5]: float(w[7]) for w in (l.split() for l in L[k + 1:k + 1 + n])}


# ------------------------------------------------------------------------------------------------- references
def silica_reference(name, out_dir):
    """an IFF silica model as an extxyz reference (bulk cells repeated to 10.5 A) -> (path, Atoms, pairs)"""
    at = iff.read_model(os.path.join(iff.DOWNLOAD, name + ".car"))
    if min(at.cell.lengths()) < 10.5:
        at = iff.supercell(at)
        pairs = at.info["pairs"]
    else:
        pairs = [(i, j) for i, j, _ in at.info["bond_list"]]
    path = os.path.join(out_dir, name + ".extxyz")
    rep = at.info.get("supercell")
    at.info = dict(source=f"IFF v1.5 {name}" + (f" x {rep[0]}x{rep[1]}x{rep[2]}" if rep else ""))
    M.write_reference(path, at, at.arrays["fftype"], at.arrays["ffcharge"], bonds=pairs)
    return path, at, pairs


def water_reference(out_dir):
    """the TIP3P water with NaCl of envff's tip3p library (positions and bonds), with the types and charges of CHARMM: OT,
    HT, NA+ (IFF) and CLA"""
    at, _, _, _ = M.read_reference(WATER_FILE)
    el = at.get_chemical_symbols()
    names = {"O": "OT", "H": "HT", "Na": "NA+", "Cl": "CLA"}
    t = [names[e] for e in el]
    q = [WATER_TYPES[x][2] if x in WATER_TYPES else 1.0 for x in t]
    path = os.path.join(out_dir, "tip3p_NaCl.extxyz")
    M.write_reference(path, at, t, q, bonds=None)
    return path, at


def separation(files):
    """per pair of bonded elements in the references: the longest bond and the shortest distance of two atoms that are
    not bonded (as envff computes them)"""
    refs = []
    for f in files:
        at = M.read_reference(f)[0]
        refs.append((at, M.reference_bonds(at, f)))
    bl = M.bond_lengths(refs)
    return {k: (v["longest_bond"], v["shortest_nonbonded"]) for k, v in bl.items()}


# ------------------------------------------------------------------------------------------------- the library file
def sigma(rmin_half):
    return 2.0 * rmin_half / 2.0 ** (1.0 / 6.0)


def charge_text(charges):
    """the charges of the types in the references, for the header of the library"""
    return "; ".join(f"{t} " + " or ".join(f"{q:+g}" for q in charges[t]) for t in charges)


def write_library(par, masses, sep, ref_files, charges):
    types = [("SC4", "Si"), ("OC23", "O"), ("OC24", "O"), ("HOY", "H"), ("NA+", "Na"), ("OT", "O"), ("HT", "H"), ("CLA", "Cl")]
    sio = round(0.5 * sum(sep["O-Si"]), 2)
    L = [f"# envff library: the INTERFACE force field (IFF) v1.5, CHARMM version (charmm27_interface_v1_5.prm), for silica",
         "# (Emami et al. 2014), with the TIP3P water of CHARMM, the Na+ of IFF and the Cl- of CHARMM 27.",
         "# Written by examples/interface_charmm/build_library.py from the IFF files of the authors' site (not in envff: they",
         "# carry no license).",
         "#",
         "# Typed in the two steps of every library.  1. The bonds from the distance ([bond_lengths]).  2. The SOAP of the",
         "# atoms within 2 bonds: the nearest reference atom gives the type and the charge.  The charges are those of the",
         "# references.  SC4 has a lower charge when bonded to an SiO-.  OC24 is the O of SiOH or of SiO-, each with its own",
         "# charge.  The water and the ions have the charges of the CHARMM 27 topology.",
         "# Charges in the references: " + charge_text(charges) + ".",
         "# References: IFF silica models (types, charges and bonds of their .car/.mdf files) and the TIP3P water with NaCl",
         "# of envff's tip3p library.  LJ: epsilon = |eps|, sigma = Rmin/2 x 2 / 2^(1/6) of the .prm.  Bonds and angles:",
         "# Kb and Ktheta of the .prm (E = K (x - x0)^2).  The dihedrals and impropers of silica are zero in the .prm: the",
         "# dihedral rows below carry K = 0 (no term is written), the impropers are left out.",
         "# 1-4 pairs: full LJ and Coulomb (CHARMM, e14fac 1.0).  LJ mixing: arithmetic (CHARMM).  Cutoff 12 A as in the",
         "# IFF papers, no switching (CHARMM programs switch LJ off between 10 and 12 A).  The water is rigid (SHAKE).",
         "",
         "[library]",
         f"name      = {NAME}",
         "reference = H. Heinz, T.-J. Lin, R. K. Mishra, F. S. Emami, Langmuir 29, 1754 (2013); F. S. Emami et al., Chem. "
         "Mater. 26, 2647 (2014); IFF v1.5 (https://bionanostructures.com/interface-md/)",
         "",
         "[soap]",
         "# The charge of SC4 hangs on the bonds of its O: it is lower when one of them has no other bond.  So the SOAP is taken",
         "# on the atoms within 2 bonds, with a finer basis than the other libraries (n_max 6, l_max 4, sigma 0.3).  Within 4",
         "# bonds and with the basis of the other libraries, the H of a silanol or the Si beyond a bridging O changes the",
         "# similarity by less than the shape of the rest of the surface does, and some Si next to an SiO- took the charge",
         "# of a Si with no SiO-.",
         "r_cut = 5.0", "n_max = 6", "l_max = 4", "sigma = 0.3", "depth = 2", "prune = 0.999", "threshold = 0.9",
         "",
         "[bond_lengths]",
         "# E1 E2 r(A): two atoms of these elements nearer than r are bonded (step 1).  r lies between the longest bond (d_b)",
         "# and the shortest distance of two atoms not bonded (d_n) in the references.  Si-O halfway; H-O by hand, as in the",
         "# other libraries (in MD the H...O of hydrogen bonds comes to 1.4 A and O-H bonds stretch to 1.1 A).",
         "# E1 E2  r       d_b    d_n",
         f"O  Si  {sio:.2f}   # {sep['O-Si'][0]:.3f}  {sep['O-Si'][1]:.3f}",
         f"H  O   1.25   # {sep['H-O'][0]:.3f}  {sep['H-O'][1]:.3f}",
         "",
         "[lammps]",
         "pair_style     = lj/cut/coul/long 12.0",
         "pair_modify    = mix arithmetic",
         "kspace_style   = pppm 1.0e-5",
         "bond_style     = harmonic",
         "angle_style    = harmonic",
         "dihedral_style = charmm",
         "special_bonds  = lj/coul 0.0 0.0 1.0",
         "rigid          = OT HT",
         "timestep       = 1.0",
         "",
         "[types]",
         "# type  element  mass  epsilon(kcal/mol)  sigma(A)"]
    for t, e in types:
        eps, rh = par["lj"][t]
        L.append(f"{t:<5} {e:<3} {masses[t]:9.4f}  {eps:.4f}  {sigma(rh):.6f}")
    L += ["", "[bonds]", "# t1 t2  K(kcal/mol/A^2)  r0(A)"]
    L += [f"{a:<5} {b:<5} {K:g} {r0:g}" for (a, b), K, r0 in par["bonds"]]
    L += ["", "[angles]", "# t1 t2 t3  K(kcal/mol/rad^2)  theta0(deg)"]
    L += [f"{a:<5} {b:<5} {c:<5} {K:g} {th:g}" for (a, b, c), K, th in par["angles"]]
    L += ["", "[dihedrals]", "# t1 t2 t3 t4  K n d  (zero in the .prm)"]
    L += [" ".join(f"{x:<5}" for x in key) + " " + " ".join(f"{K:g} {n} {d:g}" for K, n, d in terms)
          for key, terms in par["dihedrals"].items()]
    L += ["", "[references]", "# IFF silica models (prune 0.999 within the same element, type and charge), then the water"]
    L += [os.path.join(NAME, os.path.basename(f)) for f in ref_files]
    return "\n".join(L) + "\n"


def main(argv):
    zp = next((a.split("=", 1)[1] for a in argv if a.startswith("--zip=")), None)
    zp = iff.get_zip(zp)
    prm_path, = iff.extract(zp, [iff.PRM])
    iff.extract(zp, iff.silica_members(zp))          # every silica model: the references here, the tests in run.py
    prm = read_prm(prm_path)
    par = parameters(prm, set(SILICA_TYPES) | set(WATER_TYPES))
    missing = sorted((set(SILICA_TYPES) | set(WATER_TYPES)) - set(par["lj"]))
    if missing:
        raise ValueError(f"no LJ in the .prm for {missing}")
    masses = psf_masses(os.path.join(iff.DOWNLOAD, REFERENCES[2] + ".psf"))
    masses.update({t: v[1] for t, v in WATER_TYPES.items()})
    out = os.path.join(iff.LIBDIR, NAME)
    os.makedirs(out, exist_ok=True)
    files, charges = [], {}
    for name in REFERENCES:
        path, at, pairs = silica_reference(name, out)
        files.append(path)
        for t, q in zip(at.arrays["fftype"], at.arrays["ffcharge"]):
            charges.setdefault(str(t), set()).add(round(float(q), 4))
        print(f"{name}: {len(at)} atoms, {len(pairs)} bonds")
    files.append(water_reference(out)[0])
    charges.update({t: {v[2]} for t, v in WATER_TYPES.items()})
    charges = {t: sorted(charges[t], reverse=True) for t in list(SILICA_TYPES) + list(WATER_TYPES) if t in charges}
    sep = separation(files)
    lib_txt = os.path.join(iff.LIBDIR, NAME + ".txt")
    open(lib_txt, "w").write(write_library(par, masses, sep, files, charges))
    lib = envff.load_library(lib_txt)
    print(f"wrote {lib_txt}: {len(lib.types)} types, {len(lib.bonds)} bonds, {len(lib.angles)} angles, "
          f"{len(lib.references)} references; Si-O d_b {sep['O-Si'][0]:.3f} d_n {sep['O-Si'][1]:.3f}")
    if "--install" in argv:
        dest = envff.api.user_library_dir()
        shutil.copyfile(lib_txt, os.path.join(dest, NAME + ".txt"))
        shutil.copytree(out, os.path.join(dest, NAME), dirs_exist_ok=True)
        print(f"installed into {dest}")


if __name__ == "__main__":
    main(sys.argv[1:])
