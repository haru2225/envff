"""The tests of the libraries bks, pedone and matsui_akaogi (results.json).

  glass     a glass of each of bks (SiO2) and pedone (Na2O.2SiO2) made in LAMMPS with envff's files: melt, quench at
            100 K/ps at 1 atm, 20 ps NPT at 300 K -> glass/<library>.extxyz (a reference of the library, made again by
            make_libraries.py: the last frame of the 300 K run) and its density; the 4 frames before it, 2 ps apart ->
            glass/<library>_frames.extxyz (tests)
  crystals  every crystal of the library (references and tests), cell and atoms relaxed at 0 K (fix box/relax), then NPT
            (bks, pedone: 300 K, 1 atm; matsui_akaogi: 700 K and 0.75 GPa, the conditions of Table II of arXiv 1908.03497;
            10 ps, the last 5 ps averaged) -> lattice parameters and density
  cao       lime with pedone against the LAMMPS example of pair_style pedone (a = 4.7748 A)
  tio2      the TiO2 crystals of matsui_akaogi (from crystals) against Table II of arXiv 1908.03497: density, a, b, c
  forces    the forces of envff's files (units real) against an input written by hand from the parameters of the papers
            (units metal, eV: the short-range terms as LAMMPS lepton expressions, the charges by element; the same
            positions and box, Ewald 1e-10 with the same splitting) on displaced crystals and the glasses
  typing    every crystal that is not a reference (repeated to 16 A) and the glass frames: the type and charge of
            each atom against its element (the rule of these force fields); and a structure with an element that the
            library does not have, which must stop the build

    python run.py [part ...]        envff and the LAMMPS Python module (with the LEPTON package for forces);
                                    crystals:pedone,bks and glass:pedone run those libraries only
        -> results.json; glass/; out/ (the files envff writes, not kept)"""
import json
import os
import shutil
import sys

import ase.io
import numpy as np
from ase import Atoms
from lammps import lammps

import envff
from make_libraries import BKS, BKS_CUT, BKS_WALL, CHARGES, EV, J_EV, MA, MA_CUT, PEDONE, PEDONE_CUT, REFS

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
quiet = lambda *a: None                      # noqa: E731
TESTS = {"bks": ["tridymite", "coesite", "stishovite"],
         "pedone": ["cristobalite", "forsterite", "spinel", "wollastonite", "diopside", "Na2SiO3", "albite", "kyanite",
                    "sillimanite", "andalusite", "larnite"],
         "matsui_akaogi": ["brookite"]}
CONDITIONS = {"bks": (300.0, 1.0), "pedone": (300.0, 1.0), "matsui_akaogi": (700.0, 0.75e9 / 101325.0)}    # K, atm
# Table II of arXiv 1908.03497: the Matsui-Akaogi potential at 700 K and 0.75 GPa (density g/cm3, a, b, c in A)
REINHARDT = {"rutile": (4.312, 4.507, 4.507, 3.028), "anatase": (3.851, 3.777, 3.777, 9.653),
             "brookite": (4.131, 9.188, 5.406, 5.171)}
GLASS = {"bks": dict(formula={"Si": 1, "O": 2}, units=300, melt=6000.0, density=2.2),
         "pedone": dict(formula={"Na": 2, "Si": 2, "O": 5}, units=112, melt=4000.0, density=2.4)}


def repeats(at, width=16.0):
    """how often to repeat the cell along each vector so that each of its widths (the distance between opposite faces) is at
    least `width`"""
    rec = np.linalg.inv(np.array(at.cell)).T
    return tuple(int(np.ceil(width / x)) for x in 1.0 / np.linalg.norm(rec, axis=1))


def supercell(at, width=16.0):
    return at * repeats(at, width)


def crystal(name):
    return ase.io.read(os.path.join(HERE, "structures", name + ".extxyz"))


def lmp(s, cmds, log):
    """run LAMMPS on the files of envff (System s) and the commands; returns the lammps object (to be closed)"""
    L = lammps(cmdargs=["-log", log, "-screen", "none"])
    L.commands_list(s.commands())
    L.commands_list(cmds)
    return L


def thermo(log, cols):
    from lammps.formats import LogFile
    r = LogFile(log).runs[-1]
    return {c: np.array(r[c]) for c in cols}


# --------------------------------------------------------------------------------------------- glass
def random_box(counts, density, seed=1, dmin=1.7):
    """atoms of the given counts placed at random in a cube of the given density, no two nearer than dmin"""
    from ase.data import atomic_masses, atomic_numbers
    el = [e for e, n in counts.items() for _ in range(n)]
    m = sum(atomic_masses[atomic_numbers[e]] for e in el)
    L = (m / density / 0.602214076) ** (1 / 3)
    rng = np.random.default_rng(seed)
    pos = []
    for e in el:
        while True:
            p = rng.random(3) * L
            if not pos:
                break
            d = np.array(pos) - p
            d -= L * np.round(d / L)
            if (d * d).sum(1).min() > dmin ** 2:
                break
        pos.append(p)
    return Atoms(el, positions=pos, cell=[L, L, L], pbc=True)


def glass(names=tuple(GLASS), md=True):
    """md=False: only the files of glass/ and the results, from the LAMMPS log and dump of out/glass/<name> of a finished run"""
    res = {}
    os.makedirs(os.path.join(HERE, "glass"), exist_ok=True)
    for name in names:
        g = GLASS[name]
        at = random_box({e: n * g["units"] for e, n in g["formula"].items()}, g["density"])
        d = os.path.join(OUT, "glass", name)
        T0 = g["melt"]
        quench = int((T0 - 300.0) / 100.0 * 1000 / 0.5)           # 100 K/ps at 0.5 fs
        log = os.path.join(d, "log.lammps")
        dump = os.path.join(d, "frames.lammpstrj")
        if md:
            s = envff.build(name, at, d, log=quiet)
            L = lmp(s, ["thermo_style custom step temp press pe density vol", "thermo 1000", "timestep 0.5",
                        "minimize 1.0e-6 1.0e-6 2000 20000", "reset_timestep 0",
                        f"velocity all create {T0} 4928459 mom yes rot no dist gaussian",
                        "fix lim all nve/limit 0.05", "fix t all langevin 3000 3000 50 48279", "run 4000",
                        "unfix lim", "unfix t",
                        f"fix md all nvt temp {T0} {T0} 50", "run 20000", "unfix md",       # 10 ps liquid at the start volume
                        f"fix md all npt temp {T0} 300 50 iso 1.0 1.0 500", f"run {quench}", "unfix md",
                        "fix md all npt temp 300 300 50 iso 1.0 1.0 500", "run 20000",       # 10 ps
                        f"dump d all custom 4000 {dump} id element x y z",
                        f"dump_modify d sort id element {' '.join(s.elements)}",
                        "run 20000", "undump d"], log)                                     # 10 ps: frames every 2 ps
            L.close()
        th = thermo(log, ["Step", "Density", "Temp"])
        last = th["Density"][-21:]                                 # the last 10 ps (a line every 0.5 ps)
        frames = [Atoms(f.get_chemical_symbols(), positions=f.positions, cell=f.cell, pbc=True)
                  for f in ase.io.read(dump, index=":", format="lammps-dump-text")]
        for f in frames:
            f.wrap()
        fin = frames[-1]                                           # the reference; the frames before it are tests
        fin.info.update(made=f"{name}: melt at {T0:g} K, quench at 100 K/ps (NPT 1 atm), 20 ps at 300 K (LAMMPS, envff files)")
        ase.io.write(os.path.join(HERE, "glass", f"{name}.extxyz"), fin)
        ase.io.write(os.path.join(HERE, "glass", f"{name}_frames.extxyz"), frames[:-1])
        res[name] = dict(atoms=len(at), formula=" ".join(f"{e}{n}" for e, n in g["formula"].items()), melt_K=T0,
                         density_300K=round(float(last.mean()), 4), density_sd=round(float(last.std()), 4),
                         temperature=round(float(th["Temp"][-21:].mean()), 1), test_frames=len(frames) - 1)
        print("glass", name, res[name], flush=True)
        save("glass", {name: res[name]})
    return res


# --------------------------------------------------------------------------------------------- crystals
def cellpar(L):
    b = L.extract_box()
    lo, hi, xy, yz, xz = np.array(b[0]), np.array(b[1]), b[2], b[3], b[4]
    return np.array([[hi[0] - lo[0], 0, 0], [xy, hi[1] - lo[1], 0], [xz, yz, hi[2] - lo[2]]])


def crystals(libs=("matsui_akaogi", "pedone", "bks")):
    from ase.geometry import cell_to_cellpar
    res = {}
    for lib in libs:
        T, P = CONDITIONS[lib]
        for name in REFS[lib] + TESTS[lib]:
            at0 = crystal(name)
            reps = np.array(repeats(at0))
            at = at0 * tuple(reps)
            d = os.path.join(OUT, "crystals", lib, name)
            s = envff.build(lib, at, d, log=quiet)
            log = os.path.join(d, "log.lammps")
            ks = [c for c in s.commands() if c.split()[0] == "kspace_style"]       # set again after change_box
            L = lmp(s, ["thermo_style custom step temp press pe density vol", "thermo 100", "change_box all triclinic"] + ks +
                       ["fix r all box/relax tri 0.0 vmax 0.001", "min_style cg", "minimize 0 1.0e-8 5000 50000", "unfix r",
                        "variable rho equal density", "run 0"], log)
            rho0 = L.extract_variable("rho")
            c0 = cellpar(L)
            L.command("reset_timestep 0")
            L.commands_list([f"velocity all create {T} 1234 mom yes rot no dist gaussian", "timestep 1.0", "thermo 200",
                             "thermo_style custom step temp press pe density vol cella cellb cellc cellalpha cellbeta cellgamma",
                             f"fix md all npt temp {T} {T} 100 tri {P} {P} 1000", "run 5000", "run 5000"])
            L.close()
            # the second 5 ps
            th = thermo(log, ["Step", "Density", "Temp", "Cella", "Cellb", "Cellc", "CellAlpha", "CellBeta", "CellGamma"])
            m = th["Step"] > 5000
            p0 = cell_to_cellpar(c0 / reps[:, None])
            p1 = np.array([th[k][m].mean() for k in ("Cella", "Cellb", "Cellc")]) / reps
            p1 = list(p1) + [th[k][m].mean() for k in ("CellAlpha", "CellBeta", "CellGamma")]
            rec = dict(source=at0.info.get("source"), atoms=len(at), reps=reps.tolist(),
                       density_mp=round(float(at0.get_masses().sum() / at0.get_volume() * 1.66053907), 4),
                       density_0K=round(float(rho0), 4), cell_0K=[round(float(x), 4) for x in p0],
                       density_T=round(float(th["Density"][m].mean()), 4), density_T_sd=round(float(th["Density"][m].std()), 4),
                       temperature=round(float(th["Temp"][m].mean()), 1), cell_T=[round(float(x), 4) for x in p1],
                       conditions=f"{T:g} K, {P * 101325e-9:g} GPa")
            if lib == "matsui_akaogi" and name in REINHARDT:
                rec["reinhardt_2019"] = dict(zip(("density", "a", "b", "c"), REINHARDT[name]))
            res.setdefault(lib, {})[name] = rec
            print("crystal", lib, name, rec, flush=True)
            shutil.rmtree(d, ignore_errors=True)
        save("crystals", {lib: res[lib]})
    return res


# the conventional cells of the TiO2 crystals of structures/: rows = the conventional vectors in terms of the cell vectors of
# the file (found with spglib, symprec 0.01), and the order that gives a, b, c of Table II of arXiv 1908.03497
CONVENTIONAL = {"rutile": ([[-1, -0.5, -0.5], [0, -0.5, 0.5], [0, 0.5, 0.5]], (0, 1, 2)),
                "anatase": ([[1, 0, 0], [0, 1, 0], [1, 1, 2]], (0, 1, 2)),
                "brookite": ([[1, 0, 0], [0, 0, -1], [0, 1, 0]], (1, 2, 0))}


def tio2():
    """matsui_akaogi at 700 K and 0.75 GPa (the part crystals) against Table II of arXiv 1908.03497: density and a, b, c"""
    from ase.geometry import cellpar_to_cell
    cr = json.load(open(os.path.join(HERE, "results.json")))["crystals"]["matsui_akaogi"]
    res = {}
    for name, (M, order) in CONVENTIONAL.items():
        conv = np.array(M, float) @ cellpar_to_cell(cr[name]["cell_T"])
        abc = np.linalg.norm(conv, axis=1)[list(order)]
        ref = dict(zip(("density", "a", "b", "c"), REINHARDT[name]))
        res[name] = dict(envff=dict(density=cr[name]["density_T"], a=round(float(abc[0]), 3), b=round(float(abc[1]), 3),
                                    c=round(float(abc[2]), 3)), reinhardt_2019=ref)
        print("tio2", name, res[name], flush=True)
    return res


def cao():
    """lime (CaO, 512 atoms) relaxed at 0 K with the pedone files of envff, as the LAMMPS example in.pedone.relax (a = 4.7748 A
    with pedone and coul/long at 15 A and PPPM 1e-6): with the pair_style of the example, and with that of the library"""
    from ase.build import bulk
    at = bulk("CaO", "rocksalt", a=4.8105, cubic=True) * (4, 4, 4)
    at.positions += np.random.default_rng(9084544).uniform(-0.01, 0.01, at.positions.shape)
    res = dict(lammps_example=4.7748)
    for tag, ps in (("example_pair_style", "hybrid/overlay coul/long 15.0 pedone 15.0"), ("library", None)):
        d = os.path.join(OUT, "cao", tag)
        s = envff.build("pedone", at, d, log=quiet, kspace="pppm 1.0e-6")
        cmds = [f"pair_style {ps}" if ps and c.startswith("pair_style") else c for c in s.commands()]
        L = lammps(cmdargs=["-log", "none", "-screen", "none"])
        L.commands_list(cmds + ["variable len equal lx*0.25", "fix 1 all box/relax iso 0.0", "minimize 0.0 0.0 1000 10000"])
        res[tag] = dict(pair_style=ps or [c for c in cmds if c.startswith("pair_style")][0][11:],
                        a=round(float(L.extract_variable("len")), 4))
        L.close()
        shutil.rmtree(d, ignore_errors=True)
    print("cao", res, flush=True)
    return res


# --------------------------------------------------------------------------------------------- forces
def lepton_rows(lib):
    """the short-range terms of the papers (eV, A) as lepton expressions: {(el1, el2): expression}"""
    out = {}
    if lib == "bks":
        for (a, b), (A, bb, C) in BKS.items():
            e, s = BKS_WALL[(a, b)]
            out[(a, b)] = (f"{A}*exp(-{bb}*r)-{C}/r^6+4*{e / J_EV}*(({s}/r)^30-({s}/r)^6)", BKS_CUT)
    elif lib == "pedone":
        for el, (D, a, r0, C) in PEDONE.items():
            out[(el, "O")] = (f"{D}*(exp(-2*{a}*(r-{r0}))-2*exp(-{a}*(r-{r0})))+{C}/r^12", PEDONE_CUT)
    else:
        for (a, b), (A, rho, C) in MA.items():
            out[(a, b)] = (f"{A}*exp(-r/{rho})-{C}/r^6", MA_CUT)
    return out


def by_hand(sysdir, lib, elements, gewald):
    """the input written by hand: units metal, envff's system.data for the positions and box only, the charges of the paper
    by element, the short-range terms of the paper as lepton expressions; returns forces (eV/A), energy (eV)"""
    rows = lepton_rows(lib)
    q = CHARGES[lib]
    rc = 12.0 if lib == "matsui_akaogi" else 10.0
    cut = max(c for _, c in rows.values())
    L = lammps(cmdargs=["-log", "none", "-screen", "none"])
    C = ["units metal", "atom_style full", "boundary p p p", f"pair_style hybrid/overlay coul/long {rc} lepton {cut}"]
    if lib == "bks":
        C.append("pair_modify shift yes")
    C += ["bond_style zero", "angle_style zero", f"read_data {os.path.join(sysdir, 'system.data')}", "pair_coeff * * coul/long"]
    for k, e in enumerate(elements, 1):
        C.append(f"set type {k} charge {q[e]}")
    for i, a in enumerate(elements, 1):
        for j, b in enumerate(elements, 1):
            if j < i:
                continue
            key = (a, b) if (a, b) in rows else (b, a)
            if key in rows:
                expr, c = rows[key]
                C.append(f'pair_coeff {i} {j} lepton "{expr}" {c}')
    C += ["kspace_style ewald 1.0e-10", f"kspace_modify gewald {gewald}", "thermo_style custom step pe", "run 0"]
    L.commands_list(C)
    n = L.get_natoms()
    f = np.array(L.numpy.extract_atom("f"))[:n].copy()
    ids = np.array(L.numpy.extract_atom("id"))[:n]
    e = L.get_thermo("pe")
    L.close()
    return f[np.argsort(ids)], e


def forces():
    res = {}
    rng = np.random.default_rng(7)
    cases = {"bks": ["quartz", "stishovite", "glass"], "pedone": ["forsterite", "albite", "glass"],
             "matsui_akaogi": ["rutile", "brookite"]}
    for lib, names in cases.items():
        for name in names:
            if name == "glass":
                p = os.path.join(HERE, "glass", f"{lib}.extxyz")
                if not os.path.isfile(p):
                    continue
                at = ase.io.read(p)
            else:
                at = supercell(crystal(name), 12.0)
                at.positions += rng.normal(0, 0.1, at.positions.shape)        # off the lattice: every force non-zero
            d = os.path.join(OUT, "forces", lib, name)
            s = envff.build(lib, at, d, log=quiet)
            gw = 0.3 if lib != "matsui_akaogi" else 0.26
            L = lmp(s, ["kspace_style ewald 1.0e-10", f"kspace_modify gewald {gw}", "thermo_style custom step pe", "run 0"],
                    os.path.join(d, "log.lammps"))
            n = L.get_natoms()
            f1 = np.array(L.numpy.extract_atom("f"))[:n].copy() / EV
            ids = np.array(L.numpy.extract_atom("id"))[:n]
            e1 = L.get_thermo("pe") / EV
            L.close()
            f1 = f1[np.argsort(ids)]
            f2, e2 = by_hand(d, lib, s.elements, gw)
            df = np.abs(f1 - f2)
            res.setdefault(lib, {})[name] = dict(
                atoms=n, rms_force_eV_A=round(float(np.sqrt((f2 ** 2).sum(1).mean())), 4),
                max_force_difference_eV_A=float(f"{df.max():.3g}"), rms_force_difference_eV_A=float(f"{np.sqrt((df ** 2).mean()):.3g}"),
                energy_eV=round(float(e2), 4), energy_difference_eV=float(f"{e1 - e2:.3g}"))
            print("forces", lib, name, res[lib][name], flush=True)
            shutil.rmtree(d, ignore_errors=True)
    return res


# --------------------------------------------------------------------------------------------- typing
def check(lib, at, d):
    s = envff.build(lib, at, d, log=quiet)
    el = at.get_chemical_symbols()
    want_t = np.array(el)
    want_q = np.array([CHARGES[lib][e] for e in el])
    types, charges = np.array(s.types), np.array(s.charges)
    shutil.rmtree(d, ignore_errors=True)
    wrong = int((types != want_t).sum() + (np.abs(charges - want_q) > 1e-9).sum())
    return dict(atoms=len(at), wrong=wrong, net_charge=round(float(charges.sum()), 6))


def typing():
    res = {}
    for lib in ("bks", "pedone", "matsui_akaogi"):
        r = {}
        for name in TESTS[lib]:
            r[name] = check(lib, supercell(crystal(name)), os.path.join(OUT, "typing", lib, name))
        p = os.path.join(HERE, "glass", f"{lib}_frames.extxyz")
        if os.path.isfile(p):
            fr = ase.io.read(p, index=":")
            rr = [check(lib, f, os.path.join(OUT, "typing", lib, "frame")) for f in fr]
            r["glass_frames"] = dict(frames=len(fr), atoms=sum(x["atoms"] for x in rr), wrong=sum(x["wrong"] for x in rr))
        res[lib] = r
        print("typing", lib, r, flush=True)
    # an element that the library does not have: the build stops
    stops = {}
    for lib, name in (("bks", "rutile"), ("matsui_akaogi", "quartz"), ("pedone", "rutile")):
        try:
            envff.build(lib, crystal(name), os.path.join(OUT, "typing", "stop"), log=quiet)
            stops[f"{name} with {lib}"] = "not stopped"
        except Exception as e:                       # envff.TypingError expected
            stops[f"{name} with {lib}"] = f"{type(e).__name__}: {str(e)[:200]}"
    shutil.rmtree(os.path.join(OUT, "typing"), ignore_errors=True)
    res["stops"] = stops
    print("stops", stops, flush=True)
    return res


def save(part, r, merge=True):
    """results.json[part] = r (merge: the libraries of r replace theirs, the others are kept)"""
    path = os.path.join(HERE, "results.json")
    res = json.load(open(path)) if os.path.isfile(path) else {}           # read again: another part may have run meanwhile
    res[part] = {**res.get(part, {}), **r} if merge else r
    json.dump(res, open(path, "w"), indent=1)


if __name__ == "__main__":
    for p in sys.argv[1:] or ["glass", "crystals", "tio2", "cao", "forces", "typing"]:
        if p.startswith(("crystals:", "glass:")):                           # crystals:pedone,bks
            globals()[p.split(":")[0]](p.split(":")[1].split(","))
        else:
            save(p, globals()[p](), merge=p in ("crystals", "glass"))
