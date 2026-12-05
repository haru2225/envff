"""Tests of the library interface_charmm (make it first: python build_library.py).

  models  the IFF silica models that are not references, typed from their elements, positions and cell and compared with
          their own types and charges (the bulk cells repeated to 10.5 A)
  md      two of them with TIP3P water and NaCl in the empty space above the surface (packmol), typed, minimised, then 2 ps
          and 10 ps of NVT at 300 K (LAMMPS, Ewald 1e-4); the frames every 2 ps of the 10 ps typed again from their
          elements, positions and cell and compared with the start
  lammps  the energy of each term and the forces in LAMMPS, from envff's files, for an IFF model and for an md start; then
          python single_point_openmm.py (with ParmEd and OpenMM) compares them with OpenMM built from IFF's .psf and .prm

    python run.py [part ...]
        envff, packmol, and the LAMMPS Python module or LMP=/path/to/lmp
        -> results.json (numbers only).  The files made from IFF data (out/) stay out of git."""
import json
import os
import shutil
import sys

import ase.io
import numpy as np

import envff
from envff_cui import core, water

import iff

HERE = iff.HERE
LIB = os.path.join(iff.LIBDIR, "interface_charmm.txt")
OUT = os.path.join(HERE, "out")
sys.path.insert(0, os.path.join(HERE, ".."))
import clay_md  # noqa: E402  (examples/clay_md.py: run LAMMPS)

REFERENCES = ["a_quartz_001_rectangular_cell", "silica_Q4_0_0OH", "silica_Q2_9_4OH_18pct_ion", "silica_Q2_Q3_6_9OH_18pct_ion",
              "silica_Q3_4_7OH_18pct_ion", "silica_Q3_4_7OH_50pct_ion", "silica_Q3_Q4_2_4OH_15pct_ion",
              "silica_Q3_amorph_4_7OH_18pct_ion"]
MD = {"silica_Q3_4_7OH_9pct_ion": 4, "silica_Q3_amorph_4_7OH_9pct_ion": 4}      # model: Na+ Cl- pairs added with the water
SINGLE = "silica_Q2_Q3_6_9OH_9pct_ion"
WATER = {"O": ("OT", -0.834), "H": ("HT", 0.417), "Na": ("NA+", 1.0), "Cl": ("CLA", -1.0)}
EWALD = "kspace_style ewald 1.0e-4"          # Ewald instead of PPPM (the Homebrew LAMMPS stops when PPPM is set up twice)
FRAMES, FRAME_PS, RELAX_PS = 5, 2.0, 2.0
quiet = lambda *a: None                      # noqa: E731


def model(name):
    """an IFF model (bulk cells repeated to 10.5 A) -> (Atoms without types, its IFF types, its IFF charges)"""
    at = iff.read_model(os.path.join(iff.DOWNLOAD, name + ".car"))
    if min(at.cell.lengths()) < 10.5:
        at = iff.supercell(at)
    t, q = at.arrays["fftype"].copy(), at.arrays["ffcharge"].copy()
    x = at.copy()
    x.info = {}
    for k in ("fftype", "ffcharge"):
        del x.arrays[k]
    return x, t, q


def score(s, t0, q0):
    t = np.array(s.types)
    bad = (t != np.asarray(t0)) | (np.abs(s.charges - np.asarray(q0)) > 1e-4)
    kinds = {}
    for a, b in zip(np.asarray(t0)[bad], t[bad]):
        kinds[f"{a}->{b}"] = kinds.get(f"{a}->{b}", 0) + 1
    return int(bad.sum()), kinds


def check(at, t0, q0, out):
    """type `at` into `out` and compare with the IFF answer.  Per type only the number of atoms and of distinct charges
    is kept: the IFF charges stay out of results.json"""
    try:
        s = envff.build(LIB, at, out, log=quiet)
    except envff.TypingError as e:
        return dict(atoms=len(at), stopped=str(e)[:400]), None
    wrong, kinds = score(s, t0, q0)
    r = s.report
    return dict(atoms=len(at), wrong=wrong, kinds=kinds, min_similarity=round(r["min_similarity_soap"], 4),
                min_margin=round(r["min_margin_soap"], 4), charge_sum=round(r["charge_sum"], 4),
                types={k: dict(atoms=v["atoms"], charges=len(v["charges"])) for k, v in r["per_type"].items()}), s


# ------------------------------------------------------------------------------------------------- parts
def models():
    res = {}
    for name in iff.silica_models():
        if name in REFERENCES:
            continue
        at, t0, q0 = model(name)
        res[name], _ = check(at, t0, q0, os.path.join(OUT, "models", name))
        print(name, res[name], flush=True)
    return res


def with_water(name, n_salt):
    """the model with water at 1 g/cm3 and n_salt Na+ Cl- in the empty space above it -> (Atoms, types, charges, info)"""
    at, t0, q0 = model(name)
    gap = water.gaps(at, min_gap=8.0, density=1.0)[0]
    st, rep = water.add_water(at, [(gap, gap["n_water"])], ions=[("Na", n_salt), ("Cl", n_salt)], log=quiet)
    el = np.array(st.get_chemical_symbols())
    if list(el[:len(at)]) != at.get_chemical_symbols():
        raise RuntimeError("packmol changed the order of the model's atoms")
    t = list(t0) + [WATER[e][0] for e in el[len(at):]]
    q = list(q0) + [WATER[e][1] for e in el[len(at):]]
    info = dict(model_atoms=len(at), water=int((el[len(at):] == "O").sum()), na_cl=n_salt,
                packmol_converged=bool(rep[0]["converged"]), nearest_atom=round(float(rep[0]["min_distance"]), 3))
    return st, np.array(t), np.array(q), info


def md_commands(d):
    steps = int(round(FRAME_PS * 1000 / 1.0))
    L = [EWALD] + clay_md.minimize()
    L += ["reset_timestep 0", f"velocity all create 300 {clay_md.SEED} mom yes rot no dist gaussian", "timestep 1.0",
          "fix md all nvt temp 300 300 100.0", f"run {int(RELAX_PS * 1000)}"]
    for k in range(1, FRAMES + 1):
        L += [f"run {steps}", f"write_data {os.path.join(d, 'frames', f'frame_{k}.data')}"]
    return L + [f"write_data {os.path.join(d, 'final.data')}"]


def md():
    res = {}
    for name, n_salt in MD.items():
        d = os.path.join(OUT, "md", name)
        os.makedirs(d, exist_ok=True)
        f = os.path.join(d, "start.extxyz")
        if not os.path.isfile(f):
            st, t0, q0, info = with_water(name, n_salt)
            st.set_array("answer_type", t0)
            st.set_array("answer_charge", q0)
            st.info.update(info)
            ase.io.write(f, st, format="extxyz")
        st = ase.io.read(f)
        t0, q0 = st.arrays.pop("answer_type"), st.arrays.pop("answer_charge")
        info = {k: np.asarray(st.info[k]).item() for k in ("model_atoms", "water", "na_cl", "packmol_converged", "nearest_atom")}
        st.info = {}
        start, s = check(st, t0, q0, d)
        r = dict(info, start=start)
        if s is None:
            res[name] = r
            print(name, r, flush=True)
            continue
        os.makedirs(os.path.join(d, "frames"), exist_ok=True)
        log = open(clay_md.run(s, md_commands(d), "in.md", "log.md")).read()
        temps = [float(l.split()[1]) for l in log.splitlines() if _thermo(l)]
        frames = []
        for k in range(1, FRAMES + 1):
            fr, _, _ = core.read_lammps_data(os.path.join(d, "frames", f"frame_{k}.data"))
            fr_out, _ = check(fr, s.types, s.charges, os.path.join(d, "frames", f"typed_{k}"))
            frames.append(dict(frame=k, ps=RELAX_PS + k * FRAME_PS, **{x: fr_out.get(x) for x in
                                                                        ("wrong", "kinds", "min_similarity", "min_margin",
                                                                         "stopped") if x in fr_out}))
            print(name, frames[-1], flush=True)
        shutil.rmtree(os.path.join(d, "frames"))
        r.update(frames=frames, atoms_typed=len(st) * sum("wrong" in x for x in frames),
                 wrong=sum(x.get("wrong", 0) for x in frames), frames_stopped=sum("stopped" in x for x in frames),
                 mean_temperature=round(float(np.mean(temps[-FRAMES * 2:])), 1) if temps else None,
                 minimisation=[l.split("=")[1].strip() for l in log.splitlines() if "Stopping criterion" in l])
        res[name] = r
        print(name, {k: v for k, v in r.items() if k != "frames"}, flush=True)
    return res


def _thermo(line):
    """a thermo line of clay_md.thermo (step temp press pe ke etotal vol density lx ly lz)"""
    f = line.split()
    try:
        return len(f) == 11 and all(float(x) == float(x) for x in f)
    except ValueError:
        return False


TERMS = ["ebond", "eangle", "edihed", "eimp", "evdwl", "ecoul", "elong", "pe"]


def run_lammps(d, commands, log):
    """LAMMPS commands run in the folder d: the LAMMPS Python module, else the lmp executable of $LMP"""
    try:
        from lammps import lammps
    except ImportError:
        lammps = None
    if lammps is not None:
        cwd = os.getcwd()
        os.chdir(d)
        try:
            lmp = lammps(cmdargs=["-log", log, "-screen", "none"])
            lmp.commands_list(commands)
            lmp.close()
        finally:
            os.chdir(cwd)
    else:
        import subprocess
        name = os.path.splitext(log)[0].replace("log", "in")
        open(os.path.join(d, name), "w").write("\n".join(commands) + "\n")
        subprocess.run([os.environ["LMP"], "-in", name, "-log", log, "-screen", "none"], cwd=d, check=True)
    return os.path.join(d, log)


def single_point(s, name):
    """the energy terms (kcal/mol) and the forces (forces.dump) of `s` in LAMMPS: Ewald 1e-6, the water flexible (no
    SHAKE), so that OpenMM can be given the same system"""
    d = s.out_dir
    flex = [l for l in open(os.path.join(d, "system.settings")).read().splitlines() if not l.startswith("fix rigid")]
    open(os.path.join(d, "flexible.settings"), "w").write("\n".join(flex) + "\n")
    L = ["include flexible.settings", "kspace_style ewald 1.0e-6", f"thermo_style custom step {' '.join(TERMS)}",
         "thermo_modify format float %.6f", "dump f all custom 1 forces.dump id fx fy fz",
         "dump_modify f sort id format float %.8f", "run 0"]
    log = open(run_lammps(d, L, "log.sp")).read().splitlines()
    k = next(i for i, l in enumerate(log) if l.split()[:1] == ["Step"])
    e = dict(zip(TERMS, map(float, log[k + 1].split()[1:])))
    return dict(model=name, atoms=len(s.types), energies=e)


def lammps():
    out = {}
    at, t0, q0 = model(SINGLE)
    r, s = check(at, t0, q0, os.path.join(OUT, "single_point", SINGLE))
    out["model"] = dict(typing=r, **single_point(s, SINGLE))
    name = next(iter(MD))
    st = ase.io.read(os.path.join(OUT, "md", name, "start.extxyz"))
    t0, q0 = st.arrays.pop("answer_type"), st.arrays.pop("answer_charge")
    st.info = {}
    r, s = check(st, t0, q0, os.path.join(OUT, "single_point", name + "_water"))
    out["model_water"] = dict(typing=r, **single_point(s, name))
    for k, v in out.items():
        print(k, v, flush=True)
    return out


if __name__ == "__main__":
    if not os.path.isfile(LIB):
        sys.exit(f"{LIB} not found: python build_library.py first")
    parts = sys.argv[1:] or ["models", "md", "lammps"]
    path = os.path.join(HERE, "results.json")
    for p in parts:
        r = globals()[p]()
        res = json.load(open(path)) if os.path.isfile(path) else {}       # read again: another part may have run meanwhile
        res[p] = r
        json.dump(res, open(path, "w"), indent=1, default=str)
