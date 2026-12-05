"""ClayFF minerals beyond the 11 layered minerals: type them with the bundled clayff library and compare with the right answer
(the ClayFF types of the bond-graph rule and the charges of Table 1, envff_cui.core.clayff_answer).

  crystals   18 structures that are not references of clayff: gibbsite and two other Al(OH)3 polymorphs, quartz,
             cristobalite, dickite and another kaolin-group stacking, micas (paragonite, muscovite, margarite, phlogopite),
             talc, brucite, lizardite 1T and 2H from the Materials Project, and a smectite with Al3Fe in the octahedral
             sheet from ClayCode: their supercells
  stops      a structure with an environment that no reference has (Mg in the Fe sheet of a nontronite): the build stops
  md         the 7 minerals added as references (boehmite, diaspore, corundum, goethite, hematite, nontronite, the Al2Fe2
             smectite), gibbsite and quartz: the cell and atoms relaxed with envff's force field, 2 ps NVT and 10 ps NPT
             at 300 K and 1 atm (LAMMPS, Ewald 1e-4), the frames every 2 ps of the NPT typed again from their elements,
             positions and cell
  interface  the basal slab of gibbsite (not a reference) with water (packmol), typed and minimised

    python run.py [part ...] [--only=name,...]
        envff, packmol, pymatgen (the slab), and the LAMMPS Python module or LMP=/path/to/lmp; --only: these minerals of md
        -> <part>/<name>/ (the files envff writes; in.md, log.md, final.data of the MD), results.json"""
import glob
import json
import os
import shutil
import sys

import ase.io
import numpy as np

import envff
from envff_cui import core, surfaces, water

from make_refs import REFERENCES
from minerals import HERE, answer, structure, supercell

sys.path.insert(0, os.path.join(HERE, ".."))
import clay_md  # noqa: E402  (examples/clay_md.py: the LAMMPS commands of the clay examples)

CRYSTALS = ["gibbsite", "AlOH3_mp-626470", "AlOH3_mp-37836", "quartz", "cristobalite", "dickite", "Al2Si2O5OH4_mp-698132",
            "paragonite_mp-1220920", "paragonite_mp-1198448", "muscovite_mp-1223717", "muscovite_mp-1200795", "margarite",
            "phlogopite_mp-1223564", "talc_mp-696497", "brucite_mp-30247", "lizardite_1T", "lizardite_2H", "smectite_Fe1"]
STOPS = ["nontronite_Mg"]
MD = REFERENCES + ["gibbsite", "quartz"]
EWALD = "kspace_style ewald 1.0e-4"          # Ewald instead of PPPM (the Homebrew LAMMPS stops when PPPM is set up twice)
FRAMES, FRAME_PS, TIMESTEP = 5, 2.0, 0.5
quiet = lambda *a: None                      # noqa: E731
ONLY = None                                  # --only=a,b: only these minerals of md (the others of results.json are kept)


def check(at, out):
    """type `at` with clayff into `out` and compare with the right answer"""
    s = envff.build("clayff", at, out, log=quiet)
    t0, q0 = answer(at)
    return dict(atoms=len(at), types={x: int(n) for x, n in zip(*np.unique(t0, return_counts=True))},
                **core.score(s.types, s.charges, t0, q0), min_similarity=round(s.report["min_similarity_soap"], 4),
                charge_sum=round(s.report["charge_sum"], 4))


def crystals():
    res = {}
    for name in CRYSTALS:
        at0 = structure(name)
        res[name] = dict(source=at0.info.get("source"), **check(supercell(at0), os.path.join(HERE, "crystals", name)))
        print(name, res[name], flush=True)
    return res


def stops():
    res = {}
    for name in STOPS:
        at0 = structure(name)
        try:
            envff.build("clayff", supercell(at0), os.path.join(HERE, "stops", name), log=quiet)
            res[name] = dict(source=at0.info.get("source"), stopped=False)
        except envff.TypingError as e:
            res[name] = dict(source=at0.info.get("source"), stopped=True, message=str(e)[:400])
        shutil.rmtree(os.path.join(HERE, "stops", name), ignore_errors=True)
        print(name, res[name], flush=True)
    return res


def _numbers(line, n):
    """True for a thermo line: n numbers"""
    f = line.split()
    try:
        return len(f) == n and all(float(x) == float(x) for x in f)
    except ValueError:
        return False


def md_commands(d):
    """the cell relaxed with the atoms first (the structures are DFT cells, not ClayFF's), then 2 ps NVT and 10 ps NPT
    (1 atm, the full cell) at 300 K, a frame every 2 ps"""
    steps = int(round(FRAME_PS * 1000 / TIMESTEP))
    L = [EWALD, "change_box all triclinic"] + clay_md.thermo(1000)
    L += ["fix relax all box/relax tri 1.0 vmax 0.001", "min_style cg", "minimize 1.0e-6 1.0e-6 5000 50000", "unfix relax"]
    L += ["reset_timestep 0", f"velocity all create 300 {clay_md.SEED} mom yes rot no dist gaussian", f"timestep {TIMESTEP}",
          "fix md all nvt temp 300 300 100.0", f"run {steps}", "unfix md",
          "fix md all npt temp 300 300 100.0 tri 1.0 1.0 1000.0"]
    for k in range(1, FRAMES + 1):
        L += [f"run {steps}", f"write_data {os.path.join(d, 'frames', f'frame_{k}.data')}"]
    return L + [f"write_data {os.path.join(d, 'final.data')}"]


def md():
    res = {}
    for name in ONLY or MD:
        d = os.path.join(HERE, "md", name)
        at0 = structure(name)
        at = supercell(at0)
        s = envff.build("clayff", at, d, log=quiet)
        os.makedirs(os.path.join(d, "frames"), exist_ok=True)
        log = open(clay_md.run(s, md_commands(d), "in.md", "log.md")).read()
        thermo = [list(map(float, l.split())) for l in log.splitlines() if _numbers(l, 11)]
        npt = thermo[-(FRAMES * int(FRAME_PS * 1000 / TIMESTEP) // 1000 + 1):]       # the thermo lines of the NPT
        # the right answer of a frame: the types and charges of the start (the atoms keep what they are in MD; the bond-graph
        # rule would count an octahedral Al-O stretched beyond its 2.2 A cut-off as broken)
        t_start, q_start = answer(at)
        wrong, n, sims, stopped = {}, 0, [], []
        for k in range(1, FRAMES + 1):
            fr, _, _ = core.read_lammps_data(os.path.join(d, "frames", f"frame_{k}.data"))
            try:
                sf = envff.build("clayff", fr, os.path.join(d, "frames", f"typed_{k}"), log=quiet)
            except envff.TypingError as e:
                stopped.append(f"frame {k}: {str(e)[:300]}")
                continue
            r = core.score(sf.types, sf.charges, t_start, q_start)
            n += len(fr)
            sims.append(round(sf.report["min_similarity_soap"], 4))
            for key, v in r["kinds"].items():
                wrong[key] = wrong.get(key, 0) + v
        shutil.rmtree(os.path.join(d, "frames"))
        rho0 = float(at.get_masses().sum() / at.get_volume() * 1.66053907)
        res[name] = dict(source=at0.info.get("source"), atoms=len(s.types), frames=FRAMES, atoms_typed=n,
                         wrong=sum(wrong.values()), kinds=wrong, min_similarity=min(sims) if sims else None,
                         frames_stopped=stopped,
                         mean_temperature_npt=round(float(np.mean([t[1] for t in npt])), 1),
                         density_dft=round(rho0, 3), density_npt=round(float(np.mean([t[7] for t in npt])), 3))
        print(name, res[name], flush=True)
    return res


def interface():
    """the basal slab of gibbsite (the face that cuts no Al-O bond) with water at 1 g/cm3 above it"""
    d = os.path.join(HERE, "interface", "gibbsite_water")
    f = os.path.join(d, "structure.extxyz")
    if not os.path.isfile(f):
        bulk = supercell(structure("gibbsite"))
        t, _ = answer(bulk)
        for m in ((0, 0, 1), (1, 0, 0), (0, 1, 0)):
            try:
                slab, typ, info = surfaces.make_slab(bulk, list(t), m, min_thickness=12.0, vacuum=25.0)
                break
            except ValueError:
                continue
        gap = water.gaps(slab, min_gap=8.0, density=1.0)[0]
        st, rep = water.add_water(slab, [(gap, gap["n_water"])], log=quiet)
        os.makedirs(d, exist_ok=True)
        st.info.update(face=str(info["miller"]), slab_atoms=len(slab), packmol_converged=bool(rep[0]["converged"]),
                       nearest_atom=float(rep[0]["min_distance"]))
        ase.io.write(f, st, format="extxyz")
    st = ase.io.read(f)
    r = check(st, d)
    s = envff.System(d)
    L = open(clay_md.run(s, [EWALD] + clay_md.minimize(), "in.min", "log.min")).read().splitlines()
    res = dict(face=st.info.get("face"), slab_atoms=int(st.info.get("slab_atoms")),
               water=int((np.array(st.get_chemical_symbols()) == "O").sum()
                         - (np.array(st.get_chemical_symbols())[: st.info.get("slab_atoms")] == "O").sum()),
               packmol_converged=st.info.get("packmol_converged"), **r,
               minimization=[l.split("=")[1].strip() for l in L if "Stopping criterion" in l])
    print("gibbsite_water", res, flush=True)
    return {"gibbsite_water": res}


if __name__ == "__main__":
    only = [a.split("=", 1)[1].split(",") for a in sys.argv[1:] if a.startswith("--only=")]
    ONLY = only[0] if only else None
    parts = [a for a in sys.argv[1:] if not a.startswith("--")] or ["crystals", "stops", "md", "interface"]
    path = os.path.join(HERE, "results.json")
    for p in parts:
        r = globals()[p]()
        res = json.load(open(path)) if os.path.isfile(path) else {}       # read again: another part may have run meanwhile
        res[p] = dict(res.get(p, {}), **r) if ONLY else r
        json.dump(res, open(path, "w"), indent=1, default=str)
    for f in glob.glob(os.path.join(HERE, "**", "*.lammpstrj"), recursive=True):
        os.remove(f)
