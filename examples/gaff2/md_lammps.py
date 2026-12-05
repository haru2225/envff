"""NPT MD of polymer melts with envff's force field (library gaff2) in LAMMPS, and every frame typed again.

    python md_lammps.py WORK PS P1 [P2 ...]      (envff, the LAMMPS Python module, AmberTools, rdkit; PS: the length in ps)
        -> md/start_<p>.extxyz (+ .json), md/lammps_<p>.csv, results/md.json; WORK/lammps_<p>/ (log, frames)
    python md_lammps.py --ff=gaff WORK PS P1 [P2 ...]      (the library gaff: the files in gaff/)

1. The start: the PE, PP and PIB melts of ../oplsaa/md/start_<p>.extxyz (9 x C100, 6 x 50 and 6 x 40 repeat units,
   equilibrated with OPLS-AA at 413 K and 1 bar there), with their GAFF2 types (antechamber on each chain; every bond single)
   and the charges of the increments: md/start_<p>.extxyz.
2. envff.build(gaff2) on its elements, positions and box only, compared with 1.
3. LAMMPS with the files of envff (PPPM 1e-5, LJ cut at 12 A with the tail correction): minimisation, velocities at 413 K,
   Nose-Hoover NPT (isotropic, 1 atm; damping 100 fs and 1000 fs), 1 fs, PS ps; a frame every 10 ps.
4. Every frame typed again by envff from its elements, positions and box, and compared with the types and charges of the
   start.
The density is the mean of the second half of the run, with the standard error of 5 blocks.  When WORK/lammps_<p>/final.data
exists, the MD has already run: it is not run again, and steps 2 to 4 take its log.lammps and traj.lammpstrj as they are."""
import json
import os
import tempfile

import ase.io
import numpy as np
from ase import Atoms
from lammps import lammps
from lammps.formats import LogFile

import envff

import amber
import polymers as P

HERE = os.path.dirname(os.path.abspath(__file__))
ARGS = amber.args()
W, PS = os.path.abspath(ARGS[0]), float(ARGS[1])
FF, DIR = amber.FF, amber.DIR
FETTERS = {"PE": 0.785, "PP": 0.791, "PIB": 0.849}      # g/cm3 at 413 K: Fetters et al., Macromolecules 27, 4639 (1994)
quiet = lambda *a: None                                 # noqa: E731


def start(p):
    """the melt of ../oplsaa/md with its GAFF2 types and charges -> md/start_<p>.extxyz"""
    out = os.path.join(DIR, "md", f"start_{p}.extxyz")
    if os.path.isfile(out):
        return out
    src = os.path.join(HERE, "..", "oplsaa", "md", f"start_{p}.extxyz")
    d = json.load(open(src[:-7] + ".json"))
    at = ase.io.read(src)
    mols = [(m["elements"].split(), list(zip(m["bonds"][::2], m["bonds"][1::2]))) for m in d["molecules"]]
    types, charges, off = [], [], 0
    for el, bonds in mols:
        t = amber.types_of(el, bonds, at.positions[off:off + len(el)])
        types += t
        charges += list(amber.bci_charges(t, bonds))
        off += len(el)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    P.save(out, mols, at.positions, types, charges, box=np.diag(at.cell)[:3],
           comment=f"{p} melt of examples/oplsaa/md (413 K) with {FF} types and charges", smiles=d.get("smiles"))
    return out


def run_md(s, out, log):
    """3. minimisation and NPT MD in LAMMPS with the files of envff (s: envff.build) -> out/log.lammps, traj.lammpstrj,
    final.data"""
    lmp = lammps(cmdargs=["-log", log, "-screen", "none"])
    lmp.commands_list(s.commands())
    lmp.commands_string(f"""
        thermo_style custom step temp press pe ebond eangle edihed eimp evdwl ecoul elong vol density
        thermo 1000
        minimize 1.0e-6 1.0e-6 1000 10000
        reset_timestep 0
        thermo 100
        velocity all create 413 4928459 mom yes rot no dist gaussian
        timestep 1.0
        fix npt all npt temp 413 413 100 iso 1.0 1.0 1000
        dump d all custom 10000 {os.path.join(out, "traj.lammpstrj")} id element x y z
        dump_modify d sort id element {" ".join(s.elements)}
        run {int(round(PS * 1000))}
        write_data {os.path.join(out, "final.data")}
    """)
    lmp.close()


RES = os.path.join(DIR, "results", "md.json")
res = json.load(open(RES)) if os.path.isfile(RES) else {}
for p in ARGS[2:]:
    f = start(p)
    mols, xyz, box, T0, Q0, _ = P.load(f)
    out = os.path.join(W, f"lammps_{p}")
    os.makedirs(out, exist_ok=True)
    s = envff.build(FF, f, out, log=quiet)
    wrong_start = int((np.array(s.types) != np.array(T0)).sum() + (np.abs(np.array(s.charges) - Q0) > 1e-6).sum())
    log = os.path.join(out, "log.lammps")
    if not os.path.isfile(os.path.join(out, "final.data")):       # an MD that has run: its log and frames as they are
        run_md(s, out, log)
    run = LogFile(log).runs[-1]
    rows = np.column_stack([np.array(run["Step"]) / 1000.0, run["Density"], run["Temp"]])
    os.makedirs(os.path.join(DIR, "md"), exist_ok=True)
    np.savetxt(os.path.join(DIR, "md", f"lammps_{p}.csv"), rows, delimiter=",", fmt=["%.1f", "%.5f", "%.1f"],
               header="time_ps,density,temperature", comments="")
    late = rows[rows[:, 0] > PS / 2]
    blocks = np.array_split(late[:, 1], 5)
    # 4. the frames typed again
    frames = ase.io.read(os.path.join(out, "traj.lammpstrj"), index=":", format="lammps-dump-text")
    per = []
    for k, fr in enumerate(frames):
        at = Atoms(fr.get_chemical_symbols(), positions=fr.positions, cell=fr.cell, pbc=True)
        assert at.get_chemical_symbols() == [e for el, _ in mols for e in el]
        with tempfile.TemporaryDirectory(dir=W) as d:
            try:
                sf = envff.build(FF, at, d, log=quiet)
            except envff.TypingError as e:
                per.append(dict(frame=k, stopped=str(e)[:300]))
                continue
            wrong = int((np.array(sf.types) != np.array(T0)).sum() + (np.abs(np.array(sf.charges) - Q0) > 1e-6).sum())
            per.append(dict(frame=k, wrong=wrong, min_similarity=round(sf.report["min_similarity_soap"], 4)))
    res[p] = dict(atoms=len(T0), chains=len(mols), wrong_start=wrong_start, ps=PS,
                  density=round(float(late[:, 1].mean()), 4),
                  stderr=round(float(np.std([b.mean() for b in blocks], ddof=1) / np.sqrt(len(blocks))), 4),
                  temperature=round(float(late[:, 2].mean()), 1), fetters_1994=FETTERS.get(p),
                  frames=len(frames), frames_typed=sum("wrong" in x for x in per),
                  frames_wrong=sum(x.get("wrong", 0) for x in per),
                  min_similarity=min((x["min_similarity"] for x in per if "min_similarity" in x), default=None),
                  per_frame=per)
    print(p, json.dumps({k: v for k, v in res[p].items() if k != "per_frame"}), flush=True)
    os.makedirs(os.path.dirname(RES), exist_ok=True)
    res = {**(json.load(open(RES)) if os.path.isfile(RES) else {}), p: res[p]}       # another run may have written too
    json.dump(res, open(RES, "w"), indent=1)
