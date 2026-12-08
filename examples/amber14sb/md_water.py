"""Ubiquitin in TIP3P with 0.15 M NaCl (test/1UBQ_water.extxyz) in LAMMPS with the force field envff writes (library
amber14sb): minimisation, then NVT at 300 K, and every frame typed again from its elements, positions and box.

    python md_water.py WORK PS results/md_water.json      (envff, the LAMMPS Python module)

The force field is the one of system.settings: lj/cut/coul/long 10 A, PPPM 1e-5, special_bonds amber, rigid TIP3P water
(SHAKE), 1 fs.  Minimisation (energy tolerance 1e-4, at most 1000 iterations), velocities at 300 K, Nose-Hoover NVT
(damping 100 fs), a frame every 0.5 ps."""
import json
import os
import sys
import time

import ase.io
import numpy as np
from ase import Atoms
from lammps import lammps
from lammps.formats import LogFile

import envff

HERE = os.path.dirname(os.path.abspath(__file__))
W, PS, OUT = os.path.abspath(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
quiet = lambda *a: None                                                             # noqa: E731
ref = ase.io.read(os.path.join(HERE, "test", "1UBQ_water.extxyz"))
T0, Q0 = ref.arrays["fftype"], ref.arrays["ffcharge"]
at = Atoms(ref.get_chemical_symbols(), positions=ref.positions, cell=ref.cell, pbc=True)
out = os.path.join(W, "md_water")
t0 = time.time()
s = envff.build("amber14sb", at, out, log=quiet)
wrong_start = int((np.array(s.types) != T0).sum() + (np.abs(np.array(s.charges) - Q0) > 1e-6).sum())
log = os.path.join(out, "log.lammps")
lmp = lammps(cmdargs=["-log", log, "-screen", "none"])
lmp.commands_list(s.commands())
every = int(round(500))
lmp.commands_string(f"""
    thermo_style custom step temp press pe ebond eangle edihed eimp evdwl ecoul elong
    thermo 100
    min_style cg
    minimize 1.0e-4 1.0e-6 1000 10000
    reset_timestep 0
    velocity all create 300 4928459 mom yes rot yes dist gaussian
    fix nvt all nvt temp 300 300 100
    dump d all custom {every} {os.path.join(out, "traj.lammpstrj")} id element x y z
    dump_modify d sort id element {" ".join(s.elements)}
    run {int(round(PS * 1000))}
    write_data {os.path.join(out, "final.data")}
""")
lmp.close()
runs = LogFile(log).runs
mini, nvt = runs[0], runs[-1]
frames = ase.io.read(os.path.join(out, "traj.lammpstrj"), index=":", format="lammps-dump-text")
per = []
for k, fr in enumerate(frames):
    a = Atoms(fr.get_chemical_symbols(), positions=fr.positions, cell=fr.cell, pbc=True)
    assert a.get_chemical_symbols() == ref.get_chemical_symbols()
    try:
        sf = envff.build("amber14sb", a, os.path.join(W, "md_water_frame"), log=quiet)
    except envff.TypingError as e:
        per.append(dict(frame=k, ps=k * every / 1000, stopped=str(e)[:300]))
        continue
    wrong = int((np.array(sf.types) != T0).sum() + (np.abs(np.array(sf.charges) - Q0) > 1e-6).sum())
    per.append(dict(frame=k, ps=k * every / 1000, wrong=wrong, min_similarity_soap=round(sf.report["min_similarity_soap"], 4),
                    min_similarity_fragment=round(sf.report["min_similarity_fragment"], 6)))
    print(per[-1], flush=True)
temp = np.array(nvt["Temp"])
res = dict(atoms=len(ref), wrong_start=wrong_start, minimisation=dict(steps=int(mini["Step"][-1]), pe_start=mini["PotEng"][0],
                                                                    pe_end=mini["PotEng"][-1]),
           nvt_ps=PS, temperature_last_half=round(float(temp[len(temp) // 2:].mean()), 1),
           frames=len(per), frames_typed=sum("wrong" in x for x in per), wrong=sum(x.get("wrong", 0) for x in per),
           per_frame=per, rigid=s.report["rigid"], seconds=round(time.time() - t0))
os.makedirs(os.path.dirname(os.path.abspath(OUT)), exist_ok=True)
json.dump(res, open(OUT, "w"), indent=1)
print({k: v for k, v in res.items() if k != "per_frame"})
