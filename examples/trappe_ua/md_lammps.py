"""NPT MD of a united-atom melt with envff's force field (library trappe_ua) in LAMMPS, run from Python with the LAMMPS
Python module, for the comparison with Foyer's TraPPE-UA in OpenMM (md_openmm.py): the same start (md_prepare.py), 413 K
and 1 bar.

    python md_lammps.py WORK PS P1 [P2 ...]      (envff, LAMMPS Python module) -> WORK/lammps_<p>/log.lammps, WORK/lammps_<p>.csv

envff writes the force field (system.data, system.settings: LJ cut at 14 A with the tail correction, arithmetic mixing, no
LJ within 3 bonds, harmonic bonds and angles, the TraPPE torsions as dihedral_style fourier).  The MD is written here:
velocities at 413 K, Nose-Hoover NPT (isotropic, 1 bar = 0.986923 atm; damping 100 fs and 1000 fs), 1 fs, no minimisation
(the start is minimised and equilibrated by md_prepare.py); the density every 100 steps, a frame every 10 ps."""
import os
import sys

import numpy as np
from lammps import lammps
from lammps.formats import LogFile

import envff

W, PS = os.path.abspath(sys.argv[1]), float(sys.argv[2])
for p in sys.argv[3:]:
    out = os.path.join(W, f"lammps_{p}")
    os.makedirs(out, exist_ok=True)
    s = envff.build("trappe_ua", os.path.join(W, f"start_{p}.extxyz"), out, log=lambda *a: None)
    log = os.path.join(out, "log.lammps")
    lmp = lammps(cmdargs=["-log", log, "-screen", "none"])
    lmp.commands_list(s.commands())                                   # the force field
    lmp.commands_string(f"""
        thermo_style custom step temp press pe ebond eangle edihed evdwl vol density
        thermo 100
        velocity all create 413 4928459 mom yes rot no dist gaussian
        timestep 1.0
        fix npt all npt temp 413 413 100 iso 0.986923 0.986923 1000
        dump d all custom 10000 {os.path.join(out, "traj.lammpstrj")} id mol type element x y z ix iy iz
        dump_modify d sort id element {" ".join(s.elements)}
        run {int(round(PS * 1000))}
        write_data {os.path.join(out, "final.data")}
    """)
    lmp.close()
    run = LogFile(log).runs[-1]
    rows = np.column_stack([np.array(run["Step"]) / 1000.0, run["Density"], run["Temp"]])
    np.savetxt(os.path.join(W, f"lammps_{p}.csv"), rows, delimiter=",", fmt=["%.1f", "%.5f", "%.1f"],
               header="time_ps,density,temperature", comments="")
    print(f"{p}: {len(rows)} thermo rows, last {rows[-1, 0]:g} ps, density {np.mean(rows[len(rows) // 5:, 1]):.4f} g/cm3",
          flush=True)
