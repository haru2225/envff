"""The force field envff writes (library amber14sb, in LAMMPS) against ff14SB in OpenMM from tleap's prmtop of the same
structure: the force on every atom and the energy of each kind of term.

    python forces.py LEAP WORK results/forces.json [NAME ...]   (envff, the LAMMPS Python module, OpenMM, ParmEd)
        LEAP: the WORK folder of make_refs.py (LEAP/test/<name>.prmtop; the MD frames use 1UBQ_md.prmtop)

- in vacuum: LAMMPS with system.data and the coefficients of system.settings, lj/cut/coul/cut 999 A and boundary f f f
  (no cutoff); OpenMM: no cutoff;
- ubiquitin in water: the force field as written (lj/cut/coul/long 10 A, arithmetic mixing, special_bonds amber) with
  PPPM 1e-6; OpenMM: PME 1e-6, LJ cut at 10 A, no switching, no dispersion correction.  The water of the file is at the
  geometry of TIP3P (to 1e-10 A), so its bonds and angle carry no energy and no force in LAMMPS; OpenMM leaves them out
  (rigidWater; tleap's flexible water has an H-H bond of 1.5136 A in place of the angle, not quite the same geometry).
The torsions of OpenMM are split into proper dihedrals and impropers with the improper list of the prmtop.  Reference
platform (double precision) in vacuum; in water the CPU platform, which has no double-precision mode."""
import glob
import json
import os
import sys

import ase.io
import numpy as np
import openmm as mm
import parmed
from lammps import lammps
from openmm import app, unit

import envff

HERE = os.path.dirname(os.path.abspath(__file__))
LEAP, W, OUT = (os.path.abspath(x) for x in sys.argv[1:4])
ONLY = sys.argv[4:]
KCAL_A = unit.kilocalorie_per_mole / unit.angstrom
KCAL = unit.kilocalorie_per_mole
quiet = dict(log=lambda *a: None)


def lammps_run(s, commands):
    """the forces (in the order of the atom ids) and the energies after run 0"""
    lmp = lammps(cmdargs=["-log", os.path.join(s.out_dir, "log.forces"), "-screen", "none"])
    lmp.commands_list(commands + ["thermo_style custom step pe ebond eangle edihed eimp evdwl ecoul elong",
                                  "thermo_modify format float %.8f", "run 0"])
    e = {k: lmp.get_thermo(k) for k in ("pe", "ebond", "eangle", "edihed", "eimp", "evdwl", "ecoul", "elong")}
    n = lmp.extract_global("nlocal")
    ids = np.array(lmp.numpy.extract_atom("id"))[:n].copy()
    f = np.array(lmp.numpy.extract_atom("f"))[:n].copy()
    lmp.close()
    return f[np.argsort(ids)], dict(bonds=e["ebond"], angles=e["eangle"], dihedrals=e["edihed"], impropers=e["eimp"],
                                    nonbonded=e["evdwl"] + e["ecoul"] + e["elong"], total=e["pe"])


def improper_energy(ps, xyz):
    """the energy of the impropers of the prmtop (kcal/mol): sum PK [1 + cos(n phi - phase)]"""
    e = 0.0
    for d in ps.dihedrals:
        if not d.improper:
            continue
        a, b, c, x = (xyz[at.idx] for at in (d.atom1, d.atom2, d.atom3, d.atom4))
        b0, b1, b2 = a - b, c - b, x - c
        b1 = b1 / np.linalg.norm(b1)
        v, w = b0 - b0.dot(b1) * b1, b2 - b2.dot(b1) * b1
        phi = np.arctan2(np.cross(b1, v).dot(w), v.dot(w))
        e += d.type.phi_k * (1 + np.cos(d.type.per * phi - np.radians(d.type.phase)))
    return e


def openmm_run(prmtop, xyz, box):
    """forces and energies from tleap's prmtop in OpenMM"""
    prm = app.AmberPrmtopFile(prmtop)
    if box is None:
        sysm = prm.createSystem(nonbondedMethod=app.NoCutoff, constraints=None, rigidWater=False, removeCMMotion=False)
        plat, props = mm.Platform.getPlatformByName("Reference"), {}
    else:
        sysm = prm.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=1.0 * unit.nanometer, ewaldErrorTolerance=1e-6,
                                constraints=None, rigidWater=True, removeCMMotion=False)
        plat, props = mm.Platform.getPlatformByName("CPU"), {"Precision": "double", "Threads": "2"} \
            if "Precision" in mm.Platform.getPlatformByName("CPU").getPropertyNames() else {"Threads": "2"}
    groups = {}
    for k, f in enumerate(sysm.getForces()):
        if isinstance(f, mm.NonbondedForce):
            f.setUseDispersionCorrection(False)
        name = {mm.HarmonicBondForce: "bonds", mm.HarmonicAngleForce: "angles", mm.PeriodicTorsionForce: "torsions",
                mm.NonbondedForce: "nonbonded"}.get(type(f))
        f.setForceGroup(k)
        if name:
            groups[name] = k
    ctx = mm.Context(sysm, mm.VerletIntegrator(0.001), plat, props)
    if box is not None:
        ctx.setPeriodicBoxVectors(*(mm.Vec3(*(np.eye(3)[i] * box[i] * 0.1)) for i in range(3)))
    ctx.setPositions(xyz * 0.1)
    st = ctx.getState(getForces=True, getEnergy=True)
    e = {n: ctx.getState(getEnergy=True, groups={k}).getPotentialEnergy().value_in_unit(KCAL) for n, k in groups.items()}
    imp = improper_energy(parmed.load_file(prmtop), xyz)
    e = dict(bonds=e.get("bonds", 0.0), angles=e.get("angles", 0.0), dihedrals=e.get("torsions", 0.0) - imp, impropers=imp,
             nonbonded=e.get("nonbonded", 0.0), total=st.getPotentialEnergy().value_in_unit(KCAL))
    return st.getForces(asNumpy=True).value_in_unit(KCAL_A), e


res = json.load(open(OUT)) if os.path.isfile(OUT) else {}
for f in sorted(glob.glob(os.path.join(HERE, "test", "*.extxyz"))):
    name = os.path.basename(f)[:-7]
    if ONLY and name not in ONLY:
        continue
    ref = ase.io.read(f)
    xyz = ref.positions.copy()
    box = np.diag(ref.cell)[:3].copy() if ref.pbc.any() else None
    at = ref.copy()
    for k in list(at.arrays):
        if k not in ("numbers", "positions"):
            del at.arrays[k]
    if box is None:
        s = envff.build("amber14sb", at, os.path.join(W, name), **quiet)
        S = s.commands()
        first = lambda l: l.split()[0]                                          # noqa: E731
        keep = [l for l in S if first(l) in ("bond_style", "angle_style", "dihedral_style", "improper_style", "special_bonds",
                                             "pair_modify", "read_data") or first(l).endswith("_coeff")]
        fl, el = lammps_run(s, ["units real", "atom_style full", "boundary f f f", "pair_style lj/cut/coul/cut 999.0"] + keep)
    else:
        s = envff.build("amber14sb", at, os.path.join(W, name), kspace="pppm 1.0e-6", **quiet)
        fl, el = lammps_run(s, [l for l in s.commands() if not l.startswith("fix") and not l.startswith("unfix")])
    prmtop = os.path.join(LEAP, "test", ("1UBQ_md" if name.startswith("1UBQ_md300K") else name) + ".prmtop")
    fo, eo = openmm_run(prmtop, xyz, box)
    wrong = int((np.array(s.types) != ref.arrays["fftype"]).sum() + (np.abs(np.array(s.charges) - ref.arrays["ffcharge"])
                                                                      > 1e-6).sum())
    d = fl - fo
    k = int(np.argmax(np.linalg.norm(d, axis=1)))
    nimp = sum(x.improper for x in parmed.load_file(prmtop).dihedrals if x.type.phi_k != 0.0)
    res[name] = dict(atoms=len(fo), wrong_type_or_charge=wrong, rms_force=float(np.sqrt((fo ** 2).mean())),
                     rms_diff=float(np.sqrt((d ** 2).mean())), max_diff=float(np.abs(d).max()), max_diff_atom=k + 1,
                     max_diff_type=s.types[k], energy_lammps=el, energy_openmm=eo, energy_diff={x: el[x] - eo[x] for x in el},
                     impropers_lammps=s.report["terms"]["impropers"], impropers_tleap=nimp,
                     dihedrals_without_parameters=s.report.get("dihedrals_without_parameters"))
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    json.dump(res, open(OUT, "w"), indent=1)
    r = res[name]
    print(f"{name:22s} {r['atoms']:6d} atoms  wrong {wrong}  RMS F {r['rms_force']:7.3f}  RMS dF {r['rms_diff']:.2e}  max dF "
          f"{r['max_diff']:.2e} ({r['max_diff_type']})  dE " + " ".join(f"{x[:4]} {v:+.1e}" for x, v in r["energy_diff"].items())
          + f"  impropers {r['impropers_lammps']}/{nimp}", flush=True)
