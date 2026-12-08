"""The force field envff writes (library gaff2, in LAMMPS) against GAFF2 in OpenMM: tleap's prmtop of the same molecules
with the types and charges of the test files (the right answer), read by ParmEd.  Forces on every atom and the energy of
each kind of term, for every test structure.

    python forces.py TESTDIR WORK results/forces.json [--new]   (envff, the LAMMPS Python module, AmberTools, ParmEd, OpenMM)
    python forces.py --ff=gaff gaff/test WORK gaff/results/forces.json            (the library gaff)

- chains in vacuum: LAMMPS with system.data and the coefficients of system.settings, lj/cut/coul/cut 999 A and boundary
  f f f (no cutoff); OpenMM: no cutoff;
- amorphous cells and the epoxy network: the force field as written (lj/cut/coul/long 12 A, arithmetic mixing, special_bonds lj 0 0 0.5 coul 0 0
  1/1.2) with Ewald 1e-8 and without the tail correction; OpenMM: PME 1e-8, LJ cut at 12 A, no switching, no dispersion
  correction.
The energies of LAMMPS (ebond, eangle, edihed, eimp, and evdwl + ecoul + elong) are compared with those of the forces of
OpenMM (bonds, angles, torsions, nonbonded); the torsions of OpenMM are split into proper dihedrals and impropers with the
improper list of the prmtop.  Reference platform (double precision); flexible bonds.
tleap adds the term of a generic torsion row (X-b-c-X) to some copies of a torsion that has its own row with another
periodicity, and not to others (amber.tleap_extra).  envff writes the row of the torsion; so the forces are also compared
with OpenMM without these extra terms (tleap_extra in the output)."""
import glob
import json
import os
import sys

import numpy as np
import openmm as mm
from lammps import lammps
from openmm import unit

import envff

import amber
import polymers as P

T, W, OUT = amber.args()[:3]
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


def improper_energy(s, xyz, box=None):
    """the energy of the impropers of a ParmEd structure (kcal/mol): sum PK [1 + cos(n phi - phase)]; with a box, by the
    minimum image (a network has bonds through the boundary)"""
    mic = (lambda v: v) if box is None else (lambda v: v - np.asarray(box) * np.round(v / np.asarray(box)))  # noqa: E731
    e = 0.0
    for d in s.dihedrals:
        if not d.improper:
            continue
        a, b, c, x = (xyz[at.idx] for at in (d.atom1, d.atom2, d.atom3, d.atom4))
        b0, b1, b2 = mic(a - b), mic(c - b), mic(x - c)
        b1 = b1 / np.linalg.norm(b1)
        v, w = b0 - b0.dot(b1) * b1, b2 - b2.dot(b1) * b1
        phi = np.arctan2(np.cross(b1, v).dot(w), v.dot(w))
        for t in (d.type if isinstance(d.type, list) else [d.type]):
            e += t.phi_k * (1 + np.cos(t.per * phi - np.radians(t.phase)))
    return e


def openmm_run(s, xyz, box):
    """forces and energies of a ParmEd structure in OpenMM"""
    sysm = amber.system(s, box, pme_tol=1e-8)
    groups = {}
    for k, f in enumerate(sysm.getForces()):
        name = {mm.HarmonicBondForce: "bonds", mm.HarmonicAngleForce: "angles", mm.PeriodicTorsionForce: "torsions",
                mm.NonbondedForce: "nonbonded"}.get(type(f))
        f.setForceGroup(k)
        if name:
            groups[name] = k
    ctx = mm.Context(sysm, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
    if box is not None:
        ctx.setPeriodicBoxVectors(*(mm.Vec3(*(np.eye(3)[i] * box[i] * 0.1)) for i in range(3)))
    ctx.setPositions(xyz * 0.1)
    st = ctx.getState(getForces=True, getEnergy=True)
    e = {n: ctx.getState(getEnergy=True, groups={k}).getPotentialEnergy().value_in_unit(KCAL) for n, k in groups.items()}
    imp = improper_energy(s, xyz, box)
    e = dict(bonds=e.get("bonds", 0.0), angles=e.get("angles", 0.0), dihedrals=e.get("torsions", 0.0) - imp, impropers=imp,
             nonbonded=e.get("nonbonded", 0.0), total=st.getPotentialEnergy().value_in_unit(KCAL))
    return st.getForces(asNumpy=True).value_in_unit(KCAL_A), e


res = json.load(open(OUT)) if os.path.isfile(OUT) and "--new" in sys.argv else {}      # --new: only the structures not in OUT
for f in sorted(glob.glob(os.path.join(T, "*.extxyz"))):
    name = os.path.basename(f)[:-7]
    if name in res:
        continue
    mols, xyz, box, types, charges, _ = P.load(f)
    if box is not None and min(box) < 24.0:
        # OpenMM takes no cutoff above half the box, and the force field is written with 12 A (the epoxy network, 22.8 A)
        print(f"{name:18s} left out: its box ({min(box):.1f} A) is smaller than twice the cutoff of 12 A", flush=True)
        continue
    if box is None:
        s = envff.build(amber.FF, f, os.path.join(W, name), **quiet)
        S = s.commands()
        first = lambda l: l.split()[0]                                          # noqa: E731
        styles = [l for l in S if first(l) in ("bond_style", "angle_style", "dihedral_style", "improper_style",
                                               "special_bonds")]
        coeffs = [l for l in S if first(l).endswith("_coeff")]
        mix = [l for l in S if first(l) == "pair_modify"][0].replace(" tail yes", "")
        data = [l for l in S if first(l) == "read_data"]
        fl, el = lammps_run(s, ["units real", "atom_style full", "boundary f f f", "pair_style lj/cut/coul/cut 999.0", mix]
                            + styles + data + coeffs)
    else:
        s = envff.build(amber.FF, f, os.path.join(W, name), kspace="ewald 1.0e-8", **quiet)
        fl, el = lammps_run(s, [l.replace(" tail yes", "") for l in s.commands()])
    if json.load(open(f[:-7] + ".json")).get("network"):
        # the epoxy network, one molecule of 1,140 atoms: tleap with the frcmod of parmchk2 for the molecules of
        # epoxy.MODELS, which have every kind of atom of the network (parmchk2 on the network takes too long)
        import epoxy
        parts, off = [], 0
        for el, bonds in mols:
            parts.append(epoxy.prmtop(el, bonds, xyz[off:off + len(el)], types[off:off + len(el)],
                                      charges[off:off + len(el)]))
            off += len(el)
        ps = parts[0]
        for p in parts[1:]:
            ps = ps + p
        ps.coordinates = np.asarray(xyz)
        ps.box = [box[0], box[1], box[2], 90, 90, 90]
    else:
        ps = amber.structure(mols, xyz, types, charges, box)
    fo, eo = openmm_run(ps, xyz, box)
    assert fl.shape == fo.shape, name
    # without the generic torsion terms that tleap adds to some copies of a torsion with its own row (amber.tleap_extra)
    extra = amber.tleap_extra(ps, [os.path.join(amber.DIR, "frcmod.polymers")])
    if extra:
        kinds = sorted({"-".join(a.type for a in (d.atom1, d.atom2, d.atom3, d.atom4)) for d in extra})
        for d in extra:
            ps.dihedrals.remove(d)
        fo2, eo2 = openmm_run(ps, xyz, box)
        d2 = fl - fo2
    wrong = int((np.array(s.types) != np.array(types)).sum() + (np.abs(np.array(s.charges) - charges) > 1e-6).sum())
    d = fl - fo
    k = int(np.argmax(np.linalg.norm(d, axis=1)))
    res[name] = dict(atoms=len(fo), wrong_type_or_charge=wrong, rms_force=float(np.sqrt((fo ** 2).mean())),
                     rms_diff=float(np.sqrt((d ** 2).mean())), max_diff=float(np.abs(d).max()), max_diff_atom=k + 1,
                     max_diff_type=s.types[k], energy_lammps=el, energy_openmm=eo,
                     energy_diff={x: el[x] - eo[x] for x in el},
                     impropers_lammps=s.report["terms"]["impropers"], impropers_tleap=sum(x.improper for x in ps.dihedrals),
                     dihedrals_without_parameters=s.report.get("dihedrals_without_parameters"))
    if extra:
        res[name]["tleap_extra"] = dict(terms=len(extra), torsions=kinds, rms_diff=float(np.sqrt((d2 ** 2).mean())),
                                        max_diff=float(np.abs(d2).max()), energy_diff={x: el[x] - eo2[x] for x in el})
    os.makedirs(os.path.dirname(os.path.abspath(OUT)), exist_ok=True)
    json.dump(res, open(OUT, "w"), indent=1)
    r = res[name]
    print(f"{name:18s} {r['atoms']:6d} atoms  wrong {wrong}  RMS F {r['rms_force']:7.3f}  RMS dF {r['rms_diff']:.2e}  max dF "
          f"{r['max_diff']:.2e} ({s.types[k]})  dE " + " ".join(f"{x[:4]} {v:+.1e}" for x, v in r["energy_diff"].items())
          + (f"  | without {len(extra)} extra terms of tleap: RMS dF {r['tleap_extra']['rms_diff']:.2e} max dF "
             f"{r['tleap_extra']['max_diff']:.2e}" if extra else ""), flush=True)
os.makedirs(os.path.dirname(os.path.abspath(OUT)), exist_ok=True)
json.dump(res, open(OUT, "w"), indent=1)
