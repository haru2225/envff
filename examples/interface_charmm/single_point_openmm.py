"""Check the force field that envff writes with interface_charmm against IFF's own files: the same structure in OpenMM,
built by ParmEd from the .psf of the IFF model (its types, charges, bonds, angles, dihedrals and impropers) and from
charmm27_interface_v1_5.prm.  The energy of each term and the forces are compared with those of LAMMPS from envff's files
(run.py lammps).  Both: LJ cut at 12 A without switching or tail correction, Ewald sums of 1e-6, the water flexible.

    python run.py lammps                 # LAMMPS (envff venv)
    python single_point_openmm.py        # OpenMM (an environment with ParmEd, OpenMM and ase)
        -> results.json: single_point"""
import json
import os

import numpy as np
import openmm
import parmed as pmd
from openmm import app, unit

import iff

OUT = os.path.join(iff.HERE, "out")

PRM = os.path.join(iff.DOWNLOAD, os.path.basename(iff.PRM))
KJ = 4.184                                 # kJ per kcal
GROUPS = {"HarmonicBondForce": "bonds", "HarmonicAngleForce": "angles", "PeriodicTorsionForce": "dihedrals",
          "CustomTorsionForce": "impropers", "NonbondedForce": "nonbonded"}


def water_structure(st, start):
    """ParmEd atoms, bonds and angles of the water (TIP3P of CHARMM: OT, HT and the H-H bond of its .psf) and of the ions
    added to an IFF model, in the order of the structure from `start` on"""
    w = pmd.Structure()
    el = st.get_chemical_symbols()
    i = start
    while i < len(st):
        if el[i] == "O":
            if el[i + 1:i + 3] != ["H", "H"] or max(st.get_distance(i, i + k, mic=True) for k in (1, 2)) > 1.1:
                raise ValueError(f"atom {i + 1}: not an O H H water")
            o, h1, h2 = (pmd.Atom(name=n, type=t, charge=q, mass=m, atomic_number=z)
                         for n, t, q, m, z in (("OH2", "OT", -0.834, 15.9994, 8), ("H1", "HT", 0.417, 1.008, 1),
                                               ("H2", "HT", 0.417, 1.008, 1)))
            for a in (o, h1, h2):
                w.add_atom(a, "TIP3", i)
            w.bonds += [pmd.Bond(o, h1), pmd.Bond(o, h2), pmd.Bond(h1, h2)]
            w.angles.append(pmd.Angle(h1, o, h2))
            i += 3
        else:
            t, q, m, z = {"Na": ("NA+", 1.0, 22.9898, 11), "Cl": ("CLA", -1.0, 35.45, 17)}[el[i]]
            w.add_atom(pmd.Atom(name=t, type=t, charge=q, mass=m, atomic_number=z), "ION", i)
            i += 1
    return w


def openmm_terms(psf, params, xyz, cell):
    """energy of each force (kcal/mol), the nonbonded part split into LJ and Coulomb, and the forces (kcal/mol/A)"""
    psf.box = list(cell) + [90.0, 90.0, 90.0]
    system = psf.createSystem(params, nonbondedMethod=app.PME, nonbondedCutoff=12.0 * unit.angstrom,
                              switchDistance=0.0 * unit.angstrom, ewaldErrorTolerance=1.0e-6, constraints=None,
                              rigidWater=False)
    names = {}
    for k, f in enumerate(system.getForces()):
        f.setForceGroup(k)
        if hasattr(f, "setUsesPeriodicBoundaryConditions"):     # the silica network is bonded across the cell
            f.setUsesPeriodicBoundaryConditions(True)
        names[k] = GROUPS.get(type(f).__name__, type(f).__name__)
        if isinstance(f, openmm.NonbondedForce):
            f.setUseDispersionCorrection(False)
            f.setUseSwitchingFunction(False)
            f.setExceptionsUsePeriodicBoundaryConditions(True)  # excluded pairs across the cell too
            nb = f
    integ = openmm.VerletIntegrator(1.0 * unit.femtosecond)
    ctx = openmm.Context(system, integ, openmm.Platform.getPlatformByName("CPU"))
    ctx.setPositions(xyz * unit.angstrom)

    def energies():
        out = {}
        for k, n in names.items():
            e = ctx.getState(getEnergy=True, groups={k}).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole) / KJ
            out[n] = out.get(n, 0.0) + e
        return out

    e = energies()
    F = ctx.getState(getForces=True).getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.angstrom) / KJ
    # LJ alone (charges off) and Coulomb alone (LJ off)
    keep = [nb.getParticleParameters(i) for i in range(nb.getNumParticles())]
    keepx = [nb.getExceptionParameters(i) for i in range(nb.getNumExceptions())]
    for i, (q, s, eps) in enumerate(keep):
        nb.setParticleParameters(i, 0.0, s, eps)
    for i, (a, b, qq, s, eps) in enumerate(keepx):
        nb.setExceptionParameters(i, a, b, 0.0, s, eps)
    nb.updateParametersInContext(ctx)
    e["lj"] = energies()["nonbonded"]
    e["coulomb"] = e["nonbonded"] - e["lj"]
    return e, F


def lammps_forces(d):
    L = open(os.path.join(d, "forces.dump")).read().splitlines()
    k = next(i for i, l in enumerate(L) if l.startswith("ITEM: ATOMS"))
    rows = sorted((int(l.split()[0]), [float(x) for x in l.split()[1:4]]) for l in L[k + 1:])
    return np.array([r for _, r in rows])


def compare(name, lmp, d, psf, params, xyz, cell):
    e, F = openmm_terms(psf, params, xyz, cell)
    el = lmp["energies"]
    Fl = lammps_forces(d)
    pairs = {"bonds": (el["ebond"], e.get("bonds", 0.0)), "angles": (el["eangle"], e.get("angles", 0.0)),
             "dihedrals": (el["edihed"], e.get("dihedrals", 0.0)), "impropers": (el["eimp"], e.get("impropers", 0.0)),
             "lj": (el["evdwl"], e["lj"]), "coulomb": (el["ecoul"] + el["elong"], e["coulomb"]),
             "total": (el["pe"], sum(v for k, v in e.items() if k not in ("lj", "coulomb")))}
    dF = np.linalg.norm(Fl - F, axis=1)
    out = dict(model=name, atoms=len(xyz),
               energies={k: dict(lammps=round(a, 4), openmm=round(b, 4), difference=round(a - b, 4)) for k, (a, b) in pairs.items()},
               forces=dict(rms_lammps=round(float(np.sqrt((Fl ** 2).sum(1).mean())), 4),
                           rms_difference=round(float(np.sqrt((dF ** 2).mean())), 5), max_difference=round(float(dF.max()), 5)))
    print(json.dumps(out, indent=1), flush=True)
    return out


# the masses of the types (a .prm has none; CHARMM reads them from a topology file): IFF's .psf, CHARMM 27 for the water
MASSES = [("SC4", 28.086, "SI"), ("OC23", 15.9994, "O"), ("OC24", 15.9994, "O"), ("HOY", 1.008, "H"), ("NA+", 22.9898, "NA"),
          ("OT", 15.9994, "O"), ("HT", 1.008, "H"), ("CLA", 35.45, "CL")]


def nonbonded_types(path):
    """the type names of the NONBONDED section of a CHARMM .prm"""
    out, sec = [], False
    for raw in open(path, errors="replace"):
        w = raw.split("!")[0].split()
        if not w:
            continue
        if w[0].upper() in ("NONBONDED", "NBFIX", "HBOND", "END", "CMAP", "BONDS", "ANGLES", "DIHEDRALS", "IMPROPER"):
            sec = w[0].upper() == "NONBONDED"
            continue
        if sec and w[0].lower() not in ("cutnb",) and len(w) >= 4:
            out.append(w[0].upper())
    return out


def parameter_set():
    """ParmEd's CHARMM parameters: a topology with a MASS line for every type of the NONBONDED section (ParmEd gives the
    LJ of the .prm to its types only when every one of them has a mass: it stops at the first that has none), then the
    .prm.  The types used here get their masses; the others a placeholder, as they are not used."""
    rtf = os.path.join(OUT, "single_point", "types.rtf")
    mass = {t: (m, e) for t, m, e in MASSES}
    names = list(dict.fromkeys(nonbonded_types(PRM) + list(mass)))
    L = ["* the types of the .prm (the masses of the ones used here: IFF .psf and CHARMM 27)", "*", "36 1"]
    L += [f"MASS {501 + k} {t:<6} {mass.get(t, (12.011, 'C'))[0]:9.5f} {mass.get(t, (12.011, 'C'))[1]}"
          for k, t in enumerate(names)]
    open(rtf, "w").write("\n".join(L + ["", "END", ""]))
    params = pmd.charmm.CharmmParameterSet(rtf)
    params.read_parameter_file(PRM)
    for t in mass:
        if params.atom_types_str[t].epsilon is None:
            raise ValueError(f"no LJ for {t} in {PRM}")
    return params


def main():
    res_path = os.path.join(iff.HERE, "results.json")
    res = json.load(open(res_path))
    params = parameter_set()
    out = {}
    # an IFF model as it is
    name = res["lammps"]["model"]["model"]
    at = iff.read_model(os.path.join(iff.DOWNLOAD, name + ".car"))
    psf = pmd.charmm.CharmmPsfFile(os.path.join(iff.DOWNLOAD, name + ".psf"))
    out["model"] = compare(name, res["lammps"]["model"], os.path.join(OUT, "single_point", name), psf, params,
                           at.positions, at.cell.lengths())
    # an md start: the model with water and NaCl (the water and ions added to the model's .psf)
    import ase.io
    name = res["lammps"]["model_water"]["model"]
    st = ase.io.read(os.path.join(OUT, "md", name, "start.extxyz"))
    n0 = int(st.info["model_atoms"])
    psf0 = pmd.charmm.CharmmPsfFile(os.path.join(iff.DOWNLOAD, name + ".psf"))
    both = psf0 + water_structure(st, n0)                  # still a CharmmPsfFile, with the type names as they are
    out["model_water"] = compare(name, res["lammps"]["model_water"], os.path.join(OUT, "single_point", name + "_water"), both,
                                 params, st.positions, st.cell.lengths())
    res = json.load(open(res_path))
    res["single_point"] = out
    json.dump(res, open(res_path, "w"), indent=1)


if __name__ == "__main__":
    main()
