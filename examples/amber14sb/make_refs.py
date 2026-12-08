"""The references of the amber14sb library and the test structures, typed by tleap (ff14SB, TIP3P and the ions of
leaprc.water.tip3p) from structures made by pdbfixer and OpenMM (hydrogens at pH 7).

references (src/envff/libraries/amber14sb/): hen egg-white lysozyme (1AKI) and T4 lysozyme (2LZM), whole; their His as
  HID, HIE and HIP, and Asp, Glu, Lys and Cys of T4 lysozyme as ASH, GLH, LYN and CYS, each in a capped fragment
  (ACE ... NME) of five residues; every amino acid (and HID, HIE, HIP) at the N terminus and at the C terminus of a fragment
  of four residues; fragments of 1AKI capped with ACE and NME.  The water and ions come from the library tip3p.
test (examples/amber14sb/test/, none of them a reference): ubiquitin (1UBQ), BPTI (5PTI), crambin (1CRN), Trp-cage
  (1L2Y, NMR), fragments of ubiquitin (free and capped), three frames (5, 10, 15 ps) of a 300 K MD of ubiquitin in vacuum
  (OpenMM on tleap's prmtop, flexible bonds), and ubiquitin in TIP3P with 0.15 M NaCl (periodic, minimised in OpenMM).

    python make_refs.py WORK [refs] [test] [water]      (OpenMM, pdbfixer, AmberTools, ParmEd; water: only the last)
        -> ../../src/envff/libraries/amber14sb/*.extxyz, test/*.extxyz, results/references.json; WORK: the tleap files"""
import json
import os
import sys

import numpy as np
import openmm as mm
from openmm import app, unit

import protein as P

W = os.path.abspath(sys.argv[1])
PARTS = sys.argv[2:] or ["refs", "test"]
HERE = os.path.dirname(os.path.abspath(__file__))
REFS = os.path.join(HERE, "..", "..", "src", "envff", "libraries", "amber14sb")
TEST = os.path.join(HERE, "test")
MANIFEST = os.path.join(HERE, "results", "references.json")
manifest = json.load(open(MANIFEST)) if os.path.isfile(MANIFEST) else {}


def dump():
    os.makedirs(os.path.dirname(MANIFEST), exist_ok=True)
    json.dump(dict(sorted(manifest.items())), open(MANIFEST, "w"), indent=1)


def save(kind, name, top, pos, comment, box=None):
    """tleap on the structure, its file (reference or test), and the check of OpenMM's own templates against tleap"""
    s = P.tleap(top, pos, os.path.join(W, kind), name, box=box)
    if box is not None:                   # the water box: OpenMM's coordinates, so that the water stays rigid to 1e-10 A
        P.exact_positions(pos, s)
    d = P.write(os.path.join(REFS if kind == "refs" else TEST, name + ".extxyz"), s, comment, box=box)
    diff = P.omm_check(top, pos, s)
    manifest[f"{kind}/{name}"] = dict(atoms=len(d["types"]), residues=len(s.residues), charge=round(float(sum(d["charges"])), 6),
                                      comment=comment, openmm_differs_from_tleap=len(diff), differences=diff[:5])
    print(kind, name, len(d["types"]), round(float(sum(d["charges"])), 4), "OpenMM vs tleap:", len(diff), flush=True)
    dump()
    return s


def whole(pdbid, variant=None):
    return P.prepare("".join(P.atom_lines(pdbid)) + "END\n", variant)


if "refs" in PARTS:
    os.makedirs(REFS, exist_ok=True)
    save("refs", "1AKI", *whole("1AKI"), "hen egg-white lysozyme 1AKI (pH 7, OpenMM hydrogens)")
    save("refs", "2LZM", *whole("2LZM"), "T4 lysozyme 2LZM (pH 7, OpenMM hydrogens)")
    # protonation variants, each in a capped fragment (ACE ... NME) of five residues around it
    for pdbid, c, res, variants in (("1AKI", 15, "HIS", ("HID", "HIE", "HIP")), ("2LZM", 31, "HIS", ("HID", "HIE", "HIP")),
                                    ("2LZM", 10, "ASP", ("ASH",)), ("2LZM", 11, "GLU", ("GLH",)), ("2LZM", 16, "LYS", ("LYN",)),
                                    ("2LZM", 54, "CYS", ("CYS",)), ("2LZM", 97, "CYS", ("CYS",))):
        L = P.atom_lines(pdbid)
        for v in variants:
            save("refs", f"{pdbid}_{v}{c}_capped", *P.prepare(P.fragment(L, c - 2, c + 2, ace=True, nme=True), {res: v}),
                 f"{pdbid} {c - 2}-{c + 2} capped, {res} {c} as {v}")
    # termini: every amino acid at the start and at the end of a fragment of four residues
    n4 = 4
    done_n, done_c = set(), set()
    for pdbid in ("2LZM", "1AKI"):
        L = P.atom_lines(pdbid)
        rn = P.residue_numbers(L)
        nums = [r for r, _ in rn]
        for k, (r, name) in enumerate(rn):
            for v in (("HID", "HIE", "HIP") if name == "HIS" else (None,)):
                key = v or name
                var = {"HIS": v} if v else None
                if key not in done_n and k + n4 <= len(rn) and nums[k + n4 - 1] - r == n4 - 1:
                    save("refs", f"{pdbid}_N{key}_{r}", *P.prepare(P.fragment(L, r, nums[k + n4 - 1]), var),
                         f"{pdbid} {r}-{nums[k + n4 - 1]}")
                    done_n.add(key)
                if key not in done_c and k - n4 + 1 >= 0 and r - nums[k - n4 + 1] == n4 - 1:
                    save("refs", f"{pdbid}_C{key}_{r}", *P.prepare(P.fragment(L, nums[k - n4 + 1], r), var),
                         f"{pdbid} {nums[k - n4 + 1]}-{r}")
                    done_c.add(key)
    print("N termini", len(done_n), sorted(done_n))
    print("C termini", len(done_c), sorted(done_c))
    L = P.atom_lines("1AKI")
    for a, b in ((2, 6), (20, 24), (40, 44), (60, 64), (80, 84), (100, 104), (118, 122)):
        save("refs", f"1AKI_ACE_{a}-{b}_NME", *P.prepare(P.fragment(L, a, b, ace=True, nme=True)), f"1AKI {a}-{b} capped")

if "test" in PARTS:
    os.makedirs(TEST, exist_ok=True)
    for pdbid in ("1UBQ", "5PTI", "1CRN", "1L2Y"):
        save("test", pdbid, *whole(pdbid), pdbid)
    L = P.atom_lines("1UBQ")
    for a, b in ((1, 5), (30, 36), (70, 76)):
        save("test", f"1UBQ_{a}-{b}", *P.prepare(P.fragment(L, a, b)), f"1UBQ {a}-{b}")
    for a, b in ((10, 15), (50, 55)):
        save("test", f"1UBQ_ACE_{a}-{b}_NME", *P.prepare(P.fragment(L, a, b, ace=True, nme=True)), f"1UBQ {a}-{b} capped")
    # 300 K MD of ubiquitin in vacuum on tleap's prmtop, flexible bonds (Langevin, 0.5 fs), three frames
    top, pos = whole("1UBQ")
    s = P.tleap(top, pos, os.path.join(W, "test"), "1UBQ_md")
    prm = app.AmberPrmtopFile(os.path.join(W, "test", "1UBQ_md.prmtop"))
    sysm = prm.createSystem(nonbondedMethod=app.NoCutoff, constraints=None, rigidWater=False)
    integ = mm.LangevinMiddleIntegrator(300 * unit.kelvin, 1.0 / unit.picosecond, 0.5 * unit.femtosecond)
    integ.setRandomNumberSeed(1)
    sim = app.Simulation(prm.topology, sysm, integ, mm.Platform.getPlatformByName("CPU"), {"Threads": "2"})
    sim.context.setPositions(s.positions)
    sim.minimizeEnergy(maxIterations=500)
    sim.context.setVelocitiesToTemperature(300 * unit.kelvin, 1)
    for k in range(3):
        sim.step(10000)
        s.coordinates = sim.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.angstrom)
        name = f"1UBQ_md300K_{(k + 1) * 5}ps"
        d = P.write(os.path.join(TEST, name + ".extxyz"), s, f"1UBQ, vacuum MD at 300 K on tleap's prmtop, {(k + 1) * 5} ps")
        manifest[f"test/{name}"] = dict(atoms=len(d["types"]), residues=len(s.residues),
                                        charge=round(float(sum(d["charges"])), 6), comment="MD frame of test/1UBQ_md")
        print("test", name, flush=True)
if "test" in PARTS or "water" in PARTS:
    # ubiquitin in TIP3P with 0.15 M NaCl (OpenMM addSolvent, 1 nm of water around it, cubic box)
    os.makedirs(TEST, exist_ok=True)
    top, pos = whole("1UBQ")
    mod = app.Modeller(top, pos)
    mod.addSolvent(P.OMM, padding=1.0 * unit.nanometer, ionicStrength=0.15 * unit.molar, positiveIon="Na+",
                   negativeIon="Cl-")
    box = [mod.topology.getPeriodicBoxVectors()[i][i].value_in_unit(unit.angstrom) for i in range(3)]
    # addSolvent keeps waters by their O-O distance only, which leaves H...O contacts down to about 1.2 A across the
    # box edges (shorter than the 1.25 A that bonds H to O); a minimisation in OpenMM (amber14 + TIP3P, PME) removes them.
    # The minimiser keeps the rigid water only to about 1e-3 A, so its constraints are applied again to 1e-10 (the water at
    # the geometry of TIP3P: O-H 0.9572 A, H-O-H 104.52 degrees)
    sysm = P.OMM.createSystem(mod.topology, nonbondedMethod=app.PME, nonbondedCutoff=1.0 * unit.nanometer)
    sim = app.Simulation(mod.topology, sysm, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("CPU"),
                         {"Threads": "2"})
    sim.context.setPositions(mod.positions)
    sim.minimizeEnergy(maxIterations=1000)
    sim.context.applyConstraints(1e-10)
    pos = sim.context.getState(getPositions=True).getPositions()
    save("test", "1UBQ_water", mod.topology, pos, "1UBQ in TIP3P with 0.15 M NaCl (OpenMM addSolvent, minimised)",
         box=box)

dump()
