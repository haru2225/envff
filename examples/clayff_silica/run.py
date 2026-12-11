"""Tests of the silica references of clayff and clayff_oplsaa: silica slabs that are not references, typed by envff from
their elements, positions and cell, against the right answer (the ClayFF types of the bond-graph rule and the charges of
Table 1, envff_cui.core.clayff_answer).

  surfaces   the 8 test slabs in vacuum (TESTS: 5 crystal faces that are not references, 3 glass slabs)
  water      the same with water filling a 25 A gap above them (packmol, 1 g/cm3), typed, then minimised in LAMMPS with
             envff's force field
  md         minimised again, then 1 ps NVT and 5 ps NVT at 300 K (PPPM 1e-4); a frame every 1 ps typed again and compared
             with the types and charges of the start
  polymer    a PVA chain (examples/oplsaa/test/chain_PVA, typed by Foyer) on the glass slab glass_2_a, with water, typed with
             clayff_oplsaa (the right answer of the chain is Foyer's), minimised, and its MD frames typed again as in md
  recheck    the crystals and the stop of ../clayff_minerals and the 19 MD frames of ../clayff/water_md_frames.py typed again
             with the enlarged clayff, against the right answer

    python run.py [part ...] [--only=name,...]
        envff, packmol, the LAMMPS Python module -> work/<part>/<name>/ (not kept; md types the frames there again when
        they exist), results.json"""
import csv
import json
import os
import re
import sys

import ase.io
import numpy as np

import envff
from envff_cui import core, water

import silica

sys.path.insert(0, os.path.join(silica.HERE, ".."))
import clay_md  # noqa: E402  (examples/clay_md.py)

TESTS = ["quartz_100", "quartz_011", "quartz_110", "cristobalite_001", "cristobalite_100", "glass_2_a", "glass_2_b",
         "glass_1_b"]
GAP = 25.0                                   # A of water above the slab (to its periodic image)
FRAMES, FRAME_PS, RELAX_PS, TIMESTEP = 5, 1.0, 1.0, 0.5
KSPACE = "pppm 1.0e-4"                     # the slabs with water (2,000-4,000 atoms)
WORK = os.path.join(silica.HERE, "work")
quiet = lambda *a: None                      # noqa: E731
ONLY = None


def check(at, out, lib="clayff", answer=None, kspace=None):
    """type `at` with `lib` into `out` and compare with the right answer (types, charges)"""
    s = envff.build(lib, at, out, log=quiet, kspace=kspace)
    t0, q0 = answer if answer is not None else silica.answer(at)
    return s, dict(atoms=len(at), types={x: int(n) for x, n in zip(*np.unique(t0, return_counts=True))},
                   **core.score(s.types, s.charges, t0, q0), min_similarity=round(s.report["min_similarity_soap"], 4),
                   charge_sum=round(s.report["charge_sum"], 4))


def surfaces():
    res = {}
    for n in ONLY or TESTS:
        at = silica.structure(n)
        _, r = check(at, os.path.join(WORK, "surfaces", n))
        res[n] = dict(source=at.info.get("source"), oh_per_nm2=at.info.get("oh_per_nm2"),
                      **{q: at.info[q] for q in ("Q1", "Q2", "Q3", "Q4", "inner_silanols", "si_removed") if q in at.info}, **r)
        print(n, res[n], flush=True)
    return res


def wet(name):
    """the slab with GAP A between it and its periodic image, filled with water at 1 g/cm3 (packmol, tolerance 2 A, seed 1)"""
    f = os.path.join(silica.STRUCT, "water", name + ".extxyz")
    if os.path.isfile(f):
        return ase.io.read(f)
    at = silica.structure(name)
    cell = at.cell.array.copy()
    nrm = np.cross(cell[0], cell[1])
    nrm /= np.linalg.norm(nrm)
    z = at.positions @ nrm
    cell[2] += (GAP - (cell[2] @ nrm - np.ptp(z))) * nrm
    at.set_cell(cell)
    at.translate(-(z.min() - 0.0) * nrm)
    at.wrap()
    gap = water.gaps(at, min_gap=8.0, density=1.0)[0]
    st, rep = water.add_water(at, [(gap, gap["n_water"])], log=quiet)
    st.info.update(slab_atoms=len(at), water=int(gap["n_water"]), packmol_converged=bool(rep[0]["converged"]))
    os.makedirs(os.path.dirname(f), exist_ok=True)
    ase.io.write(f, st, format="extxyz")
    return st


def wet_part(names):
    res = {}
    for n in names:
        st = wet(n)
        d = os.path.join(WORK, "water", n)
        s, r = check(st, d, kspace=KSPACE)
        L = open(clay_md.run(s, clay_md.minimize() + [f"write_data {os.path.join(d, 'min.data')}"], "in.min",
                             "log.min")).read().splitlines()
        res[n] = dict(slab_atoms=int(st.info["slab_atoms"]), water=int(st.info["water"]),
                      packmol_converged=st.info.get("packmol_converged"), **r,
                      minimization=[l.split("=")[1].strip() for l in L if "Stopping criterion" in l])
        print(n, res[n], flush=True)
    return res


def _water():
    return wet_part(ONLY or TESTS)


def run_md(name):
    """the slab with water, typed by envff (wet_part), through md_frames"""
    d = os.path.join(WORK, "water", name)
    if not os.path.isfile(os.path.join(d, "system.settings")):
        wet_part([name])
    return md_frames(d)


def md_frames(d, lib="clayff"):
    """the system typed by envff into `d`: minimisation, then NVT at 300 K (envff's force field); the frames typed again
    with `lib` and compared with the types and charges of the start"""
    s = envff.System(d)
    t_start, q_start = np.array(s.types), np.array(s.charges)
    steps = int(round(FRAME_PS * 1000 / TIMESTEP))
    os.makedirs(os.path.join(d, "frames"), exist_ok=True)
    L = clay_md.minimize() + ["reset_timestep 0", f"velocity all create 300 {clay_md.SEED} mom yes rot no dist gaussian",
                              f"timestep {TIMESTEP}", "fix md all nvt temp 300 300 100.0",
                              f"run {int(round(RELAX_PS * 1000 / TIMESTEP))}"]
    for k in range(1, FRAMES + 1):
        L += [f"run {steps}", f"write_data {os.path.join(d, 'frames', f'frame_{k}.data')}"]
    have = all(os.path.isfile(os.path.join(d, "frames", f"frame_{k}.data")) for k in range(1, FRAMES + 1))
    if not have:                                    # the frames of an earlier run are typed again (the library changed)
        clay_md.run(s, L, "in.md", "log.md")
    log = open(os.path.join(d, "log.md")).read().splitlines()
    temps = [float(l.split()[1]) for l in log if len(l.split()) == 11 and l.split()[0].isdigit()]
    wrong, n, sims, stopped, named = {}, 0, [], [], 0
    for k in range(1, FRAMES + 1):
        fr, _, _ = core.read_lammps_data(os.path.join(d, "frames", f"frame_{k}.data"))
        keep = np.ones(len(fr), bool)
        try:
            sf = envff.build(lib, fr, os.path.join(d, "frames", f"typed_{k}"), log=quiet)
            sims.append(round(sf.report["min_similarity_soap"], 4))
        except envff.TypingError as e:
            # a stop names the atoms (up to 8) that are in no reference; when it names all of them, the other atoms
            # are typed without the stop (strict=False) and compared with the start
            msg = str(e)
            stopped.append(f"frame {k}: {msg[:400]}")
            idx = [int(x) - 1 for x in re.findall(r"\b[A-Z][a-z]?(\d+): ", msg.split(".  Add")[0])]
            if not msg.split()[0].isdigit() or int(msg.split()[0]) != len(idx):
                continue
            sf = envff.build(lib, fr, os.path.join(d, "frames", f"typed_{k}"), log=quiet, strict=False)
            keep[idx] = False
            named += len(idx)
            sim = np.array([float(r["similarity_soap"] or "nan")
                            for r in csv.DictReader(open(os.path.join(sf.out_dir, "charges.csv")))])
            sims.append(round(float(np.nanmin(sim[keep])), 4))
        r = core.score(np.array(sf.types)[keep], np.array(sf.charges)[keep], t_start[keep], q_start[keep])
        n += int(keep.sum())
        for key, v in r["kinds"].items():
            wrong[key] = wrong.get(key, 0) + v
    return dict(atoms=len(t_start), frames=FRAMES, atoms_typed=n, wrong=sum(wrong.values()), kinds=wrong,
                min_similarity=min(sims) if sims else None, frames_stopped=stopped, atoms_named_in_stops=named,
                mean_temperature=round(float(np.mean(temps[len(temps) // 2:])), 1) if temps else None)


def md():
    res = {}
    for n in ONLY or TESTS:
        res[n] = run_md(n)
        print(n, res[n], flush=True)
    return res


def polymer():
    """a PVA chain (20 units, a coil 16 x 16 x 9 A; Foyer's types) lying on glass_2_a, water above it (the PEO chain of the
    same tests is 76 A long, longer than the slab is wide)"""
    name = "glass_2_a"
    f = os.path.join(silica.STRUCT, "water", "glass_2_a_PVA.extxyz")
    chain = ase.io.read(os.path.join(silica.HERE, "..", "oplsaa", "test", "chain_PVA.extxyz"))
    if not os.path.isfile(f):
        sl = silica.structure(name)                 # a glass slab: orthogonal cell, the normal along z
        z = sl.positions[:, 2]
        sl.set_cell([sl.cell[0], sl.cell[1], [0.0, 0.0, np.ptp(z) + 35.0]])
        sl.translate([0, 0, -z.min()])
        sl.wrap()
        top = sl.positions[:, 2].max()
        p = chain.positions - chain.positions.mean(0)
        v = np.linalg.svd(p)[2]
        v[2] *= np.sign(np.linalg.det(v))
        ch = chain.copy()
        ch.positions = p @ v.T
        mid = (sl.cell[0] + sl.cell[1]) / 2
        ch.positions += [mid[0], mid[1], top + 3.0 - ch.positions[:, 2].min()]
        at = sl + ch
        at.pbc = True
        box = water.region(at, top + 0.5, sl.cell[2, 2] - 0.5, density=1.0)
        nw = box["n_water"] - int(ch.get_masses().sum() / (1.1 * 0.60221) * 0.0334)
        st, rep = water.add_water(at, [(box, nw)], log=quiet)
        st.info.update(slab_atoms=len(sl), chain_atoms=len(ch), water=nw, packmol_converged=bool(rep[0]["converged"]))
        ase.io.write(f, st, format="extxyz")
    st = ase.io.read(f)
    ns, nc = int(st.info["slab_atoms"]), int(st.info["chain_atoms"])
    rest = np.r_[0:ns, ns + nc:len(st)]               # the slab and the water: the rule; the chain: Foyer's types
    t0, q0 = silica.answer(st[rest])
    t, q = np.empty(len(st), object), np.zeros(len(st))
    t[rest], q[rest] = t0, q0
    t[ns:ns + nc] = chain.arrays["fftype"]
    q[ns:ns + nc] = chain.arrays["ffcharge"]
    d = os.path.join(WORK, "polymer", name)
    s, r = check(st, d, lib="clayff_oplsaa", answer=(t.astype(str), q), kspace=KSPACE)
    L = open(clay_md.run(s, clay_md.minimize(), "in.min", "log.min")).read().splitlines()
    res = dict(slab=name, chain="examples/oplsaa/test/chain_PVA.extxyz", slab_atoms=ns, chain_atoms=nc,
               water=int(st.info["water"]), packmol_converged=st.info.get("packmol_converged"), **r,
               minimization=[l.split("=")[1].strip() for l in L if "Stopping criterion" in l],
               md=md_frames(d, "clayff_oplsaa"))
    print("polymer", res, flush=True)
    return {name + "_PVA": res}


def recheck():
    """the 1.1.0 tests of clayff that are quick to type: ../clayff_minerals crystals and stops, ../clayff/water_md_frames"""
    sys.path.insert(0, os.path.join(silica.HERE, "..", "clayff_minerals"))
    import minerals
    import importlib.util
    spec = importlib.util.spec_from_file_location("minerals_run", os.path.join(silica.HERE, "..", "clayff_minerals", "run.py"))
    mr = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mr)
    res = {"clayff_minerals_crystals": {}, "clayff_minerals_stops": {}}
    for name in mr.CRYSTALS:
        at = minerals.supercell(minerals.structure(name))
        _, r = check(at, os.path.join(WORK, "recheck", name), answer=minerals.answer(at))
        res["clayff_minerals_crystals"][name] = dict(atoms=r["atoms"], wrong=r["wrong"], min_similarity=r["min_similarity"])
    for name in mr.STOPS:
        try:
            envff.build("clayff", minerals.supercell(minerals.structure(name)), os.path.join(WORK, "recheck", name), log=quiet)
            res["clayff_minerals_stops"][name] = dict(stopped=False)
        except envff.TypingError:
            res["clayff_minerals_stops"][name] = dict(stopped=True)
    # the 19 MD frames with water of ../clayff/water_md_frames.py, against the types of their MD input
    sys.path.insert(0, os.path.join(silica.HERE, "..", "clayff"))
    import water_md_frames as wf
    wf.OUT = os.path.join(WORK, "recheck", "clayff_water_md_frames.json")
    wf.main()
    res["clayff_water_md_frames"] = json.load(open(wf.OUT))["total"]
    print("recheck", json.dumps(res)[:2000], flush=True)
    return res


PARTS = dict(surfaces=surfaces, water=_water, md=md, polymer=polymer, recheck=recheck)

if __name__ == "__main__":
    only = [a.split("=", 1)[1].split(",") for a in sys.argv[1:] if a.startswith("--only=")]
    ONLY = only[0] if only else None
    parts = [a for a in sys.argv[1:] if not a.startswith("--")] or ["surfaces", "water", "md", "polymer", "recheck"]
    path = os.path.join(silica.HERE, "results.json")
    for p in parts:
        r = PARTS[p]()
        res = json.load(open(path)) if os.path.isfile(path) else {}
        res[p] = dict(res.get(p, {}), **r) if ONLY else r
        json.dump(res, open(path, "w"), indent=1, default=str)
