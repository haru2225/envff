"""The charges of the library gaff2: AM1-BCC charges of capped oligomers (antechamber), and the bond charge increments
fitted to them (amber.py) that give every chain its charges.

    python make_charges.py [--jobs=3] [--fit-only]      (AmberTools, rdkit, openbabel) -> am1bcc.json, bci.json,
                                                         results/charges.json
    python make_charges.py --ff=gaff                    -> gaff/types.json, gaff/bci.json, gaff/results/charges.json

For every polymer of polymers.POLYMERS three oligomers are built (Open Babel) and given AM1-BCC charges by antechamber (AM1
geometry optimisation by sqm, then the charges): two to fit the increments (n and n + 1 repeat units, n = 5; 3 for PET, PC,
cellulose and chitosan; 2 for PEEK, PIM and PU), and a longer one (n + 2) to check them.  Two short random copolymers are
checked too.  The AM1-BCC charges are kept in am1bcc.json (a molecule that is there is not computed again: sqm takes about
a minute for 80 atoms).  The increments are fitted in two steps, so that a bond has one increment in every polymer and the
charges of envff 1.1.0 stay as they were: first those of the 21 polymers of 1.1.0 (polymers.V110), to all their fit
oligomers at once; then, with these held fixed, the increments of the new pairs of types, to the fit oligomers of the
polymers added in 1.2.0 and to the monomers and adducts of the epoxy network (epoxy.MODELS).
For GAFF (--ff=gaff) the AM1-BCC charges of am1bcc.json are used as they are (they do not depend on the GAFF types:
antechamber gives the atoms their own AM1-BCC types for the bond charge corrections), the same oligomers are typed again
with antechamber -at gaff (gaff/types.json), and the increments are fitted to the labels of these types."""
import concurrent.futures
import json
import os
import sys

import numpy as np

import amber
import polymers as P

HERE = os.path.dirname(os.path.abspath(__file__))
AM1 = os.path.join(HERE, "am1bcc.json")
N = {p: 3 if p in ("PET", "PC", "CEL", "CHI") else 2 if p in ("PEEK", "PIM", "PU") else 5 for p in P.POLYMERS}
# no longer oligomer to check: the AM1-BCC of the polyimide 4-mer (161 atoms) did not finish (antechamber still ran after
# sqm, after 35 h of CPU, on the bond types of its large conjugated system)
NO_CHECK = {"PIM"}
COPOLYMERS = {"copoly_EP_6": ["PE", "PP", "PP", "PE", "PP", "PE"], "copoly_MMA_MA_5": ["PMMA", "PMA", "PMA", "PMMA", "PMA"]}


def molecules():
    """name -> (role, SMILES) of every oligomer"""
    out = {}
    for p in P.POLYMERS:
        n = N[p]
        out[f"{p}_{n}mer"] = ("fit", P.chain_smiles(p, n, seed=1))
        out[f"{p}_{n + 1}mer"] = ("fit", P.chain_smiles(p, n + 1, seed=2))
        if p not in NO_CHECK:
            out[f"{p}_{n + 2}mer"] = ("check", P.chain_smiles(p, n + 2, seed=3))
    for k, (name, units) in enumerate(COPOLYMERS.items()):
        out[name] = ("check", P.chain_smiles(None, len(units), seed=40 + k, units=units))
    import epoxy                                          # the DGEBA-DETA network: monomers and adducts (epoxy.MODELS)
    out.update(epoxy.MODELS)
    return out


def am1bcc(name, smi):
    mol, xyz, smi3, mb = P.embed(smi)
    types, q = amber.antechamber(mb, xyz, bcc=True)
    return name, dict(smiles=smi3, elements=" ".join(mol[0]), bonds=[int(x) for b in mol[1] for x in b], types=types,
                      am1bcc=[round(float(x), 6) for x in q], positions=np.round(xyz, 4).tolist())


def retype(name, d, ff):
    """the types of antechamber (-at ff) of a molecule of am1bcc.json (in a new process: amber.use again)"""
    amber.use(ff)
    xyz = np.array(d["positions"])
    return name, amber.types_of(d["elements"].split(), list(zip(d["bonds"][::2], d["bonds"][1::2])), xyz)


if __name__ == "__main__":
    amber.args()
    jobs = int(next((a.split("=")[1] for a in sys.argv[1:] if a.startswith("--jobs=")), 3))
    FIT_ONLY = "--fit-only" in sys.argv or amber.FF != "gaff2"   # no new AM1-BCC: fit and check with am1bcc.json
    todo = molecules()
    done = json.load(open(AM1)) if os.path.isfile(AM1) else {}
    with concurrent.futures.ProcessPoolExecutor(jobs) as ex:
        order = sorted(todo, key=lambda n: (todo[n][0] != "fit", len(todo[n][1])))   # the fit oligomers first, small first
        futs = [ex.submit(am1bcc, name, todo[name][1]) for name in order if name not in done and not FIT_ONLY]
        for f in concurrent.futures.as_completed(futs):
            name, d = f.result()
            done = json.load(open(AM1)) if os.path.isfile(AM1) else {}
            done[name] = dict(role=todo[name][0], **d)
            json.dump(done, open(AM1, "w"), indent=0)
            print(name, len(d["types"]), "atoms", flush=True)
    done = json.load(open(AM1)) if os.path.isfile(AM1) else {}
    if amber.FF != "gaff2":                           # the types of amber.FF: antechamber again (DIR/types.json)
        tj = os.path.join(amber.DIR, "types.json")
        types = json.load(open(tj)) if os.path.isfile(tj) else {}
        new = [n for n in done if n in todo and n not in types]
        with concurrent.futures.ProcessPoolExecutor(jobs) as ex:
            for name, t in ex.map(retype, new, [done[n] for n in new], [amber.FF] * len(new)):
                types[name] = t
        os.makedirs(amber.DIR, exist_ok=True)
        json.dump({n: types[n] for n in sorted(types)}, open(tj, "w"), indent=0)
        for name in types:
            done[name]["types"] = types[name]
    data = {name: (d["types"], list(zip(d["bonds"][::2], d["bonds"][1::2])), np.array(d["am1bcc"]))
            for name, d in done.items() if name in todo}
    left = [n for n in todo if n not in data]
    if left:
        print("not computed yet:", " ".join(left))
        assert not any(todo[n][0] == "fit" for n in left), "the fit needs every fit oligomer"
    old = {n for n in data if todo[n][0] == "fit" and n.rsplit("_", 1)[0] in P.V110}
    table = amber.fit_bci([data[n] for n in sorted(old)])                         # the increments of 1.1.0
    table = amber.fit_bci([data[n] for n in sorted(data) if todo[n][0] == "fit" and n not in old], fixed=table)
    json.dump(dict(comment="bond charge increments (e) fitted to the AM1-BCC charges of am1bcc.json (role fit): the charge of "
                           "an atom is the sum of the increments of its bonds, + for the first label of the key, - for the "
                           "second; the key: the types of the two atoms (amber.bci_charges)",
                   increments={str(d): {" ".join(k): v for k, v in sorted(t.items())} for d, t in table.items()}),
              open(amber.BCI, "w"), indent=1)
    res = dict(increments={str(d): len(t) for d, t in table.items()}, molecules={})
    for name, (types, bonds, q) in data.items():
        qb = amber.bci_charges(types, bonds, table)
        d = qb - q
        el = np.array(done[name]["elements"].split())
        res["molecules"][name] = dict(role=todo[name][0], atoms=len(q), rms=round(float(np.sqrt((d ** 2).mean())), 4),
                                      max=round(float(np.abs(d).max()), 4),
                                      max_atom=f"{types[int(np.argmax(np.abs(d)))]} {int(np.argmax(np.abs(d))) + 1}",
                                      rms_heavy=round(float(np.sqrt((d[el != 'H'] ** 2).mean())), 4))
        r = res["molecules"][name]
        print(f"{name:18s} {r['role']:5s} {r['atoms']:4d} atoms  RMS {r['rms']:.4f}  max {r['max']:.4f} ({r['max_atom']})")
    for role in ("fit", "check"):
        d = np.concatenate([amber.bci_charges(t, b, table) - q for n, (t, b, q) in data.items() if todo[n][0] == role])
        res[role] = dict(atoms=len(d), rms=round(float(np.sqrt((d ** 2).mean())), 4), max=round(float(np.abs(d).max()), 4))
        print(role, res[role])
    # the labels that were tried: depth 1 (the types of the bonded atoms too) and depth 2 (and of theirs), with depth 1
    # for a bond whose labels of depth 2 are not in the fit
    res["other_labels"] = {}
    for depths in ((1,), (2, 1)):
        keep, amber.DEPTHS = amber.DEPTHS, depths
        t = amber.fit_bci([data[n] for n in data if todo[n][0] == "fit"])
        res["other_labels"][f"depth {depths[0]}"] = {
            role: dict(rms=round(float(np.sqrt((d ** 2).mean())), 4), max=round(float(np.abs(d).max()), 4))
            for role in ("fit", "check")
            for d in [np.concatenate([amber.bci_charges(ty, b, t) - q for n, (ty, b, q) in data.items()
                                      if todo[n][0] == role])]}
        res["other_labels"][f"depth {depths[0]}"]["increments"] = len(t[depths[0]])
        amber.DEPTHS = keep
        print(f"labels of depth {depths[0]}:", res["other_labels"][f"depth {depths[0]}"])
    os.makedirs(os.path.join(amber.DIR, "results"), exist_ok=True)
    json.dump(res, open(os.path.join(amber.DIR, "results", "charges.json"), "w"), indent=1)
