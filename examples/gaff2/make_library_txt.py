"""The parameters of the envff library gaff2 from AmberTools' gaff2.dat, as text, and the rows that parmchk2 adds for the
references (frcmod.polymers, written by make_refs.py).  With --ff=gaff the same for the library gaff (gaff.dat; the files of
the folder gaff/).

    python make_library_txt.py ../../src/envff/libraries/gaff2.txt        (AmberTools; ParmEd for the check)
    python make_library_txt.py --ff=gaff ../../src/envff/libraries/gaff.txt

- [types]: every type of gaff2.dat with Lennard-Jones parameters: its element (from its mass), mass, epsilon and
  sigma = 2^(5/6) R* (gaff2.dat gives R* = R_min / 2);
- [bonds], [angles]: harmonic, E = K (x - x0)^2 with the K of gaff2.dat (AMBER writes the 1/2 into K);
- [dihedrals]: E = sum K [1 + cos(n phi - d)] with K = PK / IDIVF, every term of a torsion with several (a negative PN in
  the file) in one row; X is any type, as in AMBER;
- [impropers]: PK [1 + cos(n phi - phase)] as LAMMPS cvff, K [1 + d cos(n phi)] with d = +1 for a phase of 0 and -1 for
  180 deg; the central atom is the third, as in AMBER;
- the rows of frcmod.polymers (the frcmod files of parmchk2 for the references) come first, so that they win over a row of
  gaff2.dat for the same types, as when tleap loads a frcmod after gaff2.dat.
Every value is checked against ParmEd's reading of the same files (parmed.amber.AmberParameterSet).
AMBER: arithmetic mixing of sigma, geometric of epsilon; 1-4 interactions x 0.5 (LJ) and x 1/1.2 (Coulomb)."""
import collections
import json
import os

import amber

FRCMOD = lambda: os.path.join(amber.DIR, "frcmod.polymers")          # noqa: E731
HEADER = {"gaff2": ("GAFF2, the second general AMBER force field", "GAFF2"),
          "gaff": ("GAFF, the general AMBER force field", "GAFF")}
ELEMENTS = dict(H=1.008, C=12.01, N=14.01, O=16.00, F=19.00, P=30.97, S=32.06, Cl=35.45, Br=79.90, I=126.9)


def key(field):
    """'c3-hc' -> ('c3', 'hc')"""
    return tuple(x.strip() for x in field.split("-"))


def read_parm(path, frcmod=False):
    """an AMBER parameter file (gaff2.dat) or a frcmod file -> dict(mass, bond, angle, dihe, impr, nonbon)"""
    out = dict(mass={}, bond={}, angle={}, dihe={}, impr={}, nonbon={})
    L = open(path).read().splitlines()
    if frcmod:
        sec = None
        names = dict(MASS="mass", BOND="bond", ANGL="angle", DIHE="dihe", IMPR="impr", NONB="nonbon")
        blocks = collections.defaultdict(list)
        for l in L[1:]:
            if l[:4] in names and l.strip() in ("MASS", "BOND", "ANGLE", "DIHE", "IMPROPER", "NONBON"):
                sec = names[l[:4]]
            elif l.strip() and sec:
                blocks[sec].append(l)
    else:
        blocks, k = {}, 1
        for sec in ("mass", "-", "bond", "angle", "dihe", "impr", "hbond", "equiv"):
            if sec == "-":                                    # the line of the hydrophilic types
                k += 1
                continue
            rows = []
            while k < len(L) and L[k].strip():
                rows.append(L[k])
                k += 1
            k += 1
            blocks[sec] = rows
        assert not blocks["equiv"], "gaff2.dat has van der Waals equivalences: not handled"
        assert L[k].split()[:2] == ["MOD4", "RE"], L[k]
        k += 1
        rows = []
        while k < len(L) and L[k].strip() and L[k].strip() != "END":
            rows.append(L[k])
            k += 1
        blocks["nonbon"] = rows
    for l in blocks.get("mass", []):
        w = l.split()
        out["mass"][w[0]] = float(w[1])
    for l in blocks.get("bond", []):
        w = l[5:].split()
        out["bond"][key(l[:5])] = (float(w[0]), float(w[1]))
    for l in blocks.get("angle", []):
        w = l[8:].split()
        out["angle"][key(l[:8])] = (float(w[0]), float(w[1]))
    last = None
    for l in blocks.get("dihe", []):
        k4, w = key(l[:11]), l[11:].split()
        term = (float(w[1]) / float(w[0]), abs(int(float(w[3]))), float(w[2]))
        if last == k4:
            out["dihe"][k4].append(term)
        else:
            # in a frcmod file the terms of a torsion come together, the last with a positive PN
            assert not (frcmod and k4 in out["dihe"]), f"{path}: the terms of the torsion {k4} are not together"
            out["dihe"][k4] = [term]
        last = k4 if float(w[3]) < 0 else None
    for l in blocks.get("impr", []):
        w = l[11:].split()
        out["impr"][key(l[:11])] = (float(w[0]), float(w[1]), int(float(w[2])))
    for l in blocks.get("nonbon", []):
        w = l.split()
        out["nonbon"][w[0]] = (float(w[1]), float(w[2]))
    return out


NAMES = dict(mass="masses", bond="bonds", angle="angles", dihe="dihedrals", impr="impropers", nonbon="LJ types")


def wrap(text, width=118):
    """comment lines of a text"""
    import textwrap
    return ["# " + x for x in textwrap.wrap(text, width, break_on_hyphens=False)]


def element(mass):
    return min(ELEMENTS, key=lambda e: abs(ELEMENTS[e] - mass))


def canon(k):
    return min(k, k[::-1])


def parameters(frcmods=()):
    """gaff2.dat with the frcmod files on top -> (gaff2.dat, its rows not replaced by a frcmod row, the frcmod rows, the
    number of frcmod rows that are not in gaff2.dat) per table"""
    dat = read_parm(amber.parm_dat())
    first = {s: {} for s in dat}
    for f in frcmods:
        for s, rows in read_parm(f, frcmod=True).items():
            first[s].update(rows)
    norm = lambda s, k: k if s in ("mass", "nonbon", "impr") else canon(k)          # noqa: E731
    fk = {s: {norm(s, k) for k in first[s]} for s in first}
    merged = {s: {k: v for k, v in dat[s].items() if norm(s, k) not in fk[s]} for s in dat}
    added = {s: len(fk[s] - {norm(s, k) for k in dat[s]}) for s in dat}
    return dat, merged, first, added


def check(frcmods):
    """every value against ParmEd's reading of gaff2.dat and the frcmod files"""
    import parmed as pmd
    ps = pmd.amber.AmberParameterSet(amber.parm_dat(), *frcmods)
    _, merged, first, _ = parameters(frcmods)
    tab = {s: {**merged[s], **first[s]} for s in merged}
    for t, (r, e) in tab["nonbon"].items():
        a = ps.atom_types[t]
        assert abs(a.rmin - r) < 1e-9 and abs(a.epsilon - e) < 1e-9, t
    for k, (K, r0) in tab["bond"].items():
        b = ps.bond_types[k]
        assert abs(b.k - K) < 1e-9 and abs(b.req - r0) < 1e-9, k
    for k, (K, th) in tab["angle"].items():
        a = ps.angle_types[k]
        assert abs(a.k - K) < 1e-9 and abs(a.theteq - th) < 1e-9, k
    for k, terms in tab["dihe"].items():
        d = ps.dihedral_types[k]
        assert sorted((round(x.phi_k, 9), x.per, round(x.phase, 6)) for x in d) == \
            sorted((round(K, 9), n, round(ph, 6)) for K, n, ph in terms), (k, d, terms)
    for k, (K, ph, n) in tab["impr"].items():
        o = sorted([k[0], k[1], k[3]])                  # ParmEd sorts the three outer atoms (the third is the central one)
        d = ps.improper_periodic_types[(o[0], o[1], k[2], o[2])]
        assert abs(d.phi_k - K) < 1e-9 and abs(d.phase - ph) < 1e-6 and d.per == n, k
    return len(tab["nonbon"]), len(tab["bond"]), len(tab["angle"]), len(tab["dihe"]), len(tab["impr"])


def library(references="", frcmods=None):
    """the text of gaff2.txt (gaff.txt) with the given [references] section"""
    frcmods = [FRCMOD()] if frcmods is None and os.path.isfile(FRCMOD()) else (frcmods or [])
    dat, merged, first, added = parameters(frcmods)
    title = open(amber.parm_dat()).readline().strip()
    ff, dat_name, (long_name, short) = amber.FF, amber.FF + ".dat", HEADER[amber.FF]
    opt, sub = ("", "") if ff == "gaff2" else (" --ff=gaff", "gaff/")
    nfirst = {s: len(first[s]) for s in first}
    frc = (f"and the {sum(nfirst.values())} rows that parmchk2 adds for the references (frcmod.polymers: "
           + ", ".join(f"{v} {NAMES[s]}" for s, v in nfirst.items() if v)
           + (f", none of them in {dat_name})." if sum(added.values()) == sum(nfirst.values()) else
              f"; {sum(added.values())} of them not in {dat_name}, the others in place of its row, as in tleap).")
           if sum(nfirst.values()) else f"and no other row: {dat_name} has every term of the references.")
    fit = os.path.join(amber.DIR, "results", "charges.json")
    rms = f" (RMS difference {json.load(open(fit))['fit']['rms']:.3f} e)" if os.path.isfile(fit) else ""
    L = [f"# envff library: {long_name}, for polymers.",
         f"# Parameters: AmberTools' {dat_name} ({title}),", "# converted by examples/gaff2/make_library_txt.py,"]
    L += wrap(frc + f"  The impropers are those of {dat_name} alone: parmchk2 also suggests impropers by analogy, but "
              "its choice depends on the atom order of the molecule (with GAFF2 the ester c3-o-c-os got 1.1 kcal/mol in one polymer "
              "and 10.5 in another), so they are left out, as tleap gives them without a frcmod.")
    L += ["#"] + wrap(f"Types: those of antechamber (-at {ff}).  Charges: AM1-BCC gives each molecule its own charges, "
                      "so here they are bond charge increments (as in MMFF94).  Each bond carries an increment that "
                      f"depends on the {short} types of its two atoms, and an atom's charge is the sum of the increments of "
                      "its bonds (+ on one atom, - on the other; none between two atoms of the same type).  The "
                      f"{sum(len(t) for t in amber.load_bci().values())} increments were fitted to the AM1-BCC charges of capped oligomers of 21 polymers{rms} "
                      f"(examples/gaff2/make_charges.py{opt}, {sub}bci.json).  Every molecule is then exactly neutral, "
                      "whatever its length, ends and units, and an atom's charge follows from its type and the types of "
                      "its bonded atoms, which the SOAP of the atoms within 4 bonds tells apart.  References: oligomers "
                      "of the 21 polymers, and copolymers of 4 pairs of them (examples/gaff2/"
                      + ("make_refs.py)." if ff == "gaff2" else "make_gaff.py: the structures of the library gaff2)."))
    L += ["#"] + wrap("Impropers: the third atom is the central one, and envff orders the atoms as tleap does (the "
                      "order of the row; two positions with the same entry, two wildcards or a type twice, in increasing "
                      "atom index).  1-4 interactions: special_bonds lj 0 0 0.5 coul 0 0 1/1.2 (AMBER); LJ mixing: "
                      "arithmetic sigma, geometric epsilon (Lorentz-Berthelot, as AMBER).")
    L += ["",
         "[library]",
         f"name      = {ff}",
         "reference = J. Wang, R. M. Wolf, J. W. Caldwell, P. A. Kollman, D. A. Case, J. Comput. Chem. 25, 1157 (2004); "
         f"{short}: {dat_name} {title.split('(')[-1].split(',')[0].strip()} of AmberTools; AM1-BCC: A. Jakalian, D. B. Jack, "
         "C. I. Bayly, J. Comput. Chem. 23, 1623 (2002)",
         "",
         "[soap]", "# finer than the oplsaa library (n_max 4, l_max 3): with it the H of a PMA backbone CH and that of a PVAc",
         "# CH-O were 0.002 apart in similarity, and one H of the VC-VAc copolymer test took the wrong one",
         "r_cut = 5.0", "n_max = 6", "l_max = 4", "sigma = 0.4", "depth = 4", "prune = 0.999", "threshold = 0.9", "",
         "[bond_lengths]"] + BOND_LENGTHS + ["",
         "[lammps]",
         "pair_style     = lj/cut/coul/long 12.0",
         "pair_modify    = mix arithmetic tail yes",
         "kspace_style   = pppm 1.0e-5",
         "bond_style     = harmonic",
         "angle_style    = harmonic",
         "dihedral_style = fourier",
         "improper_style = cvff",
         "special_bonds  = lj 0.0 0.0 0.5 coul 0.0 0.0 0.8333333333",
         "timestep       = 1.0",
         "",
         "[types]",
         f"# type  element  mass  epsilon(kcal/mol)  sigma(A)        ({dat_name}: R*, epsilon)"]
    tab = {s: {**first[s], **merged[s]} for s in merged}
    for t, m in dat["mass"].items():
        if t in tab["nonbon"]:
            r, e = tab["nonbon"][t]
            L.append(f"{t:4s} {element(m):3s} {m:8.3f} {e:10.6g} {r * 2 ** (5 / 6):12.8g}    # {r:.4f} {e:.4f}")

    def rows(s, fmt):
        out = []
        if first[s]:
            out.append("# from parmchk2 (frcmod.polymers)")
            out += [fmt(k, v) for k, v in first[s].items()]
            out.append(f"# from {dat_name}")
        return out + [fmt(k, v) for k, v in merged[s].items()]

    L += ["", "[bonds]", "# t1 t2  K(kcal/mol/A^2)  r0(A)       E = K (r - r0)^2"]
    L += rows("bond", lambda k, v: f"{k[0]:3s} {k[1]:3s} {v[0]:9.3f} {v[1]:8.4f}")
    L += ["", "[angles]", "# t1 t2 t3  K(kcal/mol/rad^2)  theta0(deg)       E = K (theta - theta0)^2"]
    L += rows("angle", lambda k, v: f"{k[0]:3s} {k[1]:3s} {k[2]:3s} {v[0]:9.3f} {v[1]:9.3f}")
    L += ["", "[dihedrals]", "# t1 t2 t3 t4  K1 n1 d1 [K2 n2 d2 ...]   E = sum K [1 + cos(n phi - d)] (kcal/mol, deg); K = PK / IDIVF"]
    L += rows("dihe", lambda k, v: " ".join(f"{x:3s}" for x in k) + "  " + "  ".join(f"{K:.10g} {n} {d:g}" for K, n, d in v))
    L += ["", "[impropers]", "# t1 t2 tc t4  K d n   E = K [1 + d cos(n phi)] (LAMMPS cvff); tc the central atom; from PK, phase, n"]
    L += rows("impr", lambda k, v: " ".join(f"{x:3s}" for x in k) + f"  {v[0]:g} {1 if abs(v[1]) < 1e-6 else -1} {v[2]}")
    for s in ("impr",):
        for k, v in tab[s].items():
            assert abs(v[1]) < 1e-6 or abs(v[1] - 180.0) < 1e-6, (k, v)
    return "\n".join(L) + "\n\n[references]" + references


BOND_LENGTHS = ["# E1 E2 r(A): two atoms of these elements nearer than r are bonded (step 1)."]

if __name__ == "__main__":
    out = amber.args()[0]
    frc = [FRCMOD()] if os.path.isfile(FRCMOD()) else []
    print("checked against ParmEd: types, bonds, angles, dihedrals, impropers =", check(frc))
    old = open(out).read() if os.path.isfile(out) else ""
    refs = old.split("[references]", 1)[1] if "[references]" in old else "\n# oligomers (examples/gaff2/make_refs.py)\n"
    if "[bond_lengths]" in old:                                # keep the bond lengths written by hand
        bl = old.split("[bond_lengths]", 1)[1].split("\n[", 1)[0].strip("\n").splitlines()
        BOND_LENGTHS[:] = bl
    open(out, "w").write(library(refs, frc))
    print(out, open(out).read().count("\n"), "lines")
