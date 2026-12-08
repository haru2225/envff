# Example: silica surfaces and amorphous silica with ClayFF (`clayff`, `clayff_oplsaa`)

ClayFF types bulk quartz and cristobalite with the references of the clay minerals (`../clayff_minerals`). A silica surface in water also has silanols, Si–OH. The O of a silanol is bonded to one Si and one H, and no clay reference has such an O, so envff stopped on every silanol. This example adds hydroxylated silica slabs to the references of `clayff` and `clayff_oplsaa`, and tests other silica slabs, alone, in water and with a polymer.

The right answer is the one of the other clay examples: the ClayFF types of the bond-graph rule and the charges of Table 1 of Cygan et al. (2004) (`envff_cui.core.clayff_answer`). In silica the rule gives `st` to Si, `ob` to an O bonded to two Si, `oh` to an O bonded to one Si and one H, and `ho` to the H. With the charges st +2.1, ob −1.05, oh −0.95 and ho +0.425, every slab here is neutral: each Si has four O, and each O has two Si or one Si and one H. The rule was used as it was; `src/envff_cui` was not changed.

```
python make_glass.py 1; python make_glass.py 2   # the two BKS glasses (already in structures/)
python make_surfaces.py                         # the 12 slabs (already in structures/)
python make_refs.py                             # the 4 references (already in src/envff/libraries/clayff*/silica/)
python run.py                                   # the tests: surfaces, water, md, polymer, recheck -> results.json
```

`make_surfaces.py` needs scipy (the minimum cut). The glasses, the relaxation of the slabs and the tests need the LAMMPS Python module, and the tests also need packmol. The results here were made with LAMMPS 22 Jul 2025, packmol 21.0.1, ASE 3.29.0 and scipy 1.17.1.

## Structures

### Crystal faces

The α-quartz (mp-7000) and α-cristobalite (mp-7029) cells are those of `../clayff_minerals/structures/`. For a face (h k l), `silica.oriented` finds the smallest cell with two vectors in the plane, and `make_surfaces.py` cuts it at the plane that breaks the fewest Si–O bonds. Each broken bond is hydrolysed: the O keeps its Si and gets an H, and the Si gets a new O, where the lost O was, with an H. Each H is put 1.0 Å from its O, at a Si–O–H angle of 115°, and turned to be as far as possible from the other atoms. The slab is repeated to at least 20 Å in the plane, is at least 15 Å thick and has 15 Å of vacuum. Last, the H are minimised with ClayFF while the Si and O stay where they are.

### Glass

`make_glass.py` makes amorphous silica with BKS (van Beest, Kramer and van Santen, Phys. Rev. Lett. 64, 1955 (1990)), written by hand in a LAMMPS table. It does not use the `bks` library of envff. The table has the BKS charges Si +2.4 and O −1.2, and Buckingham Si–O and O–O terms cut at 5.5 Å and shifted to zero there (Vollmayr, Kob and Binder, Phys. Rev. B 54, 15808 (1996)). Below 1.3 Å (Si–O) and 1.7 Å (O–O), where the Buckingham term turns over, an r⁻¹² wall replaces it. The Coulomb sum uses PPPM (8 Å, 10⁻⁴).

Each glass has 1,200 atoms: cristobalite (5 × 5 × 4 cells) scaled to a cube of 26.3 Å (2.20 g/cm³). It is melted at 6000 K for 20 ps, cooled to 300 K in 190 ps (3 × 10¹³ K/s), held at 300 K for 10 ps and minimised (NVT, 1 fs). Glass 1 (seed 1) is the reference glass. Glass 2 (seed 2) is only used for tests.

A fast quench leaves some coordination defects. Glass 1 has 1 Si with 5 O, 3 O with 3 Si and 2 O with one Si, and glass 2 has 1 Si with 3 O and 1 O with one Si (a bridge that opened). `silica.repair` mends them before a glass is cut. It takes out a Si with 5 or 3 O, and for an O with 3 Si (or with 2 Si and an H), the Si that is farthest from it. Each O left with one Si gets an H. These are silanols inside the slab, typed `oh` and `ho` like those of the surface.

The cut is made at c = 0 or c = 0.5 of the cube, in one of two ways:

- **as the plane falls**: each atom goes with its side of the plane. An O whose Si are all across the plane goes over to them, and so does a Si with 3 or 4 of its O across.
- **with the fewest broken bonds**: a minimum cut of the Si–O bond graph (scipy `maximum_flow`). The atoms within 3 Å of the plane may go to either face.

ClayFF has no Si–O bond. A strained Si–O–Si bridge of the glass can open when the slab is relaxed with ClayFF, which leaves an O with one Si and no H and a Si with three O. So `silica.relax_mended` relaxes each glass slab with ClayFF in vacuum: it minimises all atoms, runs 20 ps of NVT at 300 K and minimises again. If a bridge has opened, it mends the slab with `silica.repair` again, and it repeats this until no bridge opens. The glass 1 slabs took 2 rounds and the glass 2 slabs took 3. The relaxation took out 4 Si from each glass 1 slab and 8 from each glass 2 slab, on top of the 4 and 1 Si taken out for the defects of the quench. The O that these Si leave behind become silanols inside the slab, 32 to 36 per slab. Minimisation alone is not enough: a `glass_1_b` relaxed that way opened a bridge in its MD with water after 6 ps.

## References added to `clayff` and `clayff_oplsaa` (`make_refs.py`)

| Reference | Made from | Atoms | Silanols | OH/nm² | Q1 / Q2 / Q3 / Q4 Si |
|---|---|---|---|---|---|
| `quartz_001` | α-quartz, (0 0 1) | 825 | geminal, Si(OH)₂ | 9.56 | 0 / 50 / 0 / 175 |
| `quartz_101` | α-quartz, (1 0 1) | 1,020 | single, SiOH | 5.90 | 0 / 0 / 80 / 220 |
| `cristobalite_101` | α-cristobalite, (1 0 1) | 810 | single | 4.72 | 0 / 0 / 60 / 180 |
| `glass_1_a` | glass 1, minimum cut at c = 0.5 | 1,332 | single and geminal, and 32 inside | 5.21 | 1 / 13 / 75 / 303 |

The crystal slabs are 18 to 19 Å thick and 25 to 29 Å wide. The glass slab is 31 Å thick and 26 Å wide. For `glass_1_a`, 8 Si were taken out: 4 for the defects of the quench and 4 for the bridges that opened in the first 20 ps of ClayFF. The second round opened none. The 4 references add 416 SOAP rows to `clayff` (2070 → 2486 rows): 91 st, 272 ob, 38 oh and 15 ho.

Each reference is written like the other references: a LAMMPS data file with the types of the bond-graph rule and the charges of Table 1, in `src/envff/libraries/clayff/silica/` and `src/envff/libraries/clayff_oplsaa/silica/`. Both libraries list them with prune 0.999, after the basal slabs. Unlike the basal slabs, they add rows, because no silica crystal was a reference before.

Before these references, `clayff` stopped on every silanol O and its H. For example, quartz (1 0 0) in vacuum, with 80 silanols, stopped with:

```
160 atoms are not in the library clayff: O35: bonded to H1 Si1, but its type obts has Al1 Mg3 or Al1 Si1 or Al3
(similarity 0.837); O36: bonded to H1 Si1, but its type obts has Al1 Mg3 or Al1 Si1 or Al3 (similarity 0.826); ...
```

The bond lengths of the libraries stay as they were. They still lie between the longest bond and the shortest distance that is not a bond in the references. For Si–O (2.41 Å), the longest bond is still 1.726 Å (in a clay mineral), and the shortest non-bonded distance is now 2.763 Å (in the glass slab; it was 3.032 Å). For H–O (1.25 Å), the longest bond is now 1.059 Å, and the nearest H…O that is not a bond is now 1.495 Å, a hydrogen bond of a silanol of the glass slab (it was 1.050 Å and 1.633 Å).

## Results (`results.json`)

All the tests are slabs that are not references: 5 other crystal faces and 3 other glass slabs (glass 2, cut both ways, and glass 1 cut as the plane falls).

### Slabs in vacuum (`run.py surfaces`)

| Slab | Made from | Atoms | OH/nm² | Q1 / Q2 / Q3 / Q4 Si | Wrong type or charge | Smallest similarity |
|---|---|---|---|---|---|---|
| `quartz_100` | α-quartz, (1 0 0) | 840 | 7.49 | 0 / 20 / 40 / 180 | 0 | 0.997 |
| `quartz_011` | α-quartz, (0 1 1) | 1,020 | 5.90 | 0 / 0 / 80 / 220 | 0 | 0.998 |
| `quartz_110` | α-quartz, (1 1 0) | 1,500 | 8.65 | 0 / 60 / 40 / 320 | 0 | 0.991 |
| `cristobalite_001` | α-cristobalite, (0 0 1) | 1,050 | 8.08 | 0 / 50 / 0 / 250 | 0 | 0.995 |
| `cristobalite_100` | α-cristobalite, (1 0 0) | 810 | 5.82 | 0 / 0 / 60 / 180 | 0 | 0.998 |
| `glass_2_a` | glass 2, minimum cut at c = 0.5 | 1,344 | 5.79 | 0 / 16 / 82 / 293 | 0 | 0.990 |
| `glass_2_b` | glass 2, as the plane falls at c = 0 | 1,374 | 7.10 | 5 / 24 / 67 / 294 | 0 | 0.976 |
| `glass_1_b` | glass 1, as the plane falls at c = 0 | 1,371 | 7.10 | 7 / 23 / 63 / 299 | 0 | 0.995 |

### Slabs in water (`run.py water`)

Each slab gets 25 Å of water above it, to its periodic image (packmol, tolerance 2 Å, seed 1, 1 g/cm³). The whole system is typed with `clayff`. Then it is minimised in LAMMPS with the force field that envff wrote.

| Slab | Water molecules | Atoms | Wrong type or charge | Smallest similarity | Minimisation |
|---|---|---|---|---|---|
| `quartz_100` | 446 | 2,178 | 0 | 0.997 | energy tolerance / energy tolerance |
| `quartz_011` | 567 | 2,721 | 0 | 0.998 | energy tolerance / energy tolerance |
| `quartz_110` | 773 | 3,819 | 0 | 0.991 | energy tolerance / energy tolerance |
| `cristobalite_001` | 517 | 2,601 | 0 | 0.995 | energy tolerance / energy tolerance |
| `cristobalite_100` | 430 | 2,100 | 0 | 0.998 | energy tolerance / energy tolerance |
| `glass_2_a` | 577 | 3,075 | 0 | 0.990 | energy tolerance / energy tolerance |
| `glass_2_b` | 577 | 3,105 | 0 | 0.976 | energy tolerance / energy tolerance |
| `glass_1_b` | 577 | 3,102 | 0 | 0.995 | energy tolerance / energy tolerance |

### MD at 300 K (`run.py md`)

Each slab in water is minimised again and run with NVT at 300 K (0.5 fs, PPPM 10⁻⁴): 1 ps to relax, then 5 ps with a frame written every 1 ps. Each frame is typed again from its positions and cell alone and compared with the types and charges of the start.

| Slab in water | Atoms | Atoms typed in the 5 frames | Wrong type or charge | Frames that stop | Smallest similarity | Mean T (K) |
|---|---|---|---|---|---|---|
| `quartz_100` | 2,178 | 10,890 | 0 | 0 | 0.990 | 299.1 |
| `quartz_011` | 2,721 | 13,605 | 0 | 0 | 0.991 | 299.4 |
| `quartz_110` | 3,819 | 19,095 | 0 | 0 | 0.967 | 300.2 |
| `cristobalite_001` | 2,601 | 13,005 | 0 | 0 | 0.989 | 298.3 |
| `cristobalite_100` | 2,100 | 10,500 | 0 | 0 | 0.990 | 300.4 |
| `glass_2_a` | 3,075 | 15,369 | 0 | 3 (2 atoms each) | 0.967 | 301.0 |
| `glass_2_b` | 3,105 | 15,525 | 0 | 0 | 0.971 | 299.1 |
| `glass_1_b` | 3,102 | 15,510 | 0 | 0 | 0.986 | 301.3 |

**The stops of `glass_2_a`.** ClayFF has no Si–O bond, so only charges and LJ hold a Si of the glass in place, and a Si can move from one O to another. Next to one silanol inside `glass_2_a` (O759), a Si leaves the bridging O831 and binds to the silanol O. That leaves O831 with one Si and no H, and leaves either a Si with three O or O759 with two Si and an H. None of these is a silica environment of ClayFF, so envff stops and names the two atoms. In water this happens in frames 3 to 5, for example:

```
frame 4: 2 atoms are not in the library clayff: O759: bonded to H1 Si2, but its type oh has Al1 Fe1 H1 or Al2 H1 or
Al3 H1 or Fe2 H1 or Fe3 H1 or H1 Mg3 or H1 Si1 (similarity 0.984); O831: bonded to Si1, but its type ob has Al1 Fe1 Si1
or Al2 Si1 or Al3 or Al4 or Fe2 Si1 or Fe3 or Fe4 or Mg3 Si1 or Si2 (similarity 0.939). ...
```

The 60 ps of relaxation in vacuum did not open this site. When a stop names every atom that is not in the library, `run.py` types the frame again with `strict=False`, leaves out the named atoms and compares the others with the start. Those other atoms are in the table above, and none of them is wrong. A glass slab for a long ClayFF run is safer when such sites are mended first, by a longer relaxation in water. Otherwise envff stops on the frame that has one and names the atoms, so it never writes a wrong type.

### Silica, water and a polymer (`run.py polymer`, `clayff_oplsaa`)

The PVA chain of the OPLS-AA tests (`examples/oplsaa/test/chain_PVA.extxyz`: 20 units, 142 atoms, a coil of 16 × 16 × 9 Å, with Foyer's types and charges) lies 3 Å above `glass_2_a`, with 741 water molecules in the 35 Å above the slab (3,709 atoms, packmol). The PEO chain of the same tests is a straight 76 Å chain, longer than the slab is wide, so PVA was used. The right answer is the bond-graph rule for the silica and the water, and Foyer's types and charges for the chain.

| | Atoms | Wrong type or charge | Smallest similarity |
|---|---|---|---|
| silica + water + PVA, `clayff_oplsaa` | 3,709 | 0 | 0.984 |
| its 5 MD frames at 300 K (as in `md`) | 18,535 of 18,545 | 0 | 0.959 |

envff tells the silanols of the silica (`oh`, `ho`) from the alcohol groups of PVA (`opls_154`, `opls_155`). The written force field minimises in LAMMPS, and both stages stop at the energy tolerance. All 5 MD frames stop on 2 atoms, at the same site of `glass_2_a` as in water (O759, O831, and in frame 5 a Si with three O). The other atoms of each frame are typed right.

### The tests of clayff 2.1.0, again (`run.py recheck`)

The tests of the earlier `clayff` that are quick to run were typed again with the silica references. Their results did not change, except that quartz and cristobalite are now closer to a reference:

| Test | Atoms | Wrong type or charge | Smallest similarity |
|---|---|---|---|
| the 18 crystals of `../clayff_minerals` | 162–672 each | 0 | 0.906 (an Al(OH)₃ polymorph, as before); quartz 1.000 and cristobalite 0.9995, up from 0.979 and 0.980 |
| the stop of `../clayff_minerals` (Mg nontronite) | | still stops | |
| the 19 MD frames with water of `../clayff/water_md_frames.py` | 22,051 | 0, no frame stops | 0.939, as before |

## Not included

- **Ionised silanols (SiO⁻).** Above its point of zero charge (about pH 2 to 4), a silica surface in water carries some SiO⁻. ClayFF (Cygan et al. 2004) has no type or charge for an O bonded to one Si and no H. Such O are left out of the references, so envff stops on one and names it. They need a charge model that ClayFF does not give.
- **4.6 OH/nm² on the glass.** About 4.6 OH/nm² is the silanol density of fully hydroxylated amorphous silica (Zhuravlev, Colloids Surf. A 173, 1 (2000)). Each Si–O bond a cut breaks gives one silanol on each face. Even the minimum cut of glass 1 leaves 5.2 to 5.9 OH/nm², depending on the plane, so the reference glass slab has 5.21 OH/nm². A lower density needs pairs of neighbouring silanols to condense (Si–OH + HO–Si → Si–O–Si + H₂O), and that was not done. The references still cover 4.7 OH/nm² (cristobalite (1 0 1)), and the glass slab has Q2, Q3 and Q4 Si.
- **Models of other force fields.** No IFF silica model, and nothing made from one, was used. The silica here is made only from the crystal cells of `../clayff_minerals` and the BKS glasses of `make_glass.py`.
