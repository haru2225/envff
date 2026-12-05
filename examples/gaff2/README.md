# Polymers with GAFF2 and GAFF (`gaff2`, `gaff`)

The library `gaff2` assigns the types of GAFF2, the second general AMBER force field, and charges that stand in for AM1-BCC. It works from the SOAP of each atom alone, with no SMARTS and no bond orders. The parameters come from `gaff2.dat` of AmberTools 26 (version 2.2.30, October 2025), with 5 torsions that parmchk2 adds for the amide of nylon 6. The 192 reference structures are oligomers of 21 polymers and of 4 pairs of them (copolymers). Their types come from antechamber (`-at gaff2`). Their charges come from bond charge increments fitted to AM1-BCC (see [Charges](#charges)).

The library `gaff` is the same for GAFF, the first version (`gaff.dat` 1.81 of AmberTools 26). It has the same reference structures, typed by antechamber with `-at gaff` (see [GAFF](#gaff)).

GAFF and GAFF2: J. Wang, R. M. Wolf, J. W. Caldwell, P. A. Kollman and D. A. Case, J. Comput. Chem. 25, 1157 (2004), and the files `gaff.dat` and `gaff2.dat` of AmberTools. AM1-BCC: A. Jakalian, D. B. Jack and C. I. Bayly, J. Comput. Chem. 23, 1623 (2002).

This folder makes the libraries and tests them in three ways:
- the types and charges against antechamber and the increments;
- the forces against GAFF2 (and GAFF) in OpenMM, from the prmtop of tleap;
- a melt MD in LAMMPS, against the measured densities of Fetters, Lohse, Richter, Witten and Zirkel (Macromolecules 27, 4639 (1994)).

The polymers are listed in `polymers.POLYMERS`:
- PE, atactic PP, PIB, cis-1,4-PB and cis-1,4-PI;
- PEO and polyoxymethylene (POM), with CH3O ends;
- atactic PMMA, PMA, PVA, PAN, PS, PVC and poly(vinyl acetate) (PVAc);
- PTFE, and poly(vinylidene fluoride) (PVDF) with CH3 ends;
- poly(L-lactic acid) (PLA) and poly(ε-caprolactone) (PCL), with an acetyl end and a methyl ester end;
- poly(ethylene terephthalate) (PET), with a CH3O end and a methyl ester end;
- nylon 6 (PA6), with an acetyl end and an N-methyl amide end;
- bisphenol A polycarbonate (PC), with a CH3O end and a methyl carbonate end.

The first 11 are those of `../oplsaa`. The copolymers are ethylene–propylene, MMA–MA, styrene–MMA and vinyl chloride–vinyl acetate.

## Charges

AM1-BCC gives each molecule its own charges. They depend on the whole molecule, and a little on its conformation. envff needs a charge that follows from the atom's surroundings, and every molecule must come out with a whole-number charge. So the charges here are bond charge increments, as in MMFF94:
- Each bond carries an increment b. The atom on one side gets +b and the atom on the other side −b. An atom's charge is the sum over its bonds. So every molecule is exactly neutral, whatever its length, ends and units.
- The increment depends on the GAFF2 types of the two atoms. Two atoms of the same type have no increment between them. There are 22 increments for the 21 polymers (`bci.json`). For example, c3–hc is −0.0455 e, so the H of PE is +0.0455 e and the C of its CH2 is −0.091 e.
- An atom's charge then follows from its type and the types of its bonded atoms. The SOAP of the library sees these.

The increments are fitted by least squares to the AM1-BCC charges of capped oligomers (`make_charges.py`, `am1bcc.json`). For each polymer, two oligomers are in the fit: n and n + 1 repeat units, with n = 5, or 3 for PET and PC. antechamber computes their AM1-BCC charges, after an AM1 geometry optimisation by sqm. All 42 are fitted at once, so a bond has one increment in every polymer. A longer oligomer of 19 of the polymers (n + 2) and two short random copolymers are kept out of the fit, as a check. The longer oligomers of PA6 and PC were left out, because sqm takes too long for them.

| | Fit: 42 oligomers, 2,721 atoms | Check: 21 molecules, 1,530 atoms |
|---|---|---|
| RMS difference from AM1-BCC | 0.028 e | 0.028 e |
| Largest difference | 0.139 e | 0.094 e |

The RMS difference per polymer goes from 0.007 e (PB) to 0.048 e (PVDF). The largest differences are where one increment must serve two chemistries:
- the carbonyl O of the amide of PA6 is −0.52 e here and −0.65 e in AM1-BCC, because c–o is shared with the esters;
- the CH2 C of PVDF, between two CF2, is −0.09 e here and −0.18 e in AM1-BCC, because c3–hc is shared with PE;
- the ether O of PET and the O of the carbonate of PC differ by 0.07–0.08 e.

Finer labels were tried as well (`results/charges.json`, `other_labels`). If an atom's label is its type and the types of its bonded atoms, the RMS difference is 0.014 e. With a label two bonds deep, it is 0.004 e. But then an atom's charge depends on atoms 2 or 3 bonds away, and the SOAP does not resolve this well enough. Two reference atoms with charges 0.001–0.01 e apart are often equally near, and a molecule then comes out with a charge that is not whole. Of the 67 test structures without the cells, 14 stopped with labels one bond deep (with the finer SOAP below), and 56 with labels two bonds deep (with the SOAP of `oplsaa`). With the type increments, none stopped.

## Parameters

`make_library_txt.py` converts `gaff2.dat` to the library format. It checks every value against ParmEd's reading of the same files:
- **Types:** the 98 types of `gaff2.dat` with LJ parameters. σ = 2^(5/6) R*, where the file gives R* = R_min/2.
- **LJ:** cut at 12 Å with the tail correction, PPPM 1e-5. The mixing is Lorentz–Berthelot (arithmetic σ, geometric ε), as in AMBER.
- **1-4 pairs:** `special_bonds lj 0 0 0.5 coul 0 0 0.8333333333`, which is SCNB 2.0 and SCEE 1.2 of AMBER.
- **Bonds and angles:** harmonic. AMBER writes the 1/2 into K, as LAMMPS does.
- **Torsions:** `dihedral_style fourier`, with K = PK/IDIVF. All the terms of one torsion go in one row. X is any type, as in AMBER.
- **Impropers:** `improper_style cvff`, K [1 + d cos(n φ)], with d = +1 for a phase of 0° and −1 for 180°. The third atom is the central one, as in AMBER.

**parmchk2.** `gaff2.dat` has every term of the references except 5 torsions around the amide N of nylon 6. GAFF2 2.2 types this N as `ns`, and the file has no torsions for some of its neighbours. parmchk2 gives them by analogy with `n` (`frcmod.polymers`). The library writes these rows first, so they win over a row of `gaff2.dat`, as when tleap loads a frcmod after `gaff2.dat`. The terms of a torsion with several terms must stay in their order in the frcmod file, and `make_library_txt.py` stops if they do not. parmchk2 also suggests impropers by analogy, but its choice depends on the atom order of the molecule: the ester `c3-o-c-os` got 1.1 kcal/mol in PLA and 10.5 kcal/mol in PVAc. So these are left out. The impropers are those of `gaff2.dat` alone, as tleap gives them without a frcmod.

**Order of the improper atoms.** The energy of an improper depends on the order of its outer atoms. tleap takes the order of the parameter row. Where two positions of the row have the same entry (two wildcards, or a type twice), it puts the atoms there in increasing index. envff now does the same (`src/envff/molecular.py`). Before this change, the impropers of the esters (`X-X-c-o`) of PMMA, PET, PC and PLA differed from tleap's.

**SOAP.** The library uses a finer SOAP than `oplsaa`: n_max 6 and l_max 4, in place of 4 and 3. With the coarser one, the H of a PMA backbone CH and the H of a PVAc CH–O were only 0.002 apart in similarity, and one H of the VC–VAc copolymer took the wrong type. The table has 12,696 rows of 3,330 numbers. It takes about 25 s to build, once; then it is cached.

## Files

| File | What it does |
|---|---|
| `polymers.py` | The SMILES of the chains, the 3D structures (Open Babel), the structure files and the amorphous cells (packmol). |
| `amber.py` | antechamber (types and AM1-BCC charges), the bond charge increments, and GAFF2 or GAFF in OpenMM: the prmtop of tleap read by ParmEd, minimisation and MD in vacuum. |
| `make_charges.py` | AM1-BCC charges of the oligomers (`am1bcc.json`), the fit of the increments (`bci.json`) and `results/charges.json`. |
| `make_library_txt.py` | Writes the parameters of `src/envff/libraries/gaff2.txt` from `gaff2.dat` and `frcmod.polymers`, and checks them against ParmEd. |
| `make_refs.py` | Makes the references (`src/envff/libraries/gaff2/`) and the test structures (`test/`). It also writes `frcmod.polymers`. Given polymers, it makes only theirs and keeps the others. |
| `make_cells.py` | Makes the 7 amorphous cells of `test/`. The chains are made compact by MD at 600 K in a sphere, packed by packmol at 0.25 g/cm³, and minimised. |
| `set_charges.py` | Gives the references and test structures the charges of `bci.json` again after a new fit, without building them again. |
| `test_typing.py` | Runs envff on every test structure, given only the elements and coordinates, and compares with the types of antechamber and the charges of the increments. Writes `results/typing.json`. |
| `forces.py` | The force on every atom from the files envff writes (LAMMPS, `run 0`) and from GAFF2 in OpenMM (tleap's prmtop of the same molecules, read by ParmEd). Writes `results/forces.json`. |
| `md_lammps.py` | NPT MD of the PE, PP and PIB melts in LAMMPS with the files of envff, and every frame typed again. Writes `md/` and `results/md.json`. |
| `make_gaff.py` | The library `gaff` from the structures of `gaff2` (see [GAFF](#gaff)). Its files are in `gaff/`. |

## Requirements

- **Tests:** envff (this repository) and the LAMMPS Python module.
- **Library, references, test structures and OpenMM side:** AmberTools (antechamber, sqm, parmchk2, tleap and packmol), ParmEd, OpenMM, RDKit and Open Babel, all from conda-forge. The versions used were AmberTools 26.0, OpenMM 8.6.1, ParmEd 4.3.1, RDKit 2026.09.3, Open Babel 3.2.1 and LAMMPS 22 Jul 2025.
- **Open Babel's `--gen3d` is not deterministic.** A new run of `make_refs.py` gives other structures, which are just as good. The structures that were used are in the repository. Now and then Open Babel builds a bond through a ring, which no minimisation undoes. This happened to a PC 5-mer, a PS chain, a styrene–MMA copolymer and two PP chains of a cell. `amber.built` checks for a bond longer than 2.0 Å (1.3 Å with an H) and builds the chain again.

## Commands

```bash
cd examples/gaff2
# the library (AmberTools environment)
python make_charges.py --jobs=3                 # AM1-BCC (sqm: about a minute for 80 atoms) and the increments
python make_library_txt.py ../../src/envff/libraries/gaff2.txt
python make_refs.py ../../src/envff/libraries test    # all; or only some: ... test PS PC
python make_cells.py test                       # a cell that exists is kept
# typing (envff)
python test_typing.py test WORK results/typing.json
# forces (envff, the LAMMPS Python module and the AmberTools environment)
python forces.py test WORK results/forces.json
# melt MD
python md_lammps.py WORK 300 PE PP PIB
# GAFF
python make_charges.py --ff=gaff                # the same AM1-BCC charges, the GAFF types: gaff/bci.json
python make_gaff.py ../../src/envff/libraries   # gaff/ references, gaff.txt, gaff/test
python test_typing.py --ff=gaff gaff/test WORK gaff/results/typing.json
python forces.py --ff=gaff gaff/test WORK gaff/results/forces.json
```

## References of the library

There are 192 structures, with 16,262 atoms:
- for each of the 21 polymers, 8 structures, as in `oplsaa`: a 5-mer and an 8-mer as built (an extended chain from Open Babel, minimised with GAFF2), a 5-mer of another tacticity after 10 ps of MD at 413 K in vacuum, and 5 frames (10 to 50 ps) of MD at 413 K in vacuum of another 8-mer, which folds up. PET and PC, whose repeat units have 22 and 33 atoms, have 3-mers and 5-mers in place of the 5-mers and 8-mers;
- for each of the 4 pairs of copolymers, 6 structures of 8-mers. Their sequences, AABABBBA, BBABAAAB, ABBAABAA and BAABBABB, hold every triad of units and every pair of units at each end. One is as built, one is after 10 ps at 413 K, three are frames of MD at 413 K, and one more is as built.

Each reference carries its bonds as well as its types and charges. The bond length of each pair of elements lies between the longest bond and the shortest distance of two atoms not bonded in the references:

| Pair | Longest bond (Å) | Shortest not bonded (Å) | Bond length (Å) |
|---|---|---|---|
| C–C | 1.699 | 2.240 | 1.97 |
| C–Cl | 1.902 | 2.501 | 2.20 |
| C–F | 1.430 | 2.194 | 1.81 |
| C–H | 1.228 | 1.799 | 1.51 |
| C–N | 1.529 | 2.333 | 1.93 |
| C–O | 1.555 | 2.210 | 1.88 |
| H–N | 1.063 | 1.949 | 1.51 |
| H–O | 1.027 | 1.642 | 1.25, by hand (halfway: 1.33) |

The lengths are halfway, except H–O, which is set by hand as in `oplsaa`. In MD at 300 K, the H of a hydrogen bond comes to 1.43–1.50 Å from an O it is not bonded to, while an O–H bond stretches to 1.12 Å.

## Results

### Types and charges (`results/typing.json`)

None of these structures is a reference.

| Structures | Atoms | Wrong types | Wrong charges | Lowest similarity |
|---|---|---|---|---|
| 21 long chains: PE C100, PET and PC 8 units, PA6 and PCL 12, the others 20, with another tacticity than the references | 89–322 | 0 | 0 | 0.940–1.000 |
| the same after 10 ps at 413 K in vacuum | 89–322 | 0 | 0 | 0.957–0.992 |
| the same after 10 ps at 600 K in vacuum | 89–322 | 0 | 0 | 0.946–0.991 |
| 4 random copolymers: ethylene–propylene (30 units), MMA–MA (20), styrene–MMA (16) and VC–VAc (20) | 170–272 | 0 | 0 | 0.978–0.990 |
| 7 amorphous cells of 6 chains: PE, PP, PS, PMMA, PET, PA6 and PVA, periodic | 846–2,172 | 0 | 0 | 0.948–0.987 |

In total, the 74 structures hold 24,431 atoms, and every one gets the type of antechamber and the charge of the increments. No torsion is left without parameters.

### Forces (`results/forces.json`)

`forces.py` compares the forces of the files envff writes (LAMMPS) with those of tleap's prmtop of the same molecules (OpenMM, Reference platform). In vacuum there is no cutoff. In the cells, both use Ewald or PME at 1e-8 and an LJ cutoff of 12 Å, with no tail correction. All 74 structures are compared.

For 59 of the 74 structures, the forces agree on every atom. The RMS difference is at most 8e-5 kcal/mol/Å, and the largest difference is 3e-4 kcal/mol/Å. The RMS force is 0.02–0.8 kcal/mol/Å for the minimised chains and cells, and 21–33 kcal/mol/Å for the MD frames. The largest energy difference of a kind of term is 0.002 kcal/mol: the angles of a cell, because the prmtop rounds the angle parameters.

The other 15 differ because tleap itself is not consistent:
- **Torsions with their own row (PTFE and PA6, 7 structures).** `gaff2.dat` has the rows `f-c3-c3-f` (1.81 kcal/mol, n = 2) and `c3-c3-c3-ns` (0.23 kcal/mol, n = 2). tleap adds the generic row `X-c3-c3-X` (0.156 kcal/mol, n = 3) to most copies of these torsions, but not to all of them. It adds it to 158 of the 160 in the PTFE 20-mer and to 10 of the 12 in C3F8, but to none in C2F6 and none in a short amide. envff writes the row of the torsion alone, as `gaff2.dat` gives it and as ParmEd reads it. With the extra terms of tleap taken out on the OpenMM side (`amber.tleap_extra`), these structures agree like the others, with an RMS difference of at most 5e-5 kcal/mol/Å. With them, the torsion energy of PTFE differs by 2.6 kcal/mol (minimised chain) to 7.3 kcal/mol (600 K frame), and the largest force difference is 1.2 kcal/mol/Å.
- **Impropers of aromatic rings with an sp3 C (8 structures: the PS and PC chains and their MD frames, the PS cell and the styrene–MMA copolymer).** For the row `ca-ca-ca-c3`, tleap puts the atoms of the first ring of a molecule in the order of the row, and those of the other rings in another order. envff gives every ring the order of the row. The improper energy differs by up to 0.06 kcal/mol, out of 0.06–13 kcal/mol. The largest force difference is 0.04 kcal/mol/Å for the minimised chains and 0.9 kcal/mol/Å for the 600 K frame of PC.

### Melt MD (`results/md.json`)

`md_lammps.py` takes the PE, PP and PIB melts of `../oplsaa/md` (equilibrated with OPLS-AA at 413 K and 1 bar), gives them their GAFF2 types and charges, and runs 300 ps of NPT MD at 413 K and 1 atm in LAMMPS with the files of envff (Nosé–Hoover, 1 fs, PPPM 1e-5). envff builds the force field from the elements, positions and box alone. The density is the mean of the last 150 ps, with the standard error of 5 blocks. Every frame (one every 10 ps, 31 per melt) is typed again from its elements, positions and box.

| Melt | Atoms | Density, envff GAFF2 (g/cm³) | Measured (g/cm³) | Frames typed | Wrong atoms | Lowest similarity |
|---|---|---|---|---|---|---|
| PE (9 × C100) | 2,718 | 0.778 (0.003) | 0.785 | 31 | 0 | 0.975 |
| PP (6 × 50 units) | 2,712 | 0.785 (0.001) | 0.791 | 31 | 0 | 0.963 |
| PIB (6 × 40 units) | 2,892 | 0.823 (0.002) | 0.849 | 31 | 0 | 0.977 |

The numbers in brackets are standard errors. The measured densities are those of Fetters et al. at 413 K, for long chains; the MD chains are short. PE is 1% below the measured density and PIB 3% below. PP was still rising slowly: its density over 50 ps blocks went from 0.772 to 0.789 g/cm³. The runs are short, and no other code was run on the same melts with GAFF2, so this compares GAFF2 with experiment, not envff with another code. The forces test above is the check that envff writes GAFF2 as tleap does. All 93 frames get the types and charges of the start, and none stops.

## GAFF

`make_gaff.py` makes the library `gaff` from the structures of `gaff2`. antechamber types each molecule again with `-at gaff`. The GAFF and GAFF2 types of these polymers differ only at the amide N of nylon 6, which is `n` in GAFF (66 atoms of the references). `make_charges.py --ff=gaff` fits the increments to the same AM1-BCC charges. These do not depend on the GAFF types, since antechamber gives the atoms their own AM1-BCC types for the bond charge corrections. The fit is the same as for GAFF2 (RMS 0.028 e). `gaff.dat` has every term of the references, so there is no frcmod. The bond lengths and the SOAP are those of `gaff2`.

The tests of `gaff2` were run for `gaff` too, on the same 74 structures (`gaff/test`, typed with `-at gaff`):
- **Types and charges** (`gaff/results/typing.json`): every one of the 24,431 atoms gets the GAFF type of antechamber and the charge of the increments. No structure stops. No torsion is left without parameters.
- **Forces** (`gaff/results/forces.json`): GAFF in OpenMM, from tleap with `leaprc.gaff`. For 66 of the 74 structures, the RMS difference is at most 7e-5 kcal/mol/Å, and the largest difference 2.4e-4 kcal/mol/Å. `gaff.dat` has no torsion rows like `f-c3-c3-f` of GAFF2, so tleap adds no generic terms here. The other 8 are the PS and PC structures with the improper order of `ca-ca-ca-c3`, with the same differences as for GAFF2.

The structures were minimised and run with GAFF2, not GAFF. This does not matter for the types, charges and forces. No melt MD was run with `gaff`.
