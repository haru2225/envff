# Polymers with GAFF2 and GAFF (`gaff2`, `gaff`)

The library `gaff2` assigns the types of GAFF2, the second general AMBER force field, and charges that stand in for AM1-BCC. It works from the SOAP of each atom alone, with no SMARTS and no bond orders. The parameters come from `gaff2.dat` of AmberTools 26 (version 2.2.30, October 2025), with the torsions that parmchk2 adds for the references (`frcmod.polymers`). The 360 reference structures are oligomers of 29 polymers and of 4 pairs of them (copolymers), capped fragments of an epoxy network, and 38 extra structures (torsion scans and hot frames). Their types come from antechamber (`-at gaff2`). Their charges come from bond charge increments fitted to AM1-BCC (see [Charges](#charges)).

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

Added in envff 2.2.0:
- atactic polyacrylamide (PAM) and atactic poly(acrylic acid) in the acid form (PAA);
- atactic poly(N-vinylpyrrolidone) (PVP);
- poly(ether ether ketone) (PEEK), with CH3O ends;
- the Kapton polyimide of PMDA and ODA (PIM), with an N-methyl imide end and a phenyl end;
- the polyurethane of MDI and 1,4-butanediol (PU), with CH3O ends;
- cellulose (CEL) and chitosan (CHI, with the amine neutral), each with a methyl glycoside end;
- an epoxy network of DGEBA cured with diethylenetriamine (DETA), periodic, with no finite molecule (see [Epoxy network](#epoxy-network)).

PDMS was not added: neither `gaff2.dat` nor `gaff.dat` has a type for Si.

## Charges

AM1-BCC gives each molecule its own charges. They depend on the whole molecule, and a little on its conformation. envff needs a charge that follows from the atom's surroundings, and every molecule must come out with a whole-number charge. So the charges here are bond charge increments, as in MMFF94:
- Each bond carries an increment b. The atom on one side gets +b and the atom on the other side −b. An atom's charge is the sum over its bonds. So every molecule is exactly neutral, whatever its length, ends and units.
- The increment depends on the GAFF2 types of the two atoms. Two atoms of the same type have no increment between them. There are 22 increments for the 21 polymers of envff 2.1.0, and 25 more for the polymers and the epoxy network added in 2.2.0: 47 in all (`bci.json`). For example, c3–hc is −0.0455 e, so the H of PE is +0.0455 e and the C of its CH2 is −0.091 e.
- An atom's charge then follows from its type and the types of its bonded atoms. The SOAP of the library sees these.

The increments are fitted by least squares to the AM1-BCC charges of capped oligomers (`make_charges.py`, `am1bcc.json`). For each polymer, two oligomers are in the fit: n and n + 1 repeat units, with n = 5, or 3 for PET, PC, cellulose and chitosan, and 2 for PEEK, PIM and PU. antechamber computes their AM1-BCC charges, after an AM1 geometry optimisation by sqm. A longer oligomer of each polymer (n + 2) and two short random copolymers are kept out of the fit, as a check.

The fit has two steps, so that a bond has one increment in every polymer and the charges of envff 2.1.0 stay as they were:
1. The 22 increments of the 21 polymers of 2.1.0 are fitted to their 42 oligomers at once. This gives the increments of 2.1.0 again, to the last digit.
2. With these 22 held fixed, the 25 increments of the new pairs of types are fitted to the 16 oligomers of the 8 new polymers and to 6 molecules of the epoxy network: DGEBA, DETA, DETA with one or two opened phenyl glycidyl ethers on a terminal or the middle N (the adducts of the cure), and DGEBA with both epoxides opened by dimethylamine (`epoxy.MODELS`).

| | Molecules | Atoms | RMS difference from AM1-BCC | Largest difference |
|---|---|---|---|---|
| Fit, the 21 polymers of 2.1.0 | 42 | 2,721 | 0.028 e | 0.139 e |
| Check, the 21 polymers of 2.1.0 and 2 copolymers | 23 | 1,849 | 0.028 e | 0.121 e |
| Fit, the 8 polymers of 2.2.0 | 16 | 1,369 | 0.037 e | 0.161 e |
| Check, 7 of the polymers of 2.2.0 | 7 | 819 | 0.036 e | 0.161 e |
| Fit, the epoxy network | 6 | 282 | 0.025 e | 0.061 e |
| Check, the epoxy network: DGEBA with one arm opened by DETA, and DETA with three opened arms | 2 | 152 | 0.025 e | 0.062 e |

The check of 2.1.0 now has the 7-mer of PA6 and the 5-mer of PC as well, which were left out in 2.1.0 because sqm took too long for them; the largest difference of the check, 0.121 e, is the amide O of the PA6 7-mer. The polyimide has no check oligomer: antechamber did not finish the AM1-BCC charges of its 4-mer (161 atoms). It was still running after sqm had ended, on the bond types of the large conjugated system, after 35 h of CPU, and was stopped. Its 2-mer and 3-mer are in the fit, and give the same RMS difference (0.044 e).

The RMS difference per polymer goes from 0.007 e (PB) to 0.048 e (PVDF) for the polymers of 2.1.0. For those of 2.2.0 it is 0.016 e (chitosan), 0.020 e (cellulose), 0.031 e (PU), 0.035 e (PVP), 0.043 e (PAA), 0.044 e (PIM), 0.049 e (PAM) and 0.051 e (PEEK), and 0.017–0.029 e for the molecules of the epoxy network. The largest differences are where one increment must serve two chemistries:
- the carbonyl O of the amide of PA6 is −0.52 e here and −0.65 e in AM1-BCC, because c–o is shared with the esters. The same holds for the amide O of PAM (−0.62 to −0.66 e in AM1-BCC) and the lactam O of PVP (−0.63 to −0.67 e);
- the CH2 C of PVDF, between two CF2, is −0.09 e here and −0.18 e in AM1-BCC, because c3–hc is shared with PE;
- the ether O of PET and the O of the carbonate of PC differ by 0.07–0.08 e;
- the aromatic C next to the ketone of PEEK is −0.04 e here and −0.19 to −0.21 e in AM1-BCC (0.161 e, the largest difference of 2.2.0), because ca–c was fixed by the esters of PET;
- the backbone CH of PAM and PAA, next to the C=O, is −0.06 e here and −0.14 to −0.16 e in AM1-BCC, because c3–c was fixed by PMMA and PMA;
- the aromatic CH of the PMDA ring of PIM is −0.13 e here, as in PS, and −0.01 e in AM1-BCC.

Finer labels were tried as well (`results/charges.json`, `other_labels`). If an atom's label is its type and the types of its bonded atoms, the RMS difference is 0.014 e. With a label two bonds deep, it is 0.004 e (0.006 e with the molecules of 2.2.0, all fitted at once). But then an atom's charge depends on atoms 2 or 3 bonds away, and the SOAP does not resolve this well enough. Two reference atoms with charges 0.001–0.01 e apart are often equally near, and a molecule then comes out with a charge that is not whole. Of the 67 test structures without the cells, 14 stopped with labels one bond deep (with the finer SOAP below), and 56 with labels two bonds deep (with the SOAP of `oplsaa`). With the type increments, none stopped.

## Parameters

`make_library_txt.py` converts `gaff2.dat` to the library format. It checks every value against ParmEd's reading of the same files:
- **Types:** the 98 types of `gaff2.dat` with LJ parameters. σ = 2^(5/6) R*, where the file gives R* = R_min/2.
- **LJ:** cut at 12 Å with the tail correction, PPPM 1e-5. The mixing is Lorentz–Berthelot (arithmetic σ, geometric ε), as in AMBER.
- **1-4 pairs:** `special_bonds lj 0 0 0.5 coul 0 0 0.8333333333`, which is SCNB 2.0 and SCEE 1.2 of AMBER.
- **Bonds and angles:** harmonic. AMBER writes the 1/2 into K, as LAMMPS does.
- **Torsions:** `dihedral_style fourier`, with K = PK/IDIVF. All the terms of one torsion go in one row. X is any type, as in AMBER.
- **Impropers:** `improper_style cvff`, K [1 + d cos(n φ)], with d = +1 for a phase of 0° and −1 for 180°. The third atom is the central one, as in AMBER.

**parmchk2.** `gaff2.dat` has every bond, angle and LJ term of the references, but not every torsion. In 2.1.0, 5 torsions around the amide N of nylon 6 were missing. GAFF2 2.2 types this N as `ns`, and the file has no torsions for some of its neighbours. parmchk2 gives them by analogy with `n` (`frcmod.polymers`). The references of 2.2.0 add 78 more torsions, 121 rows in all: those of the sp3 C in 5- and 6-membered rings (`c5`, `c6`: the pyrrolidone of PVP and the rings of cellulose and chitosan), by analogy with `c3`; those around the amide N of PAM and PU (`nt`, `ns`); those of the amines of the epoxy network (`n7`, `n8`), by analogy with `n3`; and those of the epoxide ring (`cx`, `op`), by analogy with `c3` and `os`. The library writes these rows first, so they win over a row of `gaff2.dat`, as when tleap loads a frcmod after `gaff2.dat`. The terms of a torsion with several terms must stay in their order in the frcmod file, and `make_library_txt.py` stops if they do not. parmchk2 also suggests impropers by analogy, but its choice depends on the atom order of the molecule: the ester `c3-o-c-os` got 1.1 kcal/mol in PLA and 10.5 kcal/mol in PVAc. So these are left out. The impropers are those of `gaff2.dat` alone, as tleap gives them without a frcmod.

**Order of the improper atoms.** The energy of an improper depends on the order of its outer atoms. tleap takes the order of the parameter row. Where two positions of the row have the same entry (two wildcards, or a type twice), it puts the atoms there in increasing index. envff now does the same (`src/envff/molecular.py`). Before this change, the impropers of the esters (`X-X-c-o`) of PMMA, PET, PC and PLA differed from tleap's.

**SOAP.** The library uses a finer SOAP than `oplsaa`: n_max 6 and l_max 4, in place of 4 and 3. With the coarser one, the H of a PMA backbone CH and the H of a PVAc CH–O were only 0.002 apart in similarity, and one H of the VC–VAc copolymer took the wrong type. The table of 2.1.0 had 12,696 rows of 3,330 numbers and took about 25 s to build. With the 360 references of 2.2.0 it has about 23,000 rows and takes about 85 s to build on one core, once; then it is cached. The settings are the same in 2.2.0.

## Files

| File | What it does |
|---|---|
| `polymers.py` | The SMILES of the chains, the 3D structures (Open Babel), the structure files and the amorphous cells (packmol). |
| `amber.py` | antechamber (types and AM1-BCC charges), the bond charge increments, and GAFF2 or GAFF in OpenMM: the prmtop of tleap read by ParmEd, minimisation and MD in vacuum. |
| `make_charges.py` | AM1-BCC charges of the oligomers (`am1bcc.json`), the fit of the increments (`bci.json`) and `results/charges.json`. |
| `make_library_txt.py` | Writes the parameters of `src/envff/libraries/gaff2.txt` from `gaff2.dat` and `frcmod.polymers`, and checks them against ParmEd. |
| `make_refs.py` | Makes the references (`src/envff/libraries/gaff2/`) and the test structures (`test/`). It also writes `frcmod.polymers`. Given polymers, it makes only theirs and keeps the others; `EPOXY` makes the references of the epoxy network, and `EXTRA` the extra references. |
| `make_cells.py` | Makes the 10 amorphous cells of `test/`. The chains are made compact by MD at 600 K in a sphere, packed by packmol at 0.25 g/cm³, and minimised. |
| `set_charges.py` | Gives the references and test structures the charges of `bci.json` again after a new fit, without building them again. |
| `test_typing.py` | Runs envff on every test structure, given only the elements and coordinates, and compares with the types of antechamber and the charges of the increments. Writes `results/typing.json`. |
| `forces.py` | The force on every atom from the files envff writes (LAMMPS, `run 0`) and from GAFF2 in OpenMM (tleap's prmtop of the same molecules, read by ParmEd). Writes `results/forces.json`. |
| `md_lammps.py` | NPT MD of the PE, PP and PIB melts in LAMMPS with the files of envff, and every frame typed again. Writes `md/` and `results/md.json`. |
| `epoxy.py` | The epoxy network: builds it by cross-linking DGEBA and DETA in MD, gives it the types of antechamber on capped fragments, cuts the references from network A, and runs the NPT MD of network B in LAMMPS (see [Epoxy network](#epoxy-network)). |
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
python epoxy.py build 1 epoxy/network_A.extxyz        # the network of the references (about 40 min on one core)
python epoxy.py build 2 test/network_epoxy.extxyz     # the network of the test
python make_refs.py ../../src/envff/libraries test    # all; or only some: ... test PS PC, or ... test EPOXY EXTRA
python make_cells.py test                       # a cell that exists is kept
# typing (envff)
python test_typing.py test WORK results/typing.json
# forces (envff, the LAMMPS Python module and the AmberTools environment)
python forces.py test WORK results/forces.json
# melt MD, and the epoxy network at 300 K
python md_lammps.py WORK 300 PE PP PIB
python epoxy.py md test/network_epoxy.extxyz WORK 300 results/md.json
# GAFF
python make_charges.py --ff=gaff                # the same AM1-BCC charges, the GAFF types: gaff/bci.json
python make_gaff.py ../../src/envff/libraries   # gaff/ references, gaff.txt, gaff/test
python test_typing.py --ff=gaff gaff/test WORK gaff/results/typing.json
python forces.py --ff=gaff gaff/test WORK gaff/results/forces.json
```

## References of the library

There are 360 structures, with 32,339 atoms:
- for each of the 29 polymers, 8 structures, as in `oplsaa`: a 5-mer and an 8-mer as built (an extended chain from Open Babel, minimised with GAFF2), a 5-mer of another tacticity after 10 ps of MD at 413 K in vacuum, and 5 frames (10 to 50 ps) of MD at 413 K in vacuum of another 8-mer, which folds up. PET, PC, PEEK, PIM and PU, whose repeat units have 22 to 49 atoms, have 3-mers and 5-mers in place of the 5-mers and 8-mers;
- for each of the 4 pairs of copolymers, 6 structures of 8-mers. Their sequences, AABABBBA, BBABAAAB, ABBAABAA and BAABBABB, hold every triad of units and every pair of units at each end. One is as built, one is after 10 ps at 413 K, three are frames of MD at 413 K, and one more is as built;
- for the epoxy network, 66 structures (since 2.2.0): a capped fragment of every one of the 28 residues of network A, as cut; for one residue of each of the 10 kinds (5 of DGEBA and 5 of DETA, told apart by the types of their atoms and of the atoms bonded to them), 3 more frames, after 10, 20 and 30 ps of MD at 413 K in vacuum; and the DGEBA and DETA monomers, as built and after the same MD (see [Epoxy network](#epoxy-network));
- 38 extra structures (since 2.2.0), for environments that the structures above miss. The typing test found them: without them, 3 test structures stopped on a molecule whose charge was not a whole number (below).

The extra structures are torsion scans and hot frames:
- **Turned esters of PLA and PET (14 and 15).** A PLA 5-mer and a PET 3-mer, each with one ester of the backbone turned to O=C–O–C at 60, 120, 180, 240 and 300° and C–O–C–C at 60, 180 and 300°, minimised with these two torsions held. A structure in which a bond came out more than 0.1 Å longer or shorter is left out: one of PLA (180° and 300°), where the torsions held the chain against a clash. The other references have only the usual cis ester (O=C–O–C near 0°). Open Babel builds a turned ester now and then: the long PLA chain of the test has one at 124°. Its O was nearer the glycosidic O of chitosan and cellulose than any PLA ester O. With the PLA scan alone, a bent ester of the PET cell came out nearer a turned PLA ester than any PET ester, so PET has its scan too.
- **Turned OH of cellulose and PVA (3 each).** A cellulose 5-mer and a PVA 8-mer with every OH turned to H–O–C–H 60, 180 and 300°, minimised with these torsions held. An OH of the cellulose cell was nearer the OH of PVA than any cellulose OH; with the cellulose scan alone, an OH of the PVA cell went the other way.
- **PAM at 600 K (3).** Three frames (10, 20 and 30 ps) of MD at 600 K in vacuum of a PAM 20-mer. The backbone CH of the 600 K frame of the test was as near a CH2 of polyisoprene as any PAM CH.

Other fixes were tried first and failed: a PLA ester turned to 180° alone, frames of PLA at 413 and 600 K, and frames of a compact cellulose chain at 600 K. Raw hot cellulose frames fixed the cellulose cell but took an H of PVAc. The SOAP settings of `gaff2` were not changed.

Each reference carries its bonds as well as its types and charges. The bond length of each pair of elements lies between the longest bond and the shortest distance of two atoms not bonded in the references:

| Pair | Longest bond (Å) | Shortest not bonded (Å) | Bond length (Å) |
|---|---|---|---|
| C–C | 1.716 | 2.210 | 1.97 |
| C–Cl | 1.902 | 2.501 | 2.20 |
| C–F | 1.430 | 2.194 | 1.81 |
| C–H | 1.228 | 1.700 | 1.51 |
| C–N | 1.598 | 2.147 | 1.93 |
| C–O | 1.562 | 2.210 | 1.88 |
| H–N | 1.104 | 1.589 | 1.51 |
| H–O | 1.064 | 1.596 | 1.25, by hand (halfway: 1.33) |

The bond lengths are those of 2.1.0, set halfway between the two distances of the 192 references of that version; the two distances in the table are those of the 360 references of 2.2.0, and every bond length still lies between them. H–O is the exception, which is set by hand as in `oplsaa`. In MD at 300 K, the H of a hydrogen bond comes to 1.43–1.50 Å from an O it is not bonded to, while an O–H bond stretches to 1.12 Å.

## Results

### Types and charges (`results/typing.json`)

None of these structures is a reference.

| Structures | Atoms | Wrong types | Wrong charges | Lowest similarity |
|---|---|---|---|---|
| 21 long chains: PE C100, PET and PC 8 units, PA6 and PCL 12, the others 20, with another tacticity than the references | 89–322 | 0 | 0 | 0.940–1.000 |
| the same after 10 ps at 413 K in vacuum | 89–322 | 0 | 0 | 0.957–0.992 |
| the same after 10 ps at 600 K in vacuum | 89–322 | 0 | 0 | 0.946–0.991 |
| 4 random copolymers: ethylene–propylene (30 units), MMA–MA (20), styrene–MMA (16) and VC–VAc (20) | 170–272 | 0 | 0 | 0.978–0.990 |
| 7 amorphous cells of 6 chains: PE, PP, PS, PMMA, PET, PA6 and PVA, periodic | 846–2,172 | 0 | 0 | 0.963–0.987 |

Added in 2.2.0:

| Structures | Atoms | Wrong types | Wrong charges | Lowest similarity |
|---|---|---|---|---|
| 8 long chains: PEEK 6 units, PIM and PU 5, cellulose and chitosan 10, PAM, PAA and PVP 20 | 182–342 | 0 | 0 | 0.974–0.999 |
| the same after 10 ps at 413 K in vacuum | 182–342 | 0 | 0 | 0.962–0.996 |
| the same after 10 ps at 600 K in vacuum | 182–342 | 0 | 0 | 0.969–0.994 |
| 3 amorphous cells of 6 chains: PAM, PEEK and cellulose, periodic | 870–1,212 | 0 | 0 | 0.978–0.996 |
| epoxy network B: 20 DGEBA and 8 DETA, 90% of the epoxides reacted, periodic, one molecule | 1,140 | 0 | 0 | 0.972 |

In total, the 102 structures hold 34,142 atoms: the 74 of 2.1.0 with 24,431 atoms, and 28 new ones with 9,711 atoms. Every atom gets the type of antechamber and the charge of the increments, and no structure stops. No torsion is left without parameters. The lowest similarity of all is 0.946 (the 600 K frame of a chain of 2.1.0).

With the references of the new polymers but without the 38 extra ones, 3 of the 102 structures stopped on a molecule whose charge was not a whole number: the long PLA chain (a test of 2.1.0), the 600 K frame of PAM and the cellulose cell. No atom of the other 99 was wrong. The extra references are the fix (see [References of the library](#references-of-the-library)); the SOAP settings are those of 2.1.0.

### Forces (`results/forces.json`)

`forces.py` compares the forces of the files envff writes (LAMMPS) with those of tleap's prmtop of the same molecules (OpenMM, Reference platform). In vacuum there is no cutoff. In the cells, both use Ewald or PME at 1e-8 and an LJ cutoff of 12 Å, with no tail correction. All 74 structures are compared.

For 59 of the 74 structures, the forces agree on every atom. The RMS difference is at most 8e-5 kcal/mol/Å, and the largest difference is 3e-4 kcal/mol/Å. The RMS force is 0.02–0.8 kcal/mol/Å for the minimised chains and cells, and 21–33 kcal/mol/Å for the MD frames. The largest energy difference of a kind of term is 0.002 kcal/mol: the angles of a cell, because the prmtop rounds the angle parameters.

The other 15 differ because tleap itself is not consistent:
- **Torsions with their own row (PTFE and PA6, 7 structures).** `gaff2.dat` has the rows `f-c3-c3-f` (1.81 kcal/mol, n = 2) and `c3-c3-c3-ns` (0.23 kcal/mol, n = 2). tleap adds the generic row `X-c3-c3-X` (0.156 kcal/mol, n = 3) to most copies of these torsions, but not to all of them. It adds it to 158 of the 160 in the PTFE 20-mer and to 10 of the 12 in C3F8, but to none in C2F6 and none in a short amide. envff writes the row of the torsion alone, as `gaff2.dat` gives it and as ParmEd reads it. With the extra terms of tleap taken out on the OpenMM side (`amber.tleap_extra`), these structures agree like the others, with an RMS difference of at most 5e-5 kcal/mol/Å. With them, the torsion energy of PTFE differs by 2.6 kcal/mol (minimised chain) to 7.3 kcal/mol (600 K frame), and the largest force difference is 1.2 kcal/mol/Å.
- **Impropers of aromatic rings with an sp3 C (8 structures: the PS and PC chains and their MD frames, the PS cell and the styrene–MMA copolymer).** For the row `ca-ca-ca-c3`, tleap puts the atoms of the first ring of a molecule in the order of the row, and those of the other rings in another order. envff gives every ring the order of the row. The improper energy differs by up to 0.06 kcal/mol, out of 0.06–13 kcal/mol. The largest force difference is 0.04 kcal/mol/Å for the minimised chains and 0.9 kcal/mol/Å for the 600 K frame of PC.

**Added in 2.2.0.** The 27 new chains, MD frames and cells were compared in the same way (101 structures in all; none has a wrong type or charge, and none a torsion without parameters). For 25 of the 27, the RMS difference is at most 2.3e-4 kcal/mol/Å and the largest difference 2.7e-3 kcal/mol/Å (the minimised PU chain; at most 2.2e-4 for the others), and the largest energy difference of a kind of term is 0.001 kcal/mol. The other 2 are the 413 K and 600 K frames of PU, with the improper order of `ca-ca-ca-c3` described above (the CH2 between the two rings of MDI): the improper energy differs by 0.02 and 0.06 kcal/mol, and the largest force difference is 0.4 and 0.65 kcal/mol/Å. The epoxy network was left out: its box (22.8 Å) is smaller than twice the LJ cutoff of 12 Å, which OpenMM does not take. So the forces of the network were not compared.

### Melt MD (`results/md.json`)

`md_lammps.py` takes the PE, PP and PIB melts of `../oplsaa/md` (equilibrated with OPLS-AA at 413 K and 1 bar), gives them their GAFF2 types and charges, and runs 300 ps of NPT MD at 413 K and 1 atm in LAMMPS with the files of envff (Nosé–Hoover, 1 fs, PPPM 1e-5). envff builds the force field from the elements, positions and box alone. The density is the mean of the last 150 ps, with the standard error of 5 blocks. Every frame (one every 10 ps, 31 per melt) is typed again from its elements, positions and box.

| Melt | Atoms | Density, envff GAFF2 (g/cm³) | Measured (g/cm³) | Frames typed | Wrong atoms | Lowest similarity |
|---|---|---|---|---|---|---|
| PE (9 × C100) | 2,718 | 0.778 (0.003) | 0.785 | 31 | 0 | 0.975 |
| PP (6 × 50 units) | 2,712 | 0.785 (0.001) | 0.791 | 31 | 0 | 0.963 |
| PIB (6 × 40 units) | 2,892 | 0.823 (0.002) | 0.849 | 31 | 0 | 0.977 |

The numbers in brackets are standard errors. The measured densities are those of Fetters et al. at 413 K, for long chains; the MD chains are short. PE is 1% below the measured density and PIB 3% below. PP was still rising slowly: its density over 50 ps blocks went from 0.772 to 0.789 g/cm³. The runs are short, and no other code was run on the same melts with GAFF2, so this compares GAFF2 with experiment, not envff with another code. The forces test above is the check that envff writes GAFF2 as tleap does. All 93 frames get the types and charges of the start, and none stops.

## Epoxy network

`epoxy.py` makes a periodic network of DGEBA (the diglycidyl ether of bisphenol A) cured with diethylenetriamine (DETA), 5:2, so that every N–H meets one epoxide. This is the system of the open cross-linking protocol of Provenzano, Bellussi, Fasano and Chávez Thielemann (ACS Appl. Polym. Mater. 7 (2025), doi:10.1021/acsapm.4c04208). A network has no finite molecule and no SMILES, so the oligomer workflow above does not apply. envff types it from its elements, positions and box, like any other structure.

**Building.** 20 DGEBA and 8 DETA (1,140 atoms) are packed by packmol at 0.8 g/cm³ and compressed by NPT MD at 500 K (30 ps at 1000 atm, then 30 ps at 1 atm). They are then cross-linked step by step, as in the protocols of Varshney, Patnaik, Roy and Farmer (Macromolecules 41, 6837 (2008)) and Provenzano et al.:
- an epoxide CH2 C and an amine N with an H that are nearer than r_c are bonded. The epoxide opens: its C–O bond is broken, and the H of the N goes to the O, which becomes an OH;
- at most 8 bonds are made per step, each C and each N once, the nearest pairs first;
- the new bonds are first pulled in with a hundredth of their force constant, then minimised, and the system runs for 2 ps at 500 K;
- r_c starts at 4 Å and grows by 0.5 Å when no pair is found, up to 9 Å. The run stops when 90% of the epoxides have reacted.

Then the network runs for 50 ps of NPT at 500 K, is cooled to 300 K over 50 ps, and runs for 50 ps of NPT at 300 K. All this MD uses GAFF2 from tleap in OpenMM (Ewald, flexible bonds, 1 fs). While it is cross-linked, an atom near a new bond gets its new type from antechamber on a capped fragment, and its charge from the increments. OpenMM's PME on the CPU runs on every core, whatever the thread count, so Ewald is used instead. Network A (seed 1) gives the references; network B (seed 2) is the test.

**The answer.** antechamber types a capped fragment of each residue: a DGEBA or DETA with the atoms within 3 bonds of it, where every bond that leaves the fragment is replaced by an H. All these bonds are single bonds between sp3 atoms, and no ring is cut. A type depends on the atom and its near neighbours only, so the fragment gives the residue the types it has in the network. As a check, antechamber also types each network as one molecule from its bonds, including the bonds through the boundary. For both networks this gives the same type for every one of the 1,140 atoms. The charges come from the increments.

**References.** The 66 references are capped fragments of network A (seed 1; in this run its cross-linking ended at 75% of the epoxides, when no pair was left within 9 Å) and the two monomers, as listed under [References of the library](#references-of-the-library). No atom of network B is in them.

**Results.**
- **Types and charges.** envff gives all 1,140 atoms of network B (90% of the epoxides reacted, 13 types) the type of the fragments and the charge of the increments, from the elements, positions and box alone. The same holds with `gaff`.
- **Density** (`epoxy.py md`, `results/md.json`, `md/lammps_epoxy.csv`). Network B was run in LAMMPS with the files of envff (Nosé–Hoover NPT at 1 atm, 1 fs, PPPM 1e-5): 100 ps at 500 K, cooling to 300 K over 100 ps, then 300 ps at 300 K. The density over the last 150 ps is 1.094 g/cm³ (standard error 0.003 over 5 blocks). Measured densities of amine-cured DGEBA are about 1.16–1.20 g/cm³, so this is 6–9% low. The run is short and the cell small, and the density was still rising: over 50 ps blocks it went from 1.085 to 1.099 g/cm³. No other code was run on this network with GAFF2, so the number compares this short GAFF2 run with experiment, not envff with another code.
- **Frames of the MD: not robust yet.** Of the 16 frames of the 300 K run (one every 20 ps), typed again from their elements, positions and box, 9 get every type and charge of the start. The other 7 stop on a charge that is not a whole number (off by 0.014 or 0.029 e): one or two sp3 C next to an N are as near a reference C with another charge as their own (margins below 0.003). No frame is typed wrong without notice. With one fragment of each kind of residue alone, only 1 of the 16 frames was typed; a cut fragment of every residue of network A raised this to 9. More references from MD frames of a network would be the next step. So: build the force field of a network once, from a minimised or freshly built structure, and do not rely on typing hot frames again.
- **Forces.** Not compared for the network (see [Forces](#forces-resultsforcesjson)).

## GAFF

`make_gaff.py` makes the library `gaff` from the structures of `gaff2`. antechamber types each molecule again with `-at gaff`. The GAFF and GAFF2 types of the 21 polymers of 2.1.0 differ only at the amide N of nylon 6, which is `n` in GAFF (66 atoms of the references). The polymers of 2.2.0 differ more, because GAFF has fewer types: the ring C of PVP, cellulose and chitosan (`c5`, `c6`) are `c3`, the amide N of PAM and PU (`nt`, `ns`) are `n`, and the amines of chitosan and the epoxy network (`n8`, `n7`) are `n3`. In the references, about 1,200 atoms have another type. The network is typed by fragments, as for GAFF2. `make_charges.py --ff=gaff` fits the increments to the same AM1-BCC charges. These do not depend on the GAFF types, since antechamber gives the atoms their own AM1-BCC types for the bond charge corrections. The fit is the same as for GAFF2 for the polymers of 2.1.0 (RMS 0.028 e), and it has the same two steps: the 22 increments of 2.1.0 are unchanged, and 7 are added (29 in all; GAFF2 needs 25 more, because it has more types). With fewer types the new polymers fit less well: the RMS difference is 0.045 e for their fit oligomers (0.037 e with GAFF2). It is 0.048 e for cellulose and 0.047 e for chitosan (0.020 and 0.016 e with GAFF2), 0.056 e for PIM and 0.040 e for PVP; the others are as with GAFF2. `gaff.dat` has every term of the references of 2.1.0. For those of 2.2.0, parmchk2 adds 9 torsions of the epoxide ring (14 rows, `gaff/frcmod.polymers`). The bond lengths and the SOAP are those of `gaff2`.

The tests of `gaff2` were run for `gaff` too, on the same 102 structures (`gaff/test`, typed with `-at gaff`):
- **Types and charges** (`gaff/results/typing.json`): every one of the 34,142 atoms gets the GAFF type of antechamber and the charge of the increments: the 24,431 atoms of the 74 structures of 2.1.0, and the 9,711 atoms of the 28 added in 2.2.0, with the epoxy network. No structure stops. No torsion is left without parameters. The lowest similarities are those of `gaff2`.
- **Forces** (`gaff/results/forces.json`): GAFF in OpenMM, from tleap with `leaprc.gaff`. For 66 of the 74 structures, the RMS difference is at most 7e-5 kcal/mol/Å, and the largest difference 2.4e-4 kcal/mol/Å. `gaff.dat` has no torsion rows like `f-c3-c3-f` of GAFF2, so tleap adds no generic terms here. The other 8 are the PS and PC structures with the improper order of `ca-ca-ca-c3`, with the same differences as for GAFF2. Of the 27 structures added in 2.2.0 (the network is left out, as for GAFF2), 25 agree in the same way (RMS difference at most 2.3e-4 kcal/mol/Å), and the 2 hot frames of PU differ as for GAFF2.

The structures were minimised and run with GAFF2, not GAFF. This does not matter for the types, charges and forces. No melt MD was run with `gaff`.
