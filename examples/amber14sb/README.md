# Proteins with AMBER ff14SB (`amber14sb`)

The library `amber14sb` types proteins for AMBER ff14SB (Maier et al., J. Chem. Theory Comput. 11, 3696 (2015)), with TIP3P water and the ions of `tip3p`, which it extends. Like every library, it starts from the elements and coordinates alone: no residue names, atom names or bonds of a PDB file are used.

ff14SB gives every atom of every residue its own charge. The charge of the backbone N of Lys, for example, depends on whether the NZ six bonds away is protonated (LYS or LYN). The SOAP of an atom sees 4 bonds, so the charge cannot come from it. The library therefore has a section `[fragments]`:

```
[fragments]
cut   = C N
depth = 12
```

The molecules are cut at the bonds between atoms of types C and N, where both sides keep at least two heavy atoms and the bond is not in a ring. These are the peptide bonds (and the bonds to the ACE and NME caps); the side-chain amide C–N of Asn and Gln is not cut. Each fragment is then a residue. An atom takes the type and charge of the reference atom whose fragment is the same: the same number of atoms of each type at each bond distance, counted from the atom inside its fragment, up to 12 bonds. This does not depend on the conformation. A residue that no reference has stops the build, and the error names the atoms.

A library without `[fragments]` is typed as before, and writes the same files as envff 2.1.0.

The types still come from the SOAP first. The fragments are then described with these types, the nearest fragment of the references gives the type and charge, and this is done once more with the new types. Where ff14SB gives two equivalent atoms different charges (CD1 and CD2 of an N-terminal Leu; CD1/CD2 and CE1/CE2 of an N-terminal Phe), both get their mean charge, which changes no molecule's charge. A fragment whose similarity to the nearest reference is below 0.9999 stops the build.

## References

64 structures, 9,279 atoms (`src/envff/libraries/amber14sb/`), and the water and ions of `tip3p`:
- hen egg-white lysozyme (1AKI) and T4 lysozyme (2LZM), whole;
- every amino acid, and His as HID, HIE and HIP, at the N terminus and at the C terminus of a fragment of four residues of T4 lysozyme (44 structures);
- His as HID, HIE and HIP (in 1AKI and in 2LZM), ASH, GLH, LYN, and CYS with a free SH (twice), each in a fragment of five residues capped with ACE and NME;
- 7 fragments of 1AKI capped with ACE and NME.

Their hydrogens are added at pH 7 by OpenMM 8.6.1 (pdbfixer 1.12 for missing atoms; the RCSB files are in `pdb/<ID>/`). Their types and charges come from tleap of AmberTools 26 with `leaprc.protein.ff14SB` and `leaprc.water.tip3p`, given the AMBER residue and atom names, the chain ends and the disulfide bonds (CYX). OpenMM's own amber14 templates give the same types and charges for every atom of the 64 references and of 10 tests (the 3 MD frames have the topology of ubiquitin) (`results/references.json`).

## Parameters

`make_library_txt.py` reads the parameters that tleap loads for `leaprc.protein.ff14SB`: `parm10.dat` and `frcmod.ff14SB` of AmberTools 26, with ParmEd, for the 34 atom types of `amino12.lib`, `aminoct12.lib` and `aminont12.lib`. The library has 90 bonds, 258 angles, 179 torsions (terms with K = 0 left out) and 29 impropers. The improper rows keep the atom order of the files, which tleap uses (ParmEd sorts the outer atoms). Every row was checked against OpenMM's `amber14/protein.ff14SB.xml`, both ways: 0 differences, and no row of OpenMM with a non-zero term is missing (`results/parameters_check.json`). The styles are those of `tip3p`: `lj/cut/coul/long` 10 Å with PPPM, Lorentz–Berthelot mixing, `special_bonds amber` (1-4 LJ × 1/2, Coulomb × 1/1.2), harmonic bonds and angles, `dihedral_style charmm` (weight 0) and `improper_style cvff`. HO has no LJ (ε = 0; its σ of 1 Å is a placeholder).

## Tests

None of the test structures is a reference. Types and charges against tleap (`test_typing.py`, `results/typing.json`):

| Structure | Atoms | Wrong types | Wrong charges | Lowest SOAP similarity |
|---|---|---|---|---|
| ubiquitin (1UBQ), BPTI (5PTI, 3 disulfides), crambin (1CRN, 3 disulfides), Trp-cage (1L2Y, NMR) | 3,069 | 0 | 0 | 0.941 |
| 3 fragments of ubiquitin (1–5, 30–36, 70–76) and 2 capped with ACE/NME | 535 | 0 | 0 | 0.975 |
| 3 frames (5, 10, 15 ps) of 300 K MD of ubiquitin in vacuum (OpenMM, flexible bonds) | 3,693 | 0 | 0 | 0.978 |
| ubiquitin in TIP3P with 0.15 M NaCl (periodic, box of 56.7 Å; 14 Na⁺ and 14 Cl⁻) | 17,177 | 0 | 0 | 0.974 |

Every fragment had a similarity of 1.0000 to its nearest reference. Ubiquitin (1,231 atoms) takes about 1 s, and ubiquitin in water 4 s, once the table of the library is built (about 40 s, then cached).

Forces and energies of the written files in LAMMPS against tleap's prmtop of the same structure in OpenMM (`forces.py`, `results/forces.json`):
- in vacuum (LAMMPS `lj/cut/coul/cut` 999 Å with `boundary f f f`; OpenMM without cutoff, Reference platform), the 12 structures above (7,297 atoms): RMS force difference 2.9e−5 kcal/mol/Å at most (the RMS force is 2–21 kcal/mol/Å), largest 2.6e−4 kcal/mol/Å; total energy within 1.0e−3 kcal/mol; the same number of impropers as tleap (216 in ubiquitin);
- ubiquitin in water (PPPM 1e−6 against PME 1e−6, LJ cut at 10 Å, no dispersion correction; OpenMM's CPU platform, which has no double-precision mode): RMS force difference 1.8e−4 kcal/mol/Å (the RMS force is 15 kcal/mol/Å), largest 1.4e−3 kcal/mol/Å (on an Na⁺); total energy −67,235.65 against −67,235.54 kcal/mol, a difference of 0.11 kcal/mol (1.6e−6 of it), in the nonbonded terms: the bonds, angles, torsions and impropers each agree within 5e−4 kcal/mol. The water is rigid TIP3P: in the file it is at the geometry of TIP3P to 1e−10 Å, so its bonds and angle carry no energy in LAMMPS, and OpenMM leaves them out (tleap's flexible water has an H–H bond of 1.5136 Å in place of the angle).

MD of ubiquitin in water in LAMMPS with the written files (`md_water.py`, `results/md_water.json`): conjugate-gradient minimisation (energy tolerance 1e−4; 4 iterations, −67,236 to −68,537 kcal/mol, after the minimisation in OpenMM below), then 2 ps of NVT at 300 K (Nosé–Hoover, 1 fs, SHAKE on the water, PPPM 1e−5): 299.4 K over the last picosecond. The 5 frames (one every 0.5 ps), typed again from their elements, positions and box: 0 wrong types and 0 wrong charges (85,885 atoms), lowest SOAP similarity 0.971, every fragment 1.0000. This took 4 minutes on one core.

The water box comes from OpenMM's `addSolvent` (1 nm of water around the protein, cubic box). It keeps waters by their O–O distance only, which leaves H···O contacts down to 1.2 Å across the box edges. That is shorter than the 1.25 Å that bonds H to O in envff, and the first build stopped there. The box is therefore minimised in OpenMM (1,000 steps) before it is written, as one would before any MD, and the water is put back at the exact geometry of TIP3P. This file keeps OpenMM's coordinates; the other structures have tleap's, which tleap reads from a PDB file to 0.001 Å.

## Limits

- Residues and caps that no reference has: CYM, HYP, NHE, an N-terminal CYX, D-amino acids, ligands, nucleic acids, sugars and lipids. Such a residue stops the build and names its atoms. A new one needs a reference that tleap types, made as in `make_refs.py`.
- The protein must have all its hydrogens, as for any library.
- `[fragments]` applies to every bonded atom of the library. A library that `extends` both `clayff` and `amber14sb` (a peptide on a clay) would also need every clay atom's fragment, up to 12 bonds, in its references, which a clay with random substitutions cannot give. For now, build the protein in water and the mineral with their own libraries and put the two together in LAMMPS (`read_data ... add append`, with the type offsets, and the LJ cross terms by Lorentz–Berthelot, which both `clayff` and `amber14sb` use). Restricting `[fragments]` to the types of the protein would allow one library; this is not done yet.

## Commands

```
python make_library_txt.py ../../src/envff/libraries            # amber14sb.txt and results/parameters_check.json
python make_refs.py WORK [refs] [test] [water]                    # references, tests (OpenMM, pdbfixer, AmberTools, ParmEd)
python test_typing.py WORK results/typing.json
python forces.py WORK WORK2 results/forces.json [NAME ...]        # WORK: the tleap files of make_refs.py
python md_water.py WORK3 2 results/md_water.json                  # 2 ps
```
