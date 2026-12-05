# envff

envff (environment-based force field) is a Python package that turns a structure file into a force field for LAMMPS. It assigns a force-field type and a charge to every atom. It does this by comparing each atom's local environment, as a descriptor, with reference structures whose types and charges are known. It then writes the LAMMPS data and settings files. The method does not depend on the descriptor; this version uses SOAP.

envff was called soapff up to version 1.0.1 (tags `v1.0.0`, `v1.0.1`). Version 2.0.0 renames the package (`import envff`, the command `envff`, `$ENVFF_CACHE`, `$ENVFF_LIBRARY_PATH`, `~/.envff/libraries`); the typing code is that of 1.0.1. Files written before the rename (the `report.json`, `system.settings`, logs and inputs stored in the examples) carry the old name.

Version 2.1.0 adds force fields and examples: the `gaff2` and `gaff` libraries (21 polymers), the `trappe_ua` library, 8 more polymers in `oplsaa`, 7 more minerals in `clayff`, and a script that builds the INTERFACE force field for silica from the authors' files. The typing code is that of 2.0.0. One thing written changed: the atoms of an improper whose row has a wildcard or a type twice now take the order of tleap (AMBER); of the bundled libraries, only `gaff2` and `gaff` have impropers. The results of the envff paper are those of tag `v2.0.0`: some of its numbers change with the larger libraries of 2.1.0.

envff stops there. The simulation itself (minimisation, NVT, NPT, output, analysis) is written in LAMMPS, for example with the LAMMPS Python module:

```python
import envff
from lammps import lammps

s = envff.build("oplsaa", "pe_melt.extxyz", "pe_out")  # library, structure file (elements, coordinates, cell)
lmp = lammps()
lmp.commands_list(s.commands())                          # the force field
lmp.commands_string("""
    minimize 1.0e-4 1.0e-6 1000 10000
    velocity all create 413 1 dist gaussian
    fix 1 all npt temp 413 413 100 iso 1 1 1000
    run 100000
""")
lmp.get_thermo("density")
```

- **Structure files:** any format ASE reads (cif, xyz, extxyz, pdb, POSCAR, ...), a LAMMPS data file, or an `ase.Atoms`.
- **Libraries:** text files. Each one names the reference structures and gives the force-field parameters. Users can extend a bundled library or write their own.
- **Bundled libraries:** ClayFF (clay minerals, and Al and Fe oxides and hydroxides), OPLS-AA (polymers: 19 polymers and their copolymers, types and charges as Foyer gives them), GAFF2 and GAFF (21 polymers and their copolymers, types as antechamber gives them, charges from bond charge increments fitted to AM1-BCC), TraPPE-UA (united-atom polyolefins), TIP3P and SPC/E (water and ions). The INTERFACE force field for silica is built on your computer from the authors' files (`examples/interface_charmm`), as they carry no license.
- **Checks:** an atom whose environment is not in the library (similarity below the threshold) stops the build with an error that names the atom. So does a molecule whose charge is not a whole number: when the charges belong to the types, as in OPLS-AA and the water models, a mistyped atom of another charge shows there even when its similarity is above the threshold (a junction of a block copolymer, a conformation the references do not cover). The error lists the atoms of that molecule with the smallest margins first. The similarity of every atom, and its margin over the nearest reference with another type or charge, go to `charges.csv`; the atoms with the smallest margins are listed in `report.json`. In the tests of `examples/oplsaa`, envff either wrote a force field with every atom right or stopped. What these checks cannot see is a confusion of two types with the same charge, and, in a mineral layer of ClayFF (not checked for its charge), of two types with the same bonded elements and another charge (the octahedral Mg mgo and mgh). The net charge of the structure is written to `report.json` (`charge_sum`) and the log, not checked: a clay layer or particle may carry a charge.

## Installation

```bash
git clone https://github.com/haru2225/envff.git
pip install -e envff          # Python >= 3.9; installs numpy, scipy, ase, dscribe
```

envff itself does not run LAMMPS and does not import it. To run the simulations from Python, install the LAMMPS Python module, e.g. `pip install "lammps[mpi]"` (LAMMPS 22 Jul 2025 with KSPACE, MOLECULE, EXTRA-MOLECULE, RIGID and MPI; this wheel has no OpenMP threads, so a run in parallel is `mpirun -np 4 python script.py`, where the script reads a folder built beforehand with `envff.System("out").commands()`), or use any LAMMPS build with its Python module (conda, your own build with GPU or MPI). The files envff writes also work with the `lmp` executable: `include system.settings` in a LAMMPS input.

The clay examples place water around a mineral with [packmol](https://m3g.github.io/packmol/) (`envff_cui.water`).

Optional extras:
- `pip install -e "envff[examples]"`: what the examples need to run their MD and plots (the LAMMPS Python module, matplotlib, RDKit).
- `pip install -e "envff[surfaces]"`: (001) slabs of the minerals (pymatgen).

## Usage

```python
import envff

envff.libraries()                                     # the libraries that can be given by name
s = envff.build("clayff", "kaolinite.cif")            # writes kaolinite_envff/ in the current folder
s = envff.build("oplsaa", "melt_PE.extxyz", "out")     # a polymer melt, into out/
s.files                  # system.data, system.settings, charges.csv, report.json in s.out_dir
s.types, s.charges       # the type and charge of every atom
s.commands()             # the force field as LAMMPS commands (system.settings, with the path of system.data)
s.type_names             # the type names in the order of the LAMMPS atom types (e.g. for dump_modify element)
s.report                 # report.json: similarities, margins, terms, warnings, recommended time step
```

The force field contains everything that belongs to the model: units, styles, coefficients, `special_bonds`, mixing, long-range Coulomb, and SHAKE for rigid water (`fix rigid`, at the end of `system.settings`). `s.commands(rigid=False)` leaves SHAKE out, e.g. for a single-point force of the flexible molecule. Everything else is written in LAMMPS. `examples/quickstart.py` runs an NPT this way, `examples/polymer_smiles.py` makes a PMMA chain from its SMILES (RDKit), types it and runs an NVT, and every example in `examples/` runs its MD with the LAMMPS Python module.

Options of `envff.build`:

- `cutoff`, `kspace` (e.g. `"ewald 1.0e-5"`), `boundary` (e.g. `"p p f"`: MSM or the slab correction is chosen for the non-periodic faces, and atoms are reflected at fixed faces).
- `strict=False`: write the force field even when some atoms are not in the library.
- `reserve_water=True`: the water types, bond and angle of the library are written even when the structure has no water, so that water can be added in LAMMPS (the swelling curve, `examples/montmorillonite_swelling`).
- `padding`: a structure without a cell, such as an xyz file or a PDB file without CRYST1, is put in a box this much larger (Å).

The command `envff` does the same:

```bash
envff list
envff info oplsaa
envff build oplsaa cell_PE.extxyz -o out      # out/system.data, out/system.settings: include it in a LAMMPS input
envff new mine --extends oplsaa
envff add-reference mine PE4_PEO3.extxyz
```

## Libraries

| Library | References | Force field |
|---|---|---|
| `clayff` | Bulk crystals of 11 layered minerals and their (001) slabs; 7 other minerals (boehmite, diaspore, corundum, goethite, hematite, nontronite, a smectite with Al and Fe; `examples/clayff_minerals`) | ClayFF (Cygan et al. 2004), flexible SPC water |
| `clayff_edge` | Montmorillonite particle with edges | Underwood & Bourg (2020) |
| `clayff_oplsaa` | 11 layered mineral crystals and their (001) slabs, the 7 other minerals of `clayff`, water and the ions of ClayFF, and 11 polymers typed by Foyer, in its own folder (131 structures) | ClayFF and OPLS-AA as one force field: Lorentz–Berthelot for every pair, the 1-4 pairs of OPLS-AA × 0.5 (as Szczerba & Kalinichev 2016) |
| `oplsaa` | 152 oligomer structures of 19 polymers (5-mers, 8-mers and MD frames at 413 K), typed by Foyer: PE, PP, PIB, PB, PI, PEO, PMMA, PMA, PVA, PAN, PTFE, and since 2.1.0 poly(1-butene), PEA, PBA, PEMA, PBMA, PVDF, POM, PCL | OPLS-AA (Jorgensen et al. 1996; from Foyer 1.3.0 `oplsaa.xml`; the bonded terms by class, the Ryckaert–Bellemans torsions as `dihedral_style fourier`) |
| `gaff2` | 192 oligomer structures of 21 polymers (5-mers, 8-mers and MD frames at 413 K) and 4 copolymers, typed by antechamber: the 11 polymers of the first `oplsaa`, and POM, PS, PVC, PVAc, PVDF, PLA, PCL, PET, nylon 6, polycarbonate | GAFF2 (Wang et al. 2004; `gaff2.dat` 2.2.30 of AmberTools 26); the charges from bond charge increments fitted to AM1-BCC (RMS 0.028 e from AM1-BCC) |
| `gaff` | The same 192 structures, typed by antechamber with `-at gaff` | GAFF (`gaff.dat` 1.81 of AmberTools 26); the same charges |
| `trappe_ua` | 32 oligomer structures of PE, PP, PIB and poly(1-butene), united atoms (a C site per CH3, CH2, CH or C), typed by Foyer | TraPPE-UA (Martin & Siepmann 1998, 1999; from Foyer 1.3.0 `trappe-ua.xml`; harmonic bonds as in Foyer) |
| `interface_charmm` (not bundled) | Built by `examples/interface_charmm/build_library.py` from the IFF v1.5 zip: 8 silica models of IFF (α-quartz; Q2, Q2/Q3, Q3, Q3/Q4, Q4 and amorphous Q3 surfaces, ionized and not) and TIP3P water with NaCl | INTERFACE force field v1.5, CHARMM version (Heinz et al. 2013; silica: Emami et al. 2014), CHARMM TIP3P water |
| `tip3p` | Water, NaCl and 14 ions | TIP3P (rigid), Joung–Cheatham 2008 monovalent and Li–Merz 2013 divalent ions |
| `spce` | The same, for SPC/E | SPC/E (rigid) and its ions |

**Library files.** Each library is a text file (`src/envff/libraries/*.txt`) with these sections:

- `[library]`: `name`, `reference` (the papers of the force field) and, for a library built on another, `extends`.
- `[soap]`, `[lammps]`: the descriptor (and the similarity threshold) and the LAMMPS styles.
- `[bond_lengths]`: the bond length of each pair of elements (`E1 E2 r`); each must lie between the longest bond and the shortest distance not bonded of the pair in the references (checked when the table is built), and a pair not written gets the halfway value.
- `[types]`, `[bonds]`, `[angles]`, `[dihedrals]`, `[impropers]`: the parameters, in every library (the clayff libraries too: the ClayFF values of Cygan et al. 2004, and the particle's for `clayff_edge`). The charges are those of the reference atoms.
- `[references]`: the reference structures. These are extxyz files with the per-atom columns `fftype`, `ffcharge` and `bonds` (the 1-based ids of the bonded atoms), or LAMMPS data files with the type names in the Masses section and a Bonds section (Si, Al, Mg, Fe and Ti are bonded to the O within 2.5 Å).

The docstring of `envff.library` gives the full format. Libraries are looked up by name in `$ENVFF_LIBRARY_PATH`, then `~/.envff/libraries`, then the bundled folder (`envff list --paths`).

**Your own library.** First, `envff.new_library("mine", extends="oplsaa")` writes `~/.envff/libraries/mine.txt`. Then `envff.add_reference("mine", molecule, types=[...], charges=[...], bonds=[...])` adds a reference, and any parameter rows that are needed go into the text file. The table of reference environments is computed once and cached in `~/.cache/envff`. It is computed again when the references or the descriptor settings change. See `examples/oplsaa/user_library.py` (the junction of a block copolymer, extending `oplsaa`).

**Typing.**
Every library is typed and written the same way, in two steps:
1. **Bonds from the bond lengths.** Two atoms are bonded when they are nearer than the bond length of their pair of elements. The bond lengths are written in the library file (`[bond_lengths]`). In the bundled libraries they are halfway between the longest bond and the shortest distance of two atoms that are not bonded, both measured in the references (clayff: Si–O 2.41, Al–O 2.66, Mg–O 2.70 Å; oplsaa: C–C 1.99, C–H 1.51, C–O 1.86 Å), and H–O is 1.25 Å, set by hand: in MD at 300 K the H…O of a hydrogen bond comes to 1.43 Å, nearer than in any reference, and an O–H bond stretches to 1.12 Å. When the table is built, each written length is checked to lie between those two distances in the references, so a reference added that a length does not fit stops the build. A pair bonded in the references but not written gets the halfway value, which the log gives as a row to copy into the file. Elements that have no bond in the references (the ions) get no bonds. If a pair's bonds and non-bonded distances overlap in the references, the table is not built.
   The water molecules (an O bonded to two H only, each H to this O only) are then taken apart from the rest: their bonds to other atoms are taken out, so the mineral or the polymer is typed without the water and each water molecule on its own. A water O can come nearer than the Al–O or Mg–O bond length to an edge Al or Mg (1.92 Å in the minimised nano-gouge, `examples/nanogouge`), and ClayFF bonds it to nothing. This only decides which bonds are taken out; the water's type still comes from step 2. It is used when the only O with two H in the references is that of water (all bundled libraries); a library with another such O (an edge M–OH₂) does not take water apart. `report.json` lists the bonds taken out (`water_apart`).
2. **Type and charge from the SOAP of the covalent neighbourhood.** The SOAP of each atom is computed on the atoms within 4 bonds only, so other chains, the next layer, the water and the ions are left out. The nearest reference row of the same element gives the type and the charge.

The build stops when an atom is below the similarity threshold, when an atom's bonds are not those of its type in the references, when a molecule's charge is not a whole number, or when an element is not in the library.

**Force field.** Any force field with bonds, angles, dihedrals and impropers, given by type or by class. The bonds of step 1 of a type that no row of `[bonds]` names (the metals and bridging O of ClayFF) only give the SOAP its neighbourhood: they are not bonds of the force field, and the molecule they hold (a mineral layer, whose ClayFF charges do not add up to a whole number) is not checked for its charge. An angle on such a bond (the M–O–H of ClayFF, the edge M–O–M of `clayff_edge`) is written when a row of `[angles]` gives it. The charge comes with the type from the nearest row, so it is right only when the charge of a type is decided within 4 bonds (as in OPLS-AA, the water models and ClayFF); a force field that gives each residue its own charges (protein force fields) is outside what envff types.

## Test cases

The scripts and their results are in `examples/`.

| Test | Script | Result |
|---|---|---|
| Clay minerals (`clayff`, `clayff_edge`) | `examples/<folder>/` (`examples/README.md`) | No test structure is a reference. Water on the (001) slabs of 10 minerals and 6 water shapes on a slab (packmol; 692–4,249 atoms), the last frames of 19 MD runs with water at 300 K, a NaCl droplet on montmorillonite (105,977 atoms), the particle with edges, alone, twice and with a water film, and a nano-gouge of 3 such particles, dry and in water (66,900 atoms): 0 wrong types and 0 wrong charges, except 12 edge Mg of the minimised nano-gouge typed `mgb` for `mga` (same charge, LJ and angle constants). The written force fields minimise in LAMMPS. |
| Polymers (`oplsaa`) | `examples/oplsaa/` | 70 structures that are not references (long chains of 19 polymers, MD frames at 413 K and 600 K, random copolymers, 8 amorphous cells; 31,077 atoms): 0 wrong types and 0 wrong charges against Foyer. The 40 test structures of 2.0.0 keep every type with the 8 polymers added. Forces of the written files in LAMMPS against Foyer's OPLS-AA in OpenMM: within 5.2e−6 kcal/mol/Å in vacuum; RMS 3.2e−6 kcal/mol/Å at most in the periodic cells (Ewald / PME 1e−8). Melt densities of PE, PP and PIB at 413 K in LAMMPS: within 1.5% of OpenMM after 500 ps, and within 0.7% of OpenMM's 2 ns run. Frames of these LAMMPS melts, typed again from their coordinates and box: 0 wrong (424,422 atoms in 153 frames with the library of 2.0.0; 69,114 atoms in 25 frames with that of 2.1.0). A user library with one more reference (a short PE-b-PEO typed by Foyer) types a PE-b-PEO block copolymer, whose junction is in no reference of `oplsaa`: 0 wrong. |
| Polymers with GAFF2 and GAFF (`gaff2`, `gaff`) | `examples/gaff2/` | 74 structures that are not references (long chains of 21 polymers, MD frames at 413 K and 600 K, 4 random copolymers, 7 amorphous cells; 24,431 atoms): 0 wrong types against antechamber and 0 wrong charges against the increments, with each library. Forces of the written files in LAMMPS against tleap's prmtop in OpenMM: RMS 8e−5 kcal/mol/Å at most for 59 of the 74 structures (66 of 74 with `gaff`); the others differ where tleap itself is not consistent (a generic torsion added to some copies of a torsion of PTFE and PA6, and the order of the improper atoms of the second and later aromatic rings), as the folder's README shows. Melt densities at 413 K (300 ps NPT in LAMMPS with `gaff2`): PE 0.778, PP 0.785, PIB 0.823 g/cm³, against the measured 0.785, 0.791 and 0.849 (Fetters et al. 1994), so 1%, 1% and 3% below. The 93 frames of these melts typed again: 0 wrong. |
| Polyolefins, united atoms (`trappe_ua`) | `examples/trappe_ua/` | 18 structures that are not references (long chains, MD frames, 2 random copolymers, 4 amorphous cells; 7,728 sites): 0 wrong against Foyer. Forces against Foyer's TraPPE-UA in OpenMM: within 1.7e−5 kcal/mol/Å. Melt densities at 413 K (500 ps NPT): PE 0.782, PP 0.798, PIB 0.841 g/cm³ in LAMMPS, within 0.005 g/cm³ of OpenMM and 1% of the measured ones. The 153 frames of these melts typed again: 0 wrong for PE and PIB; 4 of the 51 PP frames have one CH nearer a CH2, and envff stops on each of them (bond check), so no file was written with a wrong type. |
| Silica, INTERFACE force field (`interface_charmm`) | `examples/interface_charmm/` | 16 IFF silica models that are not references (quartz, cristobalite, Q2 to Q4 and amorphous surfaces at 0–30% ionization; 29,778 atoms): 0 wrong types and charges against IFF's own; the Si charge depends on whether a neighbouring O is an SiO⁻. Two surfaces with water and NaCl, 12 ps of MD at 300 K, 10 frames typed again (72,080 atoms): 0 wrong. Energy and forces in LAMMPS against OpenMM built from IFF's own .psf and .prm: bonds and angles the same, Coulomb to about 1e−6 of its size, forces within 0.007 kcal/mol/Å. The clays of IFF are left out: their types are crystal sites that an inversion maps onto each other. |
| Other ClayFF minerals (`clayff`) | `examples/clayff_minerals/` | 18 crystals that are not references, from the Materials Project and ClayCode (Al(OH)₃ polymorphs, quartz, cristobalite, kaolin polytypes, micas, talc, brucite, lizardite, a smectite with Al and Fe; 162–672 atoms): 0 wrong. 7 minerals that stopped the build were added as references. The NPT frames at 300 K of 9 minerals, typed again: 0 wrong in 41 frames, 4 frames stopped (an Al–O stretched past the bond length, or an H just below the threshold). Gibbsite (001) with water (1,737 atoms): 0 wrong. |
| Water | `examples/md_check.py` | NPT with the LAMMPS Python module. TIP3P: 299.5 K, 0.965(3) g/cm³. SPC/E: 299.3 K, 0.985(5) g/cm³ (10 Å cutoff, no tail correction). |
| Swelling curve | `examples/montmorillonite_swelling/` | d001 of Na montmorillonite against its water content, NPT with the `clayff` force field, compared with Cygan et al. (2004). |

Besides envff, the clay examples need packmol (water) and pymatgen (surfaces). The polymer examples need Foyer (AmberTools for `gaff2`), OpenMM, ParmEd, RDKit, Open Babel and packmol to remake the library, the test structures and the OpenMM side. The water libraries are remade from OpenMM's files by `examples/water/make_library_txt.py`.

**How the MD of the tests was run.** The examples run LAMMPS through its Python module (`pip install "lammps[mpi]"`, LAMMPS 22 Jul 2025). Some results kept in `examples/` were run before that change, with the same LAMMPS commands written to an input file and the `lmp` executable (the clay MD on another computer over SSH; see each folder's README). Those runs used Ewald where the Homebrew LAMMPS crashed when PPPM was set up a second time.

## Layout

```
src/envff/              the package: api.py (build, System), library.py (library files), molecular.py (the typing),
                         lammps.py (system.data and system.settings)
src/envff/libraries/    the bundled libraries (*.txt) and their reference structures
src/envff_cui/          ClayFF helpers of the examples (the ClayFF types of the bond-graph rule, water and ions with
                         packmol, surfaces)
examples/                quick start, your own library, short MD checks, and all the test cases (examples/README.md); the MD
                         of the clay examples (clay_md.py)
```

## License

MIT (`LICENSE`).
