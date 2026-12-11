# envff

envff (environment-based force field) is a Python package that turns a structure file into a force field for LAMMPS. It assigns a force-field type and a charge to every atom. It does this by comparing each atom's local environment, as a descriptor, with reference structures whose types and charges are known. It then writes the LAMMPS data and settings files. The method does not depend on the descriptor; this version uses SOAP.

envff was called soapff up to soapff 1.0.1 (tags `soapff-v1.0.0`, `soapff-v1.0.1`). envff 1.0.0 renames the package (`import envff`, the command `envff`, `$ENVFF_CACHE`, `$ENVFF_LIBRARY_PATH`, `~/.envff/libraries`); the typing code is that of soapff 1.0.1. Files written before the rename (the `report.json`, `system.settings`, logs and inputs stored in the examples) carry the old name.

Version 1.1.0 adds force fields and examples: the `gaff2` and `gaff` libraries (21 polymers), the `trappe_ua` library, 8 more polymers in `oplsaa`, 7 more minerals in `clayff`, and a script that builds the INTERFACE force field for silica from the authors' files. The typing code is that of 1.0.0. One thing written changed: the atoms of an improper whose row has a wildcard or a type twice now take the order of tleap (AMBER); of the bundled libraries, only `gaff2` and `gaff` have impropers. The results of the envff paper are those of tag `v1.0.0`: some of its numbers change with the larger libraries of 1.1.0.

Version 1.2.0 adds proteins and simple minerals: the `amber14sb` library (AMBER ff14SB with TIP3P; the charges per residue from a new optional section `[fragments]`); an optional section `[pairs]` (a row per pair of types in any LAMMPS pair style or `hybrid/overlay`, with no mixing) and with it the ionic libraries `bks` (SiO₂), `pedone` (oxides, silicates and glasses) and `matsui_akaogi` (TiO₂); hydroxylated silica surfaces in `clayff` and `clayff_oplsaa`; more polymers: `gaff2` and `gaff` gain polyacrylamide, poly(acrylic acid), PVP, PEEK, Kapton polyimide, an MDI–BDO polyurethane, cellulose, chitosan and a cross-linked DGEBA–DETA epoxy network (360 references; 102 test structures, 34,142 atoms, 0 wrong); the charges of 1.1.0 are unchanged. A library without the new sections writes the same files as 1.1.0, byte for byte.

The versions were renumbered on 2026-12-11 so that the version of the envff paper is 1.0.0: envff 2.0.0, 2.1.0 and 2.2.0 are now 1.0.0, 1.1.0 and 1.2.0. Only the number changed. Tag `v1.0.0` is the commit of 2.0.0 (0f1df04, tag `old-v2.0.0`) with the version number changed; the commits of 2.1.0 (90a077a) and 2.2.0 (e67fbc6) keep the old numbers in their messages, and the `report.json` files written before the renumbering record `"envff": "2.0.0"`. The tags of soapff were renamed `soapff-v0.2.0`, `soapff-v1.0.0` and `soapff-v1.0.1`.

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
- **Bundled libraries:** ClayFF (clay minerals, and Al and Fe oxides and hydroxides), OPLS-AA (polymers: 19 polymers and their copolymers, types and charges as Foyer gives them), GAFF2 and GAFF (21 polymers and their copolymers, types as antechamber gives them, charges from bond charge increments fitted to AM1-BCC), TraPPE-UA (united-atom polyolefins), AMBER ff14SB (proteins), BKS, Pedone and Matsui–Akaogi (silica, oxides, silicate glasses and TiO₂; one type per element), TIP3P and SPC/E (water and ions). The INTERFACE force field for silica is built on your computer from the authors' files (`examples/interface_charmm`), as they carry no license.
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
| `clayff` | Bulk crystals of 11 layered minerals and their (001) slabs; 7 other minerals (boehmite, diaspore, corundum, goethite, hematite, nontronite, a smectite with Al and Fe; `examples/clayff_minerals`); 4 hydroxylated silica slabs (quartz (001) and (101), cristobalite (101), a slab of a BKS glass; `examples/clayff_silica`) | ClayFF (Cygan et al. 2004), flexible SPC water |
| `clayff_edge` | Montmorillonite particle with edges | Underwood & Bourg (2020) |
| `clayff_oplsaa` | 11 layered mineral crystals and their (001) slabs, the 7 other minerals and the 4 silica slabs of `clayff`, water and the ions of ClayFF, and 11 polymers typed by Foyer, in its own folder (135 structures) | ClayFF and OPLS-AA as one force field: Lorentz–Berthelot for every pair, the 1-4 pairs of OPLS-AA × 0.5 (as Szczerba & Kalinichev 2016) |
| `oplsaa` | 152 oligomer structures of 19 polymers (5-mers, 8-mers and MD frames at 413 K), typed by Foyer: PE, PP, PIB, PB, PI, PEO, PMMA, PMA, PVA, PAN, PTFE, and since 1.1.0 poly(1-butene), PEA, PBA, PEMA, PBMA, PVDF, POM, PCL | OPLS-AA (Jorgensen et al. 1996; from Foyer 1.3.0 `oplsaa.xml`; the bonded terms by class, the Ryckaert–Bellemans torsions as `dihedral_style fourier`) |
| `gaff2` | 360 structures, typed by antechamber: oligomers of 29 polymers (5-mers, 8-mers and MD frames at 413 K) and 4 copolymers, capped fragments of an epoxy network, and 38 extra structures (torsion scans and hot frames). The polymers are the 11 of the first `oplsaa`, POM, PS, PVC, PVAc, PVDF, PLA, PCL, PET, nylon 6 and polycarbonate, and since 1.2.0 polyacrylamide (PAM), poly(acrylic acid) (PAA), PVP, PEEK, Kapton polyimide (`PIM`; `PI` is polyisoprene), an MDI–BDO polyurethane (PU), cellulose, chitosan and a DGEBA–DETA epoxy network | GAFF2 (Wang et al. 2004; `gaff2.dat` 2.2.30 of AmberTools 26); the charges from bond charge increments fitted to AM1-BCC (RMS 0.028 e from AM1-BCC for the polymers of 1.1.0, whose increments are unchanged; 0.016–0.051 e per polymer for those of 1.2.0) |
| `gaff` | The same 360 structures, typed by antechamber with `-at gaff` | GAFF (`gaff.dat` 1.81 of AmberTools 26); the same charges |
| `trappe_ua` | 32 oligomer structures of PE, PP, PIB and poly(1-butene), united atoms (a C site per CH3, CH2, CH or C), typed by Foyer | TraPPE-UA (Martin & Siepmann 1998, 1999; from Foyer 1.3.0 `trappe-ua.xml`; harmonic bonds as in Foyer) |
| `interface_charmm` (not bundled) | Built by `examples/interface_charmm/build_library.py` from the IFF v1.5 zip: 8 silica models of IFF (α-quartz; Q2, Q2/Q3, Q3, Q3/Q4, Q4 and amorphous Q3 surfaces, ionized and not) and TIP3P water with NaCl | INTERFACE force field v1.5, CHARMM version (Heinz et al. 2013; silica: Emami et al. 2014), CHARMM TIP3P water |
| `amber14sb` | 64 structures typed by tleap (ff14SB): hen egg-white and T4 lysozyme (1AKI, 2LZM), every amino acid and HID/HIE/HIP at an N and a C terminus, HID/HIE/HIP, ASH, GLH, LYN and CYS in capped fragments, CYX (disulfides), ACE/NME caps; and the water and ions of `tip3p` | AMBER ff14SB (Maier et al. 2015; `parm10.dat` + `frcmod.ff14SB` of AmberTools 26, every row checked against OpenMM's `protein.ff14SB.xml`), TIP3P and its ions; the charges per residue from the section `[fragments]` |
| `bks` | α-quartz and α-cristobalite (Materials Project) and a SiO₂ glass of 900 atoms made with the library; each atom typed by its element (`examples/oxides`) | BKS (van Beest et al. 1990) with the 30–6 wall of Saika-Voivod et al. (2004), short-range terms cut and shifted at 10 Å; Coulomb by PPPM |
| `pedone` | α-quartz, corundum, periclase, lime, Na₂O, Li₂O, K₂O (Materials Project) and a Na₂O·2SiO₂ glass of 1,008 atoms; Li, Na, K, Mg, Ca, Al, Si, O by element | Pedone et al. (2006), Morse + C/r¹² (`pair_style pedone`, LAMMPS 17Apr2024 or later), cut at 10 Å |
| `matsui_akaogi` | Rutile and anatase (Materials Project); Ti and O by element | Matsui & Akaogi (1991) for TiO₂, Buckingham cut at 12 Å |
| `tip3p` | Water, NaCl and 14 ions | TIP3P (rigid), Joung–Cheatham 2008 monovalent and Li–Merz 2013 divalent ions |
| `spce` | The same, for SPC/E | SPC/E (rigid) and its ions |

**Library files.** Each library is a text file (`src/envff/libraries/*.txt`) with these sections:

- `[library]`: `name`, `reference` (the papers of the force field) and, for a library built on another, `extends`.
- `[soap]`, `[lammps]`: the descriptor (and the similarity threshold) and the LAMMPS styles.
- `[bond_lengths]`: the bond length of each pair of elements (`E1 E2 r`); each must lie between the longest bond and the shortest distance not bonded of the pair in the references (checked when the table is built), and a pair not written gets the halfway value.
- `[types]`, `[bonds]`, `[angles]`, `[dihedrals]`, `[impropers]`: the parameters, in every library (the clayff libraries too: the ClayFF values of Cygan et al. 2004, and the particle's for `clayff_edge`). The charges are those of the reference atoms.
- `[pairs]` (optional): the non-bonded terms per pair of types (`t1 t2 [substyle] coefficients`, `*` for every type), for force fields that give each pair its own terms (Buckingham, Morse; `bks`, `pedone`, `matsui_akaogi`). There is no mixing then, and a pair of types present with no row stops the build.
- `[fragments]` (optional): `cut = T1 T2` and `depth = 12`: the type and charge come from the fragment (residue) of the atom rather than from its SOAP, for force fields whose charges belong to a residue (`amber14sb`). A library without it is typed as before.
- `[references]`: the reference structures. These are extxyz files with the per-atom columns `fftype`, `ffcharge` and `bonds` (the 1-based ids of the bonded atoms), or LAMMPS data files with the type names in the Masses section and a Bonds section (Si, Al, Mg, Fe and Ti are bonded to the O within 2.5 Å).

The docstring of `envff.library` gives the full format. Libraries are looked up by name in `$ENVFF_LIBRARY_PATH`, then `~/.envff/libraries`, then the bundled folder (`envff list --paths`).

**Your own library.** First, `envff.new_library("mine", extends="oplsaa")` writes `~/.envff/libraries/mine.txt`. Then `envff.add_reference("mine", molecule, types=[...], charges=[...], bonds=[...])` adds a reference, and any parameter rows that are needed go into the text file. The table of reference environments is computed once and cached in `~/.cache/envff`. It is computed again when the references or the descriptor settings change. See `examples/oplsaa/user_library.py` (the junction of a block copolymer, extending `oplsaa`).

**Typing.**
Every library is typed and written the same way, in two steps (three with `[fragments]`):
1. **Bonds from the bond lengths.** Two atoms are bonded when they are nearer than the bond length of their pair of elements. The bond lengths are written in the library file (`[bond_lengths]`). In the bundled libraries they are halfway between the longest bond and the shortest distance of two atoms that are not bonded, both measured in the references (clayff: Si–O 2.41, Al–O 2.66, Mg–O 2.70 Å; oplsaa: C–C 1.99, C–H 1.51, C–O 1.86 Å), and H–O is 1.25 Å, set by hand: in MD at 300 K the H…O of a hydrogen bond comes to 1.43 Å, nearer than in any reference, and an O–H bond stretches to 1.12 Å. When the table is built, each written length is checked to lie between those two distances in the references, so a reference added that a length does not fit stops the build. A pair bonded in the references but not written gets the halfway value, which the log gives as a row to copy into the file. Elements that have no bond in the references (the ions) get no bonds. If a pair's bonds and non-bonded distances overlap in the references, the table is not built.
   The water molecules (an O bonded to two H only, each H to this O only) are then taken apart from the rest: their bonds to other atoms are taken out, so the mineral or the polymer is typed without the water and each water molecule on its own. A water O can come nearer than the Al–O or Mg–O bond length to an edge Al or Mg (1.92 Å in the minimised nano-gouge, `examples/nanogouge`), and ClayFF bonds it to nothing. This only decides which bonds are taken out; the water's type still comes from step 2. It is used when the only O with two H in the references is that of water (all bundled libraries); a library with another such O (an edge M–OH₂) does not take water apart. `report.json` lists the bonds taken out (`water_apart`).
2. **Type and charge from the SOAP of the covalent neighbourhood.** The SOAP of each atom is computed on the atoms within 4 bonds only, so other chains, the next layer, the water and the ions are left out. The nearest reference row of the same element gives the type and the charge.
3. **Fragments** (only for a library with `[fragments]`). The molecules are cut at the bonds between the given types, and each atom takes the type and charge of the reference atom whose fragment is the same: the number of atoms of each type at each bond distance, up to `depth` bonds. This does not depend on the conformation.

The build stops when an atom is below the similarity threshold, when an atom's bonds are not those of its type in the references, when a molecule's charge is not a whole number, or when an element is not in the library.

**Force field.** Any force field with bonds, angles, dihedrals and impropers, given by type or by class. The bonds of step 1 of a type that no row of `[bonds]` names (the metals and bridging O of ClayFF) only give the SOAP its neighbourhood: they are not bonds of the force field, and the molecule they hold (a mineral layer, whose ClayFF charges do not add up to a whole number) is not checked for its charge. An angle on such a bond (the M–O–H of ClayFF, the edge M–O–M of `clayff_edge`) is written when a row of `[angles]` gives it. The charge comes with the type from the nearest row, so it is right only when the charge of a type is decided within 4 bonds (as in OPLS-AA, GAFF2 with the bond charge increments, the water models and ClayFF). A force field that gives each residue its own charges (AMBER ff14SB, library `amber14sb`) uses the section `[fragments]`: the molecules are cut at the bonds between two given types (the peptide bonds), and each atom takes the type and charge of the reference atom whose fragment, counted up to 12 bonds, is the same; a residue that no reference has stops the build (`examples/amber14sb`). Non-bonded terms given per pair of types rather than per type (Buckingham, Morse) are written from `[pairs]`.

## Test cases

The scripts and their results are in `examples/`.

| Test | Script | Result |
|---|---|---|
| Clay minerals (`clayff`, `clayff_edge`) | `examples/<folder>/` (`examples/README.md`) | No test structure is a reference. Water on the (001) slabs of 10 minerals and 6 water shapes on a slab (packmol; 692–4,249 atoms), the last frames of 19 MD runs with water at 300 K, a NaCl droplet on montmorillonite (105,977 atoms), the particle with edges, alone, twice and with a water film, and a nano-gouge of 3 such particles, dry and in water (66,900 atoms): 0 wrong types and 0 wrong charges, except 12 edge Mg of the minimised nano-gouge typed `mgb` for `mga` (same charge, LJ and angle constants). The written force fields minimise in LAMMPS. |
| Polymers (`oplsaa`) | `examples/oplsaa/` | 70 structures that are not references (long chains of 19 polymers, MD frames at 413 K and 600 K, random copolymers, 8 amorphous cells; 31,077 atoms): 0 wrong types and 0 wrong charges against Foyer. The 40 test structures of 1.0.0 keep every type with the 8 polymers added. Forces of the written files in LAMMPS against Foyer's OPLS-AA in OpenMM: within 5.2e−6 kcal/mol/Å in vacuum; RMS 3.2e−6 kcal/mol/Å at most in the periodic cells (Ewald / PME 1e−8). Melt densities of PE, PP and PIB at 413 K in LAMMPS: within 1.5% of OpenMM after 500 ps, and within 0.7% of OpenMM's 2 ns run. Frames of these LAMMPS melts, typed again from their coordinates and box: 0 wrong (424,422 atoms in 153 frames with the library of 1.0.0; 69,114 atoms in 25 frames with that of 1.1.0). A user library with one more reference (a short PE-b-PEO typed by Foyer) types a PE-b-PEO block copolymer, whose junction is in no reference of `oplsaa`: 0 wrong. |
| Polymers with GAFF2 and GAFF (`gaff2`, `gaff`) | `examples/gaff2/` | 74 structures that are not references (long chains of 21 polymers, MD frames at 413 K and 600 K, 4 random copolymers, 7 amorphous cells; 24,431 atoms): 0 wrong types against antechamber and 0 wrong charges against the increments, with each library. Forces of the written files in LAMMPS against tleap's prmtop in OpenMM: RMS 8e−5 kcal/mol/Å at most for 59 of the 74 structures (66 of 74 with `gaff`); the others differ where tleap itself is not consistent (a generic torsion added to some copies of a torsion of PTFE and PA6, and the order of the improper atoms of the second and later aromatic rings), as the folder's README shows. Added in 1.2.0: 28 more structures (long chains of the 8 new polymers, their MD frames at 413 K and 600 K, 3 amorphous cells, and an epoxy network of 1,140 atoms at 90% conversion that is not the network of the references; 9,711 atoms): 0 wrong with each library, and the 74 structures of 1.1.0 stay 0 wrong. Forces of 25 of the 27 new chains, frames and cells: RMS 2.3e−4 kcal/mol/Å at most; the 2 hot PU frames differ by the improper order of tleap; the network's forces were not compared (its box is too small for OpenMM's cutoff). Limits of the epoxy network: of 16 frames of its 300 K MD typed again, 9 are right and 7 stop on a charge that is not a whole number (none is typed wrong without notice), so build the force field of a network once, from a built or minimised structure; and its density at 300 K, 1.094 g/cm³, is 6–9% below the 1.16–1.20 g/cm³ measured for amine-cured DGEBA, after a short run that was still rising. PDMS is left out: GAFF and GAFF2 have no Si type. Melt densities at 413 K (300 ps NPT in LAMMPS with `gaff2`): PE 0.778, PP 0.785, PIB 0.823 g/cm³, against the measured 0.785, 0.791 and 0.849 (Fetters et al. 1994), so 1%, 1% and 3% below. The 93 frames of these melts typed again: 0 wrong. |
| Polyolefins, united atoms (`trappe_ua`) | `examples/trappe_ua/` | 18 structures that are not references (long chains, MD frames, 2 random copolymers, 4 amorphous cells; 7,728 sites): 0 wrong against Foyer. Forces against Foyer's TraPPE-UA in OpenMM: within 1.7e−5 kcal/mol/Å. Melt densities at 413 K (500 ps NPT): PE 0.782, PP 0.798, PIB 0.841 g/cm³ in LAMMPS, within 0.005 g/cm³ of OpenMM and 1% of the measured ones. The 153 frames of these melts typed again: 0 wrong for PE and PIB; 4 of the 51 PP frames have one CH nearer a CH2, and envff stops on each of them (bond check), so no file was written with a wrong type. |
| Silica, INTERFACE force field (`interface_charmm`) | `examples/interface_charmm/` | 16 IFF silica models that are not references (quartz, cristobalite, Q2 to Q4 and amorphous surfaces at 0–30% ionization; 29,778 atoms): 0 wrong types and charges against IFF's own; the Si charge depends on whether a neighbouring O is an SiO⁻. Two surfaces with water and NaCl, 12 ps of MD at 300 K, 10 frames typed again (72,080 atoms): 0 wrong. Energy and forces in LAMMPS against OpenMM built from IFF's own .psf and .prm: bonds and angles the same, Coulomb to about 1e−6 of its size, forces within 0.007 kcal/mol/Å. The clays of IFF are left out: their types are crystal sites that an inversion maps onto each other. |
| Other ClayFF minerals (`clayff`) | `examples/clayff_minerals/` | 18 crystals that are not references, from the Materials Project and ClayCode (Al(OH)₃ polymorphs, quartz, cristobalite, kaolin polytypes, micas, talc, brucite, lizardite, a smectite with Al and Fe; 162–672 atoms): 0 wrong. 7 minerals that stopped the build were added as references. The NPT frames at 300 K of 9 minerals, typed again: 0 wrong in 41 frames, 4 frames stopped (an Al–O stretched past the bond length, or an H just below the threshold). Gibbsite (001) with water (1,737 atoms): 0 wrong. |
| Silica surfaces with ClayFF (`clayff`, `clayff_oplsaa`) | `examples/clayff_silica/` | 4 hydroxylated silica slabs added as references (quartz (001) and (101), cristobalite (101), a slab of a BKS glass; 4.7–9.6 OH/nm²). 8 slabs that are not references (5 other quartz and cristobalite faces, 3 slabs of two BKS glasses; 5.8–8.7 OH/nm², Q1–Q4 Si; 9,309 atoms): 0 wrong. The same with water (packmol; 22,701 atoms): 0 wrong, and the force fields minimise. 40 MD frames at 300 K typed again (113,499 atoms): 0 wrong; 3 frames of one glass slab stop on 2 atoms each, where a Si moved from one O to another (ClayFF has no Si–O bond). A PVA chain on the glass in water with `clayff_oplsaa` (3,709 atoms): 0 wrong, the silanols told from the OH of PVA; its 5 MD frames stop on the same 2 atoms, the other 18,535 atoms 0 wrong. The tests of `examples/clayff_minerals` and the 19 water MD frames, typed again: 0 wrong, as before. SiO⁻ is not in ClayFF and is left out. |
| Oxides and silicates (`bks`, `pedone`, `matsui_akaogi`) | `examples/oxides/` | 15 crystals that are not references (10,322 atoms) and 8 frames of the two glasses (7,632 atoms): 0 wrong types and charges; an element the library lacks stops the build. Forces of the written files against an input written by hand from the papers (LAMMPS lepton, units metal, Ewald 1e−10): within 2.7e−7 eV/Å (RMS forces 1.2–8.4 eV/Å). Matsui–Akaogi TiO₂ at 700 K and 0.75 GPa: densities 4.311, 3.852, 4.130 g/cm³ for rutile, anatase, brookite, against 4.312, 3.851, 4.131 of Reinhardt (2019). Pedone CaO: a = 4.7748 Å, as the LAMMPS example. The 300 K densities of 23 silicates and oxides and two glasses are in the folder's README (the BKS SiO₂ glass at 1 atm is 18% denser than silica glass). |
| Proteins (`amber14sb`) | `examples/amber14sb/` | No test structure is a reference. Ubiquitin, BPTI, crambin, Trp-cage, 5 fragments of ubiquitin (free and capped with ACE/NME), 3 frames of a 300 K MD of ubiquitin, and ubiquitin in TIP3P with 0.15 M NaCl (17,177 atoms): 0 wrong types and 0 wrong charges against tleap. Forces of the written files in LAMMPS against tleap's prmtop in OpenMM: RMS 2.9e−5 kcal/mol/Å at most in vacuum (12 structures, total energy within 1e−3 kcal/mol); RMS 1.8e−4 kcal/mol/Å in water (PPPM / PME 1e−6). The solvated ubiquitin minimises and runs 2 ps of NVT at 300 K in LAMMPS; its 5 frames typed again: 0 wrong. The 9 libraries of 1.1.0 write the same files as 1.1.0, byte for byte. |
| Water | `examples/md_check.py` | NPT with the LAMMPS Python module. TIP3P: 299.5 K, 0.965(3) g/cm³. SPC/E: 299.3 K, 0.985(5) g/cm³ (10 Å cutoff, no tail correction). |
| Swelling curve | `examples/montmorillonite_swelling/` | d001 of Na montmorillonite against its water content, NPT with the `clayff` force field, compared with Cygan et al. (2004). |

Besides envff, the clay examples need packmol (water) and pymatgen (surfaces). The polymer examples need Foyer (AmberTools for `gaff2`), OpenMM, ParmEd, RDKit, Open Babel and packmol to remake the library, the test structures and the OpenMM side. The water libraries are remade from OpenMM's files by `examples/water/make_library_txt.py`. `examples/amber14sb` needs AmberTools (tleap) and OpenMM to remake its library and to compare; `pedone` needs `pair_style pedone` (LAMMPS 17Apr2024 or later) and the force check of `examples/oxides` the LEPTON package.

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
