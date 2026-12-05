# Polyolefins with TraPPE-UA (`trappe_ua`)

The library `trappe_ua` assigns the united-atom types of TraPPE-UA from the SOAP of each site alone (M. G. Martin and J. I. Siepmann, J. Phys. Chem. B 102, 2569 (1998) and 103, 4508 (1999)). A united atom is a carbon with its hydrogens: CH3, CH2, CH or a C with no H. The structure gives each site as a C atom at the position of the carbon, with no H. An all-atom structure with its H removed will do. The parameters come from Foyer's `trappe-ua.xml` (Foyer 1.3.0). The 32 reference structures are oligomers of 4 polymers, typed by Foyer. The library was added in envff 2.1.

The polymers are listed in `uapolymers.POLYMERS`:
- PE;
- atactic PP;
- PIB;
- atactic poly(1-butene) (P1B).

The library writes:
- **Types:** CH3_sp3, CH2_sp3, CH_sp3 and C_sp3, from the alkane types of `trappe-ua.xml`. The mass of each type is that of its group. There are no charges. CH4 is in the file too, but no reference has methane.
- **LJ:** Lorentz–Berthelot mixing, cut at 14 Å with the tail correction, and no LJ within 3 bonds (`special_bonds lj/coul 0 0 0`).
- **Bonds:** TraPPE fixes them at 1.54 Å. The library keeps Foyer's harmonic bonds, K = 600.4 kcal/mol/Å² and r0 = 1.54 Å. For fixed bonds, add `fix shake` in LAMMPS.
- **Angles:** harmonic, K = 62.1 kcal/mol/rad² (k/k_B = 62,500 K/rad²).
- **Torsions:** the cosine series of TraPPE as `dihedral_style fourier`, converted from Foyer's Ryckaert–Bellemans form. The constant term is dropped, so the torsion energy differs from Foyer's by a constant. The forces are the same.

Foyer's file has no torsion for CHx–C–C–CHy and CHx–CH–C–CHy, a C with no H bonded to a C or a CH. Like Foyer, envff leaves them out and reports them in `report.json`. The polymers here have none of these bonds.

## Files

| File | What it does |
|---|---|
| `uapolymers.py` | Code shared by the scripts below. The chains are those of `../oplsaa/polymers.py` with their H removed. It also types them with Foyer, builds the OpenMM System of Foyer's TraPPE-UA, and does the MD in vacuum and the amorphous cells (packmol). |
| `make_library_txt.py` | Writes the parameters of `src/envff/libraries/trappe_ua.txt` from Foyer's `trappe-ua.xml`. |
| `make_refs.py` | Makes the 32 references (`src/envff/libraries/trappe_ua/`) and the test structures (`test/`), all typed by Foyer. It also writes the C–C bond length of the library. |
| `make_cells.py` | Makes the 4 amorphous cells of `test/`. Each box is wider than twice the cutoff at the melt density. |
| `test_typing.py` | Runs envff on every test structure, given only the sites (as C) and their coordinates. It compares the types, the bonds and the dihedrals without parameters with Foyer's. Writes `results/typing.json`. |
| `forces_openmm.py`, `forces_lammps.py` | Compute the force on every site twice: from Foyer's TraPPE-UA in OpenMM, and from envff's force field in LAMMPS (`run 0`). Write `results/forces.json`. |
| `md_prepare.py`, `md_lammps.py`, `md_openmm.py`, `md_density.py` | Run NPT MD of the PE, PP and PIB melts at 413 K and 1 bar, from the same start, with envff's force field in LAMMPS and with Foyer's in OpenMM. Write `md/` and `results/md_density.json`. |
| `test_frames.py` | Types every frame of the LAMMPS melt MD from its sites and box, and compares with Foyer's types and bonds of the start. Writes `results/frames.json`. |

## Commands

The environments are those of `../oplsaa` (Foyer, OpenMM, ParmEd, RDKit, Open Babel and packmol; envff and the LAMMPS Python module).

```bash
cd examples/trappe_ua
# the library (Foyer environment)
python make_library_txt.py ../../src/envff/libraries/trappe_ua.txt
python make_refs.py ../../src/envff/libraries test
python make_cells.py test
# typing (envff)
python test_typing.py test WORK results/typing.json
# forces
python forces_openmm.py test WORK/openmm.npz                          # Foyer environment
python forces_lammps.py test WORK/openmm.npz WORK results/forces.json
# melt MD
python md_prepare.py test md PE PP PIB                                # Foyer environment
python md_lammps.py md 500 PE PP PIB                                  # LAMMPS Python module
python md_openmm.py md 500 PE PP PIB                                  # Foyer environment
python md_density.py md 100 results/md_density.json PE PP PIB
python test_frames.py md results/frames.json PE PP PIB                 # the frames of the LAMMPS melt MD
```

Open Babel's `--gen3d` is not deterministic, so a new run of `make_refs.py` gives other structures. The structures that were used are in the repository.

## References of the library

There are 8 structures for each polymer, as in `oplsaa` (32 structures, 754 sites; 184 rows of the SOAP table after pruning):
- a 5-mer and an 8-mer as built, minimised with Foyer's force field;
- a 5-mer of another tacticity after 10 ps of MD at 413 K in vacuum;
- 5 frames (10 to 50 ps) of MD at 413 K in vacuum of another 8-mer, which folds up.

The bond length of C–C is 1.95 Å. It is halfway between the longest bond (1.634 Å) and the shortest distance of two sites not bonded (2.263 Å) in the references. The SOAP settings are those of `oplsaa`: the sites within 4 bonds, r_cut 5 Å. The SOAP sees how many C each C is bonded to, and so tells CH3, CH2, CH and C apart.

## Results

### Types (`results/typing.json`)

None of these structures is a reference.

| Structures | Sites | Wrong types | Bonds differing | Lowest similarity |
|---|---|---|---|---|
| 4 long chains: PE C100, the others 20 units, with another tacticity than the references | 60–100 | 0 | 0 | 0.992–1.000 |
| the same after 10 ps at 413 K in vacuum | 60–100 | 0 | 0 | 0.994–0.999 |
| the same after 10 ps at 600 K in vacuum | 60–100 | 0 | 0 | 0.995–0.998 |
| random copolymers: ethylene–propylene and ethylene–1-butene | 72, 96 | 0 | 0 | 0.995, 0.992 |
| 4 amorphous cells: PE (16 × C100), PP (12 × 50 units), PIB (10 × 40) and P1B (10 × 40), periodic | 1,600–1,800 | 0 | 0 | 0.985–0.998 |

In total, the 18 structures hold 7,728 sites, and every one gets Foyer's type. The bonds made from the bond length are Foyer's bonds in all 18 structures. No dihedral is left without parameters, by envff or by Foyer.

### Forces (`results/forces.json`)

The forces of the files envff writes (LAMMPS) and of Foyer's TraPPE-UA (OpenMM) agree on every site of the 18 structures. The RMS difference is at most 1.0e-5 kcal/mol/Å, and the largest difference 1.7e-5 kcal/mol/Å. The RMS force is 0.14 to 35 kcal/mol/Å.

ParmEd needs one fix here. When it makes the OpenMM System from Foyer's structure, it gives the two end atoms of every torsion the full LJ. Foyer's file says no LJ within 3 bonds (`lj14scale="0"`), but then Foyer writes no 1-4 pairs, and ParmEd falls back to the scaling factor of the torsions, which is 1. `uapolymers.system` sets these 1-4 pairs to zero, as TraPPE has them. Without the fix, the forces differed by up to 34 kcal/mol/Å.

### Melt MD (`results/md_density.json`)

`md_prepare.py` compresses each cell in OpenMM with Foyer's force field (350 ps; the start of PE on the CPU, those of PP and PIB on the GPU). From the same start, 500 ps of NPT MD at 413 K and 1 bar were run with envff's files in LAMMPS (`md_lammps.py`, Nosé–Hoover) and with Foyer's force field in OpenMM (`md_openmm.py`, Langevin and a Monte Carlo barostat, on the GPU). The density is the mean after 100 ps, with the standard error of 5 blocks.

| Melt | LAMMPS, envff (g/cm³) | OpenMM, Foyer (g/cm³) | Measured (g/cm³) |
|---|---|---|---|
| PE (16 × C100) | 0.782 (0.001) | 0.779 (0.001) | 0.785 |
| PP (12 × 50 units) | 0.798 (0.001) | 0.793 (0.002) | 0.791 |
| PIB (10 × 40 units) | 0.841 (0.002) | 0.842 (0.002) | 0.849 |

The numbers in brackets are standard errors. The measured densities are those of Fetters, Lohse, Richter, Witten and Zirkel (Macromolecules 27, 4639 (1994)) at 413 K, for long chains; the MD chains are short. envff's files in LAMMPS and Foyer's force field in OpenMM give the same density within 0.005 g/cm³, and both are within 1% of the measured ones.

### MD frames of the melts (`results/frames.json`)

`test_frames.py` types every frame of the LAMMPS melt MD (a frame every 10 ps, 51 per polymer) from its sites and box alone, and compares with Foyer's types and bonds of the start.

| Melt | Frames | Sites typed | Wrong | Frames that stop | Bonds differing | Lowest similarity |
|---|---|---|---|---|---|---|
| PE | 51 | 81,600 | 0 | 0 | 0 | 0.981 |
| PP | 51 | 91,800 | 4 | 4 | 0 | 0.975 |
| PIB | 51 | 81,600 | 0 | 0 | 0 | 0.984 |

In 4 of the 51 frames of PP (at 30, 200, 210 and 440 ps), one CH site is nearer a row of CH2 than any row of CH (at 30 ps by 0.0007 in similarity). envff stops on each of these frames: the site has three bonds, and its type CH2_sp3 has two ("bonded to C3, but its type CH2_sp3 has C2"). So no file is written with a wrong type; the frames that stop are the 4 frames with a wrong type. The references are oligomers in vacuum, as in `oplsaa`; frames of a PP melt among them would likely remove these stops. The smallest margin of the PP frames is 0.0003, those of PE and PIB 0.0071 and 0.0062.
