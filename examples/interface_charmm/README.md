# Example: the INTERFACE force field for silica (`interface_charmm`)

The INTERFACE force field (IFF) of the Heinz group adds inorganic compounds to common force fields. This example makes an envff library of IFF v1.5, CHARMM version, for silica. It covers bulk quartz and cristobalite and the silica surfaces of Emami et al. (2014): Q2, Q2/Q3, Q3, Q3/Q4, Q4 and amorphous Q3, each at several degrees of ionization. The water is the TIP3P of CHARMM. The ions are the Na⁺ of IFF and the Cl⁻ of CHARMM 27.

- H. Heinz, T.-J. Lin, R. K. Mishra, F. S. Emami, Langmuir 29, 1754 (2013)
- F. S. Emami, V. Puddu, R. J. Berry, V. Varshney, S. V. Patwardhan, C. C. Perry, H. Heinz, Chem. Mater. 26, 2647 (2014)
- IFF v1.5: https://bionanostructures.com/interface-md/

## Why the library is built here and not shipped

The IFF files carry no license. So envff ships no IFF file, no IFF parameter and no IFF model, and nothing made from them. Instead, `build_library.py` downloads the zip of IFF v1.5 from the authors' site and checks its sha256. It then builds the library on your computer. The files of the zip are only read as text.

`.gitignore` keeps everything made from IFF out of git: `download/`, `library/` and `out/`. Only the scripts, this README and `results.json` are in the repository. `results.json` holds numbers only: atom counts, similarities, energies. It has no IFF charges or coordinates.

## Usage

```
python build_library.py [--zip=PATH] [--install]   # download/, library/interface_charmm.txt and its references
python run.py [models] [md] [lammps]               # the tests -> results.json
python single_point_openmm.py                      # OpenMM from IFF's own files -> results.json
```

- `build_library.py` needs envff. `--zip=PATH` uses a copy of the zip you already have. `--install` copies the library into `~/.envff/libraries`, where `envff.build("interface_charmm", ...)` finds it by name. Without it, give the path `library/interface_charmm.txt`.
- `run.py` needs envff, packmol, and the LAMMPS Python module or `LMP=/path/to/lmp`.
- `single_point_openmm.py` needs ParmEd, OpenMM and ase. Run it after `run.py lammps`.

## The library

| Type | Atom |
|---|---|
| SC4 | Si |
| OC23 | O of Si–O–Si |
| OC24 | O of SiOH or of SiO⁻ |
| HOY | H of SiOH |
| NA+ | Na⁺ of IFF |
| OT, HT | O and H of the TIP3P water of CHARMM |
| CLA | Cl⁻ of CHARMM 27 |

The types of IFF silica are chemical: they follow the bonds, not the crystal site. The charges come from the IFF models. Two types have two charges each. SC4 has a lower charge when it is bonded to an SiO⁻. OC24 has one charge in SiOH and another in SiO⁻. So the charge of a Si depends on the bonds of its neighbours. The water and the ions have the charges of the CHARMM 27 topology.

Every parameter is read from `charmm27_interface_v1_5.prm` of the zip:

- LJ: ε = |eps| and σ = 2 Rmin/2 / 2^(1/6).
- Bonds and angles: the CHARMM K is used as it is, since CHARMM writes E = K (x − x0)².
- The dihedrals of silica have K = 0 and its impropers are zero, so no such term is written.
- The .prm has no masses. Si, O, H and Na take the masses of IFF's .psf files. The water and Cl take those of CHARMM 27.

LAMMPS settings: `lj/cut/coul/long` at 12 Å, arithmetic mixing, PPPM, and `special_bonds lj/coul 0 0 1`. So the 1-4 pairs are counted in full, as CHARMM does with `e14fac 1.0`. The water is rigid, with SHAKE, and the time step is 1 fs. The IFF documentation gives no cutoff. The .prm header switches the LJ off between 10 and 12 Å, as CHARMM programs do. envff cuts it at 12 Å without switching.

### References

| Model | Surface | OH per nm² | Ionized | Atoms |
|---|---|---|---|---|
| a_quartz_001_rectangular_cell | bulk α-quartz, repeated to 10.5 Å | – | – | 216 |
| silica_Q4_0_0OH | Q4 | 0 | – | 2,016 |
| silica_Q2_9_4OH_18pct_ion | Q2 | 9.4 | 18% | 1,848 |
| silica_Q2_Q3_6_9OH_18pct_ion | Q2/Q3 | 6.9 | 18% | 2,256 |
| silica_Q3_4_7OH_18pct_ion | Q3 | 4.7 | 18% | 2,184 |
| silica_Q3_4_7OH_50pct_ion | Q3 | 4.7 | 50% | 2,184 |
| silica_Q3_Q4_2_4OH_15pct_ion | Q3/Q4 | 2.4 | 15% | 2,100 |
| silica_Q3_amorph_4_7OH_18pct_ion | amorphous Q3 | 4.7 | 18% | 2,928 |
| tip3p_NaCl (envff's tip3p library) | water with NaCl | – | – | 766 |

Each kind of surface has an ionized model among the references, at 15 or 18%, so that the references hold Si next to an SiO⁻. Q3 also has its model at 50%. The first five references were quartz, Q4, Q2, Q3 at 18% and Q3/Q4. The Q2/Q3 model, the Q3 model at 50% and the amorphous model were added because the build stopped with the first five (see below). The other 16 IFF silica models are the tests.

### SOAP settings

The other libraries take the SOAP of the atoms within 4 bonds (r_cut 5 Å, n_max 4, l_max 3, sigma 0.4). With these settings and the first five references, some Si next to an SiO⁻ were nearest to a Si with no SiO⁻, at a similarity of 0.994 to 0.999. They took the wrong charge. Then the charge of the model was not a whole number, and the build stopped: for example −27.75 for the Q2/Q3 model at 18%. In the amorphous model, the O of an SiO⁻ was taken for a bridging O, and the build stopped on its coordination: `O2328: bonded to Si1, but its type OC23 has Si2`. The H of a silanol, or a Si beyond a bridging O, changes the SOAP less than the shape of the rest of the surface does.

So this library takes the atoms within 2 bonds, with a finer basis: n_max 6, l_max 4, sigma 0.3. The threshold stays at 0.9. The scan below counts the Si whose nearest reference row has the other Si charge. It runs over the silica models that are not references: 19 with the first 5 references, 16 with all 8.

| References | SOAP | Wrong Si | Smallest margin |
|---|---|---|---|
| 5 | default | 40 | −0.024 |
| 5 | n_max 6, l_max 4, sigma 0.3, depth 2 | 6 | – |
| 8 | default | 1 | – |
| 8 | n_max 6, l_max 4, sigma 0.3, depth 2 | 0 | 0.0023 |
| 8 | n_max 8, l_max 6, sigma 0.3, depth 4 | 5 | – |

The margin is the similarity of the nearest row with the right charge minus that of the nearest row with the other charge. The three added references alone left 1 wrong Si, and the finer SOAP alone left 6. Both together left none. No threshold was changed to make the tests pass.

### Bond lengths

Si–O is 2.29 Å, halfway between the longest Si–O bond of the references, 1.98 Å, and the shortest Si…O distance that is not a bond, 2.60 Å. H–O is 1.25 Å as in the other libraries. Its bonds reach 1.00 Å, and the nearest H…O that is not a bond is 1.40 Å.

## Results (`results.json`)

### The IFF models that are not references (`run.py models`)

Each model is typed from its elements, positions and cell alone. The right answer is IFF's own types and charges in the model files. The bulk cells are repeated to 10.5 Å. The margin comes from envff's report: over all atoms, the similarity of the nearest reference row minus that of the nearest row with another type or charge.

| Model | Atoms | Wrong type or charge | Smallest similarity | Smallest margin |
|---|---|---|---|---|
| a_cristobalite_20m2_cell | 216 | 0 | 0.9995 | 0.0049 |
| a_cristobalite_unit_cell | 216 | 0 | 0.9996 | 0.0052 |
| a_quartz_unit_cell | 162 | 0 | 1.0000 | 0.0048 |
| silica_Q2_9_4OH_0pct_ion | 1,848 | 0 | 0.9982 | 0.0025 |
| silica_Q2_9_4OH_9pct_ion | 1,848 | 0 | 0.9984 | 0.0025 |
| silica_Q2_Q3_6_9OH_0pct_ion | 2,256 | 0 | 0.9974 | 0.0033 |
| silica_Q2_Q3_6_9OH_9pct_ion | 2,256 | 0 | 0.9980 | 0.0028 |
| silica_Q3_4_7OH_0pct_ion | 2,184 | 0 | 0.9990 | 0.0038 |
| silica_Q3_4_7OH_5pct_ion | 2,184 | 0 | 0.9986 | 0.0024 |
| silica_Q3_4_7OH_9pct_ion | 2,184 | 0 | 0.9973 | 0.0026 |
| silica_Q3_4_7OH_14pct_ion | 2,184 | 0 | 0.9986 | 0.0024 |
| silica_Q3_4_7OH_27pct_ion | 2,184 | 0 | 0.9948 | 0.0026 |
| silica_Q3_Q4_2_4OH_0pct_ion | 2,100 | 0 | 0.9961 | 0.0023 |
| silica_Q3_Q4_2_4OH_30pct_ion | 2,100 | 0 | 0.9987 | 0.0025 |
| silica_Q3_amorph_4_7OH_0pct_ion | 2,928 | 0 | 0.9970 | 0.0023 |
| silica_Q3_amorph_4_7OH_9pct_ion | 2,928 | 0 | 0.9988 | 0.0028 |

29,778 atoms, 0 wrong, and no build stopped. Every model is neutral. The 8 references, typed the same way, also give 0 wrong.

### MD frames (`run.py md`)

Two test models get water and salt. These are the Q3 surface and the amorphous Q3 surface, both 9% ionized. packmol fills the empty space above the surface with water at 1 g/cm³ and 4 Na⁺ Cl⁻ pairs, through `envff_cui.water`. The start is typed and compared with IFF's types for the silica and with TIP3P, Na⁺ and Cl⁻ for the rest. The Na⁺ of the model and the Na⁺ of the salt get the same type, NA+.

LAMMPS then minimises the start in the two stages of `../clay_md.py`. It runs 2 ps of NVT at 300 K, then 10 ps more. The water is rigid, the time step is 1 fs, and the Ewald sums are set to 1e-4. A frame every 2 ps of the 10 ps is typed again from its elements, positions and cell, and compared with the start.

| Model | Silica atoms | Water | Na⁺ Cl⁻ | Atoms | Start: wrong | Frames typed (of 5) | Wrong | Smallest similarity | Smallest margin | Mean T (K) |
|---|---|---|---|---|---|---|---|---|---|---|
| silica_Q3_4_7OH_9pct_ion | 2,184 | 1,528 | 4 | 6,776 | 0 | 5 | 0 | 0.9987 | 0.0023 | 301.5 |
| silica_Q3_amorph_4_7OH_9pct_ion | 2,928 | 1,568 | 4 | 7,640 | 0 | 5 | 0 | 0.9925 | 0.0017 | 299.7 |

72,080 atoms were typed in the frames, with 0 wrong, and no frame stopped. The smallest similarity of the two starts is 0.9961. Both stages of each minimisation stopped by the energy tolerance.

### Energies and forces against OpenMM (`run.py lammps`, `single_point_openmm.py`)

This checks the force field that envff writes, not the typing. LAMMPS computes one step from envff's files. OpenMM computes it from IFF's own files: ParmEd reads the .psf of the IFF model and `charmm27_interface_v1_5.prm`. For the model with water, the water and ions are added to the .psf as CHARMM TIP3P. Both use the LJ cut at 12 Å with no switching and no tail correction, Ewald sums to 1e-6, and flexible water.

| Term (kcal/mol) | Silica model: LAMMPS | LAMMPS − OpenMM | Model with water: LAMMPS | LAMMPS − OpenMM |
|---|---|---|---|---|
| Bonds | 4,995.493 | 0.000 | 6,680.105 | 0.000 |
| Angles | 2,801.019 | 0.000 | 1,944.026 | 0.000 |
| Dihedrals, impropers | 0 | 0 | 0 | 0 |
| LJ | −1,298.003 | −0.001 | 18,710.427 | −0.010 |
| Coulomb | −182,135.829 | −0.169 | −180,888.731 | −0.229 |
| Total | −175,637.319 | −0.170 | −153,554.174 | −0.239 |
| Force, RMS (kcal/mol/Å) | 38.57 | 0.0004 | 90.98 | 0.0007 |
| Largest force difference | | 0.004 | | 0.007 |

The silica model is silica_Q2_Q3_6_9OH_9pct_ion, 2,256 atoms. The model with water is the start of the first MD system, 6,776 atoms. That start comes straight from packmol before minimisation, so its LJ energy is positive. The Coulomb energies agree to about 1e-6 of their size, which is the accuracy of the Ewald sums.

Two settings were needed on the OpenMM side, as the silica network is bonded across the cell. The bonded forces and the excluded pairs must use periodic boundaries. ParmEd also needs a MASS line for every type of the .prm before it reads the LJ. `single_point_openmm.py` writes them into `out/single_point/types.rtf`.

## What is left out

**Clays.** IFF types the atoms of a clay by crystal site: sy1 and sy2 for Si, ay1 and ay2 for Al, oy1 to oy9 for O. Each pair of Al and O sites has its own bond length, and each O–Al–O angle is cis or trans by site. In `pyrophyllite_unit_cell`, an inversion of the structure maps ay1 onto ay2 within 0.2 Å. It also maps oy4 onto oy7, oy5 onto oy8 and oy6 onto oy9 (spglib). The .prm follows this: the ay1–oy4 bond has the length of ay2–oy7. A descriptor that does not change under rotation and reflection, like SOAP, sees ay1 and ay2 as the same atom. So envff cannot give these site types, and a library of them would give some Al and O the wrong site and the wrong bond length. Use `clayff` for clays.

**Other IFF minerals.** The IFF documentation lists models of hydroxyapatite, cement minerals and calcium sulfates. The v1.5 zip holds only the clay and silica models, so there are no IFF files here to make references or tests from. In CHARMM, the documentation also says, the calcium sulfates are not supported yet. Of the cement minerals only tricalcium silicate and tricalcium aluminate are.

## Notes

- LAMMPS warns about inconsistent image flags. This is expected for a silica network bonded across the cell.
- The scripts were run with LAMMPS 22 Jul 2025 (Update 5), ParmEd 4.3.1 and OpenMM 8.6.1. The MD uses Ewald instead of PPPM, because the Homebrew LAMMPS stops when PPPM is set up twice.
