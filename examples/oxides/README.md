# Oxides and silicates: BKS, Pedone and Matsui–Akaogi (`bks`, `pedone`, `matsui_akaogi`)

Three libraries of ionic force fields, added in envff 1.2:

| Library | Force field | Elements | `pair_style` (units real) |
|---|---|---|---|
| `bks` | BKS for SiO₂ (van Beest, Kramer & van Santen 1990), with the 30–6 wall of Saika-Voivod et al. (2004) and the short-range terms cut and shifted at 10 Å | Si, O | `hybrid/overlay coul/long 10.0 buck 10.0 mie/cut 10.0`, `pair_modify shift yes` |
| `pedone` | Pedone et al. (2006), oxides, silicates and silicate glasses, the short-range terms cut at 10 Å | Li, Na, K, Mg, Ca, Al, Si, O | `hybrid/overlay coul/long 10.0 pedone 10.0` |
| `matsui_akaogi` | Matsui & Akaogi (1991), TiO₂ | Ti, O | `buck/coul/long 12.0` |

All three use PPPM (1e−5) for the long-range Coulomb.

In these force fields every atom of an element has the same type and charge, so envff has no type to choose. The references have no bonds and `[bond_lengths]` is empty, so each atom is typed by its element, as an ion. envff does not use SOAP here. What envff adds:
- it writes the LAMMPS files of any structure with one command (`envff build bks quartz.cif`);
- it stops the build when the structure has an element that the library does not have;
- it writes the pair terms from the new `[pairs]` section.

The pairs of these force fields are not mixed from per-type ε and σ. Each pair of elements has its own Buckingham or Morse term, or none. Before 1.2, a library could only give LJ per type, so these force fields could not be written.

## `[pairs]`

A library may have a `[pairs]` section. Each row is `t1 t2 [substyle] coefficients...` and is written as `pair_coeff i j [substyle] coefficients` (kcal/mol and Å, units real). The substyle is needed when the `pair_style` is `hybrid` or `hybrid/overlay`. `*` stands for every type. The rows with `*` are written first, e.g. `* * coul/long`. With `[pairs]`, the ε and σ of `[types]` are not written and nothing is mixed: a pair with no row has no short-range term, only what a `*` row gives it (here Coulomb). The section of `bks`:

```
[pairs]
*  *   coul/long
Si O   buck     415176.5071 0.2052048149 3079.461765
O  O   buck     32025.86643 0.3623188406 4035.5959
Si O   mie/cut  0.1528801968 1.313635 30 6
O  O   mie/cut  0.05186813952 1.779239 30 6
```

A library without `[pairs]` writes the same files as before; the bundled libraries of 1.1 write the same `system.data` and `system.settings` byte for byte. With a hybrid `pair_style`, `cutoff=` (`--cutoff`) changes only the cutoff of `coul/long`; the other substyles keep those of the model.

## Parameters and their sources

`make_libraries.py` holds the parameters as the papers give them (eV and Å) and converts them to kcal/mol with 1 eV = 23.060548 kcal/mol. Each set is checked against a second source where one was found:

- **BKS:** A, b and C of Si–O and O–O and the charges (Si +2.4, O −1.2) from van Beest et al., PRL 64, 1955 (1990). The same numbers in J and nm are in Table I of Saika-Voivod et al., PRE 70, 061507 (2004) (arXiv cond-mat/0309481), and so is the wall 4ε[(σ/r)³⁰ − (σ/r)⁶] for Si–O and O–O. The wall is written as `mie/cut 30 6`, whose ε is 4ε/1.869186. There is no Si–Si term. The short-range terms are cut and shifted at 10 Å; Saika-Voivod et al. take them to zero between 7.75 and 10 Å with a polynomial. The cut at 5.5 Å of Vollmayr, Kob & Binder (1996), also common, leaves out the r⁻⁶ tail: with it, α-quartz at 300 K and 1 atm has 2.40 g/cm³, against 2.57 with 10 Å and 2.65 measured. To use 5.5 Å, change the `pair_style` of a copy of the library.
- **Pedone:** D, a, r₀ and C of each cation with O and of O–O, and the charges (Li, Na, K +0.6; Mg, Ca +1.2; Al +1.8; Si +2.4; O −1.2), as in amorphouspy (`pmmcs_potential.py`, Apache-2.0). Second sources:
  - Ca–O and O–O: the same numbers on the LAMMPS `pair_style pedone` page;
  - Na–O, Al–O, Si–O and O–O: the same numbers in Table S1 of arXiv 2605.11604;
  - Li–O, K–O and Mg–O: no second open source was found. The crystals Li₂O, K₂O and periclase check them below.

  There is no cation–cation term. The short-range terms are cut at 10 Å (the LAMMPS example of `pair_style pedone` uses 15 Å). amorphouspy cuts them at 5.5 Å by default, but the O–O Morse term is long: in α-quartz, the part beyond 5.5 Å is −0.06 eV per O and −1.5 GPa, and with 5.5 Å α-quartz at 300 K and 1 atm has 2.42 g/cm³. Beyond 10 Å it is −0.0004 eV and −0.015 GPa.
- **Matsui–Akaogi:** A, ρ and C of Ti–Ti, Ti–O and O–O and the charges (Ti +2.196, O −1.098), from Table I of A. Reinhardt, arXiv 1908.03497 (2019). The same in kcal/mol are in the OpenKIM model SM_690504433912_000. Buckingham and the real-space Coulomb are cut at 12 Å, as in Reinhardt's paper.

## The references

The crystals are from the Materials Project (`fetch.py`, through OPTIMADE). Each reference has every atom with its element as its type and the charge of its element.
- `bks`: α-quartz, α-cristobalite, and a BKS glass of 900 atoms.
- `pedone`: α-quartz, corundum, periclase, lime, Na₂O, Li₂O, K₂O, and a Na₂O·2SiO₂ glass of 1,008 atoms.
- `matsui_akaogi`: rutile and anatase.

The glasses are made by `run.py glass` with envff's own files. Each is melted (BKS 6000 K, Pedone 4000 K), quenched at 100 K/ps at 1 atm, then run for 20 ps at 300 K. `make_libraries.py` adds them to the references when it is run again.

## Files

| File | What it does |
|---|---|
| `fetch.py` | Downloads the 24 crystals of `structures/` from the Materials Project (OPTIMADE). |
| `make_libraries.py` | Writes `src/envff/libraries/{bks,pedone,matsui_akaogi}.txt` and their reference folders from the parameters of the papers. |
| `run.py` | The tests. Its parts are `glass`, `crystals`, `tio2`, `cao`, `forces` and `typing`. Writes `results.json`, `glass/`, and `out/` (the files envff writes, not kept). |
| `structures/` | The crystals (extxyz, with the Materials Project id). |
| `glass/` | The glasses (`<library>.extxyz`, the last frame of the 300 K run) and the 4 frames before it, 2 ps apart (`<library>_frames.extxyz`). |
| `results.json` | The results below. |

## Commands

LAMMPS needs:
- the KSPACE package;
- the EXTRA-PAIR package, for `pedone` (LAMMPS 17Apr2024 or later) and `mie/cut`;
- LEPTON, only for `run.py forces`.

```bash
cd examples/oxides
python fetch.py                          # structures/
python make_libraries.py                 # the libraries (crystal references only)
python run.py glass                      # glass/
python make_libraries.py                 # again: the glasses become references
python run.py crystals tio2 cao forces typing     # results.json
```

## Results

### Forces

`run.py forces` compares the forces of envff's files with those of an input written by hand from the papers. The hand input uses units metal (eV), the short-range terms written as LAMMPS `lepton` expressions, and the charges set by element. Both use the same positions and box, and Ewald 1e−10 with the same splitting. The crystals are displaced at random (0.1 Å) so that no force is zero.

| Library | Structure | Atoms | RMS force (eV/Å) | Largest force difference (eV/Å) | Energy (eV) | Energy difference (eV) |
|---|---|---|---|---|---|---|
| `bks` | α-quartz | 243 | 8.42 | 2.7e-07 | -4,599.44 | -7.6e-05 |
| `bks` | stishovite | 270 | 7.44 | 2.3e-07 | -5,114.53 | -8.1e-05 |
| `bks` | glass | 900 | 1.65 | 2.0e-07 | -17,334.36 | -2.8e-04 |
| `pedone` | forsterite | 504 | 4.55 | 2.6e-07 | -6,075.70 | -1.0e-04 |
| `pedone` | albite | 208 | 6.71 | 2.5e-07 | -3,139.16 | -5.4e-05 |
| `pedone` | glass | 1,008 | 1.21 | 1.9e-07 | -13,197.85 | -2.2e-04 |
| `matsui_akaogi` | rutile | 324 | 6.31 | 1.0e-07 | -4,183.39 | -7.3e-05 |
| `matsui_akaogi` | brookite | 432 | 6.70 | 1.1e-07 | -5,541.07 | -9.8e-05 |

The largest difference is 2.7e−7 eV/Å, against RMS forces of 1.2–8.4 eV/Å. The energies agree to 1.8e−8 of their size; this is the precision of the Coulomb constants of units real and metal.

### Typing

Every atom of the 15 crystals that are not references (repeated to 16 Å; 10,322 atoms) and of the 8 test frames of the glasses (7,632 atoms) gets the type and charge of its element: 0 wrong. A structure with an element that the library does not have stops the build with a `TypingError`: rutile with `bks` and with `pedone`, and quartz with `matsui_akaogi`.

### Against the papers

**Matsui–Akaogi against Reinhardt (2019), Table II.** TiO₂ at 700 K and 0.75 GPa, NPT for 10 ps, the last 5 ps averaged. Reinhardt's error bars are 0.003–0.013 Å and 0.004–0.006 g/cm³.

| Crystal | ρ envff (g/cm³) | ρ Reinhardt | a, b, c envff (Å) | a, b, c Reinhardt (Å) |
|---|---|---|---|---|
| rutile | 4.311 | 4.312 | 4.507, 4.507, 3.029 | 4.507, 4.507, 3.028 |
| anatase | 3.852 | 3.851 | 3.777, 3.777, 9.656 | 3.777, 3.777, 9.653 |
| brookite (test) | 4.130 | 4.131 | 9.190, 5.406, 5.171 | 9.188, 5.406, 5.171 |

**Pedone against the LAMMPS example.** `in.pedone.relax` of LAMMPS relaxes CaO and expects a = 4.7748 Å with both cutoffs at 15 Å. With envff's files and that `pair_style`, `run.py cao` gets a = 4.7748 Å; with the library's 10 Å, 4.7750 Å.

**Crystals.** Each crystal is repeated to widths of at least 16 Å. It is relaxed at 0 K with its cell (`fix box/relax tri`), then run NPT for 10 ps: `bks` and `pedone` at 300 K and 1 atm, `matsui_akaogi` at 700 K and 0.75 GPa. The density at T is the mean of the last 5 ps. "MP" is the density of the Materials Project structure, a DFT value, not a measurement.

| Library | Crystal | | Atoms | ρ Materials Project | ρ 0 K | ρ at T | at T vs MP |
|---|---|---|---|---|---|---|---|
| `bks` | α-quartz (mp-7000) | reference | 432 | 2.634 | 2.644 | 2.570 | -2.5% |
| `bks` | α-cristobalite (mp-6945) | reference | 576 | 2.309 | 2.342 | 2.463 | +6.7% |
| `bks` | tridymite (mp-559091) | test | 384 | 2.095 | 2.050 | 2.462 | +17.5% |
| `bks` | coesite (mp-11684) | test | 648 | 2.906 | 2.888 | 2.861 | -1.5% |
| `bks` | stishovite (mp-6947) | test | 576 | 4.134 | 4.352 | 4.335 | +4.9% |
| `pedone` | α-quartz (mp-7000) | reference | 432 | 2.634 | 2.636 | 2.585 | -1.9% |
| `pedone` | corundum (mp-1143) | reference | 1250 | 3.873 | 4.062 | 4.029 | +4.0% |
| `pedone` | periclase (mp-1265) | reference | 686 | 3.629 | 3.511 | 3.466 | -4.5% |
| `pedone` | lime (mp-2605) | reference | 432 | 3.353 | 3.422 | 3.373 | +0.6% |
| `pedone` | Na₂O (mp-2352) | reference | 648 | 2.495 | 2.732 | 2.656 | +6.5% |
| `pedone` | Li₂O (mp-1960) | reference | 648 | 1.969 | 2.008 | 1.956 | -0.7% |
| `pedone` | K₂O (mp-971) | reference | 288 | 2.414 | 2.703 | 2.619 | +8.5% |
| `pedone` | α-cristobalite (mp-6945) | test | 576 | 2.309 | 2.331 | 2.446 | +5.9% |
| `pedone` | forsterite (mp-2895) | test | 672 | 3.236 | 3.156 | 3.110 | -3.9% |
| `pedone` | spinel (mp-3536) | test | 896 | 3.582 | 3.594 | 3.562 | -0.6% |
| `pedone` | wollastonite (mp-4428) | test | 540 | 2.966 | 3.018 | 3.010 | +1.5% |
| `pedone` | diopside (mp-6766) | test | 720 | 3.149 | 3.199 | 3.158 | +0.3% |
| `pedone` | Na₂SiO₃ (mp-4533) | test | 768 | 2.667 | 2.665 | 2.695 | +1.0% |
| `pedone` | albite (mp-721988) | test | 702 | 2.640 | 2.727 | 2.816 | +6.7% |
| `pedone` | kyanite (mp-5065) | test | 864 | 3.677 | 3.701 | 3.670 | -0.2% |
| `pedone` | sillimanite (mp-4934) | test | 864 | 3.251 | 3.344 | 3.333 | +2.5% |
| `pedone` | andalusite (mp-4753) | test | 864 | 3.157 | 3.189 | 3.169 | +0.4% |
| `pedone` | larnite (mp-4180) | test | 672 | 3.220 | 3.269 | 3.220 | +0.0% |
| `matsui_akaogi` | rutile (mp-2657) | reference | 768 | 4.236 | 4.364 | 4.311 | +1.8% |
| `matsui_akaogi` | anatase (mp-390) | reference | 600 | 3.856 | 3.891 | 3.852 | -0.1% |
| `matsui_akaogi` | brookite (mp-1840) | test | 576 | 4.105 | 4.182 | 4.130 | +0.6% |

- `bks`: α-quartz is 2.57 g/cm³ at 300 K (measured 2.65), and coesite and stishovite are within 5% of MP. Cristobalite and tridymite become denser during the NPT run at 300 K (by 7% and 18%).
- `pedone`: 11 of the 18 crystals are within 2.5% of MP. Corundum is 4% denser than MP, Na₂O and K₂O 6–9% denser, and periclase and forsterite 4% lighter. Albite and cristobalite become 6–7% denser at 300 K.

**Glasses.** The glasses were quenched at 100 K/ps, much faster than in experiment. At 300 K and 1 atm, the BKS SiO₂ glass (900 atoms) has 2.60 g/cm³, and the Pedone Na₂O·2SiO₂ glass (1,008 atoms) has 2.57 g/cm³. The measured densities are 2.20 g/cm³ for silica glass and about 2.49 g/cm³ for sodium disilicate glass, so the BKS glass is 18% too dense and the Pedone glass about 3%. With BKS, the short-range cutoff trades the two off: 10 Å gives α-quartz within 3% of its measured density, while 5.5 Å, which leaves out the r⁻⁶ attraction beyond it, makes α-quartz 7% lighter. 5.5 Å was not tried on the glass.

## Raiteri (calcite) is not here

The calcite force field of Raiteri et al. (J. Phys. Chem. C 2010, 2015) has bonded terms inside the carbonate ion. The open paper of Armstrong, Silvestri, Demichelis, Raiteri and Gale (Phil. Trans. R. Soc. A 381, 20220250, 2023) does not list them, and the papers of 2010 and 2015 and their SI could not be downloaded here (the publisher's and the university repository's pages need a browser). No number was taken from memory, so the library was left out.

## Limits

- One type and one charge per element: no surface, defect or edge types.
- The pairs with no row have Coulomb only. This is how the papers have it: BKS has no Si–Si term, and Pedone has no cation–cation term. It also means that a library with `[pairs]` cannot be extended with another force field (e.g. `clayff`) without rows for the cross pairs.
- `pedone` has Li, Na, K, Mg, Ca, Al and Si. amorphouspy has more cations (e.g. Be, Zn, Ge, Sn, Gd); they were left out because no second source was checked for them.
