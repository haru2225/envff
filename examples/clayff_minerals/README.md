# Example: more ClayFF minerals (`clayff`)

The `clayff` library was built on 11 layered minerals. This example types other minerals of ClayFF with it. Some of them it types as it is. The others stop the build, and adding a reference makes them typed. The 7 references added here are now part of the bundled `clayff` and `clayff_oplsaa` libraries.

The right answer is the one of the other clay examples: the ClayFF types of the bond-graph rule and the charges of Table 1 of Cygan et al. (2004) (`envff_cui.core.clayff_answer`). The rule now also gives octahedral Fe its type `feo`.

```
python fetch.py         # the structures (already in structures/)
python make_refs.py     # the 7 references (already in src/envff/libraries/clayff/bulk/)
python run.py           # the tests: crystals, stops, md, interface -> results.json
```

`run.py` needs envff, packmol and pymatgen (the slab of gibbsite), and the LAMMPS Python module or `LMP=/path/to/lmp` (the MD and the minimisation).

## Structures

`fetch.py` downloads them into `structures/`:

- **Materials Project** (OPTIMADE API, no key; DFT-relaxed structures, CC BY 4.0). The database gives no mineral names, so each one was named from its space group and cell.
- **ClayCode** (Pollak et al., MIT license, GitHub `Erastova-group/ClayCode`). These are smectite unit cells with Fe in the octahedral sheet. Only their elements, positions and cell are used, not ClayCode's types or charges.

Each test structure is repeated until the cell is at least 10.5 Å wide in every direction.

## References added to `clayff` (`make_refs.py`)

| Mineral | Formula | Source | Why it was added |
|---|---|---|---|
| boehmite | AlOOH | mp-625054 | its O bonded to 4 Al is in no reference: the build stopped |
| diaspore | AlOOH | mp-625152 | its O bonded to 3 Al, and its OH bonded to 3 Al: the build stopped |
| corundum | Al₂O₃ | mp-1143 | O bonded to 4 Al: the build stopped |
| goethite | FeOOH | mp-605437 | Fe was in no reference |
| hematite | Fe₂O₃ | mp-19770 | its Fe was below the threshold (0.896) with goethite alone |
| nontronite | Si₈Fe₄O₂₀(OH)₄ | ClayCode D201 | Fe in the octahedral sheet of a clay |
| Al–Fe smectite | Si₈Al₂Fe₂O₂₀(OH)₄ | ClayCode D221 | O bonded to one Al and one Fe: the build stopped |

Each reference is a supercell with the types of the bond-graph rule and the charges of Table 1, written as a LAMMPS data file like the other bulk references. Every one is neutral.

The library also needed the Fe–O bond length: 2.66 Å, halfway between the longest Fe–O bond (2.12 Å) and the shortest Fe–O distance that is not a bond (3.20 Å). The other bond lengths stay as they were. They still lie between the two distances of their pair: the nearest H…O that is not a bond is now 1.63 Å, the hydrogen bond of boehmite, and H–O stays at 1.25 Å.

When a build stops, it names the atom and why. For example, for corundum before its reference was added: `O5: bonded to Al4, but its type obts has Al1 Mg3 or Al1 Si1 or Al3`. No build typed one of these minerals wrong without stopping.

Portlandite, Ca(OH)₂, was not added. Ca is an ion in `clayff`: it has no bonds, in water or between the layers of a clay. A Ca–O bond of 2.37 Å in portlandite would also bond the Ca²⁺ in water (Ca–O 2.4 Å). A mineral with bonded Ca needs its own library without Ca²⁺ ions. Lepidocrocite was not used either, because its Materials Project structure puts each H halfway between two O (1.22 Å from both).

## Results (`results.json`)

### Crystals that are not references (`crystals/`)

| Structure | Source | Atoms | Wrong type or charge | Smallest similarity |
|---|---|---|---|---|
| gibbsite, Al(OH)₃ | mp-27540 | 672 | 0 | 0.931 |
| Al(OH)₃, another polymorph | mp-626470 | 672 | 0 | 0.906 |
| Al(OH)₃, another polymorph | mp-37836 | 378 | 0 | 0.947 |
| quartz | mp-7000 | 162 | 0 | 0.979 |
| cristobalite | mp-7029 | 216 | 0 | 0.980 |
| dickite | mp-721216 | 306 | 0 | 0.999 |
| Al₂Si₂O₅(OH)₄, another kaolin stacking | mp-698132 | 306 | 0 | 0.999 |
| paragonite | mp-1220920 | 378 | 0 | 0.968 |
| paragonite, another stacking | mp-1198448 | 504 | 0 | 0.992 |
| muscovite | mp-1223717 | 378 | 0 | 0.969 |
| muscovite, another stacking | mp-1200795 | 504 | 0 | 0.993 |
| margarite (Ca mica) | mp-24469 | 378 | 0 | 0.969 |
| phlogopite | mp-1223564 | 396 | 0 | 0.969 |
| talc | mp-696497 | 378 | 0 | 0.997 |
| brucite | mp-30247 | 240 | 0 | 0.999 |
| lizardite 1T | mp-23764 | 324 | 0 | 0.997 |
| lizardite 2H | mp-24097 | 324 | 0 | 0.997 |
| smectite, Si₈Al₃FeO₂₀(OH)₄ | ClayCode D228 | 480 | 0 | 0.994 |

The first 17 are typed by the 11 layered minerals alone: none of the references added here is needed for them. Gibbsite, quartz and cristobalite are not layered silicates, but every one of their atoms has an environment within 4 bonds that the references have. The micas of the Materials Project are not the files of the references (the smallest similarity is below 1). The net charge of a mica is that of Table 1: −0.0002 e per tetrahedral Al.

### A build that stops (`stops`)

A nontronite with Mg in its Fe sheet (ClayCode D209) stops: `O6: bonded to Fe1 H1 Mg1, but its type oh has Al1 Fe1 H1 or Al2 H1 or ...`. No reference has an O bonded to Fe and Mg. To type it, add such a reference, as the Al–Fe smectite was added for the O bonded to Al and Fe.

### MD frames (`md/`)

Each mineral was run in LAMMPS with envff's force field:

1. The cell and the atoms relaxed together (`fix box/relax`). The structures are DFT or ClayCode cells, not ClayFF's.
2. 2 ps of NVT, then 10 ps of NPT at 300 K and 1 atm (the full cell; 0.5 fs; Ewald 1e-4).

A frame every 2 ps of the NPT was typed again from its elements, positions and cell. Each frame is compared with the types and charges of the start, because an atom stays what it is during MD. `md/<name>/` holds the files envff wrote for the start, the input `in.md`, the log `log.md` and the last frame `final.data`.

| Mineral | Atoms | Frames typed (of 5) | Wrong type or charge | Smallest similarity | Density, start → NPT (g/cm³) |
|---|---|---|---|---|---|
| boehmite | 384 | 5 | 0 | 0.980 | 3.146 → 2.908 |
| diaspore | 384 | 5 | 0 | 0.985 | 3.410 → 3.071 |
| corundum | 270 | 5 | 0 | 0.997 | 3.873 → 3.673 |
| goethite | 384 | 5 | 0 | 0.955 | 4.244 → 3.301 |
| hematite | 270 | 5 | 0 | 0.964 | 5.143 → 3.961 |
| nontronite | 480 | 3 | 0 | 0.901 | 2.998 → 2.945 |
| Al–Fe smectite | 480 | 5 | 0 | 0.932 | 2.989 → 2.858 |
| gibbsite (not a reference) | 672 | 3 | 0 | 0.925 | 2.391 → 2.335 |
| quartz (not a reference) | 162 | 5 | 0 | 0.972 | 2.634 → 2.533 |

No frame was typed wrong. 4 of the 45 frames stopped, and the error named the atoms:

- **Gibbsite, 2 frames.** One Al–OH distance stretched beyond the Al–O bond length (2.66 Å), so that Al had 5 bonds instead of 6 (`Al506: bonded to O5, but its type ao has O6`). ClayFF has no Al–O bond, and in its MD at 300 K the longest of the 6 Al–O distances is 2.18 Å on average.
- **Nontronite, 2 frames.** The H of one or two OH groups was just below the threshold (similarity 0.890 to 0.899).

Such a frame can be minimised and typed again. Or it can be written with `strict=False`, which gives each such atom its nearest type with a warning.

The densities show ClayFF, not envff. In NPT, ClayFF gives every one of these minerals a lower density than the start: 2 to 10% lower for the Al minerals, quartz and the smectites, and 22 to 23% lower for goethite and hematite. Table 1 of ClayFF was fitted to clays and gives octahedral Fe(III) one type, `feo`. The types written here are those of ClayFF, but ClayFF itself has not been checked here for iron oxides.

### Gibbsite with water (`interface/gibbsite_water/`)

The (0 0 1) slab of the gibbsite supercell has 672 atoms. This face cuts no Al–O bond; the slab was cut with pymatgen through `envff_cui.surfaces`. packmol filled the space above it with 355 water molecules at 1 g/cm³ (tolerance 2 Å, seed 1), for 1,737 atoms in all.

- Wrong type or charge: 0. Smallest similarity: 0.931. Net charge: 0.
- The minimisation (Ewald 1e-4, the two stages of `../clay_md.py`) stopped by the energy tolerance.

All the files here were written by `run.py` with the `lmp` executable of LAMMPS 22 Jul 2025 (Update 5).
