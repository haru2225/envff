"""Download the crystal structures of this example into structures/<name>.extxyz:
- from the Materials Project (OPTIMADE API, no key needed): DFT-relaxed structures (CC BY 4.0, https://materialsproject.org),
  each named by its mineral, identified from its space group and cell;
- from ClayCode (Pollak et al., https://github.com/Erastova-group/ClayCode, MIT license): unit cells of smectites with Fe
  in the octahedral sheet (GROMACS .gro; only the elements, positions and cell are used, not ClayCode's types).

    python fetch.py            # every structure of MINERALS that is not in structures/ yet"""
import json
import os
import time
import urllib.parse
import urllib.request

import ase.io
from ase import Atoms

HERE = os.path.dirname(os.path.abspath(__file__))
# name: (Materials Project id, formula, space group of the conventional cell as found by spglib)
MINERALS = {
    "gibbsite": ("mp-27540", "Al(OH)3", "P2_1/c"),
    "AlOH3_mp-626470": ("mp-626470", "Al(OH)3", "P2_1/c"),        # another Al(OH)3 polymorph of the database
    "AlOH3_mp-37836": ("mp-37836", "Al(OH)3", "P-1"),             # another Al(OH)3 polymorph of the database
    "boehmite": ("mp-625054", "AlOOH", "Cmc2_1"),
    "diaspore": ("mp-625152", "AlOOH", "Pnma"),
    "corundum": ("mp-1143", "Al2O3", "R-3c"),
    "quartz": ("mp-7000", "SiO2", "P3_121"),
    "cristobalite": ("mp-7029", "SiO2", "P4_32_12"),
    "dickite": ("mp-721216", "Al2Si2O5(OH)4", "Cc"),
    "Al2Si2O5OH4_mp-698132": ("mp-698132", "Al2Si2O5(OH)4", "Cc"),   # another kaolin-group stacking of the database
    "paragonite_mp-1220920": ("mp-1220920", "NaAl2(AlSi3)O10(OH)2", "Cc"),
    "paragonite_mp-1198448": ("mp-1198448", "NaAl2(AlSi3)O10(OH)2", "P2/c"),
    "muscovite_mp-1223717": ("mp-1223717", "KAl2(AlSi3)O10(OH)2", "Cc"),
    "muscovite_mp-1200795": ("mp-1200795", "KAl2(AlSi3)O10(OH)2", "P2/c"),
    "margarite": ("mp-24469", "CaAl2(Al2Si2)O10(OH)2", "Cc"),
    "phlogopite_mp-1223564": ("mp-1223564", "KMg3(AlSi3)O10(OH)2", "P1"),
    "talc_mp-696497": ("mp-696497", "Mg3Si4O10(OH)2", "P-1"),
    "brucite_mp-30247": ("mp-30247", "Mg(OH)2", "P-3m1"),
    "lizardite_1T": ("mp-23764", "Mg3Si2O5(OH)4", "P31m"),
    "lizardite_2H": ("mp-24097", "Mg3Si2O5(OH)4", "P6_3cm"),
    "goethite": ("mp-605437", "FeOOH", "Pnma"),
    "hematite": ("mp-19770", "Fe2O3", "R-3c"),
}

# name: (ClayCode unit cell, its description in ClayCode's D21_UCs_info.csv)
CLAYCODE_COMMIT = "1860d19955f09f640df12fa094ab2c718ac4d892"
CLAYCODE = {
    "nontronite": ("D21/D201", "Nontronite UC neutral: Si8 Fe4 O20 (OH)4"),
    "smectite_Fe1": ("D21/D228", "Smectite UC neutral Oct Fe3: Si8 Al3 Fe1 O20 (OH)4"),
    "smectite_Fe2": ("D21/D221", "Smectite UC neutral 2 Oct Fe3: Si8 Al2 Fe2 O20 (OH)4"),
    "nontronite_Mg": ("D21/D209", "Nontronite UC Oct Mg: Si8 Fe3 Mg1 O20 (OH)4, charge -1"),
}
GRO_ELEMENT = (("FE", "Fe"), ("FO", "Fe"), ("MG", "Mg"), ("AO", "Al"), ("AT", "Al"), ("ST", "Si"), ("HO", "H"), ("O", "O"))


def gro_element(name):
    """the element of a ClayCode atom name (FEO1, FO3, AO2, ST5, OB10, OBOS2, OH3, HO1, MGO1)"""
    return next(e for p, e in GRO_ELEMENT if name.startswith(p))


def fetch_gro(cell):
    """a ClayCode unit cell (.gro: nm) -> Atoms (A); the element from the atom name"""
    url = f"https://raw.githubusercontent.com/Erastova-group/ClayCode/{CLAYCODE_COMMIT}/package/ClayCode/data/data/UCS/{cell}.gro"
    L = urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "envff-example"}), timeout=180).read().decode().splitlines()
    n = int(L[1])
    names = [l[10:15].strip().rstrip("0123456789") for l in L[2:2 + n]]
    xyz = [[float(l[20:28]) * 10, float(l[28:36]) * 10, float(l[36:44]) * 10] for l in L[2:2 + n]]
    b = [float(x) * 10 for x in L[2 + n].split()] + [0.0] * 6
    cell_ = [[b[0], b[3], b[4]], [b[5], b[1], b[6]], [b[7], b[8], b[2]]]
    return Atoms([gro_element(x) for x in names], positions=xyz, cell=cell_, pbc=True)


def fetch(mp_id):
    url = ("https://optimade.materialsproject.org/v1/structures?filter=" + urllib.parse.quote(f'id="{mp_id}"')
           + "&response_fields=lattice_vectors,cartesian_site_positions,species_at_sites")
    req = urllib.request.Request(url, headers={"User-Agent": "envff-example"})
    for attempt in range(5):                      # the server sometimes closes the connection: try again
        try:
            a = json.load(urllib.request.urlopen(req, timeout=180))["data"][0]["attributes"]
            break
        except OSError:
            if attempt == 4:
                raise
            time.sleep(10)
    return Atoms(a["species_at_sites"], positions=a["cartesian_site_positions"], cell=a["lattice_vectors"], pbc=True)


if __name__ == "__main__":
    os.makedirs(os.path.join(HERE, "structures"), exist_ok=True)
    for name, (mp_id, formula, sg) in MINERALS.items():
        out = os.path.join(HERE, "structures", name + ".extxyz")
        if os.path.exists(out):
            continue
        at = fetch(mp_id)
        at.info.update(source=f"Materials Project {mp_id}", formula=formula, space_group=sg)
        ase.io.write(out, at)
        print(f"{name}: {mp_id}, {len(at)} atoms")
    for name, (cell, what) in CLAYCODE.items():
        out = os.path.join(HERE, "structures", name + ".extxyz")
        if os.path.exists(out):
            continue
        at = fetch_gro(cell)
        at.wrap()
        at.info.update(source=f"ClayCode {cell}.gro ({CLAYCODE_COMMIT[:7]})", formula=what)
        ase.io.write(out, at)
        print(f"{name}: ClayCode {cell}, {len(at)} atoms")
