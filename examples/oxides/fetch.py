"""Download the crystal structures of this example into structures/<name>.extxyz from the Materials Project (OPTIMADE API,
no key needed; DFT-relaxed structures, CC BY 4.0, https://materialsproject.org).  The ids were found by the formula and the
space group (spglib, symprec 0.1); the space group is noted for each.

    python fetch.py            # every structure of CRYSTALS that is not in structures/ yet"""
import json
import os
import time
import urllib.parse
import urllib.request

import ase.io
from ase import Atoms

HERE = os.path.dirname(os.path.abspath(__file__))
# name: (Materials Project id, formula, space group)
CRYSTALS = {
    # SiO2
    "quartz": ("mp-7000", "SiO2", "P3_121"),
    "cristobalite": ("mp-6945", "SiO2", "P4_12_12"),
    "tridymite": ("mp-559091", "SiO2", "P6_322"),
    "coesite": ("mp-11684", "SiO2", "C2/c"),
    "stishovite": ("mp-6947", "SiO2", "P4_2/mnm"),
    # TiO2
    "rutile": ("mp-2657", "TiO2", "P4_2/mnm"),
    "anatase": ("mp-390", "TiO2", "I4_1/amd"),
    "brookite": ("mp-1840", "TiO2", "Pbca"),
    # simple oxides
    "corundum": ("mp-1143", "Al2O3", "R-3c"),
    "periclase": ("mp-1265", "MgO", "Fm-3m"),
    "lime": ("mp-2605", "CaO", "Fm-3m"),
    "Na2O": ("mp-2352", "Na2O", "Fm-3m"),
    "Li2O": ("mp-1960", "Li2O", "Fm-3m"),
    "K2O": ("mp-971", "K2O", "Fm-3m"),
    # silicates and aluminates
    "forsterite": ("mp-2895", "Mg2SiO4", "Pnma"),
    "spinel": ("mp-3536", "MgAl2O4", "Fd-3m"),
    "wollastonite": ("mp-4428", "CaSiO3", "P-1"),
    "diopside": ("mp-6766", "CaMgSi2O6", "C2/c"),
    "Na2SiO3": ("mp-4533", "Na2SiO3", "Cmc2_1"),
    "albite": ("mp-721988", "NaAlSi3O8", "P-1"),
    "kyanite": ("mp-5065", "Al2SiO5", "P-1"),
    "sillimanite": ("mp-4934", "Al2SiO5", "Pnma"),
    "andalusite": ("mp-4753", "Al2SiO5", "Pnnm"),
    "larnite": ("mp-4180", "Ca2SiO4", "P2_1/c"),
}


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
    for name, (mp_id, formula, sg) in CRYSTALS.items():
        out = os.path.join(HERE, "structures", name + ".extxyz")
        if os.path.exists(out):
            continue
        at = fetch(mp_id)
        at.info.update(source=f"Materials Project {mp_id}", formula=formula, space_group=sg)
        ase.io.write(out, at)
        print(f"{name}: {mp_id}, {len(at)} atoms")
