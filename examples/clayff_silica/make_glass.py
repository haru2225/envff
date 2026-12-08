"""Amorphous silica for the slabs of this example: a melt-quench with the BKS potential in LAMMPS (Python module).

    python make_glass.py SEED [WORK]      -> structures/glass_<SEED>.extxyz (+ WORK/glass_<SEED>/log.lammps)

BKS: B. W. H. van Beest, G. J. Kramer, R. A. van Santen, Phys. Rev. Lett. 64, 1955 (1990): charges Si +2.4, O -1.2 and
E = A exp(-r/rho) - C/r^6 for Si-O and O-O (none for Si-Si), cut at 5.5 A and shifted to zero there (K. Vollmayr, W. Kob,
K. Binder, Phys. Rev. B 54, 15808 (1996)); the Coulomb sum by PPPM.  The Buckingham term falls to minus infinity at short
distance; below r_w (Si-O 1.3 A, O-O 1.7 A, where it is still repulsive) it is replaced by V(r_w) + B ((r_w/r)^12 - 1),
with B such that the force is continuous, so that no pair collapses in the melt.  The potential is a table
(pair_style table) for the short-range part, with coul/long on top (8 A, PPPM 1e-4).

1200 atoms (400 SiO2): the cristobalite of ../clayff_minerals (5 x 5 x 4 cells) scaled to a cube at 2.20 g/cm3 (the
density of silica glass), velocities at 6000 K (seed SEED), 20 ps at 6000 K, cooled to 300 K in 190 ps (3e13 K/s),
10 ps at 300 K, minimised; NVT (Nose-Hoover, 0.1 ps), 1 fs, the volume fixed.  The glass is used only for the positions
of its Si and O: its slabs are typed with ClayFF."""
import os
import sys

import numpy as np

import silica

BKS = {("O", "O"): (1388.7730, 0.362319, 175.0000), ("O", "Si"): (18003.7572, 0.205205, 133.5381)}   # eV, A, eV A^6
WALL = {("O", "O"): 1.7, ("O", "Si"): 1.3}
RC, RHO_G = 5.5, 2.20
Q = {"Si": 2.4, "O": -1.2}


def buck(r, A, rho, C):
    return A * np.exp(-r / rho) - C / r ** 6, A / rho * np.exp(-r / rho) - 6 * C / r ** 7   # E, F = -dE/dr


def table(path, n=3000, r0=0.5):
    """the short-range BKS (shifted at RC, the wall below r_w) as a LAMMPS table, one section per pair"""
    L = ["# BKS short-range part (eV, A), shifted to 0 at 5.5 A, r^-12 wall below r_w; make_glass.py", ""]
    r = np.linspace(r0, RC, n)
    for (a, b), (A, rho, C) in BKS.items():
        E, F = buck(r, A, rho, C)
        E -= buck(RC, A, rho, C)[0]
        rw = WALL[(a, b)]
        Ew, Fw = buck(rw, A, rho, C)
        Ew -= buck(RC, A, rho, C)[0]
        B = Fw * rw / 12.0                        # F = 12 B rw^12 / r^13 matches Fw at rw
        m = r < rw
        E[m] = Ew + B * ((rw / r[m]) ** 12 - 1)
        F[m] = 12 * B * rw ** 12 / r[m] ** 13
        L += [f"{a}{b}", f"N {n} R {r0} {RC}", ""] + [f"{k + 1} {x:.6f} {e:.8e} {f:.8e}" for k, (x, e, f) in
                                                       enumerate(zip(r, E, F))] + [""]
    open(path, "w").write("\n".join(L))


def run(seed, work):
    from lammps import lammps
    d = os.path.join(work, f"glass_{seed}")
    os.makedirs(d, exist_ok=True)
    at = silica.crystal("cristobalite").repeat((5, 5, 4))
    n = len(at) // 3
    L = (n * 60.0843 / (RHO_G * 0.602214076)) ** (1 / 3)
    at.set_cell(np.eye(3) * L, scale_atoms=True)
    el = at.get_chemical_symbols()
    with open(os.path.join(d, "start.data"), "w") as f:
        f.write(f"BKS start\n\n{len(at)} atoms\n2 atom types\n\n0 {L} xlo xhi\n0 {L} ylo yhi\n0 {L} zlo zhi\n\n"
                "Masses\n\n1 15.9994\n2 28.0855\n\nAtoms  # charge\n\n")
        for k, (e, p) in enumerate(zip(el, at.positions)):
            f.write(f"{k + 1} {1 if e == 'O' else 2} {Q[e]} {p[0]:.6f} {p[1]:.6f} {p[2]:.6f}\n")
    table(os.path.join(d, "bks.table"))
    lmp = lammps(cmdargs=["-log", os.path.join(d, "log.lammps"), "-screen", "none"])
    lmp.commands_string(f"""
        units metal
        atom_style charge
        read_data {d}/start.data
        pair_style hybrid/overlay table linear 3000 coul/long 8.0
        pair_coeff 1 1 table {d}/bks.table OO
        pair_coeff 1 2 table {d}/bks.table OSi
        pair_coeff * * coul/long
        kspace_style pppm 1.0e-4
        neighbor 2.0 bin
        thermo_style custom step temp press pe
        thermo 5000
        timestep 0.001
        velocity all create 6000 {seed} mom yes rot no dist gaussian
        fix md all nvt temp 6000 6000 0.1
        run 20000
        unfix md
        fix md all nvt temp 6000 300 0.1
        run 190000
        unfix md
        fix md all nvt temp 300 300 0.1
        run 10000
        unfix md
        min_style cg
        minimize 1.0e-8 1.0e-8 10000 100000
        write_data {d}/final.data
    """)
    x = lmp.numpy.extract_atom("x")[: len(at)].copy()
    ids = lmp.numpy.extract_atom("id")[: len(at)].copy()
    lmp.close()
    at.positions = x[np.argsort(ids)]
    at.wrap()
    at.info.update(source=f"BKS melt-quench, seed {seed} (make_glass.py)")
    net = silica.check_network(at)
    out = os.path.join(silica.STRUCT, f"glass_{seed}.extxyz")
    os.makedirs(silica.STRUCT, exist_ok=True)
    at.info.update(**net)
    import ase.io
    ase.io.write(out, at, format="extxyz")
    print(f"glass {seed}: {len(at)} atoms, {L:.3f} A cube, network {net} -> {out}", flush=True)


if __name__ == "__main__":
    run(int(sys.argv[1]), sys.argv[2] if len(sys.argv) > 2 else os.path.join(silica.HERE, "work"))
