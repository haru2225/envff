"""Code shared by the scripts of this example: the structures, the supercells and the right answer."""
import os

import ase.io
import numpy as np

from envff_cui import core

HERE = os.path.dirname(os.path.abspath(__file__))
LIBDIR = os.path.join(HERE, "..", "..", "src", "envff", "libraries")


def structure(name):
    return ase.io.read(os.path.join(HERE, "structures", name + ".extxyz"))


def supercell(at, width=10.5):
    """the smallest repeat of the cell whose three widths (the distances between opposite faces) are at least `width` A"""
    widths = 1.0 / np.linalg.norm(np.linalg.inv(at.cell.array), axis=0)
    return at.repeat([max(1, int(np.ceil(width / w))) for w in widths])


def answer(at):
    """the right answer: the ClayFF types of the bond-graph rule and the charges of Table 1 (envff_cui.core.clayff_answer)"""
    return core.clayff_answer(at)
