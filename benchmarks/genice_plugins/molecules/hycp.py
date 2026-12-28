"""Idealized five-carbon cyclopentane probe, not an equilibrated force field."""

import numpy as np
from genice2.molecules import Molecule as Base


class Molecule(Base):
    def __init__(self):
        theta = 2 * np.pi * np.arange(5) / 5
        radius = 0.154 / (2 * np.sin(np.pi / 5))  # nm
        self.sites_ = radius * np.column_stack(
            (np.cos(theta), np.sin(theta), np.zeros(5))
        )
        self.atoms_ = ["C"] * 5
        self.labels_ = [f"C{i+1}" for i in range(5)]
        self.name_ = "CP"
