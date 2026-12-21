#!/usr/bin/env python3
"""Finite-section factors for the metal octet columns, which `verify.py` still takes as lattice values.

An octet mast n cells wide, all bars equal, one repeating bay solved for unit axial strain and unit
curvature. Prints EA, EI and mass over the lattice values. Needs NumPy.
"""

from __future__ import annotations

import itertools
import math

import numpy as np


def octet_section(cells: int) -> tuple[float, float, float]:
    points = [p for p in itertools.product(range(2 * cells + 1), range(2 * cells + 1), range(2)) if sum(p) % 2 == 0]
    index = {p: k for k, p in enumerate(points)}
    size = 3 * len(points)
    stiff, load, own, volume = np.zeros((size, size)), np.zeros((size, 2)), np.zeros((2, 2)), 0.0
    steps = [d for d in itertools.product((-1, 0, 1), repeat=3) if sum(map(abs, d)) == 2]
    for p in points:
        for d in steps:
            if d[2] < 0 or (d[2] == 0 and d < (0, 0, 0)):
                continue
            q = tuple(a + b for a, b in zip(p, d))
            if not (0 <= q[0] <= 2 * cells and 0 <= q[1] <= 2 * cells):
                continue
            vec = np.array(d) / 2.0
            length = float(np.linalg.norm(vec))
            u = vec / length
            volume += length
            g, gen = np.zeros(size), np.zeros(2)
            a, b = 3 * index[p], 3 * index[(q[0], q[1], q[2] % 2)]
            g[b:b + 3] += u
            g[a:a + 3] -= u
            if q[2] >= 2:  # far end sits in the next bay: add the rigid motion between bays
                x, z = q[0] / 2 - cells / 2, q[2] / 2 - 0.5
                gen += np.array([u[2], u[0] * z - u[2] * x])
            stiff += np.outer(g, g) / length
            load += np.outer(g, gen) / length
            own += np.outer(gen, gen) / length
    section = own - load.T @ np.linalg.pinv(stiff, rcond=1e-10, hermitian=True) @ load
    lattice = 24 * math.sqrt(0.5)  # bar length per cell; lattice modulus is 1/9 of it
    return (
        float(section[0, 0]) / lattice / (cells**2 / 9),
        float(section[1, 1]) / lattice / (cells**4 / 108),
        volume / lattice / cells**2,
    )


def main() -> int:
    print("cells  EA      EI      mass    EI per mass")
    for cells in (1, 2, 3, 4, 8):
        ea, ei, mass = octet_section(cells)
        print(f"{cells:5d}  {ea:.4f}  {ei:.4f}  {mass:.4f}  {ei / mass:.4f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
