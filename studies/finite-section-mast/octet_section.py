#!/usr/bin/env python3
"""Finite-section factors for the metal octet columns, which `verify.py` still takes as lattice values.

An octet mast n cells wide, all bars equal, one repeating bay solved for unit axial strain and unit
curvature. Prints EA, EI and mass over the lattice values, then splits the EI per kilogram advantage
of the carbon mast over the titanium octet into material and geometry. Needs NumPy.
"""

from __future__ import annotations

import itertools
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import verify  # noqa: E402

K13D2U, TI64 = (562.4e9, 1800.0), (113.8e9, 4430.0)  # E in Pa and density in kg/m3, as in verify.py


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


def specific_ei_split() -> dict[str, float]:
    """EI per kilogram of 5 m x 0.25 m booms two cells across, for either geometry in either material."""
    span, width = 5.0, 0.25
    mast = verify.evaluate_finite_section(2)
    _, ei, mass = octet_section(2)
    # EI/mass = shape * (E/rho) * width^2 / (12 * span); relative density cancels.
    shape = {
        "mast_2_cells": verify.HOMOGENISED_E * mast["EI_over_homogenised"] / mast["mass_over_nominal"],
        "octet_lattice": 1.0 / 9.0,
        "octet_2_cells": ei / mass / 9.0,
    }
    out = {"material_x": K13D2U[0] / K13D2U[1] / (TI64[0] / TI64[1])}
    for name in ("octet_lattice", "octet_2_cells"):
        out[f"geometry_x_over_{name}"] = shape["mast_2_cells"] / shape[name]
        out[f"total_x_over_ti_{name}"] = out["material_x"] * out[f"geometry_x_over_{name}"]
    for label, (modulus, density) in (("ti", TI64), ("k13d2u", K13D2U)):
        for name, value in shape.items():
            out[f"{label}_{name}_kNm2_per_kg"] = value * modulus / density * width**2 / (12.0 * span) * 1e-3
    return out


def main() -> int:
    print("cells  EA      EI      mass    EI per mass")
    for cells in (1, 2, 3, 4, 8):
        ea, ei, mass = octet_section(cells)
        print(f"{cells:5d}  {ea:.4f}  {ei:.4f}  {mass:.4f}  {ei / mass:.4f}")
    split = specific_ei_split()
    print("\nEI per kilogram, K13D2U mast against titanium octet")
    for name, value in split.items():
        print(f"{name:36s} {value:8.4f}")
    # The certificate's boom and titanium octet must give the same total.
    boom = verify.run_verification()["space_boom_5m_benchmark"]
    verify.require(abs(split["total_x_over_ti_octet_lattice"] - boom["specific_EI_gain_vs_ti_octet_x"]) < 0.01, f"split does not multiply back to the certified gain: {split}")
    verify.require(all(abs(split[f"geometry_x_over_{k}"] - 1.0) < 0.02 for k in ("octet_lattice", "octet_2_cells")), f"geometry now matters to EI per kilogram; update the README: {split}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
