#!/usr/bin/env python3
"""Second model of the finite mast (NumPy), used to check verify.py.

verify.py solves one repeating bay. This file finds the bars by distance
instead of by index, assembles the whole cantilever, and solves it. It also
recovers the two homogenised constants from one periodic cell, and measures
how far the fold can shorten any straight line of cells.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
import verify  # noqa: E402

SQ2 = math.sqrt(2.0)
S = 1.0 - 1.0 / SQ2  # node offset from the cell centre, in cells
AREA = {"edge": 1.0, "link": 2.0 * SQ2, "cable": verify.BETA_CABLE}
GEOM = (12.0 + 6.0 * SQ2) * (SQ2 - 1.0) + 12.0 * verify.BETA_CABLE
UNIT = np.vstack([np.eye(3), -np.eye(3)])


def bars_by_distance(cells: np.ndarray) -> tuple[np.ndarray, list[tuple[int, int, str]]]:
    """Every bar of the lattice, recognised from node separations alone."""
    nodes = (cells[:, None, :] + S * UNIT[None, :, :]).reshape(-1, 3)
    owner = np.repeat(np.arange(len(cells)), 6)
    direction = np.tile(UNIT, (len(cells), 1))
    order = np.argsort(nodes[:, 2], kind="stable")
    out = []
    for pos, i in enumerate(order):
        for j in order[pos + 1 :]:
            d = nodes[j] - nodes[i]
            if d[2] > 1.0:
                break
            dist, step = np.linalg.norm(d), np.abs(cells[owner[j]] - cells[owner[i]])
            if owner[i] == owner[j]:
                if abs(dist - (SQ2 - 1.0)) < 1e-9:
                    out.append((i, j, "edge"))
            elif step.sum() == 1:
                # A link is collinear with both of its node directions.
                if abs(dist - (SQ2 - 1.0)) < 1e-9 and abs(abs(d @ direction[i]) - dist) < 1e-9 and abs(abs(d @ direction[j]) - dist) < 1e-9:
                    out.append((i, j, "link"))
            elif step.sum() == 2 and step.max() == 1:
                # A pore cable is a 45-degree octagon diagonal, one cell long, in the pore plane.
                a = np.sort(np.abs(d))
                in_plane = abs(d[step == 0][0]) < 1e-9 and abs(direction[i][step == 0][0]) + abs(direction[j][step == 0][0]) < 1e-9
                if in_plane and abs(dist - 1.0) < 1e-9 and abs(a[1] - a[2]) < 1e-9:
                    out.append((i, j, "cable"))
    return nodes, out


def cantilever(n: int, bays: int) -> dict[str, float]:
    """Unit tip shear on an n x n mast whose lowest layer of cells is held fixed."""
    cells = np.array([(x, y, z) for z in range(bays + 1) for y in range(n) for x in range(n)], float)
    nodes, bars = bars_by_distance(cells)
    size = 3 * len(nodes)
    k = np.zeros((size, size))
    rows = []
    for i, j, kind in bars:
        d = nodes[j] - nodes[i]
        length = np.linalg.norm(d)
        u, c = d / length, AREA[kind] / (length * GEOM)
        block = c * np.outer(u, u)
        for p, q, sign in ((i, i, 1), (j, j, 1), (i, j, -1), (j, i, -1)):
            k[3 * p : 3 * p + 3, 3 * q : 3 * q + 3] += sign * block
        rows.append((i, j, kind, u, c))
    free = np.arange(18 * n * n, size)
    tip = np.where(nodes[:, 2] > bays - 0.5)[0]
    load = np.zeros(size)
    load[3 * tip] = 1.0 / len(tip)
    kf = k[np.ix_(free, free)]
    # A minute spring on every node makes the matrix invertible, and refinement
    # removes its effect. Any load component on a mechanism is never balanced by
    # the bars, so it stays in the residual however often this is repeated.
    inverse = np.linalg.inv(kf + 1e-11 * np.eye(len(free)))
    disp = np.zeros(size)
    for _ in range(4):
        disp[free] += inverse @ (load[free] - kf @ disp[free])
    residual = float(np.linalg.norm(kf @ disp[free] - load[free]) / np.linalg.norm(load[free]))
    peak = {"edge": 0.0, "link": 0.0, "cable": 0.0}
    for i, j, kind, u, c in rows:
        peak[kind] = max(peak[kind], abs(float(c * u @ (disp[3 * j : 3 * j + 3] - disp[3 * i : 3 * i + 3]))))
    out = {"tip_flexibility": float(load @ disp), "load_residual": residual, "bars": len(bars)}
    out.update({f"peak_{kind}": val for kind, val in peak.items()})
    if len(free) < 700:
        w = np.linalg.eigvalsh(kf)
        out["mechanisms"] = int((w < 1e-9 * w[-1]).sum())
    return out


def periodic_constants() -> tuple[float, float]:
    """E and G of the infinite lattice over rho_bar * E1, from a 3^3 block of images."""
    cells = np.array([(x, y, z) for z in range(-1, 2) for y in range(-1, 2) for x in range(-1, 2)], float)
    nodes, bars = bars_by_distance(cells)
    pairs = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]
    k, f, c0 = np.zeros((18, 18)), np.zeros((18, 6)), np.zeros((6, 6))
    for i, j, kind in bars:
        d = nodes[j] - nodes[i]
        # Count each bar once per cell: weight by how much of the block it represents.
        ci, cj = cells[i // 6], cells[j // 6]
        images = np.prod(3 - np.abs(cj - ci))
        length = np.linalg.norm(d)
        u, g = d / length, np.zeros(18)
        g[3 * (j % 6) : 3 * (j % 6) + 3] += u
        g[3 * (i % 6) : 3 * (i % 6) + 3] -= u
        e = np.array([d[p] * u[q] if p == q else 0.5 * (d[p] * u[q] + d[q] * u[p]) for p, q in pairs])
        c = AREA[kind] / (length * GEOM) / images
        k += c * np.outer(g, g)
        f += c * np.outer(g, e)
        c0 += c * np.outer(e, e)
    stiff = c0 - f.T @ np.linalg.pinv(k, rcond=1e-10, hermitian=True) @ f
    return float(1.0 / np.linalg.inv(stiff)[0, 0]), float(stiff[3, 3])


def fold_shortening(samples: int = 2001) -> dict[str, float]:
    """Deployed/folded length along the continuous m=1 fold: a lattice axis, and the best line of any orientation."""
    c = np.array([[0, -1, -1], [1, 0, -1], [1, -1, 0]], float)
    axis, best = 0.0, 0.0
    for t in np.linspace(0.0, math.pi / 2, samples):
        rows = (2.0 + SQ2 * math.cos(t)) * np.eye(3) + math.sin(t) * c
        axis = max(axis, (2.0 + SQ2) / float(np.linalg.norm(rows, axis=1).min()))
        best = max(best, (2.0 + SQ2) / float(np.linalg.svd(rows, compute_uv=False)[-1]))
    return {"along_mast_axis": axis, "best_any_direction": best}


def main() -> int:
    e_h, g_h = periodic_constants()
    verify.require(abs(e_h - verify.HOMOGENISED_E) < 1e-8 and abs(g_h - verify.HOMOGENISED_G) < 1e-8, f"homogenised constants differ: {e_h}, {g_h}")
    one = cantilever(1, 5)
    verify.require(one["load_residual"] > 0.9, "a one-cell mast carried tip shear")
    fold = fold_shortening()
    verify.require(abs(fold["along_mast_axis"] - verify.AXIAL_COMPACTION) < 1e-9, "axial compaction differs from the closed form")
    # 5 m boom, 0.25 m wide, two cells across: 40 bays of 125 mm.
    boom, cell = cantilever(2, 40), 0.125
    verify.require(boom["load_residual"] < 1e-5, f"two-cell mast does not carry tip shear: {boom['load_residual']}")
    fe_mm = boom["tip_flexibility"] * 50.0 / (0.025 * 562.4e9 * cell) * 1e3
    cert = verify.run_verification()["space_boom_5m_benchmark"]
    beam_mm = cert["k13d2u_snap_locked_boom"]["tip_deflection_mm"]
    verify.require(0.95 < fe_mm / beam_mm < 1.0, f"cantilever {fe_mm:.4f} mm against verify.py {beam_mm} mm")
    section = verify.evaluate_finite_section(2)["force_per_root_moment"]
    ratio = {kind: boom[f"peak_{kind}"] / (section[kind] * 40.0) for kind in ("edge", "link", "cable")}
    verify.require(all(0.90 < r < 1.05 for r in ratio.values()), f"member forces differ: {ratio}")
    cable_N = 50.0 * boom["peak_cable"]
    verify.require(cable_N < cert["cable_pretension_window"]["T_pre_min_N"], "verify.py pretension does not cover the peak cable compression")
    print(json.dumps({
        "homogenised_E_over_rhoE1": round(e_h, 9),
        "homogenised_G_over_rhoE1": round(g_h, 10),
        "one_cell_mast_5_bays": {"mechanisms": one["mechanisms"], "share_of_tip_shear_not_carried": round(one["load_residual"], 3)},
        "two_cell_mast_5_bays_mechanisms": cantilever(2, 5)["mechanisms"],
        "boom_tip_deflection_mm": {"all_bars": round(fe_mm, 3), "verify_py": beam_mm},
        "boom_peak_force_all_bars_over_verify_py": {kind: round(r, 3) for kind, r in ratio.items()},
        "boom_peak_cable_compression_N": round(cable_N, 2),
        "fold_length_ratio": {kind: round(v, 4) for kind, v in fold.items()},
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
