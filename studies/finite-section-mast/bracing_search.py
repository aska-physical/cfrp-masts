#!/usr/bin/env python3
"""Can short extra members stop the two leftover mechanisms per bay of the 2 x 2 mast?

Three questions, for a mast clamped at its base layer:
  1. Does cable pretension alone stiffen the mechanisms? (linear programme with cutting planes)
  2. Is there a symmetric set of extra cables, or a pair of sets, that removes every mechanism
     while all cables can be held in tension at once? The search is complete over the family below.
  3. What do four short struts per bay do, if they may also carry compression?

Family searched in 2: straight cables up to 2 cells long, joining different octahedra in one layer
or in neighbouring layers, never longer in the fold than when deployed (so they do not block it),
in sets with 2-fold or 4-fold symmetry about the mast axis.

Needs NumPy and SciPy. Not part of CI, which installs NumPy only. Takes about 5 s.
"""

from __future__ import annotations

from collections import Counter
import itertools
import math
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parent.parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import verify

LAYER = 24  # nodes per layer of a 2 x 2 mast; node = 24*layer + 6*(x + 2y) + 2*axis + (0 for +, 1 for -)
RING = ((0, 8), (8, 19), (15, 19), (0, 15))
Bar = tuple[int, int]


def equilibrium(nodes: np.ndarray, bars: list[Bar]) -> np.ndarray:
    """One row per bar: its stretch for unit node displacements."""
    out = np.zeros((len(bars), 3 * len(nodes)))
    for e, (i, j) in enumerate(bars):
        u = nodes[j] - nodes[i]
        u = u / np.linalg.norm(u)
        out[e, 3 * j:3 * j + 3] += u
        out[e, 3 * i:3 * i + 3] -= u
    return out


def mast(cells: int, layers: int) -> tuple[np.ndarray, list[Bar], np.ndarray]:
    nodes, bars = verify.mast_bars(cells, layers)
    return np.array(nodes), [b[:2] for b in bars], np.array([b[2] == "cable" for b in bars])


def null_space(a: np.ndarray) -> np.ndarray:
    _, sv, vt = np.linalg.svd(a)
    return vt[int((sv > 1e-9).sum()):].T


def best_pretension_stiffness(cells: int, layers: int) -> tuple[int, float]:
    """Mechanism count, and an upper bound on the smallest stiffness that self-stress can give them.

    Pore cables carry between 0.05 and 1, other bars between -5 and 5. A negative bound means some
    mechanism is always destabilised.
    """
    nodes, bars, cable = mast(cells, layers)
    base = 3 * 6 * cells**2
    a = equilibrium(nodes, bars)
    z = null_space(a[:, base:])
    full = np.vstack([np.zeros((base, z.shape[1])), z])
    geo = []
    for i, j in bars:
        r = full[3 * j:3 * j + 3] - full[3 * i:3 * i + 3]
        geo.append(r.T @ r / np.linalg.norm(nodes[j] - nodes[i]))
    g = np.array(geo)
    nb = len(bars)
    bounds = [(0.05, 1.0) if c else (-5.0, 5.0) for c in cable] + [(None, None)]
    eq = np.hstack([a[:, base:].T, np.zeros((a.shape[1] - base, 1))])
    cuts = list(np.eye(z.shape[1]))
    bound = math.inf
    for _ in range(60):
        rows = np.array([np.append(-np.einsum("eij,i,j->e", g, v, v), 1.0) for v in cuts])
        res = linprog(np.append(np.zeros(nb), -1.0), A_ub=rows, b_ub=np.zeros(len(cuts)), A_eq=eq,
                      b_eq=np.zeros(len(eq)), bounds=bounds, method="highs")
        if res.status != 0:
            raise RuntimeError(res.message)
        bound = float(res.x[-1])
        vals, vecs = np.linalg.eigh(np.einsum("e,eij->ij", res.x[:nb], g))
        if bound < 0.0 or vals[0] > 1e-4:
            break
        cuts += list(vecs[:, :4].T)
    return z.shape[1], bound


def slack_safe_cables(max_length: float = 2.0, steps: int = 181) -> list[Bar]:
    nodes, bars, _ = mast(2, 2)
    present = {tuple(sorted(b)) for b in bars}
    c = np.array([[0.0, -1.0, -1.0], [1.0, 0.0, -1.0], [1.0, -1.0, 0.0]])
    fold = np.array([(2 + math.sqrt(2) * math.cos(t)) * np.eye(3) + math.sin(t) * c
                     for t in np.linspace(0.0, math.pi / 2, steps)])

    def corner(q: int) -> np.ndarray:
        return np.eye(3)[(q % 6) // 2] * (1 if q % 2 == 0 else -1)

    def cell(q: int) -> np.ndarray:
        k = q // 6
        return np.array([k % 4 % 2, k % 4 // 2, k // 4])

    out = []
    for i in range(LAYER):
        for j in range(2 * LAYER):
            if (j < LAYER and j <= i) or (i, j) in present or i // 6 == j // 6:
                continue
            if np.linalg.norm(nodes[j] - nodes[i]) > max_length:
                continue
            length = np.linalg.norm((cell(j) - cell(i)) @ fold + corner(j) - corner(i), axis=1)
            if length.max() <= length[0] * (1 + 1e-9):
                out.append((i, j))
    return out


def quarter_turn(node: int) -> int:
    layer, rest = divmod(node, LAYER)
    cell, q = divmod(rest, 6)
    x, y = cell % 2, cell // 2
    return LAYER * layer + 6 * ((1 - y) + 2 * x) + (2, 3, 1, 0, 4, 5)[q]


def symmetric_sets(cables: list[Bar]) -> list[list[Bar]]:
    known, sets = set(cables), set()
    for bar in cables:
        orbit = []
        for _ in range(4):
            t = tuple(sorted(bar))
            orbit.append((t[0] - LAYER, t[1] - LAYER) if t[0] >= LAYER else t)
            bar = (quarter_turn(bar[0]), quarter_turn(bar[1]))
        for group in (frozenset(orbit), frozenset(orbit[::2])):
            if group <= known:
                sets.add(group)
    return sorted(map(sorted, sets))


class Bracing:
    def __init__(self, layers: int = 5) -> None:
        self.layers = layers
        self.nodes, bars, _ = mast(2, layers)
        self.free = null_space(equilibrium(self.nodes, bars)[:, 3 * LAYER:])
        self.bay_nodes, bay, cable = mast(2, 2)
        keep = [k for k, b in enumerate(bay) if b[0] < LAYER or b[1] < LAYER]
        self.bay, self.cable = [bay[k] for k in keep], [bool(cable[k]) for k in keep]

    def mechanisms(self, extra: list[Bar]) -> int:
        bars = [(i + LAYER * k, j + LAYER * k) for i, j in extra for k in range(self.layers)
                if j + LAYER * k < LAYER * self.layers]
        rows = equilibrium(self.nodes, bars)[:, 3 * LAYER:] @ self.free
        return self.free.shape[1] - int(np.linalg.matrix_rank(rows, tol=1e-9))

    def tensionable(self, extra: list[Bar]) -> bool:
        """Is there a repeating self-stress with every cable, old and new, in tension?"""
        a = equilibrium(self.bay_nodes, self.bay + list(extra))
        eq = (a[:, :3 * LAYER] + a[:, 3 * LAYER:]).T
        taut = self.cable + [True] * len(extra)
        res = linprog(np.zeros(len(taut)), A_eq=eq, b_eq=np.zeros(3 * LAYER),
                      bounds=[(1.0, None) if t else (None, None) for t in taut], method="highs")
        if res.status not in (0, 2):
            raise RuntimeError(res.message)
        return res.status == 0


def braced_section(extra: tuple[Bar, ...]) -> tuple[float, float]:
    """EI and mass over the lattice values, with `extra` struts added to each bay at pore-cable area.

    `verify.mast_bars` is swapped out for the call, so the solver is the one behind the certificate.
    """
    original = verify.mast_bars
    verify.mast_bars = lambda n, layers: (
        original(n, layers)[0],
        original(n, layers)[1] + [(i, j, "edge", verify.BETA_CABLE) for i, j in extra],
    )
    try:
        section = verify.evaluate_finite_section(2)
    finally:
        verify.mast_bars = original
    return section["EI_over_homogenised"], section["mass_over_nominal"]


def main() -> int:
    print("1. Pretension alone: mechanisms, upper bound on their smallest stiffness")
    for cells, layers in ((2, 3), (2, 5), (3, 3)):
        count, bound = best_pretension_stiffness(cells, layers)
        print(f"   {cells} x {cells} x {layers}: {count}, at most {bound:.3f}")

    print("2. Extra cables")
    cables = slack_safe_cables()
    sets = symmetric_sets(cables)
    brace = Bracing()
    mech = [brace.mechanisms(s) for s in sets]
    taut = [brace.tensionable(s) for s in sets]
    print(f"   {len(cables)} cables, {len(sets)} symmetric sets, {brace.free.shape[1]} mechanisms unbraced")
    for (m, t), k in sorted(Counter(zip(mech, taut)).items()):
        print(f"   single sets leaving {m}, {'can' if t else 'cannot'} all be in tension: {k}")
    stopped = both = 0
    for a, b in itertools.combinations(sets, 2):
        if set(a) < set(b) or set(b) < set(a):
            continue
        union = sorted(set(a) | set(b))
        if brace.mechanisms(union) == 0:
            stopped += 1
            both += brace.tensionable(union)
    print(f"   pairs leaving no mechanism: {stopped}; of those, able to hold every cable in tension: {both}")

    print("3. Four ring struts per bay")
    ei, mass = braced_section(RING)
    plain = verify.evaluate_finite_section(2)
    lengths = {round(float(np.linalg.norm(brace.bay_nodes[i] - brace.bay_nodes[j])), 3) for i, j in RING}
    print(f"   length {sorted(lengths)} cells, mechanisms left {brace.mechanisms(list(RING))}")
    print(f"   EI ratio {plain['EI_over_homogenised']:.4f} -> {ei:.4f}, "
          f"mass ratio {plain['mass_over_nominal']:.4f} -> {mass:.4f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
