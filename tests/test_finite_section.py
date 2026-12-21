"""Finite cross-section and stowed-length regression tests for verify.py (standard library)."""

from __future__ import annotations

import math
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import verify


class TestFiniteSection(unittest.TestCase):
    def test_one_cell_mast_has_no_cable_and_no_bending_stiffness(self) -> None:
        nodes, bars = verify.mast_bars(1, 20)
        self.assertEqual((len(nodes), len(bars)), (120, 12 * 20 + 19))
        self.assertEqual(verify.chain_mechanisms(20), 95)
        section = verify.evaluate_finite_section(1)
        self.assertEqual(section["cables_per_bay"], 0)
        self.assertEqual(section["EI_over_homogenised"], 0.0)
        self.assertGreater(section["EA_over_homogenised"], 0.7)

    def test_every_cable_joins_cells_that_differ_on_two_axes(self) -> None:
        nodes, bars = verify.mast_bars(3, 3)
        cables = [(i, j) for i, j, kind, _ in bars if kind == "cable"]
        self.assertEqual(len(cables), 4 * 3 * (2 * 2 * 3))
        for i, j in cables:
            ci, cj = i // 6, j // 6
            step = [abs(ci // 3**k % 3 - cj // 3**k % 3) for k in range(3)]
            self.assertEqual(sorted(step), [0, 1, 1])
            self.assertAlmostEqual(math.dist(nodes[i], nodes[j]), 1.0, places=12)

    def test_stiffness_rises_towards_the_homogenised_value(self) -> None:
        ratios = [verify.evaluate_finite_section(n)["EI_over_homogenised"] for n in (1, 2, 3)]
        self.assertEqual(ratios, sorted(ratios))
        self.assertAlmostEqual(ratios[1], 0.6228, places=4)
        self.assertAlmostEqual(ratios[2], 0.7734, places=4)
        self.assertLess(ratios[2], 1.0)

    def test_stowed_length_uses_the_axial_ratio(self) -> None:
        # Folded lattice rows in units b/sqrt(2); the deployed row is 2 + sqrt(2).
        for row in ((2, -1, -1), (1, 2, -1), (1, -1, 2)):
            self.assertEqual(sum(v * v for v in row), 6)
        self.assertAlmostEqual(verify.AXIAL_COMPACTION, (2 + math.sqrt(2)) / math.sqrt(6), places=15)
        boom = verify.run_verification()["space_boom_5m_benchmark"]["k13d2u_snap_locked_boom"]
        self.assertEqual(boom["stowed_stack_length_m"], 3.587)
        self.assertEqual(boom["volumetric_compaction_ratio"], 3.3166)

    def test_bad_cell_counts_fail_closed(self) -> None:
        for bad in (0, -1, 2.0, True, None):
            with self.assertRaises(verify.CheckFailure):
                verify.evaluate_finite_section(bad)


if __name__ == "__main__":
    unittest.main()
