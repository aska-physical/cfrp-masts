"""Structural and geometric regression checks independent of certificate spelling."""

import ast
import sys
import unittest
from dataclasses import replace
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path
from unittest.mock import patch

STUDY = Path(__file__).resolve().parents[1] / "studies" / "mast-envelope"
sys.path.insert(0, str(STUDY))
import fold
import mast


def exp_series(u, degree):
    return sum((-u)**i / factorial(i) for i in range(degree + 1))


class ExactEnvelopeTests(unittest.TestCase):
    def test_high_order_oracle(self):
        # Exact Taylor sums, with no rounding of intermediate terms.
        def arc(a, count):
            return sum(Q((-1)**k, (2*k + 1)*a**(2*k + 1)) for k in range(count))

        self.assertLess(mast.pi(False), 16*arc(5, 20) - 4*arc(239, 21))
        self.assertGreater(mast.pi(True), 16*arc(5, 21) - 4*arc(239, 20))
        scale = 10**23
        for x in (Q(4), Q(9, 2), Q(350393, 5000), Q(700787, 10000),
                  Q(199, 2), Q(256), Q(14999999, 10000)):
            n = isqrt(x * scale**2 // 1)
            low = exp_series(Q(n+1, 16*scale), 45)
            high = exp_series(Q(n, 16*scale), 46)
            a, b = mast.knockdown(x, False), mast.knockdown(x, True)
            self.assertLess(a, (99 + 901*low)/1000)
            self.assertGreater(b, (99 + 901*high)/1000)
            self.assertLessEqual(b-a, Q(2, 10**9))

    def test_integer_counterexamples(self):
        first = dict(kink=48870, shell=1432, column=4078, brazier=3535)
        for name, m, axis in mast.examples():
            result = mast.Envelope.solve(m)
            self.assertEqual(result.mode, name)
            self.assertLess(result.high["column"], result.low["euler_N"])
            self.assertLess(result.high["shell_MPa"], result.low["classical_MPa"])
            self.assertLess(first[name]-1, result.low[name])
            self.assertLess(result.high[name], first[name])
            self.assertLess(first[name], result.low["euler_N"])
            self.assertEqual((STUDY / "certificates" / (name+".cert")).read_bytes(),
                             mast.certificate(m, axis))
            with self.assertRaisesRegex(ValueError, "load reaches"):
                mast.certificate(replace(m, load=first[name]), axis)

    def test_no_inference_across_intervening_mode(self):
        _, base, axis = list(mast.examples())[-1]
        m = replace(base, length=Q(180233, 200))
        modes = [mast.Envelope.solve(m.at(axis, Q(x, 10**6))).mode
                 for x in (1339400, 1339425, 1339500)]
        self.assertEqual(modes, ["column", "shell", "brazier"])
        with self.assertRaisesRegex(ValueError, "intervene"):
            mast.certificate(m, axis)

    def test_tie_is_not_a_winner(self):
        _, m, _ = list(mast.examples())[1]
        # Force an enclosure overlap at the kink/shell boundary.
        low = mast.Envelope.solve(m).low["shell_MPa"]
        near = replace(m, tau_y=low * (m.phi+m.gamma_y))
        with self.assertRaisesRegex(ValueError, "dominance"):
            mast.Envelope.solve(near)

    def test_geometry_boundary_and_exact_socket_fit(self):
        _, m, _ = next(mast.examples())
        r = m.radius + m.wall/2
        for b in (6*r + Q(1, 100), 6*r, 6*r - Q(1, 100)):
            h = b/4 + r/2
            trial = replace(m, bar=b, setback=h, collar=h+r)
            if b > 6*r:
                margins = trial.clearance()
                self.assertEqual(margins["socket_mm"], 0)
                self.assertEqual(margins["socket_travel_mm2"], 2*h*h)
                self.assertEqual(margins["packing_slack_mm"], Q(1, 100))
            else:
                with self.assertRaises(ValueError):
                    trial.clearance()

    def test_path_sign_errors(self):
        for i in range(3):
            for j in range(3):
                if i == j:
                    continue
                c = [list(row) for row in fold.C]
                c[i][j] *= -1
                with patch.object(fold, "C", c), self.assertRaises(ValueError):
                    fold.verify_fold()

    def test_domains_and_export(self):
        _, m, _ = next(mast.examples())
        for changes in (dict(radius=True), dict(wall=0), dict(phi="0"), dict(offset=-1),
                        dict(shear=0), dict(gamma_y=0), dict(poisson=Q(1, 2)),
                        dict(wall=Q(1, 150)), dict(axial=720)):
            with self.assertRaises(ValueError):
                mast.certificate(replace(m, **changes), "none")
        trial = replace(m, radius=11, wall=Q(1, 3), offset=Q(1, 3), phi=0)
        blob = mast.certificate(trial, "none")
        header = blob.partition(b"quartics ")[0]
        self.assertEqual((trial, "none"), mast.parse(header, inputs_only=True))
        mast.check(blob)
        with self.assertRaises(ValueError):
            mast.check(blob + b"\n")

    def test_no_inexact_literals_or_removable_guards(self):
        for path in (*STUDY.glob("*.py"), Path(__file__)):
            for node in ast.walk(ast.parse(path.read_bytes())):
                self.assertNotIsInstance(node, ast.Assert)
                if isinstance(node, ast.Constant):
                    self.assertNotIsInstance(node.value, float)


if __name__ == "__main__":
    unittest.main()
