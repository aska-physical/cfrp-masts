"""What the buckling load and the EI-per-kilogram figure are actually due to (standard library)."""

from __future__ import annotations

import math
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import verify


def boom(modulus_GPa: float, density: float) -> dict[str, float]:
    return verify.evaluate_incentre_mast(5.0, 0.25, 0.025, modulus_GPa, density, 0.0, 0.80, True, 5.0, 50.0, cells_across=2)


def octet(modulus_GPa: float, density: float) -> dict[str, float]:
    return verify.evaluate_metal_octet_mast(5.0, 0.25, 0.025, modulus_GPa, density, 0.0, 5.0, 50.0)


class TestAttribution(unittest.TestCase):
    def test_global_buckling_is_engesser_not_haringx(self) -> None:
        # Shear made as soft as the column (GA = P_E), where the formulas are 24% apart.
        old = verify.HOMOGENISED_G
        try:
            verify.HOMOGENISED_G = old * 0.0016087913771
            soft = boom(562.4, 1800.0)
        finally:
            verify.HOMOGENISED_G = old
        euler_kN = math.pi**2 * soft["EI_Nm2"] / (4.0 * 5.0**2) * 1e-3
        self.assertAlmostEqual(soft["GA_N"] * 1e-3 / euler_kN, 1.0, places=5)
        self.assertAlmostEqual(soft["global_buckling_kN"] / euler_kN, 0.5, places=4)
        ga_kN = soft["GA_N"] * 1e-3
        haringx_kN = ga_kN / 2.0 * (math.sqrt(1.0 + 4.0 * euler_kN / ga_kN) - 1.0)
        self.assertGreater(haringx_kN / soft["global_buckling_kN"], 1.2)

    def test_choice_of_formula_does_not_move_the_benchmarks(self) -> None:
        cert = verify.run_verification()
        for mast, span in (
            (cert["space_boom_5m_benchmark"]["k13d2u_snap_locked_boom"], 5.0),
            (cert["telecom_mast_15m_t1100g"], 15.0),
        ):
            euler, ga = math.pi**2 * mast["EI_Nm2"] / (4.0 * span**2), mast["GA_N"]
            engesser = euler / (1.0 + euler / ga)
            haringx = ga / 2.0 * (math.sqrt(1.0 + 4.0 * euler / ga) - 1.0)
            self.assertAlmostEqual(engesser * 1e-3, mast["global_buckling_kN"], places=3)
            self.assertTrue(0.0 < haringx / engesser - 1.0 < 3e-6)

    def test_specific_stiffness_gain_is_the_material(self) -> None:
        def per_kg(mast: dict[str, float]) -> float:
            return mast["EI_Nm2"] / mast["structural_mass_kg"]

        carbon, titanium = (562.4, 1800.0), (113.8, 4430.0)
        material = carbon[0] / carbon[1] / (titanium[0] / titanium[1])
        self.assertAlmostEqual(material, 12.163, places=3)
        self.assertAlmostEqual(per_kg(boom(*carbon)) / per_kg(octet(*titanium)), 12.28, places=2)
        for metal_or_carbon in (carbon, titanium):
            self.assertAlmostEqual(per_kg(boom(*metal_or_carbon)) / per_kg(octet(*metal_or_carbon)), 1.009, places=3)

    def test_laminate_inputs_follow_from_the_makers_fiber_values(self) -> None:
        # 60% fiber: 935 GPa and 2,200 kg/m3 (maker); epoxy taken as 3.5 GPa and 1,200 kg/m3.
        mast = verify.run_verification()["space_boom_5m_benchmark"]["k13d2u_snap_locked_boom"]
        modulus = mast["EI_homogenised_Nm2"] * 12.0 / (verify.HOMOGENISED_E * 0.025 * 0.25**4) * 1e-9
        bars_m3 = 0.025 * 0.25**2 * 5.0 * verify.evaluate_finite_section(2)["mass_over_nominal"]
        self.assertAlmostEqual(modulus, 0.6 * 935.0 + 0.4 * 3.5, places=2)
        self.assertAlmostEqual(mast["structural_mass_kg"] / bars_m3, 0.6 * 2200.0 + 0.4 * 1200.0, delta=0.2)
        # Dry fiber would be 16.5x titanium, so 12.16x belongs to the laminate, not to the fiber.
        self.assertGreater(935.0 / 2200.0 / (modulus / 1800.0), 1.3)

    def test_documents_name_the_formula_and_the_laminate(self) -> None:
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        self.assertNotIn("Haringx", readme)
        self.assertIn("Engesser", readme)
        gain_lines = [line for line in readme.splitlines() if "12.28x" in line]
        self.assertTrue(gain_lines)
        for line in gain_lines:
            self.assertIn("the carbon laminate alone gives 12.16x", line)
        handoff = (ROOT / "HANDOFF.md").read_text(encoding="utf-8")
        self.assertNotIn("Haringx shear", handoff)
        self.assertIn("Engesser shear-buckling checker", handoff)


if __name__ == "__main__":
    unittest.main()
