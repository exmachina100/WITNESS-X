"""Checks of the independent trim reference tool itself."""
import importlib.util
import json
import math
import subprocess
import sys
import unittest
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TOOL = ROOT / "tools" / "curved_trim_transition_reference.py"
DUMPS = ROOT / "docs" / "evidence" / "curved-trim-correspondence-dump-v2"
spec = importlib.util.spec_from_file_location("trim_reference", TOOL)
ref = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ref)


class Angle(unittest.TestCase):
    def test_known_angles_are_bounded_from_above(self):
        self.assertEqual(ref.angle_upper_deg([F(1), 0, 0], [F(3), 0, 0]), 0)
        # tan(45) = 1 bounds 45 degrees by 180 / pi.
        x = ref.angle_upper_deg([F(1), 0, 0], [F(1), F(1), 0])
        self.assertTrue(45 < x < F(573, 10))
        self.assertEqual(ref.angle_upper_deg([F(1), 0, 0], [0, F(1), 0]), 90)
        # Unoriented tangent planes: antiparallel normals agree.
        self.assertEqual(ref.angle_upper_deg([F(1), 0, 0], [F(-2), 0, 0]), 0)

    def test_sine_is_not_an_upper_bound_near_the_gate(self):
        # Rational rotation just above 0.1 degree: tan(t/2) = h.
        h = F(math.tan(math.radians(0.1) / 2)) * (1 + F(1, 10**7))
        c, s = (1 - h * h) / (1 + h * h), 2 * h / (1 + h * h)
        sine_deg = float(s) * 180 / math.pi
        self.assertLess(sine_deg, 0.1)
        upper = ref.angle_upper_deg([F(1), 0, 0], [c, s, 0])
        self.assertGreater(upper, F(1, 10))
        self.assertLess(upper, F(1000003, 10**7))

    def test_tiny_angle_is_not_rounded_away(self):
        x = ref.angle_upper_deg([F(1), 0, 0], [F(1), F(1, 10**30), 0])
        self.assertGreaterEqual(x * ref.PI_LOWER, 180 * F(1, 10**30))


class Arithmetic(unittest.TestCase):
    def test_root_encloses(self):
        for x in [F(0), F(4), F(2), F(1, 3), F(10**40 + 1), F(1, 10**40)]:
            lo, hi = ref.root(x)
            self.assertTrue(lo * lo <= x <= hi * hi and hi - lo <= F(1, ref.SCALE))

    def test_basis_partition_and_derivatives(self):
        k = [F(0)] * 3 + [F(1, 3)] + [F(1)] * 3
        for t in [F(0), F(1, 7), F(1, 3), F(1)]:
            self.assertEqual(sum(ref.basis(2, k, t, 0).values()), 1)
            self.assertEqual(sum(ref.basis(2, k, t, 1).values()), 0)
        # f(t) = t has Greville coefficients and derivative one.
        g = [(k[i + 1] + k[i + 2]) / 2 for i in range(4)]
        for t in [F(1, 5), F(4, 5)]:
            self.assertEqual(sum(c * g[i] for i, c in ref.basis(2, k, t, 0).items()), t)
            self.assertEqual(sum(c * g[i] for i, c in ref.basis(2, k, t, 1).items()), 1)

    def test_printed_values_round_up(self):
        for x in [F(1, 3), F(2, 3), F(1, 10), F(10**20 + 1, 3)]:
            self.assertGreaterEqual(F(ref.up(x)), x)


class Retained(unittest.TestCase):
    def test_retained_dumps_reproduce_the_report(self):
        dumps = sorted(str(p) for p in DUMPS.glob("*.json"))
        self.assertGreaterEqual(len(dumps), 4)
        r = subprocess.run(
            [sys.executable, str(TOOL), "--points", "16", *dumps], capture_output=True, text=True
        )
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertTrue(json.loads(r.stdout)["ok"])

    def test_a_wrong_map_in_a_dump_is_detected(self):
        case = json.loads((DUMPS / "plane.json").read_text())[0]
        e = case["edges"][0]
        e["phi_weights"][1] = e["phi_weights"][0]
        ref.load(case["surface"])
        ref.load(e["support"])
        out = ref.audit(case, e, 8)
        self.assertFalse(out["bounds_dominate"])
        self.assertGreater(float(out["position_upper_mm"]), 1.0)


if __name__ == "__main__":
    unittest.main()
