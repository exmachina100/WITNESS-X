import json
import math
import struct
import sys
import unittest
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import retained_space_reference as ref  # noqa: E402

FOLDER = ROOT / "docs/evidence/retained-space-dump-v1"


def fresh(name, k=0):
    return json.loads((FOLDER / f"{name}.json").read_text())[k]


def value(h):
    return struct.unpack(">d", bytes.fromhex(h))[0]


def moved(x, by):
    return struct.pack(">d", value(x) + by).hex()


class RetainedSpace(unittest.TestCase):
    def setUp(self):
        ref.LIMIT = 300

    def test_retained_report(self):
        names = ["arcs", "charts", "collapsed", "contact", "curved", "dip", "hole", "notch", "off_trim"]
        self.assertEqual(sorted(p.stem for p in FOLDER.iterdir()), names)
        r = json.loads((ROOT / "docs/evidence/retained-space-reference-v1.json").read_text())
        self.assertTrue(r["ok"])
        verdicts = [c["verdict"] for c in r["cases"]]
        count = {v: verdicts.count(v) for v in set(verdicts)}
        self.assertEqual(count, {"clear": 15, "breach": 20, "unresolved": 4, "singular": 1})
        # Clear faces whose whole support is not.
        self.assertEqual(sum(c["verdict"] == "clear" and c["whole_face_near"] for c in r["cases"]), 13)

    def test_exact_side_of_points(self):
        half, one = F(1, 2), F(1)
        line = lambda a, b: [[F(a[0]), F(a[1]), one], [F(b[0]), F(b[1]), one]]
        corners = [(0, 0), (4, 0), (4, 4), (0, 4)]
        square = [line(a, b) for a, b in zip(corners, corners[1:] + corners[:1])]
        # A rational quarter disc of radius 1 at the origin, moved to (1, 1).
        q = [[one * 2, one, one], [one * 2, one * 2, one], [one * 2, one * 4, one * 2]]
        disc = [q, line((1, 2), (1, 1)), line((1, 1), (2, 1))]
        for p, side in [((half, half), True), ((5, 1), False), ((one + half, one + half), False), ((F(19, 10), F(19, 10)), True), ((1, 3), True)]:
            self.assertEqual(ref.inside([square, disc], [F(x) for x in p]), side)
        # (3/5, 4/5) is on the circle.
        self.assertIsNot(ref.inside([disc], [F(8, 5), F(9, 5)]), True)

    def test_a_restored_region_is_detected(self):
        # The off-trim part is given back: move the cut at x = 50 mm.
        case = fresh("off_trim")
        for c in case["loops"][0]:
            for k in (0, 2):
                if value(c["poles"][k]) == 2.0:
                    c["poles"][k] = moved(c["poles"][k], 0.01)
        self.assertFalse(ref.audit(case)["lower_proved"])
        # A hole is filled.
        case = fresh("hole")
        self.assertTrue(ref.audit(case)["ok"])
        case["loops"].pop()
        self.assertFalse(ref.audit(case)["lower_proved"])

    def test_false_bounds_and_witnesses_are_detected(self):
        case = fresh("notch")
        case["lower"][0] = moved(case["lower"][0], 1e-6)
        self.assertFalse(ref.audit(case)["lower_proved"])
        # An off-trim point that is nearer is not a retained breach.
        case = fresh("off_trim", 2)
        self.assertTrue(ref.audit(case)["ok"])
        case["nearest"]["fraction"][0] = struct.pack(">d", 0.75).hex()
        r = ref.audit(case)
        self.assertTrue(r["upper_reached"])
        self.assertFalse(r["witness_retained"])
        self.assertFalse(r["ok"])

    def test_classifier_band_bound_cannot_be_tampered(self):
        case = fresh("off_trim")
        # The exact right trim is u=2 in [-2,6]. A binary64 parameter
        # just beyond it is still in the original 1e-10 boundary band.
        u, v = F(2.0000000004), F(10.25)
        self.assertLess((u - 2) / 8, F(1, 10**10))
        s = ref.base.load(case)
        point = ref.base.point(s, [0, 0], [(u + 2) / 8, (v - 10) * 2])
        distance = max(ref.base.faces(point, point, s))
        bound = 4.999999999
        self.assertLess(distance, F(bound))
        case["lower"] = [struct.pack(">d", bound).hex()]
        margin = math.nextafter(float(F(bound) - ref.base.num(case["required"][0])), -math.inf)
        case["margin"] = [struct.pack(">d", margin).hex()]
        self.assertFalse(ref.audit(case)["lower_proved"])

    def test_horizontal_boundary_is_not_a_strict_witness(self):
        case = fresh("off_trim")
        s = ref.base.load(case)
        loops = [[ref.arc(c) for c in ring] for ring in case["loops"]]
        v = ref.base.num(case["loops"][0][0]["poles"][1])
        uv = [F(0), v]
        self.assertIsNot(ref.inside(loops, uv), True)
        # Exact native span fractions, not a rounded approximation.
        f = [F(1, 4), (v - 10) * 2]
        self.assertTrue(all(F(float(x)) == x for x in f))
        case["nearest"] = {"span": [0, 0],
                           "fraction": [struct.pack(">d", float(x)).hex() for x in f],
                           "upper": [struct.pack(">d", 15.000000001).hex()]}
        report = ref.audit(case)
        self.assertTrue(report["upper_reached"])
        self.assertFalse(report["witness_retained"])

    def test_interior_point_in_band_is_not_a_strict_witness(self):
        case = fresh("off_trim")
        f = 0.5 - 5e-11
        u = -2 + 8 * F(f)
        self.assertLess((2 - u) / 8, F(1, 10**10))
        self.assertGreater(2 - u, 0)
        loops = [[ref.arc(c) for c in ring] for ring in case["loops"]]
        self.assertTrue(ref.inside(loops, [u, F(10.25)]))
        case["nearest"] = {"span": [0, 0],
                           "fraction": [struct.pack(">d", x).hex() for x in (f, 0.5)],
                           "upper": [struct.pack(">d", 5.000000003).hex()]}
        report = ref.audit(case)
        self.assertTrue(report["upper_reached"])
        self.assertFalse(report["witness_retained"])

    def test_false_verdicts_are_detected(self):
        for name, k in [("contact", 0), ("hole", 1), ("collapsed", 0)]:
            case = fresh(name, k)
            case["verdict"] = "clear"
            self.assertFalse(ref.audit(case)["verdict_follows"])


if __name__ == "__main__":
    unittest.main()
