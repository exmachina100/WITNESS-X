import json
import struct
import sys
import unittest
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import oriented_space_reference as ref  # noqa: E402

FOLDER = ROOT / "docs/evidence/oriented-space-dump-v1"


def fresh(name, k=0):
    return json.loads((FOLDER / f"{name}.json").read_text())[k]


def value(h):
    return struct.unpack(">d", bytes.fromhex(h))[0]


def moved(x, by):
    return struct.pack(">d", value(x) + by).hex()


class OrientedSpace(unittest.TestCase):
    def setUp(self):
        ref.base.LIMIT = 400

    def test_retained_report(self):
        names = ["arc", "breached", "corners", "hidden", "permuted", "random", "singular", "tangent", "wall"]
        self.assertEqual(sorted(p.stem for p in FOLDER.iterdir()), names)
        r = json.loads((ROOT / "docs/evidence/oriented-space-reference-v1.json").read_text())
        self.assertTrue(r["ok"])
        verdicts = [c["verdict"] for c in r["cases"]]
        count = {v: verdicts.count(v) for v in set(verdicts)}
        self.assertEqual(count, {"clear": 18, "breach": 15, "unresolved": 3, "singular": 1})
        # Clear volumes whose axis-aligned box is not.
        self.assertEqual(sum(c["verdict"] == "clear" and c["world_box_near"] for c in r["cases"]), 5)
        self.assertEqual(sum(not c["rational_lengths"] for c in r["cases"]), 4)

    def test_inverse_lengths_are_enclosed(self):
        self.assertEqual(ref.inverse_length([F(3), F(4), F(0)]), (F(1, 5), True))
        for a in ([1, 1, 0], [F(1, 10**80), 0, F(1, 10**80)], [10**90, 2, 3]):
            r, exact = ref.inverse_length([F(x) for x in a])
            self.assertFalse(exact)
            q = sum(F(x) ** 2 for x in a)
            tiny = F(1, 2**200)
            self.assertTrue(r * r * q <= 1 <= (r * (1 + tiny)) ** 2 * q)

    def test_an_altered_frame_is_detected(self):
        case = fresh("wall")
        self.assertTrue(ref.audit(case)["ok"])
        case["axes"][0] = moved(case["axes"][0], 1e-15 * 4)
        self.assertEqual(ref.audit(case)["frame"], False)
        # Another exact frame: the turn of (4, 3).
        case = fresh("wall")
        case["axes"][:6] = [struct.pack(">d", x).hex() for x in (4.0, 3.0, 0.0, -3.0, 4.0, 0.0)]
        r = ref.audit(case)
        self.assertTrue(r["frame"])
        self.assertFalse(r["ok"])

    def test_a_moved_volume_is_detected(self):
        case = fresh("corners", 4)
        case["center"][2] = moved(case["center"][2], 1e-6)
        self.assertFalse(ref.audit(case)["lower_proved"])
        case = fresh("corners", 4)
        # The second axis is level, so its extent does not matter here.
        case["half"][1] = moved(case["half"][1], 1e-6)
        self.assertTrue(ref.audit(case)["lower_proved"])
        case["half"][0] = moved(case["half"][0], 1e-6)
        self.assertFalse(ref.audit(case)["lower_proved"])

    def test_irrational_large_inside_signed_upper(self):
        enc = lambda x: struct.pack(">d", x).hex()
        h = 2.**300
        upper = -2.**79
        for tilt in (2.**-150, 2.**-180):
            axes = [1., tilt, 0., -tilt, 1., 0., 0., 0., 1.]
            case = {
                "name": "large exact orthogonal frame, fabricated upper",
                "verdict": "breach", "center": [enc(0.)] * 3,
                "half": [enc(h)] * 3, "axes": list(map(enc, axes)),
                "surface": {"pu": 1, "pv": 1,
                            "ku": list(map(enc, [0., 0., 1., 1.])),
                            "kv": list(map(enc, [0., 0., 1., 1.])),
                            "poles": list(map(enc, [h,0,0,h,1,0,h,0,1,h,1,1])),
                            "weights": [enc(1.)] * 4},
                "required": [enc(0.)], "lower": [enc(-2*h)], "margin": [enc(-2*h)],
                "cells": 1, "nearest": {"span": [0, 0],
                    "fraction": [enc(0.), enc(0.)], "upper": [enc(upper)]},
            }
            # Independently, the closest inner face is at signed distance
            # h/sqrt(1+tilt^2)-h > -1mm. Compare exact squares, no sqrt.
            self.assertTrue(F(h)**2 > (F(h)-1)**2 * (1+F(tilt)**2))
            result = ref.audit(case)
            self.assertTrue(result["frame"])
            self.assertFalse(result["upper_reached"])
            self.assertFalse(result["ok"])

    def test_exactly_outside_cannot_become_breach_in_contracted_frame(self):
        enc = lambda x: struct.pack(">d", x).hex()
        h, y, dy, tilt = 2.**300, 2.**150, 2.**100, 2.**-150
        case = {
            "name": "entire surface truly outside, fabricated breach",
            "verdict": "breach", "center": [enc(0.)] * 3, "half": [enc(h)] * 3,
            "axes": list(map(enc, [1., tilt, 0., -tilt, 1., 0., 0., 0., 1.])),
            "surface": {"pu": 1, "pv": 1,
                        "ku": list(map(enc, [0., 0., 1., 1.])),
                        "kv": list(map(enc, [0., 0., 1., 1.])),
                        "poles": list(map(enc, [h,y,0,h,y+dy,0,h,y,1,h,y+dy,1])),
                        "weights": [enc(1.)] * 4},
            "required": [enc(0.)], "lower": [enc(-2*h)], "margin": [enc(-2*h)],
            "cells": 1, "nearest": {"span": [0, 0], "fraction": [enc(0.), enc(0.)],
                                   "upper": [enc(-2.**79)]},
        }
        # The projection numerator is H+1 at the nearest surface corner
        # and increases with y. The whole surface is outside the true box.
        self.assertGreater((F(h)+1)**2, F(h)**2 * (1+F(tilt)**2))
        result = ref.audit(case)
        self.assertTrue(result["frame"])
        self.assertFalse(result["upper_reached"])
        self.assertFalse(result["ok"])

    def test_unadmitted_axis_component_scale(self):
        enc = lambda x: struct.pack(">d", x).hex()
        for scale in (2.**400, 2.**-400):
            case = fresh("wall")
            case["axes"] = [enc(value(x)*scale) for x in case["axes"]]
            result = ref.audit(case)
            self.assertFalse(result["frame"])
            self.assertFalse(result["ok"])

    def test_invalid_source_witness_span_and_fraction(self):
        enc = lambda x: struct.pack(">d", x).hex()
        for span, fraction in (([0, 0], [2., 0.]), ([-1, 0], [0., 0.])):
            case = fresh("wall")
            case["nearest"]["span"] = span
            case["nearest"]["fraction"] = [enc(x) for x in fraction]
            case["nearest"]["upper"] = [enc(1e6)]
            result = ref.audit(case)
            self.assertFalse(result["upper_reached"])
            self.assertFalse(result["ok"])

    def test_invalid_stored_source_shape(self):
        case = fresh("wall")
        # The dump describes exact stored native poles. An extra unused
        # control has no admitted corresponding surface.
        case["surface"]["poles"] += case["surface"]["poles"][:3]
        self.assertFalse(ref.audit(case)["ok"])

    def test_false_bounds_and_verdicts_are_detected(self):
        case = fresh("wall")
        case["lower"][0] = moved(case["lower"][0], 1e-9)
        self.assertFalse(ref.audit(case)["lower_proved"])
        case = fresh("hidden")
        case["nearest"]["upper"][0] = moved(case["nearest"]["upper"][0], -1e-6)
        self.assertFalse(ref.audit(case)["upper_reached"])
        for name, k in [("tangent", 0), ("hidden", 0), ("singular", 0)]:
            case = fresh(name, k)
            case["verdict"] = "clear"
            self.assertFalse(ref.audit(case)["verdict_follows"])


if __name__ == "__main__":
    unittest.main()
