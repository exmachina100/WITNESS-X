import json
import struct
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import negative_space_reference as ref  # noqa: E402

FOLDER = ROOT / "docs/evidence/negative-space-dump-v1"


def fresh(name, k=0):
    return json.loads((FOLDER / f"{name}.json").read_text())[k]


def value(h):
    return struct.unpack(">d", bytes.fromhex(h))[0]


def moved(case, key, by):
    case[key][0] = struct.pack(">d", value(case[key][0]) + by).hex()
    return ref.audit(case)


class NegativeSpace(unittest.TestCase):
    def test_retained_report(self):
        names = ["between_stations", "breached", "oblique", "planar", "rational", "singular", "spline", "tangent"]
        self.assertEqual(sorted(p.stem for p in FOLDER.iterdir()), names)
        r = json.loads((ROOT / "docs/evidence/negative-space-reference-v1.json").read_text())
        self.assertTrue(r["ok"])
        verdicts = [c["verdict"] for c in r["cases"]]
        count = {v: verdicts.count(v) for v in set(verdicts)}
        self.assertEqual(count, {"clear": 8, "breach": 7, "unresolved": 4, "singular": 1})
        # What 81 stations would have missed.
        missed = [c["case"] for c in r["cases"] if c["verdict"] == "breach" and not c["near_of_81_stations"]]
        self.assertEqual(missed, ["hidden breach", "needle", "arc"])

    def test_a_bound_that_is_too_large_is_detected(self):
        for name, k in [("planar", 0), ("rational", 2), ("between_stations", 1), ("tangent", 3)]:
            self.assertTrue(ref.audit(fresh(name, k))["ok"])
        ref.LIMIT = 400
        self.assertFalse(moved(fresh("planar"), "lower", 1e-9)["lower_proved"])
        self.assertFalse(moved(fresh("between_stations", 1), "lower", 1e-6)["lower_proved"])

    def test_false_verdicts_are_detected(self):
        case = fresh("between_stations")
        case["verdict"] = "clear"
        self.assertFalse(ref.audit(case)["ok"])
        case = fresh("singular")
        case["verdict"] = "clear"
        self.assertFalse(ref.audit(case)["ok"])
        case = fresh("tangent")
        case["verdict"] = "clear"
        self.assertFalse(ref.audit(case)["ok"])
        # Another point than the one that was named.
        case = fresh("between_stations")
        case["nearest"]["span"] = [0, 0]
        self.assertFalse(ref.audit(case)["upper_reached"])

    def test_a_moved_volume_is_detected(self):
        case = fresh("planar")
        case["box"][5] = struct.pack(">d", value(case["box"][5]) + 1e-6).hex()
        ref.LIMIT = 400
        self.assertFalse(ref.audit(case)["lower_proved"])


if __name__ == "__main__":
    unittest.main()
