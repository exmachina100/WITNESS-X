import json
import struct
import sys
import unittest
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import support_error_reference as ref  # noqa: E402

FOLDER = ROOT / "docs/evidence/support-error-dump-v1"


def fresh(file, k=0):
    return json.loads((FOLDER / f"{file}.json").read_text())[k]


def value(h):
    return struct.unpack(">d", bytes.fromhex(h))[0]


def scaled(x, by):
    return struct.pack(">d", value(x) * by).hex()


class SupportError(unittest.TestCase):
    def test_retained_report(self):
        names = ["elevated", "extreme", "identical", "inner", "insertion", "open", "random", "rational"]
        names += ["refinement", "translated"]
        self.assertEqual(sorted(p.stem for p in FOLDER.iterdir()), names)
        r = json.loads((ROOT / "docs/evidence/support-error-reference-v1.json").read_text())
        self.assertTrue(r["ok"])
        verdicts = [c["verdict"] for c in r["cases"]]
        count = {v: verdicts.count(v) for v in set(verdicts)}
        self.assertEqual(count, {"certified": 14, "exceeded": 8, "unresolved": 2})

    def test_exact_tools_against_known_values(self):
        case = fresh("insertion")
        a, b = ref.load(case["first"]), ref.load(case["second"])
        self.assertEqual(ref.point(a, F(4), F(1, 2)), [1, 5, 0])
        self.assertEqual(ref.patch(a, [F(2), F(4)], [F(0), F(1)])[0][1], [F(3, 4), 0, 0, F(3, 4)])
        self.assertEqual([ref.gap(a, b, F(u, 7), F(1, 3)) for u in (15, 28, 31, 42)], [0] * 4)
        # (1-t)^2, 2t(1-t), t^2 from the product of two linear polynomials.
        self.assertEqual(ref.product([[F(1), F(0)]], [[F(0), F(1)]]), [[0, F(1, 2), 0]])

    def test_every_lowered_cell_bound_is_detected(self):
        for file, k in [("inner", 0), ("rational", 0), ("refinement", 0), ("extreme", 1)]:
            for i in range(len(fresh(file, k)["cells"])):
                case = fresh(file, k)
                case["cells"][i]["upper"][0] = scaled(case["cells"][i]["upper"][0], 0.5)
                self.assertFalse(ref.audit(case)["bounds_proved"])
        # By 2e-14 of its size.
        case = fresh("translated")
        for c in case["cells"]:
            c["upper"][0] = scaled(c["upper"][0], 1 - 2e-14)
        self.assertFalse(ref.audit(case)["bounds_proved"])
        # The bound of the whole is below one of its cells.
        case = fresh("rational")
        case["upper"][0] = scaled(case["upper"][0], 0.999)
        self.assertFalse(ref.audit(case)["bounds_proved"])

    def test_a_raised_denominator_or_witness_is_detected(self):
        case = fresh("random")
        case["cells"][0]["denominator"][0] = scaled(case["cells"][0]["denominator"][0], 16)
        self.assertFalse(ref.audit(case)["bounds_proved"])
        case = fresh("inner", 1)
        case["witness"]["lower"][0] = scaled(case["witness"]["lower"][0], 1 + 1e-13)
        self.assertFalse(ref.audit(case)["witness_proved"])
        case = fresh("inner", 1)
        case["witness"]["fraction"][0] = scaled(case["witness"]["fraction"][0], 0.5)
        self.assertFalse(ref.audit(case)["witness_proved"])

    def test_a_missing_or_repeated_cell_is_detected(self):
        for change in (lambda c: c.pop(), lambda c: c.append(c[0]), lambda c: c.__setitem__(0, c[1])):
            case = fresh("random")
            change(case["cells"])
            self.assertFalse(ref.audit(case)["covered"])

    def test_another_support_is_detected(self):
        for key, k in (("poles", 3), ("weights", 4)):
            case = fresh("insertion")
            case["second"][key][k] = scaled(case["second"][key][k], 1 - 1e-15)
            self.assertFalse(ref.audit(case)["ok"])
        case = fresh("insertion")
        case["second"]["ku"][-2:] = [scaled(x, 1.5) for x in case["second"]["ku"][-2:]]
        self.assertFalse(ref.audit(case)["ok"])

    def test_a_false_verdict_is_detected(self):
        for file, k in [("inner", 1), ("inner", 2), ("insertion", 1)]:
            case = fresh(file, k)
            case["verdict"] = "certified"
            self.assertFalse(ref.audit(case)["verdict_follows"])
        case = fresh("inner", 2)
        case["verdict"] = "exceeded"
        self.assertFalse(ref.audit(case)["verdict_follows"])


if __name__ == "__main__":
    unittest.main()
