"""Inventory and disposition guards for the expanded frozen suite."""
import copy
import json
from pathlib import Path
import sys
import unittest
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
from wx_k100_frozen_operation_suite_v2 import aggregate_reports

def original():
    return json.loads((ROOT / "docs/evidence/frozen-expanded-operation-suite-rail-current.json").read_text())

def supplemental():
    # Minimal synthetic report metadata for unit tests, not provider evidence.
    cases = [
        ("G20-ellipse", "prism", "accepted", "accepted", True),
        ("G20-rounded", "prism", "accepted", "accepted", True),
        ("G18-origin", "difference", "accepted", "accepted", True),
        ("G18-shifted", "difference", "accepted", "accepted", True),
        ("G18-offset-refused", "difference", "refused-axis-mismatch", "accepted", False),
        ("G20-zero-refused", "prism", "refused-invalid-input", "refused", False),
    ]
    return dict(schema="WX-G46-prism-cylinder-difference-v1", occt_version="7.8.1.1",
                matched_passed=4, failures=[], results=[dict(id=i, operation=o,
                native_status=n, occt_status=c, matched=m) for i,o,n,c,m in cases])

class FrozenExpandedSuite(unittest.TestCase):
    def test_current_original_and_supplemental_counts(self):
        self.assertEqual(aggregate_reports(original(), supplemental()), (16, 3))

    def test_stale_original_expected_rail_refusal_no_longer_passes(self):
        a = original()
        a["cases"][-1].update(native="refused", occt="accepted_comparable", matched_pass=False)
        a.update(matched_operations_passed=11, measured_nonmatched_cases=2)
        with self.assertRaises(ValueError):
            aggregate_reports(a, supplemental())

    def test_duplicate_missing_unexpected_wrong_disposition_counts_or_provider_failure(self):
        for group, mutator in [
            ("original", lambda a: a["cases"].append(copy.deepcopy(a["cases"][0]))),
            ("original", lambda a: a["cases"].pop()),
            ("original", lambda a: a["cases"][0].update(id="unknown")),
            ("original", lambda a: a["cases"][9].update(native="accepted", matched_pass=True)),
            ("original", lambda a: a.update(matched_operations_passed=11)),
            ("supplemental", lambda b: b["results"].append(copy.deepcopy(b["results"][0]))),
            ("supplemental", lambda b: b["results"].pop()),
            ("supplemental", lambda b: b["results"][0].update(id="unknown")),
            ("supplemental", lambda b: b["results"][-1].update(occt_status="accepted")),
            ("supplemental", lambda b: b["results"][0].update(matched=1)),
            ("supplemental", lambda b: b.update(matched_passed=3)),
            ("supplemental", lambda b: b["failures"].append({"id": "G20-ellipse"})),
            ("supplemental", lambda b: b.update(occt_version="other")),
        ]:
            with self.subTest(group=group, mutator=mutator):
                a,b=original(),supplemental()
                mutator(a if group=="original" else b)
                with self.assertRaises(ValueError):
                    aggregate_reports(a,b)

if __name__ == "__main__":
    unittest.main()
