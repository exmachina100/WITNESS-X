"""B39 independent harness provenance and fail-closed report parser."""
import importlib.util
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("wxpanel_stability", ROOT / "tools/wxpanel_stability.py")
STABILITY = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(STABILITY)


class StabilityContract(unittest.TestCase):
    def test_consumes_byte_exact_frozen_geometry_prefix(self):
        generated, digest, body = STABILITY.harness(ROOT)
        source = (ROOT / "examples/wx_k100_panel_fixture_matrix.rs").read_bytes()
        prefix = source.partition(b"\nfn main()")[0]
        self.assertTrue(generated.startswith(prefix))
        self.assertEqual(digest, STABILITY.FROZEN_HASH)
        self.assertEqual(body, STABILITY.sha((ROOT / "tools/wxpanel_stability_body.rs").read_bytes()))
        self.assertIn(b"fn stability_frozen_ribbon_face()", generated)

    def test_missing_nonfinite_duplicate_and_wrong_disposition_fail(self):
        empty = STABILITY.parse("", 0)
        self.assertFalse(empty["passed"])
        self.assertTrue(all(c["result"]["observed"] == "not_measured" for c in empty["cases"]))
        self.assertEqual(STABILITY.metric_record("mm", "inf", "1e-7"), {"unit": "mm", "value": None, "limit": 1e-7, "pass": False})
        row = "ROW\tWXPANEL-V1-N001\trigid\trefuse\taccept\ttrue\t1\t0\t0"
        result = STABILITY.parse(row, 0)
        self.assertFalse(result["passed"])
        actual = next(c for c in result["cases"] if c["fixture_id"] == "WXPANEL-V1-N001" and c["variant"] == "rigid")
        self.assertEqual(actual["result"]["observed"], "accept")
        self.assertFalse(actual["pass"])
        with self.assertRaises(ValueError):
            STABILITY.parse(row + "\n" + row, 0)


if __name__ == "__main__":
    unittest.main()
