import copy
import json
import unittest
from unittest.mock import patch
import tempfile
import shutil
import subprocess
import sys
from pathlib import Path
from verify_archives import (DEFAULT_EVIDENCE, HERE, FRESH_GUARD, build_matrix, final_json,
                             load_archives, number)


class ArchiveVerifierTests(unittest.TestCase):
    def setUp(self):
        p = json.loads((DEFAULT_EVIDENCE / "provenance.json").read_text())
        self.groups = {k: final_json((DEFAULT_EVIDENCE / v["stock_raw_log"]).read_text())
                       for k, v in p["groups"].items()}

    def test_pinned_matrix(self):
        self.assertEqual(load_archives(DEFAULT_EVIDENCE),
                         json.loads((DEFAULT_EVIDENCE / "matrix.json").read_text()))

    def test_no_fabricated_stock_pass(self):
        groups = copy.deepcopy(self.groups)
        groups["map_int006"]["reports"][0]["status"] = "pass"
        with self.assertRaises(ValueError):
            build_matrix(groups)

    def test_no_hiding_stock_nonmatch(self):
        groups = copy.deepcopy(self.groups)
        groups["int003_005"]["reports"][1]["mismatched_samples"] = 0
        with self.assertRaises(ValueError):
            build_matrix(groups)

    def test_unchanged_exact_order_criterion(self):
        groups = copy.deepcopy(self.groups)
        groups["eval_refine"]["eval"]["exact_requested_order_mismatches"] = 0
        with self.assertRaises(ValueError):
            build_matrix(groups)

    def test_no_relaxing_tolerances(self):
        groups = copy.deepcopy(self.groups)
        groups["int001_002"]["limits"]["line_and_graph_bracket_width"] = 1e-6
        with self.assertRaises(ValueError):
            build_matrix(groups)

    def test_no_missing_geometry(self):
        groups = copy.deepcopy(self.groups)
        groups["trace_seed_loop"]["reports"][2]["actual_paired_uv_stations"] = 39519
        with self.assertRaises(ValueError):
            build_matrix(groups)

    def test_no_score_or_speed_claim(self):
        for field, value in (("formal_score", 99), ("timing_comparable", True)):
            groups = copy.deepcopy(self.groups)
            groups["int001_002"][field] = value
            with self.assertRaises(ValueError):
                build_matrix(groups)

    def test_reject_nonfinite_or_negative(self):
        for value in (-1, float("nan"), float("inf"), True):
            with self.assertRaises(ValueError):
                number(value)

    def test_parse_complete_records_only(self):
        self.assertEqual(final_json('{"progress":1}\n{"result":2}\n'), {"result": 2})
        with self.assertRaises(ValueError):
            final_json('{"progress":1}\n{"incomplete":')

    def test_duplicate_raw_json_field_rejected(self):
        with self.assertRaises(ValueError):
            final_json('{"status":"pass","status":"fail"}')

    def test_duplicate_raw_fixture_id_rejected(self):
        groups = copy.deepcopy(self.groups)
        groups["int003_005"]["reports"].append(copy.deepcopy(groups["int003_005"]["reports"][0]))
        with self.assertRaises(ValueError):
            build_matrix(groups)

    def test_curve_side_independent_bracket_width(self):
        groups = copy.deepcopy(self.groups)
        groups["int001_002"]["metrics"]["edge_curve_width"] = 1.1e-10
        with self.assertRaises(ValueError):
            build_matrix(groups)

    def test_pin_exact_source_roster_and_tree(self):
        for mutation in ("wrong_tree", "wrong_path"):
            with tempfile.TemporaryDirectory() as td:
                dst = Path(td) / "evidence"
                shutil.copytree(DEFAULT_EVIDENCE, dst)
                p = dst / "provenance.json"
                data = json.loads(p.read_text())
                if mutation == "wrong_tree":
                    data["native_source_tree"] = "0" * 40
                else:
                    del data["inputs"]["examples/wx_k100_surface_plane.rs"]
                    data["inputs"]["examples/not_original_fixture.rs"] = "1" * 40
                p.write_text(json.dumps(data))
                with self.subTest(mutation=mutation), self.assertRaises(ValueError):
                    load_archives(dst)

    def test_package_pin_rejects_wrong_installed_version(self):
        with patch("importlib.metadata.version", return_value="wrong-package"):
            with self.assertRaisesRegex(RuntimeError, "requires cadquery-ocp"):
                exec(compile(FRESH_GUARD, "fresh-guard", "exec"), {})

    def test_no_assert_disabled_fresh_scripts(self):
        p = json.loads((DEFAULT_EVIDENCE / "provenance.json").read_text())
        for entry in p["groups"].values():
            result = subprocess.run([sys.executable, "-O", "-B", str(HERE / entry["script"])],
                                    capture_output=True, text=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("requires enabled Python assertions", result.stderr)

    def test_cli_requires_original_source_verification(self):
        result = subprocess.run([sys.executable, "-B", str(HERE / "verify_archives.py")],
                                capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("--source-root", result.stderr)


if __name__ == "__main__":
    unittest.main()
