"""Verify exact B35 readback aggregate provenance and unchanged B40 output."""
import json
from pathlib import Path
import sys
import tempfile
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"tools"))
import wx_k100_additive_coverage as additive

class AdditiveAudit(unittest.TestCase):
    def test_original_B40_is_byte_identical_and_unscored(self):
        r=additive.build_report()
        self.assertTrue(r["original_B40_unchanged"]["byte_identical_regeneration"])
        self.assertEqual(r["original_B40_unchanged"]["requirement_provider_records"],32)
        self.assertIsNone(r["official_score"])
        self.assertIsNone(r["rank"])
        self.assertFalse(r["normative_complete"])

    def test_B35_is_actual_aggregate_not_fake_per_case_or_matched_timing(self):
        r=additive.b35_readback()
        self.assertEqual((r["aggregate_observations"],r["reported_files"],r["reported_accepted"],r["reported_original_face_stations"]),(1,10,10,2808))
        self.assertEqual(r["status"],"pass")
        self.assertFalse(r["matched_modeling_operation"])
        self.assertFalse(r["matched_timing"])
        self.assertFalse(r["provenance"]["raw_case_artifact_ingested"])
        self.assertEqual(r["absolute_metrics"]["max_world_gap"]["value"],1.0175362097255202e-15)
        self.assertIsNone(r["absolute_metrics"]["max_analytic_volume_error"]["limit"])
        categories=additive.additional_categories([r])
        self.assertEqual({c["category"] for c in categories},{"Interoperability","Topology","Mathematical accuracy"})

    def test_B39_is_optional_native_only_verified_variant_subset(self):
        default=additive.build_report()
        self.assertEqual(len(default["additional_records"]),1)
        report=additive.build_report(include_stability=True)
        self.assertEqual(len(report["additional_records"]),2)
        self.assertEqual(report["original_B40_unchanged"],default["original_B40_unchanged"])
        r=report["additional_records"][1]
        self.assertEqual((r["variant_cases"],r["variant_passed"],r["expected_accepts"],r["expected_typed_refusals"],r["frozen_identity_repeats"]),(20,20,16,4,5))
        self.assertEqual(r["categories"],["Numerical stability"])
        self.assertFalse(r["matched_modeling_operation"])
        self.assertFalse(r["matched_timing"])
        self.assertIsNone(report["official_score"])

    def test_tampered_B39_report_cannot_claim_pass(self):
        data=json.loads(additive.B39_REPORT.read_text())
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/"bad-stability.json"
            data["cases"][0]["pass"]=False
            path.write_text(json.dumps(data))
            with self.assertRaisesRegex(ValueError,"report hash mismatch"):
                additive.b39_stability(path)

    def test_tampered_summary_cannot_claim_acceptance(self):
        data=json.loads(additive.B35_SUMMARY.read_text())
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/"bad.json"
            data["accepted"]=9
            path.write_text(json.dumps(data))
            with self.assertRaisesRegex(ValueError,"summary hash mismatch"):
                additive.b35_readback(path)

if __name__=="__main__":
    unittest.main()
