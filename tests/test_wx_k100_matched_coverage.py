"""Audit the real B36/B38 evidence and reject tampered inputs."""
import json
from pathlib import Path
import tempfile
import unittest
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"tools"))
import wx_k100_matched_coverage as coverage
TRIALS=ROOT/"docs/fixtures/results/wxpanel-v1-release-20261229-trials.csv"
SUMMARY=ROOT/"docs/fixtures/results/wxpanel-v1-release-20261229-summary.json"
TRIM=ROOT/"docs/evidence/x04-matched-trim-metrics.json"
FIXTURE=ROOT/"crates/witness-x-surfacing-adapter/tests/fixtures/closed_trim_ring_requests.jsonl"
PROTOCOL=ROOT/"docs/wx-k100-protocol.md"
class CoverageAudit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result=coverage.aggregate(TRIALS,SUMMARY,TRIM,FIXTURE,PROTOCOL)
    def category(self,name,provider):
        c=next(c for c in self.result["categories"] if c["category"]==name)
        return c,next(p for p in c["providers"] if p["provider"]==provider)
    def test_no_score_and_missing_normative_categories_explicit(self):
        self.assertIsNone(self.result["official_score"])
        self.assertIsNone(self.result["rank"])
        self.assertEqual(len(self.result["categories"]),10)
        self.assertTrue(all(not c["normative_complete"] for c in self.result["categories"]))
        for name in ["Booleans","Interoperability","Numerical stability"]:
            _,r=self.category(name,"witness-x-native")
            self.assertEqual(r["requirements_observed"],0)
    def test_matched_input_acceptance_not_timing_or_topology_equivalence(self):
        self.assertEqual(len(self.result["matched_requirements"]),4)
        self.assertTrue(all(m["same_input_and_acceptance"] and not m["comparison_ready"] for m in self.result["matched_requirements"]))
        c,r=self.category("Surface continuity/fairness","occt")
        self.assertEqual((c["matched_input_acceptance_observations"],r["fail"]),(4,4))
        c,r=self.category("Topology","occt")
        self.assertEqual(c["matched_input_acceptance_observations"],0)
        self.assertEqual((r["pass"],r["overall_operation_fail_requirements"],r["preflight_refused"],r["refused"]),(4,4,2,0))
    def test_no_trial_or_shared_solver_double_count(self):
        _,r=self.category("Performance","witness-x-native")
        self.assertEqual(r["requirements_observed"],5)
        self.assertEqual(r["distinct_measured_api_executions"],5)
        _,r=self.category("Surface continuity/fairness","witness-x-native")
        self.assertEqual(r["measured_geometry_requirements"],5)
        self.assertEqual(r["distinct_measured_geometry_executions"],3)
        rows=[r for r in self.result["records"] if r["provider"]=="witness-x-native" and r["family"]=="WXPANEL-V1"]
        self.assertEqual(sum(r["measurement_trials"] for r in rows),50)
    def test_mutated_input_or_acceptance_refused(self):
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/"trim.json"
            evidence=json.loads(TRIM.read_text())
            evidence["targets"]["distance_mm"]=1.
            path.write_text(json.dumps(evidence))
            with self.assertRaises(ValueError):coverage.trim_records(path,FIXTURE)
            summary=json.loads(SUMMARY.read_text());summary["fixture_input_sha256"]="0"*64
            path.write_text(json.dumps(summary))
            with self.assertRaises(ValueError):coverage.panel_records(TRIALS,path)
    def test_self_report_does_not_override_independent_occt_acceptance(self):
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/"trim.json";evidence=json.loads(TRIM.read_text())
            evidence["cases"][0]["occt"][0]["outcome"]="pass"
            path.write_text(json.dumps(evidence))
            with self.assertRaises(ValueError):coverage.trim_records(path,FIXTURE)
if __name__=="__main__":
    unittest.main()
