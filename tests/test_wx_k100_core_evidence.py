import json
import sys
import tempfile
import unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'tools'))
import wx_k100_core_evidence as core

class CoreEvidenceTests(unittest.TestCase):
    def test_same_operands_six_operations_and_different_valid_topology(self):
        r=core.audit_booleans()
        self.assertEqual(r['matched_modeling_observations'],6)
        self.assertEqual(sum(x['topology_identical'] for x in r['rows']),2)
        self.assertFalse(r['matched_timing'])
        self.assertEqual(r['summary']['source_stations']+r['summary']['reverse_stations'],4472)
    def test_interoperability_is_not_a_matched_operation(self):
        r=core.audit_ellipse()
        self.assertEqual(r['reported_case_count'],3)
        self.assertEqual(r['matched_modeling_observations'],0)
        self.assertEqual(r['summary']['stations'],294)
    def test_previous_report_identical_no_score_inference(self):
        r=core.build()
        self.assertIsNone(r['official_score']); self.assertIsNone(r['rank'])
        self.assertFalse(r['normative_complete'])
        self.assertEqual(r['prior_matched_surfacing_observations'],4)
        self.assertEqual(r['new_matched_boolean_observations'],6)
        self.assertIn('Parasolid',r['providers_unmeasured_for_new_cases'])
    def test_tampered_duplicate_or_volume_not_accepted(self):
        for original,audit in [(core.BOOLEAN,core.audit_booleans),(core.ELLIPSE,core.audit_ellipse)]:
            with tempfile.TemporaryDirectory() as tmp:
                p=Path(tmp)/'tampered.json'; d=json.loads(original.read_text()); d['cases'][0]['status']='pass';d['cases'][0]['file']='duplicate.stp';p.write_text(json.dumps(d))
                with self.assertRaises(ValueError): audit(p)

if __name__=='__main__': unittest.main()
