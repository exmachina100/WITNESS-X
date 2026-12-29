import json
import sys
import tempfile
import unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
import wx_k100_core_evidence_v3 as core

class SelectedEvidenceTests(unittest.TestCase):
    def test_offset_operation_and_singular_case_are_not_same_disposition(self):
        x=core.offset();self.assertEqual(x['matched_valid_modeling_observations'],3);self.assertEqual(x['independently_rejected_singular_requirement_observations'],1)
        self.assertEqual(x['accepted_stations'],513);self.assertEqual(x['singular_case']['occt_disposition'],'operator_constructed_but_singular')
    def test_annular_actual_holes_separate_from_matched_modeling(self):
        x=core.annular();self.assertEqual(x['actual_independent_readbacks'],4);self.assertEqual(x['matched_modeling_observations'],0)
        self.assertGreater(x['summary']['min_actual_hole_exclusion_gap_mm'],.49)
    def test_report_never_turns_selected_evidence_into_score(self):
        x=core.build();self.assertEqual(x['prior_matched_boolean_observations'],6);self.assertIsNone(x['official_score']);self.assertIsNone(x['rank']);self.assertFalse(x['normative_complete'])
    def test_changed_report_refused(self):
        for source,audit in [(core.OFFSET,core.offset),(core.ANNULAR,core.annular)]:
            with tempfile.TemporaryDirectory() as folder:
                p=Path(folder)/'tampered.json';d=json.loads(source.read_text());d['claim']='score 99';p.write_text(json.dumps(d))
                with self.assertRaises(ValueError):audit(p)
if __name__=='__main__': unittest.main()
