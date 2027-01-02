"""Light fail-closed raw replay tests; no binary execution."""
import unittest
import bool001_replay as b
NATIVE = """fixture=WX-K100-BOOL-001 status=pass boolean_operations=256 warmups=3 trials=10
volume_area_mismatches=0 topology_mismatches=0
median_ms=16.002959 p95_ms=23.441101 competitor_comparison=untested
"""
OCCT = """fixture=WX-K100-BOOL-001 status=pass boolean_operations=256 warmups=3 trials=10
volume_area_mismatches=0 topology_mismatches=0
median_ms=2316.785382 p95_ms=2713.601385 provider=OCCT-7.8.1-direct
union_checked=832 intersection_checked=832 difference_checked=832 cavity_checked=832 classification_mismatches=0
timed_scope=boxes_boolean_exact_oriented_boundary_manifold_and_reference_checks
"""
RSS = "child_exit=0 cpu=8 whole_process_peak_RSS_KiB=1220 user_ms=219.317000 sys_ms=0.000000 wall_process_ms=234.759154\n"
class BoolReplayTests(unittest.TestCase):
    def test_actual_output_schema(self):
        self.assertEqual(b.parse_child('native',NATIVE,RSS)['total_operations'],3328)
        self.assertEqual(b.parse_child('occt',OCCT,RSS)['actual_fields']['cavity_checked'],'832')
    def test_bad_roster(self):
        for provider,text in [('native',NATIVE),('occt',OCCT)]:
            for changed in [text+'FAIL\n',text+'unexpected=1\n',text.replace('warmups=3','warmups=2'),
                            text.replace('volume_area_mismatches=0','volume_area_mismatches=1'),
                            text.replace('topology_mismatches=0','topology_mismatches=1'),
                            text.replace('median_ms=','median_ms=nan'),text.replace('boolean_operations=256','boolean_operations=255')]:
                with self.subTest(provider=provider,changed=changed):
                    self.assertRaises(ValueError,b.parse_child,provider,changed,RSS)
            self.assertRaises(ValueError,b.parse_child,provider,text,RSS+'FAIL\n')
            self.assertRaises(ValueError,b.parse_child,provider,text,RSS.replace('cpu=8','cpu=7'))
        self.assertRaises(ValueError,b.parse_child,'occt',OCCT.replace('cavity_checked=832','cavity_checked=831'),RSS)
        self.assertRaises(ValueError,b.parse_child,'occt',OCCT.replace('classification_mismatches=0','classification_mismatches=1'),RSS)
        self.assertRaises(ValueError,b.parse_child,'occt',NATIVE,RSS)
    def test_aggregates(self):
        rows=[b.parse_child('native',NATIVE,RSS) for _ in range(6)]
        result=b.aggregate(rows)
        self.assertEqual(result['actual_operations'],19968)
        self.assertEqual(result['median_ms']['median'],16.002959)
        self.assertRaises(ValueError,b.aggregate,rows[:-1])
    def test_source_roster(self):
        self.assertEqual(len(b.run.LAB_PATHS),6)
        self.assertEqual(len(b.run.LAB_PATHS | b.run.BOOL_PATHS),9)
if __name__=='__main__':unittest.main()
