"""Parser-only regression for the actual captured CI libtest concatenation."""
import unittest
from occt_box_fillet_world_scale_reference import parse_record, parse_capture


class CaptureTests(unittest.TestCase):
    def test_actual_ci_prefixed_complete_marker(self):
        # Actual recorded job 163749506532, no repaired or invented coordinate.
        line = ("test translated_top_chain_keeps_original_physical_supports ... ok"
                "RAW_BOX_P large 100.00000000000000000 1.40423397875139377 "
                "67.36189419123745381")
        expected = ("RAW_BOX_P", "large",
                    (100., 1.40423397875139377, 67.36189419123745381))
        self.assertEqual(parse_record(line), expected)
        self.assertEqual(parse_record(line[line.index("RAW_BOX_P"):]), expected)
        # Single-thread libtest may prefix the first println before "ok".
        self.assertEqual(parse_record("test true_part_scale_large_top_chain_without_normalization ... "+line[line.index("RAW_BOX_P"):]), expected)

    def test_partial_malformed_duplicate_and_nonfinite_reject(self):
        for line in [
            "RAW_BOX_P large 1 2", "RAW_BOX_P large 1 2 3 extra",
            "RAW_BOX_P large 1 2 NaN", "RAW_BOX_P unknown 1 2 3",
            "junk RAW_BOX_P large 1 2 3", "RAW_BOX_P",
            "RAW_BOX_P large 1 2 3RAW_BOX_P large 4 5 6",
        ]:
            with self.subTest(line=line), self.assertRaises((AssertionError, ValueError)):
                parse_record(line)
        row = "RAW_BOX_TOP large 0 0 0 400 300 80 20 9482890 339755 1e-8"
        with self.assertRaisesRegex(AssertionError, "duplicate native case"):
            parse_capture([row,row])
        with self.assertRaisesRegex(AssertionError, "duplicate native landmark"):
            parse_capture(["RAW_BOX_P large 1 2 3"]*2)

    def test_original_case_and_landmark_counts_remain_strict(self):
        rows = ["RAW_BOX_TOP "+case+" 0 0 0 1 1 1 0.001 1 1 1e-8"
                for case in ("translated","mid","large")]
        rows.append("RAW_BOX_TWELVE all12 1 1 1 0.001 1 1 1e-8")
        for case,count in (("translated",64),("mid",64),("large",64),("all12",250)):
            rows.extend(f"RAW_BOX_P {case} {i} 2 3" for i in range(count))
        cases, pts = parse_capture(rows)
        self.assertEqual(len(cases),4)
        self.assertEqual([len(pts[x]) for x in ("translated","mid","large","all12")],
                         [64,64,64,250])
        with self.assertRaises(AssertionError):
            parse_capture(rows[:-1])
        with self.assertRaises(AssertionError):
            parse_capture([x for x in rows if x!="RAW_BOX_P large 63 2 3"])


if __name__ == "__main__":
    unittest.main()
