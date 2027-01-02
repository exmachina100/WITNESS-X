"""Fail-closed current coverage aggregation; no change to historical v2."""
import copy
import math
import unittest
import wx_k100_frozen_operation_suite_v2 as legacy
from wx_k100_current_coverage_v3 import aggregate

SOURCE = "a" * 40

def fixture():
    original = [dict(zip(("group", "id", "operation", "native", "occt", "matched_pass"), (*k, *v))) for k,v in legacy.ORIGINAL.items()]
    supplemental = [dict(zip(("id", "operation", "native_status", "occt_status", "matched"), (k,*v))) for k,v in legacy.SUPPLEMENTAL.items()]
    baseline = dict(schema="WX-K100-frozen-expanded-operation-suite-v2", occt_version="7.8.1.1",
        frozen_original_cases=original, supplemental_cases=supplemental,
        matched_operations_passed=16, measured_nonmatched_cases=3, formal_wx_k100_score=None,formal_rank=None)
    stage=dict(max_source_surface_gap_mm=1e-15,max_source_boundary_gap_mm=1e-15,max_physical_edge_gap_mm=1e-15,surface_stations=746,boundary_stations=204,physical_edge_stations=144)
    current=dict(schema="WX-G18-offset-current-native-capability-proof-v1",actual_source=SOURCE,occt_version="7.8.1.1", original_case_id="G18-offset-refused",
        source_geometry={"target":{"center_mm":[0.,0.],"radius_mm":2.,"z_mm":[0.,3.]},"tool":{"center_mm":[.5,0.],"radius_mm":1.,"z_mm":[0.,3.]}},
        native_tolerance_mm=1e-7,frozen_gap_mm=1e-8,frozen_rel_volume=1e-9,current_native_operator="offset_cylinder_through_difference (existing bounded native exact operator)",current_same_input_matched=True,
        native_topology=dict(faces=10,edges=24,vertices=16,genus=1,euler=0,whole_edge_certificate_mm=1e-9),
        native_volume_bounds_mm3=[9*math.pi-1e-13,9*math.pi+1e-13],analytic_volume_mm3=9*math.pi,actual_volume_relative_error=1e-15,
        occt_stages={"target":copy.deepcopy(stage),"tool":copy.deepcopy(stage),"result":dict(stage,surface_stations=1406,boundary_stations=408,physical_edge_stations=288)},
        classifications={"inside":72,"outside":412,"boundary":2})
    return baseline,current

class CurrentCoverage(unittest.TestCase):
    def test_current_preserves_history(self):
        a,b=fixture(); old=copy.deepcopy(a)
        x=aggregate(a,b,SOURCE)
        self.assertEqual(a,old)
        self.assertEqual(x["matched_operations_passed"],17)
        self.assertEqual(x["historical_frozen_matched_operations_passed"],16)
        self.assertEqual(x["measured_nonmatched_cases"],2)
        self.assertIsNone(x["formal_wx_k100_score"])
        g=next(c for c in x["supplemental_cases"] if c["id"]=="G18-offset-refused")
        self.assertFalse(g["legacy_frozen_disposition"]["matched"])
    def test_tampering(self):
        changes=[
            lambda a,b:b["source_geometry"]["tool"].update(center_mm=[.6,0.]),
            lambda a,b:b.update(frozen_gap_mm=1e-7),
            lambda a,b:b.update(native_volume_bounds_mm3=[0.,1.]),
            lambda a,b:b["occt_stages"]["target"].update(surface_stations=0),
            lambda a,b:a["supplemental_cases"][4].update(matched=True),
            lambda a,b:b.update(actual_source="b"*40),
            lambda a,b:b.update(classifications={"inside":72}),
            lambda a,b:b["occt_stages"]["result"].update(max_source_surface_gap_mm=1e-7),
            lambda a,b:b["occt_stages"]["result"].update(max_source_surface_gap_mm=float("nan")),
            lambda a,b:b["occt_stages"]["result"].update(max_source_surface_gap_mm=-1.),
            lambda a,b:b.update(actual_volume_relative_error=-1.),
        ]
        for change in changes:
            a,b=fixture();change(a,b)
            with self.subTest(change=change):
                with self.assertRaises(ValueError):aggregate(a,b,SOURCE)

if __name__=="__main__":unittest.main()
