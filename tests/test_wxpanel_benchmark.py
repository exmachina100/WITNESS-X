"""Strict interchange/aggregation tests. Synthetic rows are validator tests,
never benchmark evidence and never written to the benchmark report."""
import csv
import importlib.util
from pathlib import Path
import tempfile
import os
import platform
import subprocess
import sys
import unittest

MODULE = Path(__file__).resolve().parents[1] / "tools/wxpanel_benchmark.py"
SPEC = importlib.util.spec_from_file_location("wxpanel_benchmark", MODULE)
runner = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(runner)

class BenchmarkSchema(unittest.TestCase):
    def setUp(self):
        self.input_hash, self.acceptance = runner.hashes()
        self.fid = "WXPANEL-V1-P001"
        self.metrics = {
            name: {"unit":unit,"limit":limit,"value":0.0}
            for name,(unit,limit) in runner.SPECS[self.fid][1].items()
        }

    def row(self, trial="1"):
        return runner.blank_row(
            "independent-test-only","v0",self.fid,self.input_hash,self.acceptance,
            trial=trial,status="measured",observed="accept",valid="true",stations="289",
            metrics_json=runner.canonical(self.metrics),wall_ns="1000",peak_rss_kib="30",
            os="test",arch="test",cpu="test",toolchain="test",profile="test",
            measurement="test",environment_id="a"*64,artifact_sha256="b"*64,evidence="external_csv",
        )

    def read(self, rows):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/"test.csv"
            with path.open("w",newline="") as handle:
                writer=csv.DictWriter(handle,fieldnames=runner.FIELDS)
                writer.writeheader()
                writer.writerows(rows)
            return runner.import_rows([path],self.input_hash,self.acceptance)

    def test_valid_matched_schema_and_rank_never_inferred(self):
        rows=self.read([self.row()])
        self.assertEqual(len(rows),1)
        summary=runner.summaries(rows)[0]
        self.assertEqual(summary["wall_median_ms"],.001)
        self.assertEqual(summary["peak_rss_kib"],30)
        self.assertEqual(summary["ranking"],"none")

    def test_reject_mismatched_fingerprint_and_metric_schema(self):
        for field,value in [("fixture_input_sha256","bad"),("acceptance_sha256","bad"),
                            ("metrics_json","{}"),("wall_ns","nan"),("peak_rss_kib","0"),
                            ("observed","refuse"),("evidence","local_subprocess")]:
            with self.subTest(field=field):
                with self.assertRaises(ValueError):
                    self.read([{**self.row(),field:value}])
        bad={**self.metrics}
        bad["analytic_surface_gap"]={"unit":"mm","limit":1.0,"value":.1}
        with self.assertRaises(ValueError):
            self.read([{**self.row(),"metrics_json":runner.canonical(bad)}])

    def test_duplicate_trial_and_invented_unsupported_metrics_rejected(self):
        with self.assertRaises(ValueError):
            self.read([self.row(),self.row()])
        with self.assertRaises(ValueError):
            self.read([{**self.row(),"status":"unsupported","reason":"no match"}])

    def test_percentiles_and_mixed_provenance_no_aggregation(self):
        rows=[{**self.row(str(i+1)),"wall_ns":str((i+1)*1000)} for i in range(10)]
        summary=runner.summaries(rows)[0]
        self.assertEqual(summary["wall_p95_nearest_rank_ms"],.01)
        self.assertEqual(summary["wall_median_ms"],.0055)
        rows[-1]["environment_id"]="c"*64
        self.assertIsNone(runner.summaries(rows)[0]["wall_median_ms"])

    @unittest.skipUnless(platform.system()=="Linux" and hasattr(os,"wait4") and hasattr(os,"posix_spawn"),"Linux wait4")
    def test_actual_child_rss_and_timeout(self):
        code,stdout,stderr,wall,rss=runner.run_linux_wait4([sys.executable,"-c","print('rss')"],5.)
        self.assertEqual((code,stdout.strip(),stderr),(0,"rss",""))
        self.assertGreater(wall,0)
        self.assertGreater(rss,0)
        with self.assertRaises(subprocess.TimeoutExpired):
            runner.run_linux_wait4([sys.executable,"-c","import time; time.sleep(1)"],.05)

    def test_native_parser_rejects_incomplete_measurements(self):
        fields=(f"fixture={self.fid} operation=\"hood\" expected=accept stations=289 valid=true status=PASS")
        lines=[fields]+[
            f"metric fixture={self.fid} name={name} unit={m['unit']} value={m['value']} limit={m['limit']}"
            for name,m in self.metrics.items()
        ]
        self.assertEqual(runner.parse_native(self.fid,"\n".join(lines))[0],289)
        with self.assertRaises(ValueError):
            runner.parse_native(self.fid,"\n".join(lines[:-1]))

if __name__ == "__main__":
    unittest.main()
