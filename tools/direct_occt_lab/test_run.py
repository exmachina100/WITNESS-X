import hashlib
import json
from pathlib import Path
import tempfile
import unittest
import zipfile
import run
from unittest.mock import patch

ACC = """fixture=WX-K100-ACC-001 radius_mm=100 length_mm=200
kernel=WITNESS-X status=pass samples_per_trial=1024 warmups=3 trials=10
radial_mm=4e-14 axial_mm=5e-14 tangency_mm2=5e-12 curvature_inv_mm=8e-18
median_ms=1.1 p95_ms=1.3 min_ms=.9 max_ms=1.3
timed_operation=jet_plus_differential_plus_validation competitor_comparison=untested
"""
TOP = """fixture=WX-K100-TOP-001 status=pass samples_per_trial=4096 inside=1740 warmups=3 trials=10
admission_median_ms=.03 admission_p95_ms=.04
classification_median_ms=35.1 classification_p95_ms=39.2
mismatches=0 competitor_comparison=untested
"""
RSS = "child_exit=0 cpu=8 whole_process_peak_RSS_KiB=1232 user_ms=20 sys_ms=1 wall_process_ms=23\n"

class ProofTests(unittest.TestCase):
    def test_original_outputs(self):
        self.assertEqual(run.parse_workload("acc",ACC,"native")["median_ms"],1.1)
        self.assertEqual(run.parse_workload("top",TOP,"native")["classification_median_ms"],35.1)
        self.assertEqual(run.parse_rss(RSS,8)["process_peak_RSS_KiB"],1232)
    def test_reject_corrupted_native_or_comparator(self):
        for bad in [ACC.replace("samples_per_trial=1024","samples_per_trial=1023"),
                    ACC.replace("tangency_mm2=5e-12","tangency_mm2=1.1e-8"),
                    ACC.replace("curvature_inv_mm=8e-18","curvature_inv_mm=nan"),
                    ACC.replace("median_ms=1.1","median_ms=inf"),
                    ACC.replace("p95_ms=1.3","p95_ms=.8"),
                    ACC+"status=pass\n"]:
            with self.subTest(bad=bad):self.assertRaises(ValueError,run.parse_workload,"acc",bad,"native")
        for bad in [TOP.replace("inside=1740","inside=1739"),TOP.replace("mismatches=0","mismatches=1"),TOP.replace("trials=10","trials=9")]:
            self.assertRaises(ValueError,run.parse_workload,"top",bad,"native")
        self.assertRaises(ValueError,run.parse_workload,"acc",ACC,"occt")
        self.assertRaises(ValueError,run.parse_workload,"top",TOP,"occt")
    def test_rss_and_full_proof_fail_closed(self):
        for s in [RSS.replace("child_exit=0","child_exit=2"),RSS.replace("cpu=8","cpu=7"),RSS.replace("whole_process_peak_RSS_KiB=1232","whole_process_peak_RSS_KiB=0")]:
            self.assertRaises(ValueError,run.parse_rss,s,8)
        acc_proof="verification=full_D3_differential_analytic count=1024 normal_error=1e-16 shape_error=1e-16 gradient_error=0 mean_error=0 gaussian_error=0"
        top_proof="verification=exact_prepared_box_stock_vs_default_classifier grid=4096 inside=1740 cardinal=4 pcurves=12 faces=1 wires=2 vertices=12 mismatches=0"
        run.parse_proof("acc",acc_proof)
        run.parse_proof("top",top_proof)
        self.assertRaises(ValueError,run.parse_proof,"acc",acc_proof.replace("gradient_error=0","gradient_error=1e-7"))
        self.assertRaises(ValueError,run.parse_proof,"top",top_proof.replace("cardinal=4","cardinal=3"))
    def test_strict_output_roster(self):
        for bad in (ACC+"FAIL\n",ACC+"unknown=good\n",ACC.replace("status=pass","status=pass CORRUPTION"),
                    ACC.replace("competitor_comparison=untested","competitor_comparison=untested mismatch_count=1"),
                    ACC.replace("kernel=WITNESS-X","kernel=WITNESS-X FAIL=0"),ACC.replace("radius_mm=100","radius_mm=100,"),
                    ACC.replace("radius_mm=100 length_mm=200","radius_mm=100\nlength_mm=200")):
            with self.subTest(bad=bad):self.assertRaises(ValueError,run.parse_workload,"acc",bad,"native")
        for bad in (TOP+"FAIL\n",TOP+"corruption=1\n",TOP.replace("mismatches=0","mismatches=0 unexpected=1")):
            self.assertRaises(ValueError,run.parse_workload,"top",bad,"native")
        for bad in (RSS+"warning: error\n",RSS+"unexpected=1\n",RSS.replace("child_exit=0","child_exit=0 FAIL")):
            self.assertRaises(ValueError,run.parse_rss,bad,8)
        acc_proof="verification=full_D3_differential_analytic count=1024 normal_error=1e-16 shape_error=1e-16 gradient_error=0 mean_error=0 gaussian_error=0"
        self.assertRaises(ValueError,run.parse_proof,"acc",acc_proof+"\nFAIL")
        self.assertRaises(ValueError,run.parse_proof,"acc",acc_proof+" corruption=1")
    def test_build_environment_isolation(self):
        bad={"CARGO_PROFILE_RELEASE_OPT_LEVEL":"0","CARGO_TARGET_X86_64_UNKNOWN_LINUX_GNU_RUSTFLAGS":"-C opt-level=0",
             "RUSTC_WRAPPER":"/tmp/untrusted","RUSTC_WORKSPACE_WRAPPER":"/tmp/untrusted","RUSTFLAGS":"foo",
             "CC":"bad","CPATH":"bad","LIBRARY_PATH":"bad","GCC_EXEC_PREFIX":"bad","LD_PRELOAD":"bad",
             "CARGO_HOME":"/tmp/known-cargo","RUSTUP_HOME":"/tmp/known-rustup"}
        with patch.dict(run.os.environ,bad,clear=True):
            clean=run.clean_env()
        self.assertEqual(clean,{"CARGO_HOME":"/tmp/known-cargo","RUSTUP_HOME":"/tmp/known-rustup"})
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);repo=root/"repo";repo.mkdir()
            cargo=root/"cargo";cargo.mkdir()
            run.verify_no_cargo_config(repo,{"CARGO_HOME":str(cargo)})
            for path in (repo/".cargo/config.toml",root/".cargo/config",cargo/"config.toml"):
                path.parent.mkdir(exist_ok=True);path.write_text("unexpected")
                self.assertRaises(ValueError,run.verify_no_cargo_config,repo,{"CARGO_HOME":str(cargo)})
                path.unlink()
    def test_repo_identity(self):
        self.assertRaises(ValueError,run.verify_source,run.HERE.parent.parent.parent/"wx-acc001-a70-exact")
    def test_archive_manifest_and_path_tamper(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/"proof.zip";data=b"actual"
            def make(name="raw.log",manifest=None):
                with zipfile.ZipFile(p,"w")as z:
                    z.writestr(name,data)
                    z.writestr("EVIDENCE-SHA256SUMS.json",json.dumps(manifest if manifest is not None else{name:hashlib.sha256(data).hexdigest()}))
                return hashlib.sha256(p.read_bytes()).hexdigest()
            digest=make();self.assertEqual(run.checked_zip(p,digest)["raw.log"],data)
            self.assertRaises(ValueError,run.checked_zip,p,"0"*64)
            digest=make(manifest={"raw.log":"0"*64});self.assertRaises(ValueError,run.checked_zip,p,digest)
            digest=make("../raw.log");self.assertRaises(ValueError,run.checked_zip,p,digest)

if __name__=="__main__":unittest.main()
