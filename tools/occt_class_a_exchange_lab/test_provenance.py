"""Light fail-closed replay provenance unit checks; no Git objects/ref writes."""
import json,shutil,tempfile,unittest
from pathlib import Path
from subprocess import CompletedProcess
from unittest.mock import patch
from run_lab import HERE,sha,fixture_readbacks,permitted_status,source_provenance

DECLARED=json.loads((HERE/"frozen-inputs.json").read_text())
class ProvenanceTests(unittest.TestCase):
 def test_actual_changed_existing_hash(self):
  # 17 dummy readbacks here are scoped to this unit; actual original fixture
  # tamper replay is independently executed during source candidate review.
  with tempfile.TemporaryDirectory() as d:
   root=Path(d)
   expected={}
   for i in range(17):
    p=f"fixture{i}";b=f"original {i}".encode();(root/p).write_bytes(b);expected[p]=sha(b)
   declared={"files":expected}
   self.assertEqual(len(fixture_readbacks(root,declared)),17)
   (root/"fixture0").write_bytes(b"changed")
   with self.assertRaisesRegex(AssertionError,"frozen source mismatch: fixture0"):
    fixture_readbacks(root,declared)
 def test_only_exact_additive_overlay(self):
  with tempfile.TemporaryDirectory() as d:
   root=Path(d);name="tools/occt_class_a_exchange_lab/run_lab.py";q=root/name
   q.parent.mkdir(parents=True);shutil.copy2(HERE/"run_lab.py",q)
   with patch("run_lab.git_read",return_value=CompletedProcess([],0,b"",b"")):
    self.assertEqual(permitted_status(root,f"?? {name}\0".encode())[0]["path"],name)
    for raw in (b"?? Cargo.lock\0",f" M {name}\0".encode(),f"?? {name}\0?? {name}\0".encode()):
     with self.assertRaises(AssertionError):permitted_status(root,raw)
    q.write_bytes(b"different")
    with self.assertRaisesRegex(AssertionError,"lab overlay bytes differ"):
     permitted_status(root,f"?? {name}\0".encode())
   shutil.copy2(HERE/"run_lab.py",q)
   with patch("run_lab.git_read",return_value=CompletedProcess([],0,b"existing tracked blob",b"")):
    with self.assertRaisesRegex(AssertionError,"not an additive source path"):
     permitted_status(root,f"?? {name}\0".encode())
 def test_non_git_is_not_benchmark_checkout(self):
  with tempfile.TemporaryDirectory() as d:
   with patch("run_lab.git_read",return_value=CompletedProcess([],128,b"",b"not a git repository")):
    p=source_provenance(Path(d),DECLARED)
   self.assertEqual(p["kind"],"fixture_readback_hashes_only")
   self.assertFalse(p["benchmark_checkout_verified"])
   self.assertIsNone(p["git_head"])
if __name__=="__main__":unittest.main()
