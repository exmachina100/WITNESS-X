"""Fresh supplemental operations and unchanged frozen v1 suite, without rewriting v1."""
import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path
from wx_k100_frozen_operation_suite import run as frozen_v1
def run(output,toolchain):
    root=Path(__file__).resolve().parent.parent
    output.mkdir(parents=True,exist_ok=True)
    old=output/"frozen-v1";old.mkdir()
    frozen_v1(old,toolchain)
    new=output/"G46-prism-and-cylinder-difference";new.mkdir()
    subprocess.run(["cargo","+"+toolchain,"run","--release","--example","occt_prism_cylinder_difference_native","--","--emit",str(new)],cwd=root,check=True)
    subprocess.run([sys.executable,str(root/"tools/occt_prism_cylinder_difference_reference.py"),str(new)],cwd=root,check=True)
    paths=[old/"frozen-operation-suite.json",new/"report.json"]
    a,b=[json.loads(p.read_text()) for p in paths]
    if a["matched_operations_passed"]!=11 or a["measured_nonmatched_cases"]!=2 or b["matched_passed"]!=4 or b["failures"] or len(b["results"])!=6:
        raise ValueError("frozen v1 or supplemental operations incomplete")
    result=dict(schema="WX-K100-frozen-expanded-operation-suite-v2",occt_version="7.8.1.1",
        frozen_original_cases=a["cases"],supplemental_cases=b["results"],matched_operations_passed=15,
        measured_nonmatched_cases=4,unavailable={"frozen_v1":a["unavailable"],"supplemental":b["unavailable"]},
        source_report_sha256={str(p.relative_to(output)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
        formal_wx_k100_score=None,formal_rank=None,scope="selected same-input actual independent CAD operations only; unchanged formal criteria")
    (output/"frozen-operation-suite-v2.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(json.dumps(result,indent=2,allow_nan=False))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--output",type=Path,required=True);p.add_argument("--toolchain",default="stable")
    args=p.parse_args();run(args.output.resolve(),args.toolchain)
