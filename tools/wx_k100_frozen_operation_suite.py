"""Execute the frozen expanded C36/C37/C38 matched modeling suite.

No previously published evidence is rewritten. This creates fresh outputs
and a provider-disposition inventory; not a normative score or ranking.
"""
import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

SUITE = (
    ("C36", "wx_k100_matched_curved_boolean", "tools/occt_matched_curved_boolean.py",
     "occt-matched-curved-boolean-results.json"),
    ("C37", "occt_cylinder_offset_native", "tools/occt_cylinder_offset_reference.py",
     "report.json"),
    ("C38", "occt_fixed_sweep_native", "tools/occt_fixed_sweep_reference.py",
     "report.json"),
)

def run(output, toolchain):
    root=Path(__file__).resolve().parent.parent
    output.mkdir(parents=True,exist_ok=True)
    reports={}
    hashes={}
    for id,example,comparator,report in SUITE:
        dest=output/id
        dest.mkdir()  # No accidental stale evidence reuse.
        subprocess.run(["cargo","+"+toolchain,"run","--release","--example",example,
                        "--","--emit",str(dest)],cwd=root,check=True)
        subprocess.run([sys.executable,str(root/comparator),str(dest)],cwd=root,check=True)
        path=dest/report
        reports[id]=json.loads(path.read_text())
        hashes[str(path.relative_to(output))]=hashlib.sha256(path.read_bytes()).hexdigest()
    c36,c37,c38=(reports[x] for x in ("C36","C37","C38"))
    if (c36["summary"]["version"]!="7.8.1.1" or c36["summary"]["actual_independent_operations_passed"]!=6
            or len(c36["cases"])!=6 or any("error" in row for row in c36["cases"])):
        raise ValueError("incomplete frozen C36 operation suite")
    offsets=c37["results"]
    if (c37["occt_version"]!="7.8.1.1" or c37["failures"] or len(offsets)!=4
            or sum(x["native_expected"]=="accept" and x["valid_offset"] for x in offsets)!=3
            or sum(x["native_expected"]=="refuse" and not x["valid_offset"] for x in offsets)!=1):
        raise ValueError("incomplete frozen C37 operation suite")
    if c38["occt_version"]!="7.8.1.1" or c38["failures"] or c38["matched_passed"]!=2 or len(c38["results"])!=3:
        raise ValueError("incomplete frozen C38 operation suite")
    cases=[]
    for x in c36["cases"]:
        cases.append(dict(group="C36",id=x["file"],operation=x["operation"],
                          native="accepted",occt="accepted",matched_pass=True))
    for x in offsets:
        ok=x["native_expected"]=="accept" and x["valid_offset"]
        cases.append(dict(group="C37",id=x["id"],operation="signed_normal_offset",
                          native=x["native_expected"],occt=x["occt_disposition"],matched_pass=ok))
    for x in c38["results"]:
        cases.append(dict(group="C38",id=x["id"],operation=x["operation"],
                          native=x["native_status"],occt=x["occt_status"],matched_pass=x["matched"]))
    summary=dict(schema="WX-K100-frozen-expanded-operation-suite-v1",occt_version="7.8.1.1",
                 matched_operations_passed=sum(x["matched_pass"] for x in cases),
                 measured_nonmatched_cases=sum(not x["matched_pass"] for x in cases),
                 cases=cases,unavailable=c38["unavailable"],source_report_sha256=hashes,
                 formal_wx_k100_score=None,formal_rank=None,
                 scope="bounded selected operators; no test-count inflation or inference of commercial parity")
    (output/"frozen-operation-suite.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    print(json.dumps(summary,indent=2,allow_nan=False))

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--toolchain",default="stable")
    args=parser.parse_args()
    run(args.output.resolve(),args.toolchain)
