"""Fresh supplemental operations and unchanged frozen v1 suite, without rewriting v1."""
import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path
from wx_k100_frozen_operation_suite import run as frozen_v1
# Fixed identity and disposition of every original and supplemental operation.
# The C38 rail is now independently verified on the same frozen input; only its
# former false refusal has changed. Never infer a success from a larger count.
ORIGINAL = {
    **{("C36",f"axis{axis}-{op}.stp"):(op,"accepted","accepted",True)
       for axis in (0,1) for op in ("union","intersection","difference")},
    **{("C37",i):("signed_normal_offset","accept","accepted",True)
       for i in ("quarter_outward","short_inward_reverse_u","quarter_inward_reverse_uv")},
    ("C37","quarter_collapse"):("signed_normal_offset","refuse","operator_constructed_but_singular",False),
    **{("C38",i):("fixed_frame_translation_sweep","accepted","accepted_comparable",True)
       for i in ("nonplanar_polynomial","nonplanar_rational_reversed","unproved_rail_control_gauge")},
}
SUPPLEMENTAL = {
    "G20-ellipse":("prism","accepted","accepted",True),
    "G20-rounded":("prism","accepted","accepted",True),
    "G18-origin":("difference","accepted","accepted",True),
    "G18-shifted":("difference","accepted","accepted",True),
    "G18-offset-refused":("difference","refused-axis-mismatch","accepted",False),
    "G20-zero-refused":("prism","refused-invalid-input","refused",False),
}


def _validate_cases(cases, expected, identities, fields):
    actual = {}
    for case in cases:
        key = tuple(case.get(f) for f in identities)
        if len(key) == 1:
            key = key[0]
        state = tuple(case.get(f) for f in fields)
        if key in actual or type(state[-1]) is not bool:
            raise ValueError("duplicate case identity or invalid match disposition")
        actual[key] = state
    if actual != expected:
        raise ValueError("frozen case identity or expected disposition mismatch")
    return sum(state[-1] for state in actual.values()), len(actual)


def aggregate_reports(a,b):
    """Require exact fresh provider case inventory, then derive totals."""
    if (a.get("schema") != "WX-K100-frozen-expanded-operation-suite-v1"
        or b.get("schema") != "WX-G46-prism-cylinder-difference-v1"
        or a.get("occt_version") != "7.8.1.1"
        or b.get("occt_version") != "7.8.1.1"
        or b.get("failures") != []):
        raise ValueError("frozen report schema, provider or failure mismatch")
    am,an = _validate_cases(a["cases"], ORIGINAL, ("group","id"),
                            ("operation","native","occt","matched_pass"))
    bm,bn = _validate_cases(b["results"], SUPPLEMENTAL, ("id",),
                            ("operation","native_status","occt_status","matched"))
    if (a.get("matched_operations_passed") != am
        or a.get("measured_nonmatched_cases") != an-am
        or b.get("matched_passed") != bm):
        raise ValueError("frozen report counts disagree with actual case dispositions")
    return am+bm, an+bn-am-bm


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
    matched, nonmatched = aggregate_reports(a,b)
    result=dict(schema="WX-K100-frozen-expanded-operation-suite-v2",occt_version="7.8.1.1",
        frozen_original_cases=a["cases"],supplemental_cases=b["results"],matched_operations_passed=matched,
        measured_nonmatched_cases=nonmatched,unavailable={"frozen_v1":a["unavailable"],"supplemental":b["unavailable"]},
        source_report_sha256={str(p.relative_to(output)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
        formal_wx_k100_score=None,formal_rank=None,scope="selected same-input actual independent CAD operations only; unchanged formal criteria")
    (output/"frozen-operation-suite-v2.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(json.dumps(result,indent=2,allow_nan=False))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--output",type=Path,required=True);p.add_argument("--toolchain",default="stable")
    args=p.parse_args();run(args.output.resolve(),args.toolchain)
