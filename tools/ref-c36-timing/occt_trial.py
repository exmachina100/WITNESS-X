"""Timed replays of actual OCCT operators. Full baseline BRep byte equality is mandatory."""
import csv
import hashlib
import io
import json
import os
import sys
import time
from pathlib import Path

source, original, baseline, out = map(Path, sys.argv[1:])
sys.path.insert(0,str(source.resolve() / "tools"))
import occt_matched_curved_boolean as m
import OCP
from OCP.BinTools import BinTools

def record(kind,name,value):
    print(f"PERF {kind} {name} {value}",file=sys.stderr,flush=True)

def brep(shape):
    stream=io.BytesIO()
    BinTools.Write_s(shape,stream)
    data=stream.getvalue()
    if not data: raise ValueError("empty binary result")
    return data

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

assert OCP.__version__ == "7.8.1.1"
assert len(os.sched_getaffinity(0)) == 1
validated = json.loads((baseline / "occt-matched-curved-boolean-results.json").read_text())
assert validated["summary"]["accepted"]==6 and validated["summary"]["actual_independent_operations_passed"]==6
with (original / "manifest.csv").open() as stream:
    manifest=list(csv.DictReader(stream))
assert len(manifest)==6
reference_rows={x["file"]:x for x in validated["cases"]}
operands={}
records=[]
for name in sorted({r[k] for r in manifest for k in ("operand_a","operand_b")}):
    assert sha(original/name)==validated["input_output_sha256"][name]
    start=time.perf_counter_ns()
    operands[name]=m.read(original,name)
    record("operand_setup",name,time.perf_counter_ns()-start)
for row in manifest:
    name=row["file"]
    a=operands[row["operand_a"]][0]
    b=operands[row["operand_b"]][0]
    start=time.perf_counter_ns()
    algo=m.OPERATIONS[row["operation"]](a,b)
    assert algo.IsDone()
    shape=algo.Shape()
    end=time.perf_counter_ns()
    record("operation",name,end-start)
    preserved=(baseline / ("validated-brep-"+name+".bin")).read_bytes()
    assert brep(shape)==preserved,("different pre-inspect binary BRep",name)
    obs,_=m.inspect(shape)
    assert brep(shape)==preserved,("post-inspect binary BRep changed",name)
    expected=reference_rows[name]["reference"]
    exact=float(row["analytic_volume_mm3"])
    assert obs["inventory"]==expected["inventory"] and obs["valid"] and obs["closed"]
    assert abs(obs["volume_mm3"]-exact)/exact<=m.REL_VOL
    assert abs(obs["volume_mm3"]-expected["volume_mm3"])/exact<=m.REL_VOL
    records.append(dict(file=name,binary_sha256=hashlib.sha256(preserved).hexdigest(),binary_bytes=len(preserved),inspect=obs))
    record("validation_binary",name,time.perf_counter_ns()-end)
(out/"actual-results.json").write_text(json.dumps(records,indent=2,allow_nan=False)+"\n")
print("6/6 exact validated binary BReps and unchanged actual inspect pass")
