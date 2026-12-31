"""13 alternating, fresh, single-core C36 trial pairs. All must pass correctness first."""
import hashlib
import json
import math
import os
import statistics
import subprocess
import sys
from pathlib import Path
from collections import defaultdict

source, frozen, baseline, tools, output = map(lambda x:Path(x).resolve(),sys.argv[1:6])
cpu = int(sys.argv[6])
assert cpu in os.sched_getaffinity(0)
output.mkdir(exist_ok=False)
required = {"manifest.csv","native-samples.csv"} | {f"axis{a}-{o}.stp" for a in (0,1) for o in ("a","b","union","intersection","difference")}
cases={f"axis{a}-{o}.stp" for a in (0,1) for o in ("union","intersection","difference")}
def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
expected_native={name:sha(frozen/name) for name in sorted(required)}
validated=json.loads((baseline/"occt-matched-curved-boolean-results.json").read_text())
assert validated["summary"]["accepted"]==6 and validated["summary"]["actual_independent_operations_passed"]==6
assert all(validated["input_output_sha256"][x]==h for x,h in expected_native.items())
expected_brep={name:sha(baseline/("validated-brep-"+name+".bin")) for name in sorted(cases)}
env=os.environ.copy();env.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",LC_ALL="C",LANG="C",PYTHONHASHSEED="0")

def metrics(path):
    d=defaultdict(dict)
    for line in path.read_text().splitlines():
        if not line.startswith("PERF "):continue
        _,kind,name,value=line.split()
        assert name not in d[kind] and int(value)>0
        d[kind][name]=int(value)
    return dict(d)

def run_one(kind, path):
    path.mkdir()
    data=path/"data";data.mkdir()
    args=[str(tools/"measure_child"),str(cpu),str(path/"process.json")]
    if kind=="native":
        args += [str(tools/"native"),"--emit",str(data)]
    else:
        args += [sys.executable,str(tools/"occt_trial.py"),str(source),str(frozen),str(baseline),str(data)]
    with (path/"stdout.log").open("wb") as o,(path/"stderr.log").open("wb") as e:
        subprocess.run(args,stdout=o,stderr=e,env=env,check=True)
    p=json.loads((path/"process.json").read_text());assert p["exit_code"]==0
    m=metrics(path/"stderr.log")
    assert set(m["operation"])==cases
    if kind=="native":
        assert {x.name for x in data.iterdir()}==required
        assert {name:sha(data/name) for name in sorted(required)}==expected_native
        assert len(m["setup"])==len(m["operand_export"])==2 and set(m["validation_export"])==cases
    else:
        x=json.loads((data/"actual-results.json").read_text())
        assert len(x)==6 and {v["file"]:v["binary_sha256"] for v in x}==expected_brep
        assert len(m["operand_setup"])==4 and set(m["validation_binary"])==cases
    return dict(process=p,timing=m)

trials=[]
for i in range(13):
    order=("native","occt") if i%2==0 else ("occt","native")
    row=dict(trial=i+1,phase="warmup" if i<3 else "measured",order=order)
    for kind in order:
        row[kind]=run_one(kind,output/f"trial-{i+1:02d}-{kind}")
    trials.append(row)
    (output/"completed-trials.json").write_text(json.dumps(trials,indent=2,allow_nan=False)+"\n")
    print("PASS pair",i+1,row["phase"],order,flush=True)

def describe(xs,scale):
    assert len(xs)==10 and min(xs)>0
    q=sorted(xs)
    return dict(median=statistics.median(q)/scale,p95_nearest_rank=q[math.ceil(.95*len(q))-1]/scale,min=q[0]/scale,max=q[-1]/scale)
summary={}
for kind in ("native","occt"):
    rr=[x[kind] for x in trials if x["phase"]=="measured"]
    d={}
    d["whole_process_ms"]=describe([x["process"]["whole_process_ns"] for x in rr],1e6)
    d["whole_process_peak_rss_mib"]=describe([x["process"]["peak_rss_kib"] for x in rr],1024)
    d["operation_suite_ms"]=describe([sum(x["timing"]["operation"].values()) for x in rr],1e6)
    d["operation_case_ms"]={case:describe([x["timing"]["operation"][case] for x in rr],1e6) for case in sorted(cases)}
    for stage in rr[0]["timing"]:
        if stage!="operation":
            d[stage+"_suite_ms"]=describe([sum(x["timing"][stage].values()) for x in rr],1e6)
    summary[kind]=d
report=dict(trials=13,warmups=3,measured=10,all_native_exact_file_hashes_unchanged=True,all_actual_occt_brep_bytes_identical_validated_baseline=True,frozen_native_hashes=expected_native,validated_brep_sha256=expected_brep,affinity_cpu=cpu,summary=summary)
(output/"timing-summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
print(json.dumps(summary,indent=2))
