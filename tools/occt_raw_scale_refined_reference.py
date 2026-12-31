"""Independent analytic OCCT reference for additional synthetic true-scale fixtures.

Standalone synthetic oblique box/round cases labelled 69, 70, 73 and 80.
The fourth was a typed native refusal in this proof-only fixture scope; a later separately gated rational-section test admits it.
"""
import argparse
import json
import math
from pathlib import Path
from occt_raw_scale_reference import measure, OCP

CASES = {
    "replay69": ([223.82141644058353,98.54381753011008,36.89118958848259], [54.167558987416086,60.343124836430874,15.096594583121684], [0.26407970042128026,0.16444032906745365,-0.5059124540073483], [8.648051764616415,5.067278870069016],291.69539468556223),
    "replay70": ([159.65522100252525,80.08774030778365,147.1083859634325], [95.52786588132557,62.79492084215725,57.67337161517155], [0.004229838839220346,0.19791245084863585,-0.9336734993494686], [31.73136283571252,31.73136283571252],381.3961678460111),
    "replay73": ([201.0204822941356,284.3312361781791,87.4526897585562], [90.02389445400655,181.53536166102904,32.75090206204627], [-0.18066713704180537,-0.231990575051092,0.48920745344351446], [21.437780302761727,21.437780302761727],338.4611724668299),
    "replay80": ([69.70734101070448,230.0355518576258,205.687516533556], [23.221224311871595,130.54700727157808,101.99974733551184], [-0.9989588719412021,-0.248431538280389,0.8187436986094261], [8.334636445458836,8.334636445458836],286.5141867701021)
}

def reference():
    return {"occt":OCP.__version__,"cases":{k:measure(*x) for k,x in CASES.items()}}

def check(fresh, stored):
    assert fresh["occt"] == stored["occt"] and fresh["cases"].keys() == stored["cases"].keys()
    for name,case in fresh["cases"].items():
        for op in ["Union","Difference","Intersection"]:
            a,b=case[op],stored["cases"][name][op]
            assert a["valid"] and a["topology"]==b["topology"] and a["euler"]==b["euler"] and a["genus"]==b["genus"]
            for key in ["volume_mm3","area_mm2"]:
                assert abs(a[key]-b[key])<=2e-8*max(abs(b[key]),1.)
            assert math.dist(a["centroid_mm"],b["centroid_mm"])<=1e-5

def compare(fresh, log):
    rows={}
    for line in log.splitlines():
        if line.startswith("RAW_SCALE_REFINED "):
            x=json.loads(line[len("RAW_SCALE_REFINED "):]);key=x["case"],x["operation"]
            assert key not in rows
            rows[key]=x
    expect={(k,op):v[op] for k,v in fresh["cases"].items() if k!="replay73" for op in ["Union","Difference","Intersection"]}
    assert set(rows)==set(expect)
    result=[]
    for key,ref in expect.items():
        a=rows[key]
        assert ref["valid"] and a["shells"]==ref["topology"][1] and a["euler"]==ref["euler"] and a["genus"]==ref["genus"]
        v=abs(a["volume_mm3"]-ref["volume_mm3"])
        area=abs(a["area_mm2"]-ref["area_mm2"])
        c=math.dist(a["centroid_mm"],ref["centroid_mm"])
        assert v<=5e-8*max(abs(ref["volume_mm3"]),1.) and area<=5e-8*max(abs(ref["area_mm2"]),1.)
        assert c<=1e-6 and a["max_edge_bound_mm"]<=1e-6
        result.append(dict(case=key[0],operation=key[1],native=a,occt=ref,volume_gap_mm3=v,area_gap_mm2=area,centroid_gap_mm=c))
    return dict(occt=fresh["occt"],raw_true_scale_cases=3,raw_operations=9,baseline_typed_refusal="replay73",results=result)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--native-log",type=Path)
    p.add_argument("--check",type=Path)
    args=p.parse_args()
    fresh=reference()
    if args.check: check(fresh,json.loads(args.check.read_text()))
    print(json.dumps(compare(fresh,args.native_log.read_text()) if args.native_log else fresh,indent=2))
