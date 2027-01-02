#!/usr/bin/env python3
"""Offline verification of actual fixed BOOL-001 direct stock pairs.
No binary execution, new timing, score, kernel rank or dependency.
"""
import argparse
import json
import math
from pathlib import Path
import re
import statistics
import run

PREFLIGHT_ARCHIVE="8b7092b0bba609c9fcb745535766ea148756199110200de2cce1b679f6e892eb"
PAIR_ARCHIVE="85c9beab02de80bdb797633bd95d6f356bac8f3a279417b47b77ffd583038d76"
PREFLIGHT_REPORT="a7c212af3427ac46315cc0409119693b77dceadcf1bf6564beb75ab241ae04bd"
PAIR_REPORT="57a574fc79edc79e43733c40afc18f7ce30fde9d17d84b96e2efec762c08aabc"
DIRECT_SOURCE="84b061200aad532bc96dee71b690067d783d0581f5607ca2f95f6436553625cc"
NATIVE_SHA={"examples/wx_k100_orthogonal_boolean.rs":"6c553bbefd3cf9538e22548165fb3314edc35c596d0c4686345633d00741c3c0",
            "docs/wx-k100-protocol.md":"d4f8af430953dc9d6530fe545cc8e3aa9a00448c56934f92579ccb2a26262f61",
            "src/orthogonal.rs":"67f136e556c8423b8c03a99372f4f87862e9d1812b69176abcbf97a73d7d4fc1"}
STOCK={"TKBO","TKPrim","TKTopAlgo","TKBRep","TKG3d","TKMath","TKernel","TKShHealing","TKGeomAlgo","TKGeomBase","TKG2d"}
METRICS=("median_ms","p95_ms","process_peak_RSS_KiB","process_wall_ms")

def parse_child(provider,stdout,stderr):
    run.require(provider in ("native","occt"),"unknown provider")
    roster=[("fixture","status","boolean_operations","warmups","trials"),
            ("volume_area_mismatches","topology_mismatches")]
    if provider=="native":
        roster += [("median_ms","p95_ms","competitor_comparison")]
    else:
        roster += [("median_ms","p95_ms","provider"),
                   ("union_checked","intersection_checked","difference_checked","cavity_checked","classification_mismatches"),
                   ("timed_scope",)]
    v=run.fields(stdout,roster)
    run.expect(v,fixture="WX-K100-BOOL-001",status="pass",boolean_operations=256,warmups=3,trials=10,
               volume_area_mismatches=0,topology_mismatches=0)
    if provider=="native":
        run.expect(v,competitor_comparison="untested")
    else:
        run.expect(v,provider="OCCT-7.8.1-direct",union_checked=832,intersection_checked=832,
                   difference_checked=832,cavity_checked=832,classification_mismatches=0,
                   timed_scope="boxes_boolean_exact_oriented_boundary_manifold_and_reference_checks")
    med=run.numeric(v,"median_ms",True);p95=run.numeric(v,"p95_ms",True)
    run.require(med<=p95,"inconsistent timing")
    return dict(median_ms=med,p95_ms=p95,total_operations=3328,actual_fields=v,**run.parse_rss(stderr,8))

def aggregate(rows):
    run.require(len(rows)==6 and all(x["total_operations"]==3328 for x in rows),"incomplete six-pair workload")
    out={"actual_operations":sum(x["total_operations"] for x in rows)}
    for metric in METRICS:
        values=[x[metric] for x in rows]
        run.require(all(math.isfinite(v) and v>0 for v in values),"invalid aggregate metric")
        out[metric]=dict(median=statistics.median(values),range=[min(values),max(values)])
    return out

def snapshot(q):
    run.require(set(q)=={"utc_epoch","loadavg","cpu8_stat","memory_KiB","affinity"},"invalid host snapshot roster")
    run.require(type(q["utc_epoch"]) in (int,float) and math.isfinite(q["utc_epoch"]) and q["utc_epoch"]>0,
                "invalid host timestamp")
    run.require(8 in q["affinity"] and q["affinity"]==sorted(set(q["affinity"])),"invalid CPU8 affinity")
    run.require(re.fullmatch(r"cpu8(?: [0-9]+){10}",q["cpu8_stat"]) is not None,"invalid CPU8 raw stat")
    run.require(re.fullmatch(r"[0-9]+\.[0-9]+ [0-9]+\.[0-9]+ [0-9]+\.[0-9]+ [0-9]+/[0-9]+ [0-9]+",q["loadavg"]) is not None,
                "invalid load snapshot")
    run.require(set(q["memory_KiB"])=={"MemAvailable","MemFree","SwapFree"} and
                all(type(v) is int and v>=0 for v in q["memory_KiB"].values()),"invalid memory snapshot")
    return q["utc_epoch"]

def read_ldd(text,inventory):
    # Historical stock loads rather than current-host linking. Full original
    # archive hashes pin the paths and file hashes; no binary executes.
    roster={}
    for line in text.splitlines():
        if not line.strip().startswith("libTK"):
            continue
        m=re.fullmatch(r"\s*lib(TK\w+)\.so\.7\.8(?:\.1)?\s+=>\s+(\S+)\s+\(0x[0-9a-fA-F]+\)\s*",line)
        run.require(m is not None,"unexpected stock runtime line")
        name,path=m.groups();run.require(name in STOCK and name not in roster,"unexpected/duplicate stock runtime")
        run.require(Path(path).parent in (Path("/usr/lib/x86_64-linux-gnu"),Path("/lib/x86_64-linux-gnu")),
                    "unexpected historical stock runtime directory")
        run.require(Path(path).name in (f"lib{name}.so.7.8",f"lib{name}.so.7.8.1"),"unexpected runtime version")
        record=inventory[name]
        run.require(record["path"]==f"/usr/lib/x86_64-linux-gnu/lib{name}.so.7.8.1" and
                    re.fullmatch(r"[0-9a-f]{64}",record["sha256"]) is not None,"invalid stock inventory")
        roster[name]=record
    run.require(set(roster)==set(inventory)==STOCK,"incomplete original linked stock runtime roster")
    return roster

def verify_records(pre,pairs,repo):
    # Inputs already checked against immutable archive SHA/CRC/member manifest.
    # This independently verifies raw outputs and historical report fields.
    for n,h in NATIVE_SHA.items():
        data=(repo/n).read_bytes()
        run.require(run.sha(data)==h and data==pre["exact-native/"+n],"original native source differs: "+n)
    source=(run.HERE/"bool001_occt_direct.cpp").read_bytes()
    run.require(run.sha(source)==DIRECT_SOURCE and source==pre["bool001_occt_direct.cpp"]==pairs["bool001_occt_direct.cpp"],
                "direct comparator source differs")
    run.require((run.HERE/"measure_process.c").read_bytes()==pre["measure_process.c"],"launcher source differs")
    raw_pre=pre["preflight/preflight-report.json"];raw_pairs=pairs["report.json"]
    run.require(run.sha(raw_pre)==PREFLIGHT_REPORT and raw_pre==pairs["preflight-report.json"],"preflight report bytes differ")
    run.require(run.sha(raw_pairs)==PAIR_REPORT,"pair report bytes differ")
    p=json.loads(raw_pre);q=json.loads(raw_pairs)
    for report in (p,q):
        run.require((report["base"],report["tree"])==(run.BASE,run.TREE),"wrong frozen native pin")
    run.require(q["complete"] is True and q["formal_wx_k100_score"] is None and q["formal_rank"] is None,
                "invalid completion or formal score claim")
    run.require(q["preflight_archive_sha256"]==PREFLIGHT_ARCHIVE and q["preflight_report_sha256"]==PREFLIGHT_REPORT
                and q["source_sha256"]==DIRECT_SOURCE,"wrong preflight/source lineage")
    binary_paths={"wx_k100_orthogonal_boolean":"exact-native/wx_k100_orthogonal_boolean",
                  "bool001_occt_direct":"preflight/bool001_occt_direct","measure_process":"preflight/measure_process"}
    actual_binary={k:run.sha(pre[v]) for k,v in binary_paths.items()}
    run.require(actual_binary==p["binary_sha256"]==q["binary_sha256"],"binary provenance differs")
    inventory=read_ldd(pre["preflight/ldd.log"].decode(),p["stock_linked_libs"])
    second={k.removeprefix("lib").removesuffix(".so.7.8.1"):v for k,v in q["linked_occt"].items()}
    run.require(second==inventory and read_ldd(pairs["bool-ldd.log"].decode(),second)==inventory,"linked runtime changed")
    run.require(p["actual_machine"]["cpu"]==q["machine"]["cpu"]==8 and 8 in p["actual_machine"]["affinity"]
                and p["actual_machine"]["platform"]==q["machine"]["platform"] and q["machine"]["exclusive"] is False,
                "wrong measurement host/pin")
    run.require(set(p["providers"])=={"native","occt"},"preflight provider roster differs")
    for provider in ("native","occt"):
        r=p["providers"][provider]
        a=parse_child(provider,pre[f"preflight/{provider}.stdout.log"].decode(),pre[f"preflight/{provider}.stderr.log"].decode())
        fields=a.pop("actual_fields");total=a.pop("total_operations");a.pop("median_ms");a.pop("p95_ms")
        run.require(r["exit"]==0 and r["total_operations"]==total and r["actual_fields"]==fields and r["rss"]==a,
                    "preflight actual fields differ")
        run.require(math.isfinite(r["controller_wall_s"]) and r["controller_wall_s"]>0,"invalid preflight wall")
    run.require(len(q["pairs"])==6,"missing original six pairs")
    parsed={"native":[],"occt":[]};last=snapshot(q["begin"])
    for i,pair in enumerate(q["pairs"],1):
        order=["native","occt"] if i%2 else ["occt","native"]
        run.require(pair["pair"]==i and pair["order"]==order and set(pair["results"])==set(order),"paired order/provider roster differs")
        for provider in order:
            prefix=f"raw/{i:02}-{provider}"
            stdout=pairs[prefix+".stdout.log"];stderr=pairs[prefix+".stderr.log"]
            a=parse_child(provider,stdout.decode(),stderr.decode())
            recorded=pair["results"][provider]
            run.require(set(recorded)==set(a)|{"host_before","host_after","stdout_sha256","stderr_sha256"},
                        "unexpected recorded child fields")
            run.require(all(recorded[k]==v for k,v in a.items()) and
                        recorded["stdout_sha256"]==run.sha(stdout) and recorded["stderr_sha256"]==run.sha(stderr),
                        "raw pair result/hash differs")
            before=snapshot(recorded["host_before"]);after=snapshot(recorded["host_after"])
            run.require(last<=before<=after,"impossible host timestamp order")
            last=after;parsed[provider].append(a)
    run.require(last<=snapshot(q["end"]),"impossible final host snapshot")
    final={k:aggregate(v) for k,v in parsed.items()}
    run.require(final==q["summary"],"aggregate does not replay exactly")
    return dict(preflight_verified=True,pairs_verified=6,summary=final,
                machine=q["machine"],begin=q["begin"],end=q["end"],source_sha256=DIRECT_SOURCE,
                recorded_report_sha256=PAIR_REPORT,recorded_archive_sha256=PAIR_ARCHIVE,
                recorded_scope=q["scope"],formal_wx_k100_score=None,formal_rank=None,
                replay_mode="offline historical evidence verification; no new timing or binary execution")

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--repo",type=Path,default=run.HERE.parent.parent)
    ap.add_argument("--preflight",type=Path,required=True)
    ap.add_argument("--pairs",type=Path,required=True)
    args=ap.parse_args();repo=args.repo.resolve()
    source=run.verify_source(repo)
    run.require(set(source["laboratory_source"])==run.LAB_PATHS|run.BOOL_PATHS,"exact nine-path BOOL lab required")
    pre=run.checked_zip(args.preflight,PREFLIGHT_ARCHIVE)
    pairs=run.checked_zip(args.pairs,PAIR_ARCHIVE)
    result=verify_records(pre,pairs,repo)
    run.require(run.verify_source(repo)==source,"lab source changed during offline verification")
    result["verifier_source"]=source
    print(json.dumps(result,indent=2,sort_keys=True))
if __name__=="__main__":main()
