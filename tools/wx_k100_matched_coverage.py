#!/usr/bin/env python3
"""B40: auditable B36/B38 matched coverage, never an official score."""
import argparse
import copy
import csv
import hashlib
import json
from pathlib import Path
import re
import wxpanel_benchmark as panel

ROOT = Path(__file__).resolve().parents[1]
CATEGORIES = {"Mathematical accuracy":10,"Surface continuity/fairness":15,"Topology":15,
              "Booleans":10,"Blending/offsetting/trimming":10,"Performance":10,
              "Numerical stability":10,"Design intent/constraints":10,"Interoperability":5,"Memory/scalability":5}
PANEL_TAGS = {"WXPANEL-V1-P001":["Mathematical accuracy"],
              "WXPANEL-V1-P002":["Surface continuity/fairness","Design intent/constraints"],
              "WXPANEL-V1-P003":["Topology","Blending/offsetting/trimming"],
              "WXPANEL-V1-P004":["Mathematical accuracy","Blending/offsetting/trimming"],
              "WXPANEL-V1-N001":["Topology","Blending/offsetting/trimming"]}
TRIM_TAGS=["Surface continuity/fairness","Topology","Blending/offsetting/trimming"]
TRIM_NEGATIVE_TAGS=["Topology","Blending/offsetting/trimming"]
TARGETS={"distance_mm":1e-8,"normal_angle_deg":.1,"shape_operator_gap_per_mm":1e-7}
TRIM_CASES=("closed-loop-forward","closed-loop-reverse","negative-displaced-closed-curve","negative-reversed-first-correspondence")
NATIVE="witness-x-native"
OCCT="occt"
STATUSES=("pass","fail","refused","preflight_refused","unsupported","unavailable")
PUBLISHED_B36="6181499d6bddd59cae5b5f6301a445ca0fb589ab857bd88cd76a896879d781e7"

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def hash_object(value):
    return panel.sha(panel.canonical(value).encode())

def require(condition,message):
    if not condition:
        raise ValueError(message)

def number(value,label):
    return panel.nonnegative_number(value,label)

def load_json(path):
    return panel.strict_json(path.read_text())

def protocol_records(path):
    found={}
    for line in path.read_text().splitlines():
        m=re.match(r"^\|\s*([^|]+?)\s*\|\s*(\d+)\s*\|",line)
        if m and m.group(1) in CATEGORIES:
            require(m.group(1) not in found,"duplicate normative protocol category")
            found[m.group(1)]=int(m.group(2))
    require(found==CATEGORIES,"owner-approved WX-K100 category weights changed; review protocol")
    return {"sha256":digest(path),"categories":found,"scope":"Protocol v0.1 is an initial harness, not complete normative suite."}

def provider_id(raw):
    return OCCT if raw=="occt-existing-reference" else raw

def record(family,case_id,requirement,provider,version,input_sha,acceptance_sha,categories):
    return {"family":family,"case_id":case_id,"requirement":requirement,
            "requirement_id":f"{family}:{case_id}:{requirement}",
            "provider":provider,"provider_version":version,"input_sha256":input_sha,
            "acceptance_sha256":acceptance_sha,"categories":list(categories),
            "status":None,"expected":None,"observed":None,"acceptance_passed":False,
            "measured_geometry":False,"measured_execution":False,"execution_ids":[],
            "absolute_metrics":{},"timing":None,"proof_scope":None,"evidence_kind":None,"reason":""}

def validate_panel_rows(path,input_hash,acceptances):
    rows=[];seen=set()
    with path.open(newline="",encoding="utf-8") as handle:
        reader=csv.DictReader(handle)
        require(tuple(reader.fieldnames or [])==panel.FIELDS,"bad B38 trial CSV header")
        for r in reader:
            require(None not in r and all(x is not None for x in r.values()),"bad B38 field count")
            fid=r["fixture_id"]
            require(fid in panel.SPECS and r["provider"] and r["provider_version"],"unknown B38 fixture/provider")
            require(r["fixture_input_sha256"]==input_hash and r["acceptance_sha256"]==acceptances[fid],"unmatched B38 input/acceptance fingerprint")
            require(r["expected"]==panel.SPECS[fid][0],"B38 unexpected disposition")
            trial=panel.integer(r["trial"],"B38 trial")
            key=(r["provider"],fid,trial)
            require(key not in seen,"duplicate B38 provider/fixture/trial");seen.add(key)
            status=r["status"]
            require(status in panel.STATUSES,"unknown B38 trial status")
            if status=="measured":
                require(trial>0 and r["observed"]==r["expected"] and r["valid"]=="true","B38 measured invalid disposition")
                require(r["evidence"] in {"local_subprocess","external_csv"},"unverified B38 evidence kind")
                require((r["provider"]==NATIVE)==(r["evidence"]=="local_subprocess"),"B38 provider/evidence mismatch")
                for k in ("wall_ns","peak_rss_kib","stations"):panel.integer(r[k],k,1)
                require(panel.metric_pass(fid,panel.strict_json(r["metrics_json"])),"B38 metric exceeded tolerance")
                for k in ("os","arch","cpu","toolchain","profile","measurement","environment_id","artifact_sha256"):
                    require(bool(r[k]),f"missing B38 provenance {k}")
                for k in ("environment_id","artifact_sha256"):
                    require(len(r[k])==64 and all(c in "0123456789abcdef" for c in r[k]),f"invalid B38 {k}")
            else:
                require(bool(r["reason"]) and not any(r[k] for k in ("observed","valid","metrics_json","wall_ns","peak_rss_kib","stations")),"unmeasured B38 row invented observations")
                if status!="failed":require(trial==0,"B38 absence trial must be zero")
            rows.append(r)
    require(rows,"empty B38 evidence")
    return rows

def panel_records(trials_path,summary_path):
    input_hash,acceptances=panel.hashes()
    summary=load_json(summary_path)
    require(summary["fixture_version"]==panel.VERSION and summary["fixture_input_sha256"]==input_hash and summary["acceptance_sha256"]==acceptances,"B38 summary fingerprint mismatch")
    rows=validate_panel_rows(trials_path,input_hash,acceptances)
    computed=panel.summaries(rows)
    require(computed==summary["results"],"B38 summary not reproducible from raw trials")
    env=summary["native_environment"];env_id=hash_object(env);expected_trials=summary["trials"]
    require(isinstance(expected_trials,int) and not isinstance(expected_trials,bool) and expected_trials>0,"invalid B38 trial count")
    for r in rows:
        if r["provider"]==NATIVE and r["status"]=="measured":
            require(r["environment_id"]==env_id and r["measurement"]==env["measurement"] and r["profile"]==env["profile"],"B38 native environment fingerprint mismatch")
    records=[]
    for s in computed:
        raw,fid=s["provider"],s["fixture_id"]
        group=[r for r in rows if r["provider"]==raw and r["fixture_id"]==fid]
        measured=[r for r in group if r["status"]=="measured"]
        absent=[r for r in group if r["status"] in {"unsupported","unavailable"}]
        require(not absent or len(group)==1,"B38 absence cannot coexist with trial rows")
        p=provider_id(raw);versions=sorted({r["provider_version"] for r in group})
        r=record(panel.VERSION,fid,"frozen-operation",p,"; ".join(versions),input_hash,acceptances[fid],PANEL_TAGS[fid]+["Performance","Memory/scalability"])
        r.update(expected=panel.SPECS[fid][0],raw_provider=raw,evidence_kind=s["evidence"],
                 proof_scope="frozen B37 fixture, isolated process timing",reason=s["reason"],
                 measured_execution=bool(measured),measurement_trials=len(measured),
                 source_artifact_sha256=sorted({x["artifact_sha256"] for x in measured}))
        if measured:
            require(all(x["observed"]==r["expected"] for x in measured),"B38 observed disposition mismatch")
            r["observed"]=r["expected"];r["execution_ids"]=[r["requirement_id"]+":"+p]
            m={}
            for row in measured:
                for name,v in panel.strict_json(row["metrics_json"]).items():
                    if name not in m or v["value"]>m[name]["value"]:m[name]=v
            r["absolute_metrics"]=m;r["measured_geometry"]=r["expected"]=="accept"
            complete=len(measured)==len(group) and s["provenance_count"]==1
            if raw==NATIVE:
                require(len(measured)<=expected_trials,"B38 too many native trials")
                complete &= len(measured)==expected_trials
            if complete:
                r["status"]="pass" if r["expected"]=="accept" else "refused";r["acceptance_passed"]=True
                r["timing"]={"scope":"isolated process including launch and validation","profile":measured[0]["profile"],
                    "measurement":measured[0]["measurement"],"environment_id":measured[0]["environment_id"],
                    "wall_median_ms":s["wall_median_ms"],"wall_p95_nearest_rank_ms":s["wall_p95_nearest_rank_ms"],
                    "peak_rss_kib":s["peak_rss_kib"],"measured_trials":len(measured)}
            else:r["status"]="fail";r["reason"]+="; incomplete/inconsistent timing series"
        else:
            r["status"]=s["statuses"][0] if len(s["statuses"])==1 else "unavailable"
            if r["status"]=="failed":r["status"]="fail"
        records.append(r)
    return records,{"fixture_input_sha256":input_hash,"acceptance_sha256":acceptances,
        "raw_trials_sha256":digest(trials_path),"summary_sha256":digest(summary_path),
        "native_environment":env,"measurement_trials_requested":expected_trials,"warmups":summary["warmups"],
        "provider_source_versions":sorted({r["provider_version"] for r in rows if r["status"]=="measured"}),
        "geometry_source_sha256":digest(ROOT/"examples/wx_k100_panel_fixture_matrix.rs")}

def trim_requests(path):
    req=[panel.strict_json(line) for line in path.read_text().splitlines() if line.strip()]
    require(tuple(r["source_id"] for r in req)==TRIM_CASES[:2],"B36 original fixture IDs changed")
    displaced=copy.deepcopy(req[0]);displaced["source_id"]=TRIM_CASES[2]
    for p in displaced["curve"]["poles_mm"]:p[2]+=.001
    wrong=copy.deepcopy(req[0]);wrong["source_id"]=TRIM_CASES[3];wrong["correspondence"][0]["reverse"]=True
    return {r["source_id"]:r for r in [*req,displaced,wrong]}

def trim_metric(m,order):
    count=m["stations"]
    require(isinstance(count,int) and not isinstance(count,bool) and count>0,"B36 invalid station count")
    return {"gap":{"value":number(m["gap_mm"],"B36 gap"),"unit":"mm","limit":TARGETS["distance_mm"]},
        "normal":{"value":number(m["normal_angle_deg"],"B36 normal"),"unit":"deg","limit":TARGETS["normal_angle_deg"]},
        "shape":{"value":number(m["shape_operator_gap_per_mm"],"B36 shape"),"unit":"1/mm","limit":TARGETS["shape_operator_gap_per_mm"] if order=="G2" else None},"stations":count}

def trim_pass(m):
    return all(x["limit"] is None or x["value"]<=x["limit"] for x in m.values() if isinstance(x,dict))

def trim_records(evidence_path,fixture_path):
    data=load_json(evidence_path);evidence_digest=digest(evidence_path);family_hash=digest(fixture_path)
    if evidence_path.resolve()==(ROOT/"docs/evidence/x04-matched-trim-metrics.json").resolve():
        require(evidence_digest==PUBLISHED_B36,"published B36 recorded evidence digest changed")
    require(data["fixture_sha256"]==family_hash,"B36 original fixture fingerprint mismatch")
    require(data["targets"]==TARGETS and data["stations_per_arc"]==65,"B36 target or sampling change")
    requests=trim_requests(fixture_path);cases=data["cases"]
    require(tuple(c["source_id"] for c in cases)==TRIM_CASES,"B36 evidence case IDs changed")
    records=[]
    for c in cases:
        fid=c["source_id"];case_hash=hash_object(requests[fid]);inp=c["input"]
        input_gap=number(inp["max_source_curve_lift_gap_mm"],"B36 input correspondence")
        native=c["native"];occt=c["occt"]
        if fid in TRIM_CASES[:2]:
            require(inp["status"]=="admitted" and input_gap<=TARGETS["distance_mm"] and inp["retained_brep_valid"] is True and inp["retained_edges"]==4,"B36 admitted source not valid")
            require(native["status"]=="success","B36 native positive result absent")
            require(isinstance(occt,list) and [x["order"] for x in occt]==["G1","G2"],"B36 missing requested OCCT orders")
            for order,o in zip(("G1","G2"),occt):
                acceptance_hash=hash_object({"order":order,"targets":TARGETS,"family":family_hash,"scope":"original-boundary correspondence and valid output"})
                r=record("B36-original-trim",fid,order,NATIVE,"Rust 1.101.0",case_hash,acceptance_hash,TRIM_TAGS)
                metrics={k:trim_metric(native[k],order) for k in ("measured","cap_summary","spoke_summary")}
                require(all(v["stations"]==520 for v in metrics.values()),"B36 native station coverage changed")
                passflag=native["brep_all_faces_valid"] is True and all(trim_pass(v) for v in metrics.values())
                require(native["passes_"+order] is passflag,"B36 native acceptance flag inconsistent")
                valid=passflag and native["sewn_valid"] is True and native["sewn_faces"]==native["patches"]==9 and native["sewn_shells"]==1 and native["free_edges"]==8
                r.update(expected="accept",observed="success",status="pass" if valid else "fail",
                    acceptance_passed=valid,measured_geometry=True,measured_execution=True,execution_ids=[f"native:{fid}:exact-G2"],
                    absolute_metrics=metrics,output_validity={"all_faces_valid":native["brep_all_faces_valid"],"sewn_valid":native["sewn_valid"],"open_shells":native["sewn_shells"],"free_edges":native["free_edges"]},
                    evidence_kind="independent_OCCT_reconstruction_of_native_NURBS",
                    proof_scope="one actual native G2 execution, evaluated under G1 and G2 targets; 520 outer + 520 cap + 520 spoke stations")
                records.append(r)
                q=record("B36-original-trim",fid,order,OCCT,data["ocp_version"],case_hash,acceptance_hash,TRIM_TAGS)
                require(o["is_done"] is True and "measured" in o,"B36 expected actual OCCT returned-face evidence")
                m=trim_metric(o["measured"],order);require(m["stations"]==260,"B36 OCCT station coverage changed")
                qpass=o["brep_valid"] is True and trim_pass(m)
                require((o["outcome"]=="pass")==qpass and o["outcome"] in {"pass","returned geometry fails matched acceptance"},"B36 independent OCCT outcome inconsistent")
                q.update(expected="accept",observed="returned geometry",status="pass" if qpass else "fail",acceptance_passed=qpass,
                    measured_geometry=True,measured_execution=True,execution_ids=[f"occt:{fid}:{order}"],
                    absolute_metrics={"measured":m},output_validity={"brep_valid":o["brep_valid"],"faces":o["faces"],"output_edges":o["output_edges"]},
                    provider_self_report=o["occt_self_report"],evidence_kind="actual_independent_OCCT_with_original_edges",
                    proof_scope="actual MakeFilling requested order, one output face, 260 mapped original-boundary stations",
                    timing={"single_run_elapsed_ms":number(o["elapsed_ms"],"B36 elapsed"),"comparable":False,"scope":"one construction/measurement observation, not B38 timing"})
                records.append(q)
        else:
            require(inp["status"]=="refused mismatched original curve/pcurve" and input_gap>TARGETS["distance_mm"],"B36 negative preflight invalid")
            require(native["status"]=="refused" and native["error"]["code"]=="tolerance_exceeded" and native["error"]["source_id"]==fid and native["error"]["target"]==TARGETS["distance_mm"],"B36 native expected refusal missing")
            observed=number(native["error"]["observed"],"B36 native refusal gap")
            require(observed>TARGETS["distance_mm"],"B36 native negative did not exceed tolerance")
            acceptance_hash=hash_object({"family":family_hash,"expected":"refuse mismatch","distance_mm":TARGETS["distance_mm"]})
            r=record("B36-original-trim",fid,"input-refusal",NATIVE,"Rust 1.101.0",case_hash,acceptance_hash,TRIM_NEGATIVE_TAGS)
            r.update(expected="refuse",observed="native API refused",status="refused",acceptance_passed=True,measured_execution=True,
                execution_ids=[f"native:{fid}:refusal"],absolute_metrics={"input_mismatch":{"value":observed,"unit":"mm","limit":TARGETS["distance_mm"],"relation":"expected exceeds"}},
                evidence_kind="native_API_typed_refusal",proof_scope="native operation refused before returning geometry")
            records.append(r)
            require(isinstance(occt,dict) and occt["outcome"]=="input correspondence refused by independent preflight; OCCT solver not called","B36 negative OCCT preflight declaration changed")
            q=record("B36-original-trim",fid,"input-refusal",OCCT,data["ocp_version"],case_hash,acceptance_hash,TRIM_NEGATIVE_TAGS)
            q.update(expected="refuse",observed="independent input preflight refused; solver not called",status="preflight_refused",
                absolute_metrics={"input_mismatch":{"value":input_gap,"unit":"mm","limit":TARGETS["distance_mm"],"relation":"expected exceeds"}},
                evidence_kind="independent_preflight_only",proof_scope="not an OCCT solver run or solver refusal")
            records.append(q)
    return records,{"fixture_sha256":family_hash,"evidence_sha256":evidence_digest,"published_evidence_sha256":PUBLISHED_B36,
        "matches_published_evidence":evidence_digest==PUBLISHED_B36,"targets":TARGETS,"stations_per_arc":65,
        "reference_script_sha256":digest(ROOT/"tools/occt_matched_trim_reference.py"),"ocp_version":data["ocp_version"],"reference_resolution":data["occt_resolution"]}

def matched_requirements(records):
    result=[]
    for key in sorted({r["requirement_id"] for r in records}):
        group=[r for r in records if r["requirement_id"]==key]
        native=[r for r in group if r["provider"]==NATIVE and r["measured_geometry"]]
        peers=[r for r in group if r["provider"]!=NATIVE and r["measured_geometry"]]
        for n in native:
            for p in peers:
                require((n["input_sha256"],n["acceptance_sha256"])==(p["input_sha256"],p["acceptance_sha256"]),"unmatched requirement aggregated")
                result.append({"requirement_id":key,"native_status":n["status"],"peer":p["provider"],"peer_status":p["status"],
                    "same_input_and_acceptance":True,"identical_sampling_and_execution":False,"comparison_ready":False,"rank":None,
                    "matched_categories":["Surface continuity/fairness","Blending/offsetting/trimming"] if n["family"]=="B36-original-trim" else PANEL_TAGS[n["case_id"]],
                    "reason":"matched original geometry and limits; different sampling/output construction or externally attested runtime"})
    return result

def category_status(r,category):
    if category=="Topology" and r["family"]=="B36-original-trim" and r["expected"]=="accept":
        v=r.get("output_validity",{})
        if r["provider"]==NATIVE:
            return "pass" if (v.get("all_faces_valid") is True and v.get("sewn_valid") is True and v.get("open_shells")==1 and v.get("free_edges")==8) else "fail"
        if r["provider"]==OCCT:
            return "pass" if v.get("brep_valid") is True and v.get("faces")==1 and v.get("output_edges")==4 else "fail"
    return r["status"]

def category_coverage(records,matched):
    providers=sorted({r["provider"] for r in records});result=[]
    for category,weight in CATEGORIES.items():
        cells=[]
        for provider in providers:
            group=[r for r in records if r["provider"]==provider and category in r["categories"]]
            counts={status:sum(category_status(r,category)==status for r in group) for status in STATUSES}
            measured_execs={i for r in group if r["measured_execution"] for i in r["execution_ids"]}
            measured_geometry={i for r in group if r["measured_geometry"] for i in r["execution_ids"]}
            cells.append({"provider":provider,"requirements_observed":len(group),"measured_geometry_requirements":sum(r["measured_geometry"] for r in group),
                "distinct_measured_geometry_executions":len(measured_geometry),"distinct_measured_api_executions":len(measured_execs),
                "overall_operation_fail_requirements":sum(r["status"]=="fail" for r in group),**counts,
                "coverage_note":"observed selected evidence only" if group else "no evidence in B36/B38 selected families"})
        ids={r["requirement_id"] for r in records if category in r["categories"]}
        match_count=sum(m["requirement_id"] in ids and category in m["matched_categories"] for m in matched)
        result.append({"category":category,"normative_weight_metadata":weight,"normative_complete":False,
            "matched_input_acceptance_observations":match_count,"providers":cells})
    return result

def aggregate(trials,summary,trim_evidence,trim_fixture,protocol):
    normative=protocol_records(protocol);b38,b38_proof=panel_records(trials,summary);b36,b36_proof=trim_records(trim_evidence,trim_fixture)
    records=b38+b36
    require(len({(r["requirement_id"],r["provider"]) for r in records})==len(records),"duplicate coverage requirement")
    matched=matched_requirements(records)
    return {"schema":"WX-K100-matched-coverage-v1","official_score":None,
        "official_score_reason":"Normative WX-K100 protocol is an initial harness; B36/B38 selected families not full normative coverage. No rank.",
        "rank":None,"weights_not_used_as_score":True,
        "counting_policy":"Distinct fixture requirement observations and deduplicated solver/API executions; no summing categories or multiplying timing trials. Negative preflight is not a solver refusal. B36 valid topology is separate from failed continuity acceptance; topology construction is not matched between native and OCCT.",
        "protocol":normative,"sources":{"B38":b38_proof,"B36":b36_proof},"matched_requirements":matched,
        "categories":category_coverage(records,matched),"records":records}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--panel-trials",type=Path,default=ROOT/"docs/fixtures/results/wxpanel-v1-release-20261229-trials.csv")
    p.add_argument("--panel-summary",type=Path,default=ROOT/"docs/fixtures/results/wxpanel-v1-release-20261229-summary.json")
    p.add_argument("--trim-evidence",type=Path,default=ROOT/"docs/evidence/x04-matched-trim-metrics.json")
    p.add_argument("--trim-fixture",type=Path,default=ROOT/"crates/witness-x-surfacing-adapter/tests/fixtures/closed_trim_ring_requests.jsonl")
    p.add_argument("--protocol",type=Path,default=ROOT/"docs/wx-k100-protocol.md")
    p.add_argument("--output",type=Path,required=True);args=p.parse_args()
    result=aggregate(args.panel_trials,args.panel_summary,args.trim_evidence,args.trim_fixture,args.protocol)
    args.output.mkdir(parents=True,exist_ok=True)
    (args.output/"coverage.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    fields=["category","normative_weight_metadata","provider","requirements_observed","measured_geometry_requirements",
            "distinct_measured_geometry_executions","distinct_measured_api_executions","overall_operation_fail_requirements",
            *STATUSES,"normative_complete","matched_input_acceptance_observations","coverage_note"]
    with (args.output/"coverage.csv").open("w",newline="") as handle:
        writer=csv.DictWriter(handle,fieldnames=fields);writer.writeheader()
        for c in result["categories"]:
            for row in c["providers"]:
                writer.writerow({**{k:c[k] for k in ("category","normative_weight_metadata","normative_complete","matched_input_acceptance_observations")},**row})
    print("WX-K100 matched coverage: official_score=null rank=null; selected B36/B38 evidence, not normative completeness")
    for c in result["categories"]:
        print(c["category"],"matched_input_acceptance_observations",c["matched_input_acceptance_observations"])
        for r in c["providers"]:
            print(" ",r["provider"],"requirements",r["requirements_observed"],"measured_geometry",r["measured_geometry_requirements"],"pass",r["pass"],"fail",r["fail"],"refused",r["refused"],"preflight_refused",r["preflight_refused"],"unsupported",r["unsupported"],"unavailable",r["unavailable"],"overall_operation_fail",r["overall_operation_fail_requirements"])
    return 0

if __name__=="__main__":
    raise SystemExit(main())
