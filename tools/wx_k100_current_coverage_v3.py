"""Additive current-coverage comparison of exact frozen case IDs, not the historic score."""
import argparse,copy,hashlib,importlib.util,json,math,pathlib,sys
import subprocess,re
import wx_k100_frozen_operation_suite_v2 as legacy
G18='G18-offset-refused'
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def load(p):return json.loads(p.read_text())
def finite_bound(x,maximum):
 return type(x) in (float,int) and math.isfinite(x) and 0<=x<=maximum
def aggregate(baseline,current,source):
 if not isinstance(source,str) or not re.fullmatch(r"[0-9a-f]{40}",source):raise ValueError("invalid source SHA")
 if baseline.get('schema')!='WX-K100-frozen-expanded-operation-suite-v2' or baseline.get('occt_version')!='7.8.1.1':raise ValueError('wrong fixed historical report')
 # Same strict immutable expected case inventory/dispositions used by the original v2 aggregator.
 am,an=legacy._validate_cases(baseline['frozen_original_cases'],legacy.ORIGINAL,('group','id'),('operation','native','occt','matched_pass'))
 bm,bn=legacy._validate_cases(baseline['supplemental_cases'],legacy.SUPPLEMENTAL,('id',),('operation','native_status','occt_status','matched'))
 if (am,bm,an,bn)!=(12,4,13,6) or baseline['matched_operations_passed']!=16 or baseline['measured_nonmatched_cases']!=3 or baseline['formal_wx_k100_score'] is not None or baseline['formal_rank'] is not None:raise ValueError('frozen v2 baseline changed')
 if current.get('schema')!='WX-G18-offset-current-native-capability-proof-v1' or current.get('actual_source')!=source or current.get('occt_version')!='7.8.1.1' or current.get('original_case_id')!=G18:raise ValueError('wrong current G18 source')
 expected={'target':{'center_mm':[0.,0.],'radius_mm':2.,'z_mm':[0.,3.]},'tool':{'center_mm':[.5,0.],'radius_mm':1.,'z_mm':[0.,3.]}}
 if current['source_geometry']!=expected or current['native_tolerance_mm']!=1e-7 or current['frozen_gap_mm']!=1e-8 or current['frozen_rel_volume']!=1e-9 or current['current_native_operator']!='offset_cylinder_through_difference (existing bounded native exact operator)' or current['current_same_input_matched'] is not True:raise ValueError('same-input canonical scope or tolerance mismatch')
 if current['native_topology']['faces']!=10 or current['native_topology']['edges']!=24 or current['native_topology']['vertices']!=16 or current['native_topology']['genus']!=1 or current['native_topology']['euler']!=0 or not finite_bound(current['native_topology']['whole_edge_certificate_mm'],1e-7):raise ValueError('native topology or whole-edge certificate')
 lo,hi=current['native_volume_bounds_mm3'];analytic=current['analytic_volume_mm3']
 if not (all(math.isfinite(v) for v in (lo,analytic,hi)) and 0<lo<=analytic<=hi and abs(analytic-9*math.pi)<1e-13 and finite_bound(current['actual_volume_relative_error'],1e-9)):raise ValueError('unchanged native interval and OCCT volume criterion')
 if set(current['occt_stages'])!={'target','tool','result'}:raise ValueError('missing actual stage geometry')
 for n,x in current['occt_stages'].items():
  if not all(finite_bound(x[k],1e-8) for k in ('max_source_surface_gap_mm','max_source_boundary_gap_mm','max_physical_edge_gap_mm')):raise ValueError('unchanged fixed physical residual criterion')
  if (x['surface_stations'],x['boundary_stations'],x['physical_edge_stations']) != ((1406,408,288) if n=='result' else (746,204,144)):raise ValueError('missing actual stations')
 if current['classifications']!={'inside':72,'outside':412,'boundary':2}:raise ValueError('exact actual classified witness inventory mismatch')
 # No silent substitution: original historic case remains inside new evidence row.
 out=copy.deepcopy(baseline)
 supp=[c for c in out['supplemental_cases'] if c['id']==G18]
 assert len(supp)==1
 c=supp[0];history=copy.deepcopy(c)
 assert history['native_status']=='refused-axis-mismatch' and history['matched'] is False
 c['current_capability_route']='offset_cylinder_through_difference'
 c['legacy_frozen_disposition']=history
 c['native_status']='accepted';c['occt_status']='accepted';c['matched']=True
 c['same_original_operands_and_thresholds']=True
 out['schema']='WX-K100-current-coverage-same-fixed-cases-v3'
 out['historical_frozen_matched_operations_passed']=16;out['historical_frozen_measured_nonmatched_cases']=3
 out['matched_operations_passed']=sum(x['matched_pass']for x in out['frozen_original_cases'])+sum(x['matched']for x in out['supplemental_cases'])
 out['measured_nonmatched_cases']=19-out['matched_operations_passed']
 assert out['matched_operations_passed']==17 and out['measured_nonmatched_cases']==2
 out['formal_wx_k100_score']=None;out['formal_rank']=None
 out['actual_source']=source
 out['remaining_nonmatches']=[dict(id='quarter_collapse',reason='singular offset; native valid refusal, comparator constructed singular'),dict(id='G20-zero-refused',reason='invalid zero-length extrusion; both refuse')]
 out['scope']='Current separate capability coverage on the exact same fixed19 input IDs and identical acceptance thresholds, one G18 bounded canonical native route newly measured. Original frozen v2 history remains immutable; no formal score, rank, or Parasolid parity.'
 return out
def run(output,toolchain):
 root=pathlib.Path(__file__).resolve().parent.parent
 source=subprocess.check_output(["git","rev-parse","HEAD"],cwd=root,text=True).strip()
 if subprocess.check_output(["git","status","--porcelain","--untracked-files=no"],cwd=root,text=True).strip():
  raise ValueError("tracked benchmark source is dirty")
 output.mkdir(parents=True,exist_ok=False)
 historical=output/"historical-v2"
 legacy.run(historical,toolchain)
 for case,example,checker in (
   ("specialized","wx_g18_offset_current_native","occt_g18_offset_current_reference.py"),
   ("general-flush","wx_g18_flush_current_native","occt_g18_flush_current_reference.py"),
 ):
  p=output/case
  subprocess.run(["cargo","+"+toolchain,"run","--release","--example",example,"--",str(p)],cwd=root,check=True)
  subprocess.run([sys.executable,str(root/"tools"/checker),str(p),source],cwd=root,check=True)
 historical_path=historical/"frozen-operation-suite-v2.json"
 current_path=output/"specialized"/"g18-current-capability-report.json"
 general_path=output/"general-flush"/"g18-general-flush-current-report.json"
 general=load(general_path)
 if general["actual_source"]!=source or general["same_input_physical_comparison_pass"] is not True:
  raise ValueError("generic flush proof is missing")
 x=aggregate(load(historical_path),load(current_path),source)
 x["historical_report_sha256"]=sha(historical_path)
 x["current_g18_capability_report_sha256"]=sha(current_path)
 x["generic_flush_diagnostic_sha256"]=sha(general_path)
 x["generic_flush_diagnostic"]="same input physical comparator accepted; not a second matched case, no specialized interval asserted"
 (output/"current-coverage-v3.json").write_text(json.dumps(x,indent=2,allow_nan=False)+"\n")
 print("historical frozen 16/19; separate current fixed-case 17/19; formal score/rank null")
 return x
if __name__=="__main__":
 p=argparse.ArgumentParser()
 p.add_argument("--output",type=pathlib.Path,required=True)
 p.add_argument("--toolchain",default="1.101.0")
 a=p.parse_args();run(a.output.resolve(),a.toolchain)
