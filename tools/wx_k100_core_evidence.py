#!/usr/bin/env python3
"""Audit C05 and C36 measured results without changing earlier published scores."""
import argparse
import hashlib
import json
from pathlib import Path

import wx_k100_additive_coverage as previous

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / 'docs/evidence'
PRIOR = EVIDENCE / 'wx-k100-additive-coverage-with-stability-v1.json'
BOOLEAN = EVIDENCE / 'x04-occt-matched-curved-boolean.json'
ELLIPSE = EVIDENCE / 'x04-occt-ellipse-lens-summary.json'
PINNED = {
    str(BOOLEAN.relative_to(ROOT)): '3579b222fbbb4b1ae31e9c9b1e3f836e8cb9d224bcca50352767718c185c04d4',
    str(ELLIPSE.relative_to(ROOT)): '31145ba8f2c5ad243f62c8be67ac68f5edccadafac4148ae750ec2ed27b12433',
    str(PRIOR.relative_to(ROOT)): 'd9c2beb06b945758276ae097c95c96e5fbbe3745292da23eeb5f0af5d5a0903c',
    'docs/x04-occt-matched-curved-boolean.md': '179d97c1fd9be1c459a1efb9b2d2c06fafce2f2262c9f7957fa71a8b9b2315a0',
    'docs/x04-occt-ellipse-lens-reference.md': 'd2d4c1ef0d381757a19248a736aa7b6a47aed695533fdcf8e1f55046bcc70039',
}
BLOBS = {
    'tools/occt_matched_curved_boolean.py': '8ae5cd1a29aef344bcef42352767c3a231bbdf13',
    'examples/wx_k100_matched_curved_boolean.rs': '0f7331db91b3b27fcd02d3478ec831759e524431',
    'tools/occt_ellipse_lens_reference.py': '9b54e4ed686e307605025611d8fd105e605c6443',
    'examples/wx_k100_ellipse_lens_reference.rs': '1a66e91033a8928d0a0a58d8a9572c6e9fd895d9',
}
require = previous.base.require
number = previous.base.number


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def checked(path, expected):
    require(sha(path) == expected, f'pinned evidence mismatch: {path.name}')
    return previous.base.load_json(path)


def topology(model):
    inv = model['inventory']
    require(len(inv) == 5 and all(type(v) is int and v > 0 for v in inv), 'invalid inventory')
    require(inv[:2] == [1, 1] and model['valid'] is True and model['closed'] is True, 'not one closed valid solid')
    require(not model.get('load_diagnostics') and not model.get('transfer_diagnostics'), 'import diagnostics')
    return inv


def volume(model, analytic, recorded):
    actual = number(model['volume_mm3'], 'actual volume')
    err = number(recorded, 'recorded absolute volume error')
    require(actual > 0 and err >= 0 and err == abs(actual - analytic) and err / analytic <= 1e-9, 'volume acceptance failed')
    return err


def audit_booleans(path=BOOLEAN):
    d = checked(path, PINNED[str(BOOLEAN.relative_to(ROOT))])
    require(set(d) == {'summary','operand_readback','cases','input_output_sha256'}, 'unexpected Boolean record')
    summary = d['summary']; hashes = d['input_output_sha256']
    require(summary['version'] == '7.8.1.1' and summary['cases'] == summary['accepted'] == summary['actual_independent_operations_passed'] == 6, 'actual operation count')
    require(len(hashes) == 24 and all(previous.sha_hex(v) for v in hashes.values()), 'invalid file hash registry')
    wanted = {(axis, op) for axis in (0, 1) for op in ('union','intersection','difference')}
    exact = {'union': 9., 'intersection': 7., 'difference': 1.}
    required = {'manifest.csv','native-samples.csv'}
    operand_keys = {f'axis{axis}-{op}.stp' for axis in (0,1) for op in ('a','b')}
    require(set(d['operand_readback']) == operand_keys, 'missing original STEP operands')
    for name, model in d['operand_readback'].items():
        require(topology(model) == [1,1,6,12,8] and abs(number(model['volume_mm3'],'operand volume')-8.) <= 8e-9, 'operand import mismatch')
        required.add(name)
    rows=[]
    for c in d['cases']:
        key=(c['axis'],c['operation']); require(key in wanted, 'duplicate/unknown modeling observation'); wanted.remove(key)
        axis,op=key; f=f'axis{axis}-{op}.stp'; r='occt-'+f; st=r.replace('.stp','-stations.csv')
        require((c['file'],c['reference_file'],c['reference_stations_file'],c['operand_a'],c['operand_b'])==(f,r,st,f'axis{axis}-a.stp',f'axis{axis}-b.stp'),'operand/result identity mismatch')
        required.update((f,r,st)); analytic=number(c['analytic_volume_mm3'],'analytic volume');require(analytic==exact[op], 'wrong analytic operation volume')
        ni,ri=topology(c['native']),topology(c['reference'])
        ne=volume(c['native'],analytic,c['native_volume_error_mm3']); re=volume(c['reference'],analytic,c['reference_volume_error_mm3'])
        fg=number(c['native_to_reference_gap_mm'],'forward gap'); rg=number(c['reference_to_native_gap_mm'],'reverse gap');require(0<=fg<=.001 and 0<=rg<=.001,'gap acceptance failed')
        ns,rs=c['native_stations'],c['reference_stations']
        for counts,total,inv in ((c['native_stations_per_face'],ns,ni),(c['reference_stations_per_face'],rs,ri)):
            require(len(counts)==inv[2] and all(type(n) is int and n>=8 for n in counts) and sum(counts)==total, 'missing trimmed-face samples')
        cl=c['analytic_classification'];require(cl['stations']==276 and cl['inside']+cl['outside']==276 and cl['inside']=={'union':80,'intersection':40,'difference':20}[op],'independent classification mismatch')
        rows.append({'fixture_id':f'axis{axis}-{op}','operation':op,'status':'pass','same_operand_file_sha256':[hashes[c['operand_a']],hashes[c['operand_b']]],'native_inventory':ni,'occt_inventory':ri,'topology_identical':ni==ri,'analytic_volume_mm3':analytic,'native_volume_error_mm3':ne,'occt_volume_error_mm3':re,'forward_gap_mm':fg,'reverse_gap_mm':rg,'native_stations':ns,'occt_stations':rs,'analytic_classification_stations':276})
    require(not wanted and set(hashes)==required,'incomplete matched roster or file hash registry')
    require(len(rows)==6 and sum(x['native_stations'] for x in rows)==summary['source_stations'] and sum(x['occt_stations'] for x in rows)==summary['reverse_stations'] and sum(x['analytic_classification_stations'] for x in rows)==summary['analytic_classification_stations'], 'summary sample count mismatch')
    for field,metric in [('max_forward_gap_mm','forward_gap_mm'),('max_reverse_gap_mm','reverse_gap_mm'),('max_native_volume_error_mm3','native_volume_error_mm3'),('max_reference_volume_error_mm3','occt_volume_error_mm3')]:
        require(summary[field]==max(x[metric] for x in rows),'summary maximum mismatch')
    return {'kind':'actual matched native/OCCT modeling operations','scope':'bounded common-lower curved slabs and admitted wedge Difference','reported_case_count':6,'matched_modeling_observations':6,'matched_timing':False,'status':'pass','rows':rows,'summary':summary,'published_input_output_hashes':hashes,'provenance':{'evidence_commit':'78b6dac0d68ca389747f99b0803d30640e953f2b','exact_source_commit':'906d7e67e1d34ab34b653893cfbad893921c8fe6','independent_run':52521969671,'integrated_candidate_run':52523406125,'artifact_note':'Recorded file hashes; raw operation artifact not re-executed by this auditor.'}}


def audit_ellipse(path=ELLIPSE):
    d=checked(path,PINNED[str(ELLIPSE.relative_to(ROOT))]);s=d['summary'];require(s['version']=='7.8.1.1' and s['files']==s['accepted']==3,'ellipse readback roster')
    wanted={'direct','swapped-reversed','actual-difference'}; rows=[]
    for c in d['cases']:
        require(c['profile'] in wanted and c['file']==c['profile']+'.stp','ellipse case identity');wanted.remove(c['profile'])
        require(topology(c)==[1,1,2,4,4] and c['stations']==98 and c['interval_exceedance_mm3']==0,'ellipse topology/stations/volume interval')
        analytic=number(c['analytic_volume_mm3'],'ellipse analytic volume');err=volume(c,analytic,c['absolute_volume_error_mm3']);gap=number(c['gap_mm'],'ellipse original gap')
        require(0<=gap<=.001 and c['relative_volume_error']==err/analytic,'ellipse geometry acceptance')
        rows.append(c)
    require(not wanted and s['stations']==sum(c['stations'] for c in rows),'incomplete ellipse readbacks')
    for field,key in [('max_gap_mm','gap_mm'),('max_absolute_volume_error_mm3','absolute_volume_error_mm3'),('max_relative_volume_error','relative_volume_error')]: require(s[field]==max(c[key] for c in rows),'ellipse summary mismatch')
    return {'kind':'actual independent STEP import, not a matched modeling operation','scope':'three canonical rational graph lenses including native Difference output','reported_case_count':3,'matched_modeling_observations':0,'matched_timing':False,'status':'pass','rows':rows,'summary':s,'provenance':{'source_commit':'25f0230f946f3f52953ffa53ba0652dd1f08af91','independent_run':52520557347,'integrated_candidate_run':52523406157}}


def build():
    for path,digest in PINNED.items(): require(sha(ROOT/path)==digest, f'pinned source or evidence drift: {path}')
    for path,blob in BLOBS.items(): require(previous.git_blob(ROOT/path)==blob, f'pinned reference source drift: {path}')
    prior=previous.build_report(include_stability=True)
    require((json.dumps(prior,indent=2,allow_nan=False)+'\n').encode()==PRIOR.read_bytes(),'published earlier selected report changed')
    b,e=audit_booleans(),audit_ellipse()
    # Count unique operation observations only: six distinct actual Boolean operations,
    # separate from four earlier surfacing requirement observations and three readbacks.
    return {'schema':'WX-K100-selected-core-evidence-v2','official_score':None,'rank':None,'normative_complete':False,'scope':'selected bounded measured evidence, not comprehensive WX-K100 or Parasolid parity','prior_report_verified_sha256':PINNED[str(PRIOR.relative_to(ROOT))], 'prior_matched_surfacing_observations':prior['original_B40_unchanged']['matched_input_acceptance_observations'], 'new_matched_boolean_observations':b['matched_modeling_observations'],'new_independent_interop_readbacks':e['reported_case_count'],'new_selected_categories':['Mathematical accuracy','Topology','Booleans','Interoperability'],'providers_unmeasured_for_new_cases':['Parasolid','xNURBS'],'new_matched_operation_record':b,'new_readback_record':e,'reference_source_blobs':BLOBS,'counting_policy':'Do not sum topology and station checks as additional operations or rank kernels from these selected measured cases.'}


def main():
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(build(),indent=2,allow_nan=False)+'\n');print('C36 6 matched Boolean operations; C05 3 independent readbacks; official_score=null rank=null')

if __name__=='__main__': main()
