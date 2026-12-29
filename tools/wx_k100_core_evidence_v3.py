#!/usr/bin/env python3
"""Audit new selected true-normal-offset and annular STEP evidence; no scores."""
import argparse
import json
from pathlib import Path

import wx_k100_core_evidence as prior

ROOT=Path(__file__).resolve().parents[1]
EVIDENCE=ROOT/'docs/evidence'
OFFSET=EVIDENCE/'occt-true-normal-offset-c37.json'
ANNULAR=EVIDENCE/'x04-occt-annular-step.json'
V2=EVIDENCE/'wx-k100-selected-core-evidence-v2.json'
PINS={
 str(OFFSET.relative_to(ROOT)):'388f76d40502fa74ba01eafa3b7d051c429fbc0315ea100146c425b801d7ecff',
 str(ANNULAR.relative_to(ROOT)):'8d2dc0b2d357c0bd03395174d4a7a40da3d7cd024391be7806a8380621c7bfe1',
 str(V2.relative_to(ROOT)):'537317f4603f4fe6a4774213f59114d50725e143ee3cff650555338d4d817ce1',
 'docs/x04-occt-true-normal-offset.md':'244021b75ca30c888eab5c6ecdf46031ae542b81648c69ddd2873c24f266bca7',
 'docs/x04-occt-annular-step-reference.md':'f306c64bb44de81c7a1e343f03ebb32e26c9e89e49055886d60c2de63657d172',
}
BLOBS={
 'tools/occt_cylinder_offset_reference.py':'ec11e4b3b3e42ec341d3a13c12f67a634fc7a143',
 'examples/occt_cylinder_offset_native.rs':'3833f7b26cbd3b0aa5e8d2cfac45af3d0a7899e1',
 'tools/occt_annular_step_reference.py':'c1556a072f3fe9923e02991deecf734046768163',
 'examples/wx_k100_annular_step_reference.rs':'5d05ddd18e3179d1c7149e1abd51f99f73931b36',
}
require=prior.require
number=prior.number


def pinned(path,original): return prior.checked(path,PINS[str(original.relative_to(ROOT))])


def hashes(value,expected):
    require(set(value)==expected and all(prior.previous.sha_hex(v) for v in value.values()),'recorded input hash roster mismatch')


def bound(value,high,label):
    v=number(value,label);require(0<=v<=high,label+' outside acceptance');return v


def offset(path=OFFSET):
    d=pinned(path,OFFSET);require(d['schema']=='WX-C37-native-occt-circular-offset-v1' and d['occt_version']=='7.8.1.1' and d['failures']==[],'actual offset report failed')
    require(d['position_tolerance_mm']==1e-8 and d['normal_angle_tolerance_deg']==1e-7,'offset tolerance drift')
    hashes(d['input_sha256'],{'cases.csv','poles.csv','stations.csv'})
    wanted={'quarter_outward':(1,.75),'short_inward_reverse_u':(-1,12.5),'quarter_inward_reverse_uv':(-1,1.25),'quarter_collapse':(1,-3.)}; rows=[]; refusal=None
    for c in d['results']:
        ident=c['id'];require(ident in wanted and (c['orientation'],c['occt_offset'])==wanted.pop(ident),'unknown case or orientation/sign mismatch')
        require(c['source_stations']==c['offset_stations']==171,'missing original stations')
        for metric in ('source_position_gap_mm','source_first_jet_gap_mm_per_native_parameter','max_normal_step_gap_mm'):bound(c[metric],1e-8,metric)
        if ident=='quarter_collapse':
            require(c['native_expected']=='refuse' and c['native_refusal']=='RadiusCollapse' and c['occt_disposition']=='operator_constructed_but_singular' and c['valid_offset'] is False,'singular case is not an API refusal')
            require(0<=number(c['max_jacobian_area_mm2_per_native_uv'],'collapse Jacobian')<1e-10,'collapse not independently singular');refusal=c;continue
        require(c['native_expected']=='accept' and c['occt_disposition']=='accepted' and c['valid_offset'] is True and c['valid_bounded_face'] is True,'actual regular operation failed')
        bound(c['position_gap_mm'],1e-8,'offset agreement');bound(c['normal_angle_deg'],1e-7,'normal angle');bound(c['signed_distance_error_mm'],1e-8,'signed distance')
        require(number(c['min_jacobian_area_mm2_per_native_uv'],'minimum Jacobian')>=1e-10,'singular accepted offset');rows.append(c)
    require(not wanted and len(rows)==3 and refusal is not None,'missing regular/singular offset observations')
    return {'scope':'same original stored rational circular extrusion coefficients and signed normal displacement','matched_valid_modeling_observations':3,'independently_rejected_singular_requirement_observations':1,'matched_timing':False,'rows':rows,'singular_case':refusal,'accepted_stations':sum(c['offset_stations'] for c in rows),'singular_stations':refusal['offset_stations'],'max_matched_position_gap_mm':max(c['position_gap_mm'] for c in rows),'max_normal_angle_deg':max(c['normal_angle_deg'] for c in rows),'published_input_sha256':d['input_sha256'],'provenance':{'source_commit':'592e28d6b1a3e093bf4aeb64b612b1800c2a6208','independent_run':52525806888}}


def annular(path=ANNULAR):
    d=pinned(path,ANNULAR);s=d['summary'];require(s['version']=='7.8.1.1' and s['files']==s['accepted']==4,'annular readbacks incomplete')
    wanted={f'axis{axis}-{op}.stp' for axis in (0,1) for op in ('union','intersection')};hashes(d['input_sha256'],wanted|{'manifest.csv','samples.csv','hole-probes.csv'});rows=[]
    for c in d['cases']:
        require(c['file'] in wanted and c['profile'] in ('union','intersection') and c['file'].endswith(c['profile']+'.stp'),'invalid annular case identity');wanted.remove(c['file'])
        require(prior.topology(c)==[1,1,7,16,12] and sorted(c['wire_counts'])==[1,1,1,1,1,1,2] and c['stations']==182,'annular topology/true hole/stations failed')
        bound(c['gap_mm'],.001,'original source gap');bound(c['disk_center_gap_mm'],.001,'disk center gap');require(number(c['hole_center_gap_mm'],'hole exclusion')>.49,'hole not excluded')
        exact=number(c['analytic_volume_mm3'],'analytic volume');err=prior.volume(c,exact,c['absolute_volume_error_mm3']);require(c['relative_volume_error']==err/exact and c['interval_exceedance_mm3']==0,'annular volume interval mismatch');rows.append(c)
    require(not wanted and s['stations']==sum(c['stations'] for c in rows),'annular stations mismatch')
    for field,key,fn in [('max_gap_mm','gap_mm',max),('min_actual_hole_exclusion_gap_mm','hole_center_gap_mm',min),('max_actual_disk_center_gap_mm','disk_center_gap_mm',max),('max_absolute_volume_error_mm3','absolute_volume_error_mm3',max),('max_relative_volume_error','relative_volume_error',max)]:require(s[field]==fn(c[key] for c in rows),'annular recorded summary mismatch')
    return {'scope':'independent readback of native annular Boolean outputs, not matched modeling operation','matched_modeling_observations':0,'actual_independent_readbacks':4,'summary':s,'rows':rows,'published_input_sha256':d['input_sha256'],'provenance':{'source_commit':'942dcda68d1faaf6e00793c792ad201e0d769129','independent_run':52526585079}}


def build():
    for path,d in PINS.items():require(prior.sha(ROOT/path)==d,'pinned evidence drift: '+path)
    for path,b in BLOBS.items():require(prior.previous.git_blob(ROOT/path)==b,'reference source drift: '+path)
    v=prior.build();require((json.dumps(v,indent=2,allow_nan=False)+'\n').encode()==V2.read_bytes(),'previous report changed')
    return {'schema':'WX-K100-selected-core-evidence-v3','official_score':None,'rank':None,'normative_complete':False,'prior_v2_verified_sha256':PINS[str(V2.relative_to(ROOT))],'prior_matched_boolean_observations':v['new_matched_boolean_observations'],'prior_matched_surfacing_requirements':v['prior_matched_surfacing_observations'],'prior_independent_ellipse_readbacks':v['new_independent_interop_readbacks'],'new_selected_normal_offset':offset(),'new_selected_annular_interop':annular(),'new_categories':['Blending/offsetting/trimming','Topology','Mathematical accuracy','Interoperability'],'providers_unmeasured':['Parasolid','xNURBS'],'scope':'selected bounded operation evidence; not comprehensive matched WX-K100 or commercial parity. Do not sum station counts as operation or score.'}


def main():
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(build(),indent=2,allow_nan=False)+'\n');print('C37 3 matched valid offsets / 1 singular requirement; C35 4 independent annular reads; official_score=null rank=null')

if __name__=='__main__': main()
