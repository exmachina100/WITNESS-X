export function runClosedTrimDispatchCases(Session,fixture){
    const r=JSON.parse(fixture.trim().split('\n')[0]);
    const arc=r.neighbor_rings[r.hole_ring][0];
    const native_span=[arc.axis.knots[arc.axis.degree],arc.axis.knots[arc.poles_uv.length]];
    const original={source_id:r.source_id,curve:r.curve,continuity:'G2',neighbor:{kind:'trimmed',face_id:r.neighbor_face_id,surface:r.neighbor_surface,rings:r.neighbor_rings,ring:r.hole_ring,arc:0,native_span,reverse:false,uv_offset:[.1,0]}};
    const session=new Session(JSON.stringify({schema_version:1,sources:[{kind:'boundary',source:original}]}));
    const call=(kind,data)=>JSON.parse(session.dispatchJson(JSON.stringify({schema_version:1,command:data===undefined?{kind}:{kind,data}})));
    const base=call('snapshot').snapshot;
    const data={source_id:r.source_id,neighbor_face_id:r.neighbor_face_id,hole_ring:r.hole_ring,correspondence:r.correspondence,frame:r.frame,center_uv:r.center_uv,inner_scale:r.inner_scale};
    const p=call('preview',{base_revision:base.revision_token,commands:[{kind:'closed_trim',data}]});
    if(p.status!=='success')throw Error('original closed trimmed sheet preview: '+JSON.stringify(p.error));
    const receipt=call('commit',{token:p.result.data.token});
    if(receipt.status!=='success')throw Error('closed trim commit: '+JSON.stringify(receipt.error));
    const op=call('get_operation',{operation_id:receipt.result.data.operation_ids[0]});
    if(op.status!=='success'||op.result.data.result.kind!=='closed_trim')throw Error('actual closed trim query');
    const result=op.result.data.result.data;
    if(op.result.data.native_patch_ids.length!==result.patches.length||result.patches[result.cap_patch].trim_arcs.length===0||result.max_original_curve_gap_mm>=1e-8||result.max_cap_shape_operator_gap>=1e-7)throw Error('missing native sheet patch links and actual cap trim');
    session.free();
    return 'actual closed original G2 trimmed sheet preview commit and native cap query';
}
