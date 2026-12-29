// Actual nonplanar multi-hole fixtures and typed numerical refusals.
export function runSpatialHolesCases(previewSpatialHolesJson,fixture){
    const requests=fixture.trim().split('\n').map(line=>JSON.parse(line));
    const assert=(v,m)=>{if(!v)throw new Error('spatial holes preview: '+m)};
    for(const q of requests){
        const r=JSON.parse(previewSpatialHolesJson(JSON.stringify(q)));
        assert(r.status==='success',JSON.stringify(r));const p=r.result;
        assert(p.base_revision===q.base_revision&&p.rings.length===3&&p.source_maps.length===12,'opaque revision, original rings and native maps');
        assert(p.rings.every(r=>r.length===4)&&p.projected_normal_lower_bound>0&&p.max_lift_gap_bound_mm<=1e-8,'actual native support evidence');
        for(const m of p.source_maps){const o=m.ring===0?q.outer[m.source_curve]:q.holes[m.ring-1].curves[m.source_curve];assert(m.source_id===o.source_id&&m.loop_id===(m.ring===0?null:q.holes[m.ring-1].loop_id),'original identities');assert(m.source_span[0]===m.native_span[0]&&m.source_span[1]===m.native_span[1]&&m.stations===33&&m.lift_gap_bound_mm>=m.max_sample_gap_mm&&m.lift_gap_bound_mm<=1e-8&&m.denominator_lower_bound>0,'native interval and full proof');const arc=p.rings[m.ring][m.arc];assert(arc.axis.knots[0]===m.native_span[0]&&arc.axis.knots.at(-1)===m.native_span[1],'mapped native trim');}
    }
    const bad=structuredClone(requests[0]);bad.holes[0].curves[0].curve.poles_mm[2][2]+=.05;const err=JSON.parse(previewSpatialHolesJson(JSON.stringify(bad)));assert(err.status==='refused'&&err.error.code==='tolerance_exceeded'&&err.error.source_id==='left-closed'&&err.error.observed>err.error.target&&!('result' in err),'original off-support proof refusal');
    const overlap=structuredClone(requests[0]);overlap.holes[1].curves=structuredClone(overlap.holes[0].curves);overlap.holes[1].curves[0].source_id='overlap-curve';const topo=JSON.parse(previewSpatialHolesJson(JSON.stringify(overlap)));assert(topo.status==='refused'&&topo.error.code==='kernel_refusal'&&!('result' in topo),'actual overlapping hole refusal');
    const unknown=structuredClone(requests[0]);unknown.commit=true;const invalid=JSON.parse(previewSpatialHolesJson(JSON.stringify(unknown)));assert(invalid.status==='refused'&&invalid.error.code==='invalid_input','no commit path');
    return `spatial holes preview: ${requests.length} genuine multi-loop nonplanar regions, exact native maps and refusal evidence`;
}
