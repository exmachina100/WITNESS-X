// The browser and Node run the same real native closed-trim source fixture.
export function runClosedTrimRingCases(previewClosedTrimRingJson, fixture) {
    const cases=fixture.trim().split('\n').map(JSON.parse);
    const assert=(v,m)=>{if(!v)throw new Error('closed trim preview: '+m)};
    let count=0;
    for(const request of cases){
        const input=JSON.stringify(request);
        const response=JSON.parse(previewClosedTrimRingJson(input));
        assert(response.status==='success',JSON.stringify(response));
        const r=response.result;
        assert(r.source_id===request.source_id&&r.neighbor_face_id===request.neighbor_face_id&&r.base_revision===request.base_revision,'original identities/revision');
        assert(r.continuity==='G2'&&r.patches.length===9&&r.cap_patch===8&&r.boundary.length===8&&r.cap_links.length===8,'native patch and cap structure');
        assert(r.patches[8].trim_arcs.length===8,'cap trims preserved');
        let end=request.curve.axis.knots[0];
        for(const [i,b] of r.boundary.entries()){
            const c=r.cap_links[i];
            assert(b.ring_patch===i&&b.ring_side==='v_min'&&b.source_ring===1&&b.continuity==='G2'&&b.closed_span[0]===end,'original interval coverage');
            assert(b.stations===33&&b.max_gap_mm<=1e-8&&b.max_shape_operator_gap<=1e-7,'actual original source evidence');
            assert(c.ring_patch===i&&c.ring_side==='v_max'&&c.cap_patch===8&&c.cap_span.length===2,'cap mapping');
            end=b.closed_span[1];
        }
        assert(end===request.curve.axis.knots.at(-1),'end complete');
        for(const [k,t] of [['max_projected_gap_mm',1e-8],['max_original_curve_gap_mm',1e-8],['max_spoke_jet_coefficient_gap',1e-8],['max_spoke_shape_operator_gap',1e-7],['max_cap_gap_mm',1e-8],['max_cap_shape_operator_gap',1e-7]])assert(Number.isFinite(r[k])&&r[k]<=t,k);
        count++;
        const bad=JSON.parse(input);[bad.correspondence[0].source_arc,bad.correspondence[1].source_arc]=[bad.correspondence[1].source_arc,bad.correspondence[0].source_arc];
        const reject=JSON.parse(previewClosedTrimRingJson(JSON.stringify(bad)));
        assert(reject.status==='refused'&&reject.error.code==='tolerance_exceeded'&&!('result' in reject)&&reject.error.observed>reject.error.target,'wrong original arc mapping refusal');
    }
    const unknown=structuredClone(cases[0]);unknown.commit=true;
    const reject=JSON.parse(previewClosedTrimRingJson(JSON.stringify(unknown)));
    assert(reject.status==='refused'&&reject.error.code==='invalid_input'&&!('result' in reject),'unknown commit field rejected');
    return `closed trim native G2 preview: ${count} original-direction cases, real cap maps and strict refusals`;
}
