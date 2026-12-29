export function runApproximationCases(fill, propose, fixtureText) {
    const requests=fixtureText.trim().split('\n').map(JSON.parse);
    const check=(condition, label)=>{if(!condition)throw Error(label)};
    for (const [i, request] of requests.entries()) {
        const input=JSON.stringify(request);
        const strict=JSON.parse(fill(input));
        const output=JSON.parse(propose(input));
        if(i===0){
            check(strict.status==='success' && output.status==='refused','strict G0 has no approximation');
            continue;
        }
        check(strict.status==='refused' && output.status==='approximation','only explicit opt-in');
        const p=output.proposal;
        check(p.strict_refusal.code===strict.error.code,'preserved refusal');
        check(p.incompatible_corners.length===4 && p.incompatible_corners.every(c=>Math.abs(c.unavoidable_angle_deg-45)<1e-9),'source corner bounds');
        check(p.actual_edge_residuals.every(e=>e.requested==='G'+i && e.achieved==='G0' && e.max_gap_mm<1e-8 && Math.abs(e.max_endpoint_normal_angle_deg-90)<1e-9 && e.max_shape_operator_gap<1e-9),'actual endpoint-inclusive residuals');
        check(p.lower_order_result.patches[0].projected_normal_lower_bound>0,'actual regular patch');
        check(JSON.parse(fill(input)).status==='refused','strict remains unchanged');
    }
    return '3 checked-in box approximation cases passed';
}
