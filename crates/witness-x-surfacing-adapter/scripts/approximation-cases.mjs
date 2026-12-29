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

export function runCurvatureApproximationCases(fill,propose){
    const axis=(a,b)=>({degree:1,knots:[a,a,b,b]});
    const p=[[0,0,0],[3,0,0],[3,2,0],[0,2,0]];
    const b=p.map((a,i)=>({source_id:'curvature-original-edge:'+i,curve:{axis:axis(2,7),poles_mm:[a,p[(i+1)%4]],weights:[1,1]}}));
    b[0].continuity='G2';b[0].neighbor={kind:'grid',face_id:'plane',surface:{u:axis(0,1),v:axis(0,1),poles_mm:[[0,-1,0],[3,-1,0],[0,0,0],[3,0,0]],weights:[1,1,1,1]},edge:'v_max',native_span:[0,1],reverse:false,mapping:{scale:2}};
    b[1].continuity='G2';b[1].neighbor={kind:'grid',face_id:'curved',surface:{u:axis(0,1),v:{degree:2,knots:[0,0,0,1,1,1]},poles_mm:[[3,0,0],[3,2,0],[3.5,0,0],[3.5,2,0],[4,0,.5],[4,2,.5]],weights:[1,1,1,1,1,1]},edge:'v_min',native_span:[0,1],reverse:false,mapping:{scale:3}};
    const req={schema_version:1,base_revision:'curvature-corner',method:'coons_four',boundaries:b};
    const check=(c,m)=>{if(!c)throw Error('curvature approximation: '+m)};
    const input=JSON.stringify(req),strict=JSON.parse(fill(input)),p0=JSON.parse(propose(input));
    check(strict.status==='refused'&&strict.error.unit==='1/mm'&&Math.abs(strict.error.observed-.5)<1e-10,'strict source lower bound');
    check(p0.status==='approximation',JSON.stringify(p0));
    const p1=p0.proposal;
    check(p1.incompatible_curvature_corners.length===1&&p1.incompatible_corners.length===0,'curvature-only conflict');
    check(Math.abs(p1.incompatible_curvature_corners[0].unavoidable_shape_operator_gap-.5)<1e-10,'curvature source bound');
    check(p1.actual_edge_residuals.length===2&&p1.actual_edge_residuals.every(e=>e.requested==='G2'&&e.achieved==='G1'&&e.max_gap_mm<1e-8&&e.max_endpoint_normal_angle_deg<.1&&e.sampled_stations>=65),'achieved G1 and original residuals');
    check(Math.max(...p1.actual_edge_residuals.map(e=>e.max_endpoint_shape_operator_gap))>=.5-1e-8,'actual endpoint G2 residual');
    check(JSON.stringify(p1.lower_order_result.boundaries.map(e=>e.requested_continuity))==='["G1","G1","G0","G0"]','unselected source orders unchanged');
    check(JSON.parse(fill(input)).status==='refused','strict original still refused');
    const failed={...req,boundaries:b.map((x,i)=>i<2?{...x,neighbor:{...x.neighbor,mapping:{scale:1}}}:x)};
    const refusal=JSON.parse(propose(JSON.stringify(failed)));
    check(refusal.status==='refused'&&refusal.error.unit==='1/mm'&&refusal.error.message.includes('G1 proposal could not be constructed'),'no fallback when actual G1 unavailable');
    return 'G2-curvature corner: explicit actual G1 proposal and strict no-fallback refusal passed';
}
