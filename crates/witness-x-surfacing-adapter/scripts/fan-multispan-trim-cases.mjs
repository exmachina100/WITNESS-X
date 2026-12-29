export function runFanMultispanTrimCases(fillSurfaceJson,fixture){
    const request=JSON.parse(fixture),o=JSON.parse(fillSurfaceJson(JSON.stringify(request)));
    const assert=(b,m)=>{if(!b)throw Error('multispan trim fan: '+m)};
    assert(o.status==='success',JSON.stringify(o));const r=o.result,b=r.boundaries[0];
    assert(r.base_revision===request.base_revision&&r.patches.length===4&&b.source_id==='original-edge-0'&&b.neighbor_face_id==='actual-c2-multispan-face','actual original IDs and four patches');
    assert(b.requested_continuity==='G2'&&b.fan_trim_halves.length===2&&!b.used_auxiliary_jet_strip&&b.max_neighbor_shape_operator_gap<1e-7,'true G2 rather than auxiliary proxy');
    for(const [i,h] of b.fan_trim_halves.entries()){
        assert(h.patch===i&&h.side===(i===0?'v_min':'u_min')&&h.ring===0&&h.arc===0&&h.reverse===(i===1)&&h.requested_order===2&&!h.used_auxiliary_jet_strip,'original trim half identity');
        assert(JSON.stringify(h.neighbor_span)===JSON.stringify(i===0?[1,4]:[4,7])&&h.stations>33&&h.max_gap_mm<1e-8&&h.max_shape_operator_gap<1e-7,'source intervals and real knot-event measurements');
        const a=i===0?r.patches[i].surface.u:r.patches[i].surface.v;assert(new Set(a.knots).size>2,'actual multi-span output');
    }
    assert(r.boundaries[3].neighbor_face_id==='immutable-native-left'&&r.boundaries[3].max_neighbor_gap_mm<1e-8&&r.boundaries[3].max_neighbor_shape_operator_gap===null,'native G0 remains G0');
    assert(r.fan_joins.every(j=>j.requested_order===0&&j.max_gap_mm<1e-8),'explicit G0 internal spokes');
    return 'true multi-span trimmed fan: original G2 source and native G0 neighbor, actual half maps';
}
