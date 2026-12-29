export function runFullFaceBridgeCases(fillSurfaceJson,fixture){
    const original=JSON.parse(fixture.trim().split('\n')[1]);
    for(const slope of [false,true]){
        const req=JSON.parse(JSON.stringify(original));
        req.method='ruled_two';
        req.boundaries=[req.boundaries[0],req.boundaries[2]];
        req.options.reverse_second=true;
        for(const [i,b] of req.boundaries.entries()){
            b.neighbor.mapping.infer_corner_map=true;
            if(slope)for(const p of b.neighbor.surface.poles_mm)if(p[1]===0){p[1]=-25;p[2]+=i===0?25:-25;}
        }
        const response=JSON.parse(fillSurfaceJson(JSON.stringify(req)));
        if(response.status!=='success')throw Error('full-face opposite bridge '+slope+': '+JSON.stringify(response));
        if(response.result.patches.length!==1||!response.result.boundaries.every(b=>b.free_bridge_map?.chosen_scale>0&&b.max_gap_mm<1e-8&&b.max_neighbor_gap_mm<1e-8&&b.max_neighbor_normal_angle_deg<=0.1))throw Error('missing original face bridge evidence');
        if(slope&&!response.result.boundaries.every(b=>Math.abs(b.free_bridge_map.chosen_scale-1)>0.1))throw Error('free bridge scale did not adapt');
        if(!slope){
            req.options.flatness=0.2;req.options.tension=0.1;
            const changed=JSON.parse(fillSurfaceJson(JSON.stringify(req)));
            if(changed.status!=='success'||JSON.stringify(changed.result.patches[0].surface.poles_mm)===JSON.stringify(response.result.patches[0].surface.poles_mm)||!changed.result.boundaries.every(b=>b.free_bridge_map.shape_handle_factor>1&&b.max_neighbor_normal_angle_deg<=0.1))throw Error('native handle control was not actually consumed');
        }
    }
    const refused=JSON.parse(fillSurfaceJson(JSON.stringify(original)));
    if(refused.status!=='refused'||!(refused.error.observed>0.1)||refused.error.unit!=='degree')throw Error('genuine four-corner incompatibility not diagnosed');
    return 'full-face original opposite G1 box and sloped bridge plus incompatible four-wall refusal';
}
