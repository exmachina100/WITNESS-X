export function runFreeFanCases(fillSurfaceJson){
    const orders=['G2','G2','G2','G2'];
    const vertices=orders.map((_,i)=>{const t=2*Math.PI*i/orders.length+.35;return [10*Math.cos(t),10*Math.sin(t),0];});
    const boundaries=vertices.map((a,i)=>{const b=vertices[(i+1)%vertices.length];return {source_id:'original-curved-edge-'+i,curve:{axis:{degree:2,knots:[0,0,0,1,1,1]},poles_mm:[a,[(a[0]+b[0])/2,(a[1]+b[1])/2,.12*(1+i*.1)],b],weights:[1,1,1]},continuity:'G0'};});
    const r=JSON.parse(fillSurfaceJson(JSON.stringify({schema_version:1,base_revision:'free-native-fan',method:'closed_loop',boundaries,options:{spoke_continuity:orders}})));
    if(r.status!=='success'||r.result.patches.length!==4||!r.result.fan_joins.every(s=>s.requested_order===2&&s.max_gap_mm<=1e-8&&s.max_normal_angle_deg<=.1&&s.max_shape_operator_gap<=1e-7))throw Error('free native G2 fan: '+JSON.stringify(r.error||r.result.fan_joins));
    return 'actual free closed-loop curved nonaxis G2 fan';
}
