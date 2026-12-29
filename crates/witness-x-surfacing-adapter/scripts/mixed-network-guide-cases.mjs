// Real native connected-guide app request, independently generated original
// degree-five panel supports with an exact closed rational, open and mapped
// guide. Browser and Node invoke the same WASM native solver.
export function mixedGuideRequest() {
    const axis=(degree,a,b)=>({degree,knots:[...Array(degree+1).fill(a),...Array(degree+1).fill(b)]});
    const supports=[0,1].map(p=>{
        const poles_mm=[],x0=10*p,y0=p===0?0:10,dy=p===0?10:-10;
        for(let j=0;j<6;j++)for(let i=0;i<6;i++){
            const a=x0-10,b=y0-5,xx=a*a+4*a*i+5*i*(i-1),yy=b*b+2*b*dy*j/5+dy*dy*j*(j-1)/20;
            const perturb=p===0&&i===2&&j===2?.9:p===0&&i===1&&j===3?-.6:p===1&&i===3&&j===3?.8:0;
            poles_mm.push([x0+2*i,y0+dy*j/5,.04*(9-xx-yy)+perturb]);
        }
        return {source_id:'native-panel-'+p,normal_direction:p===0?[0,0,1]:[0,0,-1],surface:{u:p===0?axis(5,-2,2):axis(5,4,8),v:p===0?axis(5,10,30):axis(5,-3,3),poles_mm,weights:Array(36).fill(1)}};
    });
    const points=[],weights=[];
    const q=a=>[Math.cos(a),Math.sin(a)],pos=p=>[10+3*p[0],5+3*p[1],0];
    for(let i=0;i<4;i++){
        const a=Math.PI/2+i*Math.PI/2,x=q(a),y=q(a+Math.PI/2);
        points.push(pos(x),pos([x[0]+y[0],x[1]+y[1]]));weights.push(1,Math.sqrt(.5));
    }
    points.push([...points[0]]);weights.push(1);
    const closed={axis:{degree:2,knots:[2,2,2,4,4,7,7,9,9,12,12,12]},poles_mm:points,weights};
    const open={axis:axis(2,20,24),poles_mm:[[6,5,-.28],[10,5,1],[14,5,-.28]],weights:[1,1,1]};
    const mapped={axis:axis(2,30,31),poles_mm:[[6,5,-.28],[7,5,.04],[8,5,.2]],weights:[1,1,1]};
    return {schema_version:1,base_revision:'original-mixed-native-network',supports,seams:[{a:{patch_id:'native-panel-0',side:'u_max'},b:{patch_id:'native-panel-1',side:'u_min'},reverse:true,continuity:'G2',widths:[10,10]}],guides:[
        {source_id:'original-closed',curve:closed,placement:{kind:'routed',closed:true}},
        {source_id:'original-mapped',curve:mapped,placement:{kind:'mapped',patch_id:'native-panel-0',direction:'u',fixed:20,span:[.4,1.2],reverse:false}},
        {source_id:'original-open',curve:open,placement:{kind:'routed',closed:false}}
    ],options:{quality:'max'}};
}
export function runMixedNetworkGuideCases(preview){
    const call=req=>{const r=JSON.parse(preview(JSON.stringify(req)));if(r.status!=='success')throw Error('mixed original network '+JSON.stringify(r.error));return r.result;};
    const req=mixedGuideRequest(),joint=call(req);
    if(joint.guides.length!==3||joint.guides[0].periodic[0]>=1e-8||joint.guides[1].mapping_bound_mm>=1e-8||joint.guides[2].crossings.length!==1||joint.seams[0].max_shape_operator_gap>=1e-7)throw Error('mixed original mapped/routed native evidence');
    req.guides.shift();req.options.shape={flatness:1,tension:0,fairness:0};const flatter=call(req);
    req.options.shape={flatness:0,tension:1,fairness:.6};const tension=call(req);
    if(JSON.stringify(flatter.patches)===JSON.stringify(tension.patches))throw Error('shape options did not change native geometry');
    req.options.shape={flatness:0,tension:0,fairness:0};const natural=call(req);
    const seen=[JSON.stringify(natural.patches)];
    for(const boundary_flow of ['normal','next','adjacent']){
        req.options.boundary_flow=boundary_flow;const result=call(req);const flow=result.shape.flow;
        const signature=JSON.stringify(result.patches);
        if(!flow||flow.mode!==boundary_flow||flow.after_mm2>=flow.before_mm2||seen.includes(signature)||result.max_outer_gap_mm>=1e-8||result.seams[0].max_shape_operator_gap>=1e-7||!result.guides.every(g=>g.original_gap_mm<1e-8))throw Error('native network flow evidence '+boundary_flow);
        seen.push(signature);
    }
    return 'joint original mapped/open/closed guides with measured real shape and four flow modes';
}
