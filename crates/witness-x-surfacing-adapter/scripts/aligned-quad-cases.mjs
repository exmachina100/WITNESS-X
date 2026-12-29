export function runAlignedQuadCases(fillSurfaceJson){
    const axes=[{degree:2,knots:[2,2,2,6,6,6]},{degree:1,knots:[0,0,10,10]},{degree:3,knots:[-2,-2,-2,-2,0,2,2,2,2]},{degree:2,knots:[10,10,10,20,20,20]}];
    const weights=[[1,.9,1],[1,1],[1,.96,1.04,.96,1],[1,1.02,1]];
    const boundaries=axes.map((axis,i)=>{
        const count=weights[i].length,p=axis.degree,lo=axis.knots[p],hi=axis.knots[count];
        const poles_mm=Array.from({length:count},(_,j)=>{
            const native=axis.knots.slice(j+1,j+p+1).reduce((a,b)=>a+b,0)/p;
            const t=(native-lo)/(hi-lo),z=j===0||j===count-1?0:.05*(i+1);
            return [[4*t,0,z],[4,3*t,z],[4*(1-t),3,z],[0,3*(1-t),z]][i];
        });
        return {source_id:'native-rational-side-'+i,curve:{axis,poles_mm,weights:weights[i]},continuity:'G0'};
    });
    const req={schema_version:1,base_revision:'explicit-rational-quad',method:'coons_four',boundaries,options:{quad_sided:true}};
    const r=JSON.parse(fillSurfaceJson(JSON.stringify(req)));
    if(r.status!=='success'||r.result.patches.length!==1||r.result.patches[0].trim_arcs.length||!r.result.patches[0].surface.weights.some(w=>Math.abs(w-1)>1e-5)||!r.result.boundaries.every(b=>b.max_gap_mm<1e-8))throw Error('explicit aligned original rational quad '+JSON.stringify(r.error||r.result));
    req.options.quad_sided=false;
    if(JSON.parse(fillSurfaceJson(JSON.stringify(req))).status!=='refused')throw Error('default strict distinct basis incorrectly accepted');
    return 'actual aligned original rational untrimmed quad with distinct native domains and knots';
}
