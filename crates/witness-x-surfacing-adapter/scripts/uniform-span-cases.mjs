// App-facing rectangular, mildly crowned original cubic edges; no resampling.
export function uniformSpanRequest(n) {
    const knots=[0,0,0,0,...Array.from({length:n-1},(_,i)=>(i+1)/n),1,1,1,1];
    const boundaries=Array.from({length:4},(_,edge)=>{
        const count=n+3;
        const poles_mm=Array.from({length:count},(_,i)=>{
            const g=(knots[i+1]+knots[i+2]+knots[i+3])/3;
            const x=10*g;
            const z=i===0||i===count-1?0:0.05*(edge+1)*(1+i%3);
            return [[x,0,z],[10,x,z],[10-x,10,z],[0,10-x,z]][edge];
        });
        return {source_id:'original-'+edge,curve:{axis:{degree:3,knots:[...knots]},poles_mm,weights:Array(count).fill(1)},continuity:'G0'};
    });
    return {schema_version:1,base_revision:'uniform-native',method:'coons_four',boundaries};
}
export function runUniformSpanCases(fillSurfaceJson) {
    for(const n of [3,5,6,12]){
        const request=uniformSpanRequest(n);
        const before=JSON.stringify(request);
        const response=JSON.parse(fillSurfaceJson(before));
        if(response.status!=='success')throw Error('uniform '+n+' failed: '+JSON.stringify(response));
        const {patches,boundaries}=response.result;
        if(patches.length!==1||patches[0].surface.u.knots.length!==n+7||patches[0].surface.v.knots.length!==n+7||!(patches[0].projected_normal_lower_bound>0))throw Error('wrong native span count');
        if(!boundaries.some(b=>b.native_uniform_reverse_bound_mm>0&&b.native_uniform_reverse_bound_mm<=1e-9))throw Error('missing uniform native whole-boundary certificate');
        if(!boundaries.every(b=>b.max_gap_mm<1e-8))throw Error('original boundary discrepancy');
        if(JSON.stringify(request)!==before)throw Error('input mutated');
    }
    const invalid=uniformSpanRequest(5);invalid.boundaries[2].curve.axis.knots[4]+=0.01;
    if(JSON.parse(fillSurfaceJson(JSON.stringify(invalid))).status!=='refused')throw Error('nonuniform mismatch falsely accepted');
    return 'native uniform 3/5/6/12 spans + nonuniform refusal';
}
