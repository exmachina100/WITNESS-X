import { runOppositeNeighborCases } from './opposite-neighbor-cases.mjs';
// Shared test cases for node and real browser web glue. Independent expected geometry.
const assert={
  equal(a,b,message){if(a!==b)throw Error(message||JSON.stringify({actual:a,expected:b}));},
  deepEqual(a,b){if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify({actual:a,expected:b}));},
  ok(a,message){if(!a)throw Error(message||'assertion failed');}
};
export function runCases(fillSurfaceJson){
const line = (source_id, a, b) => ({
  source_id, curve: {axis: {degree:1, knots:[2,2,7,7]}, poles_mm:[a,b], weights:[1,1]}
});
const fill = (method, boundaries, options={}) => JSON.parse(fillSurfaceJson(JSON.stringify({
    schema_version:1, base_revision:'revision:18446744073709551615', method, boundaries, options
})));
for (let i=1;i<=40;i++) {
    const a=[0,0,0], b=[3,0,0], c=[3,2,i/10], d=[0,2,0];
    const curves = [line('a',a,b),line('b',b,c),line('c',c,d),line('d',d,a)];
    const r=fill('coons_four', curves);
    assert.equal(r.status,'success',JSON.stringify(r));
    assert.equal(r.result.base_revision,'revision:18446744073709551615');
    assert.equal(r.result.patches.length,1);
    const p=r.result.patches[0].surface;
    assert.equal(p.u.degree,1);
    assert.equal(p.v.degree,1);
    assert.deepEqual(p.poles_mm,[a,b,d,c]);
    assert.deepEqual(p.weights,[1,1,1,1]);
    assert.deepEqual(r.result.boundaries.map(e=>e.source_id),['a','b','c','d']);
    assert.ok(r.result.boundaries.every(e=>e.max_gap_mm<1e-10));
}
const a=[0,0,0],b=[3,0,0],c=[3,2,0],d=[0,2,0];
const lines=[line('a',a,b),line('b',b,c),line('c',c,d),line('d',d,a)];
const n=fill('closed_loop',lines);
assert.equal(n.status,'success',JSON.stringify(n));
assert.equal(n.result.patches.length,4);
assert.ok(n.result.boundaries.every(e=>e.segments.length===2));
const plane=fill('planar_loop',lines,{plane:{origin_mm:[0,0,0],u_direction:[1,0,0],v_direction:[0,1,0]}});
assert.equal(plane.status,'success',JSON.stringify(plane));
assert.equal(plane.result.patches[0].trim_arcs.length,4);
assert.ok(plane.result.boundaries.every(e=>e.max_gap_mm<1e-10));
const bridge=fill('ruled_two',[line('lower',a,b),line('upper',d,c)]);
assert.equal(bridge.status,'success',JSON.stringify(bridge));
assert.equal(bridge.result.patches.length,1);
assert.equal(fill('coons_four',lines,{flatness:0.95}).status,'success');
assert.equal(JSON.parse(fillSurfaceJson('not-json')).error.code,'invalid_input');


const w=1/Math.sqrt(2);
const spatial=fill('spatial_loop',[{source_id:'spatial-ellipse',curve:{
    axis:{degree:2,knots:[-2,-2,-2,0,0,2,2,5,5,9,9,9]},
    poles_mm:[[4,0,0.5],[4,3,0.2],[0,3,-0.5],[-4,3,0.1],[-4,0,0.5],[-4,-3,0.15],[0,-3,-0.5],[4,-3,-0.3],[4,0,0.5]],
    weights:[1,w,1,w,1,w,1,w,1]
}}],{plane:{origin_mm:[0,0,0],u_direction:[1,0,0],v_direction:[0,1,0]},spatial_center_uv:[0,0],spatial_inner_scale:0.4});
assert.equal(spatial.status,'success',JSON.stringify(spatial));
assert.ok(spatial.result.spatial_join.center_patch>=4);
assert.ok(spatial.result.boundaries[0].max_gap_mm<1e-8);
assert.equal(spatial.result.patches[spatial.result.spatial_join.center_patch].trim_arcs.length,spatial.result.spatial_join.center_patch);
const guided=fill('coons_four',lines,{flatness:0.95,quality:'high',guides:[{
    source_id:'floating',direction:'u',fixed:4.5,span:[3.25,5.75],reverse:false,
    curve:{axis:{degree:2,knots:[0,0,0,1,1,1]},poles_mm:[[0.75,1,0.1],[1.5,1,0.2],[2.25,1,0.1]],weights:[1,1,1]}
}]});
assert.equal(guided.status,'success',JSON.stringify(guided));
assert.ok(guided.result.guides[0].max_distance_bound_mm<1e-8);
assert.ok(guided.result.patches[0].surface.v.degree>=4);
const axis=(a,b)=>({degree:1,knots:[a,a,b,b]});
const surface={u:axis(-4,7),v:axis(-4,6),poles_mm:[[-4,-4,0],[7,-4,0],[-4,6,0],[7,6,0]],weights:[1,1,1,1]};
const ring=(p)=>p.map((q,i)=>({axis:axis(2,7),poles_uv:[q,p[(i+1)%4]],weights:[1,1]}));
const rings=[ring([[-4,-4],[7,-4],[7,6],[-4,6]]),ring([[0,0],[3,0],[3,2],[0,2]])];
const offsets=[[0,-2],[3,0],[0,2],[-3,0]];
const mixed=lines.map((b,i)=>({...b,continuity:['G2','G1','G0','G2'][i],neighbor:{
    kind:'trimmed',face_id:'retained-face',surface,rings,ring:1,arc:i,native_span:[2,7],reverse:false,uv_offset:offsets[i]
}}));
mixed[2].neighbor={kind:'grid',face_id:'top-neighbor',surface:{u:axis(2,7),v:axis(2,7),poles_mm:[[0,2,0],[3,2,0],[0,4,0],[3,4,0]],weights:[1,1,1,1]},edge:'v_min',native_span:[2,7],reverse:true};
// serde uses snake_case enum spelling "v_min" for VMin.
const matched=fill('coons_four',mixed);
assert.equal(matched.status,'success',JSON.stringify(matched));
assert.ok(matched.result.boundaries.every(e=>e.max_neighbor_gap_mm<1e-8));
assert.ok(matched.result.boundaries.filter(e=>e.requested_continuity==='G2').every(e=>e.max_neighbor_shape_operator_gap<1e-7));


// Actual projected world-space diagonal, no explicit UV isopath.
const pg={source_id:'projected-diagonal',curve:{axis:{degree:4,knots:[0,0,0,0,0,1,1,1,1,1]},poles_mm:Array.from({length:5},(_,i)=>{const f=.25+.5*i/4;return [3*f,2*f,[9/256,15/256,59/768,15/256,9/256][i]]}),weights:[1,1,1,1,1]}};
for(const flow of ['natural','normal','next','adjacent']){
  const q=fill('coons_four',lines,{quality:'max',boundary_flow:flow,projected_guides:[pg]});
  assert.equal(q.status,'success',JSON.stringify(q));
  assert.ok(q.result.projected_guides[0].max_distance_bound_mm<=1e-8);
  assert.ok(q.result.boundaries.every(b=>b.max_gap_mm<=1e-8));
}
// U-shaped non-star projection with inward curved source arcs.
const uv=[[0,0],[8,0],[8,7],[5,7],[5,3],[3,3],[3,7],[0,7]];
const vertices=uv.map((p,i)=>[p[0],p[1],.07*Math.sin(i)]);
const loop=uv.map((p,i)=>{const j=(i+1)%8,q=uv[j],dx=q[0]-p[0],dy=q[1]-p[1],l=Math.hypot(dx,dy);
  return {source_id:'loop-'+i,curve:{axis:{degree:2,knots:[0,0,0,1,1,1]},poles_mm:[vertices[i],[(p[0]+q[0])*.5-dy/l*.04,(p[1]+q[1])*.5+dx/l*.04,.3+.02*i],vertices[j]],weights:[1,.65,1]}};
});
const concave=fill('concave_spatial_loop',loop,{plane:{origin_mm:[0,0,0],u_direction:[1,0,0],v_direction:[0,1,0]}});
assert.equal(concave.status,'success',JSON.stringify(concave));
assert.equal(concave.result.concave_spatial_join.regions.length,6);
assert.equal(concave.result.concave_spatial_join.diagonals.length,5);
assert.ok(concave.result.boundaries.every(b=>b.max_gap_mm<=1e-8));
// Endpoint-inclusive geometric impossibility is reported numerically.
const corner=lines.map(b=>({...b}));
corner[0].continuity='G1';corner[0].neighbor={kind:'grid',face_id:'bottom-neighbor',surface:{u:axis(0,1),v:axis(0,1),poles_mm:[[0,0,-2],[3,0,-2],[0,0,0],[3,0,0]],weights:[1,1,1,1]},edge:'v_max',native_span:[0,1],reverse:false};
corner[1].continuity='G2';corner[1].neighbor={kind:'grid',face_id:'right-neighbor',surface:{u:axis(0,1),v:axis(0,1),poles_mm:[[3,0,0],[3,2,0],[3,0,-2],[3,2,-2]],weights:[1,1,1,1]},edge:'v_min',native_span:[0,1],reverse:false};
const refuse=fill('coons_four',corner);
assert.equal(refuse.status,'refused');
assert.equal(refuse.error.code,'tolerance_exceeded');
assert.ok(Math.abs(refuse.error.observed-45)<1e-10);
assert.equal(refuse.error.target,.1);
runOppositeNeighborCases(fillSurfaceJson);
return 'PASS: 40 bilinear fills; 8 opposite G1/G2 bridges; N-loop; planar trim; ruled bridge; spatial cap; floating guide; mixed grid/trim G0/G1/G2; projected guides and four flow modes; concave spatial loop; numerical corner refusal.';
}
