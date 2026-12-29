import {auxiliaryTrimRequest} from './auxiliary-trim-case.mjs';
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
// Rational path lifted from the same polynomial height field; weighted UV evidence retained.
const choose=(n,k)=>{let a=1;for(let i=0;i<k;i++)a*= (n-i)/(i+1);return a;};
const mul=(a,b)=>{const p=a.length-1,q=b.length-1,r=Array(p+q+1).fill(0);a.forEach((x,i)=>b.forEach((y,j)=>r[i+j]+=x*y*choose(p,i)*choose(q,j)/choose(p+q,i+j)));return r;};
const rw=[1,.7],ru=[.15,.85*.7],rv=[.2,.75*.7],w2=mul(rw,rw),w3=mul(w2,rw),w4=mul(w3,rw);
const rx=mul(ru,w3),ry=mul(rv,w3),rz=mul(mul(ru,rw.map((w,i)=>w-ru[i])),mul(rv,rw.map((w,i)=>w-rv[i])));
const rational=fill('coons_four',lines,{projected_guides:[{source_id:'rational-projected',curve:{axis:{degree:4,knots:[0,0,0,0,0,1,1,1,1,1]},poles_mm:w4.map((w,i)=>[3*rx[i]/w,2*ry[i]/w,rz[i]/w]),weights:w4}}]});
assert.equal(rational.status,'success',JSON.stringify(rational));
assert.deepEqual(rational.result.projected_guides[0].uv_weights,w4);
assert.ok(rational.result.projected_guides[0].min_composed_denominator>0);
assert.ok(rational.result.projected_guides[0].max_distance_bound_mm<1e-8);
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
// Bounded joint N-sided mixed external orders; known compatible explicit retained face maps.
const fan=lines.map((b,i)=>{
  const p=b.curve.poles_mm[0],q=b.curve.poles_mm[1],dx=q[0]-p[0],dy=q[1]-p[1],l=Math.hypot(dx,dy),crossHalf=i%2===0?1:1.5;
  const off=[dy/l*crossHalf,-dx/l*crossHalf,0];
  const move=x=>x.map((z,d)=>z+off[d]);
  return {...b,continuity:['G0','G1','G2','G1'][i],neighbor:{kind:'grid',face_id:'fan-neighbor-'+i,surface:{u:axis(0,1),v:axis(0,1),poles_mm:[p,q,move(p),move(q)],weights:[1,1,1,1]},edge:'v_min',native_span:[0,1],reverse:false}};
});
const fanResult=fill('closed_loop',fan,{spoke_continuity:['G1','G0','G1','G0']});
assert.equal(fanResult.status,'success',JSON.stringify(fanResult));
assert.deepEqual(fanResult.result.fan_joins.map(j=>j.requested_order),[1,0,1,0]);
assert.ok(fanResult.result.boundaries.every(b=>b.segments.length===2&&b.max_neighbor_gap_mm<=1e-8));
// True vertical source walls: reference-projected normal can vanish
// on both V edges while the spatial Jacobian is strictly positive.
for(const [lo,hi] of [['G1','G1'],['G2','G2'],['G1','G2'],['G2','G1']]){
  const lower={...line('vertical-lower',[0,0,0],[3,0,0]),continuity:lo,neighbor:{kind:'grid',face_id:'vertical-source-a',surface:{u:axis(0,1),v:axis(0,1),poles_mm:[[0,0,-2],[3,0,-2],[0,0,0],[3,0,0]],weights:[1,1,1,1]},edge:'v_max',native_span:[0,1],reverse:false}};
  const upper={...line('vertical-upper',[0,2,0],[3,2,0]),continuity:hi,neighbor:{kind:'grid',face_id:'vertical-source-b',surface:{u:axis(0,1),v:axis(0,1),poles_mm:[[0,2,0],[3,2,0],[0,2,-2],[3,2,-2]],weights:[1,1,1,1]},edge:'v_min',native_span:[0,1],reverse:false}};
  const vertical=fill('ruled_two',[lower,upper]);
  assert.equal(vertical.status,'success',JSON.stringify(vertical));
  assert.deepEqual(vertical.result.bridge_regularity.zero_projected_normal_on_v_edges,[true,true]);
  assert.ok(vertical.result.bridge_regularity.spatial_normal_lower_bound>0);
  assert.ok(vertical.result.boundaries.every(b=>b.max_gap_mm<=1e-8&&b.max_neighbor_normal_angle_deg<=0.1));
}
// Infer local corner maps from fixed adjacent traces, even when the source
// neighbor widths are different from the generated fan half width.
const automaticFan=fan.map((b,i)=>{const p=b.curve.poles_mm[0],q=b.curve.poles_mm[1],dx=q[0]-p[0],dy=q[1]-p[1];
 const off=[dy*.5,-dx*.5,0],move=x=>x.map((z,d)=>z+off[d]);
 return {...b,neighbor:{...b.neighbor,surface:{...b.neighbor.surface,poles_mm:[p,q,move(p),move(q)]},mapping:{infer_corner_map:true}}};
});
const autoFan=fill('closed_loop',automaticFan,{spoke_continuity:['G1','G0','G1','G0']});
assert.equal(autoFan.status,'success',JSON.stringify(autoFan));
assert.ok(autoFan.result.boundaries[1].inferred_neighbor_maps.length===2);
assert.ok(autoFan.result.boundaries.flatMap(b=>b.inferred_neighbor_maps).some(m=>Math.abs(m.scale-1)>.1));
// Full native multispan rational UV path: one input ID, four exact span reports.
const circleWeights=[1,Math.SQRT1_2,1,Math.SQRT1_2,1,Math.SQRT1_2,1,Math.SQRT1_2,1];
const circleKnots=[0,0,0,1,1,2,2,3,3,4,4,4];
const circle=fill('coons_four',lines,{projected_guides:[{source_id:'native-circle',curve:{axis:{degree:2,knots:circleKnots},poles_mm:[[2,1,0],[2,1.5,0],[1.5,1.5,0],[1,1.5,0],[1,1,0],[1,0.5,0],[1.5,0.5,0],[2,0.5,0],[2,1,0]],weights:circleWeights}}]});
assert.equal(circle.status,'success',JSON.stringify(circle));
const cguide=circle.result.projected_guides[0];
assert.equal(cguide.source_id,'native-circle');assert.equal(cguide.guide_index,0);assert.equal(cguide.uv_degree,2);
assert.deepEqual(cguide.uv_knots,circleKnots);assert.equal(cguide.spans.length,4);
assert.ok(cguide.max_distance_bound_mm<1e-8);
// Actual polynomial nonstar U-loop with jointly smoothed G1 diagonals.
const smoothVertices=uv.map((p,i)=>[p[0]+2,p[1]-3,4.2+.07*Math.cos(i)]);
const smoothLoop=uv.map((p,i)=>{const j=(i+1)%8,q=uv[j],dx=q[0]-p[0],dy=q[1]-p[1],l=Math.hypot(dx,dy),bow=i%2===0?.03:-.02,lo=-2+i,hi=lo+1.5+.1*i;
 return {source_id:'smooth-'+i,curve:{axis:{degree:2,knots:[lo,lo,lo,hi,hi,hi]},poles_mm:[smoothVertices[i],[2+(p[0]+q[0])*.5-dy/l*bow,-3+(p[1]+q[1])*.5+dx/l*bow,4.35+.03*i],smoothVertices[j]],weights:[1,1,1]}};
});
const smoothResult=fill('concave_spatial_loop',smoothLoop,{plane:{origin_mm:[2,-3,4],u_direction:[1,0,0],v_direction:[0,1,0]},concave_diagonal_continuity:'G1'});
assert.equal(smoothResult.status,'success',JSON.stringify(smoothResult));
assert.equal(smoothResult.result.concave_spatial_join.diagonal_g1.length,5);
assert.ok(smoothResult.result.concave_spatial_join.diagonal_g1.every(d=>d.max_output_angle_deg<=.1));
assert.ok(smoothResult.result.concave_spatial_join.max_projected_gap_mm<1e-8);
const g2Concave=fill('concave_spatial_loop',smoothLoop,{plane:{origin_mm:[2,-3,4],u_direction:[1,0,0],v_direction:[0,1,0]},concave_diagonal_continuity:'G2'});
assert.equal(g2Concave.status,'success',JSON.stringify(g2Concave));
assert.equal(g2Concave.result.concave_spatial_join.diagonal_g1.length,5);
assert.ok(g2Concave.result.concave_spatial_join.diagonal_g1.every(d=>d.order===2&&d.max_output_shape_operator_gap<1e-7&&d.max_output_angle_deg<.1));
assert.ok(g2Concave.result.concave_spatial_join.max_projected_gap_mm<1e-8);
const auxiliary=JSON.parse(fillSurfaceJson(JSON.stringify(auxiliaryTrimRequest)));
assert.equal(auxiliary.status,'success',JSON.stringify(auxiliary));
assert.ok(auxiliary.result.boundaries[0].used_auxiliary_jet_strip);
assert.ok(auxiliary.result.boundaries[0].max_neighbor_gap_mm<=1e-8);
assert.ok(auxiliary.result.boundaries[0].max_neighbor_normal_angle_deg<=.1);
// One simultaneous chart solve with mapped and projected guide identities.
const qcurve=poles_mm=>({axis:{degree:2,knots:[0,0,0,1,1,1]},poles_mm,weights:[1,1,1]});
const jointGuides=fill('coons_four',lines,{guides:[{source_id:'mapped',direction:'u',fixed:4.5,span:[3.25,5.75],reverse:false,curve:qcurve([[.75,1,.15],[1.5,1,.25],[2.25,1,.15]])}],projected_guides:[{source_id:'projected',curve:qcurve([[1.5,.5,.15],[1.5,1,.25],[1.5,1.5,.15]])}]});
assert.equal(jointGuides.status,'success',JSON.stringify(jointGuides));
assert.equal(jointGuides.result.guides[0].source_id,'mapped');assert.equal(jointGuides.result.projected_guides[0].source_id,'projected');
assert.ok(jointGuides.result.guides[0].max_distance_bound_mm<1e-8&&jointGuides.result.projected_guides[0].max_distance_bound_mm<1e-8);
const curvatureCorner=lines.map(b=>({...b}));
curvatureCorner[0].continuity='G2';curvatureCorner[0].neighbor={kind:'grid',face_id:'plane',surface:{u:axis(0,1),v:axis(0,1),poles_mm:[[0,-1,0],[3,-1,0],[0,0,0],[3,0,0]],weights:[1,1,1,1]},edge:'v_max',native_span:[0,1],reverse:false};
curvatureCorner[1].continuity='G2';curvatureCorner[1].neighbor={kind:'grid',face_id:'curved',surface:{u:axis(0,1),v:{degree:2,knots:[0,0,0,1,1,1]},poles_mm:[[3,0,0],[3,2,0],[3.5,0,0],[3.5,2,0],[4,0,.5],[4,2,.5]],weights:Array(6).fill(1)},edge:'v_min',native_span:[0,1],reverse:false};
const curvatureRefusal=fill('coons_four',curvatureCorner);
assert.equal(curvatureRefusal.status,'refused',JSON.stringify(curvatureRefusal));assert.equal(curvatureRefusal.error.code,'tolerance_exceeded');assert.equal(curvatureRefusal.error.unit,'1/mm');assert.ok(curvatureRefusal.error.observed>.1);
const trimPoints=[[2,2,0],[8,8,0],[2,14,0],[-4,8,0]],trimFan=trimPoints.map((p,i)=>line('edge-'+i,p,trimPoints[(i+1)%4]));
const trimAxis={degree:1,knots:[0,0,5,16,16]},trimOutline=[[2,2],[8,8],[8,2]];
trimFan[0].continuity='G2';trimFan[0].neighbor={kind:'trimmed',face_id:'diagonal-trim',surface:{u:trimAxis,v:trimAxis,poles_mm:[0,5,16].flatMap(y=>[0,5,16].map(x=>[x,y,0])),weights:Array(9).fill(1)},rings:[trimOutline.map((p,i)=>({axis:axis(-2,4),poles_uv:[p,trimOutline[(i+1)%3]],weights:[1,1]}))],ring:0,arc:0,native_span:[-2,4],reverse:false,uv_offset:[.25,-.25],mapping:{infer_corner_map:true}};
trimFan[1].neighbor={kind:'grid',face_id:'grid-neighbor',surface:{u:axis(0,1),v:axis(0,1),poles_mm:[trimPoints[1],trimPoints[2],[9,9,0],[3,15,0]],weights:[1,1,1,1]},edge:'v_min',native_span:[0,1],reverse:false};
const trimFanResult=fill('closed_loop',trimFan);
assert.equal(trimFanResult.status,'success',JSON.stringify(trimFanResult));
assert.ok(trimFanResult.result.boundaries[0].used_auxiliary_jet_strip);
assert.ok(trimFanResult.result.boundaries[0].max_neighbor_shape_operator_gap<1e-7);
assert.ok(trimFanResult.result.fan_joins.every(j=>j.requested_order===1&&j.max_gap_mm<1e-8&&j.max_normal_angle_deg<.1));
// The exact bounded non-affine Coons projection and original native inverse path.
const shearEdges=[line('bottom',[0,0,0],[10,0,0]),line('right',[10,0,0],[10,12,0]),line('top',[10,12,0],[0,12,0]),line('left',[0,12,0],[0,0,0])];
for(const [i,mid] of [[0,[5,1.5,0]],[2,[5,13.5,0]]]){
 shearEdges[i].curve.axis={degree:2,knots:[2,2,2,7,7,7]};
 shearEdges[i].curve.poles_mm.splice(1,0,mid);shearEdges[i].curve.weights=[1,1,1];
}
const shearFill=fill('coons_four',shearEdges,{projected_guides:[{source_id:'sheared-inverse',curve:{axis:{degree:2,knots:[4,4,4,9,9,9]},poles_mm:[[5,3.75,.28125],[5,6.75,.46875],[5,9.75,.28125]],weights:[1,1,1]}}]});
assert.equal(shearFill.status,'success',JSON.stringify(shearFill));
const shearMap=shearFill.result.projected_guides[0];
assert.equal(shearMap.chart.kind,'triangular_quadratic_shear');assert.ok(Math.abs(shearMap.chart.coefficient-.25)<1e-12);
assert.ok(shearMap.max_distance_bound_mm<1e-8 && shearFill.result.boundaries.every(b=>b.max_gap_mm<1e-8));
// Orthogonal quadratic shear has its own verified exact native inverse.
const transposeEdges=[line('bottom',[0,0,0],[10,0,0]),line('right',[10,0,0],[10,12,0]),line('top',[10,12,0],[0,12,0]),line('left',[0,12,0],[0,0,0])];
for(const [i,mid] of [[1,[11.25,6,0]],[3,[1.25,6,0]]]){
 transposeEdges[i].curve.axis={degree:2,knots:[2,2,2,7,7,7]};
 transposeEdges[i].curve.poles_mm.splice(1,0,mid);transposeEdges[i].curve.weights=[1,1,1];
}
const transposeFill=fill('coons_four',transposeEdges,{projected_guides:[{source_id:'transposed-inverse',curve:{axis:{degree:2,knots:[4,4,4,9,9,9]},poles_mm:[[3.125,6,.28125],[5.625,6,.46875],[8.125,6,.28125]],weights:[1,1,1]}}]});
assert.equal(transposeFill.status,'success',JSON.stringify(transposeFill));assert.equal(transposeFill.result.projected_guides[0].chart.kind,'transposed_quadratic_shear');
assert.ok(transposeFill.result.projected_guides[0].max_distance_bound_mm<1e-8);
runOppositeNeighborCases(fillSurfaceJson);
return 'PASS: 40 bilinear fills; 8 opposite G1/G2 bridges; N-loop; planar trim; ruled bridge; spatial cap; floating guide; mixed grid/trim G0/G1/G2; projected polynomial/rational guides and four flow modes; concave spatial loop; numerical corner refusal; N-sided mixed continuity; vertical-wall G1/G2; inferred corner maps; native multispan guides; G1 concave seams; two-axis auxiliary trim jets; simultaneous mapped/projected guides; G2 curvature incompatibility; mixed trimmed/grid N-sided fan; exact non-affine quadratic inverse chart; strict G2 concave diagonal solve; transposed quadratic inverse chart.';
}
