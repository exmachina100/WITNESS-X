import assert from 'node:assert/strict';
import {readFile} from 'node:fs/promises';
const url=new URL('../pkg/witness_x_surfacing_adapter.js',import.meta.url);
const {initSync,fillSurfaceJson}=await import(url);
initSync({module:await readFile(new URL('./witness_x_surfacing_adapter_bg.wasm',url))});
const dist=(a,b)=>Math.hypot(...a.map((x,i)=>x-b[i]));
const lerp=(a,b,f)=>a.map((x,i)=>x+(b[i]-x)*f);
const param=(a,f)=>a[0]+(a[1]-a[0])*f;
function domain(a){return [a.knots[a.degree],a.knots[a.knots.length-a.degree-1]];}
function basis(a,t){
  const {knots:k,degree:p}=a,n=k.length-p-1;const [lo,hi]=domain(a);
  if(t===hi){const b=Array(n).fill(0);b[n-1]=1;return b;}
  assert(t>=lo-1e-10&&t<=hi+1e-10);
  t=Math.max(lo,Math.min(hi,t));
  let b=Array(k.length-1).fill(0).map((_,i)=>k[i]<=t&&t<k[i+1]?1:0);
  for(let j=1;j<=p;j++) b=b.slice(0,-1).map((v,i)=>(k[i+j]===k[i]?0:(t-k[i])/(k[i+j]-k[i])*v)+(k[i+j+1]===k[i+1]?0:(k[i+j+1]-t)/(k[i+j+1]-k[i+1])*b[i+1]));
  return b.slice(0,n);
}
function curve(c,t,uv=false){
  const b=basis(c.axis,t),p=uv?c.poles_uv:c.poles_mm;
  let out=Array(p[0].length).fill(0),den=0;
  for(let i=0;i<b.length;i++){const w=b[i]*c.weights[i];den+=w;out=out.map((a,d)=>a+w*p[i][d]);}
  return out.map(x=>x/den);
}
function surf(s,u,v){
 const a=basis(s.u,u),b=basis(s.v,v);
 let out=[0,0,0],den=0;
 for(let j=0;j<b.length;j++)for(let i=0;i<a.length;i++){const k=j*a.length+i,w=a[i]*b[j]*s.weights[k];den+=w;out=out.map((v,d)=>v+w*s.poles_mm[k][d]);}
 return out.map(x=>x/den);
}
function locEval(result,seg,t){
 const l=seg.output,f=(t-seg.source_span[0])/(seg.source_span[1]-seg.source_span[0]),p=result.patches[l.patch],tt=param(l.native_span,f);
 if(l.location==='trim'){const uv=curve(p.trim_arcs[l.arc],tt,true);return surf(p.surface,...uv);}
 const u=domain(p.surface.u),v=domain(p.surface.v);
 const uv={u_min:[u[0],tt],u_max:[u[1],tt],v_min:[tt,v[0]],v_max:[tt,v[1]]}[l.side];
 return surf(p.surface,...uv);
}
function cover(segments,t){
 return segments.find(s=>t>=s.source_span[0]-1e-12&&t<=s.source_span[1]+1e-12);
}
function request(method,boundaries,options){
 const res=JSON.parse(fillSurfaceJson(JSON.stringify({schema_version:1,base_revision:'review-1',method,boundaries,options})));
 assert.equal(res.status,'success',JSON.stringify(res));return res.result;
}
const axis=(p,a,b)=>({degree:p,knots:[...Array(p+1).fill(a),...Array(p+1).fill(b)]});
const line=(source_id,a,b)=>({source_id,curve:{axis:axis(1,2,7),poles_mm:[a,b],weights:[1,1]}});
const square=[[0,0,0],[3,0,0],[3,2,0],[0,2,0]];
const lines=square.map((a,i)=>line('square'+i,a,square[(i+1)%4]));
const guide={source_id:'projected-diagonal',curve:{axis:axis(4,0,1),poles_mm:Array.from({length:5},(_,i)=>{const f=.25+.5*i/4;return [3*f,2*f,[9/256,15/256,59/768,15/256,9/256][i]]}),weights:[1,1,1,1,1]}};
let maxGuide=0;
for(const boundary_flow of ['natural','normal','next','adjacent']){
 const r=request('coons_four',lines,{quality:'max',boundary_flow,projected_guides:[guide]});
 const g=r.projected_guides[0]; assert.equal(g.source_id,guide.source_id);assert.deepEqual(g.source_domain,[0,1]);
 const uvPath={axis:axis(g.uv_poles.length-1,...g.source_domain),poles_uv:g.uv_poles,weights:g.uv_weights};
 for(let i=0;i<=64;i++){const t=i/64,uv=curve(uvPath,t,true);maxGuide=Math.max(maxGuide,dist(surf(r.patches[0].surface,...uv),curve(guide.curve,t)));}
}
const verts=[[0,0],[8,0],[8,7],[5,7],[5,3],[3,3],[3,7],[0,7]];
const pts=verts.map((p,i)=>[p[0],p[1],.07*Math.sin(i)]);
const loop=verts.map((p,i)=>{const j=(i+1)%8,d=verts[j].map((x,k)=>x-p[k]),l=Math.hypot(...d),mid=[(p[0]+verts[j][0])/2-d[1]/l*.04,(p[1]+verts[j][1])/2+d[0]/l*.04,.3+.02*i];return {source_id:'edge-'+i,curve:{axis:axis(2,0,1),poles_mm:[pts[i],mid,pts[j]],weights:[1,.65,1]}};});
const r=request('concave_spatial_loop',loop,{plane:{origin_mm:[0,0,0],u_direction:[1,0,0],v_direction:[0,1,0]}});
const j=r.concave_spatial_join;
assert.equal(j.regions.length,6);assert.equal(j.diagonals.length,5);
let maxOuter=0,maxDiag=0,maxCap=0,checks=0;
for(const b of r.boundaries){const c=loop.find(q=>q.source_id===b.source_id).curve;
 for(let i=0;i<=64;i++){const t=i/64,seg=cover(b.segments,t);assert(seg,'source interval missing');maxOuter=Math.max(maxOuter,dist(locEval(r,seg,t),curve(c,t)));checks++;}
}
for(const d of j.diagonals){
 const [a,b]=d.vertices.map(x=>j.arc_vertices_mm[x]);
 for(let k=0;k<=64;k++){
  const f=k/64,p=lerp(a,b,f),positions=[];
  for(const [ri,ei] of d.sides){
   const region=j.regions[ri],local=region.local_edges[ei];
   const t=region.vertices[ei]===d.vertices[0]?f:1-f,seg=cover(local,t);assert(seg,'diagonal interval missing');
   const q=locEval(r,seg,t);positions.push(q);maxDiag=Math.max(maxDiag,dist(p,q));checks++;
  }
  maxDiag=Math.max(maxDiag,dist(...positions));
 }
}
for(const region of j.regions){
 const cap=r.patches[region.join.center_patch];assert(cap.trim_arcs.length);
 for(const [ri,ti,reverse] of region.join.ring_to_center_trim){
   const ring=r.patches[ri].surface,trim=cap.trim_arcs[ti],u=domain(ring.u),v=domain(ring.v),t=domain(trim.axis);
   for(let k=0;k<=64;k++){const f=k/64,p=surf(ring,param(u,f),v[1]),q=surf(cap.surface,...curve(trim,param(t,reverse?1-f:f),true));maxCap=Math.max(maxCap,dist(p,q));checks++;}
 }
}
assert(maxGuide<=1e-8);assert(maxOuter<=1e-8);assert(maxDiag<=1e-8);assert(maxCap<=1e-8);
console.log(JSON.stringify({maxGuide,maxOuter,maxDiag,maxCap,checks,regions:j.regions.length,diagonals:j.diagonals.length,patches:r.patches.length},null,2));
