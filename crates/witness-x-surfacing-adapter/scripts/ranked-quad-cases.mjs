// Independent rational tensor basis evaluation of actual serialized native
// patch geometry; runs unchanged in Node and browser WASM smoke.
const check=(x,m)=>{if(!x)throw Error('ranked quad: '+m)};
const dist=(a,b)=>Math.hypot(...a.map((x,i)=>x-b[i]));
const param=(s,f)=>f===0?s[0]:f===1?s[1]:s[0]+(s[1]-s[0])*f;
const domain=a=>[a.knots[a.degree],a.knots[a.knots.length-a.degree-1]];
function basis(a,t){
  const {knots:k,degree:p}=a,n=k.length-p-1,[lo,hi]=domain(a);
  if(t===hi){const b=Array(n).fill(0);b[n-1]=1;return b;}
  check(t>=lo-1e-10&&t<=hi+1e-10,'native domain');
  t=Math.max(lo,Math.min(hi,t));
  let b=Array(k.length-1).fill(0).map((_,i)=>k[i]<=t&&t<k[i+1]?1:0);
  for(let j=1;j<=p;j++)b=b.slice(0,-1).map((v,i)=>(k[i+j]===k[i]?0:(t-k[i])/(k[i+j]-k[i])*v)+(k[i+j+1]===k[i+1]?0:(k[i+j+1]-t)/(k[i+j+1]-k[i+1])*b[i+1]));
  return b.slice(0,n);
}
function curve(c,t){
  const b=basis(c.axis,t);let out=[0,0,0],den=0;
  for(let i=0;i<b.length;i++){const w=b[i]*c.weights[i];den+=w;out=out.map((x,d)=>x+w*c.poles_mm[i][d]);}
  return out.map(x=>x/den);
}
function surf(s,u,v){
  const a=basis(s.u,u),b=basis(s.v,v);let out=[0,0,0],den=0;
  for(let j=0;j<b.length;j++)for(let i=0;i<a.length;i++){const k=j*a.length+i,w=a[i]*b[j]*s.weights[k];den+=w;out=out.map((x,d)=>x+w*s.poles_mm[k][d]);}
  return out.map(x=>x/den);
}
function output(c,l,f){
  check(l.location==='grid','non-grid output');const s=c.patches[l.patch].surface,u=domain(s.u),v=domain(s.v),t=param(l.native_span,f);
  const uv={u_min:[u[0],t],u_max:[u[1],t],v_min:[t,v[0]],v_max:[t,v[1]]}[l.side];
  return surf(s,...uv);
}
function mapped(c,segs,t){
  const s=segs.find(s=>t>=s.source_span[0]&&t<=s.source_span[1]);
  check(s,'source segment coverage');return output(c,s.output,(t-s.source_span[0])/(s.source_span[1]-s.source_span[0]));
}
export function runRankedQuadCases(preview,fixture){
  const request=JSON.parse(fixture),call=r=>JSON.parse(preview(JSON.stringify(r)));
  const raw=call(request);
  check(raw.status==='ranked',JSON.stringify(raw));
  const r=raw.result,ids=request.boundaries.map(b=>b.source_id);
  check(r.base_revision===request.base_revision&&JSON.stringify(r.original_source_ids)===JSON.stringify(ids),'actual revision/IDs');
  check(JSON.stringify(r.ranked.map(c=>c.patches.length))==='[3,18]','actual ranked quad count');
  let maxGap=0,n=0;
  for(const [rank,c] of r.ranked.entries()){
    check(c.rank===rank&&c.min_native_projected_normal_bound>0&&c.min_sampled_normalized_jacobian>0,'actual certificate/quality');
    for(const b of c.boundaries){
      const src=request.boundaries[b.source_curve_index];
      check(src.source_id===b.source_id&&b.requested_continuity==='G0'&&b.achieved_continuity==='G0','original source continuity');
      for(const s of b.segments)for(let j=0;j<=64;j++){
        const f=j/64,t=param(s.source_span,f);
        maxGap=Math.max(maxGap,dist(curve(src.curve,t),output(c,s.output,f)));n++;
      }
    }
    for(const d of c.diagonals){
      check(JSON.stringify(d.vertex_source_ids)===JSON.stringify(d.vertices.map(i=>ids[i])),'diagonal original source IDs');
      const a=request.boundaries[d.vertices[0]].curve.poles_mm[0],b=request.boundaries[d.vertices[1]].curve.poles_mm[0];
      for(let j=0;j<=64;j++){const f=j/64,expected=a.map((x,i)=>x+(b[i]-x)*f),p=mapped(c,d.sides[0],f),q=mapped(c,d.sides[1],f);
        maxGap=Math.max(maxGap,dist(p,q),dist(p,expected),dist(q,expected));n++;
      }
    }
    for(const s of c.spokes)for(let j=0;j<=64;j++){
      const f=j/64;maxGap=Math.max(maxGap,dist(output(c,s.sides[0],f),output(c,s.sides[1],f)));n++;
    }
    for(const region of c.regions)check(JSON.stringify(region.vertex_source_ids)===JSON.stringify(region.vertices.map(i=>ids[i])),'region original source IDs');
  }
  check(n>1000&&maxGap<1e-8,'independent source and seam residuals');
  const restricted=call({...request,options:{...request.options,max_patches:3}});
  check(restricted.status==='ranked'&&restricted.result.ranked.length===1&&restricted.result.ranked[0].patches.length===3,'hard patch budget');
  const impossible=call({...request,options:{...request.options,min_sampled_normalized_jacobian:1}});
  check(impossible.status==='refused'&&impossible.error.code==='kernel_refusal','hard Jacobian budget');
  const higher=call({...request,options:{...request.options,shared_continuity:'G2'}});
  check(higher.status==='refused'&&higher.error.code==='unsupported','higher continuity explicitly refused');
  const duplicate=call({...request,boundaries:request.boundaries.map((b,i)=>i===1?{...b,source_id:ids[0]}:b)});
  check(duplicate.status==='refused'&&duplicate.error.code==='invalid_input','duplicate identity refused');
  return 'ranked quad preview: 3 vs 18 actual patches; '+n+' independent mapped samples; max gap '+maxGap+' mm; hard constraints verified';
}
