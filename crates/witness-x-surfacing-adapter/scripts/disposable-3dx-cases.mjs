// Actual stateful browser/Node WASM dispatch, using the existing immutable
// coons edge fixture plus an independently constructed exact graph wedge.
export function runDisposable3dxCases(Session, boxFixture) {
  const check=(condition,message)=>{if(!condition)throw Error(message)};
  const fill=JSON.parse(boxFixture.trim().split('\n')[0]);
  const sources=fill.boundaries.map(source=>({kind:'boundary',source}));
  const graph=(source_id,upper)=>{
    const poles_mm=[];
    const xx=[1,1.5,2], x2=[1,2,4], y2=[0,0,4];
    for(let j=0;j<3;j++)for(let i=0;i<3;i++){
      poles_mm.push([xx[i],j,2+x2[i]/8+y2[j]/16+(upper?1:-1)*(xx[i]-1)/2]);
    }
    return {kind:'native_face',source:{source_id,surface:{
      u:{degree:2,knots:[.5,.5,.5,1,1,1]},v:{degree:2,knots:[0,0,0,1,1,1]},poles_mm,weights:Array(9).fill(1)
    }}};
  };
  sources.push(graph('dispatch-lower',false),graph('dispatch-upper',true));
  const open=JSON.stringify({schema_version:1,sources});
  const session=new Session(open),foreign=new Session(open);
  const commands=[{kind:'fill',data:{command:{method:fill.method,boundaries:fill.boundaries.map(({source_id,continuity})=>({source_id,continuity})),guides:[],projected_guides:[],options:fill.options},selected_faces:[]}},
    {kind:'graph_wedge',data:{lower_source_id:'dispatch-lower',upper_source_id:'dispatch-upper',projection_axes:[0,1,2],tolerance_mm:1e-8}}];
  const call=(target,kind,data)=>JSON.parse(target.dispatchJson(JSON.stringify({schema_version:1,command:data===undefined?{kind}:{kind,data}})));
  const success=r=>{check(r.status==='success',JSON.stringify(r.error||r));return r};
  const refusal=(r,code)=>check(r.status==='refused'&&r.error.code===code,'expected '+code+' got '+JSON.stringify(r.error||r));
  const start=success(call(session,'snapshot')).snapshot;
  const p=success(call(session,'preview',{base_revision:start.revision_token,commands})).result.data;
  const stale=success(call(session,'preview',{base_revision:start.revision_token,commands})).result.data;
  check(p.proposal.results[0].kind==='fill'&&p.proposal.results[0].data.patches.length===1,'native surface preview');
  check(p.proposal.results[1].kind==='graph_wedge'&&p.proposal.results[1].data.enclosure_verified&&p.proposal.results[1].data.faces.length===5,'native solid preview');
  refusal(call(foreign,'commit',{token:p.token}),'foreign_proposal');
  const altered=JSON.parse(p.token);altered.results[1].data.collapsed_side=0;
  refusal(call(session,'commit',{token:JSON.stringify(altered)}),'tampered_proposal');
  check(success(call(session,'snapshot')).snapshot.revision==='0','preview/tamper no model change');
  const committed=success(call(session,'commit',{token:p.token}));
  check(committed.snapshot.revision==='1'&&committed.snapshot.transaction_count===1&&committed.result.data.operation_ids.join(',')==='1,2','atomic commit');
  refusal(call(session,'commit',{token:stale.token}),'stale_proposal');
  const f=success(call(session,'get_operation',{operation_id:'1'})).result.data;
  const w=success(call(session,'get_operation',{operation_id:'2'})).result.data;
  check(f.native_patch_ids[0].operation_id==='1'&&f.native_patch_links.length===4,'actual native committed surface links');
  check(w.result.data.enclosure_verified&&w.result.data.source_links[0].source_id==='dispatch-lower','actual retained solid source links');
  refusal(call(session,'undo',{base_revision:start.revision_token}),'stale_proposal');
  const undo=success(call(session,'undo',{base_revision:committed.snapshot.revision_token})).snapshot;
  check(undo.committed.length===0&&undo.revision==='2','undo complete transaction');
  refusal(call(session,'get_operation',{operation_id:'2'}),'unknown_committed_operation');
  const redo=success(call(session,'redo',{base_revision:undo.revision_token})).snapshot;
  check(redo.committed.length===2&&redo.revision==='3','redo same operation ids');
  check(JSON.stringify(success(call(session,'get_operation',{operation_id:'1'})).result.data)===JSON.stringify(f),'surface exact redo');
  check(JSON.stringify(success(call(session,'get_operation',{operation_id:'2'})).result.data)===JSON.stringify(w),'solid exact redo');
  const pending=success(call(session,'preview',{base_revision:redo.revision_token,commands})).result.data;
  success(call(session,'discard',{token:pending.token}));
  refusal(call(session,'commit',{token:pending.token}),'unknown_proposal');
  session.free();foreign.free();
  return 'PASS disposable 3DX native surface+solid preview, commit, typed refusals, query, undo/redo';
}
