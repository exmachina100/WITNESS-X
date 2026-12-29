export function runRegenerateCases(Session){
    const v=[[0,0,0],[10,0,0],[10,10,0],[0,10,0]];
    const bounds=v.map((a,i)=>{const b=v[(i+1)%4];return {source_id:'original-regen-'+i,curve:{axis:{degree:2,knots:[0,0,0,1,1,1]},poles_mm:[a,[(a[0]+b[0])/2,(a[1]+b[1])/2,.2*(i+1)],b],weights:[1,1,1]},continuity:'G0'};});
    const session=new Session(JSON.stringify({schema_version:1,sources:bounds.map(source=>({kind:'boundary',source}))}));
    const call=(kind,data)=>JSON.parse(session.dispatchJson(JSON.stringify({schema_version:1,command:data===undefined?{kind}:{kind,data}})));
    const check=(r,k)=>{if(r.status!=='success')throw Error(k+' '+JSON.stringify(r.error));return r;};
    const command={kind:'fill',data:{command:{method:'coons_four',boundaries:bounds.map(({source_id,continuity})=>({source_id,continuity})),guides:[],projected_guides:[],options:{}},selected_faces:[]}};
    const base=check(call('snapshot'),'snapshot').snapshot;
    let p=check(call('preview',{base_revision:base.revision_token,commands:[command]}),'initial');
    const receipt=check(call('commit',{token:p.result.data.token}),'commit');
    const id=receipt.result.data.operation_ids[0];
    const before=check(call('get_operation',{operation_id:id}),'before').result.data;
    command.data.command.options.flatness=.2;
    command.data.command.options.tension=.1;
    p=check(call('regenerate',{base_revision:receipt.snapshot.revision_token,operation_id:id,command}),'regenerate preview');
    if(JSON.stringify(p.snapshot)!==JSON.stringify(receipt.snapshot))throw Error('regeneration preview mutated state');
    const next=check(call('commit',{token:p.result.data.token}),'regenerated commit');
    const after=check(call('get_operation',{operation_id:id}),'after').result.data;
    if(next.result.data.operation_ids[0]!==id||next.snapshot.committed.length!==1||JSON.stringify(before.native_patch_ids)!==JSON.stringify(after.native_patch_ids)||JSON.stringify(before.result.data.patches)===JSON.stringify(after.result.data.patches))throw Error('regeneration did not preserve stable IDs and change geometry');
    const undo=check(call('undo',{base_revision:next.snapshot.revision_token}),'undo regenerated');
    if(JSON.stringify(check(call('get_operation',{operation_id:id}),'undo query').result.data)!==JSON.stringify(before))throw Error('undo did not restore original geometry');
    check(call('redo',{base_revision:undo.snapshot.revision_token}),'redo regenerated');
    if(JSON.stringify(check(call('get_operation',{operation_id:id}),'redo query').result.data)!==JSON.stringify(after))throw Error('redo did not restore regenerated geometry');
    session.free();
    return 'actual original-ID fill regeneration preview commit undo redo';
}
