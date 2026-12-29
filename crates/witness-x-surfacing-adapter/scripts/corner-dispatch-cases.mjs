// Explicit nonmutating proposal for original insoluble four-wall G1;
// then a separate lower-order strict command chosen by caller.
export function runCornerDispatchCases(Session,fixture){
    const original=JSON.parse(fixture.trim().split('\n')[1]);
    const session=new Session(JSON.stringify({schema_version:1,sources:original.boundaries.map(source=>({kind:'boundary',source}))}));
    const call=(kind,data)=>JSON.parse(session.dispatchJson(JSON.stringify({schema_version:1,command:data===undefined?{kind}:{kind,data}})));
    const base=call('snapshot').snapshot;
    const item={command:{method:'coons_four',boundaries:original.boundaries.map(({source_id,continuity})=>({source_id,continuity})),guides:[],projected_guides:[],options:original.options},selected_faces:[]};
    const strict=call('preview',{base_revision:base.revision_token,commands:[{kind:'fill',data:item}]});
    if(strict.status!=='refused'||strict.error.kernel_failure?.unit!=='degree')throw Error('expected strict numeric corner refusal');
    const p=call('propose_corner_approximation',{base_revision:base.revision_token,item});
    if(p.status!=='success'||p.result.kind!=='corner_approximation')throw Error('explicit corner proposal '+JSON.stringify(p.error||p));
    const {proposal,revised_command}=p.result.data;
    if(JSON.stringify(p.snapshot)!==JSON.stringify(base)||p.result.data.token!==undefined||!proposal.incompatible_corners.length||!revised_command.command.boundaries.every(b=>b.continuity==='G0'))throw Error('approximation mutated state or skipped explicit downgrade');
    const explicit=call('preview',{base_revision:base.revision_token,commands:[{kind:'fill',data:revised_command}]});
    if(explicit.status!=='success'||explicit.result.kind!=='preview')throw Error('explicit revised strict preview failed');
    const receipt=call('commit',{token:explicit.result.data.token});
    if(receipt.status!=='success'||receipt.snapshot.committed.length!==1)throw Error('explicit revised commit failed');
    const stale=call('propose_corner_approximation',{base_revision:base.revision_token,item});
    if(stale.status!=='refused'||stale.error.code!=='stale_proposal')throw Error('stale approximation accepted');
    session.free();
    return 'explicit revision-safe G1 corner proposal and separately selected strict G0 commit';
}
