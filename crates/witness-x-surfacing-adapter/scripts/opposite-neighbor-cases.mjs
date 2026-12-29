// Independent synthetic opposite retained sides. Two selected edges only;
// the two lateral rails are unselected, disposable and must be free to bow.
// The input planes deliberately pitch away from the seed ruled plane.
const assert=(ok,msg)=>{if(!ok)throw Error(msg);};
const sub=(a,b)=>a.map((x,i)=>x-b[i]);
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
const angle=(a,b)=>Math.atan2(Math.hypot(...cross(a,b)),Math.abs(dot(a,b)))*180/Math.PI;
const axis=(a,b)=>({degree:1,knots:[a,a,b,b]});
const edge=(source_id,points,continuity,neighbor)=>({
    source_id,curve:{axis:axis(2,7),poles_mm:points,weights:[1,1]},continuity,neighbor
});
const support=(rows)=>({u:axis(2,7),v:axis(0,1),poles_mm:rows,weights:[1,1,1,1]});
export function oppositeNeighborRequests(){
    const requests=[];
    const W=12, L=10;
    for(const [k,lowerOrder,upperOrder] of [[0,'G1','G1'],[1,'G2','G2'],[2,'G1','G2'],[3,'G2','G1']]){
        for(const reverse of [false,true]){
            const m0=0.08+0.025*k,m1=-0.11-0.02*k;
            const a=[0,0,0],b=[W,0,0],c=[W,L,0],d=[0,L,0];
            const lower={
                kind:'grid',face_id:'lower-retained',surface:support([[0,-L,-m0*L],[W,-L,-m0*L],a,b]),
                edge:'v_max',native_span:[2,7],reverse:false,
            };
            const upper={
                kind:'grid',face_id:'upper-retained',surface:support([d,c,[0,2*L,m1*L],[W,2*L,m1*L]]),
                edge:'v_min',native_span:[2,7],reverse,
            };
            requests.push({request:{
                schema_version:1,base_revision:'opposite-regression:'+k+':'+reverse,method:'ruled_two',
                boundaries:[edge('lower-picked',[a,b],lowerOrder,lower),edge('upper-picked',reverse?[c,d]:[d,c],upperOrder,upper)],
                options:{reverse_second:reverse,quality:'high',normal_direction:[0,0,1]},
            },m0,m1});
        }
    }
    return requests;
}
export function runOppositeNeighborCases(fillSurfaceJson){
    for(const {request,m0,m1} of oppositeNeighborRequests()){
        const response=JSON.parse(fillSurfaceJson(JSON.stringify(request)));
        assert(response.status==='success',JSON.stringify(response));
        const r=response.result;
        assert(r.patches.length===1,'opposite bridge should produce one NURBS support');
        assert(r.boundaries.length===2,'only two picked boundaries, never synthesize source IDs');
        for(let i=0;i<2;i++){
            const report=r.boundaries[i],input=request.boundaries[i];
            assert(report.source_id===input.source_id,'source identity mismatch');
            assert(report.requested_continuity===input.continuity,'continuity silently downgraded');
            assert(report.max_gap_mm<=1e-8,'picked boundary not preserved');
            assert(report.max_neighbor_gap_mm<=1e-8,'neighbor position mismatch');
            assert(report.max_neighbor_normal_angle_deg!==null&&report.max_neighbor_normal_angle_deg<=0.1,'G1 mismatch');
            if(input.continuity==='G2')assert(report.max_neighbor_shape_operator_gap!==null&&report.max_neighbor_shape_operator_gap<=1e-7,'G2 mismatch');
        }
        const s=r.patches[0].surface, nu=s.u.knots.length-s.u.degree-1,nv=s.v.knots.length-s.v.degree-1;
        assert(nu>=2&&nv>=4,'bridge not elevated for tangent matching');
        // Independent normal geometry at 4 corners, from the clamped
        // rational control net. Positive rational poles scale endpoint
        // derivative lengths but do not alter the directions below.
        for(const u of [0,nu-1]){
            const adjacentU=u===0?1:nu-2;
            for(const v of [0,nv-1]){
                const adjacentV=v===0?1:nv-2;
                const P=s.poles_mm[v*nu+u];
                const U=sub(s.poles_mm[v*nu+adjacentU],P);
                const V=sub(s.poles_mm[adjacentV*nu+u],P);
                const normal=cross(U,V);
                assert(Math.hypot(...normal)>1e-10,'singular corner');
                const expected=[0,-(v===0?m0:m1),1];
                assert(angle(normal,expected)<=0.1,'independent corner tangent mismatch');
            }
        }
        assert(s.poles_mm.some(p=>Math.abs(p[2])>0.01),'synthetic lateral rails wrongly locked to ruled seed');
        assert(r.patches[0].projected_normal_lower_bound>0,'no regularity guard');
    }
    return '8 opposite-edge G1/G2/mixed, reversed/nonreversed synthetic-rail fixtures passed.';
}
