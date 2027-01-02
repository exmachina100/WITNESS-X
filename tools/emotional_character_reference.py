#!/usr/bin/env python3
"""Independent exact polynomial Bernstein evaluation of emitted native surfaces.
Unit-weight admitted profile; uses standard-library Fraction/Decimal only.
"""
import json,re,sys,math
from fractions import Fraction as F
from decimal import Decimal,localcontext
from math import comb

def exact(s):return F.from_float(float(s))
def parse(path):
 nets={};cases={}
 for l in open(path):
    a=re.search(r'CHARACTER_AXES (\d+) (\w+) (\d+) (\d+) (\[.*?\]) (\[.*?\])',l)
    if 'CHARACTER_AXES ' in l:assert a,'malformed axes record'
    if a:
        case,stage,pu,pv,ku,kv=a.groups();assert (int(pu),int(pv))==(10,10);assert (int(case),stage) not in nets;nets[int(case),stage]={'ku':tuple(map(exact,json.loads(ku))),'kv':tuple(map(exact,json.loads(kv))),'poles':[]}
    b=re.search(r'CHARACTER_POLE (\d+) (\w+) (\d+) ([^ ]+) ([^ ]+) ([^ ]+) ([^\s]+)',l)
    if 'CHARACTER_POLE ' in l:assert b,'malformed pole record'
    if b:
        case,stage,i,*components=b.groups();p=nets[int(case),stage]['poles'];assert len(p)==int(i);p.append(tuple(map(exact,components)))
    c=re.search(r'CHARACTER_CASE (\d+) target_u=([^ ]+) target_v=([^ ]+).* projected=([^ ]+) pole_motion=([^\s]+)',l)
    if 'CHARACTER_CASE ' in l:assert c,'malformed case record'
    if c:
        case,u,v,bound,motion=c.groups();case=int(case);assert case not in cases;assert math.isfinite(float(bound)) and float(bound)>0;assert math.isfinite(float(motion)) and float(motion)>=0;cases[case]=(F(u),F(v),float(bound),float(motion))
 assert set(nets)=={(i,s) for i in range(3) for s in ('original','actual')} and set(cases)=={0,1,2}
 assert all(len(n['poles'])==121 for n in nets.values())
 return nets,cases

def basis(n,i,t):
 if i<0 or i>n:return F(0)
 return comb(n,i)*t**i*(1-t)**(n-i)
def db(n,i,t,d):
 # d-th Bernstein derivative from finite difference identity.
 return math.prod(range(n-d+1,n+1))*sum((-1)**(d-j)*comb(d,j)*basis(n-d,i-j,t) for j in range(d+1))
def jet(net,u,v,order=3):
 # Normalized chart derivatives; physical normal curvature is invariant
 # under positive affine parameter scaling.
 p=net['poles'];assert len(p)==121 and all(x[3]==1 for x in p)
 U=[[db(10,i,u,d) for i in range(11)] for d in range(order+1)]
 V=[[db(10,j,v,d) for j in range(11)] for d in range(order+1)]
 out={}
 for a in range(order+1):
    for b in range(order+1-a):
        out[a,b]=[sum(U[a][i]*V[b][j]*p[j*11+i][k] for j in range(11) for i in range(11)) for k in range(3)]
 return out

def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
def dec(x):return Decimal(x.numerator)/Decimal(x.denominator)
def length_dec(v):return dec(dot(v,v)).sqrt()
def gap(a,b):return max(abs(x-y) for x,y in zip(a,b))
def mode(t):return (4*t*(1-t))**4

def parse_motion(path):
 # Additional proper rigid rotation with three nonzero normal components:
 # native emits all changed exact binary64 poles and the budget for 32 edits.
 bounds={}; motions={}
 for line in open(path):
    b=re.search(r'CHARACTER_MOTION_BOUND (\d+) ([^\s]+)',line)
    if 'CHARACTER_MOTION_BOUND ' in line:assert b,'malformed motion bound record'
    if b:
        case,value=b.groups();case=int(case);assert case not in bounds;bounds[case]=exact(value);assert bounds[case]>=0
    p=re.search(r'CHARACTER_MOTION_POLE (\d+) (\d+) (.*)',line)
    if 'CHARACTER_MOTION_POLE ' in line:assert p,'malformed motion pole record'
    if p:
        case,j,values=p.groups();case,j=int(case),int(j);coords=list(map(exact,values.split()));assert len(coords)==6
        m=motions.setdefault(case,{});assert j not in m;m[j]=sum((a-b)**2 for a,b in zip(coords[:3],coords[3:]))
 assert set(bounds)==set(motions)==set(range(32))
 expected={11*j+k for j in range(4,7) for k in range(4,7)}
 assert all(set(p)==expected and all(x>0 for x in p.values()) for p in motions.values())
 assert all(bounds[i]>0 and bounds[i]**2>=max(motions[i].values()) for i in bounds)
 return bounds,motions

def main(path):
 nets,cases=parse(path);bounds,motions=parse_motion(path);rows=[]
 with localcontext() as ctx:
    ctx.prec=65
    for i,(tu,tv,reported,motion_report) in sorted(cases.items()):
        src,act=nets[i,'original'],nets[i,'actual'];assert src['ku']==act['ku'] and src['kv']==act['kv']
        for axis in ('ku','kv'):
            ks=src[axis];assert len(ks)==22 and ks[:11]==(ks[0],)*11 and ks[11:]==(ks[-1],)*11 and ks[0]<ks[-1]
        if i==2:
            assert src['ku'][0]==10**16 and src['ku'][-1]==10**16+2
            assert F.from_float(float((src['ku'][0]+src['ku'][-1])/2)) != (src['ku'][0]+src['ku'][-1])/2
        c0=jet(src,F(1,2),F(1,2),2);c1=jet(act,F(1,2),F(1,2),2);normal=cross(c1[1,0],c1[0,1]);normal0=cross(c0[1,0],c0[0,1]);assert dot(normal,normal0)>0
        achieved=[dec(dot(c1[j],normal))/length_dec(normal)/dec(dot(c1[k],c1[k])) for j,k in [((2,0),(1,0)),((0,2),(0,1))]]
        target=max(abs(achieved[0]-dec(tu)),abs(achieved[1]-dec(tv)));assert target<Decimal('1e-8')
        protected=max(gap(c0[k],c1[k]) for k in [(0,0),(1,0),(0,1),(1,1)]);assert protected<F(1,10**8)
        # Independent analytic graph mode using known 4×3 orthogonal baseline,
        # signed source curvatures +.05 and -.6/9, rigid rotation case1.
        ax=(tu-F(1,20))*8;ay=(tv+F(1,15))*F(9,2);n=[F(1),F(0),F(0)] if i else [F(0),F(0),F(1)];sample=F(0);perimeter=F(0);motion2=F(0)
        for j in range(17):
            for k in range(17):
                u=F(k,16);v=F(j,16);base=jet(src,u,v,0)[0,0];actual=jet(act,u,v,0)[0,0]
                if i==2:
                    # Actual cubic source x=100u,y=60v,z=120u^3;
                    # analytic normalized center curvature and unit normal
                    # (irrational) evaluated independently in Decimal.
                    assert base==[100*u,60*v,120*u**3]
                    assert c0[1,0]==[100,0,90] and c0[2,0]==[0,0,360]
                    normal_len=Decimal(18100).sqrt()
                    old_ku=Decimal(36000)/(normal_len*Decimal(18100))
                    amplitude=(dec(tu)-old_ku)*Decimal(18100)/2
                    scalar=dec(mode(u)*mode(v)*(u-F(1,2))**2)*amplitude
                    expected=[dec(x)+scalar*Decimal(nc)/normal_len for x,nc in zip(base,[-90,0,100])]
                    sample=max(sample,max(abs(dec(a)-b) for a,b in zip(actual,expected)))
                else:
                    delta=mode(u)*mode(v)*(ax*(u-F(1,2))**2+ay*(v-F(1,2))**2);sample=max(sample,gap(actual,[x+delta*y for x,y in zip(base,n)]))
        for k in range(17):
            t=F(k,16)
            for u,v in [(F(0),t),(F(1),t),(t,F(0)),(t,F(1))]:
                a,b=jet(src,u,v),jet(act,u,v);perimeter=max(perimeter,max(gap(a[k],b[k]) for k in a))
        for j,(a,b) in enumerate(zip(src['poles'],act['poles'])):
            u,v=j%11,j//11;assert a[3]==b[3]==1
            if not (4<=u<=6 and 4<=v<=6):assert a==b
            motion2=max(motion2,sum((x-y)**2 for x,y in zip(a[:3],b[:3])))
        assert sample<F(1,10**8) and perimeter<F(1,10**8) and motion2<=(10000 if i==2 else 9)
        assert motion_report>=0 and (motion2==0 or motion_report>0) and F.from_float(motion_report)**2>=motion2
        # Independent whole projected derivative control-pair lower bound:
        # derivatives are convex combinations of these complete native
        # single-span Bernstein derivative control nets. Compute exact
        # numerators of all cross products against original center normal.
        p=act['poles'];du_span=act['ku'][-1]-act['ku'][0];dv_span=act['kv'][-1]-act['kv'][0]
        du=[[10*(p[j*11+k+1][c]-p[j*11+k][c])/du_span for c in range(3)] for j in range(11) for k in range(10)]
        dv=[[10*(p[(j+1)*11+k][c]-p[j*11+k][c])/dv_span for c in range(3)] for j in range(10) for k in range(11)]
        lower=dec(min(dot(cross(a,b),normal0) for a in du for b in dv))/length_dec(normal0)
        assert lower>0 and 0<reported<=float(lower)+1e-10 and abs(math.sqrt(float(motion2))-motion_report)<1e-12
        rows.append({'case':i,'target_curvature_error_per_mm':float(target),'protected_center_normalized_jet_gap':float(protected),'analytic_world_sample_gap_mm':float(sample),'complete_boundary_normalized_three_jet_gap':float(perimeter),'actual_pole_motion_bound_mm':math.sqrt(float(motion2)),'independent_projected_control_pair_lower_bound':float(lower),'native_projected_lower_bound':reported,'derivative_control_pairs':len(du)*len(dv),'world_stations':289,'boundary_stations':68})
 return {'method':'independent exact Fraction Bernstein and Decimal normal curvature, whole projected control-pair lower bound, exact dyadic squared motion admission','rows':rows,'tilted_motion_cases':len(bounds),'tilted_moved_poles_checked':sum(map(len,motions.values())),'all_reported_motion_bounds_outward':True}
if __name__=='__main__':print(json.dumps(main(sys.argv[1]),indent=2))
