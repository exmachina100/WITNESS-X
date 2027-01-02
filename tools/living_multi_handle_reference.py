#!/usr/bin/env python3
"""Independent exact rational evaluator for actual emitted native binary64 nets.
No native evaluator imports; Fraction arithmetic and Cox-de Boor recurrence.
"""
import json, math, re, sys
from fractions import Fraction as F
from functools import lru_cache
from math import comb

def exact(s):return F.from_float(float(s))
def parse(path):
    nets={}
    for l in open(path):
        a=re.search(r'LIVING_AXES (\w+) (\d+) (\d+) (\d+) (\[.*?\]) (\[.*?\])',l)
        if a:
            stage,patch,pu,pv,ku,kv=a.groups();key=(stage,int(patch));assert key not in nets
            nets[key]={'axes':[(int(pu),tuple(exact(x) for x in json.loads(ku))),(int(pv),tuple(exact(x) for x in json.loads(kv)))],'poles':[]}
        b=re.search(r'LIVING_POLE (\w+) (\d+) (\d+) ([^ ]+) ([^ ]+) ([^ ]+) ([^\s]+)',l)
        if b:
            stage,patch,i,*components=b.groups();p=nets[(stage,int(patch))]['poles'];assert len(p)==int(i);p.append(tuple(exact(x) for x in components))
    assert set(nets)=={(s,i) for s in ['original','preview1','preview2','committed','undone'] for i in range(2)}
    return nets

def basis(axis,t):
    deg,k=axis;n=len(k)-deg-1
    assert k[deg]<=t<=k[n]
    end=t==k[n]
    @lru_cache(None)
    def b(i,p,d):
        if d>p:return F(0)
        if p==0:return F(int((k[i]<=t<k[i+1]) if not end else (k[i]<t==k[i+1])))
        a=k[i+p]-k[i];z=k[i+p+1]-k[i+1]
        if d:return (p*b(i,p-1,d-1)/a if a else 0)-(p*b(i+1,p-1,d-1)/z if z else 0)
        return ((t-k[i])*b(i,p-1,0)/a if a else 0)+((k[i+p+1]-t)*b(i+1,p-1,0)/z if z else 0)
    return [[b(i,deg,d) for i in range(n)] for d in range(3)]

def jet(net,u,v):
    B,C=basis(net['axes'][0],u),basis(net['axes'][1],v);nu,nv=len(B[0]),len(C[0]);assert nu*nv==len(net['poles'])
    H={};S={}
    for degree in range(3):
        for a in range(degree+1):
            b=degree-a;h=[F(0)]*4
            for j in range(nv):
                for i in range(nu):
                    factor=B[a][i]*C[b][j];x,y,z,w=net['poles'][j*nu+i]
                    for d,p in enumerate((x*w,y*w,z*w,w)):h[d]+=factor*p
            H[a,b]=h;result=h[:3]
            for i in range(a+1):
                for j in range(b+1):
                    if i or j:
                        q=comb(a,i)*comb(b,j)*H[i,j][3]
                        for d in range(3):result[d]-=q*S[a-i,b-j][d]
            assert H[0,0][3]>0
            S[a,b]=[v/H[0,0][3] for v in result]
    return S

def gap(a,b):return max(abs(x-y) for x,y in zip(a,b))
def point(n,u,v):return jet(n,u,v)[0,0]
def main(path):
 n=parse(path);initial=[n['original',i] for i in range(2)];assert [n['undone',i] for i in range(2)]==initial;assert [n['committed',i] for i in range(2)]==[n['preview2',i] for i in range(2)]
 uv=[(F(5),F(9,20)),(F(0),F(16,5))];orig=[point(initial[i],*uv[i]) for i in range(2)];package=point(initial[0],F(14,5),F(1,5));out=[]
 for stage,deltas in [('preview1',[F(2),F(-1)]),('preview2',[F(5,2),F(-5,4)]),('committed',[F(5,2),F(-5,4)])]:
    actual=[n[stage,i] for i in range(2)];target=F(0);exterior=F(0);motion2=F(0);seam=F(0)
    for k,(a,b) in enumerate(zip(initial,actual)):
        assert a['axes']==b['axes'];nu=len(a['axes'][0][1])-a['axes'][0][0]-1;nv=len(a['axes'][1][1])-a['axes'][1][0]-1
        want=orig[k].copy();want[2]+=deltas[k];target=max(target,gap(point(b,*uv[k]),want))
        for i,(p,q) in enumerate(zip(a['poles'],b['poles'])):
            assert p[3]==q[3] and p[3]>0
            motion2=max(motion2,sum((x-y)**2 for x,y in zip(p[:3],q[:3])))
            u,v=i%nu,i//nu
            if v==0 or v==nv-1 or (k==0 and u==0) or (k==1 and u==nu-1):exterior=max(exterior,gap(p[:3],q[:3]))
    pkg=gap(package,point(actual[0],F(14,5),F(1,5)))
    stations=[F(i,64) for i in range(65)]+[t+off for t in (F(1,4),F(3,4)) for off in (-F(1,10**10),F(0),F(1,10**10))]
    for t in stations:
        A=jet(actual[0],F(5),t);B=jet(actual[1],F(0),6-4*t)
        for (i,j),v in A.items():seam=max(seam,gap([x*F(3,100)**i for x in v],[x*F(1,200)**i*(-4)**j for x in B[i,j]]))
    assert target<F(1,10**8) and pkg<F(1,10**8) and exterior<F(1,10**8) and seam<F(1,10**7) and motion2<=900
    out.append({'stage':stage,'target_gap_mm':float(target),'package_gap_mm':float(pkg),'exterior_component_gap_mm':float(exterior),'normalized_world_seam_derivative_gap':float(seam),'whole_positive_weight_pole_motion_mm':math.sqrt(float(motion2)),'seam_stations':len(stations)})
 return {'method':'independent exact Fraction homogeneous Cox-de Boor derivatives','rows':out,'commit_matches_preview':True,'undo_exact':True}
if __name__=='__main__':print(json.dumps(main(sys.argv[1]),indent=2))
