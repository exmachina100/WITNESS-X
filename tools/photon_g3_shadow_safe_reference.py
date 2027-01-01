"""Independent exact stored-float G3 and optical/finite-plane root oracle.
Consumes actual native record output, not reconstructed solver samples.
"""
import argparse
from fractions import Fraction as F
from math import comb, sqrt
import json
import re
import struct

def q(n): return F.from_float(struct.unpack(">d",struct.pack(">Q",n))[0])
def record(log,label):
    return [json.loads(x) for x in re.findall(r"\["+label+r"\] (\{[^\n]+\})",log)]
def vec(a,b,op):return tuple(op(x,y) for x,y in zip(a,b))
def add(a,b):return vec(a,b,lambda x,y:x+y)
def sub(a,b):return vec(a,b,lambda x,y:x-y)
def scale(a,b):return tuple(x*b for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def poly(net,nu,nv,u,v):
    pu,pv=nu-1,nv-1
    bu=[comb(pu,i)*u**i*(1-u)**(pu-i) for i in range(nu)]
    bv=[comb(pv,j)*v**j*(1-v)**(pv-j) for j in range(nv)]
    return tuple(sum(net[j*nu+i][k]*bu[i]*bv[j] for j in range(nv) for i in range(nu)) for k in range(3))
def jets(net,u,v):
    du=[scale(sub(net[j*11+i+1],net[j*11+i]),10) for j in range(13) for i in range(10)]
    dv=[scale(sub(net[(j+1)*11+i],net[j*11+i]),12) for j in range(12) for i in range(11)]
    return poly(net,11,13,u,v),poly(du,10,13,u,v),poly(dv,11,12,u,v)
def seam_row(net,j,order,left):
    start=10-order if left else 0
    return tuple(sum((-1)**(order-k)*comb(order,k)*net[j*11+start+k][c] for k in range(order+1)) for c in range(3))
def contained(bounds,x):
    return all(a<=b for a,b in [tuple(map(F.from_float,bounds))]) and F.from_float(bounds[0])<=x<=F.from_float(bounds[1])
def split_line(values,t):
    row=list(values);left=[row[0]];right=[row[-1]]
    while len(row)>1:
        row=[(1-t)*a+t*b for a,b in zip(row,row[1:])]
        left.append(row[0]);right.append(row[-1])
    return left,list(reversed(right))
def restrict_line(values,lo,hi):
    if hi==0:return [values[0]]*len(values)
    left,_=split_line(values,hi)
    _,right=split_line(left,lo/hi)
    return right
def restrict_hull(values,nu,nv,uv):
    rows=[restrict_line(values[j*nu:(j+1)*nu],*uv[0]) for j in range(nv)]
    cols=[restrict_line([rows[j][i] for j in range(nv)],*uv[1]) for i in range(nu)]
    flat=[v for c in cols for v in c]
    return min(flat),max(flat)
def mul_range(r,d):
    a,b=(r[0]*d,r[1]*d)
    return min(a,b),max(a,b)
def source_proofs(log,nets):
    count=0;leaves=0;minimum=None;stages=set()
    for r in record(log,"PHOTON022-DIRECTION"):
        stage=r["stage"];panel={"native-left":0,"native-right":1}[r["source"]]
        stages.add(stage);net=nets[stage,panel]
        u,v=map(q,r["uv"]);p=poly(net,11,13,u,v)
        emitter=tuple(map(q,r["emitter"]));d=sub(emitter,p)
        upward=r["upward"];assert d[2]>0 if upward else d[2]<0
        xmin=F(panel*10);ymin=F(0)
        assert p[0]==xmin+10*u and p[1]==3*v
        assert all(net[j*11+i][0]==xmin+i and net[j*11+i][1]==F(j,4) for j in range(13) for i in range(11))
        # Exact connected projected t interval, containing original t=0.
        lo,hi=F(0),F(1)
        for k,ends in enumerate([(xmin,xmin+10),(ymin,F(3))]):
            if d[k]:
                aa,bb=sorted(((ends[0]-p[k])/d[k],(ends[1]-p[k])/d[k]))
                lo=max(lo,aa);hi=min(hi,bb)
            else:assert ends[0]<=p[k]<=ends[1]
        assert lo==0 and lo<=hi
        outer=list(map(F.from_float,r["projected"]))
        assert outer[0]<=lo<=hi<=outer[1]
        du=[10*(net[j*11+i+1][2]-net[j*11+i][2]) for j in range(13) for i in range(10)]
        dv=[12*(net[(j+1)*11+i][2]-net[j*11+i][2]) for j in range(12) for i in range(11)]
        prev=outer[0]
        for interval,margin in r["leaves"]:
            a,b=map(F.from_float,interval)
            assert a==prev and a<=b;prev=b
            actual_lo=max(a,lo);actual_hi=min(b,hi)
            if actual_lo>actual_hi:
                continue
            assert margin is not None and margin>0
            # Exact Bernstein restriction hull. Independently subdivide
            # any interval where this oracle's hull is wider than native.
            stack=[(actual_lo,actual_hi,0)]
            while stack:
                t0,t1,depth=stack.pop()
                uvbox=[sorted(((p[0]+d[0]*t0-xmin)/10,(p[0]+d[0]*t1-xmin)/10)),
                       sorted(((p[1]+d[1]*t0)/3,(p[1]+d[1]*t1)/3))]
                assert all(0<=x[0]<=x[1]<=1 for x in uvbox)
                hu=mul_range(restrict_hull(du,10,13,uvbox),d[0]/10)
                hv=mul_range(restrict_hull(dv,11,12,uvbox),d[1]/3)
                rate=(hu[0]+hv[0]-d[2],hu[1]+hv[1]-d[2])
                lower=-rate[1] if upward else rate[0]
                if lower>0:
                    minimum=lower if minimum is None else min(minimum,lower)
                else:
                    assert depth<16 and t0<t1,(r["source"],r["stage"],depth,float(lower))
                    m=(t0+t1)/2
                    stack.extend([(t0,m,depth+1),(m,t1,depth+1)])
            leaves+=1
        assert prev==outer[1]
        count+=1
    assert count>0 and "original" in stages and minimum is not None
    return dict(source_directional_proofs=count,source_directional_leaves=leaves,independent_margin_lower=float(minimum),stages=sorted(stages))
def main():
    parser=argparse.ArgumentParser();parser.add_argument("--native-log",required=True);args=parser.parse_args()
    log=open(args.native_log).read()
    nets={}
    for r in record(log,"PHOTON022-SEAM"):
        assert [q(x) for x in r["weights"]]==[F(1)]*143
        assert [[q(x) for x in k] for k in r["knots"]]==[[F(0)]*11+[F(1)]*11,[F(0)]*13+[F(1)]*13]
        nets[r["stage"],r["panel"]]=[tuple(q(x) for x in p) for p in r["poles"]]
    assert set(nets)=={(s,i) for s in ["original","candidate"] for i in [0,1]}
    for stage in ["original","candidate"]:
        for j in range(13):
            for order in range(4):
                assert seam_row(nets[stage,0],j,order,True)==seam_row(nets[stage,1],j,order,False),(stage,j,order)
    assert nets["original",0]!=nets["candidate",0]
    errs=[];station_count=0
    for r in record(log,"PHOTON022-OPTICAL"):
        y=F.from_float(float(r["y"]));camera=(F(0),y,F(1600));total=F(0);weights=F(0)
        for panel,ub,vb,db,wb in r["samples"]:
            u,v,target,weight=map(q,(ub,vb,db,wb))
            p,du,dv=jets(nets[r["stage"],panel],u,v)
            n=cross(du,dv);i=sub(p,camera);d=sub(i,scale(n,2*dot(i,n)/dot(n,n)))
            t=-((p[1]-y)*d[1]+(p[2]-1600)*d[2])/(d[1]**2+d[2]**2)
            assert t>0
            f=(p[0]+t*d[0]+10000)/20000
            assert 0<f<1
            gap2=(p[1]+t*d[1]-y)**2+(p[2]+t*d[2]-1600)**2
            total+=weight*((f-target)**2+gap2/64);weights+=weight;station_count+=1
        rms=sqrt(float(total/weights));err=abs(rms-r["rms"])
        assert err<1e-12,(r["stage"],r["y"],rms,r["rms"],err)
        errs.append(err)
    assert len(errs)==4
    s,=record(log,"PHOTON022-SCREEN")
    assert [q(x) for x in s["weights"]]==[F(1)]*16
    assert [[q(x) for x in k] for k in s["knots"]]==[[F(0)]*3+[F(1,2)]+[F(1)]*3]*2
    sp=[tuple(q(x) for x in p) for p in s["poles"]]
    assert sp==[(-250+130*u,y,F(800)) for y in [F(-1),F(0),F(2),F(3)] for u in [F(0),F(1,4),F(3,4),F(1)]]
    b,=record(log,"PHOTON022-BLOCKER");panel={"native-left":0,"native-right":1}[b["source"]]
    p=poly(nets["original",panel],11,13,*map(q,b["uv_bits"]))
    end=tuple(map(q,b["end_bits"]));d=sub(end,p)
    t=(800-p[2])/d[2];world=add(p,scale(d,t))
    uv=((world[0]+250)/130,(world[1]+1)/4)
    assert 0<t<1 and all(0<x<1 for x in uv)
    assert contained(b["segment"],t) and all(contained(a,v) for a,v in zip(b["native"],uv)) and all(contained(a,v) for a,v in zip(b["world"],world))
    width=(F.from_float(b["segment"][1])-F.from_float(b["segment"][0]))*sum(abs(x) for x in d)
    assert width<=F(1,10**7)
    g,=record(log,"PHOTON022-GRAZING")
    point=poly(nets["original",0],11,13,F(1,4),F(1,4))
    z=F(94986559295,274877906944)
    assert point==(F(5,2),F(3,4),z)
    assert tuple(map(q,g["end_bits"]))==(F(13,2),F(3,4),z+16)
    assert [tuple(map(q,p)) for p in g["poles"]]==[(x,y,z+dz) for y in [F(1,4),F(5,4)] for x,dz in [(F(7,2),F(65,16)),(F(9,2),F(127,16)),(F(11,2),F(193,16))]]
    # Entire grazing difference z_screen-z_ray=.25*(u-.5)^2,
    # nonnegative, exact zero at t=.5. No sign crossing.
    assert poly([tuple(map(q,p)) for p in g["poles"]],3,2,F(1,2),F(1,2))==(F(9,2),F(3,4),z+8)
    print(json.dumps(dict(exact_third_order_row_checks=104,independent_optical_stations=station_count,max_rms_delta=max(errs),blocker_fraction=float(t),blocker_world_mm=list(map(float,world)),root_width_upper_mm=float(width),exact_grazing=True,**source_proofs(log,nets)),indent=2))
if __name__=="__main__":main()
