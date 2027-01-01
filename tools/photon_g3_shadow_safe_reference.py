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
    assert any(nets["original",0]!=nets["candidate",0] for _ in [0])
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
    print(json.dumps(dict(exact_third_order_row_checks=104,independent_optical_stations=station_count,max_rms_delta=max(errs),blocker_fraction=float(t),blocker_world_mm=list(map(float,world)),root_width_upper_mm=float(width),exact_grazing=True),indent=2))
if __name__=="__main__":main()
