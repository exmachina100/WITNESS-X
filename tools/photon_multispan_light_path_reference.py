"""Independent exact Fraction polynomial identity and light-leg oracle.
Optional native-log mode verifies exact exported Rust stored bit patterns and
actual root enclosures. Standalone mode is source-fixture math, not Rust proof.
"""
from fractions import Fraction as F
from functools import lru_cache
import argparse
import json
import struct
import re

def qbits(n):
    return F.from_float(struct.unpack(">d", struct.pack(">Q", n))[0])

knots = [F(0)] * 3 + [F(1,2)] + [F(1)] * 3

def source_fixture(rational):
    x = [F(1,2),F(3,4),F(5,4),F(3,2)]
    y = [F(-35,2),F(-21,2),F(15,2),F(35,2)] if rational else [F(-35,2),F(-35,4),F(35,4),F(35,2)]
    z = [F(17,16), F(1), F(1), F(17,16)]
    w = [F(1,2),F(5,8),F(7,8),F(1)] if rational else [F(1)]*4
    return [(x[i], y[j], z[i], w[j]) for j in range(4) for i in range(4)]

def basis(t, k):
    if t == k[-1]:
        return [F(0),F(0),F(0),F(1)]
    @lru_cache(None)
    def b(i,p):
        if p==0: return F(k[i]<=t<k[i+1])
        a=k[i+p]-k[i]
        c=k[i+p+1]-k[i+1]
        return ((t-k[i])/a*b(i,p-1) if a else 0)+((k[i+p+1]-t)/c*b(i+1,p-1) if c else 0)
    return [b(i,2) for i in range(4)]

def homogeneous(net, ku, kv, u,v):
    bu,bv=basis(u,ku),basis(v,kv)
    h=[F(0)]*4
    for i in range(4):
        for j in range(4):
            x,y,z,w=net[j*4+i]
            for k,q in enumerate((x*w,y*w,z*w,w)):
                h[k]+=bu[i]*bv[j]*q
    return h

def prove(net,ku,kv):
    assert all(p[3]>0 for p in net)
    # On each native cell the difference Hx - W*X_affine is polynomial
    # degree <=3 in each coordinate. Same for Hy and for Hz minus W times
    # quadratic expected Z (degree <=4 U, <=2 V). A 5x5 distinct exact tensor
    # grid proves all zero coefficients by unisolvence, not approximate sampling.
    for a,b in [(F(0),F(1,2)),(F(1,2),F(1))]:
        for c,d in [(F(0),F(1,2)),(F(1,2),F(1))]:
            for i in range(1,6):
                for j in range(1,6):
                    u=a+(b-a)*i/6;v=c+(d-c)*j/6
                    x,y,z,w=homogeneous(net,ku,kv,u,v)
                    assert x==w*(F(1,2)+u)
                    assert y==w*(35*v-F(35,2))
                    assert z==w*(1+(u-F(1,2))**2/4)
    x,y,z,w=homogeneous(net,ku,kv,F(1,2),F(1,2))
    assert (x/w,y/w,z/w)==(F(1),F(0),F(1))

def audit_native(log):
    rows=[json.loads(x) for x in re.findall(r"\[PHOTON021\] (\{[^\n]+\})",log)]
    assert len(rows)==4 and {(r["rational"],r["hole"]) for r in rows}=={(a,b) for a in [False,True] for b in [False,True]}
    for r in rows:
        net=[tuple(qbits(x) for x in p) for p in r["poles"]]
        ku,kv=[[qbits(x) for x in k] for k in r["knots"]]
        assert ku==knots and kv==knots and net==source_fixture(r["rational"])
        prove(net,ku,kv)
        a,b=map(F.from_float,r["segment"])
        assert 0<a<F(1,2)<b<1 and 4*(b-a)<=F(1,10**7)
        for uv in r["uv"]:
            l,h=map(F.from_float,uv)
            assert l<F(1,2)<h
        for world,p in zip(r["world"],[F(1),F(0),F(1)]):
            l,h=map(F.from_float,world)
            assert l<=p<=h
    return len(rows)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--native-log")
    args=parser.parse_args()
    for rational in [False,True]:
        prove(source_fixture(rational),knots,knots)
    # Ray from (0,0,0) to (2,0,2): u=2t-.5, v=.5.
    # F(t) = 1+(2t-1)^2/4-2t; derivative 2t-3 <0 on [.25,.75].
    t=F(1,2)
    assert 1+(2*t-1)**2/4-2*t==0
    assert 2*F(3,4)-3 < 0
    # q_z=2.03125 t. At aperture boundary u=.75, t=1.25/L_x;
    # F positive => monotone root to right (material), negative => aperture.
    signs=[]
    for dx in [-2e-10,0.,2e-10]:
        lx=F.from_float(2.5+dx)
        tb=F(5,4)/lx
        gap=F(65,64)-F(65,32)*tb
        signs.append((gap>0)-(gap<0))
    assert signs==[-1,0,1]
    # Grazing z=x+(u-.5)^2/4: F>=0, zero exactly at t=.5.
    assert (2*t-1)**2/4==0
    count=audit_native(open(args.native_log).read()) if args.native_log else 0
    print(json.dumps(dict(exact_coefficient_identities="pass",native_records_verified=count,root="1/2",world=["1","0","1"],native_uv=["1/2","1/2"],aperture_edge_signs=signs,grazing="zero_without_sign_change",scope="source-fixture only" if not count else "exact Rust source bits + actual enclosing roots"),indent=2))

if __name__=="__main__": main()
