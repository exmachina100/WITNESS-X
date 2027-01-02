"""Independent exact rational oracle, no Rust implementation dependency."""
import json,struct,sys,math
from fractions import Fraction as F
AX={"Xy":(0,1,2),"Xz":(0,2,1),"Yx":(1,0,2),"Yz":(1,2,0),"Zx":(2,0,1),"Zy":(2,1,0)}
def exact(bits):return F(struct.unpack(">d",struct.pack(">Q",bits))[0])
O=tuple(map(F,(-2,-2,2)));D=tuple(map(F,(1,1,-1)))
def point(t):return tuple(a+t*b for a,b in zip(O,D))
def proof(poles,axis):
    p=[tuple(map(exact,x)) for x in poles];u,v,h=axis
    assert p[0][h]==p[1][h]==p[2][h]==p[3][h]
    assert p[0][u]==p[2][u] and p[1][u]==p[3][u]
    assert p[0][v]==p[1][v] and p[2][v]==p[3][v]
    t=(p[0][h]-O[h])/D[h];q=point(t)
    uv=((q[u]-p[0][u])/(p[1][u]-p[0][u]),(q[v]-p[0][v])/(p[2][v]-p[0][v]))
    return t,q,uv
def prove_trim(rings,aperture):
    assert len(rings)==1+int(aperture)
    boundary=[(F(0),F(0)),(F(1),F(0)),(F(1),F(1)),(F(0),F(1))]
    for i,arc in enumerate(rings[0]):
        a,b=[tuple(map(exact,p)) for p in arc]
        assert a[:2]==boundary[i] and b[:2]==boundary[(i+1)%4] and a[2]==b[2]==1
    if aperture:
        assert len(rings[1])==4
        ends=[]
        for arc in rings[1]:
            h=[(exact(x)-F(1,2),exact(y)-F(1,2),exact(w)) for x,y,w in arc]
            ends.append((h[0][:2],h[-1][:2]))
            coeff=[F(0)]*5
            for i,(x,y,w) in enumerate(h):
                for j,(a,b,v) in enumerate(h):
                    coeff[i+j]+=F(math.comb(2,i)*math.comb(2,j),math.comb(4,i+j))*w*v*(x*a+y*b-F(1,16))
            assert coeff==[0]*5
        assert all(ends[i][1]==ends[(i+1)%4][0] for i in range(4))
        assert {p[0] for p in ends}=={(F(1,4),0),(0,F(1,4)),(-F(1,4),0),(0,-F(1,4))}
def main():
    # Analytic central ray, exact circle aperture and independent reflection.
    assert point(F(1))==(-1,-1,1) and point(F(2))==(0,0,0)
    assert tuple(x if i!=2 else -x for i,x in enumerate(D))==(1,1,1)
    assert tuple(F(1,2)*v for v in (2,2,2))==(1,1,1)
    if len(sys.argv)==1:
        print("analytic fixture-only exact ray/plane/reflect law PASS; no native evidence")
        return
    seen=set();legs=set()
    for line in open(sys.argv[1]):
        if "[PHOTON024_LEG]" in line:
            r=json.loads(line.split("[PHOTON024_LEG]",1)[1])
            key=(r["projection"],r["leg"]);assert key not in legs;legs.add(key)
            assert r["source"]=="studio"
            axis=AX[key[0]];u,v,h=axis
            src=[tuple(map(exact,x)) for x in r["source_poles"]]
            uv=list(map(exact,r["source_uv"]))
            start=tuple(src[0][k]+uv[0]*(src[1][k]-src[0][k])+uv[1]*(src[2][k]-src[0][k]) for k in range(3))
            end=tuple(map(exact,r["endpoint"]))
            studio=[tuple(map(exact,x)) for x in r["studio_poles"]]
            assert all(x[h]==1 for x in studio)
            t=(studio[0][h]-start[h])/(end[h]-start[h])
            q=tuple(a+t*(b-a) for a,b in zip(start,end))
            original_uv=((q[u]-studio[0][u])/(studio[1][u]-studio[0][u]),(q[v]-studio[0][v])/(studio[2][v]-studio[0][v]))
            assert abs(t-F(1,2))<=F(1,10**7)
            lo,hi=map(exact,r["segment"]);assert lo<=t<=hi and 6*(hi-lo)<=F(1,10**7)
            for bound,x in zip(r["world"],q):
                lo,hi=map(exact,bound);assert lo<=x<=hi and abs(x-1)<=F(1,10**7)
            for bound,x in zip(r["uv"],original_uv):
                lo,hi=map(exact,bound);assert lo<=x<=hi and 0<x<1
            continue
        if "[PHOTON024]" not in line:continue
        r=json.loads(line.split("[PHOTON024]",1)[1]);key=(r["projection"],r["aperture"])
        assert key not in seen;seen.add(key)
        assert all(list(map(exact,w))==[1]*4 for w in r["weights"])
        prove_trim(r["rings"],key[1])
        mirror=proof(r["poles"][0],AX["Xy"]);screen=proof(r["poles"][1],AX[key[0]])
        assert mirror[0]==2 and screen[0]==1 and screen[2]==(F(1,2),F(1,2))
        assert sum((u-F(1,2))**2 for u in screen[2]) < F(1,16)
        expect=mirror if key[1] else screen
        assert r["selected"]==("mirror" if key[1] else "foreground")
        assert max(abs(exact(b)-v) for b,v in zip(r["world"],expect[1]))<=F(1,10**7)
        assert max(abs(exact(b)-v) for b,v in zip(r["uv"],expect[2]))<=F(1,10**7)
        assert abs(float(exact(r["depth"]))-float(expect[0])*math.sqrt(3))<=1e-7
    assert seen=={(p,a) for p in AX for a in (False,True)}
    assert legs=={(p,l) for p in ("Zy","Yz","Xz","Zx") for l in (0,1)}
    print("12 actual native projection/trim/frontmost and 8 emitter leg records independently replayed")
if __name__=="__main__":main()
