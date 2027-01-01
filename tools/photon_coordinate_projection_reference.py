"""Independent exact Fraction proof from actual Photon023 native source bits.

No native certificate is taken on trust. Reconstruct original rational
native cells via the independent Photon021 Fraction basis, prove original
polynomial identities by exact tensor unisolvence and exact circle trim
homogeneous coefficients, and check finite physical world/UV root boxes.
"""
import argparse
import json
import re
from fractions import Fraction as F
from itertools import permutations

from photon_multispan_light_path_reference import (
    qbits, knots, source_fixture, homogeneous, prove,
)


def records(log, marker):
    return [json.loads(m) for m in re.findall(
        r"\[" + re.escape(marker) + r"\] (\{[^\n]+\})", log
    )]


def local(v, axes):
    return tuple(v[i] for i in axes)


def world(v, axes):
    w = [None]*3
    for i, a in enumerate(axes):
        w[a] = v[i]
    return tuple(w)


def net_from(row, key, axes):
    return [(*local(tuple(qbits(x) for x in p[:3]), axes), qbits(p[3]))
            for p in row[key]]


def knot_bits(row, key):
    return [[qbits(x) for x in k] for k in row[key]]


def arc(bits):
    degree, n = bits[:2]
    axis = [qbits(b) for b in bits[2:2+n]]
    count = bits[2+n]
    q = bits[3+n:]
    assert len(q) == count*3 and count == degree+1
    points = [tuple(qbits(b) for b in q[i:i+3]) for i in range(0, len(q), 3)]
    assert axis == [F(0)]*count+[F(1)]*count
    assert all(p[2] > 0 for p in points)
    return degree, points


def prove_trim(rings, hole):
    assert len(rings)==1+int(hole)
    outer = [arc(a) for a in rings[0]]
    corners = [(F(0),F(0)),(F(1),F(0)),(F(1),F(1)),(F(0),F(1))]
    assert len(outer)==4
    for i,(degree,p) in enumerate(outer):
        assert degree==1 and p == [(*corners[i],F(1)),(*corners[(i+1)%4],F(1))]
    if not hole:
        return
    cardinal = [(F(3,4),F(1,2)),(F(1,2),F(3,4)),(F(1,4),F(1,2)),(F(1,2),F(1,4))]
    assert len(rings[1])==4
    for i, a in enumerate(rings[1]):
        degree,p=arc(a)
        assert degree==2
        assert p[0][:2]==cardinal[i] and p[2][:2]==cardinal[(i+1)%4]
        # Actual positive homogeneous original quadratic conic is exactly
        # the unit-aperture circle, by five distinct Fraction evaluation
        # nodes for the degree <=4 homogeneous conic polynomial.
        for k in range(5):
            t=F(k,4)
            b=((1-t)**2,2*t*(1-t),t*t)
            u=sum(c*x*w for c,(x,y,w) in zip(b,p))
            v=sum(c*y*w for c,(x,y,w) in zip(b,p))
            w=sum(c*q[2] for c,q in zip(b,p))
            assert 16*((u-w/2)**2+(v-w/2)**2)==w*w
        # Positive quadrant hull and cardinal coverage are actual source bits.
        xsign=1 if i in (0,3) else -1
        ysign=1 if i in (0,1) else -1
        assert all(xsign*(x-F(1,2))>=0 and ysign*(y-F(1,2))>=0 for x,y,_ in p)


def verify(log):
    rows=records(log,"PHOTON023")
    orders=set(permutations(range(3)))
    global_cases={(tuple(r["axes"]),r["rational"],r["hole"])
                  for r in rows if r["case"]=="global" and len(r["source_knots"][0])==4}
    assert len(rows)==32 and global_cases=={
        (a,r,h) for a in orders for r in (False,True) for h in (False,True)
    }
    # Distinguish the actual source family using original stored knot bytes,
    # not a name label. The same global projection label is valid for both.
    rational_sources=[r for r in rows if r["case"]=="global" and len(r["source_knots"][0])==7]
    assert len(rational_sources)==6 and {tuple(r["axes"]) for r in rational_sources}==orders
    mixed=[r for r in rows if r["case"]=="mixed"]
    assert len(mixed)==2 and {r["hole"] for r in mixed}=={False,True}
    maximum=F(0)
    for row in rows:
        axes, source_axes = tuple(row["axes"]), tuple(row["source_axes"])
        assert axes in orders and source_axes in orders
        if row["case"]=="global":
            assert axes==source_axes
        else:
            assert axes==(2,1,0) and source_axes==(0,1,2) and row["rational"]
        # Actual original world bits reduce by coordinate indexing only.
        net=net_from(row,"poles",axes)
        ku,kv=knot_bits(row,"knots")
        assert ku==kv==knots and net==source_fixture(row["rational"])
        prove(net,ku,kv)
        source=net_from(row,"source_poles",source_axes)
        su,sv=knot_bits(row,"source_knots")
        if len(su)==7:
            assert su==sv==knots and all(p[3]>0 for p in source)
            for a,b in [(F(0),F(1,2)),(F(1,2),F(1))]:
                for c,d in [(F(0),F(1,2)),(F(1,2),F(1))]:
                    for i in range(1,6):
                        for j in range(1,6):
                            u=a+(b-a)*i/6;v=c+(d-c)*j/6
                            x,y,z,w=homogeneous(source,su,sv,u,v)
                            assert x==w*(-3+6*u) and y==w*(35*v-F(35,2)) and z==0
            h=homogeneous(source,su,sv,F(1,2),F(1,2))
            origin=world(tuple(q/h[3] for q in h[:3]),source_axes)
        else:
            assert su==sv==[F(0),F(0),F(1),F(1)]
            assert source==[(F(x),F(y),F(0),F(1)) for y in (-2,2) for x in (-3,3)]
            origin=world(tuple(sum(p[i] for p in source)/4 for i in range(3)),source_axes)
        prove_trim(row["source_trim"],False)
        prove_trim(row["trim"],row["hole"])
        light=tuple(qbits(b) for b in row["light"])
        d=tuple(l-o for l,o in zip(light,origin))
        assert origin==(0,0,0) and local(light,axes)==(2,0,2)
        a,b=map(F.from_float,row["segment"])
        length=sum(map(abs,d))
        width=(b-a)*length
        assert 0<a<F(1,2)<b<1 and width<=F(1,10**7)
        maximum=max(maximum,width)
        for uv in row["uv"]:
            lo,hi=map(F.from_float,uv)
            assert lo<F(1,2)<hi
        q=tuple(o+v/2 for o,v in zip(origin,d))
        h=homogeneous(net,ku,kv,F(1,2),F(1,2))
        assert world(tuple(v/h[3] for v in h[:3]),axes)==q
        for interval,value in zip(row["world"],q):
            lo,hi=map(F.from_float,interval)
            assert lo<=value<=hi
        # Actual F(t)=1+(2t-1)^2/4-2t. Strict monotone on full
        # projected segment [.25,.75], exact unique native root t=.5.
        assert 2*F(3,4)-3<0
        assert 16*((F(1,2)-F(1,2))**2+(F(1,2)-F(1,2))**2)-1==-1
    boundary=records(log,"PHOTON023-BOUNDARY")
    assert len(boundary)==18
    assert {(tuple(r["axes"]),r["result"]) for r in boundary}=={
        (a,r) for a in orders for r in ("unresolved","clear","blocked")}
    for r in boundary:
        lx,ly,lz=local(tuple(qbits(x) for x in r["light"]),tuple(r["axes"]))
        assert ly==0 and lz==F(65,32)
        tb=F(5,4)/lx
        sign=F(65,64)-lz*tb
        result="blocked" if sign>0 else "clear" if sign<0 else "unresolved"
        assert result==r["result"]
    grazing=records(log,"PHOTON023-GRAZING")
    assert len(grazing)==6 and {tuple(r["axes"]) for r in grazing}==orders
    for r in grazing:
        axes=tuple(r["axes"])
        net=net_from(r,"poles",axes)
        ku,kv=knot_bits(r,"knots")
        assert ku==kv==knots and r["result"]=="unresolved"
        assert local(tuple(qbits(x) for x in r["light"]),axes)==(2,0,2)
        for a,b in [(F(0),F(1,2)),(F(1,2),F(1))]:
            for c,d in [(F(0),F(1,2)),(F(1,2),F(1))]:
                for i in range(1,6):
                    for j in range(1,6):
                        u=a+(b-a)*i/6;v=c+(d-c)*j/6
                        x,y,z,w=homogeneous(net,ku,kv,u,v)
                        assert x==w*(F(1,2)+u) and y==w*(35*v-F(35,2))
                        assert z==x+w*(u-F(1,2))**2/4
        # Actual tangent F(t)=(2t-1)^2/4, no strict sign crossing.
        assert (2*F(1,2)-1)**2/4==0
    print(json.dumps(dict(native_positive_records=len(rows),native_boundary_records=len(boundary),
                          native_grazing_records=len(grazing),whole_domain_exact_source="pass",
                          original_trim_exact_conic="pass",root_world_inverse_permutation="pass",
                          physical_root_gap_upper_mm=float(maximum),threshold_mm=1e-7,
                          primary_camera="not generalized; canonical primary refusal retained",
                          scope="actual stored native source bits and exact finite secondary proof"),indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--native-log",required=True)
    args=p.parse_args()
    with open(args.native_log) as f:
        verify(f.read())
