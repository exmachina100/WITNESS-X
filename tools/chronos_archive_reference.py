#!/usr/bin/env python3
"""Independent byte/semantic and exact rational fixture oracle for CHRONOS v1.

Consumes the actual archive emitted by the native test, not a fabricated
measurement, and evaluates Cox-de Boor basis derivatives using Fraction.
The fixed fixture intentionally contains no arbitrary topology claims.
"""
import argparse
from fractions import Fraction as F
from functools import lru_cache
import hashlib
import json
from math import comb, isfinite, sqrt
from pathlib import Path
import struct


def fnv64(data):
    h = 0xCBF29CE484222325
    for b in data:
        h = ((h ^ b) * 0x100000001B3) & ((1 << 64) - 1)
    return h


class Read:
    def __init__(self, data):
        self.data = data
        self.pos = 0

    def take(self, n):
        assert 0 <= n <= len(self.data) - self.pos
        out = self.data[self.pos:self.pos+n]
        self.pos += n
        return out

    def u8(self):
        return self.take(1)[0]

    def u32(self):
        return struct.unpack("<I", self.take(4))[0]

    def u64(self):
        return struct.unpack("<Q", self.take(8))[0]

    def scalar(self):
        x = struct.unpack("<d", self.take(8))[0]
        assert isfinite(x)
        return F.from_float(x)

    def point(self):
        return tuple(self.scalar() for _ in range(3))

    def axis(self):
        degree, n = self.u32(), self.u32()
        assert 1 <= degree <= 12 and 0 < n <= 269
        return degree, tuple(self.scalar() for _ in range(n))

    def surface(self):
        axes = self.axis(), self.axis()
        n = self.u32()
        assert n == (len(axes[0][1])-axes[0][0]-1)*(len(axes[1][1])-axes[1][0]-1)
        p, w = [], []
        for _ in range(n):
            p.append(self.point())
            w.append(self.scalar())
        return {"axes": axes, "poles": p, "weights": w}


def read_archive(path):
    data = path.read_bytes()
    assert len(data) <= 32*1024*1024
    assert data[:8] == b"WXCHRON\0"
    version, n = struct.unpack("<IQ", data[8:20])
    assert version == 1 and n == len(data)-28
    assert fnv64(data[:-8]) == struct.unpack("<Q", data[-8:])[0]
    r = Read(data[20:-8])
    sources = [r.surface() for _ in range(r.u32())]
    assert len(sources) == 2
    seams = []
    for _ in range(r.u32()):
        a, ae, b, be, rev, order = r.u32(), r.u8(), r.u32(), r.u8(), r.u8(), r.u32()
        seams.append((a, ae, b, be, rev, order, r.scalar(), r.scalar()))
    assert seams == [(0,1,1,0,0,2,F(50),F(50))]
    directions = [r.point() for _ in range(r.u32())]
    assert directions == [(0,0,1)]*2
    protected = []
    for _ in range(r.u32()):
        tag, patch = r.u8(), r.u32()
        assert tag in (0,1)
        uv = (r.u32(),r.u32()) if tag==0 else (r.scalar(),r.scalar())
        protected.append((tag,patch,uv,r.point()))
    handles = {}
    for _ in range(r.u32()):
        i, patch = r.u64(), r.u32()
        assert i not in handles
        handles[i]=(patch,(r.scalar(),r.scalar()))
    assert list(handles)==[10,20,30]
    revisions = {}
    for i in range(r.u32()):
        assert r.u64()==i
        parents=[r.u64() for _ in range(r.u32())]
        assert all(x<i for x in parents) and len(set(parents))==len(parents)
        intents={}
        for _ in range(r.u32()):
            k=r.u64()
            assert k in handles and k not in intents
            intents[k]=r.point()
        patches=[]
        for source in range(r.u32()):
            n=r.u32()
            assert n==len(sources[source]["poles"])
            patches.append({**sources[source], "poles":[r.point() for _ in range(n)]})
        assert len(patches)==len(sources)
        revisions[i]={"parents":parents,"intents":intents,"patches":patches}
    branches={}
    for _ in range(r.u32()):
        name=r.take(r.u32()).decode("ascii")
        head,epoch=r.u64(),r.u64()
        assert name not in branches and head in revisions
        branches[name]=(head,epoch)
    assert r.pos==len(r.data)
    assert list(revisions)==[0,1,2,3]
    assert [v["parents"] for v in revisions.values()]==[[],[0],[0],[1,2]]
    assert [list(v["intents"]) for v in revisions.values()]==[[],[10],[20],[10,20]]
    assert revisions[3]["intents"]==revisions[1]["intents"]|revisions[2]["intents"]
    assert branches=={"left":(1,3),"right":(2,1),"trunk":(0,0)}
    assert revisions[0]["patches"]==sources
    return data, sources, protected, handles, revisions, branches


def bases(axis,t,max_order):
    degree, knots=axis
    count=len(knots)-degree-1

    @lru_cache(None)
    def basis(i,p,d):
        if d>p:
            return F(0)
        if p==0:
            return F(int(knots[i]<=t<knots[i+1] or t==knots[-1] and knots[i]<t==knots[i+1]))
        a=knots[i+p]-knots[i]
        b=knots[i+p+1]-knots[i+1]
        if d:
            return (p*basis(i,p-1,d-1)/a if a else 0)-(p*basis(i+1,p-1,d-1)/b if b else 0)
        return ((t-knots[i])*basis(i,p-1,0)/a if a else 0)+((knots[i+p+1]-t)*basis(i+1,p-1,0)/b if b else 0)

    return [[basis(i,degree,d) for i in range(count)] for d in range(max_order+1)]


def jet(surface,u,v,max_order):
    bu=bases(surface["axes"][0],u,max_order)
    bv=bases(surface["axes"][1],v,max_order)
    nu=len(bu[0])
    homogeneous={}
    result={}
    for total in range(max_order+1):
        for a in range(total+1):
            b=total-a
            numerator=[F(0)]*3
            denom=F(0)
            for k,(p,w) in enumerate(zip(surface["poles"],surface["weights"])):
                factor=bu[a][k%nu]*bv[b][k//nu]*w
                denom+=factor
                for d in range(3):
                    numerator[d]+=factor*p[d]
            homogeneous[a,b]=denom
            for i in range(a+1):
                for j in range(b+1):
                    if i or j:
                        factor=comb(a,i)*comb(b,j)*homogeneous[i,j]
                        old=result[a-i,b-j]
                        for d in range(3):
                            numerator[d]-=factor*old[d]
            result[a,b]=tuple(x/homogeneous[0,0] for x in numerator)
    return result


def distance(a,b):
    return sqrt(float(sum((x-y)**2 for x,y in zip(a,b))))


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--archive",type=Path,required=True)
    arg=parser.parse_args()
    data,sources,protected,handles,revisions,branches=read_archive(arg.archive)
    # Independently verify original positive rational weights and exact intended
    # original Greville fixture geometry, not just post-archive residuals.
    for p,s in enumerate(sources):
        degree,knots=s["axes"][0]
        assert degree==3 and s["axes"][1]==s["axes"][0]
        expected_knots=tuple(map(F,[0,0,0,0,.5,1,1,1,1]))
        assert knots==expected_knots
        for k,(point,w) in enumerate(zip(s["poles"],s["weights"])):
            i,j=k%5,k//5
            x=sum(knots[i+1:i+4])/3
            y=sum(knots[j+1:j+4])/3
            assert distance(point,(50*(p+x),60*y,0))<=1e-12
            assert w==F.from_float([1.,.9,.6,.8,1.][j])
    # All protected constraints and semantic intents checked on every actual
    # native revision snapshot. Independent exact basis evaluation at world targets.
    assert any(x[0]==0 for x in protected) and any(x[0]==1 for x in protected)
    peak_protect=0.0
    peak_intent=0.0
    checked_protected=0
    checked_intents=0
    for revision in revisions.values():
        patches=revision["patches"]
        for tag,p,uv,target in protected:
            actual=patches[p]["poles"][uv[1]*5+uv[0]] if tag==0 else jet(patches[p],*uv,0)[0,0]
            peak_protect=max(peak_protect,distance(actual,target));checked_protected+=1
        for i,target in revision["intents"].items():
            patch,uv=handles[i]
            peak_intent=max(peak_intent,distance(jet(patches[patch],*uv,0)[0,0],target));checked_intents+=1
    for i,delta in ((10,3),(20,-2)):
        patch,uv=handles[i]
        orig=jet(sources[patch],*uv,0)[0,0]
        target=revisions[3]["intents"][i]
        assert distance(target,(orig[0],orig[1],orig[2]+delta))<=1e-8
    assert peak_protect<=1e-8 and peak_intent<=1e-8
    peak_seam=0.0
    for revision in revisions.values():
        a,b=revision["patches"]
        for k in range(51):
            t=F(k,50)
            x=jet(a,F(1),t,2)
            y=jet(b,F(0),t,2)
            for i,j in x:
                peak_seam=max(peak_seam,distance(x[i,j],y[i,j])/50**i)
    assert peak_seam<=1e-7
    print(json.dumps({
        "actual_archive_sha256":hashlib.sha256(data).hexdigest(),
        "actual_archive_bytes":len(data),
        "revision_count":len(revisions),
        "branch_heads_epochs":branches,
        "retained_merge_parents":revisions[3]["parents"],
        "original_rational_coefficients_verified":50,
        "original_protected_constraints_checked":checked_protected,
        "semantic_intents_checked":checked_intents,
        "exact_fraction_seam_stations":204,
        "max_world_seam_jet_residual":peak_seam,
        "max_protected_residual_mm":peak_protect,
        "max_intent_residual_mm":peak_intent,
        "scope":"actual native archive independently decoded; exact Fraction Cox-de Boor rational derivatives, bounded fixture only",
    },indent=2,sort_keys=True))


if __name__=="__main__":
    main()
