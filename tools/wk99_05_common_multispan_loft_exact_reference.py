#!/usr/bin/env python3
"""Independent Fraction oracle. Native CSV optional; no native pass claimed without it."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
import csv
import json
import math
import sys

P=3
K=[F(-2)]*4+[F(-1)]+[F(2)]*4
W=[F(1),F(1,2),F(1),F(3,4),F(1)]
X=[[0,2,4,7,9],[1,3,6,9,12],[-1,1,5,8,11]]
Y=[[0,1,3,2,4],[0,4,1,5,2],[2,0,4,3,6]]
Z=[1,6,16]
US=list(map(F,[-2,-1.75,-1.5,-1.25,-1,-.5,0,.5,1,1.5,2]))
TS=[F(0),F(1,8),F(1,4),F(1,2),F(3,4),F(7,8),F(1)]


def original_jet(section,u,side="right"):
    # Evaluate the original native knot vector directly, not a kernel
    # extraction or polynomial fitted from its samples.
    spans=[i for i in range(P,len(W)) if K[i]<K[i+1] and K[i]<=u<=K[i+1]]
    span=(spans[-1] if side=="right" else spans[0])
    @lru_cache(None)
    def n(i,d,o):
        if i<0 or i+d+1>=len(K) or o>d:return F(0)
        if d==0:return F(i==span) if o==0 else F(0)
        a,b=K[i+d]-K[i],K[i+d+1]-K[i+1]
        if o==0:
            return ((u-K[i])*n(i,d-1,0)/a if a else 0)+((K[i+d+1]-u)*n(i+1,d-1,0)/b if b else 0)
        return (d*n(i,d-1,o-1)/a if a else 0)-(d*n(i+1,d-1,o-1)/b if b else 0)
    poles=list(zip(X[section],Y[section],[Z[section]]*len(W)))
    h=[]
    for o in range(3):
        q=[sum(n(i,P,o)*W[i]*poles[i][k] for i in range(len(W))) for k in range(3)]
        h.append(q+[sum(n(i,P,o)*W[i] for i in range(len(W)))])
    r=[]
    for o in range(3):
        r.append(tuple((h[o][k]-sum(F(math.comb(o,j))*h[j][3]*r[o-j][k] for j in range(1,o+1)))/h[0][3] for k in range(3)))
    return r


def loft_jet(sign,cell,u,v,side="right"):
    order=[0,1,2] if sign==1 else [2,1,0]
    stations=[-2,3,13] if sign==1 else [-2,8,13]
    a,b=original_jet(order[cell],u,side),original_jet(order[cell+1],u,side)
    span=F(stations[cell+1]-stations[cell])
    t=(v-stations[cell])/span
    h=10*t**3-15*t**4+6*t**5
    hp=30*t*t*(1-t)**2/span
    hpp=60*t*(1-t)*(1-2*t)/(span*span)
    mix=lambda d:tuple((1-h)*a[d][k]+h*b[d][k] for k in range(3))
    p=(*mix(0)[:2],F(Z[order[0]])+sign*(v-stations[0]))
    dv=(*(hp*(b[0][k]-a[0][k]) for k in range(2)),F(sign))
    dvv=(*(hpp*(b[0][k]-a[0][k]) for k in range(2)),F(0))
    duv=tuple(hp*(b[1][k]-a[1][k]) for k in range(3))
    return [p,mix(1),dv,mix(2),duv,dvv]


def dyadic(x):
    return Fraction_from_binary64(x)==x


def Fraction_from_binary64(x):
    return F.from_float(float(x))


def exact_certificate():
    # Separately prove the conservative whole-cell positive lower bound
    # from exact homogeneous Boehm extraction. No Euclidean pole division.
    cell_bounds=[]
    for xs in X:
        knots=K[:]
        q=list(zip([F(x-xs[0])*w for x,w in zip(xs,W)],W))
        assert all(dyadic(v) for row in q for v in row)
        t=F(-1)
        while knots.count(t)<P:
            k=max(i for i,v in enumerate(knots) if v<=t); m=knots.count(t)
            new=[]
            for i in range(len(q)+1):
                if i<=k-P:r=q[i]
                elif i>k-m:r=q[i-1]
                else:
                    alpha=(t-knots[i])/(knots[i+P]-knots[i])
                    assert dyadic(alpha)
                    r=tuple((1-alpha)*a+alpha*b for a,b in zip(q[i-1],q[i]))
                assert all(dyadic(v) for v in r)
                new.append(r)
            knots=knots[:k+1]+[t]+knots[k+1:]
            q=new
        for start,span in [(0,F(1)),(3,F(3))]:
            h=q[start:start+4]
            determinants=[h[i][0]*h[j][1]-h[j][0]*h[i][1] for j,i in combinations(range(4),2)]
            assert all(d>0 and dyadic(d) for d in determinants)
            assert all(0<r[1]<=1 for r in h)
            cell_bounds.append(min(determinants)/(2**(2*P-2)*span))
    low=min(cell_bounds)
    assert low==F(1,64)
    assert low/2==F(1,128)
    assert not dyadic(F(1,5))
    return low,cell_bounds


def main(native_path=None):
    lower,cell_bounds=exact_certificate()
    expected={}
    for sign in [1,-1]:
        stations=[-2,3,13] if sign==1 else [-2,8,13]
        for cell in [0,1]:
            for u in US:
                for t in TS:
                    v=stations[cell]+t*(stations[cell+1]-stations[cell])
                    value=loft_jet(sign,cell,u,v)
                    assert value[1][0]>=lower
                    assert value[2][2]==sign
                    expected[(sign,cell,u,v)]=[x for j in value for x in j]
            # All through-order-2 exact one-sided U limits at the original knot.
            for t in TS:
                v=stations[cell]+t*(stations[cell+1]-stations[cell])
                assert loft_jet(sign,cell,F(-1),v,"left")==loft_jet(sign,cell,F(-1),v,"right")
        for u in US:
            v=F(stations[1])
            assert loft_jet(sign,0,u,v)==loft_jet(sign,1,u,v)
    assert len(expected)==308
    result={"scope":"independent original common cubic U basis, two unequal spans; exact V C2 quintic law",
            "exact_homogeneous_extraction":True,"u_internal_knot":-1,
            "cell_projection_lower_bounds":[str(x) for x in cell_bounds],
            "global_projection_lower":str(lower),"jacobian_area_lower":str(lower/2),
            "exact_u_C2_limit_checks":28,"exact_v_C2_limit_checks":22,
            "analytic_stations":len(expected),"native_rows_verified":0,
            "native_evidence_status":"not executed; analytic source fixture only"}
    if native_path is not None:
        seen=set();worst=0.
        with open(native_path,newline="",encoding="utf-8") as f:
            for row in csv.reader(f):
                assert len(row)==24,row
                sign,cell=int(row[0]),int(row[1])
                u,v=(F.from_float(float(x)) for x in row[2:4])
                key=(sign,cell,u,v)
                assert key in expected and key not in seen,key
                seen.add(key)
                bounds=[float(x) for x in row[4:6]]
                assert 0<bounds[0]<=float(lower) and 0<bounds[1]<=float(lower/2),bounds
                for got, want in zip(row[6:],expected[key]):
                    x=float(got);assert math.isfinite(x)
                    gap=abs(x-float(want));assert gap<=1e-8,(key,gap)
                    worst=max(worst,gap)
        assert seen==set(expected)
        result.update(native_rows_verified=len(seen),max_native_component_gap=worst,native_evidence_status="actual native CSV verified")
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    main(sys.argv[1] if len(sys.argv)>1 else None)
