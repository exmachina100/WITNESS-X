#!/usr/bin/env python3
"""Independent exact rational proof over actual emitted sparse linked candidates.
No Witness X evaluation is used. Cubic Cox-de Boor basis and its exact
parameter derivatives, actual f64 poles/weights reconstructed exactly.
"""
import ast
import collections
from functools import lru_cache
import json
import math
import sys
from fractions import Fraction as F

K=list(map(F,[0,0,0,0,0.5,1,1,1,1]))

def f(text):
    return F(float(text))

def scalar_list(text):
    return list(map(F,ast.literal_eval(text)))

@lru_cache(maxsize=None)
def basis(i,p,t,d=0):
    if d>p:return F(0)
    if p==0:
        return F(int((K[i]<=t<K[i+1]) or (t==1 and i==4)))
    a=K[i+p]-K[i]
    b=K[i+p+1]-K[i+1]
    if d:
        return (F(p,a)*basis(i,p-1,t,d-1) if a else 0) - (F(p,b)*basis(i+1,p-1,t,d-1) if b else 0)
    return ((t-K[i])/a*basis(i,p-1,t) if a else 0)+((K[i+p+1]-t)/b*basis(i+1,p-1,t) if b else 0)

def surface(poles,u,v,du=0):
    # Actual emitted weights are constant in U; therefore denominator
    # independent of U, all requested transverse U derivatives share D(v).
    coeff_u=[basis(i,3,u,du) for i in range(5)]
    coeff_v=[basis(j,3,v) for j in range(5)]
    assert sum(coeff_v)==1 and sum(coeff_u)==int(du==0)
    assert all(poles[5*j+i][3]==poles[5*j][3] for i in range(5) for j in range(5))
    den=sum(coeff_v[j]*poles[5*j][3] for j in range(5))
    assert den>0
    return [sum(coeff_u[i]*coeff_v[j]*poles[5*j+i][3]*poles[5*j+i][k] for i in range(5) for j in range(5))/den for k in range(3)]

def distance(a,b):
    return math.sqrt(float(sum((x-y)**2 for x,y in zip(a,b))))

def main(path):
    vertices=collections.defaultdict(lambda: collections.defaultdict(dict))
    handles=[]; locks=[]; points=[]; prefs=[]; rows={}; metrics={}
    for line in open(path):
        tag,*a=line.rstrip().split('\t')
        if tag=='P':
            i,p,k=map(int,a[:3]);vertices[i][p][k]=tuple(map(f,a[3:]))
        elif tag=='H':handles.append((int(a[1]),scalar_list(a[2]),scalar_list(a[3])))
        elif tag=='L':locks.append(tuple(map(int,a)))
        elif tag=='Q':points.append((int(a[0]),scalar_list(a[1])))
        elif tag=='F':prefs.append((int(a[0]),scalar_list(a[1]),scalar_list(a[2]),f(a[3])))
        elif tag=='R':rows[int(a[0])]=(scalar_list(a[1]),a[2])
        elif tag=='M':metrics[int(a[0])]=[int(a[1]),int(a[2]),*map(float,a[3:])]
        else:raise ValueError(tag)
    assert len(rows)==9 and len(handles)==3 and len(prefs)==4 and len(locks)>20
    assert set(vertices)=={-1,*metrics} and len(metrics)==6
    assert all(len(p)==25 for g in vertices.values() for p in g.values())
    assert rows[3][1]=='SourceDuplicate' and rows[7][1]=='VariantDuplicate' and rows[8][1]=='Network'
    original=vertices[-1]
    assert any(p[3]!=1 for p in original[0].values())
    max_handle=max_lock=max_seam=max_pref=max_rms=max_whole_seam=0.
    for id,m in metrics.items():
        variant=vertices[id]
        assert rows[id][1]=='Feasible'
        for patch in [0,1]:
            assert all(variant[patch][i][3]==original[patch][i][3] for i in range(25))
        for offset,(p,uv,direction) in zip(rows[id][0],handles):
            assert direction[:2]==[0,0] and direction[2]>0
            old=surface(original[p],*uv); target=[old[0],old[1],old[2]+offset]
            max_handle=max(max_handle,distance(surface(variant[p],*uv),target))
        for p,u,v in locks:max_lock=max(max_lock,distance(variant[p][5*v+u][:3],original[p][5*v+u][:3]))
        for p,uv in points:max_lock=max(max_lock,distance(surface(variant[p],*uv),surface(original[p],*uv)))
        # Whole seam proof: each actual weighted transverse numerator
        # coefficient difference is bounded by the convex hull, and the
        # shared denominator by minimum positive weight. Squared bounds
        # compared as exact rationals (sample checks merely corroborate).
        for d in range(3):
            a=[basis(i,3,F(1),d) for i in range(5)]
            b=[basis(i,3,F(0),d) for i in range(5)]
            lower=min(variant[0][5*j][3] for j in range(5))
            for j in range(5):
                assert variant[0][5*j][3]==variant[1][5*j][3]
                delta=[sum(a[i]*variant[0][5*j+i][3]*variant[0][5*j+i][k]-b[i]*variant[1][5*j+i][3]*variant[1][5*j+i][k] for i in range(5)) for k in range(3)]
                bound2=sum(x*x for x in delta)/(lower*100**d)**2
                assert bound2<=F(1,10**8)**2
                max_whole_seam=max(max_whole_seam,math.sqrt(float(bound2)))
        for k in range(201):
            t=F(k,200)
            for d in range(3):
                a=surface(variant[0],F(1),t,d);b=surface(variant[1],F(0),t,d)
                max_seam=max(max_seam,distance(a,b)/100**d)
        pref_sum=F(0); wsum=F(0)
        for p,uv,offset,w in prefs:
            target=[x+y for x,y in zip(surface(original[p],*uv),offset)]
            actual=surface(variant[p],*uv)
            pref_sum+=w*sum((x-y)**2 for x,y in zip(target,actual));wsum+=w
        max_pref=max(max_pref,abs(math.sqrt(float(pref_sum/wsum))-m[4]))
        rms2=sum(sum((x-y)**2 for x,y in zip(variant[p][i][:3],original[p][i][:3])) for p in [0,1] for i in range(25))/50
        max_rms=max(max_rms,abs(math.sqrt(float(rms2))-m[3]))
        for other,n in metrics.items():
            a=m[2:];b=n[2:]
            if all(x<=y for x,y in zip(a,b)) and any(x<y for x,y in zip(a,b)):
                assert m[1]<n[1]
    assert max_handle<=1e-8 and max_lock<=1e-8 and max_seam<=1e-8
    assert max_pref<1e-10 and max_rms<1e-10
    return dict(admitted=len(metrics),refused=len(rows)-len(metrics),source_rows=50,native_alternative_poles=6*50,independent_seam_stations=6*201,handle_max_mm=max_handle,lock_max_mm=max_lock,seam_max_physical=max_seam,whole_seam_bound_physical=max_whole_seam,preference_rms_difference_mm=max_pref,pole_rms_difference_mm=max_rms)
if __name__=='__main__':
    print(json.dumps(main(sys.argv[1]),sort_keys=True,indent=2))
