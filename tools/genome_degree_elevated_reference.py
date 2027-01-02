#!/usr/bin/env python3
"""Independent Fraction/Decimal proof of native degree-elevated Genome dumps.
No kernel bindings, meshes or sampled-only certificate. Inputs are actual
stored binary64 native coefficients from the test, considered exact.
"""
import json, math, pathlib, sys
from decimal import Decimal as D, localcontext
from fractions import Fraction as F

def f(x):
    return F(x)
def d(x):
    return D(x.numerator)/D(x.denominator)
def add(a,b):
    return [x+y for x,y in zip(a,b)]
def sub(a,b):
    return [x-y for x,y in zip(a,b)]
def mul(a,b):
    z=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]]
    return min(z),max(z)
def isub(a,b):
    return a[0]-b[1],a[1]-b[0]
def hull(seq):
    a=list(seq)
    return min(a),max(a)
def choose(n,k):
    return 0 if k<0 or k>n else math.comb(n,k)
PEAK=F(70,256)**2

def elevated_axis(p,knots):
    lo,hi=knots[p],knots[-p-1]
    coeff=[F(70*choose(p-8,i-4),choose(p,i)) for i in range(p+1)]
    ks=[lo]*(p+1)+[hi]*(p+1)
    for k in knots[p+1:-p-1]:
        span=max(i for i,x in enumerate(ks) if x<=k)
        m=ks.count(k)
        new=[]
        for i in range(len(coeff)+1):
            if i<=span-p:new.append(coeff[i])
            elif i>span-m:new.append(coeff[i-1])
            else:
                alpha=(k-ks[i])/(ks[i+p]-ks[i])
                new.append((1-alpha)*coeff[i-1]+alpha*coeff[i])
        ks.insert(span+1,k);coeff=new
    assert ks==knots and len(coeff)==len(knots)-p-1
    assert all(x==0 for x in coeff[:4]+coeff[-4:]) and all(0<=x<=1 for x in coeff)
    return coeff

def basis_and_derivative(p,ks,t):
    hi=ks[-p-1]
    a=[F(int(ks[i]<=t<ks[i+1] or (t==hi and ks[i]<hi==ks[i+1]))) for i in range(len(ks)-1)]
    def elevate(a,k):
        b=[]
        for i in range(len(a)-1):
            den1=ks[i+k]-ks[i];den2=ks[i+k+1]-ks[i+1]
            b.append((0 if not den1 else (t-ks[i])*a[i]/den1)+(0 if not den2 else (ks[i+k+1]-t)*a[i+1]/den2))
        return b
    for k in range(1,p):a=elevate(a,k)
    b=elevate(a,p)
    deriv=[]
    for i in range(len(b)):
        den1=ks[i+p]-ks[i];den2=ks[i+p+1]-ks[i+1]
        deriv.append((0 if not den1 else p*a[i]/den1)-(0 if not den2 else p*a[i+1]/den2))
    assert sum(b)==1 and sum(deriv)==0 and min(b)>=0
    return b,deriv

def evaluate(net,b,c):
    return [sum(net[j*len(b)+i][k]*u*v for j,v in enumerate(c) if v for i,u in enumerate(b) if u) for k in range(len(net[0]))]

def normalized_jet(net,p,q,ku,kv,u,v):
    du=ku[-p-1]-ku[p];dv=kv[-q-1]-kv[q]
    b,bu=basis_and_derivative(p,ku,ku[p]+u*du)
    c,cv=basis_and_derivative(q,kv,kv[q]+v*dv)
    h=evaluate(net,b,c);hu=evaluate(net,bu,c);hv=evaluate(net,b,cv)
    w=h[3];assert w>0
    su=[du*(hu[k]*w-h[k]*hu[3])/w**2 for k in range(3)]
    sv=[dv*(hv[k]*w-h[k]*hv[3])/w**2 for k in range(3)]
    return [x/w for x in h[:3]],su,sv,w,b,c

def length(net,p,q,ku,kv):
    # Independent exact rational characteristic-length midpoint sampling,
    # matching the declared descriptor stations, with 55-digit sqrt.
    with localcontext() as ctx:
        ctx.prec=55
        s=D(0)
        for j in range(9):
            for i in range(9):
                _,a,b,*_=normalized_jet(net,p,q,ku,kv,F(2*i+1,18),F(2*j+1,18))
                cross=[a[(k+1)%3]*b[(k+2)%3]-a[(k+2)%3]*b[(k+1)%3] for k in range(3)]
                s+=d(sum(x*x for x in cross)).sqrt()
        return (s/D(81)).sqrt()

def exact_jacobian(net,p,q,ku,kv,axes):
    # Independent exact whole-control-hull proof in an axis-permuted
    # projection, not sampling or trusting native selected frame.
    nu=len(ku)-p-1;nv=len(kv)-q-1
    origin=[net[0][k]/net[0][3] for k in axes]
    h=[[v[k]-origin[t]*v[3] for t,k in enumerate(axes)]+[v[3]] for v in net]
    Q=[hull(v[k] for v in h) for k in range(3)]
    U=[];V=[]
    for j in range(nv):
        for i in range(nu-1):
            fac=F(p)/(ku[i+p+1]-ku[i+1]);U.append([x*fac for x in sub(h[j*nu+i+1],h[j*nu+i])])
    for j in range(nv-1):
        fac=F(q)/(kv[j+q+1]-kv[j+1])
        for i in range(nu):V.append([x*fac for x in sub(h[(j+1)*nu+i],h[j*nu+i])])
    U=[hull(v[k] for v in U)for k in range(3)];V=[hull(v[k] for v in V)for k in range(3)]
    N=lambda a,k:isub(mul(Q[2],a[k]),mul(Q[k],a[2]))
    lower=isub(mul(N(U,0),N(V,1)),mul(N(U,1),N(V,0)))[0]
    assert lower>0 and Q[2][1]<=1
    return lower

def audit(record,axis):
    p,q=record['degrees'];ku=list(map(f,record['knots_u']));kv=list(map(f,record['knots_v']))
    w=list(map(f,record['weights']));before=[list(map(f,row)) for row in record['before']];after=[list(map(f,row))for row in record['after']]
    nu=len(ku)-p-1;nv=len(kv)-q-1;assert len(w)==len(before)==len(after)==nu*nv and min(w)>0
    a=elevated_axis(p,ku);b=elevated_axis(q,kv);beta=[u*v for v in b for u in a]
    H0=[[x*wi for x in pt]+[wi] for wi,pt in zip(w,before)]
    H1=[[x*wi for x in pt]+[wi] for wi,pt in zip(w,after)]
    delta=[sub(x,y)[:3] for x,y in zip(H1,H0)]
    best=max(range(len(beta)),key=beta.__getitem__)
    amp=[x/beta[best] for x in delta[best]]
    residual=max(sum(abs(v[k]-c*amp[k])for k in range(3)) for v,c in zip(delta,beta))
    assert residual < F(1,10**10)*abs(amp[axis])
    assert all(abs(amp[k])<F(1,10**10)*abs(amp[axis])for k in range(3) if k!=axis)
    assert all(before[j*nu+i]==after[j*nu+i] for j in range(nv) for i in range(nu) if i<4 or j<4 or i>=nu-4 or j>=nv-4)
    peak_exact,_,_,wc,bu,bv=normalized_jet(H0,p,q,ku,kv,F(1,2),F(1,2))
    c1,*_=normalized_jet(H1,p,q,ku,kv,F(1,2),F(1,2))
    dc=sub(c1,peak_exact)
    upper=(sum(map(abs,amp))*PEAK+residual)/min(w)
    assert upper < F(1,2)
    vals=[]
    for j in range(9):
        for i in range(9):
            u=F(i,8);v=F(j,8);_,_,_,weight,bb,cc=normalized_jet(H0,p,q,ku,kv,u,v)
            diff=[x/weight for x in evaluate(delta,bb,cc)]
            scalar=F(4900)*((u*(1-u)*v*(1-v))**4)
            error=sum(abs(x-y*scalar/weight)for x,y in zip(diff,amp))
            assert error<=residual/min(w)
            assert sum(map(abs,diff))<=upper
            vals.append(float(error))
    L=length(H0,p,q,ku,kv)
    jac0=exact_jacobian(H0,p,q,ku,kv,(0,1) if axis==2 else (1,2))
    jac1=exact_jacobian(H1,p,q,ku,kv,(0,1) if axis==2 else (1,2))
    return {'degree':[p,q],'native_control_count':len(w),'exact_mode_coefficient_residual_l1_mm':float(residual),'independent_whole_motion_upper_mm':float(upper),'independent_center_motion_mm':float(dc[axis]),'independent_descriptor_length_mm':float(L),'independent_whole_projected_jacobian_lower_before':float(jac0),'independent_whole_projected_jacobian_lower_after':float(jac1),'exact_grid_count':81,'max_exact_grid_mode_error_mm':max(vals),'center_weight':float(wc),'amplitude':float(amp[axis])}

log=pathlib.Path(sys.argv[1]).read_text()
donor=[json.loads(x.split('GENOME_ELEVATED_DONOR ',1)[1]) for x in log.splitlines() if 'GENOME_ELEVATED_DONOR ' in x]
dest=[json.loads(x.split('GENOME_ELEVATED ',1)[1])for x in log.splitlines() if 'GENOME_ELEVATED ' in x]
assert len(donor)==len(dest)==1
a=audit(donor[0],2);b=audit(dest[0],0)
relative=a['independent_center_motion_mm']/a['independent_descriptor_length_mm']
assert abs(relative-donor[0]['relative'])<1e-11
assert abs(a['independent_descriptor_length_mm']-donor[0]['length'])<1e-10
assert abs(b['independent_center_motion_mm']-relative*b['independent_descriptor_length_mm'])<1e-10
assert abs(b['independent_center_motion_mm']-dest[0]['peak'])<1e-10
assert b['independent_whole_motion_upper_mm']<=dest[0]['displacement_bound']+1e-10
assert dest[0]['max_boundary']==0 and dest[0]['jacobian']>0
print(json.dumps({'donor':a,'destination':b,'independent_relative_center_displacement':relative,'native_relative_center_displacement':donor[0]['relative'],'native_whole_motion_upper_mm':dest[0]['displacement_bound'],'native_original_perimeter_jet_residual':dest[0]['max_boundary'],'scope':'exact stored positive rational coefficient mode and independent whole projected rank; no global injectivity or arbitrary feature inference'},sort_keys=True))
