"""Independent rigorous rational B-spline rail comparison from exact stored floats.
No native refine/deviation bound; all coefficient and inequality arithmetic Fraction.
"""
from fractions import Fraction as F
from math import comb,sqrt
import json,sys,functools
T=F(1e-8)

def mix(a,b,t):return tuple(x+(y-x)*t for x,y in zip(a,b))
def rail(s,edge):
    p,q=s['degree'];U,V=map(lambda k:list(map(F,k)),s['knots']);nu=len(U)-p-1;nv=len(V)-q-1
    if edge<2:
        ids=[j*nu+(0 if edge==0 else nu-1) for j in range(nv)];d=q;K=V
    else:
        ids=[(0 if edge==2 else nv-1)*nu+i for i in range(nu)];d=p;K=U
    H=[]
    for i in ids:
        w=F(s['weights'][i]);H.append(tuple(F(x)*w for x in s['poles'][i])+(w,))
    return d,K,H

def de_boor(r,t,span):
    d,K,H=r;D=H[span-d:span+1]
    for k in range(1,d+1):
        for j in range(d,k-1,-1):
            i=span-d+j;den=K[i+d-k+1]-K[i];a=(t-K[i])/den if den else F(0);D[j]=mix(D[j-1],D[j],a)
    return D[d]

@functools.lru_cache(None)
def inverse(d):
    # Exact inverse of Bernstein evaluation at j/d.
    M=[]
    for j in range(d+1):
        t=F(j,d);M.append([F(comb(d,i))*t**i*(1-t)**(d-i) for i in range(d+1)]+[F(i==j) for i in range(d+1)])
    for i in range(d+1):
        k=next(k for k in range(i,d+1) if M[k][i]);M[i],M[k]=M[k],M[i];v=M[i][i];M[i]=[x/v for x in M[i]]
        for j in range(d+1):
            if j!=i and M[j][i]:
                c=M[j][i];M[j]=[x-c*y for x,y in zip(M[j],M[i])]
    return [row[d+1:] for row in M]

def bezier(r,a,b):
    d,K,H=r;mid=(a+b)/2;span=next(i for i in range(d,len(H)) if K[i]<=mid<K[i+1]);Y=[de_boor(r,a+(b-a)*F(j,d),span) for j in range(d+1)]
    return [tuple(sum(x*y[k] for x,y in zip(row,Y)) for k in range(4)) for row in inverse(d)]

def product(a,b):
    p=len(a)-1;q=len(b)-1;C=[F(0)]*(p+q+1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):C[i+j]+=x*y*F(comb(p,i)*comb(q,j),comb(p+q,i+j))
    return C

def split(C):
    left=[C[0]];right=[C[-1]]
    while len(C)>1:
        C=[tuple((x+y)/2 for x,y in zip(a,b)) for a,b in zip(C,C[1:])];left.append(C[0]);right.append(C[-1])
    return left,list(reversed(right))

def evaluate(C):
    d=len(C)-1;return tuple(sum(F(comb(d,i),2**d)*v[k] for i,v in enumerate(C)) for k in range(4))

def compare_span(A,B,a,b,depth=12):
    w1=[x[3] for x in A];w2=[x[3] for x in B]
    den=product(w1,w2);nums=[]
    for k in range(3):
        x=product([u[k] for u in A],w2);y=product([u[k] for u in B],w1);nums.append([i-j for i,j in zip(x,y)])
    C=list(zip(*nums,den));maxub=F(0);maxlb=F(0);unresolved=0;witness=None
    stack=[(C,a,b,0)]
    while stack:
        D,l,r,level=stack.pop();lo=min(x[3] for x in D);mx=[max(abs(x[k]) for x in D) for k in range(3)];ub=sum(x*x for x in mx)/(lo*lo) if lo>0 else None
        mid=evaluate(D);lb=sum(x*x for x in mid[:3])/(mid[3]*mid[3]);maxlb=max(maxlb,lb)
        if lb>T*T:witness=dict(parameter=str((l+r)/2),gap_squared=str(lb));return None,maxlb,unresolved,witness
        if ub is not None and ub<=T*T:maxub=max(maxub,ub);continue
        if level==depth:
            unresolved+=1
            if ub is not None:maxub=max(maxub,ub)
            continue
        p,q=split(D);m=(l+r)/2;stack.extend([(p,l,m,level+1),(q,m,r,level+1)])
    return maxub,maxlb,unresolved,witness

def bound(a,b,edge):
    A=rail(a,edge);B=rail(b,edge);assert A[1][0]==B[1][0] and A[1][-1]==B[1][-1]
    K=sorted(set(A[1]+B[1]));upper=F(0);lower=F(0);unresolved=0
    for l,r in zip(K,K[1:]):
        if l==r:continue
        u,v,n,w=compare_span(bezier(A,l,r),bezier(B,l,r),l,r);lower=max(lower,v);unresolved+=n
        if w:return dict(status='exact_false_acceptance_witness',lower_mm=sqrt(float(lower)),witness=w)
        upper=max(upper,u)
    return dict(status='certified_below_gate' if not unresolved else 'inconclusive',lower_mm=sqrt(float(lower)),upper_mm=sqrt(float(upper)),lower_squared=str(lower),unresolved=unresolved)

def main():
    rows=json.load(open(sys.argv[1]));out=[]
    for x in rows:
        if 'refusal' in x:out.append(x);continue
        xout={'id':x['id'],'native_bound_mm':x['native_bound_mm'],'rails':{k:bound(x['input'],x['output'],i) for i,k in enumerate(['UMin','UMax','VMin','VMax'])}}
        assert F(x['native_bound_mm']) <= T
        assert all(r['status'] == 'certified_below_gate' for r in xout['rails'].values()), xout
        # Independently computed witness lower bounds must be below the
        # reported directed native bound. In particular, an accepted rail
        # cannot silently claim zero for a perturbed rational curve.
        assert all(F(r['lower_squared']) <= F(x['native_bound_mm'])**2 for r in xout['rails'].values()), xout
        print(xout,flush=True);out.append(xout)
    assert len(out) == 16 and sum('refusal' not in x for x in out) == 12
    # Exact stored-binary64 degree-one counterexample of the retired
    # 33-station helper, not an end-to-end X55 accepted solution.
    y = F(1e-6); w = F(1e-8); v = F(2e-8)
    def gap(t):
        return abs(y*t/(w*(1-t)+t) - y*t/(v*(1-t)+t))
    assert max(gap(F(i,32)) for i in range(33)) < T
    assert gap(w) > T
    print('Exact degree-one helper excursion:', float(gap(w)), 'mm; unchanged gate:', float(T), 'mm')
    with open(sys.argv[2],'w') as f: json.dump(out,f,indent=2)
if __name__=='__main__':main()
