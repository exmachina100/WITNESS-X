"""Independent interval-certified ideal ring-torus notch volume bracket.

Reads the actual source STEP decimal radius, plane-angle/length scale and
axis placements, and checks every native tool bilinear control corner
against the corresponding exact axis-aligned box in the source frame.
No OCCT mass calculation supplies the analytical volume.

Outer/inner ideal tools enclose the native tool by a strict directed
control displacement bound. The six full unit-weight bilinear faces have
the same oriented box topology. Their interpolation to ideal tool faces
stays within the bound by convexity; points outside this boundary tube
have unchanged winding. The shrunken/expanded boxes therefore bracket
the actual removed material. Integrate the exact circular tube in polar
coordinates, using smooth substitutions at each singular endpoint and
outward interval Simpson panels with a whole-panel fourth derivative
bound via interval Taylor automatic differentiation.
"""
from pathlib import Path
import argparse,json,re
from decimal import Decimal
import mpmath as mp

iv=mp.iv
iv.dps=55
mp.mp.dps=65
I=iv.mpf
ZERO=I(0)
ONE=I(1)

def records(path):
    txt=path.read_text()
    return {int(m.group(1)):re.sub(r'\s+','',m.group(2)) for m in re.finditer(r'#(\d+)\s*=\s*(.*?);',txt,re.S)}

def xyz(rec,kind):
    m=re.fullmatch(kind+r"\('',\(([^()]+)\)\)",rec)
    assert m,rec
    q=[I(x) for x in m.group(1).split(',')]
    assert len(q)==3
    return q

def dot(a,b):return sum((x*y for x,y in zip(a,b)),ZERO)
def norm(a):return iv.sqrt(dot(a,a))
def normalize(a):
    n=norm(a);assert n.a>0;return [x/n for x in a]
def cross(a,b):return [a[(k+1)%3]*b[(k+2)%3]-a[(k+2)%3]*b[(k+1)%3] for k in range(3)]

def source_exact(source):
    rec=records(source)
    torus=[e for e in rec.values() if e.startswith('TOROIDAL_SURFACE(')]
    assert len(torus)==1
    m=re.fullmatch(r"TOROIDAL_SURFACE\('',#(\d+),([^,]+),([^,]+)\)",torus[0]);assert m
    axis,major,minor=int(m.group(1)),I(m.group(2)),I(m.group(3))
    inci=[re.fullmatch(r"LENGTH_MEASURE_WITH_UNIT\(([^,]+),#(\d+)\)",e) for e in rec.values() if e.startswith('LENGTH_MEASURE_WITH_UNIT(')]
    if any('CONVERSION_BASED_UNIT(\'INCH\',' in e for e in rec.values()):
        assert len(inci)==1 and inci[0] and inci[0].group(1)=='25.4'
        assert 'SI_UNIT(.MILLI.,.METRE.)' in rec[int(inci[0].group(2))]
        scale=I('25.4')
    else:
        assert not inci and any("LENGTH_UNIT()" in e and "SI_UNIT(.MILLI.,.METRE.)" in e for e in rec.values())
        scale=ONE
    assert any('PLANE_ANGLE_UNIT()' in e and 'SI_UNIT($,.RADIAN.)' in e for e in rec.values())
    m=re.fullmatch(r"AXIS2_PLACEMENT_3D\('',#(\d+),#(\d+),#(\d+)\)",rec[axis]);assert m
    origin=[x*scale for x in xyz(rec[int(m.group(1))],'CARTESIAN_POINT')]
    z=normalize(xyz(rec[int(m.group(2))],'DIRECTION'))
    xraw=normalize(xyz(rec[int(m.group(3))],'DIRECTION'))
    y=normalize(cross(z,xraw));x=normalize(cross(y,z))
    return major*scale,minor*scale,origin,[x,y,z],scale

def tool_delta(source,tool):
    R,r,O,axes,scale=source_exact(source);rec=records(tool)
    assert any('LENGTH_UNIT()' in e and 'SI_UNIT(.MILLI.,.METRE.)' in e for e in rec.values())
    assert not any('CONVERSION_BASED_UNIT' in e for e in rec.values())
    ideal=[[R+r/2,R+r+8],[-I('1.2')*r,I('1.2')*r],[-I('1.35')*r,I('1.35')*r]]
    supports={i:e for i,e in rec.items() if 'B_SPLINE_SURFACE(' in e};assert len(supports)==6
    worst=ZERO;face_labels=set();shared_corners={};corner_counts={}
    for sid,s in supports.items():
        m=re.search(r"B_SPLINE_SURFACE\(1,1,\(\(#(\d+),#(\d+)\),\(#(\d+),#(\d+)\)\)",s);assert m,s
        knots=re.search(r"B_SPLINE_SURFACE_WITH_KNOTS\(\(2,2\),\(2,2\),\(([^,]+),([^,]+)\),\(([^,]+),([^,]+)\)",s)
        assert knots and all(I(v)==x for v,x in zip(knots.groups(),[ZERO,ONE,ZERO,ONE]))
        w=re.search(r"RATIONAL_B_SPLINE_SURFACE\(\(\(([^,]+),([^,]+)\),\(([^,]+),([^,]+)\)\)\)",s)
        assert w and all(I(x)==ONE for x in w.groups())
        labels=[]
        for pid in map(int,m.groups()):
            p=xyz(rec[pid],'CARTESIAN_POINT');d=[a-b for a,b in zip(p,O)]
            local=[dot(d,n) for n in axes]
            label=[]
            for i,q in enumerate(local):
                errs=[abs(q-v).b for v in ideal[i]]
                if errs[0]<errs[1]:k=0
                else:k=1
                label.append(k)
                if errs[k]>worst:worst=errs[k]
            label=tuple(label);labels.append(label)
            raw=re.fullmatch(r"CARTESIAN_POINT\('',\(([^()]+)\)\)",rec[pid]);assert raw
            raw_point=tuple(Decimal(v) for v in raw.group(1).split(','))
            if label in shared_corners:assert raw_point==shared_corners[label],(label,raw_point,shared_corners[label])
            else:shared_corners[label]=raw_point
            corner_counts[label]=corner_counts.get(label,0)+1
        assert len(set(labels))==4
        hamming=lambda a,b:sum(x!=y for x,y in zip(a,b))
        assert hamming(labels[0],labels[1])==hamming(labels[0],labels[2])==hamming(labels[1],labels[3])==hamming(labels[2],labels[3])==1
        assert hamming(labels[0],labels[3])==2
        # Verify all four actual UV trim curves of this exported support
        # are straight full-domain unit-square sides. No implicit claim
        # about unobserved trim metadata is made.
        sides=set()
        for pc in rec.values():
            q=re.fullmatch(r"PCURVE\('',#(\d+),#(\d+)\)",pc)
            if not q or int(q.group(1))!=sid:continue
            dr=rec[int(q.group(2))]
            q=re.fullmatch(r"DEFINITIONAL_REPRESENTATION\('',\(#(\d+)\),#\d+\)",dr);assert q
            cr=rec[int(q.group(1))]
            q=re.fullmatch(r"B_SPLINE_CURVE_WITH_KNOTS\('',1,\(#(\d+),#(\d+)\),\.UNSPECIFIED\.,\.F\.,\.F\.,\(2,2\),\(([^,]+),([^,]+)\),\.UNSPECIFIED\.\)",cr);assert q,cr
            assert I(q.group(3))==ZERO and I(q.group(4))==ONE
            pts=[]
            for vid in map(int,q.groups()[:2]):
                x=re.fullmatch(r"CARTESIAN_POINT\('',\(([^,]+),([^,]+)\)\)",rec[vid]);assert x
                uv=[I(k) for k in x.groups()];assert all(v==ZERO or v==ONE for v in uv)
                pts.append(tuple(0 if v==ZERO else 1 for v in uv))
            assert hamming(pts[0],pts[1])==1
            sides.add(tuple(sorted(pts)))
        assert sides=={((0,0),(0,1)),((0,0),(1,0)),((0,1),(1,1)),((1,0),(1,1))}
        fixed=[(i,labels[0][i]) for i in range(3) if all(q[i]==labels[0][i] for q in labels)]
        assert len(fixed)==1,fixed
        fixed=fixed[0];assert fixed not in face_labels;face_labels.add(fixed)
        face_senses=[]
        for e in rec.values():
            q=re.fullmatch(r"ADVANCED_FACE\('',\(#\d+\),#(\d+),\.([TF])\.\)",e)
            if q and int(q.group(1))==sid:face_senses.append(q.group(2))
        assert len(face_senses)==1
        du=[labels[2][k]-labels[0][k] for k in range(3)]
        dv=[labels[1][k]-labels[0][k] for k in range(3)]
        normal=cross(du,dv);sense=1 if face_senses[0]=='T' else -1
        assert sense*normal[fixed[0]]==(1 if fixed[1] else -1),(labels,face_senses,normal)
    assert len(shared_corners)==8 and all(n==3 for n in corner_counts.values())
    assert face_labels=={(i,k) for i in range(3) for k in range(2)}
    assert sum(e.startswith('VERTEX_POINT(') for e in rec.values())==8
    assert sum(e.startswith('ADVANCED_FACE(') for e in rec.values())==6
    assert sum(e.startswith('EDGE_LOOP(') for e in rec.values())==6
    assert sum(e.startswith('ORIENTED_EDGE(') for e in rec.values())==24
    # Strict Euclidean bound (<3*maximum coordinate error), exact decimal.
    delta=None
    for e in range(-14,-5):
        d=I(f'1e{e}')
        if 3*worst<d:delta=d;break
    assert delta is not None and delta<I('1e-8'),worst
    return R,r,delta,worst,scale

# Degree-four Taylor/interval AD. c[k] encloses f^(k)/k! over
# the entire supplied interval, not sampled values.
class Jet:
    def __init__(self,x):self.c=x if isinstance(x,list) else [I(x)]+[ZERO]*4
    @staticmethod
    def var(x):return Jet([x,ONE,ZERO,ZERO,ZERO])
    @staticmethod
    def asj(x):return x if isinstance(x,Jet) else Jet(x)
    def __add__(self,x):x=Jet.asj(x);return Jet([a+b for a,b in zip(self.c,x.c)])
    __radd__=__add__
    def __neg__(self):return Jet([-a for a in self.c])
    def __sub__(self,x):return self+-Jet.asj(x)
    def __rsub__(self,x):return Jet.asj(x)+-self
    def __mul__(self,x):
        x=Jet.asj(x)
        return Jet([sum((self.c[j]*x.c[k-j] for j in range(k+1)),ZERO) for k in range(5)])
    __rmul__=__mul__
    def inv(self):
        y=[ONE/self.c[0]]
        for k in range(1,5):y.append(-sum((self.c[j]*y[k-j] for j in range(1,k+1)),ZERO)/self.c[0])
        return Jet(y)
    def __truediv__(self,x):return self*Jet.asj(x).inv()
    def __rtruediv__(self,x):return Jet.asj(x)*self.inv()
    def sqrt(self):
        y=[iv.sqrt(self.c[0])]
        assert y[0].a>0
        for k in range(1,5):y.append((self.c[k]-sum((y[j]*y[k-j] for j in range(1,k)),ZERO))/(2*y[0]))
        return Jet(y)
    def sincos(self):
        s=[iv.sin(self.c[0])];c=[iv.cos(self.c[0])]
        for k in range(1,5):
            s.append(sum((j*self.c[j]*c[k-j] for j in range(1,k+1)),ZERO)/k)
            c.append(-sum((j*self.c[j]*s[k-j] for j in range(1,k+1)),ZERO)/k)
        return Jet(s),Jet(c)
    def sin(self):return self.sincos()[0]
    def cos(self):return self.sincos()[1]
    def asin(self):
        d=Jet([(k+1)*self.c[k+1] if k<4 else ZERO for k in range(5)])
        dy=d/(Jet(ONE)-self*self).sqrt()
        y0=iv.atan2(self.c[0],iv.sqrt(ONE-self.c[0]*self.c[0]))
        return Jet([y0]+[dy.c[k-1]/k for k in range(1,5)])

def integrate(value,jet,target=I('2e-9')):
    # Dyadic subdivisions exactly representable in binary64; all evaluation,
    # Simpson weights and error estimates themselves are interval arithmetic.
    stack=[(0.,1.)];total=ZERO;used=0;cache={}
    def v(x):
        if x not in cache:cache[x]=value(I(x))
        return cache[x]
    while stack:
        a,b=stack.pop();w=I(b-a);mid=(a+b)/2
        try:
            f4=24*abs(jet(Jet.var(I([a,b]))).c[4])
            error=(w**5*f4/2880).b
            if error<=target*w:
                simpson=w*(v(a)+4*v(mid)+v(b))/6
                total+=simpson+I([-error,error])
                used+=1;continue
        except (ValueError,AssertionError,ZeroDivisionError):
            pass
        assert b-a>2**-20,'quadrature proof budget exhausted'
        stack.extend([(mid,b),(a,mid)])
    return total,used

def removed(R,r,xc,Y):
    # At rho=sqrt(xc²+Y²) angular clipping switches from acos(xc/rho)
    # to asin(Y/rho). First use rho=xc sec(theta), then
    # rho=R+r cos(t). Both transformed integrands are smooth at
    # the exact endpoint where the untransformed square root vanishes.
    switch=iv.sqrt(xc*xc+Y*Y)
    assert xc.a>=(R-r).b and switch.b<(R+r).a and switch.a>xc.b
    th=iv.atan2(Y,xc)
    c=(switch-R)/r
    end=iv.atan2(iv.sqrt(ONE-c*c),c)
    def f1(u):
        theta=th*u;rho=xc/iv.cos(theta)
        return th*4*rho*rho*(iv.sin(theta)/iv.cos(theta))*iv.sqrt(r*r-(rho-R)*(rho-R))*theta
    def j1(u):
        theta=u*th;rho=Jet(xc)/theta.cos()
        return rho*rho*(theta.sin()/theta.cos())*(Jet(r*r)-(rho-R)*(rho-R)).sqrt()*theta*(4*th)
    def f2(u):
        t=end*u;rho=R+r*iv.cos(t);q=Y/rho
        return end*4*rho*r*r*iv.sin(t)**2*iv.atan2(q,iv.sqrt(ONE-q*q))
    def j2(u):
        t=u*end;rho=t.cos()*r+R;q=Jet(Y)/rho
        sn=t.sin()
        return rho*sn*sn*q.asin()*(4*r*r*end)
    a,n=integrate(f1,j1);b,m=integrate(f2,j2)
    return a+b,n+m

def endpoints(x):
    # Exact endpoint representation at substantially more digits than
    # the interval width; outward decimal rounding for JSON.
    return [str(mp.mpf(x.a)-mp.mpf('1e-50')),str(mp.mpf(x.b)+mp.mpf('1e-50'))]

def certify(source,tool,native_volume=None,occt_volume=None,exported_volume=None):
    R,r,d,worst,scale=tool_delta(source,tool)
    xc=R+r/2;Y=I('1.2')*r
    assert (R+r+8-d).a>(R+r).b and (I('1.35')*r-d).a>r.b
    # Outer tool removes more; inner tool removes less. Both source-frame
    # rectangular notch volumes are rigorously interval-integrated.
    outer,n=removed(R,r,xc-d,Y+d);inner,m=removed(R,r,xc+d,Y-d)
    total=2*iv.pi*iv.pi*R*r*r
    v=I([(total-outer).a,(total-inner).b])
    assert (v.b-v.a)<I('2e-7'),v
    out=dict(source_major_mm=endpoints(R),source_minor_mm=endpoints(r),source_scale=endpoints(scale),
             tool_max_coordinate_displacement_mm=endpoints(worst),
             strict_tool_boundary_tube_mm=endpoints(d),
             certified_remaining_volume_mm3=endpoints(v),quadrature_panels=n+m)
    for name,value in [('native',native_volume),('native_export_occt_read',exported_volume),('occt_own_cut',occt_volume)]:
        if value is not None:
            diff=I(str(value))-v
            out[name+'_minus_certified_volume_mm3']=endpoints(diff)
    return out

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('tool',type=Path);p.add_argument('--native');p.add_argument('--occt');p.add_argument('--exported');a=p.parse_args()
    print(json.dumps(certify(a.source,a.tool,a.native,a.occt,a.exported),indent=2))
