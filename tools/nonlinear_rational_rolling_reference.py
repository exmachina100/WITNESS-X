"""Independent symbolic physical envelope and adaptive quadratures.

This is the exact restricted polynomial q(t) family, not OCCT's
arbitrary law interpolation. Different center-station parameter laws
must not be treated as equivalent.
"""
import math
import sys
import sympy as s
from scipy.integrate import quad


def reference(length, width, height, radius_start, lam):
    t, v = s.symbols("t v", real=True)
    k = length / (1 - lam * lam / 30)
    q = lam * t * (1 - t)
    x = k * (t - lam * lam * (t**3 / 3 - t**4 / 2 + t**5 / 5))
    r = radius_start + k * lam * (t * t - 2 * t**3 / 3)
    a = 2 * q / (1 - q * q)
    w = (1 - q * q) / (s.sqrt(2) * (1 + q * q))
    den = (1 - v)**2 + 2 * w * v * (1 - v) + v * v
    nx = 2 * w * a * v * (1 - v) / den
    ny = (-(1 - v)**2 - 2 * w * v * (1 - v)) / den
    nz = (2 * w * v * (1 - v) + v * v) / den
    X = x + r * nx
    Y = r * (1 + ny)
    Z = r * (1 - nz)
    # Differentiate the physical formula symbolically; native code uses
    # direct quotient-rule integrands and fixed Simpson quadrature.
    p = s.Matrix([X,Y,height-Z])
    normal = p.diff(t).cross(p.diff(v))
    jac = X.diff(t)*Y.diff(v)-X.diff(v)*Y.diff(t)
    lossf = s.lambdify((t,v),Z*jac,'numpy')
    areaf = s.lambdify((t,v),s.sqrt(normal.dot(normal)),'numpy')
    stripf = s.lambdify(t,r*x.diff(t),'numpy')
    integral = lambda f: quad(lambda a:quad(lambda b:f(a,b),0.,1.,epsabs=1e-10)[0],0.,1.,epsabs=1e-10)[0]
    volume = float(length*width*height)-integral(lossf)
    r_end = float(r.subs(t,1))
    area = float(2*(length*width+length*height+width*height))-2.*quad(stripf,0.,1.,epsabs=1e-10)[0]-(1.-math.pi/4.)*(float(radius_start)**2+r_end*r_end)+integral(areaf)
    return volume,area,r_end


fixtures=[
    (s.Integer(40),s.Integer(30),s.Integer(20),s.Integer(1),s.Rational(1,4)),
    (s.Integer(24),s.Integer(18),s.Integer(12),s.Rational(4,5),s.Rational(1,5)),
]
results=[reference(*p) for p in fixtures]
for case,(volume,area,r_end) in enumerate(results):
    print("Independent nonlinear exact physical integral case",case,volume,area,"r_end",r_end)
if len(sys.argv)>1:
    lines=open(sys.argv[1],encoding="utf-8").read().splitlines()
    preview=[l.split()[1:] for l in lines if l.startswith("NATIVE_NONLINEAR_CANDIDATE ")]
    if preview:
        assert len(preview)==1
        nv,na=map(float,preview[0]);volume,area,_=results[0]
        print("Actual native candidate surface integral residual",abs(nv-volume),abs(na-area))
        assert abs(nv-volume)<1e-6 and abs(na-area)<1e-5
    closed=[l.split()[1:] for l in lines if l.startswith("NATIVE_NONLINEAR_CLOSED ")]
    if closed:
        assert sorted(int(row[0]) for row in closed)==[0,1]
        for row in closed:
            case=int(row[0]);nv,na=map(float,row[1:]);volume,area,_=results[case]
            print("Independent actual sewn nonlinear case",case,volume,area,"native residual",abs(nv-volume),abs(na-area))
            assert abs(nv-volume)<1e-6 and abs(na-area)<1e-5
    assert preview or closed
