"""Independent symbolic physical envelope and adaptive quadratures.

This is the exact restricted polynomial q(t) family, not OCCT's
arbitrary law interpolation. Different center-station parameter laws
must not be treated as equivalent.
"""
import math
import sys
import sympy as s
from scipy.integrate import quad

t,v=s.symbols('t v',real=True)
lam=s.Rational(1,4)
length=s.Integer(40)
k=length/(1-lam*lam/30)
q=lam*t*(1-t)
x=k*(t-lam*lam*(t**3/3-t**4/2+t**5/5))
r=1+k*lam*(t*t-2*t**3/3)
a=2*q/(1-q*q)
w=(1-q*q)/(s.sqrt(2)*(1+q*q))
den=(1-v)**2+2*w*v*(1-v)+v*v
nx=2*w*a*v*(1-v)/den
ny=(-(1-v)**2-2*w*v*(1-v))/den
nz=(2*w*v*(1-v)+v*v)/den
X=x+r*nx
Y=r*(1+ny)
Z=r*(1-nz)
# Differentiate physical formula symbolically; native code uses direct
# quotient-rule integrands and independent fixed Simpson quadrature.
P=s.Matrix([X,Y,20-Z])
n=P.diff(t).cross(P.diff(v))
jac=X.diff(t)*Y.diff(v)-X.diff(v)*Y.diff(t)
lossf=s.lambdify((t,v),Z*jac,'numpy')
areaf=s.lambdify((t,v),s.sqrt(n.dot(n)),'numpy')
stripf=s.lambdify(t,r*x.diff(t),'numpy')
integral=lambda f:quad(lambda a:quad(lambda b:f(a,b),0.,1.,epsabs=1e-10)[0],0.,1.,epsabs=1e-10)[0]
volume=24000.-integral(lossf)
r1=float(r.subs(t,1))
area=5200.-2.*quad(stripf,0.,1.,epsabs=1e-10)[0]-(1.-math.pi/4.)*(1.+r1*r1)+integral(areaf)
print("Independent nonlinear exact envelope physical integral",volume,area,"r_end",r1)
if len(sys.argv)>1:
    rows=[l.split()[1:] for l in open(sys.argv[1],encoding='utf-8') if l.startswith('NATIVE_NONLINEAR_CANDIDATE ')]
    assert len(rows)==1
    nv,na=map(float,rows[0])
    print("Actual native candidate surface integral residual",abs(nv-volume),abs(na-area))
    assert abs(nv-volume)<1e-6 and abs(na-area)<1e-5
