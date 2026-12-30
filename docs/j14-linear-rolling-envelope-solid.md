# J14 / AT03: true linear variable-radius rolling-sphere solid

This bounded successor is **not** the prior station-plane circular
section law. It solves the actual moving-sphere envelope for an
admitted selected south/top X edge of a native orthogonal box, with
linear radius law at the sphere centre station:

r(x)=r0+a*x, a=(r1−r0)/L,
C(x)=(X0+x,Y0+r(x),H−r(x)).
Require positive endpoint radii, radius control hull strictly inside
adjacent widths, and |a|≤0.5. Arbitrary variable law and corner junctions
are not admitted.

## Exact construction

Write P=C+r*n with ||n||=1. The envelope condition is
(P−C)·C' = −r*r' or n·(1,a,−a)=−a.
The unit sphere/plane intersection is a circle through the two original
support normals n0=(0,−1,0), n1=(0,0,1). The tangent-line intersection
is T=(a,−1,1); its exact circular rational quadratic middle weight is
w=1/sqrt(2*(1+a²)). Indeed the circle centre is
−a*(1,a,−a)/(1+2a²), and the cosine between its two circle-end vectors
is −a²/(1+a²). The original two support-plane contact points are
C+r*n0, C+r*n1, both solving the envelope equation.

A naive centre-station tensor would not end at the original physical
box caps because the general point has world longitudinal coordinate
X=X0+x+r*n_x. Instead reparameterize by physical world X:
r(x)=r(X−X0)/(1+a*n_x).
Since n_x has the sign of a, the denominator is positive, at least
one. In homogeneous coordinates the angular denominator becomes
W+a*Nx, giving meridian middle weight
M=w*(1+a²)=sqrt((1+a²)/2).
The world-X normalized cap conic then has:

D(v)=(1−v)²+2*M*v*(1−v)+v²,
Y(v)=v²/D(v), Z(v)=(1−v)²/D(v),
P(X,v)=(X,Y0+r(X−X0)*Y(v),H−r(X−X0)*Z(v)).

This is an exact rational tensor representation of the envelope
clipped by the original world-X end planes. In the code it shares
only the native topology/trim construction with the earlier circular
section method; that method still uses the original W weight and
its distinct independent integral. The analytic centre path is
extended only as necessary to form the exact clipped cap curves;
its radius at each resulting point remains positive. The whole
envelope tangent normal is parallel to P−C because n·C'=-a
and n·∂n/∂v=0. The original planar contacts are G1.

Since X remains strictly monotone across the axial chart and the
positive-weight conic is simple and monotone in both transverse
coordinates, the blend is regular and has no self-fold in the
admitted box. End planes use their corresponding actual conic trims
and the original side/top support trims use the linear contact law.
Original six support surfaces and face IDs remain unchanged;
seven original edge IDs remain untouched. The closed result is
sewn with the existing 1e-7 mm whole-seam target. The generic native
enclosure_verified flag is not modified.

## Independent physical volume and area

At fixed world X, normalized corner removal area
K=∫₀¹ Z(v)*Y'(v) dv. The band area factor is
Q=∫₀¹ sqrt(Y'²+Z'²+a²*(Z*Y'−Y*Z')²) dv.
Thus V=L*W*H−K*L*(r0²+r0*r1+r1²)/3 and
A=2(LW+LH+WH)−L(r0+r1)−K*(r0²+r1²)+L(r0+r1)*Q/2.
Native measurement is checked against these independent physical
integrals with the previous solid fillet acceptance threshold.

Actual 40×30×20 mm box; both growing 1→4 mm and reversed 4→1 mm
centre-station laws. The test verifies every source support, original
unchanged edge identities, actual world-station section coordinates,
dense true sphere radius, envelope equation, actual native surface
normal aligned to its sphere radius, original two plane contacts,
end-plane closure and whole paired lift evidence.

Pinned Rust1.101:
`cargo test --release --test native_linear_rolling_solid -- --nocapture`.
Independent adaptive SciPy integral and actual OCCT linear law
diagnostic:
`python tools/linear_rolling_solid_reference.py /path/to/log`.
OCCT law explicitly parameterized over actual contour length 40 mm,
with samples 1,1.75,2.5,3.25,4. Its output contact curves are measured
at physical world-X stations, rather than assuming its contour law.
Only matching geometry may be counted as parity; any difference
is reported. No external native production dependency.

Nonlinear 1→4→2 true sphere envelope has variable a(x), so its circle
weight W(x) requires a radical and its world-X relation is no longer
the exact linear-rational inverse above. The exact prior sectional
operator supports that law, but it does not become this true envelope
operator. General nonlinear law, junctions and interacting or
arbitrary edge families therefore remain explicitly outside scope.
No prior surface/Boolean API or frozen acceptance criteria changed.

Final verified pinned native **17/17** across ten release targets;
all-target strict Clippy and rustfmt passed. Actual two closed solids
each 7F/15E/10V genus zero. Increasing law: native V23940.022667692941
mm³, A5153.517567462028 mm²; independent adaptive physical integral
V23940.022667692934/A5153.517567462023, residuals 7.276e-12 mm³ and
4.547e-12 mm². Decreasing law native V23940.022667692963 /
A5153.517567462027. Worst observed over both directions: sphere
radius7.550e-15 mm, envelope equation1.604e-14 mm, surface normal
direction9.634e-15, original support contact1.005e-14 mm, whole
seam5.057e-9 mm.

OCCT explicitly verified 40 mm contour and linear law radii
1,1.75,2.5,3.25,4 at 0,10,20,30,40 mm. Actual OCCT world-X top
and south contact law residuals 1.021e-14 and 1.266e-14 mm.
OCCT valid result V23939.911487731508 / A5153.471217158835 differs
from the independently derived native analytical envelope by
0.11117996 mm³ / 0.04635030 mm². Actual 357 native landmarks max
distance to OCCT shell 0.00192432 mm. Identical contact law was
confirmed, but equivalent interior geometry was not, so no parity
claim or score change is made. No criteria were relaxed.
