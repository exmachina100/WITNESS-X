# X0.4 — bounded embedded curved graph lens and volume

The native closed-shell sewing gate validates abstract manifold incidence,
not whether it encloses an embedded volume. This next bounded gate takes an
existing immutable `NativeTrimShell` with two native disk faces, four
matching original edge IDs, and correct outward traversal. Its result
`EmbeddedGraphLens` remains a native shell plus a representation-specific
proof, not an unrestricted B-rep solid.

Admission requires polynomial single-span tensor-product Bézier supports,
same normalized degrees 2–6 (different native knot domains allowed),
constant positive weights on each support, and one full-domain rectangle
of exact rational line arcs on each support. A caller selects a permutation
of the three world axes (two projection coordinates and height). For both
original control grids, the first projected coordinate depends on the U
index only and is exactly the same on both grids; the second depends on
V only and is likewise identical. The stored control coordinates must be
strictly monotone in each direction, allowing increasing or decreasing.
Consequently their polynomial maps are strictly monotone over the full
rectangle: derivatives have strictly same-sign Bernstein coefficients.
The original supports are regular graphs over one common projected
rectangle, not just approximately matched sampled graphs.

The height controls must match exactly on all perimeter rows/columns and
every interior height difference must have the same strict sign. All
interior Bernstein basis functions are strictly positive for 0<u,v<1,
while the interior basis factors vanish at the corresponding domain
ends. Thus the graphs meet exactly on the entire perimeter and are
strictly separated everywhere in the projected interior. With the
correct face traversal and projection-axis parity, this provides an
embedded outward boundary of one positive-volume region without
self-intersection. No toleranced positional closure is promoted into a
proof. Any unmatched coefficient, crossing/zero interior coefficient,
projection mismatch, nonconstant weight, unsupported trim, or inward
orientation is refused. The abstract input shell still reports
enclosure_verified=false; the separate immutable proof reports true only
for this admitted representation.

## Positive volume calculation

Write H(u,v)=sum(h_ij B_i^p(u) B_j^q(v)) for the nonnegative absolute
height gap, supported strictly on interior controls. The Jacobian of the
projected map is |x'(u)y'(v)|. For the first coordinate, define

    A_i = integral_0^1 B_i^p(u) |x'(u)| du
        = sum_k |x_(k+1)-x_k| C(p,i) C(p-1,k)/(2 C(2p-1,i+k)).

The analogous B_j follows for the second coordinate. The volume is
sum(h_ij A_i B_j), in cubic millimetres. The product rule for Bernstein
polynomials and integral of each Bernstein polynomial give this identity.
Integer binomial coefficients are exact in the admitted degree range.
Each subtraction, positive product, division by a positive exact integer
and sum expands outward by the adjacent binary64 representable values.
The lower bound must be strictly positive and both bounds finite. This is
an enclosure of the real-arithmetic volume for the admitted stored
coefficients, not a quadrature tolerance or sample-based estimate.
Independent five-point Gaussian quadrature of original native derivatives
on degree 2–4 fixtures checks these intervals to numerical precision.

Regression found that the rational UV evaluator could round an
identically constant coordinate slightly outside its source native domain
edge. Preserve exact coordinate identities (all control poles equal),
including zero derivatives and the position-only evaluator; this is not
general tolerance clamping or snapping.

The proof does not admit arbitrary non-rectangular curved trims, arbitrary
NURBS/repeated knots, arbitrary projection folds, multi-shell solids,
point classification, general curved Booleans or edited STEP export.
