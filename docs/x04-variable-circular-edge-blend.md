# C23 — exact variable circular edge blend

Native Rust `blend_variable_circular_edge([&Surface; 2], VariableEdgeBlendSpec)`
constructs a real bounded variable-radius strip between two original orthogonal,
affine planar source faces. Radius here is the geometric circle radius in the
plane normal to the straight shared edge, not a rolling-ball sphere radius,
principal surface curvature, or arbitrary fillet solver.

Admitted source profile: actual single-cell degree-(1,1) uniform-weight affine
rectangular supports, U increasing along each orthogonal lateral direction,
both V native domains physically parameterized [0,L] along the identical
straight seam. Both source control nets must exactly match the declared signed
world axis permutation; no replacing arbitrary near-planar source geometry
with ideal planes. Each radius endpoint is strictly positive, distinct, and
less than both original source widths. Source geometry and native domains
are never mutated.

For local coordinates along the declared axes and signs, section parameter
t in [0,1] and v in [0,L], the actual rational degree-(2,1) surface has
rows of controls `(r,0,v), (0,0,v), (0,r,v)` with native normalized dyadic
weights [0.5,0.5,1], identical along the seam. Exact checked coordinate
additions construct the real controls. The tensor factorization gives

- r(v) = (1-v/L)r0 + (v/L)r1
- x = r(v)(1-t)^2/(1+t²), y = 2r(v)t²/(1+t²), z = v.
- (x-r)^2+(y-r)^2 = r² at every original seam station, not a sampled fit.
- Cross-section angular speed = 2/(1+t²) ≥ 1. Axial derivative is 1;
  the area Jacobian is ≥ min(r0,r1). The reported conservative positive
  lower bound is half that radius, rounded down.
- At t=0, y=∂y/∂t=∂y/∂v=0. At t=1, x=∂x/∂t=∂x/∂v=0.
  These exact tangent-plane identities prove G1 against both original planes.
- Strict angular and axial monotonicity make the strip injective, with
  interior strictly between the two planes; retained original supports
  are separated from its interior, meeting only at their exact tangencies.

Return actual rational blend support and full native `FreeTrimRegion`;
actual original source surfaces retained unchanged behind trim quadrilateral
regions. Original native UV seam u=r(v) is paired with blend t=0 or t=1
at the same original v. Full interval lift-validation uses the existing
positive-denominator Bernstein bound. The ring arc indices and direction
flags identify the exact returned original and blend boundary arcs, rather
than merely providing detached matching 3D curves. No B-rep solid/corner
network, rolling-ball envelope, G2 join, curved or oblique source planes,
or generic variable-radius fillet claim.

## Actual native evidence

`cargo test --test variable_circular_edge_blend -- --nocapture`

Two genuine positive profiles (signed axis permutation and reversed radius
direction) and adversarial rejection test pass:

| Radius endpoints (mm) | Independent section positions, including seams | Original source seam pairs | Max section radius error (mm) | Max seam gap (mm) | Max normal angle (deg) | Whole paired lift bound (mm) |
|---|---:|---:|---:|---:|---:|---:|
| 0.5 → 1.75 | 437 | 46 | 1.332268e-15 | 1.256074e-15 | 1.590277e-15 | 2.619347e-10 |
| 2 → 0.75 | 437 | 46 | 8.881784e-16 | 9.485750e-16 | 2.598355e-14 | 1.309675e-10 |

874 independent evaluated section points, including 92 actual original source
seam comparisons. Independent source equality, original retained UV region
classification and original/blend ring correspondence tests passed. Conservative
whole-strip Jacobian lower bounds 0.25 and 0.375 mm²/native UV (rounded down).
Zero/negative, constant-radius profile (separate operation required),
width overlap, shifted common edge and non-affine source support are refused.
Nonfinite per-station evidence fails closed. Existing constant-width graph
ridge blend/normal-offset APIs remain unchanged.
