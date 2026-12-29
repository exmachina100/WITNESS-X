# C24 — native curvature-matched variable-width G2 transition

This distinct operation is not C23's circular cross-sectional radius blend:
a circular arc has nonzero normal curvature at its planar join, and cannot
satisfy G2 to a plane. C24 uses a noncircular exact quintic section instead.

`blend_variable_width_g2_edge([&Surface;2], VariableWidthG2BlendSpec)`
admits the same exact original orthogonal affine planar source rectangle
profile as C23, immutable original native source domains and signed world
axis permutation. Its physical width w(v) varies linearly along the straight
common edge v∈[0,L] and remains strictly positive and below each source
width. Actual native degree-(5,1) polynomial support has two control rows
in the seam direction and constant weights. At each w, the controls are:

```
(w,0), (3w/4,0), (w/2,0), (0,w/2), (0,3w/4), (0,w)
```

Multiplication by dyadic fractions and translation of actual control coordinates
are checked exact; no sampled control fit or near-plane reinterpretation.
First three control rows have zero normal ordinate to first original plane,
last three to second. Every normal jet component through second order (including
mixed t-v) vanishes along each seam; affine source normal curvature is exactly
zero. This establishes exact G2 on both original source planes. Native
tangent and full embedded shape operator are independently measured against
each original support. It is not G3, no radius/rolling-ball claim.

Derivative of local y−x has Bernstein coefficients
5w·[1/4,1/4,1,1/4,1/4] with strictly positive lower bound.
Axial gauge z=v is independent and monotone; therefore all sections and the
complete strip are injective and regular. Report conservative lower bounds
w_min and w_min/2 (rounded down) for transverse monotonic derivative and
area Jacobian, respectively.

As with C23, actual original supports are retained unchanged behind native
quadrilateral regions; returned `FreeTrimRegion`, paired pcurves, ring arc
indices and orientation flags refer to actual returned regions. The original
source trimming is a shared exact helper, not reuse of the circular geometry.
Whole-lift comparison uses independently checked existing Bernstein bounds.
It creates a three-face surface assembly, not a watertight solid or general
curved-neighbor fillet. A genuinely nonplanar source requires a nonzero shape
match beyond this profile and is explicitly refused, as is width overlap or
unacceptable numeric target.

## Native observed evidence

`cargo test --test variable_width_g2_blend --test variable_circular_edge_blend --test graph_slab_ridge_blend --test graph_slab_offset -- --nocapture`

All 8 tests pass. The two C24 true variable-width profiles change width in
opposite directions under different world-axis permutations.

| Width endpoints (mm) | Independent native stations (including true seams) | Original seam comparisons | Max gap mm | Max normal angle deg | Shape operator gap /mm | Max interior section curvature /mm | Full lift bound mm |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0.5→1.75 | 513 | 54 | 1.831027e-15 | 1.590277e-15 | 0.0 | 2.697303 | 6.630217e-10 |
| 2→0.75 | 513 | 54 | 1.790181e-15 | 3.180555e-15 | 0.0 | 1.823226 | 3.683458e-10 |

1026 evaluated independent positions including 108 comparisons to the original
source seam jets. The genuinely curved interior prevents a trivial planar
substitution. Both original supports and actual trim-ring identities are
checked. A quadratic nonplanar original source with a straight common boundary
is rejected as incompatible, along with zero width, overlap and NaN tolerance.
C23 exact circular G1 source tests and the existing constant-width closed
ridge G1/G2 and graph slab offset tests all remain green.
