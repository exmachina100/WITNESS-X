# G20 — exact native planar rational region extrusion

`extrude_native_planar_region(&FreeTrimRegion, NativePlanarExtrusionSpec)`
constructs a genuine closed solid from an actual original planar face/sketch
region with native rational trims. Original base cap and every original
curve, UV parameter span, endpoint, weight and side source arc identity
are retained. The terminal cap is exact translated original affine support
with the same original pcurve ring. Each side support is the exact original
native trim curve lifted to world and extruded along the declared normal
axis, original curve native U and physical axial V. Signed displacement
and signed world-axis permutation are explicit.

Admitted source: actual affine planar degree-(1,1) unit physical native UV
gauge, one simple original outer ring of 3–32 rational degree1–3 Bézier
arcs, an explicit certified strict interior witness, and strictly positive
exact CCW cross-products between all radial control pairs on each arc.
None of the admitted source curves are replaced by a fitted ellipse or
polygon. Hole rings, oblique/nonaffine source plane, nonstar/clockwise
outline, unsupported source arc, zero distance, and unprovable numeric
conditions are explicit refusals. This is bounded perpendicular extrusion
of original rational regions, not arbitrary vector/holes/solid Boolean
or C26 curve sweep alias.

## Regularity, exact topology and enclosure

For each original native arc with actual positive weights, relative to the
interior witness, cross(N,N') for its rational homogeneous numerator has
Bernstein pair contributions
(i−j) wi wj cross(p_j,p_i) binom(n,i) binom(n,j)/binom(2n−2,i+j−1)
for i>j. Strict positivity is proven using exact coordinate differences,
cross-products, positive outward-rounded coefficient bounds and actual
normalized weights. W≤1, so whole angular derivative positive,
regular side derivative lower bounded by positive numerator divided by
native span and conservative maximum radial distance. Original ring was
independently validated simple by FreeTrimRegion, witness classified
inside. Positive angular speed certifies CCW star outline winding once.
Actual extruded solid is product of admitted original planar region and
strictly positive axial interval; cap and side interiors are disjoint and
meet precisely at their native boundary. Original input orientation and
signed axis parity establish outward face senses. Existing native
sewing validates actual n+2 faces, 3n paired edges, 2n vertices, genus0,
closed orientable manifold. Exact axis-gauge point classifier uses the
original source native region and signed axial interval. Analytic
product enclosure certificate separate from abstract shell sewing.

## Certified area and volume

Actual original rational Green integral A=1/2∮ cross(P,P') is
cross(N,N')/W² integrated over each normalized native arc. Positive
Bernstein numerator and denominator coefficients are interval-restricted
by outward de Casteljau subdivision; on each subinterval true numerator
integral enclosed exactly in real arithmetic by coefficient sum divided
by degree+1, denominator extrema by positive control hull. All operations
outward-rounded. Summing positive area bounds and multiplying by absolute
native displacement yields conservative volume interval. Caller volume
relative interval target is enforced, never silently weakened. A depth/
budget-constrained overly tight request refuses. These are bounded numeric
volume intervals, not exact closed-form generic mass properties or
unchanged benchmark score claims.

## Actual independent native CI evidence

Exact source checkpoint 67b11de1 (recovery focused CI source-identical
checkpoint acbcbc21), actual CI 52537837822 passed focused 2/2 native,
strict Clippy -D warnings and format on Rust1.101.0. Original rational
ellipse (a=2,b=3,L=5) and distinct rounded rectangle (8×6 with unit
radius corners, signed L=-3.5 in permuted signed axes):

| Original source | Actual topology | Independent analytic volume mm³ | Certified original rational area mm² | Certified volume mm³ |
|---|---|---:|---|---|
| Ellipse | 6F/12E/8V | 94.247779607694 | [18.845773600747428,18.85327056882712] | [94.22886800373713,94.26635284413562] |
| Rounded rectangle | 10F/24E/16V | 164.995574287564 | [47.13897345671634,47.14417234973788] | [164.98640709850716,165.00460322408262] |

Original analytic comparison volumes lie within the actual generic
rational Green interval; relative width target 1e-3 passed. Actual
13420 / 13424 certified positive quadrature subinterval results.
204 original source position stations, 2652 actual side position/first
jet stations, 468 independent seam comparisons. Max original source
extrusion gap 6.951096e-15 mm, original first-jet gap 4.116437e-15,
seam max 7.105427e-15 mm, max whole paired lift bound 6.519259e-9 mm.
Original source cap identity, source arc/native side parameter mapping,
actual genus0 closed manifold, inside/outside/cap point classification
verified. Clockwise original ring, invalid witness, zero displacement
and excessive interval-resolution demand refused. Native bounded
capability, not arbitrary sketch extrusion or real application acceptance.
