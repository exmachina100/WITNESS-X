# Exact bounded common-projection quadratic graph SSI

This is an additive successor to the bounded affine proof (46781b8), not
the held Carbon general curved SSI audit c88fc69. No earlier operator,
signature, tolerance, frozen case, score criterion or application pin is
changed.

## Exact admission from stored source data

`intersection::quadratic_graph::certify_quadratic_graph_ssi` admits both
original native surfaces only if they are one open-clamped span of degree
(2,2), nine stored poles and equal positive weights. Equal weights cancel
exactly in real arithmetic (the native Surface constructor already
normalizes them). The two selected world coordinate components (XY, XZ,
or YZ) must form exactly affine invertible maps from normalized u,v.
Their projected 3×3 pole inventories must agree exactly up to an admitted
D4 (parameter swap/reversal) map. Each native knot domain remains
independent. The affine coordinate grid is verified component-wise from
original poles by bounded exact dyadic identities, and the projection
determinant must be exactly nonzero. No sampled plane fit, chart refit,
parameter coincidence heuristic or tolerance-based identity is used.

All finite original floating point coordinates are exact dyadic rationals.
The implementation decodes their significands/exponents and uses checked
i128 dyadic alignment, addition and multiplication. Exact proof exhaustion
is a typed ArithmeticLimit refusal, never silent truncation. Degree-two
tensor Bernstein conversion is exact for each dimension:

    [p0, 2(p1-p0), p0-2p1+p2].

The difference along the remaining world coordinate is converted from all
nine actual source coefficients. Every total degree greater than two must
be exactly zero. The remaining polynomial is

    h(u,v)=A u²+B uv+C v²+D u+E v+F.

Choose sign orientation (A−B or B−A height) so A>0. Require C>0 and
Delta=4AC−B²>0 exactly. Non-elliptic profiles refuse; no hyperbola/saddle
classification is guessed.

## Exact topology predicates

For this positive-definite quadratic the unique stationary point is the
exact rational pair

    u*=(B E−2 C D)/Delta,
    v*=(B D−2 A E)/Delta.

The global oriented height minimum is

    m=[F Delta − (C D²−B D E+A E²)]/Delta.

All numerator/denominator signs and the stationary-point rectangle
membership are decided by exact integer/dyadic arithmetic. Positive m
proves positive height at all matching projection points: strict
disjointness. This value is a height lower bound along the remaining
coordinate, **not** a Euclidean closest-surface distance.

Each of the four boundary restrictions is a univariate positive-leading-
coefficient quadratic. Its minimum on [0,1] is evaluated exactly: one
endpoint if the derivative excludes an interior stationary point,
otherwise (4ac−b²)/(4a). If the stationary point is outside and the
boundary minimum is strictly positive, convexity proves rectangular
disjointness. Otherwise require both stationary coordinates strictly
inside and all four edge minima strictly positive. Then:

- m=0 gives one actual isolated contact at the exact rational center;
  the two graph normals agree there because the exact height gradient
  difference vanishes.
- m<0 gives exactly one nondegenerate closed ellipse entirely inside
  both untrimmed source rectangles: a strictly convex quadratic level
  set with interior center and no rectangle-boundary contact.
- If boundary contact or clipping cannot be ruled out, return typed
  BoundaryOrClipped. No curved-trim or partial conic claim.

The conic stores six exact dyadic coefficients, orientation, projection
axes and exact rational stationary parameters. The center of a closed
ellipse is reported only as paired parameter coordinates, **not** a
common world-root point.

## Algebraic root classification and outward enclosures

At any caller-provided stored normalized u in [0,1] the v equation is

    C v² + (B u+E)v + (A u²+D u+F)=0.

Its exact dyadic discriminant sign determines zero, one double, or two
distinct real roots. Positive discriminant square roots and rational
divisions are enclosed using IEEE outward intervals (including explicit
finite range checks); if the two computed v enclosures cannot be separated,
sampling refuses rather than claiming resolved distinct coordinates.
Native-domain UV intervals for both inputs follow exact orientation and
D4 mapping. Original equal-weight degree-two Bernstein poles evaluate a
shared world-root enclosure by interval de Casteljau. A floating
approximation to a rational stationary gauge is not the same gauge:
the 1/3 tangency fixture intentionally reports zero roots at the stored
f64 approximation to 1/3, while the exact rational center itself is proven
to be a contact.

The output is an exact conic and algebraic samples, **not** a fitted NURBS
trim curve or a general trimmed rational SSI replacement. No unrestricted
rational varying-weight graphs, arbitrary affine projection planes,
multi-cell, non-elliptic cases or general curved trim proof.

## Independent actual reference

The actual OCCT 7.8.1.1 section of the same stored-synthetic analytic
graph geometry is replayed by tools/occt_quadratic_graph_ssi.py, independent
of any native output geometry. See
[evidence/native-quadratic-graph-ssi-occt.json](evidence/native-quadratic-graph-ssi-occt.json).
Ordinary/tilted, swapped and coordinate-permuted loops each returned one
edge and 101 stations (max residual 7.268667445714527e-9 mm). OCCT returned
no edge for the real tiny ellipse delta −2^-40 mm, or either actual isolated
tangency (including rational center u=1/3). It correctly returned no edge
for tiny positive gap and exterior stationary-point disjoint cases.
Boundary-touch produced four edges, which this bounded proof explicitly
refuses rather than inferring partial conic topology. These are honest
reference observations, not a competitive score or change to criteria.

Pinned Rust1.101.0 test-first missing-API red. Seven focused tests verify
the exact signed tiny loop/tangency/near-miss in both operand orders,
16× tilted ellipse with independent chart domains and D4 chart reversal,
coordinate-plane permutation, non-dyadic stationary rational center,
positive restricted minimum with exterior stationary point, strict
boundary/nonelliptic/nonquadratic/projection refusal, arithmetic-limit
(2^500 minus 2^-500) and varying-weight refusal. Across the ordinary and
tiny circles, 128 actual independent algebraic samples include both
double-root gauge extrema and zero-root outside gauges. Maximum observed
paired original support lift was 2.269559348477951e-15 mm, maximum
normalized root enclosure width 7.771561172376096e-16. Tilted 16× fixture
max original support lift 7.119291619286993e-15 mm.
Seven focused + four retained affine + five retained knot-cell native
tests passed in the final development run (16/16), with strict all-target
Clippy and formatting. The independent OCCT ordinary four section
comparisons each had one edge closed by zero endpoint distance; both
actual disjoint section cases had no edge/vertex. The workflow is defined
for reproducibility, not a substitute for exact remote gates.

Final pinned optimized release rerun also passed all 16 focused/retained
native tests with strengthened reversed tiny signs and orientation checks.
At the genuine isolated dyadic contact the actual original supports gave
1.3877787807814457e-17 mm point gap and
1.4502327535740849e-16 normal cross-sine. Release root measurements were
identical to the development run.

Exact final optimized all-target strict Clippy (`cargo clippy --release --all-targets -- -D warnings`) and rustfmt/diff checks passed.
