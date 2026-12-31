# Bounded exact trimmed quadratic graph topology

This additive classifier is a successor of the bounded affine/quadratic
SSI source package b2007cc (remote exact tree mapped to febd3c9), not held
Carbon. It does not alter the prior exact conic proof, native operations,
tolerances, frozen cases, benchmark criteria or application pin.

`intersection::quadratic_graph::certify_trimmed_quadratic_graph_ssi`
consumes the actual two native `FreeTrimRegion` operands. First require
the earlier exact graph proof of a fully interior ellipse (original
untrimmed support rectangle), actual isolated tangency, or strict
disjointness. No extrapolation of an underlying clipped/nonelliptic
conic is introduced.

## Exact admitted trim domain

Only axis-aligned native rectangles composed of four stored, single-span
degree-one equal-weight arcs are admitted (outer and rectangular holes).
Stored endpoints must be the four distinct rectangle corners, each
adjacent edge changes exactly one coordinate, and exact converted hole
bounds must be strictly contained and separately disjoint within their own
operand. Native UV bounds are converted to exact common normalized rational
coordinates using original axis domains and D4 reversal/swap; duplicate
same-role exact rectangles are consolidated with all input source sides
retained. At most 16 input rings, 128 candidate active events. Genuine
curved trims, nonrectangular outlines and unsupported profiles refuse.
Cross-operand holes may overlap: membership is the intersection of both
outer rectangles minus the union of holes.

## Exact finite-side root identity and material topology

For every finite side of every rectangle, restrict the exact conic
polynomial to its fixed rational coordinate n/d. Multiply by d² to obtain
an exact dyadic quadratic in the remaining coordinate; discriminant sign
is exact. Negative discriminant proves no root, zero gives a double root,
positive gives two distinct algebraic roots. Outward intervals enclose
the quadratic formula and positive square root. Only roots strictly
within the side's other coordinate bounds are candidates. A root whose
enclosure touches a vertex or cannot be ordered, or a true finite-side
double root, returns typed unresolved. No tolerance-based event merging.

To determine which crossing changes output material, classify its paired
normalized root enclosure strictly against every *other* admitted ring.
An outer-ring exclusion or hole interior suppresses a crossing even if
some unrelated classification is ambiguous; otherwise ambiguity refuses.
This removes interior crossings of overlapping holes and clipped-away
outer boundaries. Coincident same-role rectangles were consolidated
exactly, not merged by proximity.

For active event ordering, a positive-definite ellipse meets every ray
from its exact stationary center at one point. Thus radial direction
orders the actual curve cyclically. Try exact half-plane directions and
strict interval cross-product signs to order all event vectors; audit
every pair for a strict total order. The conic gradient (h_u,h_v) gives
the actual CCW tangent (-h_v,h_u); its crossing component is required to
have a strict sign. Enter/exit of a rectangular hole reverses the
rectangle's inside/outside material sense. Events must alternate
enter/exit cyclically, and each entering event pairs with the next
leaving event: the unique retained CCW conic arc. Every endpoint includes
the exact fixed-axis rational and lower/upper algebraic root sign, paired
native UV/world intervals and actual originating operand/ring/native
trim-side references. These are exact subarcs of a conic equation, not
fitted NURBS trim curves.

No active events means material membership is constant on the connected
ellipse because all finite sides were accounted for and any possible
tangency/corner was refused. Test an exact rational-gauge algebraic sample
through the stationary center; strict membership proves ClosedLoop or
Disjoint, otherwise refuse. The true isolated tangency is similarly
classified strictly as retained, removed, or unresolved trim contact.

This lane does not certify arbitrary curved/nonrectangular trims,
simultaneous distinct-side corner contacts, partial original-support
conics, nonelliptic or general rational SSI.

## Independent actual OCCT evidence

Same original one-span quadratic graph surfaces, independent native
domain knots and actual rectangular UV face rings are constructed in
OCCT7.8.1.1 (including holes as pcurve wires on the original supports).
No native output is imported by the reference. See
[evidence/native-trimmed-quadratic-ssi-occt.json](evidence/native-trimmed-quadratic-ssi-occt.json).

14 actual cases: eight ordinary open-arc cases matched expected
analytic arc counts and endpoint sets (half, quarter, band, hole,
exact rational native 1/3, multiple holes, overlapping cross-operand
holes, duplicate outer); two full closed and two empty cases agreed.
Maximum ordinary endpoint discrepancy 1.732051153669287e-7 mm and maximum
analytic residual 3.162164058378991e-8. The true tiny half-ellipse
(radius 2^-20) returned only one vertex and zero edges from OCCT, not
the actual retained arc; a tangent trim boundary likewise gave a vertex,
outside admitted native scope. These are measured numeric observations
and exact analytic truth, not competitive score.

Pinned Rust 1.101.0 test-first baseline red (API absent), then seven
focused and eleven retained native tests passed (18/18 debug); strict
all-target Clippy and format/diff checks green. 1,188 actual original
surface positions sampled strictly inside both input trims along 12
retained open arcs (ordinary, rational-gauge, overlap and tiny loop
fixtures), with maximum paired world lift 4.627291549414074e-16 mm.
The actual rational native 1/3 reference endpoint discrepancy was
1.5709546994867896e-16 mm. Independent workflow defined; remote exact
source validation required before any promotion.

Final optimized native release repeated all 18/18 tests and exactly the
same 1,188 measured interior original-support positions and maximum
paired lift. Independent 14-case OCCT replay was byte-identical to the
persisted report. No frozen benchmark was modified.
