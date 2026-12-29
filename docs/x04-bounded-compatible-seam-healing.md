# Bounded compatible native seam healing (J12 first slice)

`healing::audit_compatible_seam_gap` classifies a requested G0 seam by
checking its original fixed/moving edge indices, order and exact knot
basis equivalence (including exact reflected knots for reverse mapping).
The two boundary weight vectors must match exactly. Unsupported
correspondence refuses instead of fitting or snapping a curve.

The control-point difference of corresponding spline edges evaluates as
a convex sum of the original coefficient differences: the common
positive rational basis is nonnegative and sums to one. The maximum
coefficient L1 upper bound, with outward binary64 rounding of each
nonzero subtraction and addition, is therefore a conservative Euclidean
upper bound on the complete seam positional gap. It is not a claim that
the bound is tight.

`propose_bounded_seam_repair` copies only moving boundary coefficients to
the fixed edge after the pre-repair bound is within the explicit budget
(maximum 0.01 mm). Protected indices refuse if they would change. Opposite
edges are not implicitly protected; specify the relevant indices. Other
poles, original knot vectors, positive weights, fixed surface and input
moving surface remain unchanged. A post-repair audit verifies exact
coefficient match (zero analytic G0 gap). The same convex-hull proof
bounds displacement over the entire moving support, not just the edge:
all unchanged coefficients have zero displacement. The proposal stores
the original source data and exposes exact source matching for a caller
before reuse; source control index pairs and oriented edge IDs are
recorded in the audit.

Tests use a curved positive-rational quadratic multi-span edge with
nonunit native domains, both orientations, native evaluations spanning
both original cells and full support. Adversarial checks include
over-budget, protected pole, incompatible basis/weights and inflated
budget. Numerical evaluator roundoff is distinct from exact coefficient
match.

Scope: G0 positional proposal only. It does not preserve G1/G2/G3,
regularity, other attached seams, trim validity, embedding, or certify a
closed shell; callers must verify those separately before transactional
acceptance. No automatic welding, sliver removal, periodic/nonmatching
basis repairs or general topology healing is claimed. No existing
tolerance or benchmark scoring changes.
