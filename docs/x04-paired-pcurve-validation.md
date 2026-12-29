# Continuous paired native UV curves with bounded source lift agreement
This increment converts a previously admitted regular closed trace into
paired native positive-weight cubic UV Bezier spans. Hermite end
derivatives use oriented normalized four-parameter tangent and the
reported parameter chord length (not exact physical arclength).
Both UV paths use shared increasing native span parameters; adjacent
ends coincide exactly and normalized first-derivative join gap is measured and
required <=1e-7, including the periodic join. A periodic endpoint/derivative is selected only
after independently measuring the actual original-source closure
(<=1e-8 mm and <=1e-7 normalized UV), and that adjustment is reported.
Original trace stations are re-evaluated against original source geometry.

## Whole-interval lift discrepancy
Validate any admitted pair of positive-weight native Bezier UV curves
(degree 1–3) over a common normalized path parameter, even with unequal
source parameter ranges. Each UV control hull must fit in one original
native source knot cell (degree <=6 per support axis). Restrict the
original surface exactly and use shared homogeneous Bernstein pullback
also used by trimmed-edge matching. For lifted homogeneous curves
A=(Xa,Wa), B=(Xb,Wb), the difference is rational
(Xa*Wb-Xb*Wa)/(Wa*Wb). Compute the Bernstein product coefficients and
use the maximum norm of their Euclidean coefficients as a conservative
whole-interval bound in real arithmetic. Include an explicit floating
margin based on product degree, original coordinate magnitudes, and
minimum denominator coefficient. This is not interval-arithmetic
certification. Independently re-evaluate both original surfaces at 17
stations per span. A measured sample exceeding the bound or requested
distance tolerance is a refusal.

Curve pairs whose control hull crosses cells or whose coefficient bound
is unresolved can be subdivided exactly in both UV domains, within depth
and segment budgets. If a true knot crossing or unacceptable residual
remains unresolved, fail explicitly; do not invent a continuous curve
or silently increase tolerance. The distance target is at most 0.01 mm.
The output proves admitted paired lift agreement, not distance to every
true intersection root nor closed trim topology. Curve-to-surface UV
self-intersection/containment admission and general multi-cell crossing,
trim reconstruction, sewing, and Boolean topology remain open.

INT-PCURVE001: 40 regular automatically seeded/traced closed loops,
construct and verify continuous paired UV spans, independently evaluate
21 stations per pair against original supports, require exact consecutive
endpoints and whole-interval lift bound <=0.01 mm. Report max observed
gap, coefficient bound, closure endpoint adjustment, actual span/station
counts and median/p95 of ten trials after three warmups. Direct rational
quarter-arc validation, incompatible offset/cell refusal, periodic first derivative continuity,
actual native FreeTrimRegion build on an admitted pair, stale source
refusal, rational bicubic source/cubic pcurve bound, ten nonplanar closed
loops, and existing trimmed-edge regression are separate checks.
