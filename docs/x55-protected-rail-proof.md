# X55 whole-domain protected-rail proof

This is a narrowly isolated successor of original X55 `215f4cecb2cf7826a919a24054dd25d018090912`. It does not change the existing fill solver, supports, knot vectors, weights, order assignments, continuity gates, cell/pole budgets or original X50–X55 evidence. It replaces only the four-rail acceptance/report check of the knotted-side route. No new score or Class-A parity is inferred.

## Reproduced defect

The actual previous `protected_gap` helper accepted two positive-weight degree-one rational rails with identical poles at 0 and 1e-6 mm but weights (1e-8, 1) versus (2e-8, 1). All 33 previous stations are below the unchanged 1e-8 mm gate, whereas the exact stored-binary64 witness t=1e-8 gives 1.6666666694444443e-7 mm. The helper regression failed at red commit `503d94c`, and passes with the new certificate. This is a helper false acceptance, **not** evidence that the original X55 fill solver accepted those surfaces end to end.

## Certificate

On every common normalized rail-parameter interval, extract the two original homogeneous B-spline polynomial pieces by the existing directed blossom. Intersect the native span pairs, not approximate knot clusters. For equal domains, compare stored knots exactly. For unequal domains, enclose normalization and each uncertain interval endpoint outward, and consider every possible overlap. The common endpoint of two continuous clamped pieces is also covered. No knot is moved or coalesced even when the native separation is one representable float.

For homogeneous coordinates `A=(A_xyz,A_w)` and `B=(B_xyz,B_w)`, the difference of the two rational curves is

```
(A_xyz * B_w - B_xyz * A_w) / (A_w * B_w).
```

Form each cross-product coefficient before taking its hull. Use exact integer binomial coefficients and outward interval arithmetic, a directed positive denominator lower bound, and an outward Euclidean norm upper bound. Subdivide the already-formed cross-product Bernstein polynomials in halves until every subinterval is bounded by the same 1e-8 mm gate (or a certified midpoint exceeds it). Any unresolved, overflow or exhausted proof refuses using the existing typed validation error. The entire four-rail certificate has a bounded 4096 subdivision-node budget and depth 48 inherited from the existing proof machinery. No sampling result can authorize an accepted rail. `max_protected_edge_gap_mm` now reports an enclosing upper bound, not a sampled maximum.

## Independent evidence

The existing X50–X55 exact-reference workflows and retained evidence are unchanged. The new test replays all 16 original public audit inputs, retaining 12 accepted and four refused cases. The standalone standard-library Python oracle uses independent exact rational B-spline evaluation, Bernstein interpolation via exact matrix inversion, and rational cross-product subdivision on all 48 accepted rails; it checks the fixed gate and that witness lower bounds do not exceed the returned native upper bound. Separate helper tests cover near-coincident distinct knots, unequal native domains, exact straight-rail positives and a >1e-8 mm moved-rail refusal. The original numerical test structures and frozen comparative operation suite remain unchanged. No general NURBS network, knot-equivalence, arbitrary Class-A or Parasolid parity claim is made.
