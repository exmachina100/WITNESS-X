# X0.4dw–ep — 20 ordered-evaluation and exact surface extraction improvements
Two linked groups, no change to roadmap or existing tolerances.

## Evaluator / constraint mathematics
1. Requested-order basis evaluation (0–3).
2. Zero-fill unrequested derivatives and reject invalid order.
3. Limit basis recursion to active local support.
4. Position-only surface evaluation even when higher derivatives overflow.
5. First-order surface evaluation.
6. Second-order surface evaluation independent of third-order overflow.
7. Legacy third-order equivalence.
8. Requested-order fixed-weight pole Jacobians.
9. Partition-of-unity / local-support regression at knots and endpoints.
10. Route ordered trim comparison/validation through ordered surface jets.

## Exact extraction / topology foundations
11. U-axis rational surface subdivision.
12. V-axis rational surface subdivision.
13. Split at an existing interior knot, preserve one-sided limits.
14. Preserve native domains and rational control nets.
15. Restrict a surface to a native parameter rectangle.
16. Full-domain restriction is an exact no-op.
17. Bounded extraction of all rational Bezier knot cells.
18. Exact U-isoparametric rational curve extraction.
19. Exact V-isoparametric rational curve extraction.
20. Isocurve derivatives through order 3, reject invalid domain/order.

No approximate fitting; use homogeneous knot insertion and contraction.
Splits introduce local control-index identities, not persistent IDs.
Order-specific APIs do not imply global regularity. At interior knots
the original evaluator uses the right side; split children use their
own endpoint limits. Independent analytic and regression checks, native
benchmark, no competitor comparison. General curved Booleans, STEP and
X0.4 exit requirements remain open.
