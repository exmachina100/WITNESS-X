# X0.4 — bounded native curved-solid point classification

Applies only to an immutable EmbeddedGraphLens proof (two original
regular polynomial Bézier graphs, identical strictly monotone separable
projection, exact shared perimeter and strict interior height order).
No generic nearest-point solver, ray-casting, Euclidean proximity
criterion or implicit geometry is substituted for the native surfaces.

Use exact comparisons against the stored projected rectangle endpoints.
Outside that rectangle is Outside; the vertical tolerance does not
expand the projected rectangle. Inverse projection uses two independent
bounded binary searches per axis. With an increasing projection (negate
the decreasing case algebraically), a lower bracket endpoint is updated
only when the entire evaluated coordinate interval lies strictly below
the query, and an upper bracket endpoint only when it lies strictly
above. An ambiguous midpoint never discards the true inverse. The exact
domain-end coordinate maps to a singleton normalized parameter endpoint.

Outward-rounded signed interval de Casteljau uses every control
coefficient of the original polynomial coordinates. Compute each
product and sum with an adjacent-representable-number expansion; the
parameter complement is intersected with its known exact [0,1] domain.
Evaluate both original heights on the full UV bracket, not just a
midpoint sample. Numeric overflow/range issues return explicit failure.
The resulting intervals bound the actual heights at the query. Return
the intervals and both parameter brackets as evidence.

Classification uses a requested vertical height margin of 0–0.01 mm.
Inside requires an interior projected point and height strictly
separated from both enclosed surface height intervals by that margin.
Outside requires exact outside-projection or height proven below or
above both by the margin. Boundary means the full relevant height
interval is proven within the vertical tolerance of the query. Exact
corner queries can be Boundary even with zero tolerance. If none of
these tests suffice return Unresolved, not a guess. The vertical
tolerance is not the Euclidean distance to a surface; projected-side
queries use exact membership. No rounding of an ambiguous point to a
surface or modification of geometry.

40 independent native graph lenses (degrees 2–4, differing native UV
domains, increasing/decreasing projections and axis permutations):
16 stations each, five inside/outside/upper/lower checks (3,200 core
point classifications), plus exact corners, just-outside points, side
boundary and zero-tolerance uncertainty. Independently evaluate native
source jets and exact dyadic midpoint polynomial coefficients; verify
the computed normalized UV and original height intervals contain the
reference. SOLID-CLASS001 is counted as one release fixture, not 3,200
unrelated capabilities. General point classification, arbitrary trimmed
solids, Euclidean boundary classification, curved Boolean operations
and STEP industrial acceptance are still distinct gates.
