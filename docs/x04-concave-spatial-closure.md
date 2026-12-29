# Non-star-shaped spatial boundary closure

The prior spatial closure uses one radial center and cannot admit many
designer outlines, including U-shaped holes. This increment uses exact
native Bezier arc extraction (sequential homogeneous subdivision) from a
closed spline or ordered native curves. The directed arc-endpoint polygon
is checked for nonincident edge contacts and triangulated with conservative
oriented ear predicates in a translated, uniformly normalized UV frame.
Each selected ear diagonal is independently checked against the current
nonincident polygon sides. Both winding directions remain supported.

Each curved outer arc keeps its exact native control net and source mapping.
A conservative admission profile requires its intermediate projected
control poles to be strictly inside the incident triangle, except poles
lying exactly along its actual outer chord. Other triangle sides must
remain strictly separated. Positive rational weights then keep each
projected curve in its triangle in real arithmetic. Each child triangle
is independently filled by the native radial spatial closure, using the
projected triangle centroid, actual rational ring and trimmed planar cap.
Radial admissibility and the projected-normal certificate apply to every
child patch. Its projected domain remains in that same triangle, so the
ear partition prevents projected overlap. This uses floating-point
margins, not exact predicates or interval arithmetic.

The result retains original arc vertex positions; region edge mappings
distinguish native input curve/range from directed internal diagonal
indices. Shared diagonals are native straight 3D curves, represented
with opposite traversal in their neighboring regions. Independent
33-station checks verify each original source arc and both sides of each
diagonal within 1e-8 mm. Region strip/cap continuity is audited by the
existing spatial closure; adjacent ear regions meet G0 and do not
automatically satisfy arbitrary G1/G2 or Class-A fairness. No mesh,
refit approximation, tolerance relaxation or collapsed apex is used.

This admitted profile includes inward-curved projected non-star-shaped
spatial boundaries; it still conservatively refuses outward-bulging
control hulls beyond their incident triangles, concave arcs without a
valid local radial center, arbitrary overhangs, self-crossing outlines,
and unresolved or unsupported topology. Limits: 32 native Bezier source
arcs, maximum degree six, 256 output faces (including caps), and the
existing child normal/subdivision limits. Structured failures report
open endpoint gap, incompatible projected arc, unresolved region, budget
exhaustion or observed external/internal residuals.
