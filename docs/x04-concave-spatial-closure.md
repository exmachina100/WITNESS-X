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

The original inside-ear proof is retained for its previously admitted
inward-curved projected non-star-shaped spatial boundaries. Outward-bowed
arcs may now extend beyond their incident triangle if the extended
control-hull partition is separately certified (below). Unresolved hull
overlap, concave arcs without a valid local radial center, arbitrary
overhangs, self-crossing outlines, and unsupported topology still refuse. Limits: 32 native Bezier source
arcs, maximum degree six, 256 output faces (including caps), and the
existing child normal/subdivision limits. Structured failures report
open endpoint gap, incompatible projected arc, unresolved region, budget
exhaustion or observed external/internal residuals.

## Outward-curved extension

If an original arc control pole lies outside the original straight-ear
triangle, construct the actual extended convex hull from that region's
three endpoint vertices plus every intermediate projected source control
pole. No reconstruction or tessellation is needed. The local radial map
and trimmed cap are contained in this region hull: the triangle centroid
is a convex combination of its endpoints, and every projected radial
strip position is a convex combination of that centroid and its source
curve. Positive rational weights bound the latter by its original poles.

All pairs of extended hulls must be proved separate except for explicitly
shared topology. Regions sharing an ear diagonal use the same exact
endpoint line and every nonshared control point must be strictly on its
own side. Regions sharing only one endpoint use a candidate angular
separator through that endpoint, followed by independent signed-distance
checks on every nonshared pole. Nonincident hulls require a positive
separating-axis gap (enumerating normals to every pair of control points
includes every possible convex hull edge). The normalized signed distance
margin is strictly >1e-10. This is a conservative floating-point
certificate, not a general curved-boundary intersection algorithm.
An unresolved hull pair returns its indices, shared-vertex count and
available normalized margin, without claiming actual intersection or
returning partial surfaces. Existing inside-ear loops keep the original
proof path.

The prior implementation's outward U-loop regression failed explicitly
with ArcOutsideTriangle (normalized side -0.004375), confirming that the
new admission path extends real geometry rather than renaming an existing
capability. The private hull tests verify shared-diagonal, shared-vertex
and nonincident SAT separation and refusal independently.
