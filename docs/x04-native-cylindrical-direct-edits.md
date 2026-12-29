# Bounded actual native cylinder draft, cap direct edit and hole removal

This native cylindrical family supports three distinct actual edits.
A full cylindrical wall draft requires all four original quarter
wall face IDs, one fixed original cap, signed angle, angular tolerance,
and native sewing tolerance. The represented radius change is based
on height times tangent of the requested angle. The committed
represented geometry's actual radial slope angle must meet the
explicit tolerance. No exact transcendental angle arithmetic is
claimed. Actual rational quadratic circular sections with original
exact conic weights are joined by the linear native V law, producing
the genuine rational frustum. The original anchor cap is unchanged;
the opposite cap and neighboring wall supports regenerate. The true
positive volume is pi h (r0²+r0 r1+r1²)/3 with outward interval bounds.
Partial wall selection, invalid angle, collapsed or inexact native
radius geometry refuse.

Direct cap move selects one actual original planar cap ID (5 or 6)
and an exact native world-Z offset. The opposite original cap is
unchanged and the actual neighboring cylindrical side supports
are regenerated, preserving their exact circular XY coefficients
and stable original face/seam/vertex identities. Both caps and
lateral walls are independently sewn into a true closed cylinder,
with certified new volume. Crossed/infeasible cap locations and
unrelated faces refuse.

Hole removal is an explicit bounded topology repair of a previously
certified native coaxial annular through-cut. The caller supplies
the exact original target cylinder; the operation checks original
outer supports, original cap outer pcurves and arc identities,
drops the four inner wall faces and their original tool-only
twelve edges/eight vertices, and restores the two actual original
target disk caps. It sews the retained unchanged outer walls and
original caps, checks exact original geometry and closed topology,
and returns the genuine genus-zero cylinder after the genus-one
hole is removed. Wrong original target or unsupported geometry
must refuse; no arbitrary hole healing or reconstructed missing
source geometry is asserted.

All three native edits retain explicit source roles and stable
topological IDs for retained entities; regenerated or removed
geometry is distinguished from unchanged support geometry.
No general face draft on curved B-rep, generic freeform direct edit,
arbitrary hole healing, persistent revision history, or app
acceptance is claimed by this bounded native profile alone.

## Actual measured native acceptance

All three focused tests pass. Both draft outputs are genuine
closed 6F/12E/8V rational frusta with original anchored cap retained
verbatim, and the independently measured actual requested angles
agree at the represented binary64 values:

| Draft | Actual angle (degrees) | Radii mm | Certified volume interval mm³ |
|---|---:|---|---|
| Bottom anchor | 14.036243467926479 | [2,3] | [79.58701389094132,79.58701389094153] |
| Top anchor | -7.125016348901798 | [1.5,2] | [38.74630939427407,38.74630939427417] |

936 independent original native radial/height law evaluations give
maximum radial residual 8.881784197001252e-16 mm. Partial wall
selection and impossible collapsing draft refused.

Actual direct cap moves of +2 mm on upper cap and +0.5 mm on
lower cap regenerate original neighboring side geometry while
retaining the opposite cap and original semantic IDs. The certified
volume intervals are [62.83185307179582,62.83185307179592] and
[31.41592653589791,31.41592653589796] mm³. 88 actual original
neighbor stations give maximum height gap
4.440892098500626e-16 mm. Unrelated selected face and crossed cap
location refused.

The actual prior genus-one through-hole removes four inner wall
faces, twelve original tool edges, eight original tool vertices,
and restores both original target cap disks. The independent native
sew result is exactly equal to the actual original target cylinder,
genus zero and certified volume [113.09733552923247,113.09733552923265]
mm³. The source hole and target remain unchanged; an incorrect
original target refuses. All volume intervals contain the analytic
fixture values.
