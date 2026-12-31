# Bounded two-cap extrusion point-containment proof (source-only candidate)

The legacy point predicate first proves an outside support hull, then tries
its exact whole axis-aligned rectangular-box shortcut, then compares its
fixed-order solid-angle estimates. A returned answer is unchanged. Only
an exhausted solid-angle estimate (`None`) reaches this bounded successor;
the whole rectangular-box path, existing errors, and all Boolean
classification/sewing/volume/coverage gates retain their current outcomes.

## Admission and proof

The candidate is deliberately confined to a sewn original shell with exactly
two opposite horizontal axis-aligned affine cap charts, and vertical linear
extrusion walls whose original other direction is a single-cell degree-one
or degree-two positive rational Bezier curve. The stored projected poles
and weights agree identically in both longitudinal rows; no near-extrusion
fit. The walls must have original four straight parameter arcs, with opposite
cap-attached edge identities spanning the exact transverse endpoints and
strictly ordered longitudinal ranges. Directed interval lift of both
endpoints of each original cap-edge pcurve bounds the entire actual
affine longitudinal height within the unchanged seam tolerance; the
other two edges stay at the distinct transverse endpoints. Every cap
edge identity is accounted for once.
All recorded paired seam bounds must remain within the caller's original
physical tolerance. A query lies strictly between the oriented cap planes
and away from their height tolerance bands. Blind pockets, sloped or
curved multi-direction surfaces, multiple cap planes, unmatched identities,
unsupported charts and uncertain geometric data decline.

For each wall the projection of the complete original support on XY is its
original rational profile. For each cap, its affine chart maps every
original rational Bezier outer and hole trim to XY. Work in relative
homogeneous coordinates H=(w(x-qx),w(y-qy),w), with outward intervals for
all stored-source arithmetic. If every control lies beyond the same
side of the caller's closed tolerance square, positivity of rational
Bernstein weights proves the entire curve and its endpoint chord lie
in that halfspace. Otherwise exact half-parameter de Casteljau subdivision
with directed intervals is attempted, subject to finite depth and total
work budgets. Every wall projection must be excluded, including the
untrimmed support, a conservative condition. Every cap trim is proved
away from the query; every resulting chord is homotopic to its actual
original subarc outside the query neighbourhood. No curve replacement is
stored or used in a Boolean arrangement.

Compute parity of these certified chords in a finite set of invertible
planar ray directions. Endpoint signs and crossing determinants require
strict outward sign proof; any ambiguous direction declines. Since all
weights are positive, homogeneous determinant signs are the Cartesian
signs. Both cap inclusion parities (outer minus holes) must agree. The
only possible transverse upward ray crossing is the upper outward cap;
there is no wall crossing or boundary ambiguity. This proves local
point winding 0 or 1 within the existing closed-shell material semantics,
not generic embedding or a proof of global SSI completeness. An ambiguous
query, exhausted subdivision/winding budget or disagreement remains `None`.
No caller tolerance, source geometry, existing success, score or public
API changes. This is a point-classification proof, separate from signed UV
support equivalence, plane-round section construction, scale-specific
paired lifts, or general rolling-envelope sewing/SSI.

## Independently constructed synthetic cases

A 100×80×25 mm box and an axis cylinder radius 10, center (50,40),
from z=-5 to 35, form a true through-bore. Source-only test-first parent
asserts original material and void queries at x=60±1/1024, y=40+1/1024,
z=12.5, plus deep interior/void queries. The candidate tests its precise
profile directly and refuses on the actual bore wall, inside the same
world tolerance strip, near the cap, and on a torus-rim body outside its
profile. The original shell is immutable. No external app input copied.

The exact first test-only predecessor refused the near-material query with
`None`, actual native stock 10F/24E/16V genus 1. The first attempted
profile also refused because two actual original side trims have one ULP
of longitudinal endpoint difference (0.75 versus 0.7499999999999999);
the old exact rectangle guard declined them, although their whole lift
was within the original tolerance. The successor uses the directed
original-height proof above, not a rectangle replacement or endpoint snap.

Next executed gate: first run the staged test-only predecessor (record actual
red/green; do not assume refusal). Then fresh pinned Rust1.101 candidate
native tests, original exact Boolean/compound/classification and frozen
regressions, and independent exact containment checks. Add genuinely
separated nested cylinder near bore wall on material side / void side
(two independently chosen synthetic radii/positions, minimum clearance
strictly beyond tolerance), all Difference/Union/Intersection and operand
orders, before/after proportional scales, immutable source faces, actual
closed shell/cavity orientation, exact topology, analytic and independently
read actual OCCT volume/area/centroid and unchanged whole-seam targets. If
prior SSI itself refuses before point classification, retain that refusal
and use direct point tests to isolate the only new claim. Do not infer the
original app raw random-body refusal is solved until rerun on the original
private app site with exact source. The profile does not cover oblique
extrusion with arbitrary trims. The first predecessor and first attempted profile were actually red;
fresh successor tests and retained gates are still mandatory.
