# Automatic intersection seed discovery
Use the existing canonical exact positive-weight rational subdivision
(refine_surface_pair) and its original native parameter rectangles,
not an independently fitted mesh or a second broad phase. A separated
result is returned only when conservative enclosure screening establishes
separation. All other cases remain eligible for numerical local solving.

In each unresolved rectangle pair, try deterministic fixed-coordinate
gauge stations (midpoint, quarter and three-quarter) in each of the four
normalized native UV coordinates. Use the exact source surface jet
predictor/corrector, with correction trust bounds, finite residual,
column-normalized rank guard and independent face-normal crossing
angle. Admit a numerical seed only within the original candidate rectangle
plus small numerical margin and a position gap <=1e-8 mm (default seed
target 1e-10 mm). Default minimum acute crossing angle 0.1 degree avoids
many ambiguous tangent contacts. This is a conservative local numerical
criterion, not interval-certified tangency detection or proof of all roots.

Return both UVs, original world positions, oriented tangent, admissible
gauge, original source rectangles, actual gap and crossing angle, and
counts for proven broad-phase separation, seeded, attempted unresolved,
unvisited and initial-stage budget-exhausted pairs. Geometrically distinct
solutions in distinct parameter positions remain distinct. Duplicate
numerical seeds are coalesced only in normalized four-parameter space.
SeedSearchStatus::SeedsFound does not assert all branches were found;
Unresolved never implies separation. Budgets cap initial pairs,
subdivision nodes, corrector attempts and stored seeds. Sources immutable.

INT-SEED001: 40 analytic paraboloid/plane circles in differing native
domains and three world orientations, require found valid seeds in all
four quadrants and independently re-evaluate the original surfaces.
Report seed counts, candidate leaves/unresolved leaves, correction
attempts, max gap and min crossing angle with 3 warmups/10 trials.
Additional tests: tangent point stays unresolved, controls and budget
exhaustion, certified separation, and direct handoff to the native tracer.
Closed-loop continuation, automatic seed coverage certification, exact
continuous pcurves and topology remain open. No commercial parity claim.
