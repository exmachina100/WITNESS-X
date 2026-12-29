# Joint N-sided mixed boundary continuity

The existing corner-fan geometry creates a native quadrilateral patch at
each input corner; every original edge is split at its native midpoint.
Patch i VMin represents its first half (start -> midpoint); patch i+1
UMin represents the second half (end -> midpoint). The new
`match_corner_fan_neighbors` accepts per-original-edge G0/G1/G2 and
explicit native neighbor correspondence for each half. Both halves must
request the same order; independent source native intervals, reversal,
transverse scale/acceleration and shear are supported under the canonical
network's existing admission. `FanEdgeMatch::from_single_neighbor`
splits one original native neighboring interval at its affine midpoint.
Each internal spoke can also request G0, G1 or G2 independently.

This first profile admits 3–8 projected-straight native corner-fan patches
whose candidate and restricted source supports are single-span unit-weight
polynomial degree <=6. It elevates the candidate axes and source along-edge
axes to a shared Bezier degree (at least five) exactly, preserving native
domains. All source support control poles, all original candidate outer
boundary control rows and the original fan center are locked in **one**
canonical sparse SplineNetwork solve. Internal spoke maps use the existing
projected affine-shear admission. There is no per-patch smoothing fallback,
no source modification, no resampling of an accepted curve, and no automatic
downgrade of requested continuity if an extraordinary corner is infeasible.

Before the solve, actual native source-space position gaps are checked
against each locked candidate half. After solve, every external half
independently reports maximum G0 position residual (1e-8 mm), G1 normal
angle (0.1 deg) or G2 shape-operator gap (1e-7) as requested, evaluated
against the original neighbor rather than the restricted/elevated copy.
Each spoke reports its selected order and corresponding geometric checks.
All outer row positions, center position and locked source pole movement
are checked; every final candidate patch must pass the conservative
projected-normal certificate. Refusals retain actual measured preflight
position mismatch or native residuals where available. Solver infeasibility
reports the actual NetworkError rather than asserting a fabricated numeric
continuity residual.

This increment does not establish arbitrary nonlinear transverse maps,
rational/multi-span fan admission, arbitrary trimmed external source edges,
arbitrary extraordinary vertex feasibility, global Class-A fairness or
competitive parity.

## Fixed-pole elimination

The initial joint solve encountered an ill-conditioned sparse factorization
when all source and perimeter poles were also represented as constraint rows.
The canonical SplineNetwork now has a bounded internal fixed-pole projection
path: substitute known pole coordinates into its existing seam coefficient
rows, solve the unchanged minimum-displacement objective over the free
variables, reconstruct the locked poles exactly, audit every full original
coefficient row at the existing 1e-8 normalized residual threshold, and use
the ordinary candidate validator. Fully fixed inconsistent equations and
conflicting duplicate lock requests are explicit failures. No independent
geometry solver, rank-tolerance relaxation or sequential face solve is used.

## Focused local evidence

Test-first missing-API E0432 observed. Initial optimized N-sided probe
reproduced existing sparse ill-conditioning with a compatible four-sided
case (input boundary gap 8.19e-15 mm); the fixed-pole projection removed
that redundant system and all final targeted acceptance cases passed.
Four focused integration tests cover twelve genuine 3–6-sided mixed-order
solves, both native source orientations, variable domains, immutable source
supports, a single fixed face split over both halves, mixed-order spokes,
and explicit duplicate, mismatched boundary and incompatible extraordinary
G2 refusals. Two private canonical tests verify reduced projection agrees
with ordinary projection, exact fixed coordinates, all-fixed consistent
and inconsistent seam rows, and conflicting duplicate locks. Optimized
four-test batch took 0.33 seconds on the local shared runner, not a matched
competitive timing. Full integrated CI remains mandatory.
