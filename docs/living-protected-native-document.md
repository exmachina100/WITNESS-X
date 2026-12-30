# LIVING research — persistent protected native design handles

Owner-approved X1 Living Geometry: coupled surfaces respond to a user
handle while package geometry stays protected. This research candidate
adds a reusable workflow layer over the existing fixed-weight sparse
native spline solver rather than introducing a competing surface solver.

`LivingDocument::new` requires one connected admitted full-boundary
rational spline graph with G2/G3 seam order and explicit per-support
projected-normal directions. Callers give stable named handle IDs
(point, native UV), protected package hardpoints and a maximum whole
support motion budget in mm. Along-edge interior knot multiplicity must
admit the declared geometric order, so reversing a C1 quadratic chart
cannot compare incompatible one-sided second derivatives at a knot. Construction checks the original geometry
instead of silently correcting a broken baseline. Every graph edge
not referenced by an admitted seam is an exterior edge; its exact
original rational control poles are locked automatically. Duplicate
boundary pole locks are coalesced. Package target positions are captured
once from the original surface and retained for all revisions.

`begin_drag(handle_id)` prepares the existing sparse factorization
with the fixed exterior and package constraints plus the chosen handle.
Only the handle target changes during preview frames. Proposed native
surfaces are not committed while dragging. Independent diagnostics
report actual original package and exterior-pole residuals, target
residual, each support's whole displacement upper bound (fixed positive
weights imply the bound by maximum original pole displacement), and
sampled original-to-candidate moving seam position, world normal angle,
shape-operator and curvature-gradient gaps through the declared order.
The existing solver checks exact hard coefficient constraints,
evaluated seam derivatives and projected-normal certificate on all
admitted cells; the extra 33 normalized stations per seam are a
separate observed pointwise diagnostic, not a new global theorem.
Hardpoint/position tolerance remains 1e-8 mm; normal angle 0.1°,
shape/gradient diagnostic guard 1e-7 respective inverse units for this
research profile. No benchmark criteria are modified.

Commit uses the existing native document's independently resolved
proposal check, document ID and monotonic revision guard. Undo restores
the prior exact native support network without snapping package targets
forward. Nonfinite/out-of-domain unknown handles, incompatible edits,
budget excess, projected-normal failure, stale and foreign proposals
are explicit refusals. We do not claim interactive frames per second,
arbitrary trims/constraints, arbitrary surface topology or commercial
Class-A fairness; this is an actual connected native workflow
prototype, not proof of X1 completion.

## Actual pinned native evidence
Rust 1.101.0 red-first E0432 confirmed the missing wrapper. First
prototype correctly refused curvature mismatch at reversed quadratic
along-direction C1 internal knots: standalone actual world-jet
inspection gave shape-operator differences .001776/.002739 per mm
from opposite one-sided second derivatives. The solution was to require
the requested continuity at all internal along knots, not skip samples
or relax tolerances. A separate adverse test verifies explicit refusal.
The valid fixture uses distinct transverse degrees and native domains,
nonuniform cubic C2 along-direction knots and nonunit weights, two
reversed connected rational panels. Three new native tests passed.
Named +3/+6 mm preview targets move both panels while retaining original
exterior and package locks; +6 frame has exact target residual 0,
package gap 3.553029902409674e-15 mm, exterior pole gap
3.1776437161565096e-14 mm, 33 seam stations max position
3.1776437161565096e-14 mm, angle1.0925478068058576e-14°,
shape-operator gap4.1960081080728636e-17/mm. Sampled seam motion
6.098801169448474 mm, both entire-support pole displacement upper
bounds 7.2465397118572685 and 7.0865037179156625 mm, under 30 mm
caller budget. Native bases and weights unchanged; actual original
hardpoint and all exterior poles independently checked. Cached factor
reuse, revision-safe commit, stale/foreign rejection, exact undo,
package conflict and overshoot refusal verified. No latency or global
Class-A guarantee.
