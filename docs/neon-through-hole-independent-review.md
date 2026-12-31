# Neon cylindrical through-hole STEP admission: independent source review

Reviewed exact `10f9dcf587c4489e42aa05891ee028f272384825` direct child
(+1/-0) of `5ccba66308831365f8fd596c3cb815cf15f524b8`. Exact candidate
OCCT cylindrical through-hole plate verification run 53019536544 and
Geometry evidence run 53019536399 both completed success. Changed files
only `src/step/external_analytic.rs` (+102/-7),
`tests/step_external_cyl_holed_plate.rs` (+54/-8), and the existing
through-hole workflow (+1 branch registration). No public signature,
other family, tolerance, benchmark criteria or production changes.
Source-only independent review; no candidate build or runtime execution.

## Prior compounded original-source boundary counterexample

Prior independent execution established acceptance of an original top
circle with maximum report 9.5e-7 mm, despite actual opposite-side
original-to-canonical distance 1.35e-6 mm. This exact successor adds
`compounded_original_to_canonical_adversary_is_rejected` to the existing
test generator. In the local chart:

* Bottom center 0, canonical radius R.
* Original cylinder center +0.4e-6 mm; original top circle center +0.8e-6 mm.
* Top circle radius R-0.55e-6 mm. Seam +X: top seam difference +0.25e-6.
* Original per-cap relative-axis-plus-radius gap 0.95e-6 mm and center
  separation 0.8e-6 mm both pass their separate original thresholds.
* At opposite side -X: x_top=0.8e-6-(R-0.55e-6)=-R+1.35e-6 mm.
  Gap to canonical circle is exactly 1.35e-6 mm, above unchanged 1e-6.
* New combined original-to-canonical top-circle bound adds 0.8e-6 center,
  0.55e-6 radius and zero tilt = 1.35e-6. New cap-to-cap bound independently
  rejects that discrepancy. New canonical seam reconstruction checks
  combined Euclidean endpoints. Canonical cylinder proof takes maximum
  endpoint perpendicular axis displacement plus physical tilt lever,
  sufficient for the bounded parallel cylinder profile's radial mismatch.
  No new tolerance or weaker admission rule.
* Outer polygon matching now requires one unique cyclic shift of the
  reversed bottom traversal against top CCW, and existence of an actual
  shared edge joining each paired vertex. Prior many-to-one proximity
  matching is replaced. This is necessary correspondence, not proof of
  every conceivable outer wall embedding or complete Euclidean tolerance.
  Direction/vertex links and earlier guards remain intact.

Candidate CI confirms the new regression and actual retained workflows
are green; prior red supplied from independent earlier replay, not rerun
by this review.

## Two concrete unexecuted adversaries: original-source disjointness

**Source-derived mathematical concern, not reproduced runtime failure.**
At end of `admit_planar_cyl_holed_prism` the strict source hole containment
and pairwise disjointness loop uses the canonical `holes` vector,
which retains only bottom-projected center and original cylinder radius.
It does not check mutual intersections among the original cylinders,
nor among the original top/bottom cap circle pairs. A per-hole displacement
bound does not ensure pairwise separation because two errors can add.
The existing generator accepts cylinder center offset, top center offset
and radius delta, so a direct minimal test is possible without new suite
or other geometry machinery.

### A — primary, order-invariant original cylinder cylinder overlap

Use existing `tests/step_external_cyl_holed_plate.rs` generator:
`CylHoleSpec::valid`, `CylHoledPlateOpts::valid`, and
`build_cyl_holed_plate_step`, then parse and call
`external_analytic_solid(id)`. Same identity or existing tilted frame,
100 by60 mm rectangular cap, thickness20 mm, AP242 mm, seam azimuth 0,
two R=12 mm holes, centers [30,30] and [54.0000012,30]. Set
`first.cyl_center_dx=+0.8e-6`, `second.cyl_center_dx=-0.8e-6`;
all other fields default, including original top and bottom centers,
radius and seam geometry. Canonical center separation is 24.0000012 mm,
which is >24+1e-6 and passes the current canonical pair guard.
Original cylinder axis separation then equals
24.0000012-0.0000008-0.0000008 = 23.9999996 mm. Two radius12 original
cylinders overlap by 0.4e-6 mm, and the cylindrical supports intersect
along two generator lines throughout the height. Each individual
original/canonical axis distance and cap-to-cylinder mismatch is only
0.8e-6 mm; canonical cap positions and seam unchanged. Original top and
bottom circles are identical, so this example is independent of which
cap defines the canonical frame. Exact near-contact overlap is not
prevented by the newly combined per-hole guard. Whether the full parser
or another downstream native gate catches this is **unexecuted and
unknown**. The native API must refuse if actual source topology is
required; it must not report original-source validity while only
validating the separated canonical replacement.

### B — original top cap circle overlap

Same specimen, unchanged cylinder centers, set
`first.top_center_dx=+0.8e-6`, `second.top_center_dx=-0.8e-6`,
radii unchanged and seam +X. Each original top-canonical cap center,
cap-to-cap, and seam displacement is <=0.8e-6; tilt zero. Original top
circle separation is again 23.9999996 mm, hence the two source loops
overlap by 0.4e-6. Bottom canonical circles retain separation24.0000012.
If the top physical cap is chosen as the canonical anchor instead, the
existing canonical guard should reject; A is the stronger order-invariant
case. Existing individual cap traversal and planar pcurve checks do not
explicitly prove mutual source loop disjointness. This is likewise
unexecuted.

Proposed next test-first scope: run A then B on exact candidate and
preserve actual output including typed refusal if a different guard
already catches either. If actually accepted, add original-source pairwise
strict separation on both caps and original cylinder axes/physical span
using conservative geometric bounds with the **same** 1e-6 policy.
For parallel axes this can be exact physical minimum radial separation;
for tilt, prove entire finite-height clearance or refuse. Also consider
original-source hole-to-polygon disjointness by comparable margin, not
just canonical replacement. Keep actual source disjointness separate from
a tolerance allowance for original-to-canonical residual. Do not simply
inflate canonical clearances globally: positive configurations supported
by source proof should remain supported.

## Readiness and scope

The prior actual compounded-circle red is directly addressed by source
and its named regression is green in the exact candidate workflow.
The additional original-source pairwise topology concern is mathematically
specific but remains unexecuted; do not classify it as a reproduced
acceptance failure. Hold any broader original-source topology claim until
runtime A/B verification and actual combined gates. No change to Neon
branch, integration, application pin, active assignment or formal score.
