# J04 — crossed partial rectangular planar cap union

C35 admitted an exact fully shared cap, C36 an entire trim strictly
contained in a larger rectangular cap. C37 adds real positive-area
partial contact with **intersecting rectangular perimeters**, in
`shell_boolean::boolean_shells_regularized`. The independent strict
transverse API retains its refusal behavior.

- Verify both original affine coordinate-plane caps are complete
  native rectangular outlines, with exact support-pole identities and
  opposite outward orientation. Use the unchanged positive-weight
  original support halfspace/unique zero control boundary proof for all
  noncap surfaces. No unverified tangency is inferred.
- Sort exact original corner coordinate levels on the common plane.
  Reject distinct near-coincident levels rather than snapping. Classify
  each rectangular cell by the two exact original footprint intervals;
  exclude the actual shared positive-area interface. Each remaining
  cell is a new trim region on its operand's **exact original support**,
  not a newly built box or an approximation to a curved side.
- Split each original adjoining side pcurve at the actual coordinate
  levels on its shared cap-edge. Verify original side domain-edge
  endpoints exactly coincide with their source cap vertex identities
  in world space, with degree-one free parameter and two equal-weight
  boundary poles proving an affine trace. Preserve every other
  original side pcurve and all native supports/weights/knot vectors.
  Curved noncap side surfaces are admitted when their cap traces
  satisfy this proof.
- Pair planar vertices and elementary segment edges by exact grid
  index; qualify nonplanar source identifiers by operand. Generate
  output faces retaining original source face identity and orientation,
  with original side UV regions changed only by the cap arc partition.
  Existing native ring-aware manifold sewing validates directed edge
  incidence, vertex links and whole paired edge lift. It is not merely
  a set of visual patches. Validate output volume conservation.
- Original inputs remain immutable. Lower-dimensional contact is
  not converted into a solid; nonrectangular crossing trim, arbitrary
  tilted/common curved surfaces, near-coincident levels and nonaffine
  side cap-traces remain outside this profile. Coplanar partition-cell
  seams are retained deliberately; no unsupported coplanar merger.

Rust 1.101.0 baseline runtime red was observed on asymmetric crossed
rectangular caps: C36 returned typed Unresolved face contact rather
than a solid. The new tests include asymmetric box caps and an
actual quadratic-sheared prism with genuinely curved noncap original
surfaces, both operand orders; reference volumes and sheared-prism
arc-length area are independently analytic. They verify original
support/face identity, split side UV edges, real cap remainder
partitions, Euler/manifold, paired lift, and exact immutable source
snapshots. Existing C35/C36 positive tests are retained; their
now-supported cross-perimeter cases change from regularized refusal
to measured positive output with the original strict refusal still
tested. Unsupported circular perimeter crossing, zero-area edge
contact and disjoint fallback are checked separately.

Independent same-input OCCT comparison reconstructs the two actual
original rational NURBS supports and trims, then invokes Fuse; it
never receives the native output geometry. This is separate from the
prior matched contained-boss comparison and STEP readback. Frozen
benchmark criteria and tolerance budgets remain unchanged. No arbitrary
general shared-face overlap/Parasolid parity or embedding claim.

## Verified local evidence

Pinned Rust 1.101.0 runtime: **8/8** (3 new, 5 prior contact regressions),
strict targeted Clippy and rustfmt, including the actual-output example,
passed. Both asymmetric planar-box and genuine quadratic-sheared
prism variants (both operand orders) produce an orientable closed
16F/36E/22V shell, Euler 2, genus zero. Flat native mass properties
V=26.400000000000034 mm³, A=69.20000000000006 mm²; curved native
V=21.90000000000002 mm³, A=62.38092874242375 mm². Both independently
analytic volume/area agreements are within 1e-8 in their units.
Maximum whole paired lift 2.584784220e-10 mm, no refit or original
support mutation.

Actual measured native output versus independently reconstructed original
NURBS OCCT 7.8.1.1 Fuse: **4/4** valid single solids. Max volume gap
3.197442311e-14 mm³, area gap 1.421085472e-13 mm², centroid gap
1.838584303e-15 mm. No OCCT native-output import, no simple box-only
solver substitution. Reproduce with:

```sh
cargo +1.101.0 run --example wx_crossed_shell_contacts > crossed-cases.json
python tools/occt_crossed_shell_contacts.py crossed-cases.json crossed-report.json
```

Measured local outputs: [original native operands and results](evidence/j04-crossed-shell-contact-native-v1.json),
[independent OCCT report](evidence/j04-crossed-shell-contact-occt-v1.json).
The independent general-shell workflow adds these separate runtime and
reference steps, preserving all previous original and contained-contact
cases, thresholds and artifact paths. The exact source workflow checks
must still pass before integration.
