# PHOTON-020 proposal — visibility of the light leg of a highlight

Base: actual integration add3ab0ba40555df839555e83ee6a5e0e033bb63
(tree 83f370c44544e248f8389d422c8c008de300a25d). PHOTON-019 is an
existing disposable consumer of four protected native inverse profiles.
P02 computes reciprocal ray-to-finite-bar closest correspondence;
PHOTON-007–009 prove primary camera-ray visibility for bounded graph
charts; neither proves the path from the selected material point to the
light is unobstructed. An apparent good optical residual can be dark
behind an opaque surrounding panel. This slice adds a separate opt-in
native light-path audit; no existing solver, acceptance tolerance,
score, UI, adapter pin or benchmark criteria changes.

## Bounded mathematical profile

All supplied potentially relevant surfaces must be single-span,
positive constant-weight polynomial Bezier graphs in canonical world XY,
unit native UV domain, degree 1..12, with exact separable affine
projection proved on every original stored XY pole via error-free
adjacent differences. A full rectangular outer ring is required; zero
or one exact original four-arc quadratic rational circle at native
center (.5,.5), radius .25, is admitted. Circle homogeneous implicit
coefficients must all be exactly zero, four distinct cardinal endpoints
in cyclic order and control hulls confined to corresponding quadrants.
No sampled geometry, tessellation, generic trim or unsupported graph
fallback. Whole-circle membership is the sign of its implicit polynomial
on a directed UV box; near trim edges or ambiguous signs refuse.

For the selected native UV, P is defined by the original stored surface
(evaluated as outward interval tensor de Casteljau, not a rounded
point promoted to exact). The endpoint L is an explicitly specified
finite binary64 world emitter point, e.g. desired bar fraction or the
existing closest bar correspondence. The segment is P+t(L-P), t in
[0,1]. For every supplied support, inverse exact affine XY provides a
directed UV interval for each segment subinterval, and interval
Bernstein height evaluation bounds F(t)=z_graph(u(t),v(t))−z_ray(t).
No-intersection certificate: complete conservative subdivision covers
every segment parameter, excluding by XY bounds, strict sign of F, or
whole certified inactive trim aperture. To report an actual blocking
support or skipped aperture root, require strictly opposite directed
endpoint signs inside support projection, and refine a surviving
bracket. Strict slope dominance bounds the derivative of F and proves
at most one root; do not pick an approximate contact as a root.
Both children of every non-excluded interval must be proved or the
result is unresolved. Root bracket physical width <= existing
1e-7 mm ray-gap bound, strictly inside the open light segment; split
budget/depth and nonfinite arithmetic fail closed. The source's true
t=0 self-contact is excluded **only** by proving strict height-rate
dominance over the complete projected graph; no arbitrary epsilon skip.
Any other possible endpoint contact, coincident support, grazing,
unclassified trim or unsupported support refuses.

The separate new primary+secondary audit checks both actual desired
and closest finite-bar emitter points per original/candidate native
sample; correspondence remains geometric, not radiance or calibrated
finite-area illumination. A bounded shadow-safe opt-in G2 document may
reuse PHOTON-015 preview/commit with both legs revalidated before native
commit; existing G2/G3 and PHOTON-019 APIs remain unchanged. Every
original/candidate physical view and visible source retains its own
original optical acceptance, no-sacrifice, hardpoint, seam,
visibility, material drift and revision-safe replay constraints.
A blocker or unresolved leg must produce typed diagnostics and no
edit; no claim for omitted scene geometry, reflection bounces,
arbitrary charts, camera/renderer parity or general industrial surfacing.

## Acceptance (test first; compilation deliberately pending shared slot)

- Analytic mirror P=(0,0,0), camera C=(-2,0,2), light bar centered
  L=(2,0,2), y extent ±1. Primary ray hits mirror while a separate
  z=1 native plate x∈[.5,1.5], y∈[-.5,.5] blocks only the light leg
  at t=.5, native UV(.5,.5); reciprocal mirror residual zero is
  insufficient. Independent exact Fraction geometry derives hit.
- The same original actual exact rational circular aperture removes
  the blocker; distinguish actual bracketed support root from no root.
  A plate beyond emitter has no blocking contact. Signed offsets
  from actual aperture edge at u=.75 by 1e-10, and exact on-boundary
  refusal. Unsupported approximate conic, grazing/self-contact,
  other source endpoint coincidence and nonfinite requests fail closed.
- A real native source move changes clear aperture path into blocked
  material path; original/candidate audit must reject the latter.
  New G2 wrapper must replay existing exact actual native source/candidate
  and preserve every existing optical and geometric acceptance;
  stale/foreign/fabricated proposal, rollback/undo/redo, blockers and
  unsupported input refuse atomically. G3/general world frame extension
  only after separately verified scope. No artificial score increase.
- Supplemental independent Python exact rational fixture; pinned Rust
  red then green, strict Clippy/fmt and original Photon suite before
  isolated CI. Source-only preparation is not runtime verification.

## Source-only preparation checkpoint

The additive `photon::certify_light_segment` and `audit_light_paths`
return conservative full-path visibility evidence for the admitted
canonical graph profile. `PhotonShadowSafeG2Document` nests the existing
native G2 transaction rather than introducing a second solver. Its
immutable extra studio occluders participate in the full scene's primary
and both light-leg audits but never join the editable seam graph.
Primary source/UV must equal the solver-only selection. Full scene
original and candidate audits must both be clear; a material root
reports actual source and directed segment/UV/world boxes. Proposal
commit rechecks both scene audits and delegates native identity/revision,
exact geometry replay and mutation to the original document. Source
supports must all qualify; no absent-geometry visibility claim.

The actual G2 test uses two original physically different calibrated
views with source-material samples and adds a genuinely off-primary
separate native studio blocker. Native test-first specification and tests
are staged in their original commits; red and green Rust execution **not
run** during the shared-build queue. Supplemental exact Fraction
reference executed independently. No runtime acceptance, CI, promotion
or benchmark score claim yet.
