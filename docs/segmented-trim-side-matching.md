# Segmented trimmed side matching

One logical candidate edge can now meet an ordered chain of original trim
segments with G0, G1 or G2, through the additive API
`boundary::match_segmented_neighbors`. Before this change every trim match
assumed that one arc spans one whole candidate edge, so two contiguous
halves of a 100 mm side were refused as `BoundaryGap { gap_mm: 50.0 }`.
The single-arc entry points keep their signatures, behavior and errors,
including that refusal.

## What is proved, and how

1. **Topology.** All segments use the identical native support surface
   (value equality). Consecutive endpoints must be the same UV point, or
   the same native parameter of the same original arc. There is no gap
   tolerance. Order and direction come from the caller and are never
   inferred: a wrong order or `reverse` flag is a measured `SegmentGap`.
2. **Parameterization.** Homogeneous C1 at each joint determines, in closed
   form, each segment's relative parameter length and its positive
   projective gauge `t = c y / (1 - y + c y)`. The resulting side-to-native
   maps are strictly monotone because every factor is positive. No break
   is taken from the candidate or from sampling.
3. **One parent arc.** The recovered single rational Bezier parent is split
   again at the breaks and compared, control net to control net, with every
   original segment. The bound (1e-12 in domain-normalized UV, and 1e-8 mm
   after lifting) holds over whole segments. No least-squares fit exists in
   this path. The parent only drives the solver.
4. **Solve.** The certified parent uses the existing exact strip
   composition and hard-constraint solver. Station residuals on each
   *original* arc keep their existing gates: 1e-8 mm, 0.1 degree, 1e-7 shape
   operator.
5. **Whole-segment proof.** Acceptance finally requires the outward bounds in
   the next section. Steps 1 to 4 cannot accept a side by themselves.

## Whole-segment proof on the originals

The first version (`8aee8f39`) bounded surface-to-parent and
parent-to-original positions separately, each by 1e-8 mm, and checked G1/G2
on originals only at stations. That was insufficient. A regression test
reproduces an accepted side with a total gap of 1.00008e-8 mm whose stations
all read below 1e-8 mm.

`segmented_proof` compares the solved surface directly with each original
arc on its original support. The parent, auxiliary strip, solver residuals
and stations are not inputs.

- The difference between the edge and a local chart of the original support
  is formed as homogeneous Bernstein polynomials, including its transverse
  and second-order terms. Cancellation happens in the coefficients.
- Unit normal and world shape operator differences follow from the mean
  value theorem, using interval forward differentiation.
- Subintervals are refined adaptively. Every support cell that the original
  arc can touch is checked, on both sides of a knot crossing. An arc lying on
  a knot line uses the selected edge's retained-side limit, including at its
  endpoints. This is not a certificate of all face-neighborhood derivatives
  at a trim corner where material also approaches through another knot cell.
- The retained side comes from the signed area of the trim ring, enclosed
  outward, not from the caller or a midpoint. The supplied offset must be
  proved to enter that side along the whole arc, or the result is
  `TransverseSide`.
- A cell the arc only touches, at an end or a graze, is also certified
  unless the face's outer control hull stays out of it. For a knot-coincident
  arc the selected-edge one-sided convention above takes precedence.
- Segment intervals on the native edge must be strictly increasing and
  cover the edge without omission. A break lost to rounding is refused as
  `DegenerateSegment`. Rounded native break parameters are diagnostic only:
  the proof intersects exact stored normalized side fractions with candidate
  knot spans and uses outward relative-offset evaluation. A rounded break
  must not silently establish a different piecewise correspondence. If a
  positive-width span intersection cannot be distinguished from contact,
  the proof refuses. Seam charts outside the solver's ranges are refused.
- Every operation is rounded outward. Overflow and invalid operations become
  the whole line, which no gate accepts.

The single position bound covers the complete original-to-surface distance,
so no budgets are added. Bounds are in `SegmentMatchReport::proved` and
always use the side's solve order. `certify_segmented_continuity` repeats the
proof for an existing surface without solving. If the proof does not close,
the result is `ContinuityNotProved` with the refusing bound. That means
unproved, not necessarily wrong.

After moving to the candidate's projective gauge, parent weights, segment
fractions, and the directed parent bound are all validated again.

Reported bounds are upper bounds and can be loose. Near a support knot they
include short extensions of the neighboring cell, so values just under a
gate there do not indicate a real residual of that size.

Each segment keeps and reports its own requested order. A surface side has
one solve order, so the strictest request is solved and gated on the entire
side and reported as `solved_order`. No request is downgraded.

## Refusals

`SegmentCount` (2 to 8 admitted), `UnsupportedOrder`,
`InvalidArcOrInterval`, `MismatchedSupport`, `SegmentGap`, `ClosedSide`,
`DegenerateSegment` (below 1e-6 of the side), `TangentBreak`,
`CurvatureBreak`, `NotOneRationalArc`, `DegenerateGauge`,
`ContinuityNotProved`, plus every existing `TrimMatchError`
such as `BoundaryGap` and `TransverseSide`.

## Not supported

- Sides with corners, or smooth sides built from different curves, even
  where only G0 is requested.
- One side spanning different support surfaces, even if they are
  geometrically coincident.
- Closed sides, G3, and segmented sides in the N-sided fan or the
  free-rail ruled bridge.
- A candidate edge whose speed differs from the parent by more than a
  projective gauge. It is refused, not refitted.
- Near-singular supports and very small features can be refused at G2 because
  roundoff in curvature, not the geometry, exceeds the gate.
- The legacy single-arc trim match, native edges, fans and bridges keep their
  existing station checks. The additive [certified single-arc entry points](certified-single-arc-trim-matching.md)
  reuse this proof.
- The existing strip limits remain: composed degree at most 12, one
  constant UV offset per side, and that offset must stay in the support
  domain.

No app adapter, benchmark criterion, score or tolerance is changed, and no
general Class-A certification is claimed.
