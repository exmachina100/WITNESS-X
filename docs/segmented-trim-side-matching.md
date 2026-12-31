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
4. **Continuity.** The certified parent uses the existing exact strip
   composition and hard-constraint solver. Residuals are then measured on
   each *original* arc through its own map, with the existing gates:
   1e-8 mm, 0.1 degree, 1e-7 shape operator. A separate control-net bound
   (at most 1e-8 mm) covers the complete solved edge.

Angle and curvature conformity between stations rests on the solver's
algebraic seam constraints. Only the position bound is separately certified
over the whole edge.

Each segment keeps and reports its own requested order. A surface side has
one solve order, so the strictest request is solved and gated on the entire
side and reported as `solved_order`. No request is downgraded.

## Refusals

`SegmentCount` (2 to 8 admitted), `UnsupportedOrder`,
`InvalidArcOrInterval`, `MismatchedSupport`, `SegmentGap`, `ClosedSide`,
`DegenerateSegment` (below 1e-6 of the side), `TangentBreak`,
`CurvatureBreak`, `NotOneRationalArc`, plus every existing `TrimMatchError`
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
- The existing strip limits remain: composed degree at most 12, one
  constant UV offset per side, and that offset must stay in the support
  domain.

No app adapter, benchmark criterion, score or tolerance is changed, and no
general Class-A certification is claimed.
