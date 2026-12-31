# Segmented sides with one correspondence per segment

`match_certified_corresponded_sides` solves one patch whose edges may each
meet a chain of 1 to 8 original trim segments. Every segment has its own exact
fraction interval of the edge and its own monotone rational map onto its
original arc. The result is returned only if every original segment is proved
on its whole interval. `certify_corresponded_side` repeats the proof for an
existing surface without solving. Existing entry points are unchanged.

## Why it was needed

The uniform segmented route recombines its segments into one parent arc and
admits projective gauges only. The correspondence route takes one arc per
edge. For a curved trim stored as two arcs with different quadratic maps the
first reports a `BoundaryGap` of 0.33 mm and the second more than 1 mm. Sides
made of different curves had no route at all.

## Method

- Segments are not merged, so they may be different curves. Joints must be
  the same UV point, as before. Order, direction and breaks are the caller's;
  nothing is inferred, snapped or reordered.
- Intervals must start at 0, abut exactly and end at 1 (`SideCoverage`).
- Each map is composed into its arc. The exact strips are joined, and
  smoothness at a break is established only by exact inverse knot insertion.
  A side of order k needs k continuous derivatives there, both in the strip
  and in the solved surface along the edge, otherwise `JunctionContinuity`
  reports what is available.
- The existing whole-domain certifier proves each original segment on its own
  interval against its own arc under its own map. Gates stay 1e-8 mm,
  0.1 degree and 1e-7 per mm.
- The solver, normal guard, pair budget and degree limits are unchanged.

## Covered

Both ends of the R50 to R60 cylinder transition, on curved and on oblique
trims: C1 polynomial and C1 rational quadratic maps with different weights on
the two sides, restrictions of one weighted map, C2 cubic maps; G1/G1, G2/G1,
G1/G0 and G0/G1; different breaks on opposite edges; one segment opposite two;
a line joined to a tangent parabola; three partial spans of one stored arc on
a candidate without knots; neighbor knots inside segments and at, or one ulp
around, a junction; an offset native chart and one at 1e16. The lower side is
always traversed against its arcs.

Refused: C1 maps or a curvature jump under G2, a speed jump or a candidate
stored with a C0 junction under G1, gaps or overlaps of 1e-12 in coverage, a
break moved by 1e-6, swapped maps or arcs, a missing span, wrong direction or
side, a support differing by 1e-9 mm in one pole, and a defect in one segment,
which the error names.

## Independent evidence

The exact rational audit reads one record per original segment. Results:
[reference](evidence/corresponded-side-reference-v1.json) from the retained
[dumps](evidence/corresponded-side-dump-v1), 47 records at 65 points. These are
finite points; the whole-segment statement is the native proof.

## Limits

- One solve order per side. Segments may request different orders, but the
  strictest is solved and proved on all of them. A side cannot be G2 on one
  segment and only G1 on the next.
- One support and one transverse offset per side. Two adjacent faces with
  different surfaces are refused as `MismatchedSupport`.
- Junction smoothness is that of the homogeneous composition. Maps whose
  joined curve is smooth only after division by unequal denominators are
  refused.
- A solved patch can have reduced continuity in its interior at a junction
  line. Proofs are one-sided along the edges and do not cover patch corners.
- The network alignment admits 256 poles. Two degree 12 sides fit with one
  common break; more breaks need lower degrees.
- The free-rail bridge, which moves its side rails, is not extended. The
  two-ended patch here keeps all four boundaries locked.
- N-sided fans are not extended. Their halves take one arc with an affine
  correspondence, admit composed strips up to degree 6 only, while a quadratic
  map on a curved trim of a cylinder needs 12, and validate at stations. A
  certified fan needs a per-half map and interval, a whole-domain proof of
  halves and of the interior spokes, and a decision on that degree limit.
