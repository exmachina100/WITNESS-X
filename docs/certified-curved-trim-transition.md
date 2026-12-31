# G1 and G2 across curved trims on rational neighbors

## Result

A single patch can join faces that are cut along curved, non-isoparametric
trims on rational curved supports, with G0, G1 or G2 chosen per edge, and is
returned only with a whole-edge proof on the original arcs and supports.

Two parts, stated separately:

- **Already present, now evidenced.** With the affine arc correspondence,
  `match_certified_trimmed_neighbors` already solved and proved G1/G1, G2/G1
  and G0 mixes between two curved cylinder ends. No test covered it.
- **New.** `TrimCorrespondence`, `match_certified_corresponded_trims` and
  `certify_corresponded_continuity` accept an explicit nonuniform map from
  edge fraction to arc fraction, separately per edge. The affine entry point
  refuses such inputs with a `BoundaryGap` of more than 1 mm.

The map is a rational Bernstein function of degree at most 6 with fixed ends
and strictly increasing ordinates, which proves strict monotonicity. It is
composed into the selected pcurve for the existing strip and solver. The
existing certifier composes it again, in outward interval arithmetic, with
the original arc. There is no second solver or certifier, no inference and
no fitting. Gates stay 1e-8 mm, 0.1 degree and 1e-7 per mm.

## Fixture

Coaxial rational cylinders of radius 50 and 60 mm, each cut by a curved trim
(or an oblique one), joined by a quintic transition whose lower end has the
radius 50 two-jet and whose upper end has the radius 60 one-jet. All expected
values come from closed-form homogeneous algebra inside the test. The
candidate has the correct four boundaries and wrong interior rows, with
tangent planes off by a sine above 0.02.

Covered: G1/G1, G2/G1, G1/G0, G0/G1; four trimmed neighbors at G2, G1, G0 and
G0 in one solve; different maps at the two ends; a reversed arc in every
case; neighbors with their own unequal rational knots; unchanged neighbors
and bit-exact corners.

G2 is claimed only at the lower end, where the curvature is compatible. At
the upper end it is not, and the G2 request is refused by the solve and
separately by the proof.

## Independent evidence

`tools/curved_trim_transition_reference.py` reads an exact binary64 dump and
evaluates the solved edge and the original support in exact rational
arithmetic, with no kernel code. Results:
[curved-trim-transition-reference-v1.json](evidence/curved-trim-transition-reference-v1.json).
These are finite points. The whole-edge statement is the native proof.

## What a proof covers

Each bound is a one-sided statement along one selected edge, ends included.
It is not a claim about the whole neighborhood of a corner. A test shows two
proved edges meeting where their neighbors stand at right angles.

G1 also says nothing about fairness. One accepted G1 end of the projective
fixture has a curvature difference near 20 per mm, caused by strongly
different end weights.

## Refused

Incompatible G2; a locked side edge that leaves the tangent plane; a radius
wrong by 1e-6 mm; a map wrong by a few 1e-9 of the arc; wrong direction,
side or folded chart; maps that are not proved monotone.

## Limits

- The map is supplied by the caller. It is not discovered.
- A quadratic map on a quadratic trim of a (2,1) support composes to degree
  12 by 5. That exceeds the existing normal guard's per-cell pair budget by
  under one percent, so the solve refuses it. The certifier alone proves it.
- The candidate must carry a denominator proportional to the composed
  strip's. A redundant common weight factor is refused as `Unsupported`.
- The conservative projected-normal guard can refuse regular candidates when
  the two end maps differ strongly.
- One arc per edge. Maps are not available for segmented sides, fans, bridges
  or N-sided fills.
