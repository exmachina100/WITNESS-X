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
case; neighbors with their own unequal rational knots; unchanged neighbors.
Corners are bit-exact in that fixture. In general a locked corner can move by
one unit in the last place, from exact degree elevation.

G2 is claimed only at the lower end, where the curvature is compatible. At
the upper end it is not, and the G2 request is refused by the solve and
separately by the proof.

## Independent evidence

`tools/curved_trim_transition_reference.py` evaluates the solved edge and the
original support in exact rational arithmetic, from B-spline definitions and
with no kernel code. Square roots are enclosed, so its values are upper
bounds at each point. The exact binary64 inputs are retained in
[curved-trim-correspondence-dump-v3](evidence/curved-trim-correspondence-dump-v3),
and `tests/test_curved_trim_reference.py` reproduces the audit from them.
Results: [reference v3](evidence/curved-trim-correspondence-reference-v3.json),
40 edges at 65 points each. These are finite points. The whole-edge statement
is the native proof.

The earlier [reference v1](evidence/curved-trim-transition-reference-v1.json)
is kept as published. Its `actual_angle_deg` is the sine times 180/pi, which
is slightly below the angle and is not an upper bound. Later versions use
|a x b| / |a . b| with a lower bound of pi. It is the acute angle between
unoriented normals.
[Reference v2](evidence/curved-trim-correspondence-reference-v2.json) is also
kept. Its comparisons were exact, but 7 of its 66 printed decimals lie below
the exact bound by at most 4.7e-29, because the shortest decimal of a double
can be smaller than the double. Version 3 compares the printed decimal itself.
The workflow `certified-trim-reference.yml` runs the audit on Windows and
Linux. On Linux it also solves every case again, audits the fresh surfaces,
and rebuilds the published report byte for byte from the retained dumps.
Solved control points are not byte-identical between machines. On the first
CI run they differed from the retained ones by at most 5 units in the last
place, 4.3e-14 mm, and every bound still held.

## Hardening after independent review

The review of `1702646a` reproduced no false accept, and neither did these
adversaries when first run on that commit. Now covered:

- rational quadratic maps that are neither polynomial nor projective, on
  planes and cylinders;
- half of an arc stored on [4, 12], in both traversals, with the candidate on
  [16, 24];
- source knots one unit in the last place below, at and above the mapped
  value, a knot line on the trim itself, narrow ridges between stations,
  and native domains at 1e16;
- maps of degree 3 to 6, weights from 1e-3 to 1e3 and minimal steps.

The proof now checks its largest polynomial degree from degrees alone, before
forming any coefficient. Binomials are checked integers converted outward,
and the mapped arc's denominator must be positive as enclosed. The solve
refuses a composition beyond the normal guard's budget before composing. All
limits, budgets and gates have their previous values.

## Degree 12 within the unchanged pair budget

A quadratic map on a quadratic trim of a (2,1) support composes to degree 12,
which cannot be lowered: the curve itself has that degree. The solve used to
be refused by the projected-normal guard, whose two derivative nets cost
2p(2q+1) x (2p+1)2q = 66,000 pairs for p = 12, q = 5 against a budget of
65,536.

Those nets carried one superfluous degree. With a homogeneous direction
h = (1-t)a + tb, the numerator satisfies W Q' - Q W' = n(a_w b_q - a_q b_w),
of degree 2n-2 instead of 2n-1. The minimal nets cost
(2p-1)(2q+1) x (2p+1)(2q-1) = 56,925 pairs. They represent the same
polynomials exactly. Their control hull is no tighter, so the test is not
weaker and can only refuse more. They are used only for composed trim
surfaces, and only if the previous nets do not fit; everything that fitted
before is computed exactly as before. Fans and bridges use the same
composed-trim guard and gain the same admission.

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
- Composition is limited to degree 12 along the edge. At that degree the
  patch may be of degree 5 across. Degree 6 across still exceeds the budget.
- The candidate must carry a denominator proportional to the composed
  strip's. A redundant common weight factor is refused as `Unsupported`.
- The conservative projected-normal guard can refuse regular candidates when
  the two end maps differ strongly.
- Very steep features much narrower than about 1e-6 of a support domain can
  be refused for roundoff even if they are inside the gate.
- One arc per edge. Maps are not available for segmented sides, fans, bridges
  or N-sided fills.
