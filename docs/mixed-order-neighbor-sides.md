# One patch edge across different faces with different orders

`match_certified_neighbor_sides` solves one patch whose edge may cross several
original faces, each with its own native surface, trim arc, interval, monotone
map, traversal, transverse offset, seam scale and continuity order.
`certify_neighbor_side` repeats the check and proof for an existing surface.
The segmented route of X53 refuses such sides as `MismatchedSupport`. All
existing entry points are unchanged.

Every segment is proved by the existing whole-domain certifier at exactly its
own order, against its own original arc and support. Gates stay 1e-8 mm,
0.1 degree and 1e-7 per mm. No order is lowered. A weaker segment is not
solved to more than it asks for.

## When two orders are compatible at a junction

Let adjacent segments on faces A and B ask for orders a and b, k = min(a, b).
Write t for the edge tangent, d for the patch's transverse direction at the
junction, and II for the second fundamental forms with aligned normals. Along
the edge, the transverse derivative rows 0 to k of the patch are prescribed by
both faces, rows above k by one face only. The rule used here is that the rows
0 to k join with k continuous derivatives along the edge. It requires:

| k | Condition at the junction |
| --- | --- |
| 0 | the arcs meet in one point |
| 1 | also one common normal, matching first derivatives, and II_A(t,d) = II_B(t,d) |
| 2 | also II_A(t,t) = II_B(t,t) and II_A(d,d) = II_B(d,d) |

So a G2 segment may meet a G1 segment although II(t,t) or II(d,d) jumps.

Two faces that meet tangentially along a common curve with direction c have
II_A(c,x) = II_B(c,x) for all x. Their difference is then a multiple of the
square of the covector that vanishes on c. The edge crosses that curve, so for
k = 1 the condition II_A(t,d) = II_B(t,d) leaves two possibilities: the patch
leaves the junction along the faces' common curve, d parallel to c, or the
faces agree in curvature there. For k = 2 only the second remains. Faces that
meet at an angle admit k = 0 only.

The normal and II(t,d) conditions are necessary for any patch that is G1 on
both faces and across its own junction line. Matching derivatives and maps is
stricter: it asks for parametric rather than geometric smoothness, so some
geometrically possible patches are refused.

`JunctionIncompatible` states the required and available derivatives and the
measured position gap, normal angle and the three curvature gaps II(t,t),
II(t,d) and II(d,d) of the original faces. These measurements are f64 values
for diagnosis. Acceptance rests on the exact join and the proofs.

## Method

If all segments of a side ask for the same order, their exact strips are
joined and solved as before. If orders differ, the patch is divided at the
junction and solved as several patches in one existing network: each part has
its own edge seam and order, and an interior seam carries the needed
smoothness. The parts are then rejoined by exact inverse knot insertion. If
both edges have a junction at one fraction, the stricter need applies to both.
`junction_order` asks for a smoother interior line than the rule needs. The
report states the smoothness reached.

## Covered

Two cylinders of radius 50 and 80 mm below, 60 and 96 mm above, tangent along
generators, trimmed by a parabola and by an oblique line under a rational
quadratic map. Orders 2|1, 1|2, 2|0, 0|1, 1|0, 0|0 and 1|1 in combinations on
both edges; one reversed and one forward arc on the same edge; part of a longer
stored arc; different interior support knots and a support knot at the
junction; one order per side on U edges.

Refused with closed-form numbers: 2|2 where II(t,t) jumps by 0.00687 and
0.00499 per mm, a transverse direction off the generator with II(t,d) jumping
by 0.000593 per mm, unequal inward speeds, and faces turned by 5 degrees under
any order 1 or 2 on both. The turned faces do admit 1|0, 2|0 and 0|1.

## Independent evidence

Exact rational audit of 32 segment records at 65 points, taken from each
segment's own side at the junction:
[reference](evidence/neighbor-side-reference-v1.json),
[dumps](evidence/neighbor-side-dump-v1). These are finite points.

## Limits

- Different orders within one side only on `VMin` and `VMax`. Exchange the
  patch axes otherwise. Sides on `UMin` and `UMax` then need one order.
- Seam shear and acceleration are not available here.
- The curvature of the patch may jump across its interior junction line, and
  with a G0 partner the line may be a crease unless `junction_order` is 1.
- Proofs are one-sided along the edges and do not cover patch corners.
- Dividing the patch costs poles against the unchanged limit of 256. Four
  supports with separate interior knots exceed it; two fit. Degree 12 sides
  with mixed orders on both edges do not fit.
- A support knot one unit in the last place before an arc end is refused as
  `OutsideSingleKnotCell`.
- N-sided fans and free-rail bridges are not extended.
