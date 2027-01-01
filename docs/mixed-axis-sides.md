# Knotted sides on U edges and V edges at once

`match_certified_mixed_axis_sides` solves one patch whose faces have inner
knots or order changes on both pairs of edges. `match_certified_knotted_sides`
still refuses these inputs, with the same errors as before.

## Corner theory

Let side A lie on a U edge with order k, side B on a V edge with order l. Write
D(a, b) for the homogeneous derivative of the patch at their corner, a times
inward in U and b times inward in V.

| Derivative | Given by |
| --- | --- |
| D(a, 0), a <= k | A and the locked boundary in U |
| D(0, b), b <= l | B and the locked boundary in V |
| D(a, b), 1 <= a <= k, 1 <= b <= l | A and B |

A patch exists at the corner exactly if all pairs agree. The block goes up to
D(2, 2), of total order four. Homogeneous and Cartesian derivatives carry the
same condition once the weights agree, because the weights are the candidate's.

Three conditions do not depend on parameter maps or speeds. If one fails, no
choice of them makes the stated orders possible.

1. `Normal`. Faces of order 1 or more and the two boundaries have one tangent
   plane.
2. `Twist`, for k, l >= 1. A G1 side fixes the patch normal N along its edge,
   so it fixes dN(s) for the edge tangent s. Side B fixes dN along U, side A
   along V. Hence each fixes II(s, t) for the two boundary tangents s and t,
   and the two values must be equal. G1 with G1 already has this condition.
3. `Curvature`, for an order of 2. A G2 side fixes all of II at the corner,
   so the boundary that crosses it must have normal curvature II(s, s).

G1 against G2 adds nothing else through total order two. The rest depends on
the stated maps. A strip S(C(t) + s d) is affine across its edge in the chart
of the face, so the boundary that crosses it must be linear in that chart
through order k. This is `Parametrization`. Derivatives of total order three
and four are reported as `HigherOrder` and are not classified further.

## Construction

The patch is one tensor spline. Its knots are the candidate's, the faces' and
the order changes, with the continuity rule of the single-axis route. Rows 1
to k beside an edge are polar values of the original strips. Poles that no
side prescribes stay, and so do all four boundaries and the weights. Nothing
is fitted and no system is solved.

A composed strip carries the weight polynomial of its trim curve once per
degree of the face in both parameters. Along an isoparametric trim some of
these are common factors. They are divided out only if multiplying again
reproduces every coefficient, here from degree 12 to 6.

All proofs are the existing ones, on the patch as the caller states it:
whole-segment position, angle and shape-operator bounds on the original faces,
the whole-domain normal guard and the whole-domain bound of four boundaries.

## Gates and limits

- Unchanged: 1e-8 mm, 0.1 degree, 1e-7 per mm, 256 poles per cell with its
  strips, 262,144 normal pairs, 17 cells, composed degree 12.
- Doubly given corner poles may differ by 1e-8 mm, the position gate. Their
  mean is used and must still pass all proofs.
- At degree 6 by 6 the normal budget admits 10 cells. Degree 12 on both axes
  exceeds the budget of a single cell, so general trims that keep degree 12 in
  both directions cannot be solved.
- The candidate weights must be the strip weights times a factor that is
  constant along the edge. Otherwise `Weights` names side and segment.
- The patch is one solution. There is no fairness or least-change claim, and
  no curvature claim across interior lines where an order changes.
- Incompatible corners are refused. The function does not change maps, speeds
  or orders to remove a conflict.

## Independent audit

`tools/mixed_axis_reference.py` uses Fractions only and expands the original
faces at each corner as exact power series through (2, 2). Retained dumps are
in `docs/evidence/mixed-axis-dump-v1`.
