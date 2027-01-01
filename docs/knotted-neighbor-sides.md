# Neighboring faces with independent inner knots

`match_certified_knotted_sides` takes the same input as
`match_certified_neighbor_sides` and applies the same junction conditions,
orders, gates and per-segment proofs. It is a separate route for sides whose
original faces have their own inner knots. Existing routes are unchanged.

## Why the joint network refuses

The joint network copies every knot of every face into the patch and into all
strips. Four faces with one inner knot each exceed its limit of 256 poles,
although the finished patch has fewer. No limit is raised here.

## Method

1. Knots that carry no geometry are removed from the candidate and from each
   exact strip. A removal counts only if inserting the knot again reproduces
   every homogeneous coefficient to 1e-12, and all removals together stay
   within 1e-10 mm. Any other knot is kept as genuine. `eliminated` reports
   the number and the bound.
2. The patch is cut at the remaining knots and at junctions where the order
   changes. Each cell is solved in its own network of the existing kind.
3. The first pole columns of a cell are the exact extension of the previous
   one, C2 where the candidate and all faces allow it.
4. Where an order rises on either edge, the next cell prescribes rows that the
   current one would leave free. Both are then solved together and the first
   is kept. Without this step a one-way solve is infeasible.
5. The cells are rejoined by checked inverse knot insertion. The continuity of
   every interior line is read from the final knots, not from a residual.
6. Every original segment is proved on its original arc and face at its own
   order, and the four candidate boundaries are compared again.

`network_poles` lists the size of every network, `lines` the interior lines.

## Covered

Two C2 cubic faces below and two above, each with a genuine inner knot at
another place (edge fractions 1/8, 3/4, 5/16 and 7/8), different charts, one
reversed arc, quadratic trims and an oblique line under a rational map. Orders
2|1 with 1|2, 1|2 with 2|1, 2|0 with 0|1, 1|1 with 1|1 and 0|2 with 2|0. Six
networks of 90 poles, or 180 at the junction. G1 neighbors at both ends can be
added. The cylinder family refused in X54 is solved after its four inserted
knots are proved redundant.

## Knotted sides on U edges

The same route solves faces on `UMin` and `UMax`. If the data need cuts in V,
the candidate is stated with U and V exchanged. This permutes knots, poles and
weights and does no arithmetic. The faces, arcs, maps, offsets and scales are
not touched, because they belong to edge fractions. The solved patch is
permuted back, and all proofs then run on the patch as the caller stated it:
the normal guard, the four whole protected boundaries against the original
candidate, and every segment on its own U edge. `cut_direction()`
reads the direction of the interior lines from the patch.

The X55 route refused this as `TransverseKnots`. For two knot layouts and five
order combinations the patch on U edges equals the one on V edges bit for bit
after exchanging parameters, and the limits give the same numbers. Exchanging
the parameters turns the normal around, so the caller states the opposite
direction.

The separate call `measure_corner_conflict` explains a solver refusal. It gives
the first derivative, through total order three, on which a face contradicts
the locked boundary or the face across the corner, with the gap in mm and an
angle. The solve never calls it: it cannot admit or refuse a patch, and the
solver's own typed error stays. If a value is not finite the call returns an
error and no number. The contact of two G2 sides at total order four is not
compared, so `None` does not mean that a patch exists.

Parameter domains may be asymmetric and differ from [0, 1], on the candidate
and on every face. As before, the patch states its cut axis in edge fractions
on [0, 1] and keeps the candidate's domain on the other axis. Boundaries are
compared at equal edge fractions.

Exact audit of 30 segments, 23 interior lines and 28 whole boundaries, with
one case on asymmetric domains:
[reference](evidence/u-edge-knotted-reference-v1.json),
[dumps](evidence/u-edge-knotted-dump-v1). Segments and lines are finite
points. The boundaries use the whole-domain certificate of
[the X55 proof](x55-protected-rail-proof.md).

## Refusals

| Refusal | Meaning |
| --- | --- |
| `NetworkBudget` | poles of the first cell window above 256, before any solve |
| `NormalBudget` | coefficient pairs of the final normal guard above 262,144 |
| `CellLimit` | more than 17 cells, the limit of the exact join |
| `InteriorContinuity` | candidate or face not smooth enough at an interior line |
| `TransverseKnots` | knots in both directions, so no single cut direction |
| `Neighbor` | every refusal of the X54 route, with its measured numbers |

## Independent evidence

Exact rational audit of 20 segment records at 65 points and of 25 interior
lines at 17 points: [reference](evidence/knotted-side-reference-v1.json),
[dumps](evidence/knotted-side-dump-v1). On every line the one-sided
derivatives up to the claimed order are equal as rational numbers. These are
finite points.

## Limits

- The cells are solved in order from `UMin` to `UMax`. The result satisfies
  all constraints but is not the joint least change, and no fairness is
  claimed.
- The normal guard allows 8 cells at degree 8 by 5 and 4 at degree 12 by 5. An
  order change at degree 12 by 5 needs 260 poles and is refused.
- Closely spaced redundant knots may not be provable in f64. They are kept and
  count as genuine.
- Knotted sides and mixed orders on both V edges or on both U edges, not in
  both directions at once. The sides across them need one order and no inner
  knot, and the candidate no inner knot along those.
- At a junction with an order change the interior line has the smoothness the
  junction needs, not more. Beside a G0 segment it can be a crease unless
  `junction_order` is 1.
- The existing certifier stops refining once a bound is within the gates.
  Some proved bounds here are therefore close to the gates (9.8e-9 mm, 8.5e-8
  per mm) while the audited errors are below 2.5e-13 mm and 3.4e-14 per mm.
- Patch corners, N-sided fans and free-rail bridges are not covered.

Compatible knots or order changes on both axes are solved by a separate
function, see [mixed-axis-sides.md](mixed-axis-sides.md).
