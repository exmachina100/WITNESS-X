# J06: curved outlines, holes and general face division

Three composable stages extend the [paired branch imprint](x04-paired-branch-imprint.md)
from full rectangular faces to any admitted `FreeTrimRegion`. Existing APIs,
guards, tolerances and benchmark definitions are unchanged.

## `clip_paired_branch`

Cuts one certified paired branch down to the parts inside both trimmed faces.

- Crossings with curved outline and hole arcs are isolated in UV. A box pair is
  dropped only when apart. A crossing is accepted only when disjoint tangent
  cones allow at most one and Newton finds it inside.
- Each crossing is then solved on the originals: the point of the original
  outline arc that lies on the other original support, to 1e-9 mm. The UV
  approximation is only a starting guess.
- Outlines of both faces meeting the branch at one point are solved jointly,
  three spatial equations in two arc parameters, and accepted only below
  `256 eps * max|pole|`. Closer than 1e-6 in parameter but not coincident is
  `AmbiguousContact`.
- Each kept piece takes the solved points as its ends, bit for bit, and is
  certified again on the full original supports.

## `arrange_free_region`

Divides one region by any set of complete, disjoint cuts. Boundary and cut arcs
form a planar graph with exact shared vertices, and faces are the cycles with
material on their left. Cuts may end on outlines, holes or domain sides, may
close on themselves, and may meet each other at shared interior points.

Checks: exact vertex identity, transverse junctions, strict separation of every
cut from every edge it does not follow in a face, area conservation within 1e-9
relative, and the existing region guards on every face. Those guards are
sufficient conditions on control hulls. Beside a sharp junction a curved
original arc may be halved exactly, up to 8 times, so that they can be met.

## `imprint_trimmed_faces`

Runs both for a pair of faces. Each side is `Untouched`, `Split`, or
`Incomplete` with its open ends. An intersection of two trimmed faces often
ends inside one of them, where a neighbouring face continues it, so that side
is reported and not divided. Both sides index the same pieces.

## Evidence

Outlines are exact rational circles. The oracle is independent of the solver:
1,681 stations per face set belong to exactly one face, or none outside the
original material; the exact base field keeps one sign inside each face; total
area equals the closed form within 1e-9 relative; every span is used once per
direction.

| Case | Faces |
|---|---|
| Circle outline on a piecewise bowl, larger plane | 2 on A, B incomplete |
| Branch through a hole, either hole direction, plus a second branch | 3, hole consumed |
| Same curved outline on both faces, opposite directions | 2 and 2 |
| Rational loop: around, 1 stretch, 3 stretches, beside | 2, 2, 4, untouched |
| Three cuts meeting inside a face | 3 |

Ends lie on the exact circle within 1e-14 and on the exact field within 1e-9.
The number of loop stretches is counted from its exact polar form.

Refused by type: outlines 5e-11 apart, a grazing outline, a crossing exactly on
an outline vertex, unmarked crossing cuts, a loose end, and a bridge from
outline to hole that separates nothing.

## Limits

- Crossing cuts are not split automatically into shared vertices.
- A crossing exactly at a joint between two outline arcs is refused.
- Branches running along an outline are refused (J04).
- At most 256 arcs per face and 16 holes, from the existing region limits.
- No classification against a solid, sewing, or Boolean (J08 to J10).
