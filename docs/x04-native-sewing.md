# X0.4 — explicit native closed curved topology

This is a bounded native sewing gate following native paired-loop
partition. It is independent of imported STEP shell parsing and does
not duplicate that parser. Source faces are existing immutable
`FreeTrimRegion` objects. A face supplies one stable ID, one simple
outer trim loop, original arc-order edge/vertex IDs, and explicit face
traversal reversal. Each arc's endpoint IDs follow its original native
pcurve orientation. The output owns the unchanged faces, sorted edges
and directed uses, fresh per-edge lift evidence, vertex count, Euler
characteristic and genus of the connected abstract closed surface.

For admission: every face has distinct edge and corner IDs and exact
loop ordering; each shared edge has two distinct face owners with
opposite traversals. For matching lifted geometry, independently
reorient the second pcurve in its own parameter domain if needed;
use the whole-interval rational Bernstein lift difference and existing
floating margin, with no inferred G1/G2. Check physical vertex pair
gaps, sample source normal and tangent regularity at 21 boundary
stations, require edge endpoint spread larger than requested tolerance,
and refuse unsupported single-cell pullback. Each vertex link must
form exactly one directed cycle and the dual face graph must be
connected. A pinched vertex link, triple edge, open edge, mismatched
direction, stale seam, identical repeated face, and invalid Euler
characteristic are explicit failures. No mutation or automatic snapping.
IDs and original curve orientation are conserved.

Tests: 40 analytic lens topology cases including genuinely curved pairs,
four-face tetrahedron with independently reversed native edge curves,
and topology refusal cases. Existing traced-loop tests additionally sew
40 bowl/plane and ten nonplanar curved/curved loops from partition
outputs. INT-SEW001 verifies 40 traced closed topological shells with
every paired edge independently sampled. This is not geometric
enclosure verification: distinct or nonadjacent face intersections,
coincident reparameterized surfaces, inward/outward orientation, interior
singularities, arbitrary knot-crossing pcurves, pre-existing holes or
open-shell sewing, and general curved-solid Booleans remain outside
this contract. Enclosure verified is deliberately false.
