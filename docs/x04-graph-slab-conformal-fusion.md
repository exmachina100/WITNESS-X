# Conformal full-wall fusion of certified native slab cells

The prior partial-footprint Boolean returns separately enclosed native
six-face graph cells, with possible boundary contact but no fused shell.
This increment joins actual conformal cells without replacing their
native face geometry. It accepts either certified `EmbeddedGraphSlab`
values or `GraphSlabCell` values from partial Boolean results (verifying
each public footprint against the actual certified solid first).

All input cells share the same projection-axis permutation and retain
their original positive thickness, separable monotone projection and
embedding certificate. Every pair of actual projected rectangles is
classified exactly using stored native endpoint coordinates:

- Positive projected overlap in both dimensions refuses, even for vertically
  separated bodies (this profile does not stack cells).
- Positive-length boundary adjacency must be a complete side of **both**
  rectangles. T-junctions and partial walls refuse instead of splitting
  or healing.
- Both actual side-wall supports must have identical normalized native
  Bernstein degrees, axes, positive unit weights and all control points,
  possibly with U reversal. Face senses must denote opposite outward
  normals. No tolerance is used to choose equality, and even sub-tolerance
  geometric mismatch refuses.
- A projected corner may be incident to adjacent connected occupied
  quadrants, e.g. an L-shape or four-cell junction. Two opposite quadrants
  alone refuse as nonmanifold corner-only contact. Full-wall adjacency
  must connect all input cells.

Only proved opposite full-wall pairs are deleted. Each retained original
face's native support, trim pcurves and orientation are copied unchanged.
Original source vertex identities map to exact world-coordinate keys;
edge identities map to oriented original normalized Bernstein boundary
control coefficients, with full coefficient equality required in addition
to common endpoints. Source-face, -edge and -vertex remapping and removed
wall records remain explicit. No geometry is resampled, snapped,
averaged or re-fitted.

The canonical native sewing validator runs over the entire newly remapped
shell, requiring two oppositely directed uses per edge, independent
paired-pcurve bounds, one vertex-link cycle at each vertex, connectivity
and a genus-zero Euler characteristic. Sewing tolerance is no greater
than 1e-8 mm and may be tighter if requested. The embedding proof is
separate: certified cell interiors are disjoint by their projected
rectangles; the only shared interfaces are exactly coincident opposite
full walls and their conforming corner/edge contacts. The retained
boundary is therefore that of the union, with original outward face
senses. Outward-rounded addition of the certified disjoint cell volume
intervals gives the fused volume bound.

Limits: 2–32 input cells, genus-zero conformal rectangular-footprint
arrangements with common axes and exactly matching full-wall geometry.
Disconnected, nonmanifold, partial-wall, vertically stacked, overlapping
or unresolved/mismatched cases fail atomically. Curved interface
parameterization or degree-union equivalence beyond exact normalized
coefficient identity, arbitrary B-rep fusion, face coalescing within the
exterior, generalized STEP export and competitive parity are not claimed.

## Focused local evidence

Base `47d0d5ce603f479c604e36ed8f0fa729325abd53`; expected missing-API
E0432 observed test-first. Four representative tests green, including
actual partial-union cells, nonuniform rectangular two-cell / L-shape
three-cell / rectangular 2x2 four-cell arrangements, two world-axis
permutations and independently reversed native graph axes. Seven fused
shells expose 10/14/16 retained faces, 20/28/32 edges and 12/16/18
vertices respectively; genus zero and Euler 2. Original retained
support/pcurve objects and senses are identical and all source
face/edge/vertex remaps are independently checked. The analytic
constant-thickness 6/8/12 mm³ values fall within the fused certified
intervals; maximum interval width 7.460699e-14 mm³. Across 1,316
independent off-grid paired pcurve stations, max measured gap
1.275550e-15 mm; max full certified lift-gap bound 3.130936e-10 mm.
Partial wall, projected interior overlap, diagonal-only corner,
sub-tolerance unequal wall geometry, disconnected cells, false declared
footprint and genus-one hole arrangements explicitly refuse.
Exact integrated cross-platform CI remains mandatory.
