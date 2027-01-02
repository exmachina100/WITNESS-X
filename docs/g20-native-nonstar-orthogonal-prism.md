# G20 opt-in exact native nonstar orthogonal polygon extrusion
The legacy star-shaped rational profile API is unchanged. The new
`extrude_native_orthogonal_polygon_region` accepts an original simple CCW
orthogonal planar polygon with 3–32 unit-weight degree-one original arcs,
on the same signed physical affine UV gauge and nonzero perpendicular
extrusion. It does not require every arc to turn positively about one witness.

Pairwise closed axis-aligned segment intersections are exact coordinate
interval intersections. Only adjacent segments may meet, at precisely their
original common endpoint; nonadjacent touch, crossing and overlap refuse.
Exact represented signed shoelace arithmetic about the original interior
witness proves positive winding area; nonrepresentable intermediate refuses.
Each original side derivative is the exact nonzero axis length/native span,
with a conservative positive outward lower bound. The simple Jordan region
times the signed perpendicular interval proves embedded product topology.
The existing shared cap/side construction, original source arc IDs, original
native parameter ranges, weights and supports, native classifier, opposite
seam orientation and whole-lift verification remain unchanged. No arbitrary
curved/oblique/holes profile, snapping or tolerance relaxation.

Actual pinned test-first checkpoint a4f2312 refused U8 at arc3 with
UnprovedStarRegularity and wrongly admitted diagonal triangle via the
deliberately delegating preimplementation stub (0/2). Final source makes
both tests green, with explicit old refusal unchanged. Reject zero axial,
invalid witness, clockwise loop, diagonal arc and direct exact crossing,
nonadjacent contact and adjacent overlap adversaries. Old ellipse and rounded
profile measures and historical refusal assertions remain unchanged.

Independently model actual original emitted U8 polygon with OCCT polygon/face/
prism, and exact Fraction shoelace/perimeter/centroid. Positive L5 and signed
permuted L−3.5 give exact area40, perimeter44, volume200/140, area300/234,
10F/24E/16V/genus0 per solid. Actual original OCCT cap Green integrals match
the exact volume, centroid gap ≤9.94e−16 mm; 2,888 emitted native interior
surface stations ≤3.56e−15 mm, 1,632 paired edge use stations ≤2.52e−15 mm,
16 membership witnesses. Unchanged native physical seam/jet and volume
interval limits and independent 1e−8 mm geometry/1e−9 relative volume gates.
No formal score inference or frozen benchmark modification.
