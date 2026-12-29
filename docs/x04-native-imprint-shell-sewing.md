# C18 — actual native selected closed imprint seam sewing

C17 persists paired intersecting curved sheet partitions, with four
region uses per internal paired edge. It is not a closed solid.
A new bounded operation sew_closed_imprint_component accepts exactly
two corresponding current inside regions from one admitted closed
loop, plus the current typed document revision and complete original
correspondence graph. It does not attempt to turn all four-use edges
or all original sheets into a manifold.

The operation checks selection/current correspondence identity,
rejects stale, unknown, duplicate, unmatched, outside, incomplete or
multiple-component selection, re-proves the exact original C15/C16
coefficient relation and native domains, then checks actual original
inside region geometry and pcurves against the reproof. Every
selected paired edge must have exactly two selected inside uses at
the corresponding original arc index. Their actual shared edge and
vertex IDs are preserved, never reconstructed by distance matching.

The admitted graphs are original positive affine XY charts; their
exact closed curves traverse CCW in world XY. The source height
difference is the signed conic factor (C15), or the signed product
of two strictly disjoint circle factors (C16). Its strict sign on
each selected interior determines which original face is the lower
graph. The lower face traversal is reversed, upper not reversed.
The native sewer independently verifies edge incidence, opposite
orientation, vertex-link manifold topology, shared original UV
lift bounds, regular nondegenerate seams and connected genus-zero
closed shell topology.

Because the complete original graph difference vanishes on the
selected closed curve and has strict sign in the interior, with
positive affine XY projection, the two trimmed original surfaces
form an embedded positive-volume boundary. The wrapper's enclosure
proof is distinct from the native sewer's abstract topology result.
For C15 the volume is abs(scale) times pi times rx ry divided by 2.
For one C16 disk of radius r and other disk radius R, center
separation D, volume is abs(k) times pi times
[r^6/6 + (D²-R²)r^4/2]. The odd cross term integrates to zero on
the disk. Disjointness proves D²-R² positive. Every volume term is
bounded using outward binary64 interval arithmetic and a pi interval.
A nonpositive/unbounded numerical result refuses.

Two C16 disjoint components may be sewn separately, each retaining
its own original stable seam IDs; combining them into one connected
shell is explicitly refused. No arbitrary shell embedding,
unrelated trimmed surfaces, general curved Booleans or production
UI integration are asserted.
