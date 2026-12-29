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

## Actual measured sewing acceptance

Every admitted result is an actual native sewn 2F/8E/8V closed
orientable genus-zero shell with exact original native UV support and
historical imprint edge/vertex IDs. The native sewer independently
rejects identical face orientation, and its abstract shell still does
not assert enclosure without this wrapper's original graph proof.

| Actual selected component | Certified volume interval mm³ | Original seam stations | Maximum original lift gap mm |
|---|---|---:|---:|
| C15 original multicell ellipse | [3727.573314562105, 3727.5733145621107] | 184 | 8.735762196538182e-14 |
| C16 original disjoint circle 0 | [0.1643859330482265, 0.16438593304822724] | 184 | 2.1381235243250575e-14 (combined max) |
| C16 original disjoint circle 1 | [0.1643859330482265, 0.16438593304822724] | 184 | 2.1381235243250575e-14 (combined max) |

Both focused native tests passed. All independently calculated analytic
volumes fall within their certified positive intervals. The C15 source
height proof was separately checked at 81 off-grid interior stations,
with maximum original-vs-analytic thickness gap
3.552713678800501e-15 mm. All 552 independently evaluated original
native seams are within their whole-span paired lift bounds. The two
C16 native closed components have disjoint original vertex identities.
Open selections, duplicate faces, mismatched closed-loop regions,
multiple components, full four-use intersecting imprint, stale
selection and altered correspondence are rejected.

Final added acceptance reverses the two original multicell source
surfaces and the signed scale, with reversed selection order. The
actual native sewn shell independently reverses its lower source
side, not both surface orientations. Its volume remains
[3727.573314562105, 3727.5733145621107] mm³; 184 further original
seam stations have maximum gap 8.735762196538182e-14 mm.
The two original disjoint disks also have 50 independently evaluated
positive interior height stations, with maximum analytic height
residual 1.1102230246251565e-16 mm. Final actual focused tests:
3/3; 736 original seam stations total; all-target strict Clippy
and formatting passed.
