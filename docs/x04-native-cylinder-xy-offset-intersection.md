# Native exact Cartesian cylinder-side intersection

This X0.4 G16 increment admits different **XY center offsets in all
directions** between independently certified, original world-Z
rational cylinders. It is not a nonparallel-axis solver. The older
`intersect_parallel_native_cylinder_sides` contract is unchanged;
the new explicit entry point is
`intersect_xy_offset_native_cylinder_sides`.

For exact relative center vector (d=(d_x,d_y)), let (D=d_x^2+d_y^2),
(A=r^2-s^2+D), (H^2=4Dr^2-A^2).
The complete analytic circle relation distinguishes disjoint, nested,
coincident, no/insufficient positive overlapping height, tangent
contact, and two disconnected transverse branches. The classification
uses exact squared circle distances, not a rounded normalised axis.
For admitted crossings, exact checked Cartesian coordinates are

`x=(A*d_x ∓ H*d_y)/(2D)`,
`y=(A*d_y ± H*d_x)/(2D)`.

Both exact original radial equations are rechecked before attempting
the original native UV charts. All arithmetic is restricted to the
existing binary64 exact-operation helper regime: an unsupported or
nonrepresentable root explicitly refuses rather than rounding a curve
or changing the tolerance. Calculating Cartesian numerators first can
admit exact world roots even when a separate center-axis projection
fraction is nonbinary.

Each extracted branch is a source-mapped exact vertical line over the
intersection of the two original positive height ranges. The original
native surface object and face identity are retained, including both
incident owners at cardinal seams. Noncardinal tangency retains one
owner per side, not an invented seam. Every original source lift is
whole-span checked against an analytic line support and all original
paired pcurves are whole-span bounded. This uses the existing
positive-weight Bernstein rational composition method and its outward
floating margin; it is not a new interval-arithmetic certification.
Transverse sine lower bound is (H/(2rs)) rounded downward. Exact
tangency has zero sine and is not a transverse cut. Branch order is
lexicographic world XY, independent of source traversal order.

Regression fixtures use actual native supports, exact diagonal
world roots, original-chart off-grid lifts, signed and vertical XY
offsets, unequal radii with nonbinary intermediate projection,
external and internal tangent lines, and typed no-curve/refusal
cases. The old X-only API still explicitly rejects an off-axis offset.

No generic curved/curved intersection, nonparallel axes, tangent
Boolean, industrial parity, score change, or production acceptance is
claimed.

## Measured native acceptance (2026-12-29)

Pinned Rust 1.101.0 local test-first run produced four expected E0432
missing-entry-point errors. Final focused test suite passed all seven
tests (four new, three prior), strict all-target Clippy and rustfmt.
All source constructors, curve admissions and acceptance tolerances
are original and unchanged.

* Signed diagonal offsets (3,4), (-4,3), (4,-3) and the Y offset
  (0,5) mm; both operand orders; independent off-grid evaluation of
  1,488 actual original source and paired stations; maximum observed
  lift gap 1.7910412935974927e-15 mm.
* Exact internal/external tangencies at diagonal and cardinal seam
  locations, both operand orders, original owner counts; 698 actual
  original source and paired stations, max gap 2.0350724194510405e-15 mm.
* Unequal radii 25 and 18.75 mm, center offset (18.75,25) mm:
  exact Cartesian intersections (0,25) and (24,7) mm, while the
  separate projection fraction 16/25 is not binary representable.
  Both source orders and 446 original source and paired stations;
  maximum observed lift gap 7.337557957613285e-15 mm.
* The original source at center (75,100) mm, radius75 mm, height
  [1,5] mm of the geometrically proportional larger pair still refuses
  the unchanged 1e-7 mm source sewing target (actual initial bound
  1.1641533079357878e-7 mm; sampled gap 5.85932757518166e-14 mm).
  The final regression explicitly checks this refusal rather than
  weakening the guard. The admitted smaller pair proves the same
  exact geometric algebra, not large-scale support.

Total 2,632 new original source/paired evaluation stations, not
2,632 independent feature claims. Exact CI and integration acceptance
remain separate gates.
