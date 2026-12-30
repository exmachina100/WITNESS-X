# J14 — selected intersecting top-edge chains, exact mitered closures

`OrthogonalBoxSolid::fillet_top_edges([bool;4],r)` selects any nonempty
subset of the original complete top horizontal edges, CCW south/east/
north/west, with one positive radius in mm. Unlike selected parallel
edges, adjacent selected edges now intersect at the original vertices,
and the resulting curved bands are trimmed to their exact mutual
intersection. Neighbor unselected side planes terminate the fillet
with exact rational quarter-arc trims. Vertical sharp edges remain
sharp; this does not implicitly select them. The four bottom sharp
edges and the original bottom face remain unchanged.

At any height z above H-r, the inward offset at a selected side is
d=r-sqrt(r²-(z-H+r)²). The section is precisely the rectangle with its
selected sides shifted inwards by d; below H-r it is the original
rectangle. Adjacent selected sides therefore meet along the diagonal
miter curve, not a spherical blend onto an unselected vertical edge.
The cylinder support has native axial parameter u and rational
quarter-circle angle parameter t. At each selected neighbor, its
trim axial inset is d(t)/L; at an unselected neighbor it is zero.
The miter boundary UV curve (d(t)/L,t), or (1-d(t)/L,t), is exact
rational cubic: degree-two homogeneous denominator W=(1,w,1) with
w=√(1/2), inset numerator D=(0,0,r/L); elevate W and D to degree 3
and multiply W by t in Bernstein form to get tW. The world paired
lift thus follows the same curve on both original rational cylinder
supports; no sampled fit or mesh seam is used.

The six original rational planar supports and face IDs remain; actual
original side and cap UV outlines retrimmed and four bottom vertices
and edges untouched. Selected sharp top vertices replaced by fresh
tangent/contact vertices. Unselected side termination arcs lie on
its actual original planar support. For k selected sides and c original
top corners incident to a selected side, the shell has 6+k faces,
12+k+c edges, 8+c vertices, Euler2 genus0. Native sewing remains
at its unchanged 1e-7 mm paired lift bound. Require r>0, r<H and
strictly positive cap width A-nx*r and depth B-ny*r, plus finite data
and previous source bounds. The nested sections prove the admitted
closed geometry is embedded with positive material volume.
No arbitrary global intersection or tangent-bound proof is implied.

Analytic mass oracle: nx,ny are counts of selected x and y boundary
sides. Integral of d over the rounded height is I=r²(1-π/4);
integral d² is J=r³(5/3-π/2). Volume is
ABH-(nx*B+ny*A)*I+nx*ny*J. Area equals original bottom AB plus
new top (A-nx*r)(B-ny*r), plus side/band areas: for side length L
and number m of selected neighboring sides, a selected side contributes
L(H-r)+πrL/2-m*r²(π/2-1); an unselected side contributes LH-mI.
Native boundary integration must agree at 1e-7 relative (absolute
1e-7 floor) for both volume and area; rejects empty, nonfinite,
interfering or collapsed selections atomically.

All 15 nonempty masks are covered by native acceptance, including
adjacent intersecting pairs, open three-edge chains and closed
four-edge perimeter. Five representative masks independently recreate
the original box in OCCT and fillet the same actual selected edges,
identified geometrically, checking one valid solid, analytical mass
and distance to actual native surface landmarks. Extends the existing
matched fillet CI without removing prior tests or changing score criteria.
Scope: equal-radius connected top chains of axis-aligned boxes,
including genuine cylinder-cylinder miters, not arbitrary intersecting
curved support networks, heterogeneous radii, concave vertices or
continuous variable radius.

## Actual local evidence
Rust 1.101.0 red-first check failed on missing public method; both new
native tests then passed on all 15 masks of a translated 4×3×2.2 mm box,
r=.31 mm. Adjacent pair topology 8F/17E/11V; open triple 9F/19E/12V;
all-four perimeter 10F/20E/12V, Euler2 genus0. Maximum whole paired
pcurve lift 4.521636981243195e-9 mm; sampled radial residual
1.609823385706477e-15 mm and diagonal miter residual
1.3877787807814457e-15 mm. All-four native volume
26.122698982215443 mm³ and area 52.88282784225 mm².
Independent actual same-input OCCT 7.8.1.1 fillet operations on
single/adjacent/opposed/triple/all-four top masks all returned one valid
solid. Maximum gap to 540 actual native world-space landmarks
1.4895204919483639e-15 mm. All-four reference volume
26.122699007983464 mm³, area 52.882827877130374 mm²; maximum
native/OCCT volume difference 2.577e-8 mm³ and area difference
3.488e-8 mm². Native measured mass is independently consistent with
the exact section formulas. The selected bands' diagonal miters are
G0 sharp intersections, not G1 blends across an unselected corner.
