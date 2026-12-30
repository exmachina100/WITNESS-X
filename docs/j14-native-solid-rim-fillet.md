# J14 — exact native sewn circular-rim solid fillet

`solid_fillet::CylinderRimSolid::new` constructs and sews the admitted
original circular cylindrical solid (four exact positive-rational cylinder
quarters, two affine plane supports with four exact rational circle trim
arcs). The user supplies XY center, bottom Z, radius, height and angular seam
phase in radians; lengths are mm. The private representation couples these
parameters to the actual sewn native faces, so an unrelated shell cannot
be misrepresented as the admitted analytic family.

`fillet_top(r)` is an immutable proposal on that original. It retains the
four source cylinder supports and native chart domains, trimming their
axial parameters to [0,(H-r)/H]. It retains the original top cap surface
and trims on the exact circle of radius R-r. The bottom is unchanged.
Each inserted native rational torus quadrant is a tensor product of
two exact rational quarter-circles. With a=R-r, z0=z+H-r, its image is
`(c_x+(a+r cos b)cos t,c_y+(a+r cos b)sin t,z0+r sin b)`.
The meridian pole radii are [R,R,a], heights [z0,z0+r,z0+r];
the angular and meridian weights are products of [1,sqrt(1/2),1].
This is exact ideal rational rolling geometry for the stated family,
not an approximation from sampled rolling-ball stations.

Original six face IDs and actual original support snapshots remain.
The four blend faces get new IDs; the removed sharp-rim edge and vertices
are retired and new seam identities assigned. Native closed region sewing
checks opposite edge incidence, vertex links, manifold genus and entire
paired pcurve lift bounds at fixed 1e-7 mm. There is no mesh substitute.
For this family, 0<r<min(R,H), positive radii, monotone meridian
and nonoverlapping axial intervals establish an embedded rotational solid.
Near-degenerate radii or heights, nonfinite inputs, invalid support/trim,
sewing or volume failures are explicit refusals. The original is untouched.

Independent volume is
pi [R²(H-r) + a²r + a*pi*r²/2 + 2r³/3], obtained by integrating the
horizontal disk radius. Independent area is
pi [2R(H-r) + R²+a² + 2r(a*pi/2+r)].
Native `measure_shell` uses boundary integration without tessellation;
the operator requires positive volume and agreement with the independent
analytic volume, within 1e-7 relative (absolute floor 1e-7 mm³).
Tests compare native normals and actual source chart lifts, and the
toroidal meridian radius on independent samples; unaffected bottom vertices, source knots,
weights and all six original supports are retained.

This is a complete solid fillet for one analytic curved/planar adjacent
face family, not a generic sewing adapter for the C33 approximate sweep.
Other cylinder axes, arbitrary intersecting curved faces, variable radius
solid closure, corners / chain termination, arbitrary imported shells,
global intersection detection, G2, STEP export and UI are outside scope.
No benchmark criteria, weights or thresholds are changed.

## Local pinned evidence

Rust 1.101.0, Linux, focused three native tests passed. The two translated,
phase-rotated solids use radii 3/2.2, heights 2.6/3.7, fillets .35/.24.
The second result has 10 faces, 20 paired edges, 12 vertices, genus 0,
Euler 2, area 80.10623072364173 mm² versus 80.10623072362213 mm²,
volume 56.09293772234692 mm³, maximum whole Bernstein sewing gap
7.235014559863198e-10 mm; independently sampled actual source gap
2.814e-15 mm, tangent normal sine 5.190e-15, torus section radius
error 2.443e-15 mm. Original cap and side material removed at actual
native UVs, unaffected support equality and source snapshot equality
asserted. Oversized, negative, zero and nonfinite radii refused.
First native run on the pre-retirement implementation failed the new
sharp-edge identity assertion; corrected by allocating fresh edge and
vertex IDs for both new seams, then reran without weakening assertions.
