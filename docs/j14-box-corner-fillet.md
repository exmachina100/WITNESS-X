# J14 — exact all-edge orthogonal box fillet with trihedral corners

`solid_fillet::OrthogonalBoxSolid::new(min,max)` creates the original six
native rational planar supports in millimetres, with immutable source
geometry, checked closed topology and stable face identifiers.
`fillet_all_edges(r)` simultaneously rounds all twelve edges at one
positive radius, replacing the eight sharp vertices with spherical
corner patches. It refuses nonfinite or degenerate bounds, nonpositive
radius and interference when the inset box has no positive extent;
no partial edit or source mutation is applied.

Let B be the orthogonal box inset by r on each side. The intended result
is exactly B plus the radius-r closed Euclidean ball. Consequently the
result has six planar regions (on the original six supports), twelve
quarter-cylinder regions, and eight sphere octants. It is convex and
embedded in this admitted family; no self-intersection search or global
geometry theorem for arbitrary inputs is implied.

The common spherical polar parameterization would produce a collapsed
edge at each octant pole. Instead each sphere corner uses the regular
rational biquadratic stereographic chart
`(2u,2v,1-u²-v²)/(1+u²+v²)`, transformed by the corner's reflection,
radius and translation, and trimmed by two straight segments and an
exact rational UV quarter circle split into two exact subarcs, u,v≥0 and u²+v²≤1.
The homogeneous Bernstein denominator coefficients are
`1+[i=2]+[j=2]` and the three numerator coefficients are
`i,j,1-[i=2]-[j=2]`. They are positive in the denominator and
the complete chart has no collapsed pole. Edge cylinder chart
parameterization agrees with both adjacent corners: standard quarter
circle quadratic weights [1,sqrt(1/2),1] around vertical edges; the
horizontal edges use (1-t²,2t)/(1+t²) with weights [1,1,2].
The exact three-dimensional arc parameterization agrees on both sides
of each seam; the adjacent region geometry shares the intended tangent
planes. All 24 new contact vertices and eight equatorial seam subdivision vertices are distinct, and original sharp
edge/vertex IDs retired. Native sewing measures entire paired pcurve
lifts at the unchanged 1e-7 mm threshold and checks closed manifold
incidence and vertex links.

Independent analytic volume and area use inner side lengths a,b,c:
V=abc+2r(ab+bc+ca)+πr²(a+b+c)+4πr³/3;
A=2(ab+bc+ca)+2πr(a+b+c)+4πr².
The native boundary-integration measure must be positive and agree
within 1e-7 relative (1e-7 absolute floor) on each property.
The test projects each actual edge/corner sample to the inset box and
checks radius and outward derivative normal; independent OCCT same-input
operator validation is added to the existing matched fillet workflow
without removing either earlier top-rim case or the dual-rim case.
The reference independently constructs the original rectangular box,
runs all 12 OCCT fillet edges and compares valid solid, analytic
volume and area and native world-space landmarks, not face count
or matching chart coordinates.

Scope: full simultaneous equal-radius all-edge orthogonal box with
trihedral corner treatment. Unequal adjacent radii, nonorthogonal
support and arbitrary variable-radius chains, partial edge chains,
concave vertices and arbitrary imported B-rep remain open.
No new score or modified benchmark criteria.

## Actual local evidence

Rust 1.101.0. Test-first check failed on missing public API. The first
implementation of the unsplit UV quarter disk was refused by the existing
adjacent-control separator at its other cardinal endpoint. Exact equator
subdivision on both cylinder and sphere fixed admission without changing
the generic validator or tolerances. The successful translated
4×3×2.2 mm box with r=.31 mm has 26 faces, 56 edges and 32 vertices,
Euler characteristic 2, genus 0. The whole paired pcurve lift is
1.0406670050829336e-9 mm. Native volume 25.680962025518212 mm³,
area 49.7947880639884 mm²; analytic 25.68096202542404 mm³,
49.79478806399634 mm². Original source snapshot and six original
supports retained, old sharp topology retired, actual original UV
trimmed, invalid or interfering radius refused. Independently sampled
point radius max error 1.27675647831893e-15 mm, outward derivative
normal cosine error 3.9968028886505635e-15.
Direct OCCT 7.8.1.1 actual all-12-edge operator independently created
one valid solid, volume 25.680962025424037 mm³, area
49.79478806399633 mm² and max gap 1.2637171795484525e-15 mm
to 972 actual native edge/corner landmarks.
