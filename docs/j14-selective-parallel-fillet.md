# J14 — selective independent-radius closed box edge fillet

`OrthogonalBoxSolid::fillet_parallel_z_edges([Option<f64>;4])` selects
any nonempty subset of its original four full-height Z edges. The slots
are XY corners (min,min),(max,min),(max,max),(min,max), CCW; each Some
value is a positive radius in mm; None keeps the edge sharp.
The method works on an immutable source solid, preserving the six
actual original rational planar supports and face IDs. Each selected
corner inserts one native rational quadratic-by-linear cylinder
quarter. Adjacent side trims shorten in their original affine charts,
and both original planar cap supports get exact rational rounded
outlines with explicit shared line/arc pcurves. The fillet's terminating
cap edges are sharp, not rounded onto the caps; all unselected parallel
edges and their endpoint identities remain exact. Entirely unaffected
cap side edges retain original IDs. Selected sharp edge/vertex IDs
are retired, with fresh contact vertices at each end. Neither a
synthetic replacement cylinder nor a display mesh is used.

Each horizontal side retains positive length after subtracting adjacent
corner radii. Each radius must be smaller than both section dimensions,
so opposite corner cut triangles are separated by the corresponding
sum/difference coordinate halfspaces. The section then consists of
straight original sides and convex tangent circular quarters, with
no overlapping corner cuts. The extruded solid is embedded in this
legitimate admitted family; no unrestricted interaction search is
claimed. Native sewing checks opposite incidence, vertex links and whole
paired pcurve lifts at unchanged 1e-7 mm. For k selected corners,
the result is 6+k faces, 12+3k edges, 8+2k vertices, Euler2 genus0.
Exact formulas for independent measurement:
A=width*depth-(1-π/4)*Σr²; P=2*(width+depth)-(2-π/2)*Σr.
Volume=A*height, surface area=2*A+P*height.
Native boundary integration must agree within 1e-7 relative (absolute
floor 1e-7) with positive volume and finite area. Invalid/empty or
interfering selections refuse atomically.

Native tests exercise all fifteen nonempty selection masks at distinct
corner radii and compare topology, actual original chart trims,
unselected edge identity, ideal radius and outward normal, preserving
earlier full-box and circular-rim cases. Five independently chosen
representative masks (single, adjacent, opposed, triple and all four)
are additionally compared with the original box independently built
and actually filleted by OCCT, selecting the same edges geometrically
and applying each distinct radius. Reference compares valid solid,
analytic volume and area, and actual native world-space landmarks.
The existing matched fillet workflow is extended, retaining its prior
four cases and gates; no benchmark criterion or score changes.

Scope is partial-edge selection and unequal radii on full-length
parallel edges of an orthogonal box with exact planar cap termination.
Intersecting edge chains, genuinely continuous variable radius,
nonorthogonal or concave corners and general imported shells remain
open.

## Actual pinned local evidence
Rust 1.101.0 red-first compile failed on the absent public method and
then both new native tests passed. All fifteen nonempty masks admitted
with selected unequal radii .31/.47/.23/.52 mm on the translated
4×3×2.2 mm original box. The native closed result ranged from
7F/15E/10V to 10F/24E/16V, Euler 2 genus 0. The maximum whole paired
pcurve lift was 3.610455617477331e-10 mm and maximum sampled outward
normal cosine error 3.774758283725532e-15. The all-four result
volume was 26.097698976871616 mm³ and area 53.08048132404043 mm².
Five actual independent OCCT 7.8.1.1 selected-edge operators each
returned one valid solid, with 540 native world-space landmarks total;
maximum landmark distance to the independent OCCT shell
9.992007221626409e-16 mm. Maximum native/OCCT volume difference
2.02e-11 mm³, area difference 2.04e-12 mm².
