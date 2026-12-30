# J15 native trimmed and sewn variable-radius rolling sheet

## Scope and input

The existing native variable rolling solver evaluates the correct envelope
of a moving sphere: its characteristic small circle has center
$Q=C-RR' C'/|C'|^2$, radius $R\sqrt{1-(R'/|C'|)^2}$, and plane
normal $C'$. Its fitted surface stores actual original cubic native
contact pcurves and whole-span paired lift bounds. Previously those
maps did not create actual retained original trim boundaries and did
not establish a connected topological sheet.

`rolling_surface::trimmed::sew_variable_rolling_sheet` takes the exact
immutable original supports, the existing validated native variable
rolling surface, two explicit retained rail requests, and the existing
position/normal tolerance caps. It admits a bounded open-strip profile:
every original stored cubic contact arc must have a strictly monotone
polynomial control polygon in the chosen native chart coordinate, with
the same direction throughout the contact path. The caller chooses a
constant rail value along the other coordinate strictly outside all
contact control poles and within the original chart. The source region
is the actual contact arcs, straight native end connectors and straight
rail, not a sampled polyline or approximated support. Original
`FreeTrimRegion` validates all closed curve loops. The two surfaces
remain exactly the original supports.

The blend surface receives a segmented native rectangular trim whose
two long boundaries have one actual arc per contact span. No resampling
or alternate solver is used. Contact maps are retained verbatim or
exactly Bezier-reversed as necessary for counterclockwise stored chart
rings. The source face's existing orientation flag represents the
desired topological traversal; the original support normal is not
changed. The wrong retained side is refused by oriented G1 comparison
instead of accepting absolute normal agreement.

## Topological and geometric checks

For N contact spans the three disk regions receive deterministic local
face IDs 1 (left original), 2 (right original), 3 (blend). The two
contact paths have N paired edges each and N+1 distinct vertices each;
four extra rail corner vertices, two blend end arcs and six free source
boundary arcs complete the sheet.

Every face has one validated simple ring, with unique nonzero edge
and corner IDs and cyclic endpoint incidence. The existing conservative
native rational projected-normal coefficient guard is also replayed
over each entire original source support and the blend; a singular or
uncertifiable support is refused even if the local contact path itself
was valid. This proves a sufficient regularity profile on the retained
subset but is not an injectivity certificate. Every edge is sampled at
21 native stations with nonzero lifted tangent and regular source rank
under the existing local screen. Actual original endpoint positions
of every use of a vertex must agree within the caller's tolerance;
edge endpoints cannot collapse. Each paired edge has exactly two
distinct face uses with opposite directed vertex IDs. The actual
stored native ring pcurves (aligning traversal by exact reversal) are
independently passed to the existing whole-interval paired lift
validator. Oriented normal angle is independently sampled on every
pair at 21 stations. Caller limits are unchanged (at most 0.01 mm
and 0.1 degree), and any requested tighter limit is applied to the
already measured variable envelope/radius/section evidence and to the
new seams.

Every unpaired edge participates in the one ordered, closed boundary
cycle. The interior vertex links form one cycle; boundary vertex links
form one path. Face adjacency is connected. The Euler count must be
$V-E+F=(2N+6)-(2N+8)+3=1$, and exactly eight free boundary arcs
must remain. The output type is deliberately distinct from
`NativeTrimShell`, which has a closed manifold contract. Here an open
disk with two sewn paths is created, not a closed solid.

The underlying rolling contact still has measured radius/envelope
and G1 evidence; it is not exact circular geometry between fitted
anchors. Whole-span paired lift is the existing Bernstein bound,
not the sampled seam position. Global embedding, far-source
interference, arbitrary trimmed source ownership, automatic spine
discovery, closed end caps and solid corner junctions remain separate
gates. No change to the original rolling/shell/Boolean operators,
benchmark criteria or application pin.

## Measured native evidence

Exact accepted C40 base `b014e442fcdb7c9294d1920f9ab2c73edcbdb0c0`,
Rust 1.101.0, Linux x86-64. Red-first actual compiler refusal for
missing trimmed rolling-sheet API. Native exact acceptance and retention:
3 new +16 previous native tests across nine focused targets (19/19).

Two distinct original unequal rational cylinders (r=5 and r=4 mm,
0.35 rad skew) with two axial native knot cells each. First case uses
increasing quadratic multispan radius law; second uses decreasing
radius law and transposes the second original chart (swapped unequal
native domains, normal sign reverses, own retained monotone V strip).
Both produce actual three native trimmed faces, 128 paired seam edges
and eight free boundary edges, 134 vertices, 136 edges, Euler 1.
All source support and original/reversed contact pcurve coefficients
are checked exactly. A tighter caller seam position limit 0.001 mm
and existing signed normal angle 0.1 degree were satisfied.

| Measurement | Increasing radius | Decreasing, transposed B |
|---|---:|---:|
| Whole original paired-pcurve lift (mm) | 4.614400768e-6 | 1.953332612e-6 |
| Signed original normal angle (degree) | 0.01286588495 | 0.006245573257 |
| Original vertex gap (mm) | 0 | 0 |
| Independent actual stored-ring stations | 1152 | 896 |
| Independent paired lift (mm) | 4.265851357e-6 | 1.803959963e-6 |
| Independent moving sphere radius residual (mm) | 3.781571180e-6 | 1.429645661e-6 |
| Original support radius analytic residual (mm) | not measured | 2.220446049e-15 |
| Minimum existing whole-support normal coefficient guard | 0.8888888889 | 0.2935905385 |

The increasing case independently measures signed normal agreement
on oriented ring curves, and actual retained region classification
distinguishes inside from the excluded side. The decreasing case
independently inverts the second physical cylinder rotation to compare
analytic cylinder radii, not a new proxy surface. Both replay actual
original variable contact in the sphere-radius comparison. Wrong
retained side, mismatched original supports, invalid rail coordinate
axis and impossible tighter tolerance refuse. An actual singular
original negative-axial cell (away from still-valid positive-axial
contact) is refused by the new whole-support rank guard. No source
mutation or replacement geometry on refusal.
