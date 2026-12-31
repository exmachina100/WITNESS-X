# J14: actual Boolean-result blind circular mouth recovery and fillet

This is an additive successor to the selected exterior top-chain
operation. It accepts the complete current native mouth edge-ID set,
not a requested circle radius detached from the source. A subset,
duplicate IDs or a mixed outer-edge/mouth selection explicitly
refuses. There is no guess based on proximity, sampling or mesh.

## Admission and mathematical construction

The bounded source profile is a native 11-face orthogonal box with a
single blind circular pocket. The exact six exterior NURBS chart
identities and their outer rings are matched first. The four actual
pocket wall supports must have the cardinal-quarter rational quadratic
unit angular charts with weights (1, sqrt(1/2), 1) and affine axial
coordinate, identical circle center/radius/floor/axial extent, positive
axis direction and exact coefficient structure. Their original
generator identities and adjacent bottom vertices must join in cyclic
order. The actual floor retains its positive affine planar chart and
all four original boundary identities. No floor or exterior geometry
is rebuilt. Non-cardinal, reparameterized, multiple, intersecting,
conical or unknown profiles refuse rather than use a guessed circle.

Existing Boolean results can contain many paired polynomial trim arcs
for a single circle. For each original wall upper chain, the native
positive-weight pcurve control hull bounds its axial deviation from
the plane z=H, with v=(H-z_floor)/height. The chain must traverse u
from 1 to 0, with strict control-point monotonicity on every original
arc and exact consecutive endpoints. Original edge incidence must
pair every one of those arcs with the actual holed top face, exactly
once, and no other arc may be selected. Hence the analytic native circle
is covered completely, not just at sampled stations. The original
paired cap/wall whole-edge lift bound plus the axial hull deviation and
finite arithmetic allowance bounds the old cap trim's distance to
the recovered native circle. It must satisfy the existing Boolean
1e-6 mm target. The retained source circle uses the same original
rational support; no fitting or curve reconstruction from points.
The source retains its existing finite rounding and paired-edge
evidence, not a new exact symbolic enclosure certificate.

For radius r, original mouth circle radius R and top plane H, keep
the original wall below z=H-r and replace the selected sharp rim with
a concave rational quarter torus. Its meridian control points in
(radial,z) are (R,H-r), (R,H), (R+r,H), with weights
(1,sqrt(1/2),1). The angular control row is scaled directly from
each original wall circle support. The cap uses its original affine
surface and the corresponding exact rational expanded circular
pcurve. The retained wall uses its original surface and bottom arc.
Four new longitudinal seams, four cap contacts and four wall contacts
have fresh IDs. Old sharp edges are retired while all untouched floor
and exterior boundary IDs remain. Radius and clearance checks ensure
the toroidal band lies strictly above the retained floor, within the
original box, and does not approach another face. Positive radius and
monotone circular meridian justify the bounded nonfolding geometry;
the whole resulting native shell is independently sewn at **1e-7 mm**,
with positive signed volume and genus zero. This is not an arbitrary
B-rep global enclosure result.

Analytic removed volume:
π[((R+r)²−R²)r − (R+r)πr²/2 + 2r³/3].
Analytic area change:
2πr[(R+r)π/2−r] − 2πRr − π[(R+r)²−R²].

## Reproducible acceptance

The original 40×30×20 mm box minus actual radius-5 blind pocket at
(20,15), depth10, tool extending to z25, is built by native
`boolean_shells_flush` before the new operation; radius2. The source
mouth in this fixture is actually composed of 226 paired original
arcs. Use pinned Rust1.101:
`cargo test --release --test blind_hole_mouth -- --nocapture`.
An independent OCCT same-input Boolean-first and mouth-fillet comparison
uses `python tools/occt_trimmed_box_fillet_reference.py /path/to/log`.
It validates a single OCCT solid, compares volume/area, and checks the
actual emitted 324 native torus landmarks against the OCCT shell.
Neither OCCT nor any external kernel is a native dependency.

This deliberately does not accept general selected edge chains,
interacting outer+inner fillets, other source chart families,
variable-radius mouth blends or arbitrary trim topology. The parent
exterior-top API continues to reject circular mouth IDs, and the new
API requires the whole rim only. No public previous signature,
Boolean transaction, thresholds, benchmark criteria or app pin
changed.

Verified final pinned release: 14/14 tests across the two actual
trimmed-body fixtures and five retained native fillet suites.
The actual source 226-arc rim is recovered with bound 4.740e-8 mm;
result 15F/32E/20V, genus zero, volume 23185.224690026320 mm³,
area 5488.970908987698 mm². Native radius residual 5.329e-15 mm,
normal direction residual 2.220e-16 and maximum whole seam
5.077e-9 mm. Independent OCCT volume 23185.224690026345 mm³,
area 5488.970908987561 mm²; max distance of the actual 324 native
landmarks to OCCT is 8.140e-15 mm. Strict Clippy and rustfmt passed.
