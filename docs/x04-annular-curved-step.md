# Native AP242 annular curved Boolean interchange

The previously certified closed-ellipse slab Union/Intersection now
has a distinct bounded native AP242 export/import, preserving its actual
7-face/16-edge/12-vertex closed genus-0 shell. It writes the unchanged
five exterior lower/side supports, the original rectangular upper support
with a real FACE_OUTER_BOUND and interior rational FACE_BOUND, and
the other original upper support inside the ellipse. The original
outside and inside trims remain separate faces; there is no artificial
patch subdivision, tessellation, seam wall or surrogate surface.

The private graph-shell writer accepts the explicit annular profile
without widening any existing disk-only solid admission API. The four
inner conic 3D edges are mathematically exact degree-eight homogeneous
Bernstein compositions of the original inside rational quadratic UV
curves with their original biquadratic support, not a numerical fit.
Serialised binary64 weights/control coefficients are independently
verified against both source face pcurves with guarded whole-span
1e-8 mm positional limits. Nonconic outer/wall edges retain exact
original polynomial isocurve coefficients and all original native UV
curves retain native domains, weights, control points and geometry.
The inner loop uses true FACE_BOUND orientation distinct from the
outer rectangle. Native and STEP identity maps include all 7 faces,
16 shared edges, 12 vertices and 32 explicit pcurve uses, including
both support uses of every rational conic edge.

`StepFile::graph_ellipse_slab_boolean_solid` independently identifies
the original annulus, interior rational disk, full-domain lower support
and four regular ruled walls. It reconstructs both original common-lower
slabs from the original stored supports and recertifies the exact signed
ellipse operation using the supplied conic parameters. The original
STEP shell is independently matched against the resulting native
annular manifold, including face senses, ring identities, original UV
coefficients, exact polynomial outer edges, deterministic rational XYZ
edge coefficients and vertex identities. A tiny XYZ curve mutation below
generic STEP topology tolerance is still refused by this exact-profile
match; wrong ellipse, incorrect inner-bound orientation, wrong operation
and unsupported topology cannot be silently repaired or replaced.

Source original operand/face IDs map to actual output STEP face IDs
via explicit sidecar metadata. The exact signed conic is interpreted
in original operand order; the writer independently recertifies the
source result and refuses a mismatched source/operation/spec. Rebuilt
positive volume bounds follow the native exact graph-envelope proof,
not a generic topological shell, sampled volume or arbitrary STEP claim.
This is the bounded B19 plus annular-native Boolean profile, using
canonical 1e-6 mm enclosure proof and 1e-8 mm STEP paired support validation.
Other curve encodings, non-ellipse inner holes, multi-hole/multi-component
or arbitrary rational support shells remain unsupported.

## Native measured verification

Four actual native Boolean solids (Union/Intersection, normal and
reversed-native UV and world-axis permutation) round-tripped to exactly
equal independently rebuilt native objects, including original supports,
annular and disk trim curves, all source face identities and outward
analytic volume intervals. Each genuine native output has 7 faces,
16 edges, 12 vertices and 32 original explicit pcurve uses. Their
source-pcurve/serialized-XYZ off-grid positional comparisons (416 each,
1,664 total) measured maximum 1.69519322498062e-15 mm.
Native volume intervals were preserved bit-for-bit:

| Operation | Axes | Volume bounds (mm³) |
|---|---|---|
| Union | 0,1,2 | [133.43150810375766, 133.4315081037585] |
| Intersection | 0,1,2 | [121.90182522957501, 121.90182522957572] |
| Union | 1,0,2 | [144.76484143709098, 144.76484143709183] |
| Intersection | 1,0,2 | [133.23515856290828, 133.2351585629091] |

Wrong conic and wrong Boolean operation, incorrectly signed source
provenance, flipped genuine inner FACE_BOUND and 2e-10 mm interior
rational XYZ control point perturbation are refused; the latter still
passes the generic STEP topological shell reader.
