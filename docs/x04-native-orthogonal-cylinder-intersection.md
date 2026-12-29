# Native orthogonal equal-radius cylinder intersection

X0.4 G16 extension admitting one genuine nonparallel curved/curved
side intersection family. The caller supplies a certified original
world-Z native rational cylinder and an actual world-X rational
cylinder. The explicit `place_native_cylinder_world_x` operation
constructs the latter by a right-handed +90 degree Y placement
`(x,y,z) -> (z,y,-x)` of a certified native source. Every original
surface control pole is transformed; knots, weights, original trim
curves, face IDs, edge uses and orientation are retained. The actual
placed six-face, twelve-edge, eight-vertex genus-zero shell is
re-sewn by the existing native sewer at the original tolerance.
The source cylinder object is not mutated; its volume certificate is
invariant under this proper rigid placement.

## Complete admitted analytic geometry

Both cylinders are centered at the shared world origin, have equal
radius r, and their original axial intervals extend strictly past
the entire intersection [-r,r] by more than the unchanged requested
tolerance. Unequal radii, displaced centers, clipped loops or
cap-contact cases explicitly refuse; general arbitrary orientations,
offsets, or solid Boolean enclosure are not claimed.

Their original curved support equations are x²+y²=r² and y²+z²=r².
Subtracting yields z=+x or z=-x, so the complete admitted side-side
intersection consists of two closed planar ellipses, each represented
by four rational quadratic quarter arcs. Their common points
(0,-r,0) and (0,r,0) are explicitly shared surface-tangency nodes.
The original radial normals have sine of crossing angle
sqrt(1-y⁴/r⁴), positive throughout each open quarter interior and zero
at the two nodes. The two *curve* tangents at a node are different:
the branches cross orthogonally in the common tangent plane, not
two disconnected transverse curves or a single regular trim loop.
Each node records four incident arc endpoints, two from every loop.

## Native chart correspondence and whole-span lift

The world arc pole positions are the actual original circle quarter
XY poles with z=±x. Reparameterize the original rational quarter
t(s) = (5/4)s/(1-s+(5/4)s), giving exact conic weights
[1,5/8,25/32] in place of [1,1/2,1/2]. Their conic invariant remains
w1²/(w0*w2)=1/2; the world arc shape and original source chart
geometry do not change. This exact positive Möbius map balances the
homogeneous coefficients for the existing whole-span checker.

The native Z-chart u is t(s) and its axial v is the corresponding
world z normalized into that original height interval. The world-X
chart inverse rigid placement has local radial x=-z, y=y and
local axial z=x. On the z=-x branch, the original quarter is traversed
forward. On z=+x, the reflected quarter (original quarter index XOR
1) is traversed by the exact reverse chart relation
(1-s)/(1-s+(5/8)s), derived from the original rational quarter
tan(theta/2)=t/(2-t). Native chart u and v are combined using
degree-two by degree-one Bernstein homogeneous products; the
resulting positive-weight cubic pcurve coefficients are formed in
floating point, not asserted exactly represented.

The returned original native paired UV paths are whole-span bounded
against each other, and each original independently against a
separately constructed analytic affine plane reference with the
exact rational conic. The existing Bernstein rational composition
checker reports original lift discrepancy with its outward
floating-point margin, not a new directed interval-arithmetic proof.
Any failed native geometry, source sewing, or whole-span bound
returns a typed failure; no sampled mesh, fitted connector, silent
tolerance relaxation or topological snapping.

This does not imply general nonparallel cylinders, unequal-radius
Steinmetz surfaces, generic NURBS intersection, trimming at the
tangent nodes, or a Boolean result.

## Actual native acceptance, Rust 1.101.0 (2026-12-29)

The test-first compilation reported the expected unresolved new
entry point E0432 (fixture float type annotation also corrected).
Final native tests: 3/3 new and 7/7 previous parallel/XY-offset
intersection regressions pass. Strict all-target Clippy and rustfmt
were executed without warnings or formatting changes.

* Proper world-X placement of a translated local source: all six
  source faces, their original chart/trim/arc topology and exact
  rotated control poles verified. 462 independent original chart
  stations, zero positional placement deviation.
* Two original nonparallel pairs, radii 1 and 2 mm, different actual
  axial intervals: each has two four-arc loops and two shared
  tangency nodes. All actual original node owners are represented by
  their incident oriented arc endpoints. Actual source radial
  normals parallel there, and the branch curve tangents orthogonal.
* 1,488 independently evaluated original source/reference and paired
  stations on the eight whole rational arcs of each pair: maximum
  gap 2.6760750933427665e-15 mm; radial/plane residual
  2.6645352591003757e-15 mm; original normal crossing sine residual
  3.7816971776294395e-15; independent chain-rule first-jet lift
  discrepancy 4.657646926676369e-15 mm per shared parameter.
* Maximum actual entire-quarter positive-denominator lift bound,
  including outward floating margin, 2.372424263473826e-8 mm,
  below the unchanged 1e-7 mm target. No subdivision proxy needed.
* Explicit unsupported center, unequal radius, clipped and
  cap-contact axial extent, invalid tolerance refusals. Original
  inputs remain unchanged after successful and rejected operations.

Local evidence is restricted to the admitted family; exact CI and
integration validation remain separate requirements.
