# G41/G42 multi-hole native open trim mesh

Additive `open_trim_mesh::mesh_open_trim_region` and
`mesh_open_imprint_region` accept an admitted original free trim region,
including multiple strictly disjoint hole loops and concave outer sampled
polygons. This is an **open-sheet** draw/export path: it does not reuse a
closed-shell topology assertion or weld the four-use C16 imprint into a
solid. The already verified G41 closed mesh API is unchanged.

Original curves are sampled at their native parameters; every arc retains
the loop/arc/parameter mapping. A selected persistent imprint region also
retains original region, source face, original edge and endpoint IDs;
mismatched graph correspondence refuses. Shared ring joints use original
ordered adjacency, not coordinate matching. Initial loops are individually
validated for polygon simplicity, holes' strict nesting/disjointness and
consistent orientation. Deterministic visibility-checked hole bridges
precede indexed ear clipping. Dense exact original rational boundary stations are created before clipping
(boundary_divisions × 2^refinement_levels). Conforming interior-only
midpoint refinement reuses indices of every split shared edge; it never
moves a curved boundary chord after choosing triangles. Constrained local
diagonal flips improve the weaker UV triangle quality of a convex adjacent
pair, without moving its vertices or changing source boundary incidence. Arbitrary polygon degeneracy or unresolved
bridge/ear/refinement refuses; this is not a general constrained Delaunay
triangulation claim.

The final topology independently requires one directed use on every
original sampled boundary segment, two opposed uses on every interior edge,
all vertices referenced, and open Euler value 1−holes. Positive triangles,
original trim centroid tests, analytic native normals and total UV polygon
area agreement guard against filling holes. Boundary quarter/midpoint
chords and triangle-centroid/edge-midpoint lift residuals are measured on
the unmodified original NURBS support; a requested sampled error beyond
the chosen subdivision budget refuses. The render is approximate, not a
certified unsampled deviation or exact trim reconstruction.

The open OBJ exporter independently revalidates finite normals, oriented
triangles, open incidence/Euler and original arc station order and writes
actual open triangles/normals and original
edge or loop groups; solid-only STL and model-type 3MF requests explicitly
refuse. The open result cannot enter the existing closed mesh API by type.
No arbitrary 3MF open surface convention, mesh repair or production pin
change is implied.

```sh
cargo +1.101.0 test --example wx_native_open_trim_mesh -- --nocapture
cargo +1.101.0 run --release --example wx_native_open_trim_mesh -- --out preview.html
chromium --headless --no-sandbox --disable-gpu --dump-dom "file://$(pwd)/preview.html"
```

Actual native examples: concave planar outer region with two circular
rational trim holes; original positive nonunit weight rational curved
surface with those holes; and both outside regions of the actual C16
two-circle persistent original quartic imprint with 20 original source
arcs each. Browser preview draws the actual C16 selected open face's
filled native triangles and source edge IDs, verifies both true hole
centers remain transparent and material between the holes remains filled.
WX-K100/WX-D100 criteria are unchanged.
