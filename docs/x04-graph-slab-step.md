# X0.4 — Six-face curved graph solid STEP

## Implemented profile
Native `step::export_graph_slab` and `StepFile::graph_slab_solid` round-trip
the actual finite positive-thickness six-face polynomial solid emitted by
`build_graph_slab`. Both original graph supports (single-span degrees 2–6,
same exact normalized separable projected control coordinates), the four
actual ruled wall supports, twelve original 3D edges and eight vertices
are written as STEP AP242 entities. Every edge has two explicit affine UV
pcurves. Native source-to-entity IDs are retained by the export result.
The accepted writer profile preserves exact polynomial poles, knots and
unit weights. Other representations, including non-unit weight scaling,
are outside this bounded writer contract.

The parser admits new ruled walls through a narrow, one-span polynomial
profile: one fixed world coordinate, strictly monotone common along-edge
coordinate and strict same-sign height gap at every coefficient. The
original degree <=3 rational projected-graph and higher-degree separable
graph support paths remain intact. Newly admitted ruled walls must have
one full rectangular outer bound and affine full-side pcurves.

The reader does not merely trust the writer or replace arbitrary walls.
It first validates the actual original closed shell and its paired
pcurves, then independently reconstructs a certified native slab from
the two imported graph supports. It matches all six original faces
one-to-one by exact normalized polynomial control equality (including
signed UV permutation), checks outward face senses, verifies the twelve
distinct expected face adjacencies and exact corner endpoints, and
rejects excess edge-to-support positional bounds (>0.001 mm). The
returned native slab preserves canonical identities; the writer provides
original entity maps. This is not a generic STEP solid importer.

The shared polynomial writer now uses the correct
PARAMETRIC_REPRESENTATION_CONTEXT for dimensionless pcurves and declares
a 1e-8 mm length uncertainty in the world context. This metadata is
diagnostic only and does not authorize healing or tolerance relaxation.
Legacy explicitly 2D UV contexts remain supported on import.

## Evidence
`tests/step_graph_slab.rs`: 40 native round trips, including two
independent analytic bulged-box fixtures rotated in world axes, and
38 mixed-degree nonlinear projected cases. Separate analytic holdouts
test orientation and altered wall rejection; a private unit test writes
a genuinely reparameterized ruled wall with reversed UV and verifies
the original world geometry and outward sense. Analytic bulged-box
volume = 10/9 mm³; remaining fixtures use independent tensor Gaussian
quadrature. No source geometry fitting.

`cargo run --release --example wx_k100_graph_slab_step` measures three
warmups and ten trials over 40 actual solids, 240 faces, 480 edges, 320
vertices, 960 pcurves and 11,760 surface stations. `--emit DIR` creates
synthetic STEP and world-station manifests for optional independent
`python tools/occt_graph_slab_reference.py DIR` (OCP 7.8.1.1).
External acceptance requires true closed valid solids and exact inventory,
one-to-one face assignment from interior world landmarks, actual trimmed-face
point distances, adaptive volume contained within allowed comparison
tolerance, and no printed load or transfer diagnostics. Shape processing
inside the reference reader is not inferred absent.

## Limitations
No analytic plane/ruled combinations outside this original polynomial
profile, trimmed holes, arbitrary collections, fused Boolean cells,
general curved crossing, arbitrary rational supports, production app
integration, or industrial/competitive score claim.
