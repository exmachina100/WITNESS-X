# X0.4 native graph-lens STEP exchange

**Scope:** one already certified, closed two-face native graph lens or one
separately certified regularized Boolean component. AP242-first Part 21,
two polynomial degree-2/3 tensor Bezier supports, same normalized basis,
full rectangular UV domain, exact common boundary, separable monotone
projection along a world-axis pair; original native knot domains may differ.
No external geometry runtime is used.

- `step::export_graph_lens(&EmbeddedGraphLens)` emits deterministic native
  support control arrays in STEP [u][v] order, exact isoparametric boundary
  control rows/columns, shared vertices and world edge curves, two explicit
  PCURVEs for each edge (original UV parameter domains retained), oriented
  bounds, closed shell, manifold B-rep, mm context and minimal product/shape
  relationship records. Returns native-to-STEP face/edge/vertex/pcurve
  identity maps; no claim that arbitrary external readers preserve these IDs.
- `StepFile::graph_lens_solid(id, axes)` invokes the canonical document and
  curved shell admission, reconstructs native FreeTrimRegion disk faces
  from the imported oriented rings and shared IDs, sews with a 0.001 mm
  tolerance and independently reruns the native embedded volume proof.
  No writer-side cached certificate or geometric snapping is used.
- Export itself fails closed unless the generated product dependency closure,
  mm units, unchanged source surfaces, explicit pcurve identity and <=0.001 mm
  whole-lift agreement, and exact native volume bounds pass reimport.
- Existing canonical curved support admission keeps its original XY graph
  check. The additional degree <=3 one-span polynomial fallback accepts
  only exact separable monotone control coordinates proven via a permuted
  projection view; original world coordinates remain unchanged.
- STEP-LENS001 exercises 40 native Boolean operand pairs across three
  world-axis permutations and reversed directions, with genuinely curved
  perimeter edges and unequal native UV domains. Each of the union,
  intersection and difference outputs is exported separately; empty output
  produces no solid file. Contact-flagged components are not fused into
  a single nonmanifold shell. Reimport verifies topology, source support
  equality, 81 source-versus-read surface stations per face, mm units,
  exact volume interval and pcurve discrepancy.

No arbitrary curved B-rep, degree >3 STEP import, external industrial CAD
round trip, formal AP242 conformance, assembly, PMI or product-data
translation claim. The original X0.4 gate and independent authorized CAD
round-trip requirement remain open.
