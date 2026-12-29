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

## Independent OCCT reference check (STEP-OCCT001)

Native commit `f694ca0013a79f888cedca52b874587e0f54c7b3`, independently
read with Open CASCADE 7.8.1.1 (installed OCP Python bindings). All 112 files
from the 40 native Boolean pairs transferred through STEPControl_Reader;
112/112 passed BRepCheck_Analyzer, closed shell and the exact inventory
(1 solid, 1 shell, 2 faces, 4 edges, 4 vertices). Independent adaptive
analytic volume integration returned a volume inside every native certified
interval (maximum interval exceedance 0 mm³, not a claim of exact arithmetic).
The native source supplies 49 parameter stations per original face.
The OCCT reader's BRepAdaptor_Surface evaluates the original UVs; match
the two faces one-to-one by a global minimum of their worst station
distances (no per-point face switching). All 10,976 stations matched;
maximum world distance 4.5288390936029406e-15 mm, below the 0.001 mm target.
This is a **synthetic cross-kernel read benchmark**, not a matched kernel
ranking, general industrial interchange test or Parasolid comparison.

Reproduce with an isolated environment containing OCP 7.8.1.1, then:

```sh
cargo run --release --example wx_k100_graph_lens_step_export -- /tmp/wx-step-occt001
python3 tools/occt_graph_lens_reference.py /tmp/wx-step-occt001
```

The Python process generates a per-file JSON report and fails if any expected
fixture, closed topology, validity, relative volume tolerance or 0.001 mm
surface target is missed. OCCT is **not** used by the Rust kernel or its
normal build. [Per-file local evidence](evidence/step-occt001-f694ca00.json).
