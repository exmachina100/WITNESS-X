# X0.4 high-degree certified curved-solid STEP exchange

Extend the original native graph-lens AP242 round trip from bicubic to
single-span polynomial degree 2–6 supports. The new degree 4–6 path
is narrower than the existing degree <=3 rational projected STEP path:

- Every high-degree support must be a polynomial single Bezier cell,
  with exact strictly monotone separable world-axis projection. The
  existing projected-normal coefficient certificate runs on a permuted
  projection view; no modification to the world-space support.
- Higher-degree pcurves are degree-one equal-weight straight full-domain
  isoparametric sides with exact native corner endpoints. A face has one
  outer bound with exactly four edge uses, no holes. Underlying world
  edge geometry is a line or at most degree-six single-span spline.
  The existing whole-edge homogeneous Bernstein discrepancy check still
  validates each associated world edge. Its floating-point guard is not
  formal interval arithmetic. No higher-degree general rational or
  multi-cell trim fallback.
- Export and import retain exact original knots and world control points,
  original UV pcurves and their domains, shared topology, mm context,
  minimal product/shape association. Re-import sews the actual native
  faces and recertifies the embedded positive-volume lens; no reliance
  on a cached certificate or mesh approximation.

STEP-DEG001 tests 40 distinct native lenses with mixed degrees through 6,
six world-axis permutations, reversed axes, distinct native surface and
pcurve domains, nonlinear separable projection and genuinely curved common
perimeter. Verifies original supports, topology, units, volume intervals,
explicit pcurve lift bound and 49 stations per face. Rejection tests cover
higher-degree rational weights, nonseparable projection, multispan supports,
degree seven and a malformed interior pcurve.

Reproduce optional independent cross-kernel verification separately from
the native runtime:

```sh
cargo run --release --example wx_k100_step_high_degree -- --emit /tmp/wx-step-deg
python3 tools/occt_graph_lens_reference.py /tmp/wx-step-deg --higher-degree
```

No arbitrary degree-six rational trimmed B-rep, complete AP242 product
translation, production automotive model or benchmark competitiveness claim.

## Local independent reference evidence

STEP-DEG-OCCT001 actually ran with OCP 7.8.1.1: 40/40 STEP files read,
closed, BRepCheck_Analyzer valid and exact 1 solid/1 shell/2 faces/4 edges/
4 vertices topology. All 3,920 independently evaluated native-UV stations
across one-to-one matched OCCT faces passed; maximum gap
8.565282493038633e-15 mm. Adaptive analytic volumes were inside every
native certified interval (zero maximum interval exceedance). All 40
native reimports retained exact supports and volume intervals, with
maximum sampled native gap zero and whole-edge pcurve discrepancy bound
3.149115464970e-13 mm. 24 of 40 solids have at least one degree-six axis.
[Per-file results](evidence/step-deg-occt001.json). This is an optional
isolated synthetic reference, not an OCCT runtime dependency or CI
external CAD test.
