# WXPANEL-V1 — frozen synthetic automotive panel correctness fixture matrix

Run `cargo run --release --example wx_k100_panel_fixture_matrix` or
`cargo test --example wx_k100_panel_fixture_matrix`. The native executable
prints each stable fixture ID, expected disposition, observed point/jet
stations, validity and each measured metric with unit and fixed threshold.
It exits nonzero for any operation error, invalid output or exceeded metric.
The CSV companion is the frozen human/machine-indexable fixture roster.
Geometry is exact synthetic native NURBS/trim data in millimetres, created
without any vehicle CAD, employer design, protected proprietary benchmark
or third-party reference model.

## Geometry definitions (normative)

- **P001**: 1500×1050 mm hood graph
  z=120u(1-u)+90v(1-v)+18uv, normalized u/v; native domains
  [-2,4] × [3,7]. Construct four quadratic boundary curves from exact
  Bernstein coefficients, reconstruct and compare to the closed form.
- **P002**: two 1100×900 mm adjoining side-panel supports, opposite
  V orientations and native domains [-2,2]×[10,30], [4,8]×[-3,3].
  Original world character line segments trace
  z=480s(1-s)t(1-t), s=x/2200,t=y/900, with x/y endpoints
  (100,250)→(1100,450)→(2100,650). The second has positive rational
  Möbius weights 0.8^i on a degree-4 source. Joint exact guide
  solve requests C2 at the shared seam and fixes the external edges. Equal
  transverse seam widths are 550 in a common 1:2 coordinate (both actual
  panel extents remain 1100 mm); this holds the native ratio exactly at 1.
- **P003**: 1200×700 mm rolled fender graph
  z=60u²+40v²+30uv. Outer radial ellipse centered (.5,.5)
  with radii (.46,.45); inner closed wheel-aperture ellipse centered
  (.5,.42) with radii (.19,.25). Four rational quadratic arcs per
  loop with weights (1,sqrt(.5),1). Verify original source positions,
  the exact ellipse equation and inside/outside topology, using the
  native topological radial-region constructor and full hull-separation proof.
- **P004**: 1500×650 mm body-side graph
  z=50a²+20b²+15ab, a=(u-2)/6,b=(v-10)/10, native
  support [2,8]×[10,20]. Free trim quadrilateral with curved first
  edge UV controls (3,13),(5,12),(7,13), weights (1,.7,1);
  restrict native curve [-1.5,3.5] and lift offset UV (0,.5).
  Compare analytic positions, first jets and second transverse jet.
- **N001**: same wheel-aperture outer trim, impossible inner center
  (.8,.5) with radii (.19,.25), expected rejection because it crosses
  the retained outer trim. Do not substitute a repaired hole.

All numerical tolerances are fixture thresholds for mathematically exact
construction, not a claim of industrial manufacturing tolerance. Source
immutability and positive projected normal are checked where applicable.
Fixture IDs, units, geometry and thresholds are frozen; any substantive
change requires a new version rather than silently editing V1. These
fixtures establish reproducible correctness evidence only. They neither
measure proprietary kernels nor imply a comparative WX-K100 score.
