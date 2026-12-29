# X0.4 native AP242 fused graph slab interchange

`export_fused_graph_slab` writes the actual fused native manifold shell
as AP242 with product/shape records, original full-rectangle NURBS
supports, exact polynomial 3D edge curves and explicit paired native
pcurves. It returns the original native-output to STEP face, edge,
vertex and pcurve entity mapping, plus explicit original source
cell/face, cell/edge and cell/vertex-to-STEP identity metadata. These
source maps are exchange sidecar data, not proprietary STEP entities;
a generic reader need not preserve the caller's original cell indices.

`StepFile::fused_graph_slab_solid` independently reconstructs the
enclosed body from the actual STEP file rather than trusting a
writer-generated certificate. The bounded profile is 2–32 disjoint
projected rectangular graph-slab cells, with degree <=6, single-span
unit-weight polynomial native supports, full rectangular native face
bounds and exact conformal shared walls. Group original parsed graph
supports by projected rectangle, build and prove each positive cell
from its lower/upper graph pair, and fuse independently using canonical
exact full-wall fusion. The importer requires a closed orientable genus
zero original STEP shell of the exact resulting topology.

Every original STEP face must match one reconstructed exterior support
exactly (native pole coefficients, knots, domains and weights) with
the correct sense. Every original native oriented UV arc, parameter
interval, and corresponding original STEP edge and vertex must match
bijectively. Independently retrieve both explicit PCURVE records and
the EDGE_CURVE's actual 3D spline; require exact full native pcurve
coefficients and exact normalized edge control polynomial (including
orientation), not merely tolerance agreement. A reconstructed shell with
different or missing original faces/edges is refused, not silently
substituted. Certified volumes derive from actual reconstructed
positive cells and their disjoint interiors. The exporter independently
reimports and validates before returning.

Current profile requires AP242 and mm length units, native unit weights,
full rectangle bounds and the exact native parameterization used in
the conformal fused-slab writer. No arbitrary native trimmed B-rep,
general shell healing, reparameterized external walls, arbitrary STEP
product/assembly semantics or generic AP242 conformance claim.

## Local acceptance

Test-first E0432/E0599 confirmed the fused-shell API was absent. With
implementation, `cargo test --offline --test step_fused_graph_slab --
--nocapture` passes both tests. An actual curved crossing union shell
and three-cell L-shaped fused shell are exported as AP242 and
independently reimported: 10/14 faces, 20/28 edges, 12/16 vertices,
closed genus-zero topology. Exact analytic volumes of 9/6 mm³ fall
inside the independently reconstructed intervals with a maximum width
of 5.506706202141e-14 mm³. Across 600 independent off-grid original
versus imported support evaluations the measured gap is zero.
Across 432 independent STEP paired edge lift evaluations the maximum
gap is 8.881784197001e-16 mm. All source maps, original native support
and UV loop coefficients, native parameter intervals and pcurve entity
identities are checked. A flipped original ADVANCED_FACE sense is
refused. A 2e-10 mm perturbation of an interior 3D edge control
coefficient is also refused even though the generic STEP topological
shell validator still accepts that input under its tolerance.
Strict Clippy (`--offline --lib --test step_fused_graph_slab -- -D warnings`) and `cargo fmt --all -- --check` also pass; the final exact source was rerun after lint-only cleanup.
