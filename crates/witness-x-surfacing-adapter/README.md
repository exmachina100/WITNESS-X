# WITNESS X disposable surfacing adapter (schema v1)
The desktop calls `fill_surface(&FillRequest) -> Result<FillResult, Failure>`
directly through Rust. This crate is separate from the native kernel and
production application. It does not have a document or commit method.
Use `FillResult::require_revision` plus app-owned source identity resolution,
permission checks and a single undo transaction when applying a preview.
No change is made by any call here.

Browser target uses the **same** kernel and typed Rust API. Only the browser
transport uses wasm-bindgen (pinned 0.2.105); no browser runtime in desktop.
All wire geometry coordinates in mm, knots in native parameters; poles
flattened [v][u] (U varies fastest). Revision tokens and source/face IDs are
opaque strings. JSON requests are bounded to 2 MB, unknown fields rejected.
Failure returns a code/message and applicable measured residual, target/unit;
native construction failures do not invent residual measurements.

## Build and run
From this directory, using Rust 1.101.0 or compatible stable:
```sh
cargo test --locked --all-targets
cargo clippy --locked --all-targets -- -D warnings
cargo fmt --check
rustup target add wasm32-unknown-unknown
cargo build --locked --release --target wasm32-unknown-unknown
# Install the exactly matching CLI or use official prebuilt 0.2.105 binary:
cargo install wasm-bindgen-cli --version 0.2.105 --locked
wasm-bindgen --target web --out-dir pkg target/wasm32-unknown-unknown/release/witness_x_surfacing_adapter.wasm
node scripts/wasm-smoke.mjs
# With Chromium and Python installed, exercise the identical web cases in a real browser:
bash scripts/browser-smoke.sh
```
Generated pkg/ and target/ remain untracked. The Node smoke and Chromium HTTP smoke load actual web glue and WASM bytes, not a JS reimplementation. For a browser,
serve pkg/ with the generated JavaScript and wasm file over HTTP and use:
```js
import init, {fillSurfaceJson} from './pkg/witness_x_surfacing_adapter.js';
await init();
const reply = JSON.parse(fillSurfaceJson(JSON.stringify(request)));
```

## Request and response
```json
{
  "schema_version": 1,
  "base_revision": "model-revision:45",
  "method": "ruled_two",
  "boundaries": [
    {"source_id":"edge-a","curve":{"axis":{"degree":1,"knots":[0,0,1,1]},"poles_mm":[[0,0,0],[50,0,5]],"weights":[1,1]}},
    {"source_id":"edge-b","curve":{"axis":{"degree":1,"knots":[0,0,1,1]},"poles_mm":[[0,30,0],[50,30,5]],"weights":[1,1]}}
  ],
  "options":{"normal_direction":[0,0,1],"quality":"high"}
}
```
Methods: two opposite ruled curves (optional second reversal); four
compatible rational loop curves bottom/right/top/left in order (top and
left reversed by adapter); N-side projected-straight closed loop (base fan
or concave ear closure, optional reduced quad alternative); planar loop
with explicit orthonormal plane frame; spatial loop with the same plane
frame, `spatial_center_uv` and `spatial_inner_scale` for bounded star-shaped
projection, returning a native ring and trimmed cap with explicit join
indices. Ruled/four-patch mixed edge matching selects per-edge G0/G1/G2
and a fixed neighbor. Two-edge matching may adjust only its generated
side rails, preserving both picked source curves. Numeric corner refusal
reports source tangent-plane conflict and theoretical unavoidable residual
(no silent downgrade). Neighbor `kind: "grid"` includes native edge and
span; `kind: "trimmed"` includes ordered trim `rings` (outer then holes),
selected ring/arc/span and transverse `uv_offset`. The trimmed path admits exact multi-knot-cell strips with monotone
parallel knot-line crossing and explicit continuity checks. Both accept optional
mapping (widths, scale, acceleration, shear); reversal is relative to
the supplied source boundary curve. Guides specify source_id, curve,
direction (u or v), fixed coordinate, native span and reversal;
explicit floating partial iso paths are supported. Guided fitting uses
flatness, tension and quality, preserving required boundary jets.
Explicit flatness/tension and Natural, Normal, Next and Adjacent flow
choices work on admitted single rectangular supports even without guides.
Flow choices are deterministic reference-shaping controls, not commercial
flow parity. Projected guides accept source_id and a single-span polynomial or rational curve on
an admitted affine chart, including open, curved and closed floating
paths, and return UV control poles, normalized positive weights, source domain and minimum composed denominator. Mixed
isoparametric + projected constraints explicitly refuse until a joint solver
is available. No unrestricted trim, arbitrary 3D loop or guide claim. Native unselected edges and neighbor
surfaces stay protected; final neighbor derivatives independently evaluated.

Success returns actual NURBS control nets/axes/weights, trim arcs where
applicable, explicit source IDs and parameter spans on each native output
patch/trim, physical sampled residuals, normal guard and warnings. Curves
are evaluated independently against output geometry, no tessellation or
silent healing. Quality varies independent validation stations and the minimum guide solver degree, not a certified industrial quality optimum. Hard distance <=1e-8 mm and G1 <=0.1 degree
are preserved even if satisfy_tolerances is false; tighter user tolerances
are applied when true. This is a restricted construction and preview ABI,
not a completed xNURBS parity claim or S08 exit.

For non-star concave spatial loops, method concave_spatial_loop takes a plane
frame and optional inner scale; returns deterministic region caps, original
source edge maps, and explicit G0 shared diagonal reports. Higher internal
continuity is not implied.

When closed_loop is requested with original grid neighbors, the bounded
corner-fan solver takes independent per-edge continuity and optional
spoke_continuity orders. Its original split source spans and fan_joins
are returned explicitly; mixed trim sources and unproved map constraints
remain unsupported. Two vertical retained planar neighbors may use exact
Hermite construction with bridge_regularity containing a separate positive
spatial normal bound even when the reference projection degenerates on
VMin or VMax. This is not an arbitrary global injectivity certificate.

Automatic corner map inference is explicit: mapping.infer_corner_map true
for G1/G2 when actual exterior traces are locked (four-side corner or each
N-sided half). It preserves selected native spans and returns inferred map
and endpoint evidence; it does not claim an arbitrary nonlinear map. A
trim can use an actual collar or bounded auxiliary jet extension, reported
via used_auxiliary_jet_strip. Auxiliary strips preserve only the requested
original boundary jets, not off-trim source-equivalent geometry.

Projected guide evidence includes native UV degree, knots, normalized
weights and each exact native span's weighted UV map and residuals.
Multi-span open/closed guides in the admitted affine chart are solved
jointly, not sequentially. For concave_spatial_loop, optional
concave_diagonal_continuity G1 jointly clears compatible internal triangle
seams while preserving the native exterior, projected coordinates and
original G2 trimmed cap joins. It is a bounded unit-weight coordinate-
aligned profile; G2 diagonals and arbitrary rational regions refuse.

### Explicit incompatible-corner approximation (preview only)

The strict `fill_surface` / `fillSurfaceJson` API is unchanged. For a refused
four-sided Coons patch whose requested G1/G2 grid-neighbor tangent planes
conflict at an immutable shared corner, a separate explicit call
`propose_corner_approximation(&request)` or browser
`proposeCornerApproximationJson(JSON.stringify(request))` may return an
`approximation` response. No other failure is automatically relaxed.

The proposal retains the original strict refusal, conflicting source IDs,
paired endpoint indices and independently measured half-angle lower bounds,
an actual regular G0 fill constructed using unchanged source geometry,
and per-edge requested versus guaranteed achieved order. Independent
endpoint-inclusive samples measure the original neighbor distance, normal
angle and shape-operator gap (at least 65 stations per edge); these sampled
metrics are not global continuity guarantees. Even if the returned G0
surface has a small sampled angle, it is not represented as higher-order
success. The strict preview session does not accept this proposal as a
successful original command. Commit requires a separately explicit revised
lower-order request through the normal revision-safe session API.

### Final original-source tolerance audit

The final adapter audit retains uniform quality stations and now includes
all mapped source/output/neighbor grid or pcurve knot spans, exact knots
and adjacent representable left/right samples, including reversed spans.
Per-span density scales with spline degree and quality. Intervals near
thresholds or with significant sampled variation receive at most two
additional bisection levels; the hard original tolerances are unchanged.
Requests exceeding explicit station or control-visit budgets refuse rather
than silently skipping samples. Independent neighbor station counts appear
in each boundary report.

For trim-support knot crossings, rational linear pcurves supply direct
crossing stations; admitted simple Bezier crossings supply bounded native
isolation brackets. Unresolved nonlinear crossings are disclosed in a
warning rather than represented as complete coverage. All resulting
boundary residual numbers are sampled evidence, not a global deviation or
continuity certificate.

### Ranked native quad alternatives preview

`preview_ranked_quads(&RankedQuadPreviewRequest)` (desktop Rust),
`preview_ranked_quads_json`, and browser
`previewRankedQuadsJson(JSON.stringify(request))` use the native
`boundary::rank_quad_layouts` exactly. See
`tests/fixtures/ranked_quad_request.json` for a full request: original
source curve IDs, native curves, opaque document revision, normal,
distance limit, patch budget, minimum sampled normalized Jacobian and
requested shared continuity. The dedicated typed boundary input supports
only G0, with no neighbor-field coercion; higher original or shared
continuity refuses explicitly. Constraints and response control-point
budgets are hard limits, not rank preferences.

A distinct `status: "ranked"` response returns actual native patch control
nets, knot vectors and weights for each rank; original stable source IDs
and complete source-interval-to-grid-side mapping; regions, canonical
shared diagonals with both mapped sides, and actual full native spoke
sides. Region/diagonal vertex indices refer to original boundary starts,
and their accompanying IDs identify those source curves, not invented
persistent vertex IDs. All patch indices are candidate-local. Actual
native projected-normal certificates are retained; normalized Jacobian
and positional residuals are sampled evidence. No result claims G1/G2,
global optimum, or commit. The application must separately verify current
revision and persistent source IDs; this endpoint does not mutate a
document or replace production app behavior. The existing strict fill,
quad switch and preview session are unchanged.
The same explicit approximation endpoint also admits a bounded curvature-only
case: two selected G2 grid edges with a common tangent plane but incompatible
world shape tensors at their immutable corner. If an independently measured
half shape-operator gap exceeds the hard G2 tolerance, only the implicated
G2 edge requests may be proposed as G1. The actual lower-order strict solver
must satisfy every original positional and remaining continuity constraint
with unchanged mapping and geometry; if G1 fails, the proposal refuses
without a G0 fallback. The response adds curvature-corner source IDs,
original endpoint indices, shape-operator lower bound and measured actual
endpoint shape-operator residuals. Unselected G0 sources without retained
neighbor supports still have strict original-edge mappings in the returned
geometry, but no fabricated differential measurements. All metrics are
endpoint-inclusive sampled evidence, not global continuity certificates.
