# PHOTON-019 experimental native consumer

A standalone **disposable** Rust library and line-delimited JSON command
process for a future WITNESS 3DX optical editing client. No production app,
WASM renderer, or production kernel pin is changed. No fallback geometry.

Profiles are deliberately bounded to native PHOTON-015/016/017/018:
`g2_moving_seam`, `g3_moving_seam`, `g2_three_panel`, and
`g2_oriented_three_panel` (proper signed axes + exactly representable
translation). They inherit the native degree, affine chart, protected
conic, exact dyadic amplitude, hardpoint, visibility and supported seam
constraints. Unsupported surfaces are refused rather than rebuilt.

## Input and lifecycle

The serde public request types are the canonical schema. All commands reject
unknown fields. A document supplies actual complete native world-mm
V-major/U-minor poles, normalized positive weights (max exactly 1), native U/V
degree + knots, actual rational original pcurve loops with normalized
weights, and stable source IDs. Seams use source ID + native edge (not caller
array indices), reversal, order and widths. Selected editable source IDs
specify the native profile order; other supports stay fixed. Views provide
physical calibrated camera origin/right/up/forward, focal/principal pixels,
viewport/depth range, finite world light bar endpoints, ordered pixel
samples, requested fractions and weights, explicit drift and improvement
limits. No manual UV is accepted as a screen hit. Hardpoints remain native UV.

Run: `cargo run --locked --manifest-path adapters/photon-native/Cargo.toml`
from repo root. Each stdin line is one JSON command; stdout one JSON reply
with `ok` and `result` or `error` (code and detailed native diagnostic).
The raw fixture files contain real surface coefficients and concrete camera
stroke sample requests. They can be manually fed without generating
geometry in the consumer. Example using Python standard library:

```python
import json, subprocess
from pathlib import Path
d=Path("adapters/photon-native")
p=subprocess.Popen(["cargo","run","--quiet","--locked","--manifest-path",str(d/"Cargo.toml")],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True)
def run(obj):
    p.stdin.write(json.dumps(obj)+"\n");p.stdin.flush()
    return json.loads(p.stdout.readline())
open_result=run({"command":"open","document":json.loads((d/"fixtures/g3_document.json").read_text())})["result"]
preview=run({"command":"preview","base":open_result["revision"],"edit":json.loads((d/"fixtures/g3_edit.json").read_text())})
assert preview["ok"],preview
committed=run({"command":"commit","token":preview["result"]["token"]})
undone=run({"command":"undo","base":committed["result"]["revision"]})
redone=run({"command":"redo","base":undone["result"]["revision"]})
p.stdin.close();p.wait()
```

Only the in-memory proposal from this process, session + revision + serial,
can commit. The token is an opaque local handle, **not an authentication
credential or persistent cross-process identifier**. One successful preview
supersedes the preceding pending proposal. Explicit `discard` with the same token cancels a preview without moving revision. A failed preview leaves current
geometry unchanged. Native document replay compares its exact source,
request, evaluated physical proof and actual full candidate before applying.
The consumer's preview independently re-evaluates original and candidate
native optical samples and actual candidate ray/world projection, preserving
original/candidate UV and source ID per hit; it returns actual candidate
surfaces and original pcurve topology, source/view audits and measured seam
diagnostics, never a fake display mesh. Undo/redo operate on native geometry,
increment revisions and invalidate pending proposals. Oversized input is
drained as a single refused command; no unknown field can smuggle candidate
geometry into a commit.

Tests: `cargo test --locked --manifest-path adapters/photon-native/Cargo.toml`
and strict `cargo clippy --locked --manifest-path adapters/photon-native/Cargo.toml --all-targets -- -D warnings`.
No production UI integration or unrestricted optical surface editing claim.

The additional raw G2, G2 three-panel and oriented G2 three-panel fixtures
were exported verbatim from the exact previously proven PHOTON-015/016/017
native test constructions (`g2_moving_seam_panels`, `three_panel_network`,
`oriented_curved_network` and their respective calibrated view builders in
`tests/photon_camera_stroke.rs`, ancestor eca79de3). The consumer never
calls those builders; their raw native B-spline coefficients and calibration
are independent admitted JSON inputs. G3 has an independently reproducible
Python exact-dyadic fixture generator. All profiles are replay-tested.

### Measured local native consumer acceptance

Exact raw JSON inputs, independent physically evaluated RMS from original
and committed candidate; two views in each profile (not a count-based score).

| Profile | View A RMS before → after | View B RMS before → after | Native seam center motion |
| --- | --- | --- | --- |
| G2 two-panel | 9.214385249 → 1.7211e-13 | 30.455008409 → 1.5169e-13 | 0.0858042 mm |
| G2 three-panel | 6.923059668 → 1.4494e-13 | 23.010589555 → 1.3694e-13 | 0.0643532 / 0.0482649 mm |
| G2 oriented world | 6.959150179 → 4.3638e-12 | 21.467126731 → 4.7505e-12 | 0.0643532 / 0.0482649 mm |
| G3 two-panel | 0.0044998783 → 1.8634e-13 | 32.89210172 → 3.1766e-13 | 0.0823377 mm |

All four profile requests replayed exactly, undo and redo returned exact
native control nets and original trim loops. Independently evaluated physical
ray lift error ≤9.854e-12 mm across all profiles. The G3 returned shared
curvature-gradient gap is approximately 1.7574e-14/mm² (sampled audit next to
the native whole-coefficient certificate). Actual standalone CLI subprocess
executed open/preview/reject fabricated commit/commit/stale check/undo/redo.
An explicit discard rejects former handle; foreign/tampered handle,
identity mismatch, noncanonical weights, oversized JSON and invalid source
mapping leave document unchanged. Local four tests green, strict all-target
Clippy and fmt green, rustc 1.101.0. GitHub exact candidate gates remain
the promotion criterion.

### Integration command-process evidence

The reconciliation candidate retains the original PHOTON-019 source
history. The added `tests/manual_profiles.rs` launches the actual JSONL
binary separately for all four original raw documents and calibrated
edits. The external command client verifies immutable preview; exact
original source identifiers, rational coefficients, trim loops and
fixed supports; independent before/after physical ray RMS, projection
and source-view no-sacrifice; actual moving G2/G3 seam diagnostics; and
revision-safe commit, stale rejection, undo and redo. Invalid source
selection and caller-supplied candidate commit geometry must leave the
native document unchanged. The library tests remain enabled and the
existing independent optical workflow runs the same command-process test
in release mode. This is a disposable runtime proof, not production
UI or app integration.
