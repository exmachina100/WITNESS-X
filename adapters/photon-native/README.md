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
supersedes the preceding pending proposal. A failed preview leaves current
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
