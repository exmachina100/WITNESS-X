# Scoped OCCT Class-A and STEP comparison lab
Independent, opt-in correctness evidence; **not** a native kernel dependency, CI gate, certification, score update, or timing benchmark.

Original frozen fixture definitions are from accepted WITNESS-X commit `a70c0dbb5ff923701f8cdd7387c90e7b4722b778`, tree `8845947c3e8318bcc399797e19eabeed8c77a259`. Native benchmark execution is separately recorded in [WX-K100 job 165001714741](https://github.com/exmachina100/WITNESS-X/actions/runs/53280448683/job/165001714741). The native source and protocol are not modified. The lab verifies all 17 relevant original files against the SHA256 inventory before and after running. Its manifest distinguishes a fixture-only readback (no Git checkout proof), a Git checkout of unverified ancestry, an exact accepted checkout, and a verified descendant checkout retaining the frozen inputs. When a Git worktree root is available, actual HEAD/tree and ancestry to the accepted base are inspected without writing Git objects or refs. Only an otherwise clean checkout or exact additive lab paths absent from HEAD are admitted; unrelated tracked or nonignored untracked changes are rejected. The source provenance is rechecked after execution. Even an exact clean source checkout is not proof that the historical native benchmark executed on this machine. Transcriptions of original geometry are explicitly not a native emitted-file byte comparison. Pcurve original source literals are extracted verbatim.

## Replay
Use isolated Python environment with pinned versions. No Rust compile or repository changes. Output must be outside repository and empty/nonexistent. Example from repository root:
```sh
python -m venv /tmp/wx-class-a-venv
/tmp/wx-class-a-venv/bin/python -m pip install -r tools/occt_class_a_exchange_lab/requirements.txt
/tmp/wx-class-a-venv/bin/python tools/occt_class_a_exchange_lab/run_lab.py --repo . --out /tmp/wx-class-a-results
```
Use `--group` (repeatable) for a subset, e.g. `--group cont001 --group exchange005-007`. The `source_provenance` and `source_rechecked_after_run` fields disclose which provenance checks occurred. Light source-only tests: `(cd tools/occt_class_a_exchange_lab && python -B -m unittest -v test_provenance.py)`. All group executables are isolated subprocesses in output; logs, inputs, actual generated STEP files, and hash manifest are retained. A zero exit means diagnostic execution succeeded, **not** that every stock path or formal metric passed. The separate non-equivalent path is run only by explicit `--group mix001-non-equivalent`. Original native all-trial timing is historical; no Python/OCCT timing compared.

## Evidence scope
| Group | Actual stock API / separate independent mathematical validation | Explicit limit |
|---|---|---|
| `panel-stock` | P001 stock GeomFill StretchStyle transfinite original boundary; raw named CoonsStyle refusal retained; P003 exact graph and rational ellipse pcurve construction plus BRep validation; N001 raw constructed invalid, crossing detected | No substitute named style or stock construction-refusal claim for N001; original P001 CoonsStyle precondition differs |
| `panel-same-law` | P002 independent rational coefficient constrained solve and P004 exact rational pullback, actual OCCT evaluation/BRep | **Not** stock optimizer or joint solver. Prior observed source weights transcribed, original local native input emitter missing; no regenerated raw input identity claim |
| `top001` | Actual stock BRepClass_FaceClassifier on original rational UV loop; all grid and cardinal classification | No performance duplication |
| `cont001` | Original rational cylinder, actual Geom_OffsetSurface for offsets -20/+25, actual self complete D3 equality and local curvature | Self invariant equality is mathematical; no OCCT optional requested-order report API equivalence |
| `exchange001` | Actual stock Part21 read, StepToGeom/GeomToStep entity roundtrip, exact original rational controls and jets | No serialized stock output or native emitted-byte comparison; high-level product roots zero |
| `exchange002` | Actual stock original synthetic Part21 read and low-level cylinder/line conversion, shared vertex handles and reversed source edge, normalized jets | No high-level solid/product transfer or native byte comparison; roots zero |
| `exchange003-004` | Actual stock AP242DIS high-level write/read of all 56 original boxes and orthogonal material solids. Validity, oriented incidence, signed shells, Euler/genus, mass, every original grid cell occupancy | Separate same-input native and stock roundtrips, **not** native emitted STEP cross-kernel opening. Stock decomposition differs; no deterministic byte comparison |
| `exchange005-007` | Verbatim source Part21 actual low-level entity import, actual original pcurve/world/surface LocalD3 jets, exact Fraction polynomial identity proof, original mixed shell entity handles | **Independent** whole-interval proof, not stock composition certificate. Product roots zero; no actual stock shell transfer or enclosure claim |
| `mix001-non-equivalent` | Named stock BRepOffsetAPI_MakeFilling on the original seed and neighbor faces, actual generated seam positions/curvature and raw errors | Original seed violates documented stock orthogonal-coordinate requirement, proven by derivative dots. Unsupported-path diagnostic only, no score credit or general OCCT failure claim. Nearest returned projection not certified global bound |
| T001 | Native original fixture result in linked CI | Equivalent stock protected single-edge rational trim mutation solver not tested; no substitute |

All thresholds and source geometry are original. Acceptances and limitations must remain separate. Formal comparator WX-K100 remains unset; scope is not competitor superiority.
