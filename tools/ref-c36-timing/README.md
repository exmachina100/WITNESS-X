# C36 bounded route timing — separate research evidence

This is **not** a change to WX-K100 criteria, score, ranking or frozen case dispositions. The six existing C36 matched physical Boolean cases are the workload. Native uses the scoped `graph_slab_crossing_boolean` / `graph_slab_crossing_difference` interface with a known crossing axis and cut station; OCCT `BRepAlgoAPI_Fuse/Common/Cut` receives the original operand STEP B-reps and discovers topology. The two result semantics and original geometry match, but the algorithms receive **asymmetric prior information**. The timings describe these named routes only. No generalized kernel speed ratio, competitor rank, Parasolid claim, scalability conclusion or allocation-only memory comparison is implied.

## Reproduce without altering frozen source or outputs

- Check out the exact public verified source checkpoint (current measured integration `51636f5b098104b521420ffc6b49c9048553fde9`). The measured optimized library was retained from the independently verified local source `9a3c1ef5648f07f9de43433d892db7675d9a9385` and its remote source mapping `bcbb5dfdd59bbe885a3644ca9d62a9003cae082c`; registration adds workflow branch filters, not geometry. Exact release artifact SHA256 and original frozen input inventory are in the evidence.
- The frozen C36 native producer blob must be `0f7331db91b3b27fcd02d3478ec831759e524431`; the original OCCT comparator blob must be `8ae5cd1a29aef344bcef42352767c3a231bbdf13`. Do not edit either. Generate a temporary timing-only emitter from the first with the exact insertion script, and call the second unchanged via an instrumenting wrapper.
- Use the complete frozen C36 artifacts (four original operand STEP files, six actual native result STEP files, manifest, native stations and original independent report) from the same verified source build. Copy, never overwrite, the evidence. Every trial requires exactly the same 12 native output files, byte for byte. External STEP writer timestamps are naturally unstable: the baseline here reproduced the exact preceding full comparison report metrics and station hashes, and all external STEP differences were its timestamp header only. Preserve the raw new hashes rather than normalize files.
- Pin Rust 1.101.0, actual OCCT cadquery-ocp 7.8.1.1.post1, Python 3.12.16, NumPy 2.3.5 as installed in the measured environment. Earlier C36 documentation specified NumPy 2.2.6; neither original C36 comparator nor its shared reference helper directly imports it. This run reports its actual versions; do not attribute changes to the old environment.
- Use one specified CPU affinity for both providers. The full comparator baseline captures actual OCCT BRep binary serialization **before** postvalidation and verifies it remains identical afterwards. The unchanged comparator independently verifies actual OCCT operation and native results using all original bidirectional trimmed-face position stations, analytic classifications, volumes, inventory, closedness and validity. No STEP output is passed back as an operand to either Boolean.
- Every timed fresh OCCT trial invokes the same actual original A/B import and unmodified OCCT operator, performs the original `inspect` validation, and requires actual **byte-identical BinTools serialized BRep** before and after inspection to the fully validated baseline result. A serialization difference, geometry mismatch or failed assertion stops the run; never substitute a hash from a native result or skip failed cases to obtain timings. This exact invariant, plus actual native byte equality, avoids repeating the expensive full baseline face-distance audit on structurally identical shapes. It is not a replacement for the frozen comparator itself.
- Three alternating fresh process warmups precede ten alternating fresh process measured pairs. Both providers sequentially execute all six original cases per process; no parallel paired run. The per-case operation timer starts immediately before actual operator call (native inherent validation included; OCCT constructor + IsDone + Shape) and stops at actual returned result. Setup and validation are separate: native pair construction, operand export, postoperation source-station validation + native result STEP export; OCCT operand import + inspect, postoperation inspect + actual BRep binary equality. Whole-process times/RSS include these **different** setup/validation/import/runtime scopes. Linux child `wait4` peak RSS is process high-water, including interpreter/runtime/loaded libs, not kernel allocations. P95 is nearest rank over 10 measured observations (maximum). Warmup processes are excluded; OS caches remain warm and CPU frequencies/other cloud load are not locked.

Example commands (existing verified optimized rlib, Linux):

```sh
# REPO and FROZEN point to exact public source and preserved existing C36 results.
# RLIB is the independently verified optimized witness_x artifact.
# TOOLSDIR points to this isolated research comparator folder.
test "$(git -C "$REPO" hash-object tools/occt_matched_curved_boolean.py)" = 8ae5cd1a29aef344bcef42352767c3a231bbdf13 || exit 1
mkdir -p "$WORK" "$WORK/baseline"
cp "$TOOLSDIR/"*.py "$TOOLSDIR/measure_child.c" "$WORK/"
python "$WORK/instrument_native.py" "$REPO" "$WORK/native.rs"
rustc --edition 2021 -C opt-level=3 --extern witness_x="$RLIB" "$WORK/native.rs" -o "$WORK/native"
cc -std=c11 -O2 -Wall -Wextra -Werror "$WORK/measure_child.c" -o "$WORK/measure_child"
for a in 0 1; do
  for k in a b union intersection difference; do
    cp "$FROZEN/axis$a-$k.stp" "$WORK/baseline/"
  done
done
cp "$FROZEN/manifest.csv" "$FROZEN/native-samples.csv" "$WORK/baseline/"
# CPU is an explicitly allowed logical core. Both providers use it.
taskset -c "$CPU" python "$WORK/occt_baseline.py" "$REPO" "$WORK/baseline"
python "$WORK/run_trials.py" "$REPO" "$FROZEN" "$WORK/baseline" "$WORK" "$WORK/trials" "$CPU"
```

The comparator, native kernel, runtime dependencies, roadmap and score stay unchanged. The result is additive, scoped performance evidence, not a new scored benchmark.

## Actual result — all 13 paired trials accepted

The original C36 six-case correctness comparator passed with unchanged summary, per-case and operand metrics: 2,322 forward + 2,150 reverse trim stations, 1,656 analytic classification stations. Maximum native→OCCT 9.9301366e-16 mm, reverse 9.4205548e-16 mm; maximum reference analytic volume discrepancy 2.0090596e-12 mm³. Every timed native trial reproduced all 12 original file bytes, and all 78 independently recomputed OCCT shapes were binary-identical to the actual fully validated in-memory reference, both before and after unchanged inspection. All three warmups and ten measured pairs passed. No failed trial timing is used.

| Scoped six-case phase | Native specialized median / p95 | OCCT general route median / p95 |
|---|---:|---:|
| Operation calls only | 53.227 / 85.145 ms | 8,996.074 / 9,980.451 ms |
| Setup (different representations) | 3.932 / 6.188 ms | 230.954 / 492.251 ms |
| Native operand export | 42.146 / 101.960 ms | not applicable |
| Post-validation (different scopes) | 174.148 / 370.222 ms | 88.123 / 145.050 ms |
| Whole fresh process | 282.764 / 571.199 ms | 12,310.063 / 14,214.969 ms |
| Whole-process peak RSS | 3.316 / 3.316 MiB | 267.814 / 268.051 MiB |

These are separately measured **route descriptions**, not a speed ratio or normalized memory comparison: the specialized native solver gets the crossing axis/station known beforehand, whereas the OCCT general operation discovers it. Native emits original stations and STEP results, OCCT includes Python/runtime and actual binary-equality proof, so the full process and validation scopes differ. One fixed model size cannot establish scaling. Raw per-axis/per-operation values and all trial data are retained in separate JSON evidence. The complete original independent comparator report with fresh raw artifact hashes is retained; earlier frozen evidence is untouched.
