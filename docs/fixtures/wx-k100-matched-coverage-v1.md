# B40 — auditable matched-operation category coverage

Run python3 tools/wx_k100_matched_coverage.py --output /tmp/wx-k100-b40
and python3 -m unittest discover -s tests -p test_wx_k100_matched_coverage.py -v.

The aggregator checks the owner-approved WX-K100 protocol's ten category
names and weights, exact B38 geometry/roster and acceptance hashes,
raw-trial schema, metrics, environment fingerprint and recomputed
median/p95/peak RSS. For B36 it checks the original JSONL fixture
fingerprint, published evidence digest, fixed targets and original
source IDs; reconstructs two explicitly modified negative requests;
and reapplies targets to independent recorded boundary/cap/spoke and
external original-boundary measurements. Solver IsDone and self-reported
errors cannot override measured failure.

Each row is a fixture requirement/provider. Actual unique geometry or API
executions are kept separately from requirement observations and timing
trials. Native B36 runs one exact G2 construction per orientation, then
validates at G1/G2; not two solver executions. B38 fifty timing trials
establish five requirements, not fifty capabilities. Expected native
invalid-input refusal differs from returned geometry failing strict
acceptance. B36 OCCT negative requests were refused by preflight WITHOUT
invoking OCCT, counted separately from solver refusal. Valid BRep topology
is separate from failed continuity; native ring-cap shell and OCCT face
are different topology constructions, so no matched topology claim.

Map only selected evidence: P001/P004 mathematical accuracy; P002
continuity and design constraints; P003/N001 topology and trimming;
P004 trim pullback; B38 five timings performance and process RSS (not
general scalability); B36 G1/G2 continuity/trimming and BRep validity.
B36 negative mismatches are refusal evidence, not numerical stability.
Booleans, interoperability and numerical stability are unmeasured in
this selected subset, not a statement that the kernel lacks them. B39
perturbation fixtures are separate transformed-input evidence.

Four B36 matched input/acceptance observations (forward/reverse × G1/G2)
have native passes and actual OCCT returned geometry failing the strict
targets under recorded resolution. Sampling/output topology differ, so
no timing comparison or ranking. B38 native measurements are actual;
unrelated OCCT references unsupported for exact WXPANEL inputs and
Parasolid/xNURBS unavailable. External CSV evidence is attested, not
locally verified runtime.

coverage.json preserves records, input/acceptance/evidence/protocol hashes,
absolute measured values with units/limits, execution IDs and individual
timing. coverage.csv displays per-category/provider observed, measured,
pass/fail/refused/preflight refused/unsupported/unavailable counts,
including overall-operation fail count separate from topology passes.
Do not sum overlapping category counts or turn trial counts/weights into
percentages. Official score and rank always null for this incomplete
selected B36/B38 evidence subset. A complete normative matched suite and
separately approved scoring rule are required to change that.
