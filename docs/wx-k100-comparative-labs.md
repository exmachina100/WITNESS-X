# Independent WX-K100 comparison laboratories

These three opt-in, public-fixture laboratories share the exact accepted
native source **a70c0dbb5ff923701f8cdd7387c90e7b4722b778**, tree
`8845947c3e8318bcc399797e19eabeed8c77a259`, and the original
[protocol](wx-k100-protocol.md). Native fixture execution is separately
recorded in [job 165001714741](https://github.com/exmachina100/WITNESS-X/actions/runs/53280448683/job/165001714741).
They add no Rust/runtime kernel dependency, no benchmark criteria or weight
changes, and no automatic CI registration. They do not establish a formal
WX-K100 score, rank, commercial-kernel parity, or industrial superiority.

| Laboratory | Actual evidence and scope |
|---|---|
| [Stock geometry](../tools/wx_k100_stock_geometry/README.md) ([machine matrix](evidence/wx-k100-stock-geometry-v1/matrix.json)) | INT-001/002/003 and REFINE-001 same-input correctness, with independently validated brackets or coefficient bounds. MAP-001 is a bespoke derivative-mapping adapter using actual stock projection and jets, not an established stock map API. INT-004/005/006, TRACE/SEED/LOOP and EVAL-001 are measured nonmatches of the **named stock route** under the original fixture criteria. EVAL extraction geometry passes; strict requested-value reproducibility differs, not material geometry. Seed/trace/loop stock curve sampling is not the native continuation algorithm. |
| [Class-A and exchange](../tools/occt_class_a_exchange_lab/README.md) | Actual stock TOP-001 and CONT-001 correctness, original public panel diagnostics, selected STEP entity and solid roundtrips, original pcurve/seam evaluation plus separate mathematical proofs. P002/P004 include independent same-law construction, not a stock protected solver. P001 named-style refusal and N001 invalid raw output remain explicit; MIX001 is a non-equivalent unsupported-path diagnostic, not a stock comparative failure. T001 equivalent stock protected mutation remains untested. Low-level entity reads with zero product roots are not high-level transfer; stock roundtrip is not native emitted-file cross-kernel readback. |
| [Direct ACC/TOP](direct-occt-lab.md) | Same-machine direct child-process ACC-001 evaluation and full differential consumer (stock D3 plus independent math), TOP-001 stock classification only. Correctness preflights precede timing pairs; both children pinned to the same nonexclusive CPU, alternating AB/BA. TOP admission and process RSS are explicitly nonmatched; ACC whole-process RSS descriptive. No Python binding within the measured children. |

**TOP-001 is one original correctness fixture.** The separate direct prepared
classifier and Class-A stock replay corroborate it; they are not two
capabilities or duplicate benchmark credit. Historical native execution and
fresh external diagnostics remain different provenance. The final Class-A
guarded source check used actual fixture-only readbacks and a separate verified
clean descendant checkout (the six-path direct laboratory, 8745b968); the
Class-A scripts were a separate overlay. The latter report intentionally says
`descendant_checkout_with_frozen_inputs`, with
`benchmark_checkout_verified=false`, not a fresh native run or the Class-A
source commit. The earlier eight-group actual stock observations predate the
v2 provenance-guard refinement; later targeted guard replay is recorded
separately. No hidden inference from test count, sample count, or category
weight is permitted.

## Lightweight verification

From a checkout carrying the added lab paths, verify archived original source
identities and unit/tamper groups without a stock or native rebuild:

```sh
python -B tools/wx_k100_stock_geometry/verify_archives.py --source-root .
(cd tools/wx_k100_stock_geometry && python -B -m unittest -v test_verify_archives.py)
(cd tools/occt_class_a_exchange_lab && python -B -m unittest -v test_provenance.py)
python -B -m unittest discover -s tools/direct_occt_lab -p test_run.py -v
```

For actual stock runs, use the separately provisioned versions specified by
each lab, and outputs outside the checkout. A clean descendant Class-A
checkout can verify original fixture hashes without claiming the old native
execution occurred there; an uncommitted combined overlay will fail its
dirty-path guard. Use an isolated base plus its fourteen-file overlay if
necessary. A fixture-only readback can verify exact fixture bytes but must
remain labelled as such.

## Reconstruct the isolated direct source checkout

The direct runner **intentionally** refuses a cumulative tree or a different
`--repo`. Preserve this guard. To reproduce its exact six added files,
create a detached local worktree from the accepted base and apply only the
direct laboratory additions. If the combined lab is available as a local
commit, use the following local-only reconstruction; do not publish its
temporary commit:

```sh
BASE=a70c0dbb5ff923701f8cdd7387c90e7b4722b778
COMBINED=<local-combined-lab-commit>
DIRECT=/tmp/wx-direct-isolated
# All six exact paths; no other lab/core files.
git diff --binary "$BASE" "$COMBINED" -- docs/direct-occt-lab.md \
  tools/direct_occt_lab/acc001_occt_direct.cpp \
  tools/direct_occt_lab/measure_process.c \
  tools/direct_occt_lab/run.py \
  tools/direct_occt_lab/test_run.py \
  tools/direct_occt_lab/top001_occt_direct.cpp > /tmp/wx-direct-six-add.patch
git worktree add --detach "$DIRECT" "$BASE"
git -C "$DIRECT" apply --index /tmp/wx-direct-six-add.patch
git -C "$DIRECT" commit -m "Local isolated direct comparison source"
git -C "$DIRECT" rev-parse HEAD^{tree}
# Required exact tree: 43b8e55144740c44606f3078ec6e52c329a10175
```

When reconstructing from the source-only review package instead, use its
`direct-isolated-six-add.patch` in the same procedure. Run the direct
laboratory only from that isolated checkout using its documented input
archive/runtime, or use its pinned historical-binary replay with new
correctness preflights. The complete comparative source-only patch is not
the direct runner's isolated source path. No upstream OCCT implementation
source, headers, binaries, or third-party runtime is bundled here.
