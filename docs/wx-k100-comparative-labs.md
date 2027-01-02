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
| [Direct ACC/TOP/BOOL](direct-occt-lab.md) ([BOOL-001 measured matrix](evidence/wx-k100-direct-bool-v1/matrix.json)) | Same-machine direct child-process ACC-001 evaluation and full differential consumer (stock D3 plus independent math), TOP-001 stock classification only, and BOOL-001 fixed orthogonal full-task comparison (native specialized orthogonal grid vs stock general BRep including actual BRep and independent exact lattice boundary/manifold validation). Correctness preflights precede timing pairs; both children pinned to the same nonexclusive CPU, alternating AB/BA. TOP admission and process RSS are explicitly nonmatched; ACC whole-process RSS descriptive. No Python binding within the measured children. |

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
python -B -m unittest discover -s tools/direct_occt_lab -p 'test*.py' -v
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
`--repo`. Preserve this guard. To reproduce its exact nine added files, including the offline BOOL-001
evidence verifier, create a detached local worktree from the accepted base and apply only the
direct laboratory additions. If the combined lab is available as a local
commit, use the following local-only reconstruction; do not publish its
temporary commit:

```sh
BASE=a70c0dbb5ff923701f8cdd7387c90e7b4722b778
COMBINED=<local-combined-lab-commit>
DIRECT=/tmp/wx-direct-isolated
# All nine exact paths; no other lab/core files.
git diff --binary "$BASE" "$COMBINED" -- docs/direct-occt-lab.md \
  tools/direct_occt_lab/acc001_occt_direct.cpp \
  tools/direct_occt_lab/bool001_occt_direct.cpp \
  tools/direct_occt_lab/bool001_replay.py \
  tools/direct_occt_lab/measure_process.c \
  tools/direct_occt_lab/run.py \
  tools/direct_occt_lab/test_bool001_replay.py \
  tools/direct_occt_lab/test_run.py \
  tools/direct_occt_lab/top001_occt_direct.cpp > /tmp/wx-direct-nine-add.patch
git worktree add --detach "$DIRECT" "$BASE"
git -C "$DIRECT" apply --index /tmp/wx-direct-nine-add.patch
git -C "$DIRECT" commit -m "Local isolated direct comparison source"
git -C "$DIRECT" rev-parse HEAD^{tree}
# Required exact tree: 03358da52f7323d89a4a362af03450125cdce6fd
```

When reconstructing from the source-only review package instead, use
the complete nine-path direct-only patch in the same procedure. The prior
six-path version remains reproducible from published combined lab
`04c8fc9c5766842fe83f985bda6f9ee7d8b15576`, applying only the original
six direct paths (omit the three BOOL files), with exact isolated tree
`43b8e55144740c44606f3078ec6e52c329a10175`. The existing strict source
guard accepts exactly the six-path or nine-path roster, not arbitrary
laboratory directories or a combined checkout. Run the direct
laboratory only from that isolated checkout using its documented input
archive/runtime, or use its pinned historical-binary replay with new
correctness preflights. The complete comparative source-only patch is not
the direct runner's isolated source path. No upstream OCCT implementation
source, headers, binaries, or third-party runtime is bundled here.

## Fixed orthogonal Boolean comparison (BOOL-001)

The independently validated direct stock and native paths each executed all
19,968 operations across six alternating full-process pairs after a separate
full correctness preflight. The native specialized orthogonal regularized
grid path and the stock general BRep route both include input construction,
actual representation-specific topology/manifold validation and exact
analytic area/volume and classification checks. The stock path additionally
performs BRep validation and independent exact lattice boundary validation.
This scope includes the cost of those validation choices; it is not a
like-for-like isolated solver microbenchmark. On the same nonexclusive AMD
EPYC 7763 CPU8, the descriptive medians of per-process 256-operation batch
medians were 16.402681 ms native and 2316.7853825 ms stock, approximately
141x only on this named bounded orthogonal workload. Medians of per-process
p95 were 21.8612545 and 2713.601385 ms. Whole-process RSS is recorded as
representation/loader/library-inclusive, not a memory superiority or
geometry allocator claim. No extrapolation to arbitrary curved Boolean
operations, commercial-kernel rank, or formal WX-K100 score follows. The
[machine matrix](evidence/wx-k100-direct-bool-v1/matrix.json) preserves
sanitized actual pair aggregates and immutable archive SHA-256 identities.
Offline BOOL replay checks both original immutable archives without
executing a binary or making a new measurement; the fresh paired run is a
separate recorded operation.

## Fixed rational intersection comparison (INT-001/002)

The [sanitized measured matrix](evidence/wx-k100-direct-int-v1/matrix.json)
records a mixed result from six complete alternating AB/BA pairs per
original fixture, after independent full correctness preflights. Each
provider passed 9,984 line roots, 9,984 matched graph roots, and 4,992
finite segment hits. Median of per-process batch medians (native versus
stock direct): line 1.0371585 / 0.3846955 ms (stock about 2.70x faster),
graph 1.0626745 / 1.940953 ms (native about 1.83x faster), finite edge
1.224706 / 0.556551 ms (stock about 2.20x faster). Median of process
p95 respectively: line 1.5429955 / 0.606873 ms, graph
1.1782245 / 2.0596295 ms, finite edge 1.385807 / 0.614206 ms. These
are separate 64-case batch timings on the same nonexclusive AMD EPYC
7763 CPU8, not pooled speed measurements.

The stock route is actual stock Geom2dInt_GInter point intersection
plus an independent outward bracket adapter, including whole finite
curve-bracket projection validation. The native route uses specialized
floating Bernstein sign/margin isolation and subarc hull validation;
it is not a rigorous general interval certificate. The stock adapter's
additional validation cost is included; the two paths are not a
neutral isolated solver primitive and stock itself does not return
certified brackets. Native bracket maxima are narrower on these fixed
cases: line 5.820766091347e-11 and graph 7.275957614183e-11 versus stock
8.000022866383e-11; native finite segment 2.425029066444e-10 versus
stock 8.000000106811e-9. Both satisfy unchanged frozen thresholds.
Independent Fraction preflight checked 4,160 actual stock roots/hits,
including exact endpoint signs and whole finite projection. Whole-child
RSS is representation, runtime and loader-inclusive, not allocator-only
or a general memory comparison. No extrapolation to arbitrary curved
intersection capability or commercial-kernel rank, no new formal score.

This public matrix is a sanitized actual aggregate with raw-child
hashes and immutable source/preflight/pair archive SHA-256 provenance.
The direct comparator source, actual build commands, complete raw
process logs, and independent Fraction proof are archived separately;
this addition does not itself provide a reproducible direct child build
or a fresh run. It does not change the existing direct ACC/TOP/BOOL
source checkout, replay roster, or reconstruction recipe.
