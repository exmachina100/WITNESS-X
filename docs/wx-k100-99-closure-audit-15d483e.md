# WX-K100 — evidence closure toward 99 (2026-12-31)

**Decision aid, not a new rubric or score.** Current public integration was
verified at `15d483e821f71fae927fa79346b3c6693d72b186`, tree
`ba39b54a3c6250fe7f06584a7fcf7e4241dc309e`. The last owner-approved target
is **WX-K100 ≥99/100** and, separately, WX-D100 100/100 (PLAN.md §2026-12-28).
The earlier 98 aspiration was superseded. All ten original weights, all
acceptance limits, all 15 research objectives, original fixture identities,
and existing release gates remain untouched.

## The actual gap in the claim

The provisional 97/100 is the internal planning rating documented in
[x04-next-forty-capabilities.md](x04-next-forty-capabilities.md). It is not
the value of an executable comparative scoring formula. The committed
[protocol](wx-k100-protocol.md) is explicitly an initial harness, and each
category in `docs/evidence/wx-k100-matched-coverage-v1.json` still has
`normative_complete=false`; the weights are metadata, not calculated
points. That report, the additive coverage/stability reports, selected core
evidence v2/v3, and frozen operation v2 all leave official score and rank
null. No arithmetic such as 97 + two tests, 16/19 ×100, or awarding the
15-point category for a single positive result is legitimate.

The frozen selected modeling-operation runner
`tools/wx_k100_frozen_operation_suite_v2.py` retains exactly 19 identities:
12/13 original and 4/6 supplemental accepted matches (16/19 overall).
At the current SHA the exact post-promotion CI is still in flight; prior
verified frozen dispositions and all source guards are unchanged.

| Frozen nonmatch | Interpretation | Action |
|---|---|---|
| C37 / `quarter_collapse` | Singular signed normal offset, native correctly refuses; independent provider produces singular output. | Retain refusal. Test correct boundary/singularity diagnosis, not fabricated regular material. |
| G20 / `G20-zero-refused` | Zero/invalid prism, both refuse. | Retain refusal. It is not a missing positive construction, nor an accepted modeling pass. |
| G18 / `G18-offset-refused` | Legacy coaxial API correctly refuses eccentric axis mismatch, independent runtime accepts positive Difference. | [Separate exact original-input proof](https://github.com/exmachina100/WITNESS-X/tree/44c76493e1723dc72dfa8b0b2f284930361edd17) uses existing eccentric Difference route, native/OCCT actual valid genus-one output. Independent result matches the physical case; frozen legacy route remains unchanged. No duplicate geometry work or hidden reclassification. |

Including G18's separate evidence, 17 of the 19 historical case geometries
have a separately demonstrated accepted route, and the remaining two are
negative/inadmissible constructions. Do not rewrite frozen runner to 17/19
or count negative refusals as positive geometry. This selected inventory
does not assess all ten categories.

## High-impact category gaps and existing gates

The weights below are fixed importance, **not missing points**. A category
covering multiple aspects of the same operation must not multiply test or
station counts. Each lane must use original input geometry, input units,
declared tolerance, actual kernel operation (not STEP-reading the other
provider's result), and independent residual/topological checks.

| Original category / weight | Existing fixed case IDs or evidence | Highest-value outstanding proof / single owner lane |
|---|---|---|
| Mathematical accuracy **10** | ACC-001 rational quarter cylinder; EVAL-001, REFINE-001, MAP-001; bounded native affine/quadratic SSI | Run same source poles/knots/weights/domains and all requested derivative orders in independent providers. Original ACC-001 radius/axial/curvature thresholds unchanged. Prove translated/scaled/refined source invariance and near-singular failures without numerical snapping. Native math/benchmark evidence lane; Carbon owns SSI, below. |
| Surface continuity/fairness **15** | BOUNDARY-MIX001, BOUNDARY-SP001, BOUNDARY-V001, BOUNDARY-T001; J17/J18; four original B36 G1/G2 requirements show native pass and OCCT fail but unequal construction/sampling, not ranking | **Independent G1/G2 successor** [ff0d494](https://github.com/exmachina100/WITNESS-X/tree/ff0d494dbe8807750a2d7b5638f5ec73d0a592c8) fixes genuine original-source parameter-correspondence error. Complete its exact gates and compose; broaden valid nonplanar/multi-cell trims, mixed per-edge orders and guide/N-sided corner joins. Require original selected edge G1 ≤0.1°, explicit G2 shape-operator ≤1e-7/mm on admitted proof, G3 separately validated, strict boundaries and protected inputs. A knot-coincident selected-edge one-sided limit is not a whole-face corner certificate. Keep intrinsic fairness/curvature and visual highlight checks separate from station continuity. Claude Class-A owner, not Carbon/Neon. |
| Topology **15** | TOP-001 analytic UV classification, TOP-002 implicit partition, TOP-003 two-shell cavity; INT-TRACE001/SEED001/LOOP001/PCURVE001; J01–J10 | General positive rational independently charted SSI and full branch discovery; separate actual trim arrangement, classification and manifold sewing. Include disconnected and tangential components, original paired UV, all branches or explicit unresolved, immutable source faces and exact topology/closedness/orientation/genus. Carbon SSI owner first (intersection proof), then main kernel owner J06–J10 (arrangement/solid). No duplicate trace/containment implementation or sampled display proxy. |
| Booleans **10** | BOOL-001 exact orthogonal; C36 six original curved operations; G18/G20; J04–J10; bounded true-scale 4500 mm arch and 32 sequential holes | Current near-bore classification closes only horizontal two-cap extrusions, not arbitrary oblique curved solids. Reproduce positive true-scale oblique and nested/near-contact operations; all Union/Difference/Intersection permutations, original face/trim identity, closed material/cavity, independent analytic and OCCT volume/area/centroid/classification. Maintain old strict and opt-in contracts and no implicit scaling. Main/near-bore kernel owner; app consumer replays original requests on verified pin without changing private baseline. Carbon supplies certified SSI components only. |
| Blending/offsetting/trimming **10** | CONT-001 signed local offsets; C37 offsets; B36 original trimmed matches; J13–J16; native rolling and rotational shoulder profiles | True normal offsets and rolling contact on broader original rational supports, nonuniform radii and multi-edge corners; certify offset, focal collapse and self-contact; compare actual default operator results and separate tight-mode results. Current J14 circular-meridian/double-spherical shoulder default OCCT landmark mismatch ≈1.73e-5 mm > existing prospective 1e-6 gate, explicit tight-mode pass is not default parity. Do not relax gate. Existing rolling/fillet owner, after general SSI as required, no competing P4/P5 healing. |
| Performance **10** | PERF-001 guarded 20-patch, B38 50 debug/50 release native observations; C39/J23 native scaling and bitwise optimization evidence | **Identical-operation comparison missing.** Alternate providers on same runner, frozen inputs, same admissible guards, fixed release versions, common trial schedule and validation. Report wall median/p95, setup separately, CPU seconds, operation/validation scope, no speed for incorrect outputs. Native-only baseline/candidate speedups and debug quick trials are explicitly not commercial ranking. Independent comparator / performance lane (P0/P1), no geometry edits. |
| Numerical stability **10** | B39 WXPANEL stability 20 explicit variants with repeats, original singular/unsupported negatives; exact SSI sub-tolerance branches; original native refusal tests | Keep B39 exact variant inventory, run geometrically identical scale/translation including near-contact at large offset, repeated seeds/order changes and invalid inputs; require deterministic typed outcomes, physical residual limits, no silent corruption or loss of true micro-loop. Compare original source arithmetic, not idealized geometry. Native math/robustness owns predicate proof, main owner tests solid and tolerance behavior, independent comparator records. |
| Design intent/constraint preservation **10** | INTENT-001 guarded solid transaction, PERF-001 protected poles and exact undo; B30–B32, B39 | End-to-end edits over actual admitted trimmed and multi-shell inputs: exact protected source IDs/geometry, proposed changes within declared bounds, stale refusal, atomicity/undo/redo and deterministic regeneration. Compare only equivalent workflows or mark peer contract unavailable, not a failed commercial kernel. Main transaction/consumer lane; keep independent WX-D100 Photon, Genome etc. points out of this index. |
| Interoperability **5** | EXCHANGE-001–008 native geometry/STEP shells, actual OCCT XDE readbacks; J21–J22 | Neon owns original AP203/AP214/AP242 curved topology/editable bridge, unit/context/pcurve/source bound, assembly/PMI retention; integrate actual countersunk proof only after red comparator issue is corrected and independent source gates pass, then broader edited valid source-to-STEP-to-independent-reader with ≤0.001 mm surface, unchanged topology/orientation/native rational data and explicit loss reports. C39 eight-bore exporter currently refuses admitted orthogonal shell >128 faces (positive scaling gap): coordinate a bounded exporter fix with Neon, not silent cap increase or smaller substitute. No proprietary runtime/XT dependency. |
| Memory/scalability **5** | C39 tiers 1/2/4/8 refinement/Boolean/STEP, J23 mass, indexed-grid, open-trim evidence; optional certified display isolated | Measure fresh child process peak RSS on common hardware/timed valid workloads, same complexity tier and operation semantics; unsupported tier remains explicit/no timing or memory credit. Existing J23 native optimizations are valid limited evidence, not full-kernel comparison. Resolve positive eight-bore STEP tier with Neon; use same benchmark lane for broader measured model size. Certified display P3 is separately scoped and currently not general native geometry or CAD score evidence. |

## Dependency-ordered execution (no duplicate assignments)

**Stage A — freeze the verified source and correct concrete positive gaps.**
Wait for exact current near-bore integration gates; independently verify
the already-open parameter-map successor and source-specific branch CI.
Replay original frozen v2 16/19 and separate G18 route (do not create a
new G18 implementation). Main kernel lane owns true-scale oblique
containment and generalized curved Boolean classification; Carbon owns
paired SSI component discovery and source proofs. In parallel, Claude
Class-A owns original constrained surfacing/continuity; Neon owns
external STEP/countersunk and the positive eight-bore export limit.
Do not assign multiple agents the same source paths.

**Stage B — finish the currently missing positive modeling families.**
After certified SSI, join original pcurves into valid trim regions and
closed manifold output; then broader normal offset, rolling and
multi-edge/corner profiles in the existing owner lane. Test representative
closed hollow operands, complex trim/hole chains, selected edits and
repeated operations with original source identity, physical bounds,
signed enclosure and explicit refusals. Connected app consumer validates
each released pin and actual source workflow, not an undocumented
one-off workaround. Defer optional planar shelling/healing overlap to
existing owner-approved workstream boundaries.

**Stage C — run matched, independent evidence rather than grow test counts.**
Independent comparison lane P0/P1 owns the reusable measurement runbook;
keep [the isolated Rust reference register](https://github.com/exmachina100/WITNESS-X/tree/research/rust-kernel-reference-lab)
as a research-only accelerator. Replay all exact existing case IDs before
additive holdouts. Pin kernel versions (OCCT/OCP 7.8.1.1 for existing
frozen runs), compiler/profile, CPU/memory/OS, threads, input and output
hashes, tolerances and operation semantics. Same hardware and alternating
fresh runs, 3 warmups/10 measured trials where protocol specifies;
median/p95 and isolated whole-process peak RSS, plus independent
analytic or exact-locus/topology oracle. Mark unavailable/unsupported/
invalid/refused/failed/accepted separately. Compare default-to-default,
explicit tight-to-identically tight (never swap after failure); preserve
every old fixture result. Source-specific evidence remains bounded,
not a generic-kernel ranking. Public third-party Rust kernels remain
optional external comparison providers, not linked native dependencies.

**Stage D — establish formal category closure without inventing points.**
Produce a case-by-case coverage ledger on one exact integrated and
verified SHA. Existing documented pass thresholds remain unchanged.
For every category, distinguish native correctness, independently
matched geometry, comparable timing/RSS, and missing peer access.
Current protocol does not define a complete numeric aggregation or
full normative assessment. If a category's formal normalization remains
unspecified, document the gap and obtain owner approval **before**
reviewing new comparative outcomes; no retroactive scoring formula.
An authorized licensed Parasolid runner on permitted synthetic inputs
remains an independent blocker for a measured Parasolid comparison.
Use unavailable status until such access is supplied; public vendor
descriptions or an OCCT readback do not substitute. No spending,
production mutation, runtime wrapping, confidential geometry or paid
access assumed.

## Gate snapshot and ownership

At the check immediately before this audit, current integration 15d483e
had 65/97 green exact push workflow runs (remaining queued/running, no
failure observed at that check). It was not yet a fully verified
replacement app pin. Separate G18 evidence 44c7649 was 3/3 green;
Class-A correction ff0d494 had Frozen stability green, Geometry running;
Neon original candidate d11d71c had its independent countersunk
comparison red, its separate review evidence e817926 2/2 green.
Certified display c81ca061 remained isolated with Geometry running.
These are evidence/ownership states, not normative performance points.
Recheck immediately before any integration decision. This audit dispatches
no tasks and changes no source or criteria.
