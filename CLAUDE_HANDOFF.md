# WITNESS X — Claude engineering handoff
**Issued:** 30 Dec 2026 · **Owner:** Pravin · **Primary target:** WX-K100 ≥99/100

## Start here
You are taking over the remaining general geometry work in WITNESS X, not starting a new CAD kernel or changing the scoring rubric. Continue implementation immediately, with measured mathematical evidence. No need to wait for the owner between reversible engineering slices. Read [AGENTS.md](AGENTS.md), [PLAN.md](PLAN.md), [STATUS.md](STATUS.md), and the [24-task general geometry closure plan](docs/x04-general-geometry-closure-plan.md). Also read [boundary surfacing](docs/x04-boundary-surfacing.md), [surface parity batch](docs/x04-surfacing-parity-batch.md), and the [industrial capability audit](docs/industrial-capability-gap-audit.md). The owner-approved plan and actual code are authoritative; historical STATUS entries may describe earlier, unmerged limits.

## Verified starting point
- Repository: `exmachina100/WITNESS-X`.
- Accepted development branch: `experiment/x04-integration`.
- Batch 29 exact validated commit: `44e2f0e7119f65940200ba350740f9ed0e18c026`; tree `96605219f6e1397785b61a1ba91a6d03837973c2`.
- 23 candidate workflows + 16 post-integration workflows = **39/39 green** (Windows/Linux, independent reference, surfacing adapter, existing G42, Photon, WX-K100 gates).
- [Final Geometry run](https://github.com/exmachina100/WITNESS-X/actions/runs/52608891848); [commit](https://github.com/exmachina100/WITNESS-X/commit/44e2f0e7119f65940200ba350740f9ed0e18c026).
- Stable main `805523181563b9549f032a67005217eb5bdc4275` has not been promoted; leave it, existing Witness 3D and WITNESS 3DX pins untouched until their separate release gates are satisfied.
- Provisional planning score **97/100**; target **99/100**. This is not a measured comparative ranking or a claim of Parasolid parity. Do not award points for a larger test count or branch count. No score criteria changes.
- This handoff branch is documentation-only, based on Batch 29. Start an isolated implementation branch from the verified integration ref, after fetching and checking whether it has advanced. Never reset a newer accepted branch to this historical SHA.

```sh
git fetch origin
git status --short
git log -1 --oneline origin/experiment/x04-integration
git switch -c claude/x04-general-geometry origin/experiment/x04-integration
git show origin/handoff/claude-x04-general-geometry:CLAUDE_HANDOFF.md
```
If the working tree is dirty, use an isolated worktree or fresh clone instead of discarding anyone's changes.

## What actually exists (reuse, do not replace)
| Stage | Verified native implementation and bounded scope |
|---|---|
| Intersection | `trace_regular_open_surface_pair`, `discover_regular_open_surface_pair`: independently charted positive rational single-Bezier regular transverse open intersections; adaptive paired cubic pcurves, automatic original domain contacts, dynamic strongest gauge. 157 spans / 5,338 original stations, max measured paired gap 2.21112e-8 mm, original whole-span bound 2.485411641e-8 mm below 1e-7. [8d30dc5](https://github.com/exmachina100/WITNESS-X/commit/8d30dc5c3637b33f3f8dc0bc094ce08421c8d1c9). |
| Trim | `partition_free_region_by_open_pcurves`, `partition_free_region_by_closed_pcurves`, `partition_paired_free_regions_by_open_pcurves`: exact original rational boundaries, existing multi-hole regions, original curve/span picks, complementary region ownership, no snapping. Paired original lift bound 1.230e-9 mm below 1e-8; 108 adapter tests passed. [5343263](https://github.com/exmachina100/WITNESS-X/commit/53432631b2fd5e5e5b4fb6a78c640874ff0e67ac). |
| Boolean reconstruction | `ClassifiedNativeBooleanParts`: verified complete source UV cover and lineage, truth-table selection, strict native manifold sewing. Six curved graph-lens union/intersection/difference outputs, max paired 3.71552e-15 mm, whole-span 9.79867e-10 mm, independent analytic volume checks. Generic reconstruction does not yet prove global embedding. [a953611](https://github.com/exmachina100/WITNESS-X/commit/a9536115f3d620f46268f9e21de6ca5606fdd9c1). |
| Numerical health | Outward homogeneous derivative hulls, rank, conditioning, signed principal curvature and focal-margin audit on actual multi-span and bivariate rational supports. 983 listed independent evaluations; bounded local certificates and singular/budget refusals. No global offset injectivity proof. [8ef1da4](https://github.com/exmachina100/WITNESS-X/commit/8ef1da452c43e7f64e7a9429f0f5bc5f80e1882f). |
| Actual handoff | `tests/general_pipeline_handoff.rs` passes actual solver pcurves directly into both original trim regions, preserves supports and exclusive ownership, validates replay. It is a compatible planar elementary example, not arbitrary curved Boolean completion. |
| Earlier broadening | Original partial rational trimmed G1/G2 across distinct weight profiles; orthogonal unequal-radius cylinders with bounded adaptive closed traces; rational arc-to-arc blends; native mixed blind/through cavities, certified source lineage, watertight display mesh and independent export. Keep these regressions. |

Locate definitions with `rg 'trace_regular_open_surface_pair|discover_regular_open_surface_pair|partition_paired_free_regions_by_open_pcurves|ClassifiedNativeBooleanParts' src tests`. Main modules include `intersection`, `nurbs`, `trim`, `brep_boolean`, `sewing`, `differential`, `boundary`, `step`, `mass_properties`, and `photon`. Inspect existing contracts and types before editing. No OCCT/Parasolid runtime in the native kernel.

## Claude's primary workstream: general intersection → trim → Boolean
Take J01–J10 in dependency order. Implement actual reusable operators, not an endless sequence of special-case shapes. First publish a small verified vertical slice; then continue through the remaining tasks. The other development lane may tackle offset/healing/fairness independently; coordinate shared source/contracts before touching them.

### C30 / intersection foundations (start immediately)
1. Exact rational knot-cell extraction/subdivision via existing homogeneous NURBS refinement; retain original chart intervals, degree, weights, source IDs and orientation. Compute conservative outward Cartesian bounds from positive homogeneous weights. Test known disjoint and intersecting cell pairs, shifted/nonunit domains and repeated knots.
2. Deterministic conservative cell-pair broad phase; reject only when separation is certified. No broad-phase box overlap interpreted as a root. Record terminal coverage and unresolved boxes.
3. Generalize existing 4D continuation to neighboring knot cells. Solve F(u,v,s,t)=S1(u,v)-S2(s,t)=0 with J=[Su Sv -Tu -Tv]; for regular rank-3 intersections track a normalized tangent in null(J), choose stable gauge/arclength, correct iterates with bounded Newton and explicit conditioning. Keep positive rational charts and original derivatives.
4. Generate and stitch cell-boundary events with canonical original chart/source identity, independent orientation and deterministic deduplication. Distinguish exact same event, nearby separate events, unresolved ambiguity; do not average, snap or inflate tolerance.
5. Add closed-loop and separated-component discovery, including interior loops not touching a domain edge. Use conservative interval subdivision and validated root/station isolation where support permits; tracing seeds alone does NOT certify completeness. Return typed unresolved when the coverage proof is unavailable.
6. Preserve paired UV and whole-interval lift certificates across knot boundaries. Compare original surfaces at independent stations; verify placement, continuity, source mapping, branch closure and monotonicity. Do not label sampled residuals as global bounds.

Acceptance: one genuinely multi-cell pair with a transverse branch crossing internal knots and an independently known geometric reference; then a separate closed or disconnected component fixture plus adversarial near-tangency/ambiguity. Verify original charts, all source identities, equivalent result under swapped/reversed charts and unchanged tolerances. Extend existing APIs or add composable types rather than parallel ad-hoc models.

### C31 / general curved topology
7. General UV arrangement of original rational cuts (multiple crossing curves, holes, orientations); exact split parameter intervals and containment; preserve existing hole ownership and explicit degeneracy/ambiguity failures.
8. Handle partial/dangling trims, boundary intersections, seams and overlap without fabricated endpoints. For an incomplete cut, return typed unresolved instead of a false face split. Add bounded measured repair only behind the healing contract.
9. Classify verified face fragments against actual native solid, using robust point-in-solid or equivalent certified side tests and explicit boundary/coincident state. Use correct oriented regularized union/intersection/A-minus-B truth table. Do not classify based only on a tessellation.
10. Sew selected fragments through the existing verified original-cover reconstruction. Ensure directed shared edges have opposite incidence, closed manifold shells, separate cavity/outer orientations, no admitted self-intersection or overlapping duplicate face. Carry stable source lineage throughout.
11. Deliver end-to-end actual curved multi-cell intersection → exact original trim → automatic classification → Boolean reconstruction, with analytic or independent volume/area/centroid and source-bound evidence, immutable preview, stale/foreign refusal, commit and undo. Keep `tests/general_pipeline_handoff.rs` as regression; add a true curved example. Mesh is visualization only.
12. Handle common/tangent/coincident face overlap and singular/degenerate intersection graphs separately; uncertainty is not success. Use verified overlap ownership and reject unsupported cases with diagnostics.

### Remaining parallel/subsequent work (do not lose)
- J11–J13 robustness/conditioning, bounded seam/sliver repair and true normal offset/refit with local focal and global self-intersection checks.
- J14–J16 true rolling-ball contact, variable-radius and G2 blends/corner transitions, reblend, direct local editing and stable topology mappings.
- J17–J18 trimmed-edge G2/G3, guide-driven construction, Class-A fairness and curvature/highlight diagnostics. Preserve mixed per-edge G0/G1/G2, valid N-sided/2-sided/closed closure independent of quad suggestions, floating open/closed guides, all options and quality/tolerances in PLAN.md.
- J19–J24 conditioning suite, measured latency/memory/large models, edited AP242 curved B-rep round trip, independent fixtures, matched OCCT/authorized Parasolid comparisons, runtime native Rust + WASM adapter with reversible transactions.
- Retain the separate Photon, Genome, Multiverse, Living, Immunity, Chronos and original 15 research objectives. WX-D100 is separate from WX-K100. Do not silently merge unrelated research branches.

## Engineering rules, no score drift
- Pure Rust native geometry/topology, existing `forbid(unsafe_code)`; no fallback meshes as kernel surfaces; no proprietary code or leaked CAD, do not claim access to commercial implementation internals.
- Use the original ten WX-K100 weights: accuracy 10, continuity/fairness 15, topology 15, Booleans 10, blend/offset/trim 10, performance 10, stability 10, design intent/constraints 10, interoperability 5, memory/scaling 5. Target ≥99; WX-D100 = 100. Preserve existing benchmark fixtures, weighting, numerical thresholds and release checks. No revision of criteria to manufacture 99.
- Exact original boundary ≤0.01 mm / G1 ≤0.1° / STEP round-trip ≤0.001 mm; tighter existing case-specific gates (e.g. 1e-7 intersection and 1e-8 paired trim fixtures) remain mandatory. Do not convert G1/G2/G3 evidence into a visual-only assertion. Record actual achieved values with units.
- If constraints infeasible or proof incomplete, return typed failure/unresolved with residual, stage and budget; never silent continuity downgrade, snapping, invalid shell or unreported tolerance inflation. Original inputs immutable, source mapping explicit.
- Tests should reflect real missing capabilities, not inflate counts. Positive, adversarial and metamorphic cases; independent reference and exact source jets; distinguish sample error from conservative certificate. Report coverage, unsupported, failed and unavailable separately.
- Use public primary research as linked in the closure plan (Siemens capability descriptions, OCCT documented pipeline, validated SSI literature, Alias Class-A, NIST/CAx-IF). Public features guide requirements; they are not comparative test outcomes. Same-input licensed execution is necessary for any measured Parasolid comparison.

## Verification / integration protocol
1. Use isolated feature branches/worktrees; review remote branch and exact baseline before writes. Coordinate file ownership and shared APIs. No force push, destructive reset, or deleting colleagues' branches.
2. Add a failing test for a missing capability where practical, verify red reason; implement minimal reusable math; verify positive/negative fixtures. Use existing pinned toolchain (current CI Rust 1.101.0), `cargo test --all-targets`, `cargo clippy --all-targets -- -D warnings`, `cargo fmt --check`, exact independent Python reference, adapter and relevant benchmark workflows as configured in repository. Read CI definitions for crate and WASM commands.
3. Record test logs, original source maximum errors/whole interval bounds, independent oracle, scope, refusal and performance where measured. Update STATUS.md plus focused design/implementation docs or ADRs. Link exact commit and workflow evidence; don't claim green before checking actual job conclusions.
4. Consolidate true merge on a candidate based on current accepted integration, resolve STATUS/module lists carefully, preserve *all* old regressions. Ensure path-filtered workflow triggers cover the candidate (including G42, matched reference, Photon, WX-K100, adapter). No skipped gates, weakening thresholds or changing workloads.
5. Promote `experiment/x04-integration` non-force only after complete exact candidate green and predecessor confirmed. Verify actual remote ref, then all post-integration gates. Keep main/production/3DX unchanged. If branch advanced, rebase/merge in isolated candidate and retest; don't overwrite anyone.
6. For each batch report: start/finish SHA, changed capability, evidence (including failures), measured bound, remaining limitation, candidate and post-integration workflow conclusion, category gap impact. No arbitrary score revisions. The next batch should be started without waiting for manual prompts, subject to preserving ownership and verified gates.

## Immediate Claude instruction
Start with tasks 1–6 above, on the latest verified integration base. First inspect existing intersection functions and original knot refinement APIs, design shared original-chart cell/event contract, implement and test a cross-knot transverse slice. Then expand component discovery and the subsequent trim/Boolean stages. Keep the workflow visible in the repo with incremental commits. If a particular case cannot yet be certified, record it and deliver the next sound slice rather than pretending it passed.
