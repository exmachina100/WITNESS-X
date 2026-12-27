# WITNESS X | Proposed X0.4 work after STEP batch 13

Baseline local/kernel-dev at f944277. [Approved roadmap](../PLAN.md) and [checkpoint history](../STATUS.md) govern this proposal. Batch numbers below are proposed work packages, independent of the 20 roadmap item numbers.

## Decision

Start with a reproducible failure report for one trimmed edge. Then prove two curved faces share a valid edge before building a shell. Start independent exchange checks on existing fixtures while shell work proceeds. This gives a measurable improvement in diagnosis and tests the interface between geometry and topology before expanding the importer.

Batch 13 records 678 Windows Rust tests including 54 nonlinear cases, four Python checks and successful formatting and strict Clippy checks. Verify remote CI against the actual candidate before integration. Native re-import alone leaves shared reader/writer errors undetected.

## Delivery order

| Batch | Depends on | Change and likely files | Acceptance evidence |
| --- | --- | --- | --- |
| 14 | Batch 13 baseline | Add opt-in trim diagnostics in src/step/curved.rs and src/step.rs. Extend tests/step_nonlinear_crossing.rs. | Same admission decisions and legacy errors on the existing corpus. Distinguish exhausted depth, exhausted pieces, unresolved cut and failed cell comparison. Report source edge/curve IDs, parameter interval and actual bound when available. |
| 15 | 14 | Validate one shared 3D edge against two independently trimmed rational supports in src/step/pcurve.rs and topology.rs. Add tests/step_curved_adjacency.rs. | Admit reversed traversal with unequal UV domains and different knot partitions. Reject unmatched interior geometry despite coincident endpoints, incoherent winding and ambiguous edge identity. Report positional gap separately from requested continuity. |
| 16 | 15 | Build a restricted connected curved shell in src/step/topology.rs. Reuse applicable checks from solid.rs. Add tests/step_curved_shell.rs. | Test an open two-face strip and a closed synthetic shell. Count free edges, require opposite paired uses for closure, check vertex links and connectedness. Reject triple-use edges, pinched vertices and flipped faces. Keep solid admission unchanged. |
| 17 | Existing exports, then 16 for shells | Create synthetic AP242 fixtures and an independent comparison harness under fixtures/ and tools/. Extend src/step/export.rs for validated shells. | First test existing face and planar solid exports. Record reader/version and exact profile. Separate isolated closure results from complete product-file results. Confirm byte stability, units, knots, weights, orientation, loops and topology. Detect deliberately damaged output. Record unsupported reads explicitly. |
| 18 | 15–17 | Exercise protected editing on an admitted curved patch pair. Add tests/step_protected_edit.rs and a WX-K100 exchange report under docs/. | Import, preview, commit once, export changed geometry and independently re-read. Compare intended displacement and locked-region drift separately. Reject stale revision and infeasible edit without mutation. Block if export only replays source records. |

## First implementation slice

1. Reproduce the existing budget rejection and damaged-cell case. Record current return values. Add failing assertions for distinct diagnostic reasons before changing the implementation.
2. Trace the first failed subarc in deterministic traversal order. Preserve the public result through a compatibility wrapper. Never report an unavailable bound as zero.
3. Test limits immediately below, at and above 64 pieces and depth 12 with unit fixtures that isolate each limit. Preserve 54 bisections and the 1e-9 mm composition bound. Include tangency, reversed traversal and unresolved cuts. No snapping, refitting or tolerance changes.
4. Compare before/after acceptance sets and repeat diagnostic output. Record rejection counts by cause. Only prioritize broader crossing support if valid rejected fixtures demonstrate a need. Require a conservative proof for any new admitted interval.

## Evidence and exit conditions

Run cargo test --test step_nonlinear_crossing, cargo test --all-targets, cargo fmt --check, cargo clippy --all-targets -- -D warnings and the repository Python reference checks. Record candidate SHA and Windows/Linux CI results per slice. Keep an independent reader outside the native runtime and review licensing before adopting dependencies.

For exchange, report maxima against 0.001 mm surface deviation, 0.01 mm boundary gap and 0.1 degree G1 deviation where requested. Retain stricter local checks. State sample coverage versus proven bounds. Evaluate G2/G3 separately where applicable. Record fixture sizes, hardware, median/p95 time, peak memory and failures. An unavailable independent reader leaves interoperability unverified.

Before X0.5, reconcile all 20 STEP items and remaining X0.4 graph, solver, trim and continuity gates against evidence. Track analytic supports, metadata, compatibility profiles and general curved solids separately. Closed shell incidence alone cannot establish a valid solid. Keep the disposable adapter and X0.6 fixed-camera Photon in roadmap order. All 15 feature objectives remain in scope.
