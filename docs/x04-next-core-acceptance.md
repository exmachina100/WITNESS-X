# Broader WITNESS X roadmap checkpoint (2026-12-29)

Review requested by owner alongside the surfacing batch. Stable main
8055231 remains X0.3; the accepted X0.4 lane at the review was ff11a45
(1,202 test executions per OS, 32 release fixtures). No X0.4 exit.
The latest core enclosure work certifies some separation, not actual
intersection curves, embedded curved shell validity or general Booleans.

The WITNESS 3DX native product still pins kernel 941b30457fc12df054cd056a4bfb5a3abff5dfbf.
Its requirement list prioritizes general intersection, trim/retrim,
bounded offset/refit, continuity blending, sewing, curved solids and
STEP. Re-pin only a tested exact revision with independent app regression
evidence; the disposable Rust/WASM adapter is not a production release.

## Dependency-critical work
1. General surface/surface and curve/surface intersections with paired
   native UV curves and explicit unresolved/tangent branches.
2. Free-form trim/retrim and manifold, embedded curved shell sewing.
3. Curved solid classification, volume and general Booleans.
4. Edited curved STEP export (pcurves, product/shape records, metadata),
   independent permitted CAD re-import <=0.001 mm, no silent loss.
5. X0.5 revision-safe disposable integrated editing proof; X0.6 Photon gate.

The Photon research branch caa15123fa68d02494c94fa6214488993ea8a1e9
passed Geometry 52448385303 and optical 52448385275. It adds simultaneous
16-coordinate single-surface inverse fitting, finite bar interior
closest-pair Jacobian, revision-bound native transactions and undo/redo.
It remains a single-surface prototype. Other five research branches
Genome, Multiverse, Living, Immunity and Chronos remain f9ac783 baseline.

## Proposed next acceptance batch (40 cases, not 40 completed features)
Preserve the owner-approved core 15 / Photon 8 / Genome 5 / Multiverse 4 /
Living 3 / Immunity 3 / Chronos 2 split. No competing core history;
use designated existing lanes and dependency order. The following
are acceptance cases to implement and verify, not score credits.

| Cases | Acceptance |
|---|---|
| 1–8 core | Analytic transverse intersection; curved rational pair with independent analytic reference; unequal native UV domains/swapped/reversed source; disconnected branches; closed-loop section; explicit near/true tangency; paired UV re-evaluation <=0.01 mm; budget-exhausted/unresolved never reported complete. |
| 9–12 core | Split/retrim immutable supports; oriented pcurve loop correspondence; sew admitted curved shell + gap evidence; reject overlapping/nonmanifold closure. |
| 13–15 core | Edited curved support plus pcurves; multiple STEP product/shape records; independent authorized CAD re-import <=0.001 mm and units/orientation. |
| 16–23 Photon | Coupled two-patch feasible target; multi-edge G1; independent G2/normal checks; hardpoint cancellation; bounded nonlinear rejection; finite-bar interior inverse residual; active endpoint switch diagnostic; stale-revision/exact rollback of coupled edit. |
| 24–28 Genome | Rigid invariant descriptor; uniform scale response; reproducible curvature signature; feature correspondence across different supports; incompatible transplant refusal. |
| 29–32 Multiverse | Three alternatives with shared locks; deterministic ranking; feasible dominance; rollback. |
| 33–35 Living | Multi-panel handle edit; package clearance protection; independent preview/commit validation. |
| 36–38 Immunity | Locate seam defect; bounded safe repair; unrepairable case refusal. |
| 39–40 Chronos | Disjoint semantic edits can merge versus explicit conflict; exact rollback. |

Scope of each successful case remains bounded; no aggregate competitive
WX-K100 or WX-D100 value until matched licensed/reference benchmark execution.
