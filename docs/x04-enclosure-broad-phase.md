# Embedded curved enclosure: conservative broad phase

Scope: first bounded screening slice toward the approved X0.4 curved
B-rep gate. A NURBS with strictly positive weights lies in the convex
hull of its control points. The box of the original native control net
encloses the full untrimmed support; all trimmed subregions lie inside.
The box is rounded outward with a small floating-point margin, rejecting
unrepresentable bounds rather than returning a fabricated finite box.

SurfaceBounds::relation proves separation only when at least one axis
gap is strictly larger than a finite nonnegative tolerance in millimetres.
The rounded gap is directed downward before comparison. Touching,
overlap, and near pairs are candidates, never claims of intersection.
candidate_pairs returns all candidate index pairs deterministically,
bounded by 128 faces (the existing shell scope). No topology, surface,
or tolerance is modified.

Original test-first commit 66f85a2, CI 52229244734 observed unresolved
enclosure module E0432. Additional tests cover pair ordering, empty
invalid input, resource bounds, signed coordinates, symmetric tolerance,
nonfinite queries, weighted nonuniform knots, and outward overflow.
Further narrow-phase intersection, self-interference proof, orientation
and enclosed volume remain open. No solid admission or Boolean claim.

## Local knot-span screening

Each nonzero knot rectangle is enclosed by the convex hull of its
active tensor-product poles, including the closed span endpoints by
continuity. This avoids numerical knot insertion and uses the native
domains directly. In a positive-weight rational patch, all points are
convex combinations of those poles. Whole-support overlap can now be
resolved by separation of every local support pair. Overlapping, near
or touching cells retain their original U/V bounds for a later
narrow-phase solver; no intersection curve or embedded enclosure is
claimed. The search is deterministic, and a finite 65,536-pair budget
limits work and candidate memory. Budget exhaustion is explicit and
never interpreted as separation. Whole-support separation remains a
fast early exit. No geometry, trim or acceptance tolerance is changed.

New focused regressions cover weighted nonuniform and repeated knots,
closed cell samples, whole-hull false positives, contact, tolerance,
reversed operands, local candidate parameter bounds, pair budget
exhaustion and a cheap disjoint fast path. Test-first unresolved
imports (E0432) were observed before implementation; the six new tests
and twelve existing enclosure tests pass locally.

Linux Rust 1.101.0: full `cargo test --offline --all-targets` completed
with 1,132 passing test executions, zero failed/ignored. Strict Clippy
(all targets), rustfmt check, and four independent Python reference
tests passed. This candidate requires the existing cross-platform and
release fixture gates before promotion to the active integration ref.
