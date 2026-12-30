# J19/J23: native curved mass-enclosure allocation and coefficient reuse

The admitted polynomial Bernstein product previously recalculated the same
axis-specific binomial factor enclosure for every cross-axis pair. For
each product the candidate computes identical outward interval coefficients
once per axis pair, then uses the original nested contribution/accumulation
order. Exact moment products reused from prior calculations are not
reassociated. Reusing the row scratch for de Casteljau area subdivision
also preserves each operation and its order. The original rational Green
integration only admits degree 1–3 single-span Bezier boundaries; a
four-control fixed stack layer and two four-control children replace heap
allocations at each split. All active controls, arithmetic, subdivision
depth, acceptance and refusal thresholds are unchanged. No global
enclosure or new supported geometry is claimed.

Bitwise tests execute the original dense coefficient-product and original
heap-subdivision/recursive Green algorithms independently against the
candidate; mixed degrees, invalid interval propagation and dyadic levels
through depth eight are covered. Retained tests include exact analytic
curved slab, torus, cylinder/annular cylinder, true rational trimmed
extrusions with translation/shear and nonzero product inertia, and
unmet-bound refusals.

The matched benchmark times actual native mass enclosure of two closed
polynomial graph slabs (degree 2 and 4) and two true rational trim
extrusions (ellipse and rounded rectangle, native axes/signs). Geometry
construction occurs once outside timed calculations. Analytic volume and
every finite interval, returned area depth, and all interval endpoint bits
feed a deterministic signature. Three warmups plus five trials per case
for release. Two sequential alternating baseline and candidate executions
in the same runner compare exact signatures, CPU seconds, wall median/p95
and child peak RSS. Baseline is exact integration
4787f08dcd9f3d88a1a12ec562c480caab93bcb9, compiler Rust 1.101.0. This
measures only the admitted curved mass-enclosure workload, not full-kernel
speed, generic CAD, or commercial parity. No criteria are modified.

Local Rust 1.101.0 focused tests: 8/8 passed (two new bitwise
oracles, one retained interval overflow unit test, three retained curved
mass tests, two retained mass-property tests). Strict focused Clippy
(-D warnings), rustfmt and git diff check passed. An alternating
quick debug-profile run used identical compiler and exact C36/candidate
native library profiles. Returned endpoint/depth signatures matched:
graph2 d53730e25543ec8e, graph4 223fb25dc78ed869, ellipse
89e7fd42c40f8b6c, rounded 8d99ea01b3b6bfa8. CPU for both quick full
processes was 9.970627 versus 7.261742 seconds (peak RSS reported
7936 KiB each). Single timed sample per case, with shared compiler
contention, so this is preliminary only. Independent repeated release
evidence is required before drawing performance conclusions.
