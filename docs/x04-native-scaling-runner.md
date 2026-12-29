# C39 — native multi-operation scaling evidence

This additive executable does not modify WX-K100/WX-D100 weights, criteria,
fixed fixtures or geometry APIs. It measures three admitted native operations
across four increasing *input complexity* tiers (1, 2, 4 and 8). These are
not commercial kernel comparisons and not whole-car or large-model results.

| Operation | Size | Actual native input | Independent correctness before and during timed samples |
|---|---|---|---|
| rational_refinement | original support spans per direction | Exact quarter cylinder, degree (2,1), radius 100 mm, axial length 200 mm, original positive rational weights; dyadic knots produce increasing exact support control nets. Then insert a new U knot at 0.5/size. | 289 fixed stations, analytic radius and axial coordinate; original native position/first-jet comparison; 1e-8 limit; actual U pole count grows by one. |
| boolean_difference | number of disjoint tools | One native rectangular solid of length 4n+1, width and height 4 mm, cut once by a single native union of n disjoint 2×2 mm through-bore tools. | Analytic volume 16(4n+1)-16n mm³ and area 16(4n+1)+32+24n mm²; one body, one shell, genus n and Euler 2-2n; per-bore interior/exterior/boundary classification. |
| step_roundtrip | number of bores in a closed native body | Same exact increasing-genus native orthogonal solid; native AP242 export, canonical StepFile parse and reconstruction. | Original compact native solid exactly equals rebuilt; canonical bytes exactly equal repeated export; original analytic volume/area, manifold topology and classification all rechecked. |

The STEP sample measures actual bounded orthogonal roundtrip, not arbitrary
curved STEP or other CAD exchange. The actual 8-bore native source exceeds
the existing 128-face-per-shell exporter cap: the unmodified exporter returns
`StepError::Limit`. The runner verifies the original compact manifold topology
and analytic volume, area and classifications, emits a separate `unsupported`
row with the observed face count and no timing/memory credit, and does not
substitute a smaller body. Unexpected refusals or failed geometry terminate
nonzero. The rational sample exercises shape-preserving
native refinement, not general curved Boolean or arbitrary surface reconstruction.

## Reproduce

```bash
cargo +1.101.0 test --example wx_k100_scaling
cargo +1.101.0 run --release --example wx_k100_scaling
# Isolate just one operation and one tier:
cargo +1.101.0 run --release --example wx_k100_scaling -- --case boolean_difference 8
```

The default executable spawns one fresh copy of itself for each operation/size
in deterministic order. The child builds the fixture (reported separately),
executes a geometry-correctness preflight before measurement, then discards
3 warmups and takes 10 validated samples. Every timed sample includes the
actual operation, validation and deterministic evidence equality. Median is
the midpoint of the central sorted observations, p95 is nearest-rank
ceil(0.95*n); with 10 trials p95 equals max. A failure exits nonzero and
does not issue a passing row for the failed case. Nothing is skipped or
substituted. The numbers are wall-clock elapsed, not realtime frame rate.

Each correctly validated child emits one JSON line with schema `wx-k100-c39-v1`,
operation, tier, trial counts, OS/architecture/profile, setup and timing
statistics in milliseconds, native input/output poles or manifold topology,
STEP bytes (where applicable), and measured geometry residuals. The unsupported row records a typed reason and null measurements. Nonapplicable
geometry counters are zero; compare only the appropriate fields for each
operation. Linux `/proc/self/status` VmHWM provides the whole child's process
peak RSS in KiB, including fixtures, allocator/runtime and validation (not
kernel allocation-only memory). The child process does not inherit earlier
tiers' memory high-water mark. On other platforms or failed reads memory is
`null` (unavailable), never zero. CI records the exact SHA, toolchain and CPU
identity alongside the rows. Timing and RSS vary with platform and load:
do not compare different hardware or operation semantics, and do not turn
these rows into a score. Independent matching commercial evidence remains absent.
