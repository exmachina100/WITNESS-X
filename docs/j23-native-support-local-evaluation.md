# J19/J23: support-local native evaluation

The original evaluator initialized a dense knot-count-sized allocation for
each Cox–de Boor degree, scanned both dense axes in every mixed derivative,
and rechecked every weight on every call. For degree p, at any selected
one-sided native span, active basis indices are exactly span-p through span.
The predecessor row outside that interval is identically zero, including the
sentinel at span+1. Re-indexing the same recurrence to a 14-entry stack array
preserves the arithmetic order, zero tests, knot side convention, finite
checks and native parameter units. Surface and curve accumulation visit only
active indices in the original row-major order. Immutable normalized weights
permit caching the global unit-weight property at construction; checking only
the active weights would be incorrect.

For degrees p and q, native surface jet work is now bounded by local
(p+1)(q+1) support and the fixed derivative order, plus logarithmic span
lookup, instead of scanning the whole control net for unit weights and dense
basis allocations. Basis recurrence scratch is two fixed arrays of 14 × 4
f64 (896 bytes); public dense basis output retains its existing size and API.
Pole identities, normalized weights, singular/out-of-domain rejection,
derivative orders, and surface/curve construction remain unchanged. There is
no change to the kernel scoring rubric, geometric acceptance or tolerance.

Run `cargo +1.101.0 test --test native_sparse_basis --test nurbs`.
The dense recurrence oracle preserves the old implementation for independent
bitwise checks on all degrees 1–12, repeated knot and endpoint cases and
orders 0–3. A maximum-size net checks sparse original pole identities and
reconstructs the full jet from sensitivities, including a distant nonunit
weight. Run `cargo +1.101.0 run --release --example native_jet_scaling`
on both exact source builds with the same benchmark file, machine and Rust
compiler. The program times 4096 deterministic third-order surface jets per
trial (3 warmups, 10 timed trials), emits median and nearest-rank p95, and
hashes all returned jet bits. These are evaluator-specific diagnostics,
not full-model latency, whole-process memory, industrial CAD or commercial
kernel speed claims.

## Exact-base measurements (2026-12-30)

Original integration base: `7a625a19d8965178b7bb0b3e3976dcf6b98f1d09`. AMD EPYC 7763 shared cloud CPU, Rust 1.101.0 (4fe83d837), release profile. Concurrent compilation caused substantial wall-time variability. The following three paired runs use identical input files and each row is the median of 10 timed trials in milliseconds; p95s are retained in the raw evidence below. All eight 64-bit mixed-jet signatures matched in every run (not a formal proof of equality).

| Poles | Rational | Baseline medians ms | Local medians ms | Jet signature |
|---:|:---:|---:|---:|---|
| 64 | false | 19.27, 145.65, 11.96 | 5.39, 31.94, 9.98 | `c4df16aff825174f` |
| 64 | true | 21.99, 109.88, 133.41 | 5.59, 50.90, 21.96 | `3e793d679fc8d4f7` |
| 1024 | false | 61.29, 421.53, 308.99 | 5.70, 39.16, 9.78 | `69a08f3dd15376ce` |
| 1024 | true | 31.26, 205.47, 324.19 | 5.77, 30.48, 8.15 | `0c473c65552b2a93` |
| 16384 | false | 121.38, 1040.63, 841.81 | 4.59, 30.74, 10.75 | `436cbd87aa190d13` |
| 16384 | true | 60.66, 184.19, 176.10 | 7.44, 39.10, 9.58 | `d5b031ab29562e2d` |
| 65536 | false | 380.52, 1954.90, 1117.77 | 7.86, 13.87, 4.98 | `b1e3b8fb85c06d0b` |
| 65536 | true | 129.59, 430.29, 447.06 | 8.24, 13.26, 19.75 | `72051c67456bc590` |

Two additional alternating entire workload runs measured child user+system CPU using Python resource.getrusage (each invocation in a fresh parent process): 54.314865 → 5.127915 s and 26.983657 → 3.120663 s, approximately 10.59× and 8.65× less CPU time on those pairs. Peak child RSS was reported as 7936 KiB for every run, so no peak-process-memory gain is claimed. CPU frequency and contention remain uncontrolled; these figures are not guaranteed production speedups. The algorithm removes heap scratch allocations from the support-local paths and reduces scaling work independently of timing.

Pinned focused release regressions passed 7/7.

Raw first run and alternating run medians/p95/signatures:

```text
original initial
poles=64 rational=false median_ms=19.266998 p95_ms=67.765901 signature=c4df16aff825174f
poles=64 rational=true median_ms=21.992612 p95_ms=60.002128 signature=3e793d679fc8d4f7
poles=1024 rational=false median_ms=61.291353 p95_ms=74.299827 signature=69a08f3dd15376ce
poles=1024 rational=true median_ms=31.256328 p95_ms=84.929958 signature=0c473c65552b2a93
poles=16384 rational=false median_ms=121.383717 p95_ms=147.472911 signature=436cbd87aa190d13
poles=16384 rational=true median_ms=60.660234 p95_ms=82.542585 signature=d5b031ab29562e2d
poles=65536 rational=false median_ms=380.520546 p95_ms=716.267114 signature=b1e3b8fb85c06d0b
poles=65536 rational=true median_ms=129.593273 p95_ms=213.528785 signature=72051c67456bc590
original pair 1
poles=64 rational=false median_ms=145.649598 p95_ms=416.665225 signature=c4df16aff825174f
poles=64 rational=true median_ms=109.882553 p95_ms=197.655607 signature=3e793d679fc8d4f7
poles=1024 rational=false median_ms=421.530317 p95_ms=842.054175 signature=69a08f3dd15376ce
poles=1024 rational=true median_ms=205.470278 p95_ms=656.144392 signature=0c473c65552b2a93
poles=16384 rational=false median_ms=1040.628801 p95_ms=1224.689871 signature=436cbd87aa190d13
poles=16384 rational=true median_ms=184.188996 p95_ms=1101.973882 signature=d5b031ab29562e2d
poles=65536 rational=false median_ms=1954.903426 p95_ms=3400.274274 signature=b1e3b8fb85c06d0b
poles=65536 rational=true median_ms=430.286969 p95_ms=2165.473088 signature=72051c67456bc590
original pair 2
poles=64 rational=false median_ms=11.955685 p95_ms=14.067059 signature=c4df16aff825174f
poles=64 rational=true median_ms=133.408705 p95_ms=456.970552 signature=3e793d679fc8d4f7
poles=1024 rational=false median_ms=308.993608 p95_ms=563.236540 signature=69a08f3dd15376ce
poles=1024 rational=true median_ms=324.189307 p95_ms=1361.077501 signature=0c473c65552b2a93
poles=16384 rational=false median_ms=841.813867 p95_ms=2109.148658 signature=436cbd87aa190d13
poles=16384 rational=true median_ms=176.103438 p95_ms=220.566675 signature=d5b031ab29562e2d
poles=65536 rational=false median_ms=1117.774486 p95_ms=2386.210174 signature=b1e3b8fb85c06d0b
poles=65536 rational=true median_ms=447.056703 p95_ms=1024.535865 signature=72051c67456bc590
local initial
poles=64 rational=false median_ms=5.385859 p95_ms=8.712039 signature=c4df16aff825174f
poles=64 rational=true median_ms=5.592918 p95_ms=5.728898 signature=3e793d679fc8d4f7
poles=1024 rational=false median_ms=5.699448 p95_ms=9.065970 signature=69a08f3dd15376ce
poles=1024 rational=true median_ms=5.765623 p95_ms=6.422360 signature=0c473c65552b2a93
poles=16384 rational=false median_ms=4.587603 p95_ms=6.633746 signature=436cbd87aa190d13
poles=16384 rational=true median_ms=7.443411 p95_ms=8.011592 signature=d5b031ab29562e2d
poles=65536 rational=false median_ms=7.858359 p95_ms=14.183923 signature=b1e3b8fb85c06d0b
poles=65536 rational=true median_ms=8.238367 p95_ms=9.964466 signature=72051c67456bc590
local pair 1
poles=64 rational=false median_ms=31.940110 p95_ms=55.088262 signature=c4df16aff825174f
poles=64 rational=true median_ms=50.896022 p95_ms=119.238333 signature=3e793d679fc8d4f7
poles=1024 rational=false median_ms=39.155421 p95_ms=132.928292 signature=69a08f3dd15376ce
poles=1024 rational=true median_ms=30.481785 p95_ms=90.829074 signature=0c473c65552b2a93
poles=16384 rational=false median_ms=30.739593 p95_ms=154.862776 signature=436cbd87aa190d13
poles=16384 rational=true median_ms=39.104530 p95_ms=54.999657 signature=d5b031ab29562e2d
poles=65536 rational=false median_ms=13.866327 p95_ms=31.298682 signature=b1e3b8fb85c06d0b
poles=65536 rational=true median_ms=13.260700 p95_ms=120.299810 signature=72051c67456bc590
local pair 2
poles=64 rational=false median_ms=9.975663 p95_ms=26.572689 signature=c4df16aff825174f
poles=64 rational=true median_ms=21.962180 p95_ms=58.106986 signature=3e793d679fc8d4f7
poles=1024 rational=false median_ms=9.781478 p95_ms=17.237746 signature=69a08f3dd15376ce
poles=1024 rational=true median_ms=8.152684 p95_ms=10.890237 signature=0c473c65552b2a93
poles=16384 rational=false median_ms=10.745460 p95_ms=28.337447 signature=436cbd87aa190d13
poles=16384 rational=true median_ms=9.579013 p95_ms=23.605887 signature=d5b031ab29562e2d
poles=65536 rational=false median_ms=4.983454 p95_ms=39.267540 signature=b1e3b8fb85c06d0b
poles=65536 rational=true median_ms=19.749913 p95_ms=32.381830 signature=72051c67456bc590
```
