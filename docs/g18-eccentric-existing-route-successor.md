# G18 exact-input successor evidence (source-only, checks pending)

The immutable frozen v2 fixture invokes only the older coaxial
`cylinder_boolean` API and explicitly expects `AxisMismatch`. The
historical output and both valid refusals remain unchanged. The same
original input has a distinct existing native route:
`offset_cylinder_through_difference`, in `src/cylinder_boolean/eccentric.rs`.

Target centre (0,0), R2; tool centre (0.5,0), r1; both Z [0,3] mm,
unchanged tolerance 1e-7 mm. These are eccentric parallel axes, not skew
or intersecting axes. Exact L1 containment gives 0.5 mm radial clearance;
the original dedicated offset-circle sewer also independently checks exact
circle rings and the identity-XY cap surfaces. Native analytic volume is
9π mm³. Native topology is 10F/24E/16V, two cap holes, Euler=0/genus=1,
versus the periodic OCCT quotient 4F/6E/4V with two inner rings.

This source-only evidence addition does not change any kernel logic or
frozen fixture/metric. It records old API refusal and uses the existing
eccentric API on the identical input, verifies original source supports,
trim and edge/vertex provenance, no operand mutation, seam bounds,
topology, native volume certificate, and negative tangent/partial-height
cases. The independent provider uses the unchanged original OCCT
constructor and validation functions: OCP 7.8.1.1, position 1e-8 mm,
relative volume 1e-9, classifier 1e-7 mm. The original grid, 17 independent
edge stations per native edge, and actual cap Green integration at 24/48
Gauss nodes preserve the original methodology. The cap material witness
is moved from +1.5 (on the offset hole rim) to -1.5, and the +1.5 actual
hole rim is explicitly measured as boundary at z=1.5.

Run, in order, on a pinned Rust 1.101 environment and an independent
OCP 7.8.1.1 environment:

```sh
cargo +1.101.0 test --release --test native_g18_eccentric_successor --test native_eccentric_cylinder_boolean --test native_cylinder_boolean
cargo +1.101.0 run --release --example occt_g18_eccentric_successor_native -- --emit /tmp/wx-g18-successor
python tools/occt_g18_eccentric_successor_reference.py /tmp/wx-g18-successor
cargo +1.101.0 clippy --all-targets -- -D warnings
cargo +1.101.0 fmt --check
python tools/wx_k100_frozen_operation_suite_v2.py --toolchain 1.101.0 --output /tmp/wx-frozen-v2-retained
```

Record exact source SHA, input/output file hashes, native logs, independent
report, unchanged frozen v2 baseline and both intentional refusals. No
score/rank or frozen-case disposition is revised here. A benchmark
protocol revision to consume successor evidence requires explicit
approval after independently verified execution. No new geometry
capability is claimed merely from testing an existing route.
