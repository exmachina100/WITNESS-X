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

## Measured local evidence (verified on the source commit)

Exact tested local source commit
`d0ddb7e36cdd433cb1159dddba726ed867d442eb`, tree
`4ee82784698ef29406db8d80a6ad3b57356ea386`, direct accepted evidence-gate parent
`9122b336304b5f9dd1fb5d07fd9ced51290c7142`
(tree `d589356e9db7b700154f5883815c8bb60ad07892`).
The source tree is reproduced without any geometry-code or historical-fixture
changes. This documentation/workflow successor records those exact local
results; its GitHub CI is a fresh independent confirmation, not an assertion
that the successor itself has already passed a remote workflow.

| Metric | Actual measured result |
|---|---:|
| Native Rust 1.101 release exact + retained | 6 passed, 0 failed, 0 ignored |
| Targeted release strict Clippy and full fmt | Passed |
| Original frozen-v2 validator | 3 passed |
| Native volume interval (mm³) | [28.27433388230811, 28.274333882308166] |
| Independent OCCT built-in volume (mm³) | 28.274333882308134 |
| Independent actual modeled-cap volume (mm³) | 28.274333882308117 |
| Actual cap relative volume error (limit 1e-9) | 7.539092578283892e-16 |
| Worst original operand/result surface distance (mm, limit 1e-8) | 1.609823385706477e-15 |
| Worst boundary and physical rim distance (mm, limit 1e-8) | 1.4217791915866692e-15 |
| Surface / boundary stations over all three stages | 2898 / 816 |
| Independent classification points | 487/487 (412 outside, 72 inside, 3 boundary) |
| Native topology | 10F/24E/16V, genus 1, 2 inner rings |
| OCCT periodic quotient | One closed solid, 4F/6E/4V, genus 1, 2 inner rings |

The unchanged original supplemental six-case emitter and independent OCCT
audit were also freshly rerun: four matched operations, zero unexpected
failures. G18 still records the historical coaxial API's AxisMismatch
versus accepted OCCT, and the zero-length prism still refuses in both.
The **historical frozen benchmark remains 16/19**, with its two legitimate
refusals and the original G18 mismatch. The separate genuinely matched
G18 successor evidence documents the existing offset-cylinder capability;
it is not a formal 17/19 result, score, rank, benchmark version change, or
general Boolean parity claim. A full fresh original v1+v2 replay was not
executed in this specific targeted run.

- [Independent G18 report](evidence/g18-eccentric-existing-route-occt-v1.json).
- [Exact local manifest and output hashes](evidence/g18-eccentric-existing-route-local-manifest-v1.json),
  SHA-256 `6ad2b360a6427cfdf07f06ca06116f96f7240e0d2ea9dc073fcd4e5d03ef889c`.
- The dedicated workflow regenerates native CSVs and both OCCT reports
  as uploaded artifacts. Existing workflow files and branch filters
  remain byte-identical. Nothing changes the frozen v2 protocol.
