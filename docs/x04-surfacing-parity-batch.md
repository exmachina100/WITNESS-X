# X0.4 coordinated surfacing batch

Owner instruction 2026-12-29: all eight requirements in one coordinated
batch, with trimmed-edge G1/G2, spatial outlines and callable Rust/WASM
prioritized. Base accepted commit ff11a45ed01d778ffa8fe8cc353fdc219e084fb1.
Original roadmap and X0.5 disposable app gate unchanged.

| Requirement | Required observable evidence |
|---|---|
| Trimmed edges | Native source pcurve and original neighboring surface evaluation; sample G0, normal angle, G2 shape operator; preserve neighbors and other edges; report admitted domain, reversal and rejection. |
| Spatial closure | Single closed spatial curve or ordered closed loop; retain exact boundary curve sections, valid regular support, explicit joins and trims; reject unproved topology. |
| Mixed continuity | Solve different orders simultaneously, report each order and residual; no global override or silent downgrade. |
| Guides | Native guide adherence; explicit constraints including floating guides where admitted; protected boundary and seam checks; report rejected guide configurations. |
| Options | Actual mathematical behavior or explicit unsupported refusal, not inert controls; flatness .95 and tension .5 defaults; optional quad layout; Natural/Normal/Next/Adjacent boundary flow. |
| Quality | Auto/High/Max with stated evidence policy; tolerance mode distance 0.01 mm, angle 0.1 deg; no more lenient hard tolerances. |
| Refusal | Distinguish invalid, incompatible, tolerance failure and unsupported; report measured/tolerance numbers when available, don't fabricate residuals for unattempted solves. |
| Adapter | Real native Rust call and independent WASM runtime, with analytic surfaces and actual diagnostics, source IDs retained; no production desktop runtime replacement. |

All supported paths require immutable inputs, bounded resource use, finite
geometry, checked orientation, and explicit units. Combine independent
implementations in a single candidate and run full exact candidate CI;
promote only without force against the accepted integration head.
Unknown, infeasible and unimplemented portions stay open. No parity claim
without authorized external reference comparison.

## Implemented admission matrix (local focused verification)

| Requirement | Current code scope (not commercial parity) |
|---|---|
| Trimmed edges | Exact homogeneous Bernstein pullback of a native rational trim pcurve plus constant transverse UV offset into a single source knot rectangle. Joint solve accepts mixed grid and trim sources, with independent native reports and exact locked outer rows. Reject unsupported cell crossing, degree, UV side, incompatible denominator or map. |
| Spatial closure | Real rational strips and radially trimmed planar cap for ordered spatial closed curves with conservative star-shaped projection. Cap joins G2; neighboring radial strips share G0 unless the source tangent happens to agree. Nonradial concave spatial closures remain open. |
| Mixed edge order | G0/G1/G2 in one solve across grid sources and admitted trim sources, no global continuity override. Forty four-edge mixed-order native fixture cases. |
| Guides | Full or partial floating guide mapped to explicit native isoparametric path, compatible rational profile, closed loop as multiple compatible guide segments, protected native edge jets. Single arbitrary closed UV guide/general projection remains open. |
| Options | Native guide flatness/tension alter feasible reference, quad layout supported in admitted paths, Natural boundary flow. Normal/Next/Adjacent explicitly rejected until real geometry behavior is defined and verified. |
| Quality/tolerance | Auto/High/Max evidence/constraint resolution policies, measured bound/sample distance and tangent angle, tighter existing boundary and continuity gates remain. |
| Refusals | Structured error types carry observed residual/target where a solve reached measurement; unsupported or invalid input never pretends to have a measured residual. |
| App | Separate typed Rust/WASM adapter targets this native feature set; only report runtime evidence after combined package tests. No production app mutation. |

The source of truth is the exact candidate and subsequent CI run. The
existing comparisons against commercial kernels are still unmeasured.
