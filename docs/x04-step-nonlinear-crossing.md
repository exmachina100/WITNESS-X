# X0.4 STEP batch 11 — source-partitioned nonlinear rational trim crossings

40 acceptance cases for quadratic and cubic rational UV arcs crossing a support knot, original source 3D spline knots, exact lifted positions/jets, continuity guards, holes, orientations, source-preserving exchange and invalid partition rejection. Extend the batch 10 profile using source 3D internal knots as candidate UV split parameters. Exact rational subdivision followed by native cell containment of every positive-weight subarc control hull and homogeneous coefficient comparison proves coverage without sampled root finding. No arbitrary inferred crossing parameters, approximate snapping or refit. All unsupported partitions fail closed. Existing source geometry and tolerance unchanged.

## Batches 12 and 13

For degree 1–3 UV splines the validator first combines internal UV and world knots. When a resulting span still crosses support cells, it brackets an interior support line using the endpoint signs and tries up to 54 bisections for an exact floating-point hit. Equal-side endpoints instead trigger midpoint subdivision. Candidate cuts are temporary. All resulting positive-weight control hulls must fit individual cells and each lifted homogeneous composition must match the restricted original world spline. The source STEP data and 1e-9 mm comparison limit are unchanged.

At most 64 pieces per source edge and 12 additional subdivision levels per initial span are allowed. Unresolved or over-budget cases fail closed. This is a bounded admission test. It can reject valid nonrepresentable crossings and does not guarantee arbitrary root isolation. Face loop monotonicity and derivative guards remain independent.
