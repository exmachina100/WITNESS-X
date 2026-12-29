# B36 matched original trimmed multi-arc reference

**Executed independent reference evidence** on WITNESS X accepted
`8bbb156bb379a97604ac85f698ea48eb99e5e53a` plus the unchanged reference
harness source checkpoint `5b810a3b6357853e2b14928510a1e016ac6e18f6`
(no kernel changes), Rust 1.101.0 and OCP / OCCT 7.8.1.1. The full
[per-original-arc, endpoint, native cap and spoke metrics](x04-matched-trim-metrics.json)
retain the independently measured numbers and separate OCCT self-reports.

## Same original geometry and acceptance

The checked-in forward/reverse closed trim fixtures describe the same
nonplanar bilinear retained support, four degree-two original pcurves with
different native domains, exact degree-four original closed spatial curve,
and original correspondence. Both source retained BReps are valid, with
four actual original selected edges. Original closed curve / pcurve lift
gap is at most 2.522e-15 mm; independently measured actual retained BRep
edge and pcurve representation gap is at most 1.2561e-15 mm.

OCCT receives the actual retained face and each actual original edge via
BRepOffsetAPI_MakeFilling.Add(edge, face, requestedOrder, true), not
sampled proxy rails or an initial fitted surface. Its default resolution
profile is retained and SetConstrParam is explicitly set to UV 1e-8,
world distance 1e-8 mm, normal angle radians(0.1 degrees) and curvature
1e-7 1/mm. Native closed-trim G2 is checked against both G1 and G2
acceptance. OCCT G1 and G2 are separate actual constructions. This is one
bounded matched fixture family under these settings, not a general kernel
or Parasolid ranking, and it does not establish global continuity.

The independent reference reconstructs native patches in OCCT from actual
serialized NURBS control nets, knots and weights. The OCCT output
correspondence is assigned using actual boundary edge endpoints and
interior nearest points on each corresponding actual 3D output edge;
the point is lifted through that edge's output pcurve, not merely projected
onto an untrimmed support. Both original endpoints per arc or segment are
included. Direct analytic D2 jets yield normal angles and Frobenius gaps
between consistently oriented ambient world shape-operator tensors.
The positional residual includes actual edge/pcurve correspondence.

## Actual measured results

Worst across both original traversal orientations:

| Operation | Original boundary samples per orientation | Max gap (mm) | Max normal angle (degrees) | Max shape-operator gap (1/mm) | BRep validity | Matched strict acceptance |
|---|---:|---:|---:|---:|---|---|
| Native exact closed-trim G2 | 520 | 1.9984e-15 | 1.7587e-13 | 2.1800e-14 | 9/9 native faces valid; one valid sewn shell, 8 free boundary segments | G1 and G2 pass |
| OCCT MakeFilling G1 | 260 | 1.2040e-8 | 2.3983e-5 | 1.2744e-4 (unrequested) | One valid face, 4 mapped edges | Strict distance target missed slightly |
| OCCT MakeFilling G2 | 260 | 2.0638e-4 | 0.05180 | 0.029873 | One valid face, 4 mapped edges | Strict distance and G2 curvature targets missed |

The native ring subdivisions account for 520 outer samples versus the
reference's 260 original-arc samples; each original arc is represented
exactly in both. Native also has 520 ring-to-cap and 520 internal spoke
samples per orientation. Cap worst gap 7.9937e-15 mm, angle 1.5909e-12
degrees, shape gap 7.6525e-14 1/mm; spoke worst gap 0, angle 2.2605e-13
degrees, shape gap 3.5451e-14 1/mm. Both native sewn open shells are valid
and have all nine faces and eight free original boundary segments; there
is no claim of a closed solid. OCCT finished and produced valid G1/G2
faces; independent residuals, not solver IsDone or BRep validity alone,
determine strict acceptance. The G1 result is very close to the target;
the G2 result misses the positional and full shape-tensor targets in this
default-resolution run. Other OCCT parameters and other fixtures are
unmeasured.

Two explicit negative inputs displace the closed spatial curve by 0.001
mm or reverse one original correspondence incorrectly (2.85657 mm
observed). Native refused each with the measured positional mismatch and
original strict 1e-8 mm target. Independent preflight also refused the
inconsistent input; OCCT was **not called** on a false edge representation
and these are not claimed OCCT solver refusals.

## Repeatability

    cargo build --locked --manifest-path crates/witness-x-surfacing-adapter/Cargo.toml --example matched_trim_native
    python tools/occt_matched_trim_reference.py --native-executable crates/witness-x-surfacing-adapter/target/debug/examples/matched_trim_native --output /tmp/matched-trim-metrics.json

Use separately installed OCP 7.8.1.1 and NumPy. The reference is not a
runtime dependency. Original fixture SHA256:
`dd26e23d26e6c46ed74a9e794ce13948dbc68bcedfc6ae10f5803d0e28292de7`.
Actual recorded evidence SHA256:
`6181499d6bddd59cae5b5f6301a445ca0fb589ab857bd88cd76a896879d781e7`.
Timing fields are observations of one run, not speed comparisons.
