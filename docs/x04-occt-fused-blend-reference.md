# Independent external OCCT readback: fused, blended and offset solids

The native fixture exports actual WITNESS X closed-solid geometry for
two world-axis placements: curved crossing Union and Intersection,
G1 and G2 native polynomial ridge blends, and the curved directional
thickness shell. Ten STEP entities with native topology inventory,
outward native volume bounds, independent analytic volume references
and 26 original world-space stations per actual source face (center,
interior and boundary). This is a distinct external interchange
acceptance harness, not a competitor modeling-operation or speed
benchmark. No runtime OCCT dependency in the kernel.

Run:
```
cargo run --release --example wx_k100_fused_blend_reference -- --emit /tmp/wx-solid-reference
python3 tools/occt_fused_blend_reference.py /tmp/wx-solid-reference
```

The reader requires OCP (independent external OCCT binding) and actual STEP
transfer. It requires closed, valid native OCCT B-rep inventory exactly
matching the emitted source, finds a deterministic one-to-one assignment
of original face samples to actual trimmed OCCT faces by geometric
distance (no UV relabeling or face order assumption), measures maximum
world-space gap <=0.001mm, and independently measures volume using
adaptive OCCT integration against the analytic reference and original
native volume interval. Load and transfer diagnostics are retained and
any diagnostic or failing result prevents an all-pass claim. The JSON
records version, per-case topology, sample count, measured gap, analytic
volume discrepancy and wall-clock readback time. No competitive
performance comparison or arbitrary assembly/PMI acceptance implied.

Actual pinned OCCT 7.8.1.1 execution verified on source commit b23b0f2deb37c22662b96ae7e562532573152eff in [GitHub native external readback](https://github.com/exmachina100/WITNESS-X/actions/runs/52513315432), job162464215952. Ten out of ten actual STEP solids accepted (2,808 original source face samples). Maximum world gap 1.0175362097255202e-15 mm, maximum independent analytic volume error 2.6645352591003757e-15 mm³, no native interval exceedance, zero load/transfer diagnostic files. Raw per-case evidence is preserved as the run artifact. No head-to-head operation speed or broad parity claimed.
