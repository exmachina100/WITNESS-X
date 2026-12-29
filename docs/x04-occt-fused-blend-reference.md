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

Status: source checkpoint only until actual OCCT runtime and strict
native compilation are verified.
