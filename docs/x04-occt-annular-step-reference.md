# STEP-ANNULAR-BOOLEAN-OCCT001 — independent actual annular readback

Reproduce:

```sh
cargo run --release --example wx_k100_annular_step_reference -- --emit /tmp/wx-annular-step
python -m pip install cadquery-ocp==7.8.1.1.post1 numpy==2.2.6
python tools/occt_annular_step_reference.py /tmp/wx-annular-step
```

The emitter writes four actual WITNESS X certified native annular curved
Boolean solid STEP outputs (Union/Intersection, two axis/native-UV
profiles). It independently evaluates 26 strictly inside original
trimmed source-support world stations per original face, explicitly
excluding the annular hole, and includes the center support positions of
the original annulus and inside disk. The true original 7-face shell,
not a sample proxy, is serialized. Analytic volumes are calculated from
the exact known original slab fixtures plus/minus the ellipse integral.

Pinned OCP 7.8.1.1 (cadquery-ocp 7.8.1.1.post1) reads the actual STEP
files and validates independent one-solid/one-closed-shell B-rep,
BRepCheck, 7 faces, 16 edges, 12 vertices, exactly one 2-wire face and six
1-wire faces. It matches original source stations one-to-one with the
actual imported trimmed faces by world-space distance. The matched
annulus must be the 2-wire face, and the original annular support's hole
center must have **strictly positive distance >0.49 mm** to its trimmed
face (not silently admitted as part of the surface). The original inner
disk center must lie on its actual imported disk. Independently measured
adaptive OCCT volume must match the separate analytic volume within
relative 1e-9. Position target 0.001 mm. No manual shape healing, fitting,
native runtime or reference fabrication is used in the external reader.

## Actual local results

**4/4 external reads passed.** Each has actual closed valid
1-solid/1-shell/7-face/16-edge/12-vertex topology; one genuine annular
2-wire face, six 1-wire faces, no OCCT load or transfer diagnostics.

- 728 original trimmed-face stations: max world gap
  1.8038988979531736e-15 mm.
- 4 actual hole-center exclusion probes: min gap 0.5009743530450301 mm.
- 4 actual inner-disk center inclusion probes: max gap
  8.673617379884035e-19 mm.
- Max analytic volume absolute error 5.684341886080802e-14 mm³,
  relative 3.9266038836860635e-16; all interval exceedances zero.

| Native original solid | OCCT annular hole-center gap (mm) | OCCT volume (mm³) |
|---|---:|---:|
| Axis 0 Union | 0.5009743530450302 | 133.431508103758 |
| Axis 0 Intersection | 0.5087016413541209 | 121.90182522957532 |
| Axis 1 Union | 0.5238162907927367 | 144.76484143709132 |
| Axis 1 Intersection | 0.5009743530450301 | 133.23515856290865 |

The machine-readable actual per-case result with original emitted file
and source/probe SHA-256 hashes is preserved at
`docs/evidence/x04-occt-annular-step.json`. A separate pinned reader
workflow reproduces the fixture and uploads original STEP and all
measurement records. These are bounded genuine annular native STEP
interoperability results, not general AP conformance, arbitrary curved
Boolean or comparative OCCT modeling performance claims.
