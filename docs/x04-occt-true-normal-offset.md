# C37 — independent OCCT matched true circular extrusion normal offset

This comparison is limited to C22's admitted exact rational circular extrusion
charts. It is neither general NURBS offset parity nor an external aggregate
kernel ranking. It does not use projection-axis displacement.

Reproduce using the independent dependency pinned in the CI workflow:

```sh
cargo run --release --example occt_cylinder_offset_native -- --emit /tmp/wx-occt-normal
python -m pip install cadquery-ocp==7.8.1.1.post1 numpy==2.2.6
python tools/occt_cylinder_offset_reference.py /tmp/wx-occt-normal
```

The emitter writes the exact *stored native* source poles and normalized
weights after constructing each C22 fixture, then original native differential
evaluations and actual native offset positions/differentials at 171 stations.
These include native domain endpoints and interior stations distinct from C22's
acceptance tests. The OCCT runner constructs the identical rational quadratic
U/linear V B-spline with same native domains [-3,7] and [4,9], checks backread
pole/weight identity and independent source positions/jets, derives OCCT offset
sign from original parameter-normal orientation versus radial direction, then
calls **Geom_OffsetSurface** on the actual original B-spline. The offset target
is not reconstructed from Witness X output or an analytic substitute. The three
regular results form valid independently checked bounded B-rep faces;
the numerical output comparison uses the same original native parameters.

## Actual CI observation

Source checkpoint `3cc8cec358daa9add1fc6e5bb45716171cd5ba84`, independent
[OCCT CI run 52525806888](https://github.com/exmachina100/WITNESS-X/actions/runs/52525806888)
**success**, OCCT 7.8.1.1. The complete measured JSON is committed as
`docs/evidence/occt-true-normal-offset-c37.json` directly from that run's report.
The artifact contains the original three CSV manifests plus report.

| Original native chart | Signed outward-radial step | Corrected OCCT signed step | Matched offset stations | Max gap mm | Max normal angle deg |
|---|---:|---:|---:|---:|---:|
| Quarter radius 3 | +0.75 | +0.75 | 171 | 2.828346e-15 | 2.226407e-14 |
| Short arc radius 25, reversed U | -12.5 | +12.5 | 171 | 1.071581e-14 | 4.780762e-14 |
| Quarter radius 3, reversed U/V and odd world permutation | -1.25 | +1.25 | 171 | 3.774758e-15 | 4.454018e-14 |

All **513** matched accepted stations pass 1e-8 mm position/displacement
and 1e-7 degree normal gates. Largest original source position difference
1.517730e-14 mm and first-jet difference 3.004280e-15 mm/native parameter.
Largest signed normal distance error 3.552714e-15 mm; max deviation from OCCT
source position plus requested normal displacement 3.972055e-15 mm.

**Singularity**: radius 3 with step -3: native typed `RadiusCollapse`. OCCT
actually constructed the offset object, but independent evaluation of all 171
stations yielded max differential area 3.112038e-16 mm²/native UV, below the
1e-10 regularity floor. It is classified as constructed but singular, not
an OCCT API exception, not a usable offset and not a false matched refusal.
Total original source stations = 684. Genuine matched regular cases = 3.
No speed ranking, extrapolated parity, general normal-offset coverage, or
claimed OCCT rejection of other native profile restrictions.

Source and offset station observations are numerical evidence; the native C22
whole-cell exact certificate is separate and remains unchanged.
