# Original opposing trimmed bridge map inference
The disposable Witness 3DX surfacing adapter previously admitted automatic free-rail handle maps only on full untrimmed native G1 grid edges. A RuledTwo request with a trimmed selected edge and infer_corner_map was refused even when the original exact pcurve and retained supporting region were available.

The new bounded route accepts whole original trim arcs from immutable original FreeTrimRegion inputs at requested G1 or G2. It computes the positive native transverse handle scale from the actual original midpoint pcurve tangent, composed world cross-leg (the source Su and Sv scaled by the original selected inward UV offset), and the transverse clearance between the two original selected boundaries. An affine transverse parameter map retains zero acceleration and jerk; the strict native solver enforces the requested G1/G2 order, original trim side and independent original geometry residuals. No surrogate wall strip is accepted as the source. For the admitted shape-control combination, Flatness and Tension continue to drive the positive handle factor; Normal requires the same original midpoint perpendicular cross-leg proof as the earlier grid path.

Evidence records the actual original ring/arc, midpoint pcurve UV, inward source UV vector, requested order and native map scale. The old grid behavior and its serialized fields remain unchanged; original_trim is absent for grid edges. Exact selected-boundary geometry and old tolerances remain authoritative.

Admission is intentionally narrow: whole selected original Bezier trim arcs, positive nonsingular map and an existing admitted exact kernel strip/jet and matching profile. Incomplete original arcs, singular/incorrect retained-side offsets, unsupported shape combinations or failed native geometry certification refuse. This does not claim arbitrary trimmed G1/G2, general N-sided fill, commercial parity, or a changed benchmark score. No production pin or integration mutation.

## Pinned native Rust 1.101 verification
Five focused adapter tests passed through the real JSON and typed fill entrance. Each positive order combination independently compared the two returned native edges to the original full nonplanar quadratic graph supports at 129 original pcurve stations per edge (258 per operation). The curved original pcurves are polynomial Bezier (unit rational weights); genuine non-unit weights and partial original arc inference are not credited here.

| Requested order | Max paired position (mm) | Max normal angle (deg) | Max G2 shape gap (1/mm) |
|---|---:|---:|---:|
| G1/G1 | 3.662475e-15 | 1.395809e-13 | not requested |
| G1/G2 | 3.662475e-15 | 9.612817e-14 | 3.352906e-14 |
| G2/G2 | 3.717176e-15 | 3.164678e-12 | 2.180269e-13 |

The test independently recomputed each original midpoint tangent, its projected original cross-leg and original opposing boundary clearance, then checked the resulting map ratio against the published evidence. G2/G2 returned physical interior midpoint [5.000000000000006, 4.175926598427007, 0.7577590033195547] mm. Wrong retained-side offset refused without changing continuity. Flatness/Tension changed actual output control positions while preserving the hard continuity bounds. Source request remains unchanged.
