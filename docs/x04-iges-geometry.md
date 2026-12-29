# G40 — native IGES format, bounded geometry-level entities 126 and 128

Implement first documented additional format using pure Rust native
rational B-spline curves and surfaces, IGES version 5.3 type 126 and type
128 form 0. The codec preserves original poles, positive normalized
weights, exact knots, native parameter domains and independent entity
order in standard 80-column S/G/D/P/T records. It checks standard
directory pointers and parameter record ownership, finite numeric values,
clamped nonperiodic full parameter domains and explicit mm/scale 1.
A planar curve requires exact constant coordinate and noncollinear
control net; nonplanarity requires a separated triple-product witness.
Open geometry only. No trims, wire topology, shells, transforms, mixed
units, unsupported entity relatives, associative data or periodic flags
are silently imported. No SAT, X_T or DWG licensed codec/provider access:
those formats remain unavailable.

Format source: [IGES 5.3, USPRO 1996, sections 4.23–4.24](https://www.paulbourke.net/dataformats/iges/IGES.pdf)
(parameter layout and fixed records); original independent implementation,
not external kernel source. Underlying geometry is native Rust, not OCCT.

The release fixture emits the actual original rational section and 3D
nonplanar rail of C26, its produced rational surface and actual C27
multi-section rational C2 loft with repeated native knot station.
The native codec requires coefficient-exact re-import. Pinned OCP
7.8.1.1 independently transfers all four real entities/geometry roots.
Its original curve positions and jets and actual surfaces at original
native parameters, including the C27 interior knot station, are compared
at original independent stations. No readback is counted as matched
modeling operation. This is geometry-level IGES, not general CAD
interoperability or production exchange replacement.

## Actual measured independent release result

Exact source `01882a50f6fc73f753e71f362d1f08853ae82ac3`:
[CI 52539668036](https://github.com/exmachina100/WITNESS-X/actions/runs/52539668036).
Native exact coefficient roundtrip, strict all-target Clippy, formatting
and actual independent OCP 7.8.1.1 all succeeded. All four actual IGES
roots transferred independently. 865 original stations including actual
C27 interior native knot position and tangent.

| Original geometry | Type | Stations | Position gap mm | First jet gap |
|---|---|---:|---:|---:|
| Rational planar section | 126 | 23 | 9.155133597044475e-16 | 2.237726045655905e-16 |
| Rational nonplanar rail | 126 | 23 | 5.608549598219476e-15 | 1.8013347191190246e-15 |
| Native rational C26 sweep | 128 | 399 | 3.765870117049956e-15 | 1.8318679906315083e-15 |
| Native multi-span C27 C2 loft | 128 | 420 | 8.881784197001252e-15 | 2.996126343339816e-15 |

Original IGES produced by the native encoder, its native original
geometry sample data and measured reader report are preserved in the
workflow artifact. Native adversarial checks reject malformed
parameter record owner, unsupported transformation pointer and wrong
physical unit. General trimmed IGES and proprietary formats remain
unavailable.
