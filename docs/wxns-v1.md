# WXNS v1 — native untrimmed surface exchange

X0.3b design: exact binary interchange of a single supported tensor-product rational B-spline surface. It is not STEP, a B-rep, a mesh or a complete .w3d document. No model mutation or external dependencies. Producers call `exchange::encode(&Surface)`; consumers call `exchange::decode(&[u8]) -> Result<Surface, ExchangeError>`. Data is validated before returning an object.

## Byte contract
All integer/floating fields are little-endian. No padding beyond explicit reserved bytes.
| Offset | Field | Required |
|---|---|---|
| 0–3 | ASCII magic | WXNS |
| 4 | Version (u8) | 1 |
| 5 | Units (u8) | 1 = mm |
| 6 | Layout (u8) | 1 = row-major [v][u], u fastest |
| 7 | Flags (u8) | 0 |
| 8–9 | u and v degrees (u8 each) | 1–12 |
| 10–11 | u pole count (u16) | degree+1 to 256 |
| 12–13 | v pole count (u16) | degree+1 to 256 |
| 14–15 | Reserved | both zero |
| 16 onward | u knots, v knots | repeated binary64 knot vectors; lengths nu+pu+1 and nv+pv+1 |
| After knots | control net | nu*nv quadruples of binary64 x,y,z,weight |

Total bytes = 16 + 8*(nu+pu+1+nv+pv+1+4*nu*nv). Maximum is 2,101,472 bytes. Weight scale is canonical: max 1 exactly, all weights at least 1e-12. Surface::new normalizes weights before encoding. Native knot coordinates are not normalized. All geometry is untrimmed, open-clamped and nonperiodic. Interior knot multiplicity is limited to degree. Float values round-trip without decimal conversion; no refit or tessellation.

Malformed: invalid magic, length, counts or degree. Unsupported: unknown version, unit, layout, flags or reserved values. InvalidGeometry: invalid knot/control/weight data. Parser bounds allocation from the validated header and exact record length. No ignored trailing fields; version migration must be explicit. Face identity, trim loops, orientation, provenance, document revisions and multi-patch adjacency belong to future adapter/document envelopes. WXNS does not certify regularity, manufacturability or continuity.

Acceptance: exact structural and jet round-trip, known independent bilinear byte fixture, canonical header, all truncated prefixes rejected, unknown metadata rejected, nonfinite data/invalid weight rejected, existing NURBS regressions unchanged.
