# G42 native display-mesh exchange

Additive native `mesh_export::export_native_display_mesh` exports G41's
actual approximate indexed mesh in three distinct formats. No additional
kernel dependency, no native NURBS/STEP serialization changes.

- **STL binary:** little-endian 80-byte header, count, oriented geometric
  normal and three binary32 positions per triangle. All vertices undergo
  actual binary32 conversion; reject nonfinite conversion, changed vertex
  identity by exact binary32 coincidence, or a measured position gap beyond
  the caller's millimetre tolerance. Recheck the rounded indexed mesh for
  valid orientation and topology. STL has no standard units or persistent
  edge IDs; header documents millimetre interpretation.
- **OBJ:** original full precision positions, separate per-corner analytic
  normals and native face groups; original shared edge polylines appear as
  separate native edge groups. OBJ coordinates are in millimetres by
  documented convention (the format has no standard physical unit field).
- **3MF Core:** deterministic uncompressed OPC ZIP with CRC32, model content
  type, root StartPart relationship, millimetre unit, indexed vertices,
  counter-clockwise triangles, one model object and one build item.
  Based on the public [3MF Consortium Core Specification](https://github.com/3MFConsortium/spec_core/blob/master/3MF%20Core%20Specification.md)
  sections 2, 4 and Appendix C. No materials, assemblies, proprietary
  extensions, native edge IDs or ZIP64.

Before any serialization, independent validation checks all finite positions,
nondegenerate and consistently oriented triangles, two opposed uses per
edge, single vertex-link cycles, one connected component, all vertices
referenced, matching Euler characteristic, positive signed mesh volume and
original edge sample incidence. Rounded STL is revalidated. Typed refusal
rather than quiet welding, hidden tolerance changes, topology repair or
format fallback. This proves the admitted mesh topology, not exact NURBS,
certified whole-surface deviation, arbitrary shell-embedding/self-intersection
freedom, slicer/manufacturing certification, or commercial parity.

## Run

```sh
cargo +1.101.0 test --example wx_native_mesh_export -- --nocapture
cargo +1.101.0 run --release --example wx_native_mesh_export -- --out exported
python3 tools/native_mesh_export_reference.py exported
```

The disposable example constructs the actual native curved annular graph
Boolean and its G41 approximation, produces .stl/.obj/.3mf bytes and a
separate native reference JSON. The stdlib reference parses the actual files
independently: OBJ indices, normals and source groups; ZIP directory/CRC
and 3MF XML content types, relationship, units and topology; binary STL
facet records, exact binary32 correspondence and mesh volume. Native tests
also cover reversed source chart and open/orientation/nonfinite/precision
refusal. Existing benchmark criteria and app production pins are unchanged.
