# G41 native trimmed display mesh — bounded preview

Native API `display_mesh::mesh_native_shell` and
`display_mesh::mesh_native_holed_shell` consume existing validated native
shells. They do not reconstruct, heal, weld by geometric proximity, or
replace native geometry. The admitted profiles are convex sampled disk rings
and the existing one-rectangle/one-quadrant-ring native holed shell.
Unsupported nonconvex rings, failed cyclic registration, nonregular triangles,
invalid options, excess complexity, and unmet requested sampled tolerance
return typed failure. Not general trim tessellation yet.

- All original face IDs remain on filled triangles; edge IDs remain on
  explicit canonical polylines. Boundary vertices are keyed by native
  vertex IDs, intermediate seam nodes by original edge ID plus ordinal
  (from the lower endpoint ID). Both original paired UVs are evaluated;
  canonical draw positions aren't snapped/averaged. A gap beyond the
  requested seam tolerance refuses.
- Per-face corners retain original native UV and outward oriented analytic
  first-jet normals, including the hard-seam distinction between neighboring
  faces. All indexed triangle edges require exactly two opposed directed
  uses and the Euler characteristic must equal the original native shell.
- Filled disk rings use radial layers; the annulus matches opposing ring
  orientations by admissible cyclic registration and constructs a strip.
  The mesh's UV area equals the sampled outer polygon minus the sampled
  hole polygon; intermediate UVs and triangle centroids are tested against
  original native trims. Native edge samples stay exact; chords approximate
  the trim between samples. This is a viewport approximation, not an exact
  trim/solid or a certified whole-span error bound.
- Edge quarter/midpoint/three-quarter chord samples and per-triangle
  centroid/three midpoint source-lift residuals must satisfy the requested
  sampled display deviation. Finer subdivisions can reduce approximation
  error; no hidden tolerance loosening. Separate whole-edge lift bounds
  remain in the untouched native sewer.

The disposable native example constructs the real admitted curved annular
graph Boolean solid, emits exact mesh indices in a self-contained browser
preview, and draws filled projected triangles and all native edge
polylines on Canvas. It does not modify production Witness 3D or the
Witness 3DX pin. Browser CI checks actual filled and edge pixels.

```sh
cargo +1.101.0 test --example wx_native_display_mesh -- --nocapture
cargo +1.101.0 run --release --example wx_native_display_mesh -- --out preview.html
chromium --headless --no-sandbox --disable-gpu --dump-dom "file://$(pwd)/preview.html"
```

The native example also exercises a six-face disk-only curved slab, the
annular solid in normal and swapped/reversed native charts, original source
position checks, edge ID correspondence, determinism and explicit tolerance
refusal. Full arbitrary or multiple-hole mesh, OCCT/Parasolid comparison,
interactive 3DX production integration, and certified unsampled deviation
remain unproven. Existing WX-K100/WX-D100 criteria are unchanged.
