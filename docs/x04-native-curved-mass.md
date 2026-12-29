# G43: source-native curved mass properties

`mass_properties` now accepts three admitted native curved-solid families, in addition to polynomial graph slabs and orthogonal solids. Output is outward binary64 intervals for unit-density volume (mm³), complete material boundary area (mm²), centroid (mm), and centroidal world-axis inertia (mm⁵). No triangle mesh participates.

- `native_torus_mass_properties`: takes the actual `NativeRationalRevolve` and its original spec. Reconstructs the certified closed four-quadrant original rational circular meridian and compares its entire native result (including shell, source map and certificate), then applies exact analytic ring-torus formulas. The spec's world-axis permutation, center, and both signed chart traversals are honored; orientation does not change positive material mass. Caller-supplied changed source or incompatible spec refuses. This applies to both original and C28 offset ring torus results of that same native type when the offset branch is integrated; arbitrary toroidal approximations are not admitted.
- `native_cylinder_mass_properties` and `native_annular_cylinder_mass_properties`: certified native cylinder / coaxial through-cut result. Includes inward cavity wall and annular caps. Uses the actual constructor-certified radius and height, and independent original native volume interval cross-check. Not general eccentric or partially intersecting Boolean certification.
- `native_rational_extrusion_mass_properties`: takes the actual G20 `EmbeddedNativePlanarExtrusion` and immutable original source region. Integrates area, first and second planar moments via Green's theorem directly over the original positive rational Bézier trim controls. Interval de Casteljau subdivision restricts homogeneous controls and derivative hulls over each full subinterval; arc-length uses derivative norm enclosure. Product with exact signed extrusion length gives volume/moments, cap area + boundary perimeter × height gives complete area. Coordinates are translated from exact affine source-plane chart; centroidal inertia is permutation/reflection stable. Area cross-check intersects both independently bounded Green areas; moments never depend on the existing test samples. Precision options govern reported absolute area width and raw moment interval widths scaled by source area/radius. Budget exhaustion explicitly refuses; no fallbacks.

Boundaries: only the admitted G20 star region with one ring, finite positive rational Bézier controls and exact unit signed affine chart. No general arbitrary B-rep mass claim; no altered WX-K100/WX-D100 criteria or benchmark score. Run with the repository's pinned compiler:

```
cargo test --release --test native_curved_mass --test native_mass_properties -- --nocapture
cargo clippy --all-targets -- -D warnings
cargo fmt --all -- --check
```

The tests construct actual native torus/cylinder/annulus and rational ellipse/rounded rectangle extrusions, independently check analytic area/volume and inertia, test reversed axes and signed charts and verify explicit refusal when target intervals cannot be justified. The ellipse perimeter reference is separate dense numerical quadrature, not a new certificate.
