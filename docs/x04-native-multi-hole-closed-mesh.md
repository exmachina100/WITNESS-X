# Native closed display/export with multiple holes

## Implementation

The pre-existing closed display builder accepted a convex disk or a single
four-arc annulus only. A valid native Boolean with two separated through bores
or two blind cavities therefore could not be converted to a watertight display
mesh. This increment adds a constrained multi-hole face path (3–9 original
trim loops, still subject to the existing native shell admission and bounded
triangulator's limits). It operates on the actual retained original native
surface and pcurves, not synthetic caps or a voxel approximation.

The open-trim constrained triangulator receives the original face and exactly
the shell-wide edge division count, without refinement changing the boundary.
The result's stations are remapped by original ring, arc and exact ordinal to
the canonical native vertex/edge-sample identities already used by neighboring
side faces. The closed builder re-evaluates original UV geometry, normals and
triangle samples; the two original trim directions determine face winding.
The existing independent polygon-area, paired seam gap, directed closed
incidence, Euler, chord and sampled surface-deviation gates remain unchanged.
The established disk/single-annulus paths are unchanged. Multi-hole faces use
no interior refinement in this bounded profile; a face exceeding the requested
sampled deviation is refused rather than sampled under a weakened limit.

Consumers can export the merged closed topology through the existing STL,
OBJ and 3MF APIs. No destructive sewing, proximity welding, native ID mutation
or production application pin changes.

## Reproduce

```sh
cargo +1.101.0 test --test native_multi_hole_display_mesh -- --nocapture
cargo +1.101.0 run --example wx_native_mesh_export -- --out blind --profile blind-two
python3 tools/native_mesh_export_reference.py blind blind-two
cargo +1.101.0 run --example wx_native_mesh_export -- --out through --profile through-two
python3 tools/native_mesh_export_reference.py through through-two
```

The fixtures are actual native rational circular-cylinder Boolean operations
with two offset tools. Blind cuts have different floor levels, retain their
source sides and caps, and are genus zero. Through cuts retain both original
two-hole caps and are genus two. The independent decoder verifies OBJ native
face and edge groups, STL exact binary32 topology and quantization, 3MF ZIP and
indexed triangle topology, positive signed volume and the specified analytic
volume. The test independently reconstructs each triangle corner from original
operand surface UVs and each shared station from both native pcurves, rather
than trusting only self-reported evidence.

## Scope

This is approximate display and mesh interchange, not STEP/NURBS export,
arbitrary curved topology or a certified manufacturing tessellation. The same
sampled-deviation tolerance is enforced, not a whole-face Hausdorff certificate.
All source-profile, complexity, winding, incidence and quantization refusals
remain typed. Original benchmark criteria are unchanged.
