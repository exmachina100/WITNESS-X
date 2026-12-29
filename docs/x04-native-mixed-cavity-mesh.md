# Native mixed through-hole and blind-cavity Boolean + closed display

The preceding native mesh increment supports two through bores or two blind
cavities. Neither native sewing profile admitted the mixed case with unequal
cap ring counts. This increment implements an explicit actual native mixed
offset cylinder cut: one original full-height through cylinder and one
separately contained positive-depth original blind cylinder which ends beyond
the target top.

## Bounded exact native implementation

The earlier single-through and single-blind native certificates are reused;
a joint exact L1 containment and axis-separation proof ensures the disjoint
removed volumes are additive. The lower two-ring original cap and original
through sides are unchanged from the first certificate. The upper cap
retains the target's original plane and outer loop, with both original
exact circular pcurves, while the original blind supports and original
reversed blind floor are reused at their original UV coordinates. The
new top section identities are explicitly mapped to the original blind
side and its native height parameter (not mislabeled original top tool
edges). Source operands are 0=target, 1=through and 2=blind. No source
mutation, snapping, fitted curvature, or tessellation-based Boolean.

A new *separate* native mixed offset-hole sewing admission verifies
one 2-ring lower cap and one 3-ring upper cap, exact shared outer circles,
the identical common through circle, opposite outward cap orientations,
positive height and strict within-cap original disjoint hole placement.
It then invokes unchanged actual paired edge/vertex sewing. It does not
claim embedding itself; the Boolean gives the separate exact cut and
enclosure certificate. The pre-existing equal-ring-count and blind-only
wrappers deliberately continue to refuse the new mixed topology.

The exact result has 15 native faces, 36 edges, 24 vertices, Euler 0 and
genus 1. Its native analytical volume interval derives from cylinder
areas and independent through and blind heights; it is not based on
mesh volume.

## Actual display and external mesh validation

The native multi-hole closed mesh builder can now consume the unequal-cap
mixed shell. It uses the unchanged canonical shared edge IDs and original
surface UV corner reconstruction, preserving the separate source identity,
closed incidence, signed volume, winding and sampled chord/surface
deviation validation. This extends actual native supported topology rather
than merely counting another test of an existing cavity profile.

Reproduce with:

```sh
cargo +1.101.0 test --test native_multi_hole_display_mesh -- --nocapture
cargo +1.101.0 run --example wx_native_mesh_export -- --out mixed --profile mixed-cavity
python3 tools/native_mesh_export_reference.py mixed mixed-cavity
```

The independent stdlib decoder uses the explicit expected genus-one
Euler and analytic mixed cavity volume, not the mesh's own claimed
topology. STL, OBJ and 3MF retain the original native display's indexed
topology under their existing precision and validation gates.

Scope: exact bounded independent coaxial-Z cut supports with strictly
separated offset tools. No arbitrary intersecting cuts, healing,
noncircular/tool-side taper, arbitrary native sewing or production app
pin changes. The display remains approximate with sampled deviation,
not a manufacturing-certified whole-surface tolerance. Benchmark
criteria are unchanged.
