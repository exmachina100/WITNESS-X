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

### Actual measured native fixture (Rust 1.101.0, Linux)

One radius-5 mm target of height 4 mm; one offset radius-1 mm full-height
through tool; one independently offset radius-0.75 mm blind tool with
native cut parameter 0.5 and floor at z=3 mm. The complete native mixed
topology is 15F/36E/24V, Euler 0, genus 1, with independent outward exact
analytic volume bounds. The closed display used the same pre-existing mesh
algorithm, not a new tolerance or relaxed repair path.

- 10,433 indexed vertices, 20,866 oriented triangles; 1,224 independent
  paired original pcurve stations; 62,598 triangle-corner original
  support evaluations.
- Maximum original source and shared-edge gap:
  1.897149936107019e-15 mm.
- Boundary chord sample deviation: 0.009741851609018446 mm.
- Surface triangle sample deviation: 0.024333112336641493 mm
  against the existing default 0.05 mm limit.
- Actual OBJ/3MF mesh relative analytic volume error:
  9.902752904822343e-4. Binary32 STL quantization:
  2.572377161929804e-7 mm, relative volume error 9.90272148672311e-4.
- Actual focused native mesh/Boolean tests: 3/3 passed, including both
  previous equal-count cavity profiles. Old wrappers refuse mixed
  cap counts; damaged cap direction, invalid mixed height and
  overlapping tools are refused.
- Existing native blind, eccentric, coaxial and stepped cylinder
  Boolean tests and display/export/open trim examples passed 14/14.

The independent stdlib consumer decoded the actual mixed OBJ, 3MF and
STL exports and reproduced 10,433 vertices, 20,866 triangles and Euler 0.
It independently confirmed all 15 original face groups and 36 native
edge polylines against the known exact cylindrical supports, including
the recessed original blind floor and actual top section height. Maximum
actual emitted OBJ radius gap 1.776356839400e-15 mm and planar floor/cap
gap 8.881784197001e-16 mm. Independent signed mesh volume:
299.5288388464 mm³ (OBJ/3MF), 299.5288397884 mm³ (STL), versus exact
analytic reference 299.82574887697587 mm³ in the outward native interval.
These approximate mesh volumes do not replace the exact native volume
certificate.
The original default annulus consumer also retained independent decode
success (3,890 indexed vertices, 7,776 triangles and Euler 2).
Strict `cargo +1.101.0 fmt --check` and
`cargo +1.101.0 clippy --all-targets -- -D warnings` passed on the
exact source (all-target lint completed in 3m 13s in the shared worker).

Scope: exact bounded independent parallel-Z cut supports with strictly
separated offset tools. No arbitrary intersecting cuts, healing,
noncircular/tool-side taper, arbitrary native sewing or production app
pin changes. The display remains approximate with sampled deviation,
not a manufacturing-certified whole-surface tolerance. Benchmark
criteria are unchanged.
