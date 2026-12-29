# Native multi-mixed offset cavity geometry and watertight export

The preceding native mixed cut admitted exactly one through plus one blind
cavity. This increment admits a bounded new family of three/four original
cylindrical tools: one or two exact full-height through bores, plus one or two
independently offset true blind cavities. Each tool retains its own actual
radius, height and source data. The upper target cap can now contain three
or four exact circular holes; the lower cap retains only the through holes.

## Exact original geometry and topology

`offset_cylinder_multi_mixed_difference` separately obtains the preexisting
native through and blind cut certificates, then uses the joint strict
L1 containment and pairwise axis-separation proof for **every** tool pair,
including cross-family pairs. It combines the retained native original
side/floor supports and exact upper cap pcurve rings on the original target
plane. No synthetic tessellated shape, approximate clipping, fitting,
healing or tolerance welding is used.

Original source operands are numbered 0=target, 1 through the through-tool
count in original input order, then the blind tools in original input
order. Only the positive blind operand namespaces and new native IDs shift
by the through count; the existing original IDs, UV supports, directions,
retrim parameter intervals and new section-to-original vertical/side
provenance remain unchanged. Both independent source groups' radius and
height certificates stay intact.

The separate `sew_closed_native_multi_mixed_offset_holes_shell` admission
requires an identity-XY lower 2–3 ring cap and upper 4–5 ring cap with
strictly matched outer circles and all lower through circles appearing
exactly once in the upper cap. There must be one or two remaining blind
circles, opposite correct cap orientations, positive height and strict
exact containment/disjointness within each cap. It then invokes the
unchanged native paired manifold edge/vertex incidence algorithm.
Only this separate profile uses the five-ring offset limit; the existing
equal-hole, blind-only and single-mixed three-ring limits and wrapper
admissions remain unchanged. Sewing alone never claims embedding; the
Boolean's independent exact geometry predicates supply that proof.

For n through and m blind tools, actual native topology is
F=6+4n+5m, E=12(1+n+m), V=8(1+n+m), genus=n, Euler=2−2n.
Analytic volume is the target cylinder area-height integral minus
the separate disjoint through and blind integrals, with outward interval
arithmetic; it is not estimated from display triangles.

## Real consumer geometry

The existing constrained multi-hole native display mesh accepts the
new unequal-cap topology using unchanged canonical edge identities,
native source UV corner evaluation, original seam and winding checks,
closed incidence and sampled tolerance admission. No change to the
established mesh or serializer algorithm is required.

The four-tool fixture has an 8 mm-radius target of height 4 mm. Two
through tools have radii 1 and 0.75 mm, while the two blind tools have
different radii 1.25 and 0.5 mm, different actual floor heights z=1 and
z=3 mm, and distinct original cut fractions 0.5 and 0.25. All four tool
centers are laterally offset. This is an actual native genus-two body
with three/five cap rings, not two tools relabeled as multiple features.
The independent reader checks the actual exported OBJ vertices against
the analytic original cylindrical supports and distinct floor/section
heights, verifies all original face and native edge groups and checks
OBJ, binary STL and 3MF indexed topology, signed volume, precision and
no collapsed binary32 source vertices.

```sh
cargo +1.101.0 test --test native_multi_hole_display_mesh -- --nocapture
cargo +1.101.0 run --example wx_native_mesh_export -- --out multi-mixed --profile multi-mixed-cavity
python3 tools/native_mesh_export_reference.py multi-mixed multi-mixed-cavity
```

## Measured native fixture (Rust 1.101.0 Linux)

Focused actual native tests passed **4/4**, including the unchanged
two-blind, two-through and single-mixed geometry profiles. The new
four-tool mixed fixture has 24F/60E/40V actual native topology, genus 2
and Euler −2; the two distinct three-tool combinations are also admitted:
two through + one blind (19F/48E/32V, genus 2) and one through + two
blind (20F/48E/32V, genus 1). Old wrapper refusals, invalid cross-family
overlap, unsupported total count and damaged cap direction passed.

Four-tool actual closed display: **16,450 vertices and 32,904 oriented
triangles**, with 98,712 source support triangle-corner evaluations and
2,040 independently reconstructed paired original pcurve stations.
Maximum source position and paired gap 2.360366527284141e-15 mm,
sampled boundary chord deviation 0.01558696257442947 mm, sampled surface
triangle deviation 0.038932979738626916 mm below the unchanged 0.05 mm
limit. Actual OBJ/3MF approximate signed mesh volume relative analytic
error 9.902752904751289e-4; binary STL vertex quantization gap
3.173544045487262e-7 mm, relative volume error 9.902712043858841e-4.
The exact native analytic volume is separately enclosed by outward
interval arithmetic.

The independent actual OBJ/STL/3MF reader passed the new four-tool
profile, independently validating all 24 source face groups and
60 native edge groups, including each distinct through/section/floor
support and original analytic radius. Maximum actual emitted OBJ
radial gap 2.664535259100e-15 mm and plane gap 8.881784197001e-16 mm.
Independently reconstructed signed volume: 768.3395296407 mm³
(OBJ/3MF), 768.3395327834 mm³ (STL), with exact analytic reference
769.1011515069513 mm³ in the native interval. No binary32 source
vertex collision, Euler −2. The existing native blind, eccentric,
coaxial and stepped Boolean tests and native display/export/open
trim examples all passed **14/14**.
The existing default-annulus and single-mixed-cavity actual file consumer
decoders also remained green; their independently checked Euler values
2 and 0 and original source topology remain unchanged.
Direct native sewing, embedded graph lens and graph ellipse slab
Boolean regressions also passed **9/9**, including previous open,
nonmanifold, pinched and orientation refusals and unrelated curved
annulus admission. Strict pinned `cargo +1.101.0 fmt --check` and
`cargo +1.101.0 clippy --all-targets -- -D warnings` passed (1m55s lint).

Scope: one/two full-height through and one/two strict blind parallel-Z
circular tools in a target original circular cylinder, total three or four.
Strictly separated exact conservative lateral support is required.
No arbitrary intersecting, noncircular or tilted tools, arbitrary
sewing, manufacturing certification, production changes or modified
benchmark criteria.
