# Actual native Union / Intersection over a closed ellipse crossing

The preceding B21 admits actual Difference only when the result is a
positive two-face ellipse lens. The new operation
`graph_slab_ellipse_boolean` constructs the full closed native min/max
graph envelope of two existing certified positive common-lower slabs,
whose original unit-weight biquadratic upper supports differ by the
complete exact ellipse polynomial already proved by B19.

Outside the single strictly interior ellipse the chosen source slab
supplies its original four side faces, lower support and upper annulus.
Inside the ellipse, the other original upper support supplies the disk.
No planar substitute, mesh, sampled interpolation, or artificial wall
is introduced along the internal section. The native bounded exact
height-sign proof establishes max/min selection over the full rectangle.
Both source slabs have independently certified positive thickness, and
the original side walls are retained verbatim. The ellipse pcurves are
the original paired B19 rational quadratic arcs, preserving control
coefficients and original parameter intervals under exact traversal
reversal where necessary. Both outer and inner face orientation are
physical, including reversed projection and world-axis permutation.

The actual result has **7 faces, 16 edges, 12 vertices**: five unchanged
exterior lower/wall faces, one annular top (four outer isoparametric
edges and four original curved inner edges), and one original trimmed
inner graph disk. The annular face contributes zero to Euler, so
V−E+sum(face Euler)=12−16+6=2, genus 0. It is genuinely native closed
orientable topology, not a topological count asserted on a proxy.

`NativeHoledTrimShell` is a distinct ring-aware wrapper. Its sewer
accepts exactly one full-rectangle outer CCW face with one strict CW
rational quadrant hole and otherwise disk faces; original arc identities
are flattened outer then hole and resolved with `ring_arc`. The bounded
quadrant control hull verifies orientation of the hole; positive rational
arcs lie in the respective quadrant and preserve winding when replaced
by chords about the shared center. Each ring receives independent
closure, identity, vertex link, regularity, opposite manifold incidence
and whole-span paired lift validation. The old public disk-shell sewer
continues to refuse multi-ring faces, preventing accidental use by
existing disk-only consumers. The generic holed sewing result itself
explicitly does not prove embedding; only the new graph envelope proof
establishes enclosed solid volume.

Union volume is the exterior source slab plus the positive exact ellipse
lens; Intersection is the exterior source slab minus the positive lens.
The lens integral is |k|π rx ry/2. Interval arithmetic uses outward-rounded
source volume, π adjacency and nonnegative product/add/subtraction
bounds; a nonpositive or nonfinite result is refused. Explicit bounded
point classification uses the two original independently certified
graph height intervals and correct union/intersection set membership,
not a visual or sampled proxy. Original operand/face identity is exposed
for every actual output face.

Nonidentical lower support, different projection axes, incorrect conic,
unsupported Difference or general non-ellipse crossings are refused.
This is a bounded native curved Boolean capability, not general trimmed
B-rep Boolean, hole sewing arbitrary topology, or STEP interchange claim.

## Measured native verification

Four genuine closed 7-face/16-edge/12-vertex annular solids were built
and independently checked at both Union and Intersection signs, with
normal and reversed native UV and world-axis permutation:

| Operation | Projection axes | Analytic volume (mm³) | Outward interval width (mm³) |
|---|---|---:|---:|
| Union | 0,1,2 | 133.4315081038 | 8.242295734817e-13 |
| Intersection | 0,1,2 | 121.9018252296 | 7.105427357601e-13 |
| Union | 1,0,2 | 144.7648414371 | 8.526512829121e-13 |
| Intersection | 1,0,2 | 133.2351585629 | 8.242295734817e-13 |

The old five exterior lower/wall faces were exactly identical to their
source objects. All original conic UV curves are bit-value identical to
the original B19 arcs or exact reversed Bézier objects. The actual
annular hole excludes the center and the inner disk includes it.
704 off-grid paired lift checks on real sewn edges independently
measured max gap 1.884110950421e-15 mm across all outputs. Forty-eight
analytic above/below/inside classification checks passed. Actual source
intervals enclose the separate analytic integral, width at most
8.526512829121e-13 mm³. In addition to invalid spec and unsupported
Difference, unequal lower supports, flipped hole winding with correctly
reversed arc identities, and use of the old disk-only sewer on the
actual holed output were all explicitly refused.
