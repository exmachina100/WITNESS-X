# B16: offset sheet / original side trim

The native `trim_offset_graph_against_side` function uses the existing exact
directional graph slab offset proof to obtain a translated original support.
It then traces a known regular crossing against an **unchanged** original
side surface and builds actual complementary native free-trim regions on
both supports. Each retained lower/upper region is explicitly selected in
native parameter space. Shared pcurve intervals, original seam maps and
whole-interval homogeneous lift bounds are returned through the existing
paired open partition. Independently evaluated off-grid measurements verify
the original graph plus the requested displacement and the original side
seam.

The supported profile is a single-cell certified polynomial graph and an
admitted single-cell side crossing from one domain side to its opposite on
both surfaces. The offset is directional; true normal offset is supported
only for the existing exactly axis-aligned constant-height plane profile.
No global intersection discovery, arbitrary offset-side intersections,
automatic solid-side choice, or closed final offset solid is claimed.
