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

## Focused native regression evidence

Measured under pinned Rust 1.101.0:

- Signed directional offsets +0.125 mm forward and -0.125 mm reverse: five
  spans and 35 original off-grid stations each; original translation error
  <= 5.552e-17 mm, original side lift gap <= 4.237e-16 mm, full-interval
  lift bounds <= 3.284e-10 mm.
- Genuine curved original side: ten spans, five additional actual
  intersection refinement solves and 70 original off-grid stations;
  original translation error 5.552e-17 mm, side lift gap 9.744e-8 mm,
  whole-interval lift bound 1.082e-7 mm (target 1e-6 mm).
- The reverse 0.2 normalized step initially failed because decimal steps
  left a roundoff-size terminal span. Exact target selection inside a
  64-epsilon relative step guard fixes that actual tracer defect without
  loosening intersection or lift tolerances. Curved normal and absent
  crossings remain typed refusals.
