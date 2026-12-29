# General existing-region UV trim partition and paired handoff

The previous paired open partition only accepted a single strict native
axis graph crossing opposite sides of a rectangular support domain. The
old closed partition similarly constructed inside/outside from a new
interior loop on an untrimmed rectangle, and the free-region clipper
returned interior pcurve fragments without ownership/topology. The
test-first Rust 1.101.0 red compile on accepted C28 showed the new reusable
existing-region open/closed partition interfaces were missing (E0432).

## Native stage-two interface

- `trim::partition_free_region_by_open_pcurves(source,cutter,picks)`:
  a continuous exact original rational Bezier cutter chain between two
  explicit original **outer-arc** native parameter picks on an existing
  canonical `FreeTrimRegion`. The cutter can be non-axis-aligned with
  independent native segment intervals and direction. Homogeneous
  de Casteljau splits the original boundary arcs at the supplied picks;
  the entire native original support and every retained original/cutter
  arc are preserved, rather than fitting replacement 3D or UV geometry.
- `trim::partition_free_region_by_closed_pcurves(source,cutter)`:
  a strictly interior original simple rational cutter loop on an existing
  trimmed region, retaining complete old holes on their unique owning
  child. Inside child outer is the original cutter; outside child keeps
  the original outer loop and adds the reversed original cutter as a hole.
- `trim::partition_paired_free_regions_by_open_pcurves(a,b,segments,picks_a,picks_b,tolerance_mm)`:
  direct handoff of already constructed common-parameter paired native
  pcurves from the intersection stage. Whole-span lifted agreement is
  revalidated on the **actual current original supports**, ignoring stale
  incoming evidence. Both independent restricted chart partitions
  succeed atomically or no result is returned.
- Each immutable child exposes its native `FreeTrimRegion` and per-output
  arc use: original ring/arc or original cutter segment index, exact
  retained native source interval, target ring/arc and reversal. Every
  original hole has a unique owner side and target ring. The two cutter
  uses preserve the identical native domain with opposite traversal.
- Revalidation checks original immutable source equality and exact
  replay of the original partition request and paired lift certificate.
  This is a transaction-safe pure result for a document layer, which
  must still check its own revision before committing any B-rep edit.

## Admission and topology

Open picks are strictly interior to explicitly identified original arcs.
The original split point and supplied cutter endpoint must agree **exactly**
in native UV; there is no healing or tolerance weld. The endpoint
transversality uses the existing relative UV crossing bound 1e-7.
Cutter chain closure/joins are exact. Strict interior membership is
checked against the original material (including original holes). Each
complete child Jordan loop undergoes the existing native control-cone,
adjacent separator and nonadjacent rational arc separation validations.
Original outer intervals are traversed unchanged in the two complementary
children, and their new seam use is opposite. This establishes the
complementary Jordan partition for the admitted topology, without
assuming source orientation from a signed polygon approximation.
Original loop sense (outer versus hole) is explicit, and arc traversal
is preserved; no forced clockwise/counterclockwise reorientation of
the original source holes is performed. Whole original holes are
assigned by exclusive membership in provisional child regions, then
their complete original arc boundaries undergo the strict final child
separation guards. A representative point alone never certifies a hole.

Extra intersections, self-overlap, tangency/ambiguous contacts, crossing
or touching an original hole, outside-material cutter/cutter in an
original hole, invalid source interval and nonexact endpoint joins fail
closed. The paired stage also rejects mismatched common parameters and
failed actual lifted agreement using the existing whole-span positive
denominator/Bernstein evidence discipline, not worldwide interval
arithmetic or global intersection completeness. The initial paired
fixture with a 1-ULP nonexact native endpoint was actually refused
(normalized gap 1.1103e-16); the separately exact dyadic-interval
fixture below passes without weakening this guard. No numerical,
benchmark or production criteria changed.

## Actual native verification (Rust 1.101.0)

Seven focused tests passed on real non-axis-aligned curved rational
outer boundaries over an original nonplanar positive-weight native
support with two original rational holes. Independent evaluation of
every output native arc in XYZ against its original source pcurve and
original support, with reversal-aware first jets, checks source
preservation; native source intervals cover every original arc exactly,
and cutter intervals appear twice with opposite traversal.

| Actual operation | Original XYZ/jet stations | Max source position (mm) | Max first derivative residual | Exclusive actual-domain UV classifications |
|---|---:|---:|---:|---:|
| Open two-piece curved rational cutter | 594 | 2.665e-15 | 1.999e-15 | 961 |
| Reversed cutter preserving original identities | 594 | 2.665e-15 | 1.999e-15 | 961 |
| Closed curved retrim containing one existing hole | 660 | 2.665e-15 | 3.331e-16 | 961 |
| Actual paired original chart A | 528 | 0 | 1.111e-16 | 961 |
| Actual paired shifted/reversed original chart B | 528 | 0 | 6.662e-16 | 961 |

The paired actual sources are a plane and independent quadratic graph
with common physical curve z=0, y=2+x^2/16, using opposite U directions
and different native chart domains. Each existing chart already contains
two holes. Fresh paired whole lift bound 1.2296371e-9 mm, actual sampled
gap exactly zero, against 1e-8 mm requested target. Both original
trimmed supports revalidate exactly; stale incoming lift evidence was
ignored and a displaced paired pcurve refused Tolerance. Tests also
cover explicitly noncoincident tiny endpoint mismatch, invalid pick,
cut through existing hole, self-overlap, closed cutter in an existing
hole or crossing it, and stale modified original support.

The operation supplies reusable classified source parts and exact arc
provenance to the later face classification and assembly stage; it
does not claim a solid Boolean or arbitrary trim intersection solver.
Next separate gates: discover/represent certified nonexact original
crossing endpoint pairs without healing; partition multiple crossing
chains and split intersected holes instead of refusing; robust
coincident/tangent arrangements and arbitrary multispan cutter events;
classify the resulting source parts against opposite bodies and
perform stable-ID manifold sewing. The present stage remains bounded
to admitted exact joins and simple cutter topology, with original
support, all existing thresholds, integration/main and production
pins unchanged.
