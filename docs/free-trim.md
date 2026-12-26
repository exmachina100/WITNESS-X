# X0.4 kernel decision - non-radial trims and mixed constraint blocks

## Admission and evaluation

FreeTrimRegion binds a NURBS support to one explicitly closed chain of
single-span rational Bezier curves in native UV and up to 16 disjoint holes.
At most 256 arcs total. No common radial centre is required. Each arc must
have a strictly monotone control polygon projected onto its chord. The shared
endpoint must separate adjacent control hulls along the tangent bisector.
For non-neighbours use the existing bounded hull separation routine with a
shared 65,536-node budget. Test containment in both directions after separation.
This is a conservative admission test. Some valid loops will be rejected.

For classification, replace a subarc by its chord only if the normalized
query lies outside its control box expanded by 1e-10. The convex hull property
keeps that deformation away from the query and preserves winding parity.
Subdivide ambiguous boxes, accepting boundary witnesses within 1e-10.
Unresolved tests fail at depth 52 or 8,192 nodes per ring. Points outside
the trimmed region cannot supply surface edits. The control net still belongs
to the full support. FreeTrimDocument wraps a guarded SplineDocument and
preserves immutable UV topology, document identity, revision, commit and undo.

## Intersections and clipping

For segment queries, positive rational weights preserve signs of the
homogeneous signed-distance Bernstein coefficients. Isolate sign changes
by subdivision and refine bracketed simple roots by bisection. Return native
curve t and segment fraction s. Budget 4,096 nodes, depth 48.

For two single spans, prune separated boxes. Require a common strict cross
product sign between all pairs of forward control edges before refining
a hit. Each tangent belongs to the positive cone of those edges, so such a
pair of subarcs cannot cross twice. Use bounded two-parameter Newton steps,
then evaluate both original arcs and check a gap at most 1e-10 UV units.
The derivative sine threshold is 1e-7. Up to 16,384 nodes and depth 64.
Parameter duplicates within 1e-11 of both native spans are coalesced.
Floating-point numerical tests do not provide exact intersection predicates.
Tangencies, overlaps, tight clusters and exhausted search budgets may
return errors. Do not interpret an error as a disjoint result.

clip_segment returns fractions. clip_bezier returns rational child curves
in the original native parameterization via homogeneous subdivision.
These cuts are in the UV plane. This work does not trace 3D intersections
between arbitrary surfaces or implement solid Booleans.

## Mixed constraint systems

solve_hybrid_components is an opt-in entry point. Preserve canonicalization,
connected components and global resource limits of solve_components. Use
the original dense projection within 256 points and 1,024 equations per
component. Use rank-aware sparse projection beyond either bound. The same
1e-8 normalized residual limit applies. Never silently discard an incompatible
row. Sparse pivot and work limits still apply. No change to existing defaults.

## Reproduction

Run cargo test --test free_trim. Cases include a concave U-shaped support
with two holes, two analytic rational crossings in both orientations,
a two-piece clipped rational path, guarded commit and stale rejection, and
a 600-point dependent chain with independent components and a conflict.
