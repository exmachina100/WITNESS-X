# X0.4 — bounded native curved graph-lens Boolean

This gate performs regularized union, intersection, and A-minus-B on
two previously independently certified EmbeddedGraphLens solids.
It is not an arbitrary curved B-rep Boolean. All four original graph
surfaces must have the same exact normalized separable monotone
projection (axis permutation, degrees and projected control
coefficients). Native knot domains may differ. Each input proof
establishes embedded, regular, outward geometry, and positive volume.

For every pair of lower and upper height fields, compare the original
height coefficients. All differences must be one sign, or zero. The
strictly positive interior tensor-product Bernstein basis gives a
strict global height ordering throughout the open projected rectangle
if any coefficient differs; identical height coefficients give equal
graphs. Perimeter ordering is weak and may admit contact. A mixed sign
pattern is explicitly indeterminate even if sampled values seem
ordered. No intersection sampling is used to guess global ordering.

The certified ranks reduce regularized Boolean volume interiors to
one-dimensional interval arithmetic in height for every projected
point. Intersection chooses the higher lower graph and lower upper
graph (empty if no positive-volume overlap); union combines overlapping
or exactly adjacent intervals, otherwise preserves separate
components; difference retains the nonempty lower and/or upper
intervals of A outside B. Lower-dimensional-only intersections
disappear under regularization.

For *each* retained interval, rebuild only deterministic topology
edge/vertex identities from the four native domain sides. Select the
original FreeTrimRegion objects unchanged, retaining original trim
order, knots, weights, poles and native domains. If the chosen source
face changes from upper to lower or vice versa, reverse its topology
sense. Sew and re-certify every component using exact graph proof;
refuse the whole operation if any output does not form a genuine
embedded outward graph lens. Return original operand and face IDs for
each component's lower and upper source, exact native output solids,
and an outward-rounded sum of their positive volume intervals.
Empty results have exactly zero volume. No partial output.

Components have disjoint interiors but may touch at the shared
perimeter, especially subtracting a nested lens. The returned
boundary_contact_possible flag conservatively distinguishes cases
where components have not been proved strictly separated over their
entire perimeter. Such a collection is **not** one manifold shell, and
must not be silently sewn. The disconnected example with strictly
separated perimeter coefficients has no contact flag.

40 independent native graph-lens pairs (overlap, containment, exact
adjacency, disjoint interiors, identical operands; varying orientation,
projection scales and knot domains) execute 120 actual native Boolean
operations. Independent 1D regularized interval reference, analytic
volume, native point membership and exact input-region provenance
verify outputs. Additional rejection fixtures cover mixed-sign height
order, mismatched projection, invalid tolerance, and separated
perimeters. General partial projection overlap, crossing height
fields, arbitrary trim reconstruction, non-graph solids, atomic
document operations, and industrial STEP remain separate acceptance
gates.
