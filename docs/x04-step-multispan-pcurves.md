# X0.4mu–oh — forty multi-span rational STEP boundary slices

Extend the existing rational pcurve profile without loosening tolerances.
1–8: admit bounded multi-span UV import, retain knots and weights, normalize
parameters, preserve native domain, reverse nonuniform knots, exact Bezier
extraction, shared span endpoints, reject over-budget input.
9–16: independent 3D edge spans, normalized common knot partition, unequal
domains, distinct knot partitions, reversed edge sense, reversed UV sense,
exact affine knot roundtrip, reject unrepresentable/collapsed partitions.
17–24: multi-span NURBS graph admission, cell extraction, U/V knot crossing,
coincident knot crossings, exact monotone root subdivision, rational
linear root, positive denominator composition, global maximum bound.
25–32: per-partition original-support residuals, preserve original jets,
reject interior mismatch, reject unresolved crossing, reject C0 support,
reject out-of-domain, preserve prior single-span behavior, deterministic
partition inventory.
33–40: multi-span trim loop decomposition, original edge-to-arc mapping,
arc reversal, curved face evaluation, holes, orientation, boundary
derivatives, independent analytic release benchmark.

Profile: UV degree <=3 and <=32 spans; 3D curve degree <=12 and <=32 spans;
support degrees <=3, <=128 Bezier cells and existing C1 projected graph
admission. <=64 common intervals per edge, exact native knot roundtrip
when normalizing; normalized gaps >1e-12. Admit crossings only if
monotone control lattice straddles a support knot and subdivision produces
the exact knot value in floating point. No snapping or approximate root
acceptance. Piecewise homogeneous Bernstein positional bound <=1e-8 mm;
independent original lift/edge jet check per query, including original
one-sided knot semantics, not global derivative proof. Original UV curve,
support and edge IDs remain intact. Trim arcs are extracted Bezier spans,
with explicit mapping to topological edges. No generic curved shells or
solids, no external CAD comparison. Existing production remains untouched.
