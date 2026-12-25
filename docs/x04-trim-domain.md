# X0.4ab — native straight-segment trim domain

TrimDomain admits one implicitly closed CCW outer loop and zero or more CW holes with straight segments in the native UV rectangle. Validate normalized finite coordinates, nonzero segments, positive signed outer/negative hole area, simple non-touching loops, strictly contained disjoint nonnested holes, and 256 total vertices. Classification uses normalized UV segment-distance and crossing tests (1e-10 boundary tolerance). TrimmedSurface keeps the exact underlying NURBS, verifies native domain identity, and evaluates its original jets only at interior and boundary points. No tessellation or approximation of curved trim loops. No general robust topology predicates, intersections or STEP semantics.

Tests cover a concave nonunit native domain, a hole and its boundary, invalid self-crossing/orientation/touching/outside/nested loops, and exact surface jets. Next: exact rational UV curve jets and trimming-boundary correspondence checks.
