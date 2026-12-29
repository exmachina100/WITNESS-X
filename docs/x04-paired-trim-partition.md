# X0.4 — complementary native paired trim regions

Core gate after continuous paired pcurves, before sewing and curved solid
classification. Input is two original untrimmed NURBS supports and a
paired loop of 3–252 positive-weight Bezier spans. Each pair is independently
revalidated against the current source geometry at the requested tolerance
(0 < tolerance <= 0.01 mm); cached evidence in a caller-supplied loop is not
trusted. All control poles must be strictly within the original UV rectangle
by a normalized 1e-10 admission margin. The positive-weight hull makes this
a conservative condition; an otherwise legal loop whose control hull touches
a domain edge is deliberately refused.

For each support return two real FreeTrimRegion objects: the input loop
as an outer ring, and the exact native-domain rectangle with that same loop
as a hole. The existing native free-trim constructor verifies closure,
simple rings, separation and hole containment. The two regions store the
same exact curved boundary in the same index and parameter order; the hole
has opposite region sense. No reversed/sampled approximation, no support
rebuild, no change to control poles, weights, knots or input loop, and no
partial result if any region fails admission. Each returned span's fresh lift
agreement evidence is the existing whole-interval Bernstein real-arithmetic
bound plus explicit floating margin, not interval arithmetic.

Tests cover independent analytic circle partitions with plane/curved
supports in unequal native domains, mixed coordinate orientation, 40 traced
loops and ten curved/curved nonplanar traced loops; both complementary
inside/outside classifications, exact source jets, shared boundary jets,
repeatability and return of the identical original support for retrimming.
Open, duplicated, boundary-touching and stale-incompatible loops are refused,
as are invalid tolerance and unsupported curve-cell cases.

This does not certify that a caller-provided paired curve is the complete
true surface intersection; it revalidates lift agreement. No general
multi-loop or pretrimmed-face Boolean partition, global source intersection
coverage, manifold shell sewing, or solid classification is implied.
