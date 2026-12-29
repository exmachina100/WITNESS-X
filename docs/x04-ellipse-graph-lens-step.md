# Native AP242 curved rational ellipse lens interchange

Previously the graph STEP writer admitted polynomial isoparametric and
bounded plane trims only. B21 is a genuinely curved, enclosed two-face
lens, with four rational quadratic quarter-ellipse trims on each original
biquadratic graph. It has no ordinary rectangular boundary.

The new `export_graph_ellipse_lens` writes the two original polynomial
supports, actual rational UV B-splines and four rational XYZ edge splines.
The latter are the algebraic homogeneous Bernstein substitution of each
native UV curve into the original lower graph, degree 8. No interpolation,
sampling fit, tessellation or planar substitute is used. The composition is
mathematically exact in real arithmetic, and serialized binary64
homogeneous coefficients are independently checked against **both** source
supports by whole-span Bernstein positional comparison (1e-8 mm limit).
This is a guarded numerical bound, not interval-exact floating arithmetic.
All positive weights are retained in STEP rational complex entities. The
true closed 2-face/4-edge/4-vertex topology has Euler characteristic 2 and
genus 0. Original native operand/face identities accompany STEP entity IDs
as explicit sidecar provenance.

The independent `StepFile::graph_ellipse_lens_solid` importer takes the
world projection and ellipse specification; it normalizes the signed
height coefficient to magnitude because the enclosed lower/upper face
traversal is canonical. It independently proves the complete original
surface height-difference polynomial with native B19/B21, not merely a
sampled seam test. It matches the entire original two-face shell with
exact source support, UV coefficients, orientations and vertex/edge ID
bijections, including deterministic recomposed degree-eight XYZ edge
coefficients. Incorrect conic parameters, orientation changes or
sub-tolerance modifications of the serialized edge control points refuse.
Native enclosure and analytic volume interval are reconstructed independently.
The profile is limited to B19/B21's strict, single-span, unit-weight
biquadratic affine-projected conic difference; only the exact writer's
canonical edge traversal, normalized XYZ parameter interval and rational
composition coefficient encoding are admitted. Arbitrary STEP curved
shells, rational source supports, other conics, multi-span closed
crossings, arbitrary rational edge representations, and full AP242
conformance remain outside this profile.
