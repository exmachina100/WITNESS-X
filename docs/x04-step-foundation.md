# X0.4gy–hr — STEP foundation, geometry-first 20 improvements
The owner-approved STEP workstream in PLAN.md now takes priority alongside curved
B-rep. This batch covers bounded Part 21 parsing and geometry-level translation;
it does not complete the twenty larger industrial exchange gates in PLAN.md.

1. Strict Part 21 header/data/end markers and single DATA section.
2. Whitespace and block comments.
3. STEP strings with doubled apostrophes.
4. Finite signed real/exponent, integer, enum, omitted/derived and typed values.
5. Nested aggregates, bounded recursion and file/record limits.
6. Simple/complex entity records, reject duplicate IDs/components.
7. Reference integrity and explicitly bounded acyclic dependency traversal.
8. AP242 schema recognition (including edition suffix).
9. AP203 and AP214 schema recognition, not conformance certification.
10. Explicit unsupported entity inspection.
11. Context-assigned length units (SI metre prefixes).
12. Conversion-based length unit with bounded cycle detection.
13. Uncertainty metadata in mm, reject ambiguous unit contexts.
14. Cartesian point translation.
15. Normalized right-handed AXIS2_PLACEMENT_3D.
16. Nonperiodic clamped B-spline curve translation.
17. Complex rational B-spline curve translation.
18. Polynomial and rational B-spline surface translation with STEP [u][v]
    transposed to native [v][u], exact knot multiplicities and weight ratios.
19. Deterministic geometry-level AP242 Part 21 export and re-import
    of selected native surfaces (not a solid or complete product exchange).
20. Malformed and unsupported geometry rejection, analytic/invariance benchmark.

No dependency adoption. No unapproved healing, no guessed units, no tolerance
relaxation. Full B-rep/pcurves/solid topology, analytic supports beyond
this profile, metadata styling, external CAD round-trip and industrial fixture
remain open. Reject unsupported forms rather than silently dropping them.
Public schema references: https://steptools.com/stds/stp_aim/html/t_b_spline_surface.html
https://downloads.steptools.com/docs/stp_aim/html/t_b_spline_surface_with_knots.html
https://www.steptools.com/docs/roselib/read_write.html
https://www.steptools.com/stds/stp_aim/html/t_axis2_placement_3d.html
