# X0.4eq–fj — 20 exact parameter-map and controlled simplification improvements

Keep the X0.4 scope, original hard constraints and tolerances. Native Rust only.

1. Explicit source/target rectangular UV map admission.
2. Positive finite native scale, bounded conditioning.
3. Map native points with endpoint preservation.
4. Swapped axes.
5. Reversed axes and orientation parity.
6. Inverse map.
7. Signed mixed derivative chain rule through order three.
8. Exact rational surface reparameterization, including mapped knots.
9. Weight/control lattice reordering, no fit.
10. Preserve native endpoint and reject collapsed knots.

11. Exact U knot-removal candidate by homogeneous coefficient inversion.
12. V knot-removal candidate.
13. Repeated interior knot removal one occurrence at a time.
14. Reject irreducible and endpoint knots.
15. Validate actual reconstructed candidate after weight normalization.
16. Atomic bounded repeated removal, fail closed.
17. Compatible-basis rational world-space deviation bound.
18. Translation-aware local-origin bound, no coordinate-scale tolerance relaxation.
19. Positive-weight control-hull world bounds and directional projection.
20. Independent analytic and invariance benchmark, invalid geometry rejection.

The sufficient control-hull bounds use floating point, not rigorous intervals.
Reparameterization maps right/left knot limits according to orientation; comparisons
at discontinuities must use the corresponding one-sided jet. Knot removal is
restricted to coefficient-reconstructible cases, with a fixed 1e-8 mm world bound.
No general curved Boolean, STEP, unrestricted nonlinear correspondence, or
production changes. No competitive score without same-fixture competitor runs.
