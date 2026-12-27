# X0.4ge–gx — 20 world-graph intersection and logical face partition improvements
1. Conservative rational world height-gradient bounds from homogeneous derivative controls.
2. Include all native Bezier cells; bounded work.
3. Reversed orientation slope invariance.
4. Reject projected degeneracy.
5. World XY to native UV position.
6. Analytic first-order world graph jet.
7. Analytic second-order world graph jet.
8. Analytic third-order world graph jet.
9. Independent native-to-world pullback residual.
10. Reject invalid world coordinates and derivative order.
11. Admit common projected rectangle pairs.
12. Strict opposite edge height hull separation.
13. Strict global height-difference monotonicity using disjoint slope ranges.
14. Continuous unique section along world X or Y.
15. Independent UV lifts to both original supports.
16. Analytic section tangent through third derivative.
17. Reject coincident, ambiguous, missing-coverage sections.
18. Classify both original supports in common world-side orientation.
19. Evaluate restricted original faces without refitting; reject wrong side.
20. Analytic nonlinear rational section benchmark, reversal and immutability regressions.

Scope: sufficient floating-point tests, bounded rectangular graphs only.
No general curved B-rep topology, exported trim curves, or global interval
certificate. C1 at interior knots; higher jets one-sided. World-derivative
residuals use fixed 1e-8 component/norm checks; no tolerance relaxation.
