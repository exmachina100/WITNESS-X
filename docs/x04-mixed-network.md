# X0.4l — mixed-degree graph reconciliation

The explicit align_mixed_network operation propagates the maximum along-edge degree across connected axis pairs using elevate_degree, including rotated axis mappings. Each elevation increases the total number of poles; reject if the 256-pole budget is exceeded. At the degree fixed point, use the existing equal-degree align_network knot union until its own fixed point. Reconstruct SplineNetwork for independent basis and denominator checks. No mutation of source geometry, no numerical refit, no change to the existing equal-degree API. New pole indexing must be established before locks and documents.

Test a three-surface degree 1/2/3 reversed chain with distinct interior knots: preserve original jets and unaffected axes, idempotent alignment, constrained design-point edit with existing residual bounds, and invalid/duplicate edge rejection. The algorithm retains the elevation routine's numerical rejection and does not solve incompatible denominator jets or trimmed seams. This is a preparation step, not a general geometric continuity solver.

Next: component-aware constraint solving, reusable factorization and analytic rational pole sensitivities, multi-span optimization and remaining continuity/trim gates.
