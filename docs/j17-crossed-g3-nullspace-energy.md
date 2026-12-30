# J17 bounded crossed rational G3 nullspace energy minimization

Exact parent source is the published crossed-guide tree
`7bac22adffa8ef22fa281e5ed9b445f63b15035d` at remote
`9f0953784856cd309999948061202bd0765a42cd`.
This follow-on uses the already constrained native rational surface.
It does not replace any hard guide, change its parameterization, change
the denominator or reduce the original trimmed seam conditions.

For two distinct fixed along guide stations a,b, the degree-ten
transverse correction with third-order homogeneous endpoint jets zero
is proportional to the polynomial
$v^4(1-v)^4(v-a)(v-b)$. Its Bernstein coefficients are zero except
rows 4,5,6: ab/210, (2ab-a-b)/252, (1-a)(1-b)/210. For n along
control coefficients, lock the first and last to zero. At the crossing
u0 require the weighted basis sum zero (ordinary scalar native B-spline
basis, not evaluation of the rational denominator). Eliminate the
interior coefficient with largest nonzero basis value. Each other
interior independent unit coefficient accompanied by the cancelling
pivot coefficient supplies a basis vector. Thus n−3 independent
homogeneous modes are available in this bounded profile; no degree
elevation or tolerance relaxation is required.

Each tensor mode is directed parallel to the supplied projection normal,
and alters only homogeneous XYZ numerator coefficients. With original W
unchanged, the affine line in the Euclidean control poles is obtained
by division by the original positive weights. It preserves the complete
two along guides and transverse crossing, U exterior positions, and
original V third-order jets, exactly in real arithmetic. It also leaves
the projected coordinates and projected area determinant in that
direction unchanged along the entire line: normal-parallel displacement
has zero contribution to the projected cross product. Require the
existing same-direction positive conservative normal coefficient guard
before and after, and direct final original trim/guide replay. Positive
weights are unchanged; a control-pole movement cap bounds the pointwise
displacement by positive rational convex combination. This is not an
injectivity, interference or intrinsic fairness proof.

The explicit objective is the tensor native parameter integral
of squared Euclidean second derivatives:
$E=\int (|S_{uu}|^2+2|S_{uv}|^2+|S_{vv}|^2)\,du\,dv$.
It is evaluated by fixed 12×12 Gauss-Legendre quadrature on **each original
nonempty native cell**. Under unchanged denominator, all Euclidean
derivatives vary linearly along a single numerator mode, so this
specified discrete objective is exactly quadratic in its scalar edit.
Evaluate its linear and quadratic coefficient by independent native
jets of the baseline and fixed-W mode, compute the exact scalar
quadratic minimizer clipped to the caller's pole-motion cap, rank
predicted reductions, and attempt modes deterministically with bounded
halving backtracking. Only actual positive measured decrease, unchanged
weight array, admitted normal certificate, exact rational guide
coefficient comparisons and numeric original seam/derivative checks
return a candidate. No admissible direction or no measured reduction
is an explicit refusal.

This is a one-coordinate bounded minimization of an explicit sampled
parametric bending energy, not a global optimum, intrinsic curvature
functional, arbitrary guide-net or Class-A claim. Original benchmark
criteria and acceptance tolerances are unchanged.

## Measured exact native evidence

Pinned Rust 1.101.0, Linux x86-64, test-first missing API compile refusal.
An initial low-order 4×4 quadrature prototype gave a predicted reduction
but independent dense evaluation increased energy, so that variant was
not retained. The final 12×12 per native cell objective uses 432 original
quadrature stations for the three along cells. Independent composite
midpoint evaluation uses 64×64 stations per original cell (12,288
independent stations), not the solver quadrature.

| Feasible rational input | Solver energy before → after | Independent energy before → after |
|---|---:|---:|
| Exact original crossed guide result | 228.731418166662 → 228.730388219821 | 228.731414524126 → 228.730384367417 |
| Same exact guide net with independently constructed feasible interior 0.3 mm pole ripple | 228.768040628344 → 228.748452858383 | 228.768037474151 → 228.748449444466 |

Seven independent along nullspace modes were constructed. Actual
pole movements 0.04406623447 mm and 0.08000000000 mm within the
specified 0.08 mm cap (floating evaluation roundoff), original
denominator array exactly unchanged, whole normal coefficient lower
1.394478803906 unchanged. Independent original guide discrepancy
2.666e-15 mm on the initial network; actual protected boundary
parametric 3-jet/exterior position movement zero. Final original
seam and guide coefficient/derivative revalidation mandatory for both.
The stronger feasible ripple is independently constructed from two
interior native basis values and the analytic transverse null polynomial;
no changed guides or fabricated engine output. The improvements are
small but actual and bounded, not a Class-A benchmark or universal
fairness score. The previous native crossover and all four retained
original trimmed G3 tests also pass (6/6 including the new test).
