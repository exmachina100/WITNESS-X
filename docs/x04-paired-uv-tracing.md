# Paired native UV local intersection tracing
This increment is a new native local branch tracer, distinct from prior
matched-UV and world XY graph interfaces. Given two original rational
surfaces, a known approximate intersection seed in their four native
parameters, a selected gauge coordinate and a target on that coordinate,
trace the regular branch in the four-dimensional normalized parameter
space. No common XY graph, shared control net or equal native knots is
required.

For F(q)=A(u,v)-B(s,t), use the analytic 3x4 Jacobian and solve the
three free coordinates at a fixed fourth coordinate. Predictor is
implicit differentiation; damped Newton corrector with bounded trust
radius, adaptive step halving, normalized coordinate bounds and strict
1e-8 mm point residual. The column-normalized gauge determinant and
surface-normal cross product reject singular or tangent configurations.
Report actual paired native UV and independently evaluated XYZ at every
accepted station, normal-derived oriented world tangent, maximum gap,
determinant and explicit stop reason. No unsupported partial trace
is promoted to success. Sources remain unchanged.

ReachedTarget means this known regular branch was sampled over the
requested coordinate interval. It does not prove global uniqueness,
find all seeds, pass a turning point in the chosen gauge or certify
geometry between samples. Disconnected branches require separate seeds.
A certified pcurve approximation with continuous error bounds,
pseudo-arclength closed loop continuation, adaptive seed discovery,
tangency analysis and trim reconstruction remain open. No production
mutation or X0.4 exit.

INT-TRACE001: forty rational curved sheet/orthogonally oriented native
plane pairs, differing parameter domains and weights, orientation swaps
and reversals, rotations in world space. Each sample independently
re-evaluates both original surfaces and analytic constant transverse
coordinate. Three warmups, ten release trials, report actual stations,
max residual and min normalized determinant. Tests additionally exercise 20 genuinely curved pairs with an
independent analytic intersection and nonorthogonal gauge,
separately seeded disconnected branches, reverse trace, budget exhaustion,
coincident and tangent rejection.
