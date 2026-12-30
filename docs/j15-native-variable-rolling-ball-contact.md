# J15 — native variable-radius rolling-ball contact

`rolling_ball::trace_variable_rolling_ball_contacts` extends the J14
constant-radius contact operator without changing its existing API or
tolerances. It accepts the existing positive C1 native B-spline
`VariableRadiusLaw`, a signed side per original support, a native gauge,
a seed and ordered stations. The radius-law domain and native gauge have
the same units and coordinates. The owners of both original supports
remain immutable.

At each gauge value (t), solve
(F=S_A+\sigma_A R(t)n_A-S_B-\sigma_B R(t)n_B=0), with (x_g=t).
The existing second-jet normal derivatives and focal/orientation,
normalized pivot, trust-box and residual tests are used unchanged.
Differentiate the equality:
(J_{free} x'_{free}=-J_g-R'(t)(\sigma_A n_A-\sigma_B n_B)).
The station retains actual original native UV coordinates, face points,
normals, center, radius and derivative, parameter velocities, and
center velocity. The differentiated left and right centers are checked
before storing the velocity. The previous velocity seeds the next
corrector; a predictor exiting the chart trust box falls back to the
last chart seed. Local corrector refuses instead of extrapolating a
root outside the trust box.

The returned trace owns source snapshots and a copy of the radius law.
Within the traced native gauge interval, `evaluate_at(t)` uses the
neighboring station values and derivatives for a cubic Hermite predictor,
then re-solves the actual original contact equations at that gauge.
This enables a downstream analytic section sweep to query actual
variable-radius curved contact without intersecting a sampled polyline.

Evidence fixture: two unequal original positive rational quarter
cylinders with two axial knot spans each, skewed by a 0.35 rad rotation;
six traced gauge stations and 99 interior replay values across a
nonconstant two-span quadratic radius law. Independent original
support jet evaluation, analytic offset-cylinder radii, both normal
tangency projections, and central finite-difference checks of the
native UV and center derivatives. Invalid side, unordered stations and
focal inward radii explicitly refused. Existing constant-radius and
planar variable-radius operations are retained.

This is a seeded local contact evaluator and measured station/replay
evidence, not certified interval coverage, global uniqueness, an
interference check, a complete swept NURBS, or trimmed/sewn solid
filleting. At support knots derivatives follow the existing one-sided
native evaluator convention; general cross-knot continuity and
interference certification remain separate gates.

Pinned Rust 1.101.0 focused observations (99 replay evaluations):
maximum analytic center discrepancy 4.741062e-10 mm, original contact
radius discrepancy 4.741075e-10 mm, tangent projection 3.779120e-10 mm,
and maximum central finite-difference derivative difference 2.215961e-6
in native chart/center derivative units. These are measured station
residuals, not certified whole-interval errors.
