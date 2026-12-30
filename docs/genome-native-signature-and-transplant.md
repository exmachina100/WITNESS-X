# GENOME — native signature and bounded feature transplantation prototype

This research increment addresses the five existing acceptance cases 24–28
in `docs/x04-next-core-acceptance.md`: reproducibility, rigid invariance,
uniform scale response, correspondence on different supports, incompatible
transplant refusal. It is not an X3 exit or an additional benchmark score.

## Descriptor

At the 81 midpoint stations of a regular 9×9 normalized chart grid,
evaluate true native rational surface jets through total order three.
Record signed principal curvatures and the norm of the covariant curvature
gradient from the intrinsic differential module. The area estimate is the
midpoint sum of the Jacobian in the normalized coordinates; its square root
L is the characteristic length. Store curvature in inverse mm and gradient
in inverse mm², together with normalized L*k and L²*|grad II|. Under a proper
rigid motion, stable chart orientation and equal stations, curvatures and L
are invariant; uniform positive scale s multiplies L by s, area by s²,
curvature by 1/s, gradient by 1/s². Dimensionless values remain invariant.
The midpoint area estimate is not exact area; this is a reproducible
chart-corresponded signature, not invariant to arbitrary reparameterization,
flipped normal, changed chart partition, or unresolved unsampled singularity.

## Transfer profile and safety

For positive unit-weight degree-8×8 single span Bezier supports, a single
central pole displacement D*n changes the native surface by
D*n*B4,8(u)*B4,8(v). The normalized origin and chart orientation are explicit.
The tensor bubble is zero through order three along the entire perimeter.
Capture the signed normal displacement D in the donor baseline center tangent
frame; all other donor control points, weights and native axes must remain
identical. Require nonzero normal-only delta up to explicit roundoff guard.
Transfer D/L to the center-normal of a different positively regular
destination with corresponding normalized parameters, i.e. D'=D*L'/L.
The intended shape is not a patch copied from the donor: it augments the
destination's original curvature field.

Only the destination central pole moves, so all perimeter jets through
total order three remain exactly the same in the mathematical basis.
The true whole-chart peak movement bound is |D'|*(70/256)^2, because
max B4,8 = 70/256 at t=1/2. Bound the actual floating-point pole delta,
not only the requested delta. Interior exact hard locks refuse any nonzero
bubble; all boundary hard locks are naturally satisfied. Validate source,
changed donor and destination/candidate by the existing whole polynomial
projected-normal coefficient-pair bound. This is a sufficient local rank
and orientation certificate, not global injectivity or Class-A fairness.
Nonadmitted profiles, degenerate gauges, impossible or overbudget requests
fail without changing the borrowed original surfaces.

This first transfer is a signed boundary-vanishing
feature mode, not arbitrary feature extraction, semantic product recognition,
general design DNA or emotional inference. General nonuniform rational
basis correspondence, multifeature local frames, curved network transfer,
hard constraints and global embedding remain future research.

## Native observations (Rust 1.101.0)

Test-first baseline failed at unresolved native module import, then four
positive/adversarial tests passed. Independent analytic Monge curvature
at all 81 stations: center principal curvatures 0.24 and 0.62 inverse mm,
mean/Gaussian checked away from center, center gradient zero within
1e-11. Same signature replay is bitwise equal. Proper 3D coordinate
rotation/translation and positive3× scale have curvature response and
dimensionless signature agreement (principal tolerance2e-10, gradient1e-9).
Plane area estimate12 mm² matches analytic area within1e-12.

Actual convex donor normal central-pole edit .8 mm transferred to a
larger saddle with different native knot domains: relative feature
amplitude gives peak intended/measured movement .1105825551034 mm. At
225 independent interior stations full x/y unchanged and z movement
matches the analytical tensor bubble within1e-12 mm. On 100 original
perimeter stations (including shared corners), complete native boundary
3-jet maximum discrepancy was zero in the fixture. Whole projected
normal lower2.857143 with 5184 pairs. True curvature signature changes.
Separate negative transfer rotates with destination at 81 world stations.
Overbudget and interior hard lock refuse without mutation; off-center
donor edit, tangential center edit, degenerate source/destination and
nonunit-weight transfer refuse. Rational signature evaluation is
separate and admitted at nonsingular sampled stations.
