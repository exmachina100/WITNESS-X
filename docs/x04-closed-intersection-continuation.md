# Regular closed-loop paired UV continuation

Existing local fixed-gauge trace can stop at a turning point of that
particular parameter. This native pseudo-arclength increment follows
the Jacobian null tangent in the normalized four-parameter space
(A.u,A.v,B.u,B.v). The prior three-column native solve determines a
well-conditioned local gauge and the null tangent. Its orientation
is carried from station to station. No global XY graph or shared
parameterization is imposed.

Predict q' = q + h*t. Correct the three world-space coincidence
residuals and the fourth hyperplane constraint
t dot (q_corrected - q') = 0 by a row-scaled pivoted 4x4 local solve,
damped Newton and bounded trust region. The original surface jets
are evaluated directly, with native domains preserved and a minimum
acute face-normal crossing angle. Step halving refuses ill-conditioned,
overlarge, outside-domain or sharp-turn attempts; source geometry is
immutable. Budget stop is distinct from a complete loop.

A loop is closed only after a later return crossing of the initial
tangent plane, sufficient excursion, compatible tangent orientation,
and a separately corrected point on that plane. Require normalized
four-parameter closure gap <=1e-7, physical closure gap on both original
supports <=1e-8 mm and tangent alignment >0.999. Return independent
native positions, residuals, native gauge, normalized tangent and
accumulated parameter chord length. No endpoint snapping, fabricated
closure, continuous curve approximation or proof of topology.

INT-LOOP001 covers forty analytic paraboloid/plane intersection circles
with varied radius, mismatched native domains and three world axis
orientations. Use actual automatically discovered seed; independently
verify each original surface and analytic circle membership, full winding
and closure residual. Three warmups, ten release trials. Additional tests cover ten nonplanar closed curves on two genuinely curved surfaces with swapped/reversed native domains, independent analytic height and winding, reverse orientation, budget stop, tangent and open curve refusal. General closed branches with singularities, all-root coverage,
continuous paired pcurve certification, trim/retrim and Boolean topology
remain open. No commercial parity or release gate claim.
