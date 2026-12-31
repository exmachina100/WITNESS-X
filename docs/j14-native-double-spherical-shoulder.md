# C52 locally staged source: two original curved spherical meridian supports
C51 handles original line + circular meridian (cylinder/cone + sphere).
Next distinct family: both original adjacent supports nonlinearly rational,
two original sphere arcs, distinct axial circle centers. This is not a
line substitution or another sampled patch.

For G37 original capped full revolution degree2 two-span input with positive
axial control polygons and rational weights, independently certify both
original circle homogeneous degree4 numerator Bernstein coefficient intervals
as in C51. Let original axial centers zA,zB and radii RA,RB; rolling radius
rho < min(RA,RB). C inward offset center is the genuine intersection of the
two smaller circles RA-rho and RB-rho, centers (0,zA),(0,zB).
Subtract scalar circle equations to solve z exactly algebraically; compute
positive radial center r=sqrt((RB-rho)^2-(z-zB)^2), demand strictly positive
discriminant, distinct axial centers, meaningful convex normal turn, real
contact points CA=OA+RA*(C-OA)/(RA-rho),
CB=OB+RB*(C-OB)/(RB-rho), both strictly interior original spans, correct
ordered axial stations. Circle embedding and whole nonpenetration from
rolling disk contained inside both original circles. Positive factorized
tensor angular/meridian chart, source poles/weights and original trim
domains retained, actual paired whole-seam and G1 checks. Invert BOTH
original axial parameters by safeguarded monotone native chart solve.
Mass independently exact upper/lower sphere section antiderivatives and
new analytic rolling toroidal band. Reject concentric/degenerate offset,
concave/tangent, wrong selection, invalid/approximate conic, overlapping
or ambiguous station; no arbitrary sphere/cone intersections or full
arbitrary NURBS fillet claim.

Concrete exact intended input: lower sphere center z3 radius4; meridian
start (3.2,.6), corner (4,3), tangent middle (4,5/3), w=sqrt(.9). Upper
sphere center z0 radius5, corner (4,3), terminal(3,4), tangent middle
(25/7,25/7), w=sqrt(.98). Native two-span rational controls
[(3.2,.6),(4,5/3),(4,3),(25/7,25/7),(3,4)] and weights
[1,sqrt(.9),1,sqrt(.98),1]. Use rho=.25. C=(3.7490739597339977,
2.9166666666666665), contact(3.999012223716264,2.911111111111111) and
(3.9463936418252605,3.070175438596491). Analytic V145.93366801020434,
A152.0144450569082. OCCT actual original circle/arc wire, full revolved
solid and true selected ring (axis parallel Z, not meridian circle with
coincident radius/center) fillet succeeds: both default and explicit tight
provider valid one solid, default V/A error3.71801454e-6/
1.65185352e-6, 80 analytic boundary stations1.72866114e-5 RED at
unchanged prospective1e-6. Explicit same tight settings as C50/C51
V/A4.83566964e-10/1.83007387e-10, 80 analytical stations6.00928094e-10.
This is actual OCCT vs analytic only, not native proof or parity.
Fixture script c52-two-sphere-provider-fixture.py, log
/tmp/c52-two-sphere-provider-fixture.log. Actual production source and tests are staged locally but not yet compiled;
no heavy build, remotely published change, or benchmark criterion change.

## Source checkpoint
Additive `fillet_native_double_spherical_shoulder` calls the same
roundoff-scale outward coefficient validation on each actual original arc.
Original lower and upper source chart station inversion is safeguarded
independently; the shared emitter remains native and keeps original
C50/C51 line/circle paths and guards. Real original two-sphere native
fixtures (canonical and reflected/permuted), explicit noncircular,
concentric, collapsed, wrong-selected refusals are staged test-first.
Native source is not yet compiled or asserted green. The independent
provider script now accepts a full actual station-labelled native test log;
raw default exits1 if the unchanged prospective target fails, separately
explicit --tight reports both raw and tight results.
