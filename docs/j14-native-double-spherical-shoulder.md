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

## Actual focused checkpoint
Pinned Rust1.101 exact C51 baseline copied-test cargo check fails E0432
(new additive API absent). Actual C52 focused2/2 passed, canonical and
mirror/permuted original two spherical supports, both closed14F28E16V
genus0 native shells, all source/cap/protected IDs and seam/G1 guards,
and explicit noncircular/concentric/collapsed/wrong-selected refusals.
Native canonical V145.93366801014835232 mm³ and
A152.01444505686325215 mm², analytic errors5.60e-11/4.50e-11.
Same original actual provider genuine valid one solid. Default raw exit1
**RED** (64 actual native landmarks maximum1.72866113897e-5 mm,
80 independent analytic stations1.72866113902e-5 mm, unchanged prospective
1e-6 mm target); V/A gaps3.71795854903e-6/1.65180858858e-6.
Separately explicit tight same-input exit0: native64 max3.98705815826e-10 mm,
analytic80 max6.00928093782e-10 mm; V/A4.27576196671e-10/
1.38072664413e-10. Both raw and tight records preserved; no ordinary
provider parity or benchmark criteria change. Retained C50/C51 and
all-target strict checks pending at this focused checkpoint.

## Final local retained/strict checkpoint
Actual nine retained targets include old C50 linear and C51 circular
meridian shoulders and native capped/rational revolve, cylinder/frustum,
circular rim, solid/box-corner fillet and linear variable rolling.
All22/22 retained plus focused2/2=24/24. Pinned1.101 cargo fmt --check,
cargo clippy --all-targets -- -D warnings both passed. The existing
C50/C51 gate retains both original jobs unchanged with a third distinct
double-spherical job for this candidate and integration when present.
No raw default parity or score change.
