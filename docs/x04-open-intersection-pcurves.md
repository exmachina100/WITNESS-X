# X0.4 paired native pcurves for regular open intersections

The existing fixed-gauge trace returns discrete intersection stations;
the closed-trace paired pcurve operation cannot consume an open branch.
`trace_open_intersection_pcurves` creates a genuine pair of native UV
cubic Bezier paths on the original supports, over shared increasing
normalized gauge progress, with both forward and reverse traversals.

Given a nearby seed and target on any one native UV coordinate, run the
existing bounded predictor/corrector on the unchanged source surfaces.
Recover the analytic four-parameter tangent by solving the same
fixed-gauge Jacobian at each corrected station. Build paired Hermite
Bezier spans using derivatives with respect to normalized gauge progress.
Require the chosen gauge control coordinates to be strictly monotone;
all consecutive native end points and shared parameter endpoints must
coincide exactly, and normalized first-derivative gap must be <=1e-7.

Every span must pass the existing whole-interval homogeneous Bernstein
paired-lift bound on the original source surfaces, with its documented
floating-point margin and independent evaluation. This is not strict
interval arithmetic. If a trial cubic fails lift tolerance or control
hull cell admission, solve a new actual intersection station at the
fixed-gauge midpoint within a bounded local trust box, then rebuild two
Hermite spans. Merely splitting a bad approximant would not improve its
true lift agreement. Segment and recursion budgets are enforced and no
unvalidated approximant is returned.

The admitted profile is a locally regular gauge-monotone branch of two
single native Bezier surfaces (degree <=6), including positive rational
supports. We report actual corrector station count, measured maximum
station gap, smallest sampled gauge determinant, whole-interval lift
bound, independent sample gap and join gap. Incomplete traces,
tangencies or singular gauges, nonadmitted multispan supports, unresolved
corrections or lift bounds, and exhausted budgets return explicit errors.
No global topology, root uniqueness inside the trust box, regularity
proof between corrected samples, knot-cell crossing, open trim-region
partition, solid Boolean, or absolute distance-to-all-true-branches
claim is made.

## Local acceptance

Test-first E0432 confirmed the new API did not exist. The implemented
`cargo test --offline --test intersection_open_pcurves -- --nocapture`
passes all 3 tests. A nonparallel pair of biquadratic curved supports
with nontrivial swapped/reversed native domains is traced in both
directions with the first surface's gauge; a positive-weight rational
source is traced using the other surface's gauge. These produce 33
actual native span pairs and 22 additional Newton midpoint stations.
At 489 independent off-grid evaluations, the worst source-lift gap is
8.826510172126e-7 mm, the largest whole-span bound 9.658544607777e-7 mm,
the independently evaluated analytic intersection equation residual
8.632546320071e-7 mm and the worst normalized first-derivative join
gap 1.895460235198e-14. Source objects remain unchanged. Incomplete
trace, coincident/tangential supports, inadmissible multispan support
and segment budget refusal are exercised.
Strict Clippy (`--offline --lib --test intersection_open_pcurves -- -D warnings`) and `cargo fmt --all -- --check` also pass.
