# Multiverse extension — physical multiobjective native alternatives

Separate research branch based on the first locally verified Multiverse
source d7ccce6f91eb51ded1ed92cc2fd27ec0c04092a6. Preserves its original
API entry point and isolated branch. This is owner-approved supplemental
parallel research, not a release gate or a benchmark score.

The generator admits up to 16 optional source-relative physical native
point preferences, with explicit positive dimensionless weights. Each
target is evaluated once at the original native UV and displaced by the
requested world-vector offset in mm. These preferences do **not** become
hard rows: coupled handle targets, protected source points and poles,
existing native seams, exact original bases/weights, projected-normal
guard, displacement budget and diversity admission remain unchanged.
Only after successful native solve and independent validation is each
point re-evaluated on the candidate. Report the actual and target 3D
points and Euclidean errors. The third objective is weighted RMS
preference error in mm, sqrt(sum(w*error²)/sum(w)). No arbitrary
combination of unlike units is introduced.

Three-objective nondominated sorting considers physical preference
error, existing geometric fairness and RMS pole displacement. Within
each Pareto front, deterministic preference-error/fairness/displacement
and original ID order provides one recommendation. The no-preference
entry point has zero third objective and preserves its original sort.
Duplicate suppression retains preferred distinct candidates only;
candidate reports distinguish invalid hard solve, over-movement,
source duplicate and repeated candidate. A blocked physical preference
on a protected source point remains explicitly unmet, rather than
silently altering the locked geometry.

Fixture: the first curved cubic multispan two-panel native network with
independent seam-crown and interior-panel world-height sweeps, plus a
third deliberately conflicting protected-point handle. Enumerate 30
recipes including duplicate/source and over-movement cases. Explicit
preference targets for both swept locations, another unswept point,
and the protected point expose physical tradeoffs; no optimizer claims
a globally optimal continuous design. Verify all retained alternatives
against native targets and original locked points/poles, 201 independent
native seam stations through physical-width order 2, and independently
recompute the weighted preference RMS from actual points. Test
nondominance of the first front, later dominated solutions and
deterministic ranking. Compare native candidates against the original
no-preference call to verify preferences only rerank the same geometry.
Choose one revision-bound proposal, replay native commit and undo
exact source. Invalid preferences refuse the request before editing.

Artifact example exports native exact-decode panel records,
geometry-only STEP per panel, section CSV, separate three-objective
Pareto table and per-target physical residual CSV, plus numeric
manifest of every recipe. No sewn-solid, trim-aware energy,
global collision/package clearance, unrestricted design synthesis,
or commercial comparison claim.

## Verified local native evidence (2026-12-30)

Pinned Rust 1.101.0: 5/5 native tests passed including all three first
Multiverse regressions and two new independent tradeoff tests. Strict
focused Clippy -D warnings, rustfmt and diff checks passed. Actual
artifact generated and exact native encode/decode verified for both
source panels and eight two-panel alternatives.

30 requested recipes → 8 distinct feasible geometries, 15 explicit
locked-point infeasibilities, one source duplicate, three repeated
candidate duplicates and three excessive-motion refusals. No rejected
proposal can be selected. Five retained alternatives belong to Pareto
front 1, two to front 2 and one to front 3; minimum pairwise RMS
1.1870864804 mm. Preference-guided rank IDs
[12,14,6,0,2,16,10,4] versus no-preference [0,2,6,16,14,10,4,12].
Native geometry for each corresponding ID is exactly identical; the
preferences change only ordering. This is a real tradeoff, not a hidden
scalar score: the physical-only ID0 (-3/-3mm) has fairness
0.0691609841, RMS displacement 1.6470156497 mm and preference error
4.4536278091 mm, whereas preference-guided ID12 (+3/-3mm) has fairness
0.4192659092, RMS displacement 2.0302302486 mm and preference error
0.3041760610 mm. The protected point remains exactly locked and its
unachievable 1mm preference is explicitly recorded, not solved away.
Across retained alternatives maximum source-lock residual 0mm, handle
residual <=2.9300e-14mm, seam residual <=1.4438e-15 in the documented
physical-width convention. Chosen ID12 commit and undo restored exact
original source at revision 2. The actual per-target CSV and full
Pareto table accompany the native panel surfaces; independent exact-SHA
release artifact and complete CI are pending publication.
