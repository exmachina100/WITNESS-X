# Generic native open surface intersection with automatic boundary events

X0.4 reusable first extension for the general intersection-to-trim-to-
Boolean architecture. This does not add another special analytical
surface equation. It admits two positive rational single-Bezier-cell
native surfaces, each degree 1–6 with independent original UV chart
spans and weights. Automatic discovery invokes the existing conservative
rational subdivision screen and deterministic native seed correctors.
A direct branch entry point also accepts a nearby interior paired UV
seed. Neither requires the caller to select a gauge, boundary target
or trim endpoint.

## Actual local continuation

At each original chart station the existing column-normalized
strongest-determinant tangent solver chooses the regular local gauge,
and the native four-dimensional pseudo-arclength corrector follows
that tangent in forward and reverse directions. A minimum original
normal crossing angle, bounded correction trust region, orientation
and progress checks reject tangency, singularity, unresolved correction
and jumps. The original source domains and poles are never changed.

As the predictor approaches any of the four original UV domain
coordinates, the solver tries that boundary coordinate pinned at its
exact original native endpoint. The existing native fixed-coordinate
solver independently corrects the other coordinates. Prediction,
near-boundary rounding or an out-of-domain step do not constitute an
endpoint. Only an actual corrected crossing with the tangent pointing
outward at each exact contact is accepted. Every reported simultaneous exact contact must also have its own
independent pinned-coordinate solve at the same corrected original
root (matching paired UV and world closure tolerances). The source
corrector’s tiny domain clamp is never sufficient evidence of a second
contact. Competing distinct corrected exits, numerically near
simultaneous unresolved contacts or grazing boundary exits refuse. Endpoint records carry the actual paired UV/world
station and all detected original domain axis/side/value contacts; the
returned oriented branch may be mapped to downstream native trim picks
for compatible original rectangular outer loops. It does not invent
exact de Casteljau coincidence with unrelated trims.

An actual later corrected return to the seed tangent plane, or a
numerically revisited nonadjacent station, refuses rather than
arbitrarily cutting a closed component into an open branch. Creased/
multi-knot surfaces are explicitly unsupported in this slice; there is
no automatic knot-crossing claim. The original separate closed, fixed-
gauge, and caller-event cross-cell routines remain unchanged.

## Native paired pcurves

The two directional traces are assembled in one consistent local
branch orientation. Pairs of actual adjacent source stations produce
native cubic UV Hermite spans, with common increasing normalized
four-parameter chord progress and the actual unit tangent in the
original chart mapping. Control hulls must stay inside both original
single knot cells. Every accepted span is independently whole-interval
lift-gap checked by the established positive-denominator rational
Bernstein certificate with its documented outward floating-point
margin. If the fit or chart hull fails, an actual new original surface
intersection midpoint is solved on a local secant plane with the
existing native corrector. The old inaccurate curve is not just
subdivided and called accepted. Local progress, tangent alignment and
midpoint trust are enforced; configured sample, correction, refinement
and segment budgets refuse if exhausted.

The final span endpoints and shared parameter intervals must join
exactly in their stored representations, and original normalized UV
first-derivative joins are checked numerically against the existing
1e-7 join threshold. The result carries all actual corrected span
endpoint samples, maximum original station and whole-span paired lift
gap, minimum measured station crossing angle, and correction/refinement
cost. It is a certified **original-pair lift agreement** between
corrected numerical stations, not an independent interval uniqueness,
between-station transversality or Hausdorff-to-every-root proof.

## Discovery dispositions and limits

The returned discovery object retains the entire existing seed screen
report, each attempted seed index and typed failure, and the count of
remaining unattempted seeds. Only conservative broad-phase separation
returns Separated. A single recovered boundary-to-boundary branch is
BranchFound with no all-component completeness, even if the originating
seed screen was budget-limited. Failed or unavailable regular seeds are
Unresolved/BudgetExhausted, not a declaration of no intersection. The
method intentionally recovers one locally regular open component and
stops, leaving enumeration, intersection graph deduplication, arbitrary
knot-event discovery, tangency branches, trimmed-domain clipping and
industrial Booleans as separate future steps.

## Direct native rational acceptance (2026-12-30)

Test-first pinned Rust 1.101.0 compilation reported expected missing
new automatic-open API E0432. Final new focused suite 3/3 passed.

Two actual independent positive nonunit-weight rational source
pairs (A curved vertical sheet, not an XY height graph; B nonplanar
affine-skew chart with rational homogeneous placement), distinct
native parameter domains [-2,3]×[7,9] and [10,14]×[-4,-1].
First original source chart curves upward, second has a turning
free coordinate with reversed B source traversal. In both cases
start/end actual boundary coordinates are original B.u lower/upper
and A.u upper; the user did not supply a gauge or either target.
A nearby corrected seed, independent automatic seed discovery
without user UV, and reverse branch orientation were verified.
Both original source objects remain unchanged. Actual returned
native samples exhibit four dynamic changes of strongest local
gauge across the direct and discovered runs. Across 157 paired
certificate spans, 5,338 original chart evaluations independently
checked off-grid:
* measured original paired source lift gap max
  2.2111204520199608e-8 mm;
* independent exact-base-profile sample discrepancy max
  2.234936617159657e-8 mm (sample-only reference, not global
  profile or completeness certification);
* maximum entire original paired lift bound
  2.4854116406256737e-8 mm, below unchanged 1e-7 mm;
* maximum normalized original derivative join gap
  1.7053025658242404e-13, below unchanged 1e-7.

Both exact simultaneous A.u/B.u boundary contacts on the matched
full-domain rectangular fixture are independently pinned, and
physically distinct domain exits only 5e-11 apart under a tighter
1e-12 trace target are explicitly AmbiguousBoundary. Closed
component, tangent/coincident surfaces, conservative original
separation, budget-limited trace and unsupported multi-cell input
are distinguished. No false all-component or certified general
trim/Boolean result follows.

The paired spans are the same original-source `PairedPcurveSegment`
type used by the trim lane. When both original endpoints correspond
to exact compatible original boundary cuts, the recorded paired UV
contacts can be mapped to trim picks. Some generic open branches
terminate on different source domains (one endpoint lies interior
to the other face), so both-face partition is not implied; those
remain explicit future partial/dangling boundary topology work.

Pinned strict all-target Clippy and rustfmt checks and staged diff
verification passed. Six independent previous generic intersection
regression suites (seed discovery, closed continuation, fixed-gauge
trace, open pcurves, supplied cross-cell legs and paired pcurves) all
passed: 29 prior test functions including their existing broad native
fixture matrices. No earlier source behavior, fixtures or original
acceptance tolerances were changed.
