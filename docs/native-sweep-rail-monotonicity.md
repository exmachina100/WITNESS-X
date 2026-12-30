# Native fixed-frame sweep: certify genuinely monotone rail despite a nonmonotone control polygon

The frozen original independent C38 case `unproved_rail_control_gauge` uses
exact same cubic rail z controls [-1,3,2,5], native domain [4,9], unit
weights. With t=(v−4)/5, its actual derivative is
(12−30t+27t²)/5, minimum 11/15 at t=5/9. The old all-increasing-control
admission is sufficient but not necessary, hence a false refusal.
The other historical unit “fold” z=[0,3,2,5] likewise has derivative
(9−24t+24t²)/5, minimum 0.6, not an actual fold.

For native positive rational Bezier rail, project the original stored
control points by the signed gauge axis. Let projected polynomial
numerator Q=ΣwᵢzᵢBᵢⁿ, denominator W=ΣwᵢBᵢⁿ. Then
dR_gauge/dv=(Q'W−QW')/(W²*span). The degree 2n−2 Bernstein coefficient
at k of the numerator in normalized parameter is

Σ_{i>j, i+j−1=k} (i−j) wᵢwⱼ (zᵢ−zⱼ) C(n,i) C(n,j) / C(2n−2,k).

Build signed coefficient enclosures using the existing outward positive
arithmetic for each pair-product magnitude and outward interval addition
for signs. Each interval encloses exact arithmetic on stored binary64
inputs; the existing exact-point projection and subtraction admission
remain. If every coefficient lower endpoint is strictly positive, then
the entire numerator is positive by the Bernstein convex-hull property.
Otherwise subdivide with interval de Casteljau at the dyadic midpoint,
using outward rounded sums and division by two. Each child coefficient
encloses the exact restricted numerator, with no derivative rescaling
because we subdivide the original derivative polynomial itself.
The minimum of all positive leaf coefficient lower bounds is a lower
bound over the entire native normalized interval. The strictly positive
denominator is ≤1 due to the existing native canonical positive weight
normalization, so divide by actual native span to obtain physical
projected derivative lower bound. Every leaf, including both endpoints,
must be certified; ambiguous/nonpositive endpoints or exhausted work
budget are refused. Bounded subdivision depth16 and nodes4096; no
sampling-based admission, no tolerance change, no approximate geometry.

The existing increasing-control fast path, single-span degree limits,
exact product weight and translated source geometry, section control
monotonicity, fixed frame, native source domains, straight rail refusal
and original regularity construction remain. Since rail gauge uniquely
identifies v and section projection identifies u, the existing
injectivity and positive Jacobian guarantee follows for newly admitted
rails. This does not extend to arbitrary multispan rails or transported
sweeps. Negative actual derivative and isolated zero derivative remain
typed refusals. Correct the current frozen case disposition only after
actual same-input OCCT differential and topology checks at original
stations, with no fixture/target/criterion changes or claim of
commercial parity.

## Actual native and current frozen C38 evidence (Rust 1.101.0)

Test-first baseline red failed with `UnprovedRailMonotonicity` on the
exact frozen original. Pinned native 3/3 green, preserving original
positive/negative profile tests and replacing only the mathematically
false old refusal. The new cubic polynomial z=[0,4,1,5] has normalized
derivative numerator Bernstein coefficients [12,1.5,-2,1.5,12]
after degree representation; its strict physical derivative minimum is
0.3. The genuinely rational counterpart with weights [1,.75,.75,1]
has signed degree-four numerator [9,1.125,-.03125,1.125,9].
Both require subdivision and certify ten positive leaf coefficients
in both forward and reversed orientation. Independent analytic rational
quotient derivative sampled at 201 stations and 804 actual native
positions per family/orientation: polynomial lower .2999999999999986
and observed .3; rational lower .3351562499999987 and observed
.5076923076923077. Worst native position gap3.7943e-15 mm, first/second
and mixed derivative gaps ≤2.1671e-15 in native units. True negative
gauge derivative and isolated zero derivative gate still refuse.

Actual same-input independent OCCT7.8.1.1 fixed-frame MakePipeShell
current frozen **3/3 matched** (local debug native execution; no speed
claim). The earlier unsupported original has unchanged ID, exact
original poles/weights/knots/domains, original station inventories,
position/jet/normal thresholds and actual comparison method. Its actual
native and OCCT output each valid open 1F/4E/4V with both original
parameter rectangles; 483 matched surface positions/derivatives,
88 original topological boundary curve stations and 44 original
source stations. Position max6.466036496704424e-15 mm, first partial
gap4.497431116530025e-15, normal angle1.0032846880945155e-13deg,
independent actual edge gap4.884981308350689e-15 mm; certified whole
native Jacobian lower0.022499999999999874. The other two previous
matches retain their actual earlier measured residuals and current
same-input 3/3 comparison. The old report remains historical and
unchanged; [fresh current report](evidence/c38-rail-monotonicity-occt-current.json)
and [original source poles](evidence/c38-rail-monotonicity-source-poles.csv)
record actual observations. No change to frozen score criteria or
claimed formal score/rank.

## Full frozen suite replay

The actual pinned Rust 1.101.0 release runner then completed all
**13 original cases**, with **12 matched and one measured nonmatch**:
C36 six matched, C37 three matched and the unchanged intended
singular quarter-collapse refusal (OCCT operator constructed but
singular), C38 three matched. The entire C38 provider report and
original source poles were byte-identical to the preceding debug
correctness run. [Current complete aggregate](evidence/frozen-expanded-operation-suite-rail-current.json)
retains the unavailable providers/operations and formal score/rank null.
No new benchmark fixtures and no weakening of existing thresholds.
