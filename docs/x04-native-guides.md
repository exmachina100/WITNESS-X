# Native guide fitting

The X0.4 guide entry point is `boundary::fit_surface_guides`. It operates on an
existing regular native tensor-product support, not a mesh. Each guide supplies
a source NURBS, U/V direction, fixed coordinate, native subinterval, and reversal.
A full guide can meet the boundary; a floating guide can occupy an entirely
interior subinterval. Exact native NURBS refinement aligns degrees, knots and
denominator profiles. The linear hard-constraint network locks all perimeter
poles plus optional per-edge G1/G2 derivative rows, and enforces guide positions
at common-basis Greville stations. Source geometry is immutable.

Acceptance uses the full-curve rational control-net discrepancy bound (not only
the collocation samples). A separate source-parameter station grid reports
positions and tangent angles. Positive projected-normal admission is mandatory.
This is floating-point control-hull evidence rather than interval arithmetic.
Inputs with incompatible weights or infeasible hard constraints are refused;
crossing guides and conflicting perimeter endpoints include measured gaps.

Options:
- Flatness [0,1], default 0.95: reference bias toward the plane through the
  perimeter pole centroid with supplied normal. Tension [0,1], default 0.5:
  local control-net Laplacian reference bias. The hard constraints remain
  unchanged; these are native explicit reference terms, not claims of numerical
  equivalence with an external variational product.
- Auto, High, Max: minimum degrees 3/4/5, respectively; verification stations
  17/33/65 per guide. Existing higher degree is preserved within admission
  limits. Quad-sided true requires the single four-sided native support this
  entry point always returns; false permits that support as well.
- Boundary flow modifies the soft interior reference before the hard solve:
  Natural adds no flow term. Normal removes the tangent-parallel component
  of the boundary-control-to-interior displacement. Next tends toward the
  chord to the corresponding opposite edge control. Adjacent extrapolates
  the first seed-adjacent control-row vector by the normalized Greville
  distance ratio. These four edge references are proximity-weighted, then
  applied with 0.45 reference displacement weight. Protected G0/G1/G2 rows,
  guide constraints and positive projected-normal admission override the
  preferences. This is not a hard orthogonality claim or commercial
  boundary-flow parity; Adjacent is seed-adjacent, not an external neighbor
  differential field. An empty guide list can shape a single support using
  these reference options; callers should opt in rather than change defaults
  on previously unconstrained fill operations.
- Satisfy tolerances uses supplied distance (mm) and sampled tangent angle
  (degrees); default envelope 0.01mm/0.1deg. It does not soften guide constraints
  or protected jet constraints. Quality levels do not certify full Class-A
  behavior. The angle check is along-guide tangent, not a neighbor face normal.
- Protected continuity orders [UMin, UMax, VMin, VMax] preserve the seed's
  parametric boundary jets; they don't independently establish new G1/G2
  neighbor conditions.

A closed path assembled from multiple valid floating iso segments is possible
if they agree at crossings. The original iso-specific entry point remains
explicitly mapped. General N-sided guides and denominator remodelling remain
out of scope.

## Automatic projected guide placement (affine polynomial chart)

`fit_projected_surface_guides` accepts world-space curves with no caller UV
coordinates. It admits a single polynomial Bézier tensor support with a
nondegenerate positively oriented affine projected chart in the supplied
normal direction (all projected control-net coordinates independently
checked; seed weights must be exactly unit). Polynomial and positive-weight
rational Bézier or multispan B-spline guides are mapped through the chart's
two-dimensional Gram inverse. Every exact native Bézier span's UV control
hull must stay within the native domain. Diagonal, curved floating, conic
and closed paths are supported if the constrained height field can represent
them exactly.

Multispan guides use exact rational knot insertion and Bézier extraction on
the native constant strip, retaining each original nonempty knot interval.
All composed coefficient rows from all original curves and all extracted
spans participate in **one joint hard-constraint solve**; sequential editing
could satisfy a later span while breaking an earlier one and is not used.
The original input guide index identifies one aggregate report. It retains
the complete native UV degree, knot vector, poles and normalized weights,
with one weighted UV Bézier map and bound per original span. No polynomial
reduction is performed on multispan paths, preserving the original affine
rational chart transformation. The existing verified single-span polynomial
reduction remains available.

For rational UV path (u=U/W, v=V/W), the kernel constructs the complete
tensor-basis composition in Bernstein form by binomial products:
`choose(p,i)*U^i*(W-U)^(p-i) * choose(q,j)*V^j*(W-V)^(q-j)`.
The common positive denominator is `D=W^(p+q)`. The original rational
guide numerator is multiplied by `W^(p+q-1)` to attain that same
denominator without changing geometry. Every coefficient row is normalized
by the corresponding positive coefficient of D before rank-revealing
factorization; all hard height rows are retained. The independently expanded
denominator is checked against the summed tensor-basis coefficients.
The in-plane chart and protected boundary rows remain immutable. Optional
polynomial UV degree reduction is checked by re-elevation; rational path
controls and normalized weights are retained unmodified. Neither creates
a sampled fitting fallback.

For every extracted native span, the complete 3D composed numerator is
independently checked against that exact source span's numerator in the
shared elevated Bernstein basis. If
`E_k` is the XYZ difference-numerator coefficient and `D_k>0`, then
the whole-curve residual lies in the convex hull of `E_k/D_k`, using
positive weights `D_k*B_k(t)/D(t)`. The maximum Euclidean norm of these
normalized coefficients bounds the whole extracted span; taking the maximum
over the native interval cover bounds the whole original guide under the
exact extraction identities (floating point, not interval arithmetic).
Independent local span station evaluations use rational UV quotient
derivatives and one-sided native source derivatives. In addition, the
original unsplit source and full native UV curve are independently evaluated
at station grids across every original interval, with shared knots counted
once under the source's native right-sided convention. The aggregate
report retains original station count, worst observed gap/angle, worst
whole-span bound, minimum positive composed denominator, source domain and
closed-path status. The projected-normal certificate remains mandatory.
Consumers must not reinterpret a multispan or nonunit-weight UV map as a
single polynomial Bézier.

Admission rejects rational or multispan seed supports, non-affine projected
seed charts, extracted span control hulls outside the domain, singular
directions, infeasible/ill-conditioned constraints, more than 16 total
source spans or 1024 hard rows, composition degree above 72 per span,
nonpositive denominators or denominator coefficient ratio below 1e-12.
This is a bounded positive-weight rational guide profile on an admitted
affine polynomial support, not nearest-point inference on arbitrary
complex or folded supports. Closed paths do not imply a periodic G1/G2 curve certificate.

## Joint mapped and projected chart guide constraints

`fit_chart_surface_guides` accepts an ordered mixed list of
`ChartGuide::Mapped(SurfaceGuide)` and `ChartGuide::Projected(&IsoCurve)`.
The prior projected-only entry point delegates to this same operation.
For an explicit guide, direction, fixed coordinate, native interval and
reversal determine a polynomial affine UV path over the original source
parameter domain. It is not silently replaced with a projected path.

Before allowing a mapped constraint, the entire physical projected source
curve is compared with the explicitly prescribed path. The original source
rational in-plane numerator is degree-elevated to the same Bernstein basis
as the prescribed linear chart path multiplied by the source denominator
W. The maximum normalized XYZ numerator difference coefficient bounds the
whole physical in-plane discrepancy. A bound exceeding 1e-8 mm produces
a numeric guide conflict rather than a nearest-point interpretation.

The scalar height equations use the exact prescribed path itself. For a
nonunit-weight guide, each polynomial tensor-basis composition coefficient
is multiplied by the original W and normalized by its positive common
denominator coefficient to match the unchanged rational source numerator.
Every mapped and projected source span contributes its equations to one
rank-aware hard solve; no sequential edits or intermediate guide fits.
Protected boundary rows and requested G1/G2 parameter jets remain fixed.
Independent source-parameter evaluations and whole-curve coefficient
bounds are checked at the final shared candidate.

Each source report retains original input index and placement type.
Explicit placement reports preserve direction, fixed parameter, original
native interval and reversal, the maximum map discrepancy bound, and
the original full affine UV path with its per-span restrictions.
Projected placement reports retain the inferred weighted native UV path
and span maps. Mixed constraints are admitted only on the same bounded
affine polynomial graph support as projected guides. Explicit maps that
conflict with the immutable in-plane chart, or heights that cannot all be
represented jointly, fail closed.
