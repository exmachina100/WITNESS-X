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
curve is compared with the explicitly prescribed path forward-composed
through the admitted chart. The original source rational in-plane numerator
is degree-elevated to the same Bernstein basis as the prescribed projected
chart path multiplied by the source denominator W. The maximum normalized XYZ numerator difference coefficient bounds the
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
certified polynomial chart profiles as projected guides. Explicit maps that
conflict with the immutable in-plane chart, or heights that cannot all be
represented jointly, fail closed.

## Automatic projection onto a curved triangular chart

In addition to the affine chart, the same automatic projected-guide entry
point admits a bounded, analytically invertible non-affine polynomial chart.
In the positively oriented projection frame derived from the support
corners, normalized coordinates satisfy

- `a = u`
- `b = v + k*u*(1-u)`, with `|k| <= 0.5`.

The shear coefficient is inferred from the first transverse bottom-row
control and independently checked against **every** projected control:
the degree-p Bernstein coefficients of `u*(1-u)` are
`i*(p-i)/(p*(p-1))`. The maximum physical control residual must be no more
than 1e-8 mm. This verifies the entire polynomial projection in floating
point under the existing unit-weight single-span support gate. The
triangular map's Jacobian determinant is one in normalized frame
coordinates; its inverse is unique, `u=a, v=b-k*a*(1-a)`.

For a polynomial or rational single-span world-space guide, form
homogeneous affine-frame coordinates `a=A/W, b=B/W` and construct the
entire exact inverse rational path using Bernstein products:
`U=A*W, V=B*W-k*A*(W-A), D=W^2`. Thus `u=U/D, v=V/D` retains the
original guide parameter; no pointwise inverse fitting is used. The
positive denominator's normalized weights and inverse UV control hull
must satisfy the existing domain/conditioning budgets. Polynomial path
degree reduction is checked as before; rational inverse controls and
weights are preserved.

For tensor degrees p,q, m=p+q, the inverse path denominator normalized
by factor s gives composition denominator `W^(2m)/s^m`. Lift the original
world numerator by `W^(2m-1)/s^m` to that same positive denominator.
All coefficient equations enter the same hard height solve. The
independent full XYZ convex-hull bound and original-source station/quotient
derivative checks remain mandatory, together with protected boundary
constraints and projected-normal regularity. The result reports the
admitted chart kind and coefficient.

This bounded implementation admits automatically projected single-span
and multispan polynomial or rational guides on the quadratic chart (the
explicit mapped path is handled below).
Every original source knot interval is first extracted exactly as a native
rational Bézier span; then the analytic quadratic inverse is constructed
on each span. For a multispan source no per-span polynomial degree reduction
is used, ensuring the common inverse UV degree is twice the original source
degree. Neighboring inverse span endpoints represent the same original
source knot. Only a floating-point discrepancy of at most 1e-12 in
normalized UV is reconciled to a shared endpoint, **before** composing
constraint rows; larger gaps refuse. The whole original-source XYZ
coefficient bounds therefore include any endpoint reconciliation.
Exactly closed source guides likewise retain a shared inverse endpoint.

All inverse spans of every source enter the same joint hard solve.
To reconstruct the complete native UV path, adjacent span homogeneous
control nets are rescaled by positive constants so their shared control
weights match; original weights within each span retain their ratios.
The joined clamped rational B-spline uses the original interval boundaries
at full interior multiplicity of the inverse degree, preserving every
span's parameterization. The global positive weight range is checked.
Aggregate full native UV poles/knots/weights and the independently checked
per-span mappings are both returned, with an additional independent
verification against the original unsplit source at native stations.
The existing span, row, degree, denominator and protected-boundary budgets
remain mandatory. This is a geometric closed-path map, not a generic
periodic derivative-certification claim.

### Explicit mapped guides on the quadratic chart

The same joint solver also admits caller-prescribed affine native UV maps
on the quadratic chart. Instead of treating the prescribed UV coordinates
as an affine **world** path, forward-compose them through the certified
chart: `a=u, b=v+k*u*(1-u)`. The exact degree-two Bernstein projected
world path is multiplied by the original source rational denominator W;
the original source numerator is elevated into that same common basis.
The maximum coefficient discrepancy divided by the corresponding
positive denominator coefficient bounds the entire in-plane source/map
difference in world millimetres. A discrepancy above 1e-8 mm is a typed
numeric conflict, not a silent closest-point remap.

The actual height solve uses the caller's exact affine native UV path
unchanged. For rational world source guides the polynomial tensor
composition is lifted by W just as in the explicit affine-chart route.
Both explicit mapped directions (including reversal), all extracted mapped
source spans, and every inferred weighted quadratic inverse path contribute
hard rows to one shared solve. The returned aggregate mapped path remains
the original prescribed degree-one UV map; inferred paths retain their
weighted native knots and span controls. Per-guide original-source
station/derivative checks, whole-locus bounds, protected boundary jets,
positive denominators and projected-normal regularity all remain required.
The earlier affine mixed and multispan profiles remain available.

Arbitrary non-affine/folded/rational support maps, over-budget paths or
inverse control hulls outside the domain are not approximated.

### Transposed quadratic chart

The second certified non-affine orientation is
`a=u+k*v*(1-v), b=v`, with the same bounded coefficient |k|<=0.5 and
positive corner frame. This is not a swap of the caller's UV parameters.
The coefficient is inferred from the first V-direction border control;
the degree-q Bernstein coefficients of `v*(1-v)` are
`j*(q-j)/(q*(q-1))`. Every projected seed control must agree with this
chart within 1e-8 mm. The normalized Jacobian determinant remains one.

For world projected homogeneous coordinates A,B,W, its exact analytic
inverse is `U=A*W-k*B*(W-B), V=B*W, D=W^2`. Thus the inverse guide has
the original native parameterization and a positive rational denominator.
The same homogeneous composition, span extraction/joining, independent
original station evidence, and joint hard solve apply. The explicit
mapped paths are forward-composed through this transposed chart for the
strict source in-plane numerator check; the actual caller U/V mapping
and reversal remain unchanged. Both orientations are separately reported
as `TriangularQuadraticShear` or `TransposedQuadraticShear`.
A chart with simultaneous nonzero cross-shears that matches neither
single triangular orientation is refused rather than treated as either
one. Protected jets and positive projected-normal admission remain
mandatory.

## Connected multipatch mapped guide network

`fit_network_guides` accepts a bounded connected set of native supports,
explicit full-edge compatible `Seam` equations and ordered
`NetworkSurfaceGuide { patch, guide }` inputs. Each mapped guide retains
its original per-patch direction, fixed parameter, native span and
reversal. The guide curve itself may be polynomial or compatible
fixed-weight rational. A source guide segment may terminate on an
internal seam, allowing another patch's guide segment to continue it.

Local native guide refinement is performed first; exact mixed-degree and
knot alignment propagates through the connected seam graph before locking
any control indices. External (non-seam) edge rows are hard locked,
including the requested exterior G1/G2 parametric jet rows. Internal
seam controls remain free to move under the specified simultaneous
affine parametric C0/C1/C2 equations and immutable original guide sources.
One `SplineNetwork` solves all compatible seam, protected pole and guide
collocation equations together, not a sequence of separate patch edits.
The full rational curve coefficient discrepancy bound and source tangent
station checks remain mandatory for every guide. Opposite native edge
orientations and unequal native domains are retained.

Mapped guide endpoints aimed at the same oriented seam station must
prescribe one physical point. A mismatch is a numeric guide conflict,
as are conflicting crossing guides within a patch or targets on fixed
external boundary endpoints. The geometry remains unchanged on refusal.

The result includes per-guide original input/patch identity, whole-curve
bounds, independent seam position/normal/shape-operator measurements,
global seam residual, protected pole displacement, independent exterior
position and requested derivative jet residual, and positive projected
normal certificates per patch. Original exterior supports are compared
independently from the solved surfaces in their native parameter domains.

Scope is a connected graph of 2–8 supports, at most eight mapped guides,
256 globally aligned poles, compatible full native edges with affine
orientation/width and C0–C2 seam order, positive denominator compatibility,
and admitted projected-normal bounds. Free-form trimmed seams, arbitrary
nonlinear seam maps, automatic world-guide placement across multiple
patches and closed iso guides explicitly remain outside this entry point.

### Connected projected chart guides and joint shape objective

`fit_network_chart_guides` admits connected 2–8-support graphs of polynomial
single-span affine or certified quadratic-shear charts with single native
Bezier source curve spans (rational weights allowed). Each guide identifies
its owning support; world projection determines its native path, including
non-isoparametric trajectories. Explicit native iso maps can participate in
the same exact hard solve. Whole rational numerator/positive-denominator
bounds, original tangent samples, native exterior jets, G1/G2 seams,
projected-chart control drift and regularity certificates remain mandatory.
Automatic cross-support routing, multi-span source guides, non-polynomial
supports and arbitrary nonlinear trimmed seams remain outside admission.

`fit_network_chart_guides_with_shape` adds independent [0,1] flatness, tension
and fairness weights within the exact shared hard-row nullspace. The objective
uses normal heights to the exterior-centroid plane and normalized second and
third control differences, with a unit anchor stiffness. Parallel/antiparallel
projection normals are required. Quadratic line minimization produces a
strictly monotone objective history; report independently measured geometric
bending and curvature variation before/after, without claiming that the
quadratic proxy always decreases intrinsic curvature. Zero controls retain
the baseline. The existing guide and seam coefficient equations, exterior
locks and independent proofs are unchanged.

### Shared exterior-to-exterior boundary flow

Normal, Next and Adjacent in the joint shape API add actual graph
exterior-to-exterior control strip preferences traversing shared seams with
the explicit reverse orientation on the aligned basis. Internal seams are not
treated as fake exteriors. Normal removes the existing displacement's
exterior-tangent component; Next uses the complete exterior-to-exterior
chord; Adjacent extrapolates the original exterior-adjacent row using native
Greville fraction and physical chord length. Distance-weight exterior
preferences and restrict to normal displacement. Natural adds no flow
objective. The report counts cross-seam strips and objective rows, measures
before/after mm², and the exact guide/exterior/seam proofs remain mandatory.
Cyclic or incomplete strips and degenerate directions explicitly refuse.
These are defined native preferences, not commercial algorithm equivalence.

### Adaptive exact network quality

`fit_adaptive_network_chart_guides` searches degree floors in ascending
order from the selected Auto/High/Max floor (3/4/5), bounded by degree 6,
four trials and 256 total native controls (caller may choose lower caps).
Every alternative starts from the original seed; degree elevation and
compatible seam alignment are exact and every original hard guide, native
seam and exterior jet row remains mandatory. Each attempt records its
precise refusal or verified complexity, worst tolerance-normalized residual,
and independently integrated bending and curvature variation. Feasible
attempts are ranked by residual buckets (one millionth of each prescribed
tolerance, treating roundoff-equivalent values as equal), then geometric
objective (bending + 1 mm² * curvature variation), total controls, then
degree. No previous modified solution seeds a later trial and an exhausted
budget returns typed refusal with all attempts, not a relaxed surface.
### Automatic cross-support guide routing (B25a)

`fit_routed_network_guide` accepts one original positive-weight polynomial
or rational Bézier world-space guide without patch ownership. It certifies a
unique strict-interior start chart, parallel affine support projections,
one Bernstein numerator sign variation for each traversed exit, and the
explicit reversed seam correspondence. Homogeneous de Casteljau subdivision
preserves original native intervals and positive weights. Each routed
segment's control hull must lie within its owning chart. All segments go
into one exact joint network guide solve; the original unsplit source
curve and tangent are evaluated independently over every segment, including
both sides of crossings. The report preserves original domain, assigned
patches, native UV maps and numerical crossing evidence. Ambiguous roots,
corners, retraces, exterior exits, repeated charts, degenerate/overlapping
start charts and non-affine support projections refuse. The current scope
is one original source span across 2–8 connected supports, no approximation.

### Closed floating multi-span routed network guide

The fit_routed_closed_network_guide API extends the single-span cross-support
routing profile to a smooth original closed native polynomial or positive
rational multi-span curve. Extract exact Bezier spans, certify original
source endpoint/knot G1 directions and closure, and determine an
unambiguous chart entrance from native Bernstein controls. A crossing may
occur exactly at an original source knot (including the periodic endpoint)
or inside a span by exact homogeneous subdivision at a uniquely certified
Bernstein root. The same chart can be revisited across original spans,
with canonical reversed seam correspondence. Preserve original span IDs,
domains and both-sided source proof. All routed segments participate in
one shared hard coefficient system; external edges and G1/G2 seam
equations remain immutable.

Admission is bounded: polynomial single-span affine supports,
parallel or antiparallel projection normals, 2–8 native original spans,
at most 8 total routed parts, genuinely cross-support floating
closed guide. Ambiguous/tangential entrances, corner crossings, source
corners, broken periodicity, actual exterior hull contacts, per-span
cycles and unsupported chart profiles refuse. No fitting fallback.
Reports include source knot/periodic residuals, chart crossings marked
as source knots or periodic closure, whole-segment curve bounds,
independently checked original unsplit source position/tangent stations
and directly evaluated output periodic position and tangent discrepancy.

### Joint automatically routed original guides

`fit_multiple_routed_network_guides` decomposes each supplied original independently on the immutable affine seed chart graph, then solves **all** routed Bernstein equations together with the seam and exterior locks in a single global call. It reports each original's input index, native source domains, original span identity, exact rational correspondence and independent unsplit-source stations; only explicitly closed originals receive the periodic endpoint proof. Open curves require strictly interior endpoints, crossing at least one support seam, and smooth native internal knots. Existing closed single-original API delegates to this same engine. At most eight combined routed parts, with positive-weight source curves, affine polynomial support charts and parallel projection frames; ambiguous crossings, non-smooth source knots, exterior contacts, conflicting hard constraints or unachievable station/whole-span tolerances refuse the entire operation. No sequential fitting or approximation, and no commercial feature-parity claim.

### Certified automatically routed quadratic chart inverse

The joint original-guide entry point additionally accepts the native triangular or transposed quadratic shear chart certified by the complete projected Bernstein net. The inverse path is constructed homogeneously: for projected numerators A,B and positive W, inverse numerator pair is (A W, B W − k A(W−A)) or (A W − k B(W−B), B W), with denominator W². Every chart hull admission, edge-root sign test, crossing direction, endpoint and opposite-chart seam correspondence uses that inverse (not nonlinear transformation of individual Cartesian poles). Exact original homogeneous subdivision is retained and all admitted pieces share one global hard solve. This supports a genuinely curved projected chart seam; nonunique root, retrace, corner, invalid denominator or unsupported chart refuses the operation. The legacy single-span affine routing entry point retains its previous profile.

The verified positive profile is a positive-weight degree-one world source at a constant transverse coordinate crossing a curved, reversed C2 seam (independently evaluated throughout its original native interval). An oblique source on these same degree-four shear supports currently reaches a typed ill-conditioned hard-solve refusal; this is not general nonaffine-guide acceptance.
