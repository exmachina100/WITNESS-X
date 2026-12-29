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
checked; unit weights). Polynomial Bézier guides are mapped through the
chart's two-dimensional Gram inverse; each reduced UV path control must
stay within the native domain. Diagonal, curved floating and closed paths
are supported if the constrained height field can represent them exactly.

The kernel constructs the entire polynomial tensor-basis composition along
each UV Bézier path in Bernstein form via binomial products. It uses all
height coefficient equality rows with bounded rank-revealing factorization,
rather than point samples, holding the in-plane chart and the protected
boundary rows immutable. Optional degree reduction is checked by
re-elevation and cannot bypass the final physical whole-curve check.

The complete native 3D composed coefficients are independently checked
against the original curve in a common elevated Bernstein basis: the maximum
control-point discrepancy bounds the whole guide locus in floating-point
arithmetic. A separate native station grid checks distance and derivatives
along the path. The projected-normal certificate remains mandatory. Native
UV control coordinates, original guide domain, and closed-path status remain
available for downstream inspection.

Admission rejects nonunit rational weights, multispan/non-affine projected
seed charts, projected path controls outside the domain, singular directions,
infeasible/ill-conditioned constraints, and composition degree above 72.
It does not infer nearest points on arbitrary complex rational or folded
supports. Closed paths do not imply a periodic G1/G2 curve certificate.
