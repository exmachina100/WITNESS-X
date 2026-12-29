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
- Natural boundary flow alone is admitted. Normal, Next, Adjacent are typed
  refusals pending explicit neighboring differential mapping instead of inert
  options.
- Satisfy tolerances uses supplied distance (mm) and sampled tangent angle
  (degrees); default envelope 0.01mm/0.1deg. It does not soften guide constraints
  or protected jet constraints. Quality levels do not certify full Class-A
  behavior. The angle check is along-guide tangent, not a neighbor face normal.
- Protected continuity orders [UMin, UMax, VMin, VMax] preserve the seed's
  parametric boundary jets; they don't independently establish new G1/G2
  neighbor conditions.

A closed path assembled from multiple valid floating iso segments is possible
if they agree at crossings; arbitrary closed single curves or general
non-isoparametric UV paths remain unsupported. Guide placement is explicit and
not a nearest-point inference. The bounded control net, degree and
projected-normal budgets are fail-closed. Arbitrary denominator remodeling and
general N-sided guide editing are out of scope.
