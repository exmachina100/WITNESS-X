# X0.4 six-face positive-thickness curved graph solid

The earlier embedded graph lens has two curved faces meeting along their
entire perimeter. It cannot represent a finite-thickness body with side
walls. `build_graph_slab(lower, upper, axes, tolerance_mm)` now constructs
a **different actual six-face closed native B-rep**, with four newly
constructed ruled walls, rather than falsely promoting abstract sewing
to a solid or substituting a mesh.

## Admission and enclosure proof

- Original two clamped single-span polynomial Bezier supports, both
  degrees 2–6, same normalized degree and exactly identical separable
  strictly monotone world projection control coordinates. Native knot
  domains may differ and all six world-axis permutations are admitted.
- All upper-minus-lower height coefficients are strictly positive
  including the entire perimeter; positive Bernstein basis guarantees
  strict height separation throughout the projected rectangle. A
  projection mismatch, inconsistent height order, boundary contact,
  rational/non-separable/unsupported support or inadequate numeric
  range fails closed. No relaxed tolerance or snapping.
- Original lower and upper supports are retained unchanged. Each wall
  is an exact tensor-product ruled surface between their corresponding
  original boundary control rows/columns, with native polynomial
  along-edge degree and linear height-interpolation degree. Strict
  projection monotonicity and positive thickness give injectivity of
  the wall in its along-edge and interpolation parameters. The four
  walls only meet their adjacent walls and the exact original graph
  boundaries; no interior self-intersection. Outward orientation
  determined from world-axis permutation and monotone direction signs.
- Each face has four affine boundary pcurves, explicit shared body
  vertex/edge incidences and valid outward orientation. Native
  `sew_closed_native_trim_shell` independently verifies complete two-use
  edge incidence, paired lift, vertex links and connectedness; inventory
  must be six faces, twelve edges, eight vertices, Euler characteristic
  two and genus zero. The abstract shell retains its own limited
  topology-only flag. Only the private `EmbeddedGraphSlab` constructed
  by the graph proof reports `enclosure_verified=true`.
- Volume integrates the positive height-gap polynomial times the
  positive separable projection Jacobian. Reuse outward binary64
  positive Bernstein integration from the graph lens, now across all
  coefficients including boundaries. Report outward volume interval
  in mm³ and conservative minimum vertical thickness in mm (not a
  Euclidean clearance).

## Point queries

`EmbeddedGraphSlab::classify_point` reuses the canonical outward-rounded
normalized inverse and lower/upper height interval calculation. Projection
outside the exact rectangle is Outside; interior requires certified
vertical margins on both original graphs. A point on an **exact projected
side coordinate** with certified interior height is Boundary on the ruled
wall; points proven within the requested vertical tolerance of top/bottom
are Boundary, uncertain numerical enclosures return Unresolved. Not a
Euclidean proximity query, no projected tolerance expansion. Existing
graph-lens classification behavior retained and its regression suite passed.

## SOLID-SLAB001

40 distinct real native slabs: degrees 2–6, nonlinear separable projection,
six axis permutations, reversed directions, differing native UV domains,
nonlinear original upper/lower graphs and strict nonconstant vertical
thickness. Independent eight-point tensor Gaussian integration evaluates
original geometry and projection Jacobian; 12,960 independent original
boundary interpolation vs actual ruled-wall stations. Native shell
inventory: 240 faces, 480 edges, 320 vertices. Classifier: 40 interior,
40 exterior, 160 ruled-wall boundary decisions; tests independently
verify outward wall and upper/lower orientation. Rejection tests cover
reversed/crossing/touching heights, mismatched/nonmonotone projection,
rational support, invalid axes/tolerance. No arbitrary curved solid
Boolean or STEP export for this new topology yet.

Next enable actual regularized Boolean operation on six-face graph solids,
then partial projected overlap and STEP exchange. Preserve the existing
general B-rep and independent industrial interoperability gates. No
production application mutation or competitive score claim.
