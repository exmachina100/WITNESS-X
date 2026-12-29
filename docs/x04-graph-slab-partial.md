# X0.4 native curved slab Boolean over partially overlapping projections

`graph_slab_partial_boolean(a, b, op, tolerance_mm)` now handles differing
rectangular projected footprints instead of requiring an identical complete
footprint. It returns an explicit **cell decomposition**: actual six-face
native solids of disjoint interiors, with original lower/upper face
provenance, restricted projected bounds and conservative contact flag.
Touching cells are not fused into a single watertight manifold.

## Admission, exact projected cuts and source fidelity

- Operands must be already certified polynomial native graph slabs,
  degree 2–6, same declared world projection axes. In the new profile
  each projected control sequence must be exactly affine in normalized
  parameters; require identical *exact* consecutive control differences.
  Exact binary64 arithmetic checks use error-free addition/subtraction
  and fused multiply-add residuals with safe finite magnitude guards.
  Unlike the preceding full-footprint solver, general nonlinear projected
  cuts are explicitly unsupported here.
- Split both world projected rectangles at their combined x/y extrema
  (at most nine positive-area cells). Intersection keeps only common
  footprint; union retains both; difference retains target footprint.
  Edge-only/point-only footprint contact has no positive-area intersection.
- Each physical cut has an exact affine inverse representable as a
  dyadic normalized fraction (denominator up to 65,536), and exact
  original native parameter mapping. No rounding of requested cuts.
  Canonical native knot-insertion `restrict_surface` supplies the
  original polynomial region without fitting. Verify its resulting
  affine projection and exact world endpoints, build and independently
  certify each six-face restricted slab. The shared-projection Boolean
  still requires bit-value matching control coordinates and compatible
  degrees/orientation on an overlapping cell; otherwise refuse.
- Independent tensor polynomial blossom with dyadic arguments encloses
  the exact restricted control coefficients using outward binary64
  arithmetic (exact operations retained when proven). Compare the
  actual canonical restriction control net against the enclosure. The
  maximum L1 discrepancy is an upper bound on positional error over
  the whole polynomial cell (convex combination of coefficients).
  Require <=1e-8 mm; record the bound per output. No silent snapping.
- If any restriction incurred nonzero coefficient uncertainty, all
  four cross-operand height comparisons need strictly uniform signs
  with margins exceeding both fidelity bounds. Otherwise refuse
  rather than deciding near-coincident topology from rounded data.
  Exact restriction may use the previous weak-order semantics.
  Shared-footprint six-face Boolean then constructs the real positive
  components and independently proves side walls and volume. Mixed
  crossing, unsupported cuts, structural mismatch or failed component
  refuses the entire op, not a partial output.
- Adjacent output cells conservatively flag possible boundary contact;
  faces may coincide, but are not fused. Return outward summed volume
  for the actual stored native cells. For nonzero restriction bound
  this is not a formal volume interval for the exact mathematical
  unrounded operands, whose approximation is separately bounded.

## SOLID-PARTIAL001

40 varied source pairs: mixed degrees 2–6, reversed axes, six world-axis
permutations, different native UV domains, linear projection with
nonlinear height fields (including non-dyadic height arithmetic).
Overlapping, disjoint, touching and identical rectangles. All 120
intersection/union/difference operations compared with independent 8x8
quadrature of actual **uncut original** support height intervals in
world-space endpoint cells, not the output topology. Check actual six
faces/twelve edges/eight vertices per positive result, independent
original UV/physical point matches and inside classification, empty
regularized results, contact flags and bounded source fidelity. Explicit
non-affine projection, non-dyadic cut, crossing and invalid tolerance
refusals. Original inputs remain immutable; no general crossing or
arbitrary projected-curve Boolean claim.

Next: canonical six-face STEP round trip and external independent
world-space analytic holdouts, then general nonlinear overlap or
manifold assembly. Stable main and production app unchanged.
