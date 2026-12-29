# G37 extension — native angled original line fillet

The previous orthogonal, axis-aligned line fillet remains unchanged.
`fillet_native_angled_lines` admits two actual native degree-one polynomial
affine segments meeting exactly at first-end/second-start in an arbitrary
3D plane. It constructs a positive-weight rational quadratic in their
plane. A physical radius determines the equal setbacks
`s = r tan(theta/2)`, where `theta` is the directed travel-angle
between the original line tangents. Native parameter cuts are on the
original source domains; original input curves remain in the result and
the retained segments preserve their original affine parameter maps.
The middle rational control is the original corner, with weight
`cos(theta/2)`. No faceted fitting or arbitrary curve approximation.

Acceptance derives an outward degree-four Bernstein enclosure of the
entire rational arc's circle-radius residual from the actual stored
controls and weights. Its plane-distance bound uses the positive-weight
convex hull and verifies the original outer line endpoints in the same
plane gauge. The original affine restriction discrepancy is bounded on
the entire retained segments via outward endpoint enclosures. A positive
lower bound on the degree-two homogeneous projected derivative proves
strict progress along the travel bisector. Source and retained joins
are independently lifted and checked against the arc for position and G1
tangent orientation. Finite arithmetic is explicitly bounded rather
than claiming arbitrary angles are represented by exact binary radicals.

Unsupported inputs return typed errors: rational (non-affine) sources,
noncoincident corner, zero-length or near-collinear/reversed segments
(sin of turn <= 1e-8), nonpositive/nonfinite or excessive radius,
collapsed native cuts, or failed residual/interval certification.
This is not a general NURBS curve/curve fillet and does not imply solid
fillet coverage or change the benchmark criteria.

## Actual source regression

Three original tilted corner fixtures cover acute and obtuse direction
changes and reversed traversal. Their two native source domains are
[-7,12] and [3,27], with original segment lengths 18 and 24 mm. At
radius 0.7 mm the independent analytic angular/setback oracle agrees
with the actual native trim parameters, and the retained source maps
and original controls are preserved. Actual checks:

- 387 rational arc positions, plane, tangent/radius orthogonality and
  independent second-derivative curvature checks;
- 198 retained native parameter source evaluations and original velocity
  comparisons;
- observed worst radius error 6.439294e-15 mm,
  outward whole-arc radius bound 6.137947e-14 mm;
- observed retained source position gap 7.536444e-15 mm, plane gap
  4.107825e-15 mm, original join position gap 0 mm, maximum G1 tangent
  difference 1.106294e-12 degrees;
- minimum whole-arc projected derivative lower bound 0.320686 mm per
  unit arc parameter.

Targeted native Rust suite: 2/2 new regressions and 3/3 unchanged
G37 orthogonal fillet, circular offset and curve-line regressions passed.
The source-profile, degenerate-turn, radius, native-cut and tight tolerance
refusals are checked. The benchmark scoring criteria remain unchanged.
