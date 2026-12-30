# GENOME prototype 2 — rational multispan feature correspondence

Second isolated research slice, extends the polynomial prototype
without replacing or widening its profile. Both donor and destination
are native degree8×8, positive rational tensor-product charts, with
different knot partitions and C3 or higher interior multiplicity.
Bounded at most four spans per axis and normalized positive weights at least 1e-6. Signature is the existing sampled
intrinsic descriptor; no arbitrary chart reparameterization or
semantic recognition is implied.

## Exact normalized numerator mode

For normalized chart (s,t), let B(s,t)=B4,8(s)B4,8(t), its
maximum M=(70/256)^2. Construct a scalar polynomial surface with
unit weights and only its central x-control equal to one. Insert
each actual native interior knot with its actual multiplicity.
This yields the exact same global B represented in the actual
destination or donor spline basis. A coefficient b_i must be exactly
zero in the first and last four rows/columns. The scalar polynomial
vanishes to order four along every boundary independently.

Write S=Q/W in native normalized positive weights. A normal feature
changes only Q by A B n with W fixed, where n is the original
center orientation and A signed. Capture from actual before/after
surfaces: all axes and weights identical; the homogeneous numerator
difference must agree with A b_i n within conservative finite
relative coefficient residual; boundary-control zero effects must
be exactly unchanged. Extract A using the largest scalar coefficient.
The normalized signed displacement is A M/(W(center)L), where L is
the original characteristic length from the prior native signature.
For destination choose A'=relative * L' * W'(center)/M.
This preserves center movement relative to characteristic length,
not copied parameter speed or absolute curvature. Different
denominator profiles produce distinct actual rational feature shape.
All protected original perimeter G3/parametric third jets remain
mathematically unchanged for the exact mode; finite implementation
does not modify any controls needed by those boundary jets.
An exact lock on any interior point conflicts and refuses.

The exact scalar coefficient of each native B-spline basis is independently
enclosed by outward-rounded one-dimensional Boehm insertion intervals in
each axis, then their tensor product. The nominal native inserted scalar
coefficients must lie in those intervals. Thus the actual per-pole
homogeneous residual R encloses the theoretical numerator mode, including
knot-insertion rounding rather than trusting the computed coefficients.
Its max coefficient L1 norm bounds the Euclidean residual. Whole movement
≤ (|A'|M||n||+R)/min W; norm and arithmetic bounds use outward rounding.
It is a conservative bound on actual output, not just samples, with
outward rounding. Reject unsafe denominator, overbudget, and
incompatible numerator pattern rather than replacing the edit.

## Whole-profile projected regularity

For orientation at the original destination center, choose finite
tangent vectors e,f; projected rational Jacobian is determinant of
the actual two directional derivatives onto e,f. For exact stored
binary64 input and chosen frame, interval arithmetic with outward
rounding bounds homogeneous projected coordinate controls and their
native B-spline derivative controls. Using the convex-hull property
of nonnegative B-spline basis, bound W,Qx,Qy and their partials over
the entire native rectangle. The numerator derivatives are
W*Q_u - Q*W_u and W*Q_v - Q*W_v; interval determinant must have a
strictly positive lower bound. Since W is normalized to <=1, division
by W^4 cannot reduce a positive lower bound. This proof is sufficient
for local projected rank, conservative, and not global injectivity.
No preexisting normal-certification budget or threshold is changed.
Poorly conditioned/strongly varying charts can be refused despite
possible geometric feasibility.

No arbitrary rational feature discovery, arbitrary-degree automatic
elevation, orientation inference, hidden network topology, product-level
design language or emotional inference. No X3 gate or score credit.

## Native evidence (Rust 1.101.0)

Baseline red observed: missing rational Genome API, not a silent stub.
Two new and four retained native Genome tests passed after the
independent scalar interval refinement and distinct denominator fixture.

- Independently edited original degree-eight rational convex surface;
  donor and shaped donor separately refined at U=.27/.71 and V=.4.
  Destination is a genuinely different saddle with different rational
  denominator, U native split1.1 and V native splits3.2/4.9, subsequently
  rotated and translated in 3D. Both have six actual native knot cells.
- Normalized signed center amplitude yields actual .09914933641981 mm
  world movement. 441 independent analytic position stations (including
  boundary, evaluated against the original denominator polynomial)
  agree within5.648e-15 mm in the transferred direction; unchanged
  orthogonal coordinates agree within1e-11 mm. 80 unique perimeter
  samples complete native derivatives through order3 max discrepancy0.
  Original destination poles needed for all perimeter jets unchanged.
- Whole chart outward-rounded projected Jacobian lower .483468427;
  actual homogeneous residual L1 enclosure2.039e-15 mm,
  whole movement upper .1066933076691 mm. Original axes and weight
  vector unchanged; measured actual curvature descriptor changes.
- Overbudget, interior hardpoint, non-mode donor edit, tangential edit,
  folded destination, insufficient interior continuity and nonadmitted
  weighting refuse. Borrowed source preserved. Previous four
  polynomial/signature tests remain unchanged and pass.
