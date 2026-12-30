# J15/J17 — native nonstationary rational G2 transition

Scope: a new immutable two-support construction, not a general fillet/corner,
trim evaluator, or solid sewing result. Base accepted C30 ebe61cb. Call
`g2_transition::bridge_rational_g2(left, right, scales, normal_direction)`.
The source edges are actual VMax of left and VMin of right, increasing
native U, identical along-edge basis (positive weights may be entirely
different), C2 internal U knots, degree <=6 along U. Source V domains
and spline bases can differ. Positive affine transverse scales are explicit
caller input, not an inferred solution.

For each U control index, form H=(wP,w) and calculate the original
endpoint transverse jet (H,H_v,H_vv) by evaluating the original V-axis
basis derivatives. If original coordinate v changes at scale s per bridge
coordinate t, the jet becomes (H,s H_v,s² H_vv). The quintic Bernstein
control rows from the left are H, H+s H_v/5,
H+2s H_v/5+s² H_vv/20; from the right the analogous inward rows have
the first derivative sign reversed. Endpoint original Euclidean poles
are copied, not refit. The homogeneous quotient recurrence gives the
same actual Euclidean derivatives up through order two under the
affine chain rule, including mixed U derivatives. This does not require
stationary denominator coefficients or proportional denominator profiles.
A single global normalization of returned positive weights preserves
rational jets mathematically, subject to binary64 roundoff.

Admit only the existing positive native weight contract and projected
normal guard on every knot cell; existing guard is conservative and
not an outward interval/global embedding proof. Actual original native
seam evaluations include every knot interval and endpoints; existing
thresholds 1e-8 mm, 0.1 deg and 1e-7 /mm maintained. Source snapshots
remain immutable. Refuse incompatible/non-C2 along basis, out-of-range
scale, nonpositive output denominators, singular or opposed projected
normal, and actual seam residual failures. A feasible geometry can
be refused conservatively; no silent downgrade. No arbitrary trims,
mixed edge orientation, corner blending, global self-intersection,
G3 or whole-solid validity claim.

Independent regression: nonuniform cubic U two spans on [-2,4],
quadratic original V [-3,-1] and [7,10], nonseparable positive rational
weights with directly tested distinct nonzero transverse denominator
slopes and different along-edge denominator profiles. Original curved
nonplanar supports remain exactly unchanged. Scales 2 and 3; bridge
is native quintic V. 402 independent original seam stations and all
actual chain-rule Cartesian jets through order 2 within 1e-10.
Observed max position 1.336885555457667e-15 mm, normal angle
4.9300200638778355e-14 deg, shape gap 1.992167015569775e-15 /mm,
existing projected normal lower bound 0.8590141342960499. Separate
negative fixture rejects bad scale, reversed direction, swapped
supports, differing knot basis and collapsed tangent rank. These are
sampled numerical residuals plus constructive exact homogeneous
coefficient identities, not claimed floating-point interval error bounds.
