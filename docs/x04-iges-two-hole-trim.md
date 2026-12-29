# G40 continuation — actual original C16 two-hole IGES trimmed faces

Extend native documented IGES 5.3 exchange with types 102 (composite
curve), 142 (curve on parametric surface) and 144 (trimmed parametric
surface), preserving the previous type126/128 API. This is a distinct
bounded native exchange profile, not an assertion of general trim or
IGES B-rep conformance.

The input is the actual original native C16 partition: two original
unit-weight quartic graph supports, separate native affine-XY domains,
two exact disjoint rational circle loops per support. Export exactly
two original complementary regions (the native exterior geometry
with two real holes per support), not the retained disks and not bare
supports. Type144 selects the original native natural rectangular outer
domain (N1=0, PTO=0); both inner boundaries explicitly reference type142
created by intersection, each with two type102 curves. Original
two-dimensional UV arcs use IGES parameter-space status and exact
rational degree-two poles, weights and native domain; original direction
is reversed consistently for the inner wire. Both type142 model and
parameter forms are present and equally preferred. Every model XYZ
arc is the original homogeneous Bernstein composition of the native
quartic surface with original rational UV, degree 16. This is a
restricted serialized trim representation, not general native Axis
degree-16 admission. Entire cross-multiplied homogeneous coefficient
deviation is bounded; separate original off-grid source evaluations
check the actual emitted homogeneous curve. Tolerance 1e-8 mm.

The strict new native importer reads actual linked support roots via
shared fixed-record parser, independently rebuilds C16 original
circle and complementary region geometry, and requires exact numeric
coefficient, status, reference and ordering equivalence for the entire
document. The profile intentionally requires the original C16 analytic
spec for independent proof, rather than guessing arbitrary external
parameter contours. Existing geometry-only API cannot return a bare
support when presented with the trimmed document. No hidden root,
unlinked model or changed original curve accepted.

Independent pinned OCCT checks actual IGES entity/root transfer, valid
trimmed face, two real inner wires per original support, actual paired
3D edge and UV pcurve geometry, original source charts and interior,
exterior and hole-center classifications. If any external transfer or
comparison fails, report the measured refusal/gap, not a parity claim.
No benchmark criteria changed and no readback counted as matched
modeling operation. Source format: USPRO IGES5.3 sections 4.4, 4.32, 4.34.

Source checkpoint evidence pending actual release and independent gates.
