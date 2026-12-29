# G37 — bounded original native rational curve tools

Three actual native Rust curve operations on original input curves, not
arbitrary fitted curves or commercial completeness claims.

## Exact true circular normal offset

`offset_native_circular_curve` admits actual exact 1–4 native rational
quarter-circle spans starting at positive first radial axis, signed
traversal in a declared planar gauge. Original source poles, normalized
alternating dyadic weights and actual original native knot spans are
verified. Signed outward radial normal offset replaces original radius
r by r+d>0, with exact original control shifts and unchanged weights/
native axes. Complete 4-span original circle retains its exact closed
endpoint and native span family. Positive angular speed proves regular
curve and strict arc injectivity modulo complete-circle closure. No
general arbitrary NURBS offset or near-circle fitting.

Actual tests original full 4-native-quadrant radius3 with +0.75 offset,
partial reversed native quadrant with −0.5. 108+27 independent original
normal position comparisons, worst residual 1.221245e-15 mm;
independent original tangent cross residual ≤4.024558e-16.
Original weights/axis and full-circle closure preserved. Radius collapse
typed refusal.

## Exact original orthogonal line fillet

`fillet_native_orthogonal_lines` takes two actual original native
degree-one polynomial line segments meeting at first end/second start,
with exact mutually orthogonal world-axis directions. Positive radius
strictly below both available lengths. Exact native parameter cuts
are derived from requested physical setback and original native spans,
and source retained curves preserve those native domains and actual
affine source geometry. Genuine rational quadratic quarter-circle from
the setback endpoints, tangent intersection at original source corner,
dyadic weights [1/2,1/2,1], original source joins G1. Nonorthogonal,
noncoincident, collapse/oversize or inexact cuts refuse.

Actual source first segment native domain [-2,6], second [3,11],
radius1. Derived original cuts [4,4], two retained native intervals
[-2,4] and [4,11]. Independent 31 circle radius positions max
1.110223e-16 mm, measured original source join and tangent gaps both
exact 0. Excessive radius refused.

## Original curve–line transverse intersection

`intersect_native_rational_curve_line` uses the actual original
single-cell positive-weight rational curve (degree 1–6) and actual
original polynomial line segment in common planar world-axis gauge.
Exact projection to original native UV rational curve preserves source
axes/weights. Existing homogeneous root isolation returns actual source
curve parameter and segment fraction, mapped to the original line's
native parameter domain; independent original 3D source evaluations
must match through the requested gap gate and be transverse. Tangent,
coincident, unresolved or incompatible source profiles explicitly refuse.
Not a general curve/curve intersection solver.

Actual original native quarter circle and line y=1.5, source radius3:
independent analytic expected hit agrees with original curve parameter
−1.660254037844 and line parameter 5.897114317030. Actual original
source lift discrepancy exactly 0 mm, transverse angle 60 degrees.
Original tangent vertical line at circular endpoint refused.

Native focused three tests pass; bounded input scope and acceptance
separate from existing benchmark score and real app acceptance.
