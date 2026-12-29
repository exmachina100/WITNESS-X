# Native unequal-radius orthogonal cylinder intersection

X0.4 G16 extension beyond the centered equal-radius orthogonal case.
Two independently built original rational cylinders are the inputs:
a world-Z cylinder of radius r and an actual proper-rigid-placed
world-X cylinder of radius R. This distinct admission requires
0<r<R, both original axes through the shared origin, and original
axial extents strictly covering the entire curve with more than the
requested distance tolerance of cap clearance. Unequal radii are an
intrinsic geometry change, not a translated or planar equal-radius
fixture. The opposite radius ordering, offsets, general oblique/skew
axes, clipping or cap-contact cases explicitly refuse.

The exact analytical profiles satisfy x²+y²=r² and y²+z²=R², hence
z=±sqrt(R²-y²) over the entire smaller original radial circle.
The two branches are generally nonrational, nonplanar, disconnected,
closed and transverse. This implementation does not claim an exact
rational representation. Each returned native paired cubic UV curve
approximates the true profile **on the original rational source
surfaces**, with conservative whole-interval distance bounds to the
true analytical intersection.

## Source chart construction and coverage

For each original smaller source-Z face quarter, evaluate the actual
original surface's radial x,y and original first derivatives at the
current original t-interval endpoints. Derive z and dz/dt from the
analytic unequal-radius relation, and map into the original
source-Z axial chart. The properly rotated world-X source's original
local radial coordinates are (-z,y), local axial coordinate x.
Choose the actual original quarter face (depending on sign z and
sign y), then use the original rational quarter law
u=2d/(R+c+d), with c,d the radial coordinates in that quarter frame,
and its analytic derivative. This gives the paired per-original-face
native endpoint positions and derivatives.

Construct cubic Hermite UV Bezier paths, retaining the original
quarter parameter interval. Reject/control-bound split if a chart
control hull leaves its original domain. On source-Z, the radial
native u control coordinates must be strictly monotone and span the
interval; the original axial affine coordinate control hull must be
on the requested nonzero sign side. The adaptive dyadic partition
covers each original quarter from 0 to 1 without gaps. Every
mathematical profile point is represented by some actual radial
u on these monotone source-Z paths; no fitted replacement of the
original rational surface or source chart. The original world-X
chart IDs and original source seam transitions are preserved.
At 0/1 cardinal source seams, source endpoints are independently
evaluated and closure and piece joins measured without snapping.

## Independent exact-profile bound from whole native pair evidence

For an accepted actual paired source gap e (entire-interval
positive-denominator Bernstein bound with the existing explicit
floating margin), the source-Z lift p lies exactly on its native
smaller radial cylinder in real arithmetic. The source-X lift q
lies on the original larger circular cylinder. Its distance to p
is bounded by e, hence projection into the YZ plane gives

|sqrt(p_y²+p_z²) - R| <= e.

With z_true on the same sign branch at the **same original radial
chart coordinate** as p, this yields

|p_z²-z_true²| <= e(2R+e),
|p_z-z_true| <= e(2R+e)/sqrt(R²-r²).

The implementation conservatively computes a lower bound on
sqrt(R²-r²) and outward-rounds each scalar bound operation. Thus
source-Z lift distance to the exact profile is bounded over the
entire interval, and the source-X lift distance to the same exact
profile is at most this bound plus e. Because the original
source-Z radial coordinate traverses every point of each whole
quarter, both source-side approximations cover the complete true
profile within their respective bounds. This independent analytical
relation is separate from the existing source-pair validator; sample
tests alone are not used for admission.

A tighter internal original-pair discrepancy budget is allocated so
**both** source profile bounds meet the unchanged externally requested
distance tolerance. Adaptive subdivision only accepts a segment after
the original source-pair certificate and both independent true-profile
bounds pass. Depth 12 / 4096 segments per branch are bounded; typed
failure retains the rejected interval and last failed geometric
certificate or chart hull. Near the equal-radius tangent junction,
the lower separation half-gap must exceed eight requested tolerances;
otherwise explicitly refuse, preserving the original equal-radius
separate tangent-node profile. The analytical transverse-normal sine
lower bound is sqrt(1-(r/R)²), conservatively rounded downward.
The two accepted approximate branches are separated in world Z by
at least twice the directed lower difference of the exact half-gap
and requested tolerance, so there is no hidden connectivity.

This is a bounded analytical-profile extension using the existing
native source-lift validator's documented Bernstein/outward margin,
not an interval theorem for all underlying floating surface
evaluation. No generic unequal-radius intersection, nonorthogonal
axes, arbitrary NURBS intersection, trimming, solid Boolean, or
competitive score claim.

## Actual native acceptance, Rust 1.101.0 (2026-12-30)

Test-first missing-entry-point E0432 was observed (a fixture float
annotation was also corrected). Final 2/2 new focused tests and all
10 prior parallel/XY and equal-radius orthogonal native intersection
tests passed; strict all-target Clippy, rustfmt and diff checks green.

Three actual original center-crossing pairs with r,R = (1,2),
(1.5,2.5), (1.75,2) mm, differing strictly enclosing source height
intervals, and both signs: six nonplanar, separated native branches
with 1,622 accepted adaptive paired cubic chart segments. Four
actual cardinal points per branch independently confirmed
noncoplanarity. Original chart endpoint ownership, monotonic radial
source coverage of all four native quarters, and no interval gaps
were checked. All original source endpoint joins measured exactly
zero gap (reported directed upper bound is the minimum positive
binary64 subnormal); minimum independently measured signed-height
branch separation was 1.936491673103708 mm. Original source inputs
unchanged after success and failure.

53,526 independent original source, paired and analytical profile
evaluations at nontrivial interior stations:
* Original paired source max measured distance:
  2.5224549420773408e-8 mm.
* Source-Z max measured distance to true analytical profile:
  2.1375784697852396e-8 mm; source-X:
  2.52036905840694e-8 mm.
* Entire original paired lift bound max:
  2.958331595470873e-8 mm, with original margin.
* Entire independent true-profile distance bound max:
  9.872332901305544e-8 mm, below unchanged 1e-7 mm.
* Original cylinder radial deviation max:
  8.881784197001252e-16 mm; independently measured original normal
  sine difference from analytical value:
  6.147006126333565e-9.

Equal and reverse radius order, noncentered source, axial clipping
and exact cap contact, near-tangent half-gap below the admission
floor, nonfinite tolerance and unattainably tight whole-profile
target all explicitly refused. No changed thresholds or benchmark
credit; exact integration CI remains a separate gate.
