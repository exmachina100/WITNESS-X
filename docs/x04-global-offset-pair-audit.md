# Bounded native constant-normal offset embedding audit

## Contract

The new opt-in `differential::offset_health::audit_surface_offset_global`
first requires the existing outward local focal/regularity certificate
over its complete native parameter rectangle. It then tests injectivity
of the **true** normal-offset field $F(u,v)=S(u,v)+d N(u,v)$, using
original positive-weight rational B-spline geometry. It does not fit or
replace the original surface and mutates nothing.

The result is not a sewn solid or a global certificate for a piecewise
bilinear refit. The latter may introduce its own intersections and needs
its own proof. A positive result over the rectangle implies the same for
a subset trimmed into it, but the audit does not classify arbitrary trim
loops or attempt to certify disconnected trim domains independently.
Nominal interior C0 knots are conservatively refused, even where a
particular parameterization might have continuous geometric normals.
Periodic seams are not identified: distinct native parameter values are
distinct for this rectangle audit. Degree, box/depth and local focal
limits remain the original bounded profile.

## Proof of terminal pairs

The starting unordered pair is $R\times R$. A diagonal pair splits
into $A\times A,A\times B,B\times B$; a distinct pair splits one
component into two. This is coverage of every unordered parameter pair
by induction, including same-cell and neighboring-cell pairs. There is
no index-distance or adjacency exemption.

A terminal pair is safe if either:

1. Componentwise outward interval images of the original true offset
   occupy strictly disjoint world intervals on any coordinate axis.
   When the interval normal is too broad, the unit-normal coordinate
   enclosure ([-1,1]) is conservative.
2. Choose a fixed real linear projector $P:\mathbb R^3\to\mathbb R^2$
   using the approximate dual tangents at the center of the convex
   parameter hull. Its numerical construction need not be exact: it
   is simply stored as fixed floating-point coefficients. Outward
   interval evaluations of the original offset derivative over every
   one-sided subcell bound $D(PF)$. A strictly positive Gershgorin
   lower bound for its symmetric part implies
   $(PF(p)-PF(q))\cdot(p-q)>0$ for distinct (p,q) by integration
   along their straight parameter line. Because admitted source knots
   are nominally at least C1 and local rank is certified, the offset
   field is continuous and piecewise smooth along that line. The
   derivative inequality holds on every one-sided cell. Thus the
   projection, and therefore the original true offset, is injective
   for all pairs in that hull, including shared edges and corners.

For a tighter image box, an independent interval mean-value enclosure
from the original cell center is intersected with the direct interval
image. Its residual uses enclosed original true offset first derivatives
on the entire one-sided cell. Exact stored planar-curve V extrusions
(two degree-one rows with equal corresponding weights, identical
non-extrusion coordinates, and constant distinct row coordinates along a
world axis) admit an additional exact reduction: the rational curve and
its normal are independent of V, the extrusion coordinate is affine,
and both true offset derivative columns are independent of V. Thus
derivative/normal interval arithmetic can fix V at its cell midpoint
without dropping any variation; the full affine extrusion coordinate
interval is restored for image separation. This identity is checked
from original stored coefficients and never inferred from samples.

Tangent-variation estimates only choose pair refinement order; a bounded
failed projection attempt may be abandoned in favor of pair subdivision.
Neither heuristic establishes a positive certificate.

Budget or depth exhaustion with any unresolved pair prevents success.
A bounded native station scan, and additional separated-pair centers,
can exhibit a numerical nonlocal-contact refusal witness. The exact
real gap of the stored rational inputs and distance is enclosed by
outward interval evaluation at both native parameters. Its upper bound
must be at most 1e-8 mm. This is a conservative near-contact diagnostic
rather than a proof of an exact isolated root; it does not alter any
existing acceptance criterion. Failure to find a witness is never used
as evidence of injectivity.

## Independent native fixtures

The bivariate positive fixture is the original four-cell, nonseparable
rational degree-(2,2) graph with unequal native domains, nonuniform
positive weights and both signed distances. A separate explicit
quadratic basis evaluates that original tensor, quotient derivatives and
normal, not a refitted proxy or the kernel's differential evaluator.

The analytic adversarial fixture is an original polynomial cubic/linear
surface $S(t,v)=(t^2,t(1-kt^2),v)$, $t\in[-1,1]$, $v\in[0,2]$,
(k=0.99). It is embedded: equal x requires $t'=\pm t$; for
nonzero t the y sign distinguishes the two. Its oriented normal is
$(1-3kt^2,-2t,0)/\sqrt{4t^2+(1-3kt^2)^2}$. For (a=31/32), choose
$d=(1-ka^2)\sqrt{4a^2+(1-3ka^2)^2}/2$. Then the two distinct
interior native parameters $\pm a$ have equal offset x and zero
offset y at equal v. The polynomial controls explicitly encode this
source. This is a nonlocal offset collision despite local rank/focal
checks; the numerical kernel must reject it. The wider variant k=0.6
at outward -0.02 mm and the unoffset
k=0.99 source are also tested as nonprojectable shapes:
individual pieces can use different monotonic projections while
separated pieces use disjoint image intervals. The original crossing
offset is additionally audited on a smaller containing UV rectangle
which excludes the opposite arm. This is not a trim-loop solver.

## Measured native evidence (2026-12-30)

Exact base C39 `57db4d3b9ebe0ee7e6fa977927c6a20042d678ea`, Linux x86-64,
Rust 1.101.0. Red first: actual compile refused the missing global API.

| Original fixture | Native global result | Independent same-original evidence |
|---|---|---|
| Four-cell rational graph, signed -0.3 mm | Certified; 1 terminal monotone pair | 437 explicit rational basis/quotient-normal stations; max difference 8.881784197e-15 mm |
| Same graph, signed +0.3 mm | Certified; 1 terminal monotone pair | 437 independent stations; max difference 7.956512279e-15 mm |
| Nonprojectable k=0.6 extrusion, -0.02 mm | Certified; 14 checked pairs, 3 monotone + 5 separated terminals, 57 interval boxes | 65 analytic stations, max 1.922962686e-16 mm |
| Narrow k=0.99 extrusion, zero offset | Certified; 28 checked pairs, 3 monotone + 12 separated terminals, 121 interval boxes | 65 analytic stations, max 1.570092459e-16 mm |
| Embedded k=0.99 source, signed +0.093455421730894 mm | All original local cells healthy; global nonlocal contact refused | Native UV (-0.96875,0) and (0.96875,0); independent analytic contact, outward interval gap upper 3.079780317e-15 mm |
| Same crossing-capable source restricted to [-1,-0.5] x [0.2,1.8] | Certified; 1 terminal monotone pair | Original support rectangle excludes other arm, unchanged input |

Five new native tests plus fourteen retained previous offset tests
(19/19 total, seven targets) passed, including explicit pair-depth,
pair-budget, focal and nominal C0 normal refusals. Previous exact
circular, cylindrical-wall, frustum, torus, local and refit workloads
remain unchanged. Pinned all-target Clippy -D warnings and format
checks required; full exact source cross-platform CI before promotion.

## Scope

No change to existing local offset, refit, shell, Boolean, preview,
STEP, application or benchmark APIs. No new dependencies. General
periodic quotient charts, nonlocal intersection-curve isolation,
arbitrary trimmed domain/assembly embedding and automatic repair
remain open. A failure to obtain a certificate is not a declaration
that the offset is physically invalid.
