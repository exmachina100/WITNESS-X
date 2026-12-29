# Spatial curved-outline closure (S06 candidate)

This native Rust increment accepts a single clamped closed rational curve,
or an ordered set of exactly meeting positive-weight rational curves, with a
strictly radially admissible projection onto a caller-specified orthonormal
plane frame. The caller supplies an interior center in frame UV (millimetres)
and an inner radius factor between zero and one. Both loop orientations are
admitted; each original source curve retains its native parameter and source
index. Degree <= 6, at most 64 native output arcs and bounded bisection depth
are explicit work limits. A valid loop outside these admission conditions can
be refused.

## Mathematical construction

Let a source arc be C(u) = (x(u), y(u), z(u)) in the plane frame, center
c = (cx, cy), inner scale a and transverse parameter v in [0,1]. Construct
the exact rational strip
`P_xy(u,v) = c + (1-(1-a)*v)*(C_xy(u)-c)`,
`P_z(u,v) = (1-v)^3*C_z(u)`.
The (native source degree, 3) tensor-product weights are repeated across
the four transverse Bernstein rows. The first control row is the actual
source arc rather than a fit. Native homogeneous subdivision preserves its
geometry. The last three rows are planar; first and second transverse
normal-height derivatives vanish at the central plane. The latter is an
exact trimmed native plane with homothetic rational pcurves at scale a.
No radial patch collapses its U coordinate to an apex.

The existing radial UV domain admission requires control-pole rays to be
strictly angularly ordered, each sector narrower than pi, and one complete
winding. It rejects unresolved/self-crossing projections. The positive,
strictly monotone transverse radial scale then separates the outer ring's
sectors and cap in real arithmetic. Each strip also passes the existing
conservative projected-normal certificate; insufficient bounds trigger
exact Bezier subdivision, not a sampled fit. Center-to-ring G2 is independent
of neighboring input faces; adjacent ring patches share their entire spoke
position but may exhibit creases where source arcs kink. This is not a
general variational N-sided solver or an arbitrary free-form hole guarantee.

## Evidence and refusal

Expected missing-API E0432 observed test-first. The focused native tests
exercise 40 nonplanar rational ellipses with variable size/height,
nonuniform parameter spans, both traversal directions, two plane frames;
separate original curved edges with different native domains and off-center
cap; and open, crossing, outside-center and invalid-scale refusals. They
compare native original boundary at each strip, ring spoke and mapped cap
arc. Every successful return checks 33 stations per ring patch for source
position gap <= 1e-8 mm, internal position gap <= 1e-8 mm, cap normal angle
<= 0.1 degrees and cap shape-operator gap <= 1e-7. The analytical boundary
identity and projected-normal guard are separate from those sampled audits.

The structured SpatialFillError reports an open-loop endpoint gap, the
source arc/native interval/depth for unresolved regularity, and actual
boundary/internal geometric residuals when the audit fails. No failed
candidate geometry is returned. Projection refusal is conservative; it
doesn't imply that no surface could satisfy a more general solver.

Release example `wx_k100_spatial_closed`, BOUNDARY-SP001, constructs and
checks forty spatial loops per trial with three warmups and ten trials.
Cross-platform and integrated release CI remain mandatory. This increment
does not establish guide-curve, arbitrary trimmed-neighbor, Class-A or
commercial-kernel parity.
