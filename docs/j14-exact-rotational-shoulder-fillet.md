# G24 / J14 — exact native closed rotational shoulder fillet

## Scope and mathematical construction

Distinct next bounded curved-curve face family: actual previously certified
capped revolution of exactly two original positive-radius, axial-monotone
piecewise **linear** meridian spans. A circular internal sharp ring joins two
original cylinder/cone or cone/cone supports. This is not a planar cap rim,
an approximate unequal-cylinder saddle, an arbitrary generated spline, or
the earlier straight varying-radius rolling envelope.

Let the original meridian points be A=(r0,z0), P=(r1,z1), B=(r2,z2) with
z0<z1<z2 and radii positive. Each side has unit outward normal
n_i=(Δz_i,−Δr_i)/|(Δr_i,Δz_i)| in radial–axial coordinates. Convex material
is the intersection of the two original inward halfplanes: slopes decrease,
so det(n0,n1)>0. Strictly positive nondegenerate turn is required; coincident
or concave and nearly opposite normals refuse.

For constant rolling sphere radius ρ>0, the unique inside offset intersection
is C=P−ρ(n0+n1)/(1+n0·n1), since n_i·(C−P)=−ρ. The exact source contact
points are L=C+ρn0 and H=C+ρn1, each lying in its original straight meridian.
Their axial coordinates must lie strictly inside their respective native
source spans with positive clearance to the original caps and sharp joint;
the center orbit radius is strictly larger than ρ. This is a sufficient
nonoverlap profile, not an unrestricted fillet.

At every native angular station the sphere center follows the rotation of C
about the original axis. Its velocity is circumferential, orthogonal to the
meridian section. The characteristic circle from C+ρn0 to C+ρn1 therefore is
the exact constant-radius moving-sphere envelope, tangent to both original
curved supports. Tangent lines intersect at P, so the meridian is a rational
quadratic Bezier with control points [L,P,H] and weights
[1,sqrt((1+n0·n1)/2),1]. Tensor with the actual original rational angular
basis/weights yields four degree2×2 original-gauge rolling patches. No
interpolation, fitted samples or approximation.

For actual stored binary64 control nets, each exact angular quadrant has
opposite monotone signed radial-coordinate control polygons, positive
weights, exactly factored angular×meridian weights, and constant axial
coordinate per row. Strictly increasing axial control rows and positive
rational meridian weights make z(v) strictly increasing and independent of
u; at fixed v the angular quadrant is injective and its interior is disjoint
from the other quadrants. Thus positive radius and disjoint retained axial
intervals give the bounded embedded rotational solid. Recheck actually
stored angular directions, product weights and row order explicitly; use
the existing whole projected-normal coefficient guard as an additional
sufficient local-rank proof. Both original support halfplanes contain the
rolling arc since the center is at signed distance -ρ and its circle radius
is ρ. Independent world samples replay the actual native rolling radius,
envelope, normal and original support halfplane constraints. Sampling
supplements the exact construction and whole-seam/regularity checks; no
claim of general global injectivity.

## Original source ownership and sewing

The caller provides the existing actual certified ProfileRevolveResult,
original ProfileRevolveSpec and exactly its four selected internal circular
rim edge identities (in any order). Its original degree-one two-span meridian
and actual immutable shell are reconstructed and checked for exact same
source faces, supports, trim identity, orientation and source provenance.
Modified public profile metadata cannot authorize a different original shell.

The actual original 8 curved side supports and both caps remain exact. The
old lower-side axial trim ends at L on its original native domain; upper
side begins at H. Four original caps ring identities and corresponding
vertices per cap remain exact. Original 8 side generator IDs remain, with
new contact endpoints. Original internal sharp ring edges/vertices 5–8 are
retired; 8 new circular contact edges/vertices and four new rolling generator
edges use deterministic IDs. Four new blend faces 11–14. Final exact
topology target 14F28E16V genus0 Euler2. No proximity welding. Existing native
closed region sewing independently validates manifold links, orientation,
all original paired pcurves and complete lift bounds at unchanged 1e-7 mm.
Original source curved charts on both sides and angular rolling seams
independently evaluate actual paired G1 normal angle at 17 stations with
existing normal tolerance or stricter 1e-6 degree target.

The mathematical law is exact in real arithmetic; numerical stored controls
must pass native geometric residual gates. Original benchmark thresholds,
native STEP/Boolean contracts, general unequal-cylinder saddle scope and
production pins unchanged.

## Independent analytic mass and real provider

The retained original lower and upper meridian intervals are exact
frustum/cylinder pieces. For theta_i=atan2(n_i,z,n_i,r), the band is
r(θ)=C_r+ρ cosθ, z(θ)=C_z+ρ sinθ. Its volume is π∫r²dz and primitive
πρ[C_r² sinθ+C_rρ(θ+sinθ cosθ)+ρ²(sinθ−sin³θ/3)]. Its area is
2πρ[C_r(θ1−θ0)+ρ(sinθ1−sinθ0)]. Add both original retained frustum volumes,
lateral areas and unchanged caps. Existing native measurement evaluates the
actual final shell and must agree with analytic targets under the existing
solid fillet relative 1e-7 gate. Independent test computes physical integrals
with Simpson quadrature and center from scalar offset-line equations
(absolute V1e-5 mm³/A1e-4 mm²), not the native mass method.

Actual provider probe on **genuine** OCCT planar original meridian wire,
full revolution and explicitly selected original inner circular shoulder
edge confirms valid single solid for each case (before native verification):
- World cylinder→cone [6,0],[6,8],[3,14], radius0.5.
  Independent analytic integral V1300.5794292344772 and A632.4683198290121;
  OCCT actual V1300.5794300402213/A632.4683200488158, absolute gaps
  8.05744e-7 mm³/2.19804e-7 mm².
- Mirrored convex cone→cylinder with permuted translated frame,
  [3,0],[6,6],[6,14], radius0.5. Same analytic V/A by mirror, OCCT actual
  V1300.5794300402185/A632.4683200488145.
- Cone→cone [4,0],[7,6],[5,14], radius0.6, odd axis permutation and translation.
  Independent analytic V1497.2464253144824/A670.6431987672441,
  OCCT actual V1497.2464273102628/A670.6431992280676; absolute gaps
  1.99578e-6 mm³/4.60824e-7 mm².

Actual native test/whole seam/independent original native landmarks and
strict pinned Rust gates are pending. This is scoped source-stage design
and real provider feasibility, not native success or arbitrary radii parity.

## Supplemental local exact-module verification (not integrated crate gate)

Pinned Rust1.101 metadata red against cached actual base tree83f370c4
(add3ab0) reported unresolved new API as intended. The exact new source
module and exact native integration test were then compiled in an isolated
lightweight harness against the previously verified base release library
with the same small native vector arithmetic helpers. Both tests passed:
three actual source/closed-output constructions and all adversaries. This
supplements source development while the shared full-build slot is occupied;
it is not a substitute for actual integrated pinned native crate tests.

| Case | Actual native module V mm³ | A mm² | Whole seam mm |
|---|---:|---:|---:|
| cylinder-cone | 1300.5794292339021 | 632.4683198287707 | 6.51925839e-9 |
| mirror translated/permuted | 1300.5794292340979 | 632.4683198287707 | 1.67638071e-8 |
| cone-cone odd axis permutation | 1497.2464253139276 | 670.6431987669779 | 5.12227497e-9 |

Worst actual module radius error 2.24265e-14 mm, envelope residual
1.67782e-14 mm, normal sine 8.31779e-14, original curved source contact
1.32930e-14 mm. Actual closed output14F28E16V genus0 Euler2 all three.
Original curved source supports and caps, protected edge IDs and source
metadata checked. Wrong selected ring, duplicate selection, invalid
radius, interference, concave/tangent joint, nonlinear source and mutated
original profile all refuse.

## Actual provider default RED; separate explicit approximation lane

The actual default-parameter OCCT selected shoulder fillets are valid
solids on the same geometry with volume and area under original absolute
mass targets, but the actual 64 native boundary landmarks per case have
distances above the unchanged prospective 1e-6 mm target:

| Case | Default volume gap mm³ | Area gap mm² | Boundary max mm |
|---|---:|---:|---:|
| cylinder-cone | 8.06319122e-7 | 2.20045081e-7 | 7.04448205e-6 |
| mirror | 8.06120624e-7 | 2.20043717e-7 | 7.04448067e-6 |
| cone-cone | 1.99633519e-6 | 4.61089712e-7 | 8.17595750e-6 |

Default prospective raw comparator remains explicitly RED and the default
script returns exit1. No default/provider parity or benchmark change.
Separate owner-approved numerical provider comparison uses
BRepFilletAPI_MakeFillet.SetParams(Tang,Tesp,T2d,TApp3d,TolApp2d,Fleche)
= (1e-8,1e-8,1e-8,1e-8,1e-8,1e-6), same actual original revolved source,
selected circular shoulder and radius; this is explicit tighter provider
approximation, not a changed geometry or native tolerance. All three real
valid OCCT outputs satisfy the same prospective absolute targets:

| Case | Tight volume gap mm³ | Area gap mm² | Boundary max mm |
|---|---:|---:|---:|
| cylinder-cone | 8.92441676e-10 | 3.28213901e-10 | 5.98182153e-10 |
| mirror | 6.96900315e-10 | 3.28327587e-10 | 5.98183793e-10 |
| cone-cone | 1.34195943e-9 | 4.48153514e-10 | 6.94258821e-10 |

This distinguishes actual provider approximation parameters from exact
native mathematical rolling law. The separate --tight script always
retains/reports all default raw values before the explicit tight outputs.
No replacement of any frozen benchmark comparator, no native acceptance
relaxation. Final integrated crate tests/strict checks pending.

Supplemental actual projected-normal coefficient minimum across all cases
0.10498642422461510, mesh-free original curved-contact/rolling-angular
G1 angle max3.583835640030872e-12 degree. Final supplemental test rerun
after explicit finite ordered-angle guard and additional corrupted
face-source provenance negative passed2/2; lightweight exact-module
Clippy test metadata strict passed. Full integrated crate remains pending.

## Final actual integrated native verification

Pinned Rust1.101 actual integrated crate native **18/18**: the new two
tests (three actual closed curved shoulder solids and typed adversaries)
and 16 retained tests across seven original revolve/frustum/rim/box/linear
rolling targets. Actual output numerical records are bitwise identical to
the supplemental exact-module harness (three V/A pairs, all original 192
station-identified boundary landmarks, radius/envelope/contact metrics,
whole seams and G1). Fresh actual provider comparison on the integrated
native output gives the same default raw RED at all three shoulders and
same explicit tighter-provider3/3 pass; the default command exit1 remains
verified separately. The dedicated release workflow preserves this raw
diagnostic and prospective1e-6 target, reports the distinct explicit
provider settings, and retains the original native regression workloads.

Full actual pinned Rust1.101 rustfmt and all-target Clippy -D warnings
passed. This is exact local source verification, not published or integrated
CI approval.
