# C25 — bounded exact native spherical corner junction

Actual seven-face trimmed surface assembly: three immutable original
orthogonal affine planar faces, three compatible exact constant-radius
cylindrical edge strips, and one native regular rational spherical octant.
This is a bounded orthogonal common-radius corner, not general
variable-radius/corner network, G2, or watertight solid. Original
degree-(1,1) physical-coordinate rectangles must share one origin and
consistent lengths; signed world axes are checked against actual native
controls. Each edge length exceeds the common positive radius.

## Exact support and regularity

In local coordinates centered at (r,r,r), normalized cap chart
u=U/15, v=V/15 and W=1+u²+v²:
X/r=(W−2u)/W, Y/r=(W−2v)/W, Z/r=2(u²+v²)/W.
Native tensor-product rational surface is degree-(4,2). Homogeneous
polynomial is multiplied by Q(u)=3+(7/2)u−6u², strictly positive (≥1/2),
which cancels exactly and provides a dyadic Bernstein weight gauge,
max 8 and min 1 before normalization. Independent integer power-to-
Bernstein reconstruction verifies all 15 weights and 45 numerator ratios.
Every radius×ratio, translation and normalized weight is checked exact.
Nonrepresentable actual coordinates refuse rather than fit. Examples use
482205/65536 and half that radius, both exact binary rational values
with all required odd factors.

Full cap support [0,15]² has conformal area Jacobian (2r/(15W))², W≤3,
and is injective. The retained octant is U²+V²≤225 in the positive
quadrant. Quarter-circle edge strips have physical axial gauge from r
to actual original edge extent, complete area Jacobian ≥r. Conservative
down-rounded lower bounds r²/(4·225) and r/2. Coordinate sectors have
disjoint interiors: cap all coordinates<r; edge one axis>r and other two
<r; original retained plane normal coordinate zero and other two≥r.
They meet only at declared seams/vertices.

## Native trim and G1 correspondence

Original retained rectangular UV regions use unchanged native supports.
Cap meridians match two cylinders' native t; equator matches third
cylinder's t at its fixed axial boundary. The initial single quarter-disk
UV arc failed the existing adjacent hull separation proof. No validator
loosened. Split quarter circle at (12,9) in native [0,15]²:
- (0,15)→(12,9), tangent control (7.5,15), weights [5/16,1/2,1],
  paired to exact cylinder rational linear t subpath [0,1/2] weights [5/8,1].
- (12,9)→(15,0), tangent control (15,5), weights [5/8,3/4,1],
  paired to cylinder linear t subpath [1/2,1].

All actual native trim poles and weights dyadic. Returned ring orientations
and subinterval metadata refer to ten actual paired segments covering nine
geometric seams: six original plane-to-cylinder and three cylinder-to-sphere,
all exactly G1. Nonzero shape-operator jump 1/r is independently measured;
not falsely classified G2.

Existing whole-interval paired verifier accepts the explicitly requested
1e-4 mm position tolerance. A tighter caller target 1e-6 mm is correctly
refused: conservative composition floating guard produces bound
2.25792e-5 mm even though actual seam sample gap is order 1e-15 mm. No
tolerance relaxation inside operation, sampled-only substitution or guard
bypass.

## Actual observed native results

`cargo test --test native_spherical_corner -- --nocapture` locally passed 2/2
after exact split and explicit fixture tolerance. Two signed/permuted cases:

| Radius mm | Independent cap positions | Max cap radius gap mm | Independent seam pairs | Max seam gap mm | Max normal angle deg | Max shape gap error vs 1/r (/mm) | Whole paired bound mm |
|---|---:|---:|---:|---:|---:|---:|---:|
| 7.3578643798828125 | 258 | 2.664535e-15 | 290 | 7.337558e-15 | 1.933695e-13 | 1.396105e-14 | 2.257920e-5 |
| 3.6789321899414063 | 258 | 1.332268e-15 | 290 | 3.587240e-15 | 9.773034e-14 | 1.620926e-14 | 1.672533e-5 |

516 independent cap positions and 580 seam pairs. Each profile additionally
includes 169 full-square cap stations including regular stereographic origin
and 351 actual cylinder radius/regularity stations. Cap lower bound
0.06015352/0.01503838, observed min 0.1069396/0.02673490; edge lower bound
3.678932/1.839466, observed min 7.357864/3.678932 mm²/native UV.
Full-cap radius error ≤3.552714e-15 mm, cylinders ≤2.664535e-15 mm.
Actual retained source identities, ring indices and exact split subinterval
correspondence verified. Zero radius, overlap, noncoincident source origin,
incompatible extents, nonrepresentable radius and tighter whole-lift target
are explicitly refused.
