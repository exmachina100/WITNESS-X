# Nonconstant directional displacement and clipped offset shell

`build_variable_clipped_offset_shell` extends the exact B17 pentagonal
trimmed offset solid to a true varying signed directional thickness field on
its existing separable quadratic unit world/native XY graph profile. The
field is `h(u,v)=sum a_i B_i²(u)+sum b_j B_j²(v)`. The nine actual signed
displacement coefficients are formed by exact binary64 error-free operations
and added to original Z poles; native axes, XY and weights stay unchanged.
Each coefficient must have the same strict sign, and at least one must differ.
The signed field may be nonconstant positive or negative. Zero, mixed signs,
constant fields (use uniform B17), inexact arithmetic and unsupported
original side/graph profiles refuse. This is a directional displacement,
**not** a true curved normal offset.

The existing B17 analytic seam/regular original-side trace and whole-interval
native sewing pipeline is shared rather than duplicated. Both actual cap
supports, four generated original slab wall supports (two shortened by
native rectangular trims), and the unchanged original diagonal cut-side
surface form a genuine 7-face / 15-edge / 10-vertex genus-zero shell. The
original cut-side lower/upper exact paired UV seams encode the variable
physical height difference, independently traced on both actual sources.
Strict positive graph separation and the exact convex pentagonal projection
prove embedding and nonintersecting walls separately from sewing.

Volume does not assume constant thickness. Decompose the retained pentagon
into rectangles `[0,c]×[0,1]` and `[c,1]×[0,c]`, and triangle with vertices
`(c,c),(1,c),(c,1)`. The rectangles integrate the nine positive thickness
Bernstein coefficients using exact degree-two blossom restriction and
outward-rounded positive basis weights. Separability gives the triangle
integral `∫_c^1 (1-u) h(u,u) du`, whose exact restricted diagonal Bernstein
coefficients have positive integration weights `(1/4,1/6,1/12)*(1-c)²`.
No subtraction of uncertain removed volume is performed. The result gives
positive conservative thickness and outward volume bounds; no arbitrary
curved B-rep or global normal offset claim.

## Measured native evidence

Pinned Rust 1.101.0, actual separable nonplanar original supports with
`|h|=0.125+0.0625u+0.0625u²+0.125v²`:

- Positive field, cut=0.5: independently integrated rational volume
  `553/3072` mm³, bounded by `[0.18001302083333295, 0.1800130208333338]`.
  145 physical original/displaced off-grid observations, maximum absolute
  field residual `1.110223e-16` mm, original cut-side variable thickness
  residual `1.110223e-16` mm.
- Negative field, cut=0.75: independently integrated rational volume
  `10229/49152` mm³, bounded by `[0.20810953776041616, 0.2081095377604172]`.
  160 physical observations, displacement residual `8.326673e-17` mm,
  original cut-side variable thickness residual `5.551115e-17` mm.
- Both: conservative thickness bounds `[0.125,0.375]` mm, actual variation
  greater than 0.1 mm across off-grid retained points, actual 7F/15E/10V,
  Euler 2/genus 0, maximum native whole-interval seam bound `1.474e-10` mm
  (target `1e-6` mm), max independently traced UV correspondence gap
  `2.221e-16`. All actual graph/side source identities remain unchanged.
- Mixed/zero sign proof, constant field and wrong original side refuse.
