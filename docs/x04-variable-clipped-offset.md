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
