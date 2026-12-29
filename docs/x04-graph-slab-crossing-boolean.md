# X0.4 exact single-section curved graph slab Boolean

`graph_slab_crossing_boolean` is a genuine bounded regularized union
and intersection of two certified positive curved graph slabs whose
upper faces have a nonparallel crossing. It returns one actual native
closed manifold shell and outward-rounded volume bounds, not a set of
unsewn surface pieces.

The two originals must have exactly the same lower support, affine
separable rectangular projection, unit weights and identical parameter
basis. A caller identifies one interior dyadic world-coordinate cut.
Both slabs are independently restricted by canonical knot insertion
and required to have zero original polynomial coefficient discrepancy
under the independent blossom certificate. On the new section all
upper graph control points must agree exactly. On every nonsection
coefficient of each child rectangle, the height signs must be strictly
ordered and opposite between the two rectangles. Positive Bernstein
bases establish the strict ordering everywhere off the section;
adjacent-to-section coefficients also prove a nonzero derivative
difference transverse to the section. Thus the upper graphs really
cross on the whole specified section, and nowhere else.

Trace the upper crossing independently using the regular #34 open
paired pcurve operation and report its residual/control hull deviation
from the exact native section. **Do not** use its numerically approximate
coefficients to infer exact enclosure. Separately construct an exact
native line pcurve pair corresponding to the algebraically proved
section and validate its lifted agreement on both original upper
supports. Reuse the canonical #35 opposite-side partition to build
their complementary native trim regions, preserving exact source
parameter correspondence.

The existing ordered graph-slab Boolean independently selects each
original upper/lower support restriction in the two positive child
cells. Exact conformal full-wall fusion removes the matching artificial
interior walls, retains original exterior geometry and validates native
paired pcurves, all edge/vertex links, orientation, connectivity and
closed genus-zero shell topology. Certified disjoint child interiors
and exact coefficient-proven min/max height selection prove the fused
volume is the actual regularized input union/intersection. The pcurve
partition and trace are separate validation/evidence, not the
mathematical enclosure proof.

Nonmatching section coefficients (even within tolerance), crossing
order that cannot be proved on both sides, nonaffine/non-dyadic
restriction, unequal lower support or basis, and failed trace,
partition, Boolean or fusion validation are refused. Difference is
explicitly unsupported because it introduces vanishing thickness
at this interface and needs a different enclosure profile. No generic
curved crossing, arbitrary solid Boolean, tolerance snapping, source
mutations or face coalescing are claimed.

## Local acceptance

Test-first E0432 confirmed the new Boolean API was absent. The
implemented `cargo test --offline --test graph_slab_crossing_boolean
-- --nocapture` passes both tests. Four true curved crossing results
cover union/intersection in both coordinate directions and different
world-axis permutations. Every output is one verified native closed
shell of 10 faces, 20 edges, 12 vertices, Euler characteristic 2 and
genus zero, with one exact artificial interior wall pair removed.
Independent affine-thickness quadrature recovers the analytic volumes
9 mm³ (union) and 7 mm³ (intersection); outward volume enclosures have
maximum width 5.684341886081e-14 mm³. Across 392 independent source
support comparisons the maximum measured gap is 1.110569915127e-15 mm.
Across 560 independent off-grid native sewn edge lift comparisons the
largest measured gap is 8.899114524109e-16 mm. The exact native source
section passes a paired lift bound of at most 2.394245000396e-10 mm.
The wrong cut location, a sub-tolerance height mismatch and unsupported
Difference operation are refused.
Strict Clippy (`--offline --lib --test graph_slab_crossing_boolean -- -D warnings`) and `cargo fmt --all -- --check` also pass.
