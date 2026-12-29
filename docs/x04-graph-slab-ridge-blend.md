# X0.4 true native curved-solid G1/G2 ridge blend

`blend_graph_slab_ridge` replaces an admitted #36 crossing solid's sharp
upper graph ridge with a native symmetric polynomial strip of specified
physical half-width. Output is a real positive-volume three-cell fused
manifold, not a sheet approximation. This is a bounded polynomial ridge
blend, **not** a constant-radius circular rolling-ball fillet.

The exact underlying crossing proof and regularized union/intersection
must first succeed. Require the common curved bottom independent of
the crossing coordinate, and both original upper height coefficient
rows affine in that coordinate with exactly opposing slopes. Restrict
the two original selected exterior graph slabs to the outside of the
specified exact dyadic strip. Their end heights E must be identical
for every along-edge control coefficient. Obtain each original crossing
height C from the independently certified crossing cell.

In the strip the G1 quadratic coefficient row is [E,C,E]; the G2
quartic row is [E,(E+C)/2,C,(E+C)/2,E]. Exact coefficient arithmetic
and an affine projection in the crossing axis preserve the original
endpoint heights and first derivatives over the whole width; the G2
row also has exactly zero transverse second derivative at both ends,
as on the original linear-in-crossing-direction graphs. Unchanged
along-edge control basis proves the along-edge and mixed derivative
correspondence. Source derivatives are matched in the common physical
graph coordinates, not merely as sampled angle estimates. Independently
evaluate position, normals and (for G2) intrinsic shape operator at
both actual seams before returning.

The bridge bottom is the exact original common lower graph, represented
on the new degree and native domain through the algebraically identical
affine projected coordinates and unchanged along-edge height
coefficients. Build a new, independently certified positive slab for
the strip; fuse its two exact matching full walls to the original
restricted outer slabs. Each shared wall is eliminated, all original
outside supports retained, and actual closed orientable shell, edge
lift, topology and certified disjoint volume checks are mandatory.

The blend spans the entire ridge and changes the adjoining exterior side
wall trim edges inside the strip. Unsupported nonaffine height
profiles, unequal end heights, non-exact arithmetic/restriction,
invalid or noninterior strip widths, unresolved continuity,
nonpositive bridge thickness and failed native fusion are refused.
No arbitrary local/on-trim blend, circular radius, general fillet,
G3, surface healing or generic Boolean claim is made.

## Local acceptance

Test-first E0432 confirmed the new ridge blend API was absent. The
implemented `cargo test --offline --test graph_slab_ridge_blend --
--nocapture` passes both tests. Four actual blends (G1 union and G2
intersection, two coordinate axes and world-axis permutations) each
produce one closed native shell with 14 faces, 28 edges, 16 vertices,
Euler characteristic 2, genus zero and two removed interior wall pairs.
Analytic volumes 9.083333333333 mm³ (G1 union) and 6.95 mm³ (G2
intersection) are enclosed; maximum enclosure width is
5.861977570021e-14 mm³. At 88 independent off-grid seam evaluations,
the maximum position gap is zero, the largest normal angle
1.359942848634e-13 degrees and the G2 shape operator gap
6.806062059089e-15. The G1 case deliberately retains a nonzero shape
operator discontinuity (~0.7155012744269 inverse mm), not mislabeled
G2. Across 324 independent strip evaluations the maximum unchanged
bottom-source gap is 6.684427777288e-16 mm and analytic top-profile
gap 8.881784197001e-16 mm. The exact retained original top restrictions
are also independently evaluated. Invalid full-width strip and an
otherwise valid curved crossing with nonaffine cross-height are refused.
An additional local interoperability probe exported the actual G2
intersection via the #39 AP242 operation, then independently imported
the same 14-face/28-edge/16-vertex manifold with volume enclosure
[6.949999999999979, 6.950000000000026] mm³.
Final exact source rerun, strict Clippy (`--offline --lib --test graph_slab_ridge_blend -- -D warnings`) and `cargo fmt --all -- --check` all pass.
