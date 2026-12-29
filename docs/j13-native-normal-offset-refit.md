# J13: native signed normal-offset refit

`differential::offset_health::refit_surface_normal_offset` constructs a bounded adaptive set of native polynomial bilinear surface tiles in the original source UV chart. It first requires the preexisting whole-cell differential/focal audit to pass. It refuses nominal C0 interior knots because normals need not agree. The original positive rational surface, source coordinates, weights and knot values are immutable. The implementation is independent of intersection/Boolean work and does not fall back to tessellated meshes.

On each original knot cell, evaluate interval homogeneous position and first/second derivative jets with the existing one-sided original-knot evaluator. For C=Su×Sv and N=C/|C|, the true offset field is S+dN. Its derivative is Si+d(Ci−N(N·Ci))/|C|, with Ci computed from original second derivatives. Enclose corner offsets by outward interval arithmetic, choose representable points inside the resulting intervals, and create an actual native degree-1×1 unit-weight Surface on the same UV rectangle. The bilinear derivative is a convex combination of the two corresponding endpoint pole differences. Subtract that enclosure from the true offset derivative enclosure. For any point integrate from its nearest corner, with each native coordinate distance ≤half the respective box width, to bound residual components, then take an outward Euclidean norm. Split deterministically unless the bound and original local focal factor both pass. If a single box cannot be certified within budget, return a typed error instead of a partial successful set. The health and refit passes each have the bounded input box/depth limits; report the refit count separately.

## Verified fixture

Actual nonseparable bivariate positive rational surface with four native C1 knot cells, nonunit native domains, curved coupling and deliberately non-product weights. The requested rectangle crosses both interior knots. Original signed distances −0.3 and +0.3 mm, refit tolerance 0.01 mm. Pinned Rust 1.101.0 local test (25 independent original source offset evaluations per admitted tile):

| distance | native tiles | stations | max sampled deviation mm | max whole-box bound mm |
| --- | ---: | ---: | ---: | ---: |
| −0.3 | 128 | 3,200 | 5.184462946e-5 | 6.557313967e-3 |
| +0.3 | 128 | 3,200 | 5.244898328e-5 | 6.620883736e-3 |

Both cases preserve the original geometry; full parameter area checked, no tile crosses an original knot, focal margin positive, all independent stations inside the whole-box certificate plus stated evaluator roundoff. Invalid tolerance/budget refuses. `cargo +1.101.0 test --test native_offset_refit -- --nocapture` 2/2 passed; strict focused Clippy passed. Exact combined integration CI remains mandatory.

## Scope and next capability

These are local bounded analytic tiles, not an exact rational expression for an arbitrary offset, not a sewn topology, and not certified continuous across adaptive T-junctions or globally injective. The true field can self-intersect even if every local focal check passes. Do not directly admit the result as a shell or solid. J13's remaining work is compatible adaptive patch partition/common edges, higher-order regular refit and global self-intersection detection; rolling-ball contact and blending remain separate J14/J15 operations. No tolerance/benchmark change, no competitive score claims.
