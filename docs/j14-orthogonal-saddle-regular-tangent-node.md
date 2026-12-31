# AT02: exact regular tangent-node sector on orthogonal equal-cylinder fillet

The preceding bounded saddle rolling support intentionally stops before the two tangent nodes. At the positive-Y offset node C=(0,R,0), R=r+ρ, the two radial normals coincide; the ordinary transverse rational parameter v collapses the entire cross-section to P=(0,r,0). This is a parametrization degeneracy and need not be a degenerate topological edge.

## Desingularizing the same rolling envelope

Let c=cosθ≥0, s=sinθ≥0 near θ=π/2, and signed quadrant (sx,sz)∈{−1,+1}². The center and two exact unit radial normals are C=R(sx c,s,sz c), n₁=(sx c,s,0), n₂=(0,s,sz c). Substitute W=c v in the same prior stereographic circle law. Then, with g=2−c²+W²,

    N_x = sx [c(2−c²−W²)−2W(1−c²)] / g
    N_y = s[2−c²−W²+2Wc] / g
    N_z = sz 2W / g
    P = C−ρN.

Use t=tan((π/2−θ)/2) with c=2t/(1+t²), s=(1−t²)/(1+t²). Set t=k u and W=w_max w, w_max=c(k), u,w∈[0,1]. This is rational degree6×2 after clearing denominators; all computed Bernstein weights must be positive. The physically admissible domain is 0≤W≤c(u), an exact triangular rational UV trim: line (0,0)→(1,0), line (1,0)→(1,1), rational cubic (1,1)→(0,0) representing W=c(u). The triangle has one ordinary shared tangent vertex and three nondegenerate boundary curves, rather than a collapsed edge.

At c=W=0, y=r and the leading X/Z map is P_x=sx(rc+ρW), P_z=sz(Rc−ρW). Its Jacobian determinant in (c,W) has magnitude ρ(r+R)>0. With normalized chart variables (u,w) the exact node area-normal magnitude is 2k w_max ρ(r+R). Thus the new native parameterization is regular even at the node; an existing projected-normal coefficient cone certifies the **whole rectangular backing surface**, stronger than merely regularity inside the triangle. The backing outside that triangle is not admitted geometry.

For W∈[0,c], N_x/sx and N_z/sz lie in [0,c]: the first numerator factors as (c−W)(2−c²+cW); and c g−2W=(c−W)(2−c²−cW). Consequently |P_x|,|P_z|∈[rc,Rc] for c>0, with their own signed quadrant. The four sector interiors cannot intersect one another across quadrants; at c=0 they meet the one tangent point. Tangent rays on each side bound the four wedges between ratios r/R and R/r. The original cylinder sectors occupy the remaining local wedges. This is necessary local vertex-link geometry, not a complete global manifold sewing proof. Reflect s to −s for the negative-Y node and retain the exact original native chart3/4 gauges: chart3 is near its end (1−t), chart4 is near its start (2t/(1+t)). The same exact formulas and rank proof apply to both signs; the signed-node API preserves the positive-node wrapper. The two node neighborhoods are disjoint because |y| remains close to r in the admitted small sector.

As before |N|=1, N·C′=0, N·P_u=N·P_w=0 and the boundary normals coincide with the original radial normals. The two original source contact pcurves are exact native rational cubics. For the radial chart starting in positive X, original circular gauge is 1−t; for the adjacent chart starting at positive Y it is 2t/(1+t). Z/X axial coordinate is respectively sz R c or sx R c mapped to the original finite interval. Source IDs are [1 or 2, 1 or 2] for positive Y and [3 or 4, 3 or 4] for negative Y according to quadrant; exact original source surface objects are retained. Existing whole paired lift certificates on both actual curved/straight contact pcurves enforce the unchanged target. Reverse triangle inequality yields |π(P)|≥R−ρ=r for both cylinder radial projections; finite cap guard, valid triangle trim and positive local rank all fail closed. No reversal approximation, collapsed arc welding, broad domain extension or new tolerance.

## Admitted profile and actual measurements

The dedicated node API accepts centered equal-radius original native world-Z/world-X cylinders, 0<ρ≤r/4, quadrant signs ±1, k∈(0,1/8], unchanged finite tolerance and sufficient axial room. Either signed Y node; sign outside ±1 refuses. Prior offset-sector API remains unchanged and still refuses a request outside its local profile. Actual eight signed sectors for r3, ρ.25, k.125: 2,184 world stations, exact common node, nonzero node cross magnitude 0.096153846, whole backing projected-normal lower0.076140876865. Sphere residual≤2.443e-15mm, envelope≤3.921e-16mm, G1 normal cross≤3.986e-14, exact original contact≤2.866e-15mm, whole paired lift≤1.045e-8mm against caller1e-7, independent evaluation of the former ribbon law≤2.233e-15mm. All three real boundary edge lengths positive, original source objects unchanged, outside triangular domain and invalid sector/quadrant/cap interference refused.

Independent same original actual OCCT finite Fuse and complete radius .25 fillet valid one solid. Compare 200 native node-sector landmarks, 80 genuinely interior away from original cylinders; max actual provider boundary gap1.2391956808047151e-6mm, common nodes4.1075902369815194e-16mm, interior max6.849292909114549e-7mm. This is a local same-input diagnostic, not equivalent full exact fillet topology.

## Remaining necessary work for an actual closed native solid

Construct exact intermediate rolling patches along every connecting branch with matched full contact and transverse pcurves; replace the original union's selected curved rim and affected side trims, preserving original cap surfaces, unchanged end arcs and face provenance; explicitly identify shared tangent vertex and every longitudinal/transverse native half-edge; verify radial sector domains don't overlap globally and prove complete oriented manifold, genus/Euler, actual volume/area and independent same-input reference. No full solid is claimed just because four local nonsingular sectors meet at each of the two tangent vertices. No G2 claim or score/criteria change.

Reproduce `cargo +1.101.0 test --test native_orthogonal_saddle_node -- --nocapture`, then `python tools/occt_orthogonal_saddle_node_reference.py <native-node-test-log>`.
