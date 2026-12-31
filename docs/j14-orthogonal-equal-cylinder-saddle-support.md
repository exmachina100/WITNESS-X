# AT02: exact bounded orthogonal equal-cylinder saddle support

## Actual finite native Boolean and independent provider

Two original complete native rational cylinders, centered on perpendicular world Z and X axes and length 14 mm, each radius 3 mm, produce a real closed one-solid native Union: 20F/531E/513V, Euler 2/genus 0, every result face maps to its exact original source support, and whole edge lift remains under the original Boolean tolerance. The independent Steinmetz overlap is 16r³/3, hence union V = 28πr²−16r³/3 = 647.6813487046279 mm³. Its area is 56πr+4πr²−16r² = 496.884901≈ mm² (two complete cylinders less the two overlapped lateral strips). Native V647.6813488653114 and A496.8849014922424. Independent OCCT actual Fuse valid one solid, refined volumes at 1e-12 and 1e-14: 647.6813487046345/647.6813487046344. Its seven unique elliptic saddle edges admit actual radius .25 rolling fillet, valid single solid.

Unequal r2/r3 same finite perpendicular geometry also yields actual native closed genus0 16F/464E/450V, V500.833753341707. Independent sectional integral 14π(a²+b²)−8∫₀^a sqrt(a²−y²)sqrt(b²−y²)dy gives V500.8337532312076. OCCT default quadrature misleadingly gives 500.83677125097836; independent refined quadrature1e-12 and1e-14 converges to500.8337532312063 both. OCCT actual three unique nonplanar saddle curves admit a valid radius .25 fillet; this unequal native support law is not yet implemented here.

## Construction: exact real algebra, native positive weights

For equal original radius r and rolling radius ρ, set R=r+ρ. Take the nonsingular offset-center branch C=(R c,R s,−R c), c=cos θ, s=sin θ. Two original support outward radial unit normals are n₁=(c,s,0), n₂=(0,s,−c); each is perpendicular to C′, and their dot product d=s². Let v∈[0,1] and

    g(v) = 1+d+v²(1−d)
    N(v) = [(1+d−2vd−v²(1−d))n₁ + 2v n₂]/g(v)
    P(θ,v) = C(θ)−ρ N(θ,v).

The stereographic identity follows from q=n₂−d n₁, |q|²=1−d² and t=v/(1+d): N=[(1−t²|q|²)n₁+2t q]/[1+t²|q|²]. Thus |N|=1, N(0)=n₁, N(1)=n₂ and N·C′=0. Unlike square-root middle-weight interpolation, this formulation is rational in the original circular variable and v. Set w=k u with k=tan(θ_max/2), u∈[0,1], and c=(1−w²)/(1+w²), s=2w/(1+w²). Clearing denominators yields a degree ≤6×2 homogeneous tensor. Convert its monomial coefficients exactly in real arithmetic to the native Bernstein basis; admit only positive finite computed weights. No fit or sampled surface reconstruction is used.

A first-sector bounded API (x>0,z<0,y≥0) accepts k∈(0,1/4], ρ≤r/4, the actual certified centered equal-radii native source operands, and strict axial room beyond R+ρ plus unchanged caller tolerance. Other means, unequal radius, offsets, oversized radius, tangent-node/full-quarter and axial-interference cases typed-refuse. The actual original source contact pcurves are cubic rational: original circle parameter t=2w/(1+w), axial parameter (-R c−zmin)/(zmax−zmin) on Z and (R c−xmin)/(xmax−xmin) on X. Preserve the exact original support surfaces, face IDs [1,1], and native chart gauges. Existing whole-interval positive-denominator paired lift certificate validates both original contacts against the actual degree6 patch; existing coefficient-cone projected normal certificate verifies positive local rank without changing its degree limits or budgets.

At every station, |P−C|=ρ and (P−C)·C′=0. Differentiating |N|²=1 gives N·Nᵤ=N·Nᵥ=0. Hence N is perpendicular to both surface derivatives and at the two contact boundaries equals the exact radial normal of each original cylinder; the patch has G1 tangency (not G2). The projected normal certificate independently excludes local rank collapse. For either original radial-plane projection π, |π(P)|≥|π(C)|−ρ|π(N)|≥R−ρ=r, so no penetration of either original solid, and the interior strictly clears both cylinders because the two normal coefficients are positive for 0<v<1 in the admitted sector. The axial room guard excludes cap collision. This is a local proof, not an assertion that the entire offset intersection or the fillet is globally embedded.

## Actual measurement

Pinned native exact patch tests on three radius/span profiles, 3,075 world stations: radius residual≤3.664e-15 mm; center-tangent envelope≤1.534e-15 mm; G1 cross-normal residual≤1.482e-14; original contact≤3.560e-15 mm; whole contact lift≤4.815e-9 mm (caller target1e-7), projected-normal lower≥0.003725. Actual positive interior clearance and unchanged source objects; explicit typed refusal tests. Independent OCCT exact finite original Fuse and full saddle fillet: 63 actual native patch stations, 45 strictly interior away from original supports; max distance to OCCT fillet boundary 2.8647389073816803e-5 mm. This is a separate local same-input diagnostic of OCCT fitted geometry, not an equivalent exact representation claim or frozen scoring criterion.

The equal-cylinder full offset-center branches meet at y=±R, where n₁=n₂ and the rolling cross-section collapses. This API refuses that limit; singular vertex treatment, trim replacement and complete edge-loop coverage/solid sewing remain open. No closed native fillet, arbitrary NURBS or Parasolid parity claim. Original APIs, tolerances, benchmark criteria and scores unchanged.

Reproduction: `cargo +1.101.0 test --test native_orthogonal_saddle_patch -- --nocapture`; original finite native Boolean support: `cargo +1.101.0 run --release --example saddle_union_diagnostic`; independent actual OCCT script: `python tools/occt_orthogonal_saddle_patch_reference.py <native-patch-test-log>`.
