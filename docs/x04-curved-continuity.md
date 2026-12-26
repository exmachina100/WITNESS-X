# X0.4ap–ay — ten curved-trim and regularity increments

These increments stay in X0.4 of the approved roadmap and use native Rust, fixed positive rational weights and typed failure. No production code or acceptance tolerance changes.

## ap — revision-safe curved editing
CurvedTrimDocument uses the same shared document identity allocator, monotonic revision, immutable preview and full recomputation at commit as straight trims. Foreign/stale proposals fail, reconstruction preserves joins and continuity metadata, undo retains up to 32 snapshots. Test commits, stale and foreign rejections, nonmutating preview and exact undo.

## aq — position-only rational evaluation
UvCurve::bezier_point evaluates an exact single-span rational curve by homogeneous de Casteljau without derivative computation; the internal normalized parameter evaluation avoids derivative overflow for extremely small native extents and native-domain bisection stagnation. Radial classification checks angular residual after 64 normalized bisections and rejects unresolved cases. Test against native jets and a very small native interval.

## ar — exact reversal
reversed_bezier reverses poles and weights while preserving the native domain. Independent tests verify unchanged positions and sign reversal of odd derivatives through third order.

## as — exact elevation
elevated_bezier uses the standard homogeneous degree-elevation convex combinations, preserves the native domain, and rejects degree overflow. Tests compare exact jets to the original rational conic.

## at — radial boundary subdivision
subdivide_arc splits a rational arc using the existing homogeneous de Casteljau implementation, replaces the single arc with its two exact children, and reruns radial admission. It preserves geometry but not arc indices after the split; an application must update join identities explicitly. Test classification over the same domain and invalid index rejection.

## au — local multispan support
Curved joins now admit multispan support surfaces when each entire positive-weight trim arc control hull lies in one positive knot cell in each support direction. For higher orders, interior knots touched by a hull must have sufficient derivative continuity. The original degree-bound polynomial residual argument applies within that cell. Reject crossings rather than approximate a knot intersection. Test an exact knot insertion outside the seam cell and rejection for a crossing.

## av — affine parameter correspondence
Matched higher-order curved seams admit positive affine native-domain scaling of each support axis when normalized knots, rational arc control poles and weights match exactly. Scale B native derivatives by the A-to-B domain ratios in the hard equations and independent residual evaluation. Scale range 1e-3..1e3. Normal alignment remains Same, no arbitrary shear or nonlinear mapping. Test different U/V extents with independent world-space differential comparison.

## aw — curved seam diagnostics
compare_curved_trim_segments independently measures sampled position, normal angle, shape-operator and curvature-gradient discrepancies for explicit paired arcs with optional reversal and normal orientation. It rejects unresolved knot cells and singular samples. This is sampled evidence, not global G3 certification.

## ax — adaptive conservative curved-hole separation
RadialTrimRegion::new_refined retains outer inscribed-disk containment, rejects nested holes via center classification and proves separation in exact arithmetic with recursively subdivided positive-weight arc hull boxes. Floating-point normalized EPS guard, depth 32 and aggregate 65,536 work items; unresolved/touching cases reject. Test two diagonal disjoint circular holes with overlapping coarse boxes; duplicate and nested holes reject. Existing coarse constructor unchanged.

## ay — rational Bezier projected-normal lower bound
For a fixed positive-weight rational Bezier surface P=Q/W, form exact Bernstein coefficient products for the two derivative numerators A=W Q_u-Q W_u and B=W Q_v-Q W_v, with native parameter scaling. Q uses translated poles to reduce cancellation. The vector cross product projected onto a unit direction is a convex combination of pairwise control-vector cross products. Since normalized positive weights yield W<=1, a strictly positive lower bound on projection of A cross B also bounds projection of the surface normal cross product A cross B / W^4. Subtract a relative floating-point margin; reject nonpositive or nonfinite bounds. Single-span degrees 1–6, up to 65,536 pairs. Not an interval proof, arbitrary NURBS regularity or injectivity certification. Test against dense independent rational jets and wrong-orientation/folded rejection.

Next: exact curved knot crossings or explicit subdivision, general topology and continuity correspondence, larger graph benchmarks, and remaining X0.4 acceptance before disposable X0.5 adapter. No STEP round-trip or production/UI performance claim.
