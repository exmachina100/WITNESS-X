//! Guarded interior-only repair of actual rational planar-perimeter
//! patches. Planarity is a coefficient identity, not sampled fairness.
use super::rectangular;
use crate::{
    differential::{analyze, certify_rational_surface_normal},
    nurbs::Surface,
    sewing::NativeSewFace,
    trim::FreeTrimRegion,
    Point,
};

#[derive(Clone, Debug, PartialEq)]
pub(super) struct PlanarPatchRepair {
    pub face: NativeSewFace,
    pub axis: usize,
    pub coordinate: f64,
    pub displacement_upper_mm: f64,
    pub changed_poles: usize,
    pub normal_lower: f64,
}
fn boundary(i: usize, nu: usize, nv: usize) -> bool {
    let x = i % nu;
    let y = i / nu;
    x == 0 || x + 1 == nu || y == 0 || y + 1 == nv
}
/// The source perimeter must be exactly contained in an axis-aligned
/// physical plane in the original native representation, with nonempty
/// interior and fixed chart. Only one coordinate of interior poles may
/// move. Identical positive weights mean the full-support displacement
/// is a convex combination of pole deltas bounded by their maximum.
pub(super) fn propose_planar_patch(f: &NativeSewFace, budget: f64) -> Option<PlanarPatchRepair> {
    if !rectangular(f) {
        return None;
    }
    let s = f.region.surface();
    let (u, v) = s.axes();
    let (nu, nv) = (u.pole_count(), v.pole_count());
    if nu < 3 || nv < 3 {
        return None;
    }
    let axis = (0..3).find(|&k| {
        let plane = s.poles()[0][k];
        s.poles()
            .iter()
            .enumerate()
            .all(|(i, p)| !boundary(i, nu, nv) || p[k] == plane)
            && s.poles().iter().any(|p| p[k] != plane)
    })?;
    let coordinate = s.poles()[0][axis];
    let center = |d: [f64; 2]| d[0] + (d[1] - d[0]) * 0.5;
    let jet = s.jet(center(u.domain()), center(v.domain())).ok()?;
    let n = analyze(&jet).ok()?.normal[axis];
    if n == 0. || !n.is_finite() {
        return None;
    }
    let mut direction = [0.; 3];
    direction[axis] = n.signum();
    // Projected chart Jacobian cannot vanish or change orientation either
    // before or after correction; the exact in-plane coordinates are fixed.
    certify_rational_surface_normal(s, direction).ok()?;
    let mut poles = s.poles().to_vec();
    let mut displacement = 0.0_f64;
    let mut changed = 0;
    for (i, p) in poles.iter_mut().enumerate() {
        if boundary(i, nu, nv) || p[axis] == coordinate {
            continue;
        }
        let move_upper = (p[axis] - coordinate).abs().next_up();
        if !move_upper.is_finite() || move_upper > budget {
            return None;
        }
        displacement = displacement.max(move_upper);
        p[axis] = coordinate;
        changed += 1;
    }
    if changed == 0 {
        return None;
    }
    let candidate = Surface::new(u.clone(), v.clone(), poles, s.weights().to_vec()).ok()?;
    if candidate.weights() != s.weights() {
        return None;
    }
    let cert = certify_rational_surface_normal(&candidate, direction).ok()?;
    let mut face = f.clone();
    face.region = FreeTrimRegion::new(candidate, f.region.loops()[0].clone(), vec![]).ok()?;
    if !verify_projection(f, &face, axis, coordinate, displacement) {
        return None;
    }
    Some(PlanarPatchRepair {
        face,
        axis,
        coordinate,
        displacement_upper_mm: displacement,
        changed_poles: changed,
        normal_lower: cert.lower_bound,
    })
}
/// Independent source/candidate coefficient audit. Planarity and unchanged
/// non-target coordinates/perimeter are exact equalities; no sampling
/// assumption is needed for zero intrinsic curvature of the plane.
pub(super) fn verify_projection(
    src: &NativeSewFace,
    out: &NativeSewFace,
    axis: usize,
    plane: f64,
    bound: f64,
) -> bool {
    if axis >= 3
        || src.id != out.id
        || src.arcs != out.arcs
        || src.reversed != out.reversed
        || src.region.loops() != out.region.loops()
    {
        return false;
    }
    let s = src.region.surface();
    let t = out.region.surface();
    if s.axes() != t.axes() || s.weights() != t.weights() {
        return false;
    }
    let (nu, nv) = (s.axes().0.pole_count(), s.axes().1.pole_count());
    s.poles()
        .iter()
        .zip(t.poles())
        .enumerate()
        .all(|(i, (a, b))| {
            b[axis] == plane
                && (0..3).all(|d| d == axis || a[d] == b[d])
                && (!boundary(i, nu, nv) || a == b)
                && (a[axis] == b[axis] || (a[axis] - b[axis]).abs().next_up() <= bound)
        })
}
pub(super) fn whole_normal_lower(f: &NativeSewFace) -> Option<f64> {
    let s = f.region.surface();
    let (u, v) = s.axes();
    let center = |d: [f64; 2]| d[0] + (d[1] - d[0]) * 0.5;
    let normal: Point = analyze(&s.jet(center(u.domain()), center(v.domain())).ok()?)
        .ok()?
        .normal;
    Some(certify_rational_surface_normal(s, normal).ok()?.lower_bound)
}
