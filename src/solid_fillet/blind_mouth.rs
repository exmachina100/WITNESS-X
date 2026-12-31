//! Recover a complete circular pocket mouth from its original paired trims,
//! then analytically round it. Only the exact cardinal-quarter native
//! cylinder/plane source profile is admitted; no inferred free-form circle.
use super::{
    axis, directed_loop_offset, line, OrthogonalBoxSolid, Result, SolidFilletError, SEAM, W,
};
use crate::{
    nurbs::Surface,
    sewing::{sew_closed_native_region_shell, NativeHoledTrimShell, NativeSewArc, NativeSewFace},
    shell_boolean::measure_shell,
    trim::{FreeTrimRegion, UvCurve},
};
use std::collections::BTreeSet;

const BOOLEAN_SEAM: f64 = 1e-6;
const DIRECTIONS: [[f64; 2]; 4] = [[1., 0.], [0., 1.], [-1., 0.], [0., -1.]];
#[derive(Debug, Clone)]
pub struct BlindMouthFillet {
    original: NativeHoledTrimShell,
    shell: NativeHoledTrimShell,
    source_rim_bound: f64,
}
impl BlindMouthFillet {
    pub fn shell(&self) -> &NativeHoledTrimShell {
        &self.shell
    }
    pub fn matches_source(&self, source: &NativeHoledTrimShell) -> bool {
        self.original == *source
    }
    /// Bound from original paired Boolean trims and original cylinder's
    /// complete monotone axial pcurve hull; not a sampled fit residual.
    pub fn source_rim_error_bound_mm(&self) -> f64 {
        self.source_rim_bound
    }
}
#[derive(Clone, Copy)]
struct Cylinder {
    center: [f64; 2],
    radius: f64,
    z0: f64,
    z1: f64,
    quadrant: usize,
}
fn exact_quarter(f: &NativeSewFace) -> Option<Cylinder> {
    let s = f.region.surface();
    let (u, v) = s.axes();
    if !f.reversed
        || u.degree() != 2
        || v.degree() != 1
        || u.knots() != [0., 0., 0., 1., 1., 1.]
        || v.knots() != [0., 0., 1., 1.]
        || s.weights() != [1., W, 1., 1., W, 1.]
    {
        return None;
    }
    let p = s.poles();
    if p.len() != 6
        || p[..3].iter().any(|q| q[2] != p[0][2])
        || p[3..].iter().any(|q| q[2] != p[3][2])
        || p[0][2] >= p[3][2]
        || (0..3).any(|i| p[i][..2] != p[i + 3][..2])
    {
        return None;
    }
    let center = [p[0][0] + p[2][0] - p[1][0], p[0][1] + p[2][1] - p[1][1]];
    for q in 0..4 {
        let a = DIRECTIONS[q];
        let b = DIRECTIONS[(q + 1) % 4];
        let r = (p[0][0] - center[0]) * a[0] + (p[0][1] - center[1]) * a[1];
        if r <= 0. || !r.is_finite() {
            continue;
        }
        let d = [a, [a[0] + b[0], a[1] + b[1]], b];
        if (0..3).all(|i| (0..2).all(|k| p[i][k] == center[k] + r * d[i][k])) {
            return Some(Cylinder {
                center,
                radius: r,
                z0: p[0][2],
                z1: p[3][2],
                quadrant: q,
            });
        }
    }
    None
}
fn straight(c: &UvCurve, a: [f64; 2], b: [f64; 2]) -> bool {
    c.axis().degree() == 1 && c.weights() == [1., 1.] && c.poles() == [a, b]
}
/// Actual current mouth-edge set is required, including every segmented
/// original arc. The exact same four original cylinder charts must form a
/// complete positively covered loop whose old paired cap curves all meet
/// the established Boolean seam tolerance. Retain the actual original
/// bottom and exterior faces; replace only the selected sharp rim.
pub fn fillet_blind_box_pocket_mouth(
    source: &NativeHoledTrimShell,
    selected: &[u64],
    r: f64,
) -> Result<BlindMouthFillet> {
    let invalid = SolidFilletError::InvalidInput;
    let geom = SolidFilletError::Geometry;
    if !r.is_finite() || r <= 1e-4 || source.genus() != 0 || source.faces().len() != 11 {
        return Err(invalid);
    }
    let tops: Vec<_> = source
        .faces()
        .iter()
        .filter(|f| f.region.loops().len() > 1)
        .collect();
    let [top] = tops.as_slice() else {
        return Err(invalid);
    };
    let p = top.region.surface().poles();
    if p.len() != 4
        || top.reversed
        || top.region.loops().len() != 2
        || top.region.loops()[0].len() != 4
    {
        return Err(invalid);
    }
    let lo = [
        p[0][0],
        p[0][1],
        source
            .faces()
            .iter()
            .flat_map(|f| f.region.surface().poles())
            .map(|q| q[2])
            .fold(f64::INFINITY, f64::min),
    ];
    let hi = p[3];
    let canonical = OrthogonalBoxSolid::new(lo, hi)?;
    let mut ext = BTreeSet::new();
    for f in canonical.shell().faces() {
        let fs: Vec<_> = source
            .faces()
            .iter()
            .filter(|a| a.region.surface() == f.region.surface())
            .collect();
        let [a] = fs.as_slice() else {
            return Err(invalid);
        };
        if a.reversed != f.reversed
            || directed_loop_offset(&a.region.loops()[0], &f.region.loops()[0]).is_none()
            || (f.id == 6 && a.id != top.id)
            || (f.id != 6 && a.region.loops().len() != 1)
        {
            return Err(invalid);
        }
        ext.insert(a.id);
    }
    let rim: BTreeSet<_> = top.arcs[4..].iter().map(|a| a.edge_id).collect();
    let picks: BTreeSet<_> = selected.iter().copied().collect();
    if picks != rim || picks.len() != selected.len() {
        return Err(invalid);
    }
    let mut sides = [None; 4];
    let mut bottom = None;
    for f in source.faces().iter().filter(|f| !ext.contains(&f.id)) {
        if let Some(c) = exact_quarter(f) {
            if sides[c.quadrant].replace((f, c)).is_some() {
                return Err(invalid);
            }
        } else if bottom.replace(f).is_some() {
            return Err(invalid);
        }
    }
    let [Some(a), Some(b), Some(c), Some(d)] = sides else {
        return Err(invalid);
    };
    let sides = [a, b, c, d];
    let bottom = bottom.ok_or(invalid)?;
    let cyl = a.1;
    let [cx, cy] = cyl.center;
    let radius = cyl.radius;
    let h = hi[2];
    let depth = h - cyl.z0;
    let height = cyl.z1 - cyl.z0;
    if cyl.z0 <= lo[2] + SEAM
        || cyl.z1 < h
        || depth - r <= 1e-4
        || radius <= 1e-4
        || !(cx - radius - r > lo[0] + SEAM
            && cx + radius + r < hi[0] - SEAM
            && cy - radius - r > lo[1] + SEAM
            && cy + radius + r < hi[1] - SEAM)
    {
        return Err(invalid);
    }
    let t = (h - cyl.z0) / height;
    let cut = (h - r - cyl.z0) / height;
    let mut seen = BTreeSet::new();
    let mut bottom_ids = BTreeSet::new();
    let mut rim_error = 0_f64;
    // Each cylinder's entire upper trim must cover [1,0] monotonically.
    // Its v-deviation is bounded by the positive-weight control hull;
    // the analytic support's z is exactly affine in v. For every original
    // arc the paired cap lift bound transfers this complete coverage and
    // proximity certificate to the actual original cap curve.
    for (q, (f, spec)) in sides.iter().enumerate() {
        if spec.center != cyl.center
            || spec.radius != radius
            || spec.z0 != cyl.z0
            || spec.z1 != cyl.z1
            || f.region.loops().len() != 1
        {
            return Err(invalid);
        }
        let ring = &f.region.loops()[0];
        if ring.len() < 4 || f.arcs.len() != ring.len() || !straight(&ring[0], [0., 0.], [1., 0.]) {
            return Err(invalid);
        }
        let end = *ring[1].poles().last().ok_or(invalid)?;
        let start = ring.last().ok_or(invalid)?.poles()[0];
        if !straight(&ring[1], [1., 0.], end)
            || !straight(ring.last().ok_or(invalid)?, start, [0., 0.])
            || end[0] != 1.
            || start[0] != 0.
        {
            return Err(invalid);
        }
        let mut prior = end;
        for (i, curve) in ring[2..ring.len() - 1].iter().enumerate() {
            let p = curve.poles();
            if p.len() != curve.axis().degree() + 1
                || p[0] != prior
                || p.windows(2).any(|w| w[0][0] <= w[1][0])
                || p.iter().any(|p| p[0] < 0. || p[0] > 1.)
            {
                return Err(invalid);
            }
            // Affine z error plus a finite-precision arithmetic allowance;
            // bounded within existing physical Boolean lift tolerance.
            let dz = p
                .iter()
                .map(|p| (p[1] - t).abs() * height)
                .fold(0., f64::max);
            let margin = 64.
                * f64::EPSILON
                * (cyl.z0.abs()
                    + cyl.z1.abs()
                    + h.abs()
                    + height
                    + cx.abs()
                    + cy.abs()
                    + radius
                    + 1.);
            let edge = f.arcs[i + 2].edge_id;
            if !rim.contains(&edge) || !seen.insert(edge) {
                return Err(invalid);
            }
            let e = source
                .edges()
                .iter()
                .find(|e| e.id == edge)
                .ok_or(invalid)?;
            if !e.uses.iter().any(|u| u.face_id == top.id)
                || !e.uses.iter().any(|u| u.face_id == f.id)
            {
                return Err(invalid);
            }
            rim_error = rim_error.max((dz + margin + e.evidence.lift_gap_bound_mm).next_up());
            prior = *p.last().ok_or(invalid)?;
        }
        if prior != start || rim_error > BOOLEAN_SEAM {
            return Err(invalid);
        }
        if !bottom_ids.insert(f.arcs[0].edge_id) {
            return Err(invalid);
        }
        let (_, next) = sides[(q + 1) % 4];
        if next.quadrant != (q + 1) % 4 {
            return Err(invalid);
        }
        let n = sides[(q + 1) % 4].0;
        // Original longitudinal generator and endpoint ownership must
        // connect the actual four adjacent charts once.
        if f.arcs[1].edge_id != n.arcs.last().ok_or(invalid)?.edge_id
            || f.arcs[0].vertices[1] != n.arcs[0].vertices[0]
        {
            return Err(invalid);
        }
    }
    if seen != rim
        || bottom.reversed
        || bottom.region.loops().len() != 1
        || bottom.arcs.len() != 4
        || bottom
            .arcs
            .iter()
            .map(|a| a.edge_id)
            .collect::<BTreeSet<_>>()
            != bottom_ids
        || bottom
            .region
            .surface()
            .poles()
            .iter()
            .any(|p| p[2] != cyl.z0)
    {
        return Err(invalid);
    }

    // The actual pocket floor must be a nondegenerate positive affine XY
    // chart, with its original four boundary identities paired to the four
    // source cylinder bottoms. The floor itself is never regenerated.
    let floor = bottom.region.surface();
    let p = floor.poles();
    if floor.axes().0.degree() != 1
        || floor.axes().1.degree() != 1
        || floor.weights() != [1.; 4]
        || p.len() != 4
        || p[0][0] >= p[1][0]
        || p[0][1] >= p[2][1]
        || p[0][0] != p[2][0]
        || p[1][0] != p[3][0]
        || p[0][1] != p[1][1]
        || p[2][1] != p[3][1]
    {
        return Err(invalid);
    }
    for (f, _) in sides {
        let e = source
            .edges()
            .iter()
            .find(|e| e.id == f.arcs[0].edge_id)
            .ok_or(invalid)?;
        if !e.uses.iter().any(|u| u.face_id == bottom.id)
            || !e.uses.iter().any(|u| u.face_id == f.id)
            || e.evidence.lift_gap_bound_mm > SEAM
        {
            return Err(invalid);
        }
    }

    let fb = source.faces().iter().map(|f| f.id).max().ok_or(invalid)?;
    let eb = source.edges().iter().map(|e| e.id).max().ok_or(invalid)?;
    let vb = source
        .faces()
        .iter()
        .flat_map(|f| f.arcs.iter().flat_map(|a| a.vertices))
        .max()
        .ok_or(invalid)?;
    // Check every fresh offset before generating identities.
    if fb.checked_add(4).is_none() || eb.checked_add(16).is_none() || vb.checked_add(8).is_none() {
        return Err(invalid);
    }
    let side_vertex = |q: usize| vb + 1 + (q % 4) as u64;
    let cap_vertex = |q: usize| vb + 5 + (q % 4) as u64;
    let cylinder_edge = |q: usize| eb + 1 + (q % 4) as u64;
    let vertical_edge = |q: usize| eb + 5 + (q % 4) as u64;
    let cap_edge = |q: usize| eb + 9 + (q % 4) as u64;
    let meridian_edge = |q: usize| eb + 13 + (q % 4) as u64;
    let arc = |id, a, b| NativeSewArc {
        edge_id: id,
        vertices: [a, b],
    };
    let rect = |v: f64| -> Result<Vec<UvCurve>> {
        Ok(vec![
            line([0., 0.], [1., 0.])?,
            line([1., 0.], [1., v])?,
            line([1., v], [0., v])?,
            line([0., v], [0., 0.])?,
        ])
    };
    let mut faces: Vec<_> = source
        .faces()
        .iter()
        .filter(|f| f.id == bottom.id || (ext.contains(&f.id) && f.id != top.id))
        .cloned()
        .collect();
    for (q, (f, _)) in sides.iter().enumerate() {
        let j = q + 1;
        let old = f.arcs[0];
        let mut curves = rect(cut)?;
        curves[0] = f.region.loops()[0][0].clone();
        faces.push(NativeSewFace {
            id: f.id,
            region: FreeTrimRegion::new(f.region.surface().clone(), curves, vec![])
                .map_err(|_| geom)?,
            reversed: true,
            arcs: vec![
                old,
                arc(vertical_edge(j), old.vertices[1], side_vertex(j)),
                arc(cylinder_edge(q), side_vertex(j), side_vertex(q)),
                arc(vertical_edge(q), side_vertex(q), old.vertices[0]),
            ],
        });
        // Exact tensor-product rational quarter torus from the *actual*
        // original circle control poles and analytical offset meridian.
        let mut points = vec![];
        let mut weights = vec![];
        for (rho, z, wm) in [(radius, h - r, 1.), (radius, h, W), (radius + r, h, 1.)] {
            for (p, w) in f.region.surface().poles()[..3].iter().zip([1., W, 1.]) {
                points.push([
                    cx + (p[0] - cx) * (rho / radius),
                    cy + (p[1] - cy) * (rho / radius),
                    z,
                ]);
                weights.push(w * wm);
            }
        }
        let surface = Surface::new(
            f.region.surface().axes().0.clone(),
            axis(2)?,
            points,
            weights,
        )
        .map_err(|_| geom)?;
        faces.push(NativeSewFace {
            id: fb + 1 + q as u64,
            region: FreeTrimRegion::new(surface, rect(1.)?, vec![]).map_err(|_| geom)?,
            reversed: true,
            arcs: vec![
                arc(cylinder_edge(q), side_vertex(q), side_vertex(j)),
                arc(meridian_edge(j), side_vertex(j), cap_vertex(j)),
                arc(cap_edge(q), cap_vertex(j), cap_vertex(q)),
                arc(meridian_edge(q), cap_vertex(q), side_vertex(q)),
            ],
        });
    }
    let mut cap_curves = vec![];
    let mut cap_arcs = top.arcs[..4].to_vec();
    for q in (0..4).rev() {
        let p = sides[q].0.region.surface().poles();
        let uv = p[..3]
            .iter()
            .rev()
            .map(|p| {
                [
                    (cx + (p[0] - cx) * ((radius + r) / radius) - lo[0]) / (hi[0] - lo[0]),
                    (cy + (p[1] - cy) * ((radius + r) / radius) - lo[1]) / (hi[1] - lo[1]),
                ]
            })
            .collect();
        cap_curves.push(UvCurve::new(axis(2)?, uv, vec![1., W, 1.]).map_err(|_| geom)?);
        cap_arcs.push(arc(cap_edge(q), cap_vertex(q + 1), cap_vertex(q)));
    }
    faces.push(NativeSewFace {
        id: top.id,
        region: FreeTrimRegion::new(
            top.region.surface().clone(),
            top.region.loops()[0].clone(),
            vec![cap_curves],
        )
        .map_err(|_| geom)?,
        reversed: false,
        arcs: cap_arcs,
    });
    let shell =
        sew_closed_native_region_shell(&faces, SEAM).map_err(|_| SolidFilletError::Sewing)?;
    let before = measure_shell(source).map_err(|_| SolidFilletError::Measurement)?;
    let after = measure_shell(&shell).map_err(|_| SolidFilletError::Measurement)?;
    let pi = std::f64::consts::PI;
    let a = radius + r;
    let loss = pi * ((a * a - radius * radius) * r - a * pi * r * r / 2. + 2. * r * r * r / 3.);
    let area_delta =
        2. * pi * r * (a * pi / 2. - r) - 2. * pi * radius * r - pi * (a * a - radius * radius);
    if shell.genus() != 0
        || after.volume_mm3 <= 0.
        || (after.volume_mm3 - (before.volume_mm3 - loss)).abs() > 1e-7 * before.volume_mm3.max(1.)
        || (after.area_mm2 - (before.area_mm2 + area_delta)).abs() > 1e-7 * before.area_mm2.max(1.)
    {
        return Err(SolidFilletError::Measurement);
    }
    Ok(BlindMouthFillet {
        original: source.clone(),
        shell,
        source_rim_bound: rim_error,
    })
}
