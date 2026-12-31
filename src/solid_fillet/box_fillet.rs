//! Exact rational rolling radius across all twelve edges of an admitted box.
use super::{axis, face, line, Result, SolidFilletError, P, SEAM, UV, W};
use crate::{
    nurbs::Surface,
    sewing::{
        sew_closed_native_low_degree_box_fillet_shell, sew_closed_native_region_shell,
        NativeHoledTrimShell, NativeSewFace,
    },
    shell_boolean::measure_shell,
    trim::UvCurve,
};

#[derive(Debug, Clone)]
pub struct OrthogonalBoxSolid {
    min: P,
    max: P,
    shell: NativeHoledTrimShell,
}

#[derive(Debug, Clone)]
pub struct BoxFillet {
    original: OrthogonalBoxSolid,
    shell: NativeHoledTrimShell,
}

impl BoxFillet {
    pub fn shell(&self) -> &NativeHoledTrimShell {
        &self.shell
    }

    pub fn matches_source(&self, source: &OrthogonalBoxSolid) -> bool {
        self.original.min == source.min
            && self.original.max == source.max
            && self.original.shell.faces() == source.shell.faces()
    }
}

fn sign(corner: usize, axis: usize) -> f64 {
    if corner & (1 << axis) == 0 {
        -1.
    } else {
        1.
    }
}

fn corner_point(lo: P, hi: P, corner: usize) -> P {
    std::array::from_fn(|n| if sign(corner, n) < 0. { lo[n] } else { hi[n] })
}

fn round_vertex(corner: usize, normal_axis: usize) -> u64 {
    100 + (3 * corner + normal_axis) as u64
}

fn mid_vertex(corner: usize) -> u64 {
    200 + corner as u64
}

fn keyed_face(
    id: u64,
    surface: Surface,
    curves: Vec<UvCurve>,
    vertices: &[u64],
    reversed: bool,
) -> Result<NativeSewFace> {
    let edges = (0..vertices.len())
        .map(|i| {
            let a = vertices[i];
            let b = vertices[(i + 1) % vertices.len()];
            1000 * a.min(b) + a.max(b)
        })
        .collect::<Vec<_>>();
    face(id, surface, curves, &edges, vertices, reversed)
}

fn rect(uv: [UV; 4]) -> Result<Vec<UvCurve>> {
    (0..4).map(|i| line(uv[i], uv[(i + 1) % 4])).collect()
}

fn domain_rect() -> [UV; 4] {
    [[0., 0.], [1., 0.], [1., 1.], [0., 1.]]
}

fn plane_vertices(normal: usize, side: usize) -> [usize; 4] {
    let u = (normal + 1) % 3;
    let v = (normal + 2) % 3;
    let base = side << normal;
    [
        base,
        base | (1 << u),
        base | (1 << u) | (1 << v),
        base | (1 << v),
    ]
}

fn source_box_faces(min: P, max: P) -> Result<Vec<NativeSewFace>> {
    if min.iter().chain(&max).any(|v| !v.is_finite())
        || (0..3).any(|n| max[n] - min[n] <= 1e-4 || !(max[n] - min[n]).is_finite())
    {
        return Err(SolidFilletError::InvalidInput);
    }
    let mut faces = Vec::with_capacity(6);
    for normal in 0..3 {
        for side in 0..2 {
            let corners = plane_vertices(normal, side);
            let points =
                [corners[0], corners[1], corners[3], corners[2]].map(|c| corner_point(min, max, c));
            let surface = Surface::new(axis(1)?, axis(1)?, points.to_vec(), vec![1.; 4])
                .map_err(|_| SolidFilletError::Geometry)?;
            let vertices = corners.map(|c| c as u64 + 1);
            faces.push(keyed_face(
                (2 * normal + side + 1) as u64,
                surface,
                rect(domain_rect())?,
                &vertices,
                side == 0,
            )?);
        }
    }
    Ok(faces)
}

fn all_edges_faces(
    min: P,
    max: P,
    r: f64,
    source_faces: &[NativeSewFace],
) -> Result<Vec<NativeSewFace>> {
    let size: P = std::array::from_fn(|i| max[i] - min[i]);
    if !r.is_finite() || r <= 1e-4 || size.iter().any(|s| s - 2. * r <= 1e-4) {
        return Err(SolidFilletError::InvalidInput);
    }
    let low = min.map(|x| x + r);
    let high = max.map(|x| x - r);
    let mut faces = Vec::with_capacity(26);
    for normal in 0..3 {
        let u = (normal + 1) % 3;
        let v = (normal + 2) % 3;
        let a = r / size[u];
        let b = r / size[v];
        let uv = [[a, b], [1. - a, b], [1. - a, 1. - b], [a, 1. - b]];
        for side in 0..2 {
            let id = 2 * normal + side + 1;
            let corners = plane_vertices(normal, side);
            let vertices = corners.map(|c| round_vertex(c, normal));
            let source = &source_faces[id - 1];
            faces.push(keyed_face(
                source.id,
                source.region.surface().clone(),
                rect(uv)?,
                &vertices,
                source.reversed,
            )?);
        }
    }
    // Each cylindrical edge uses a chart parameterization chosen to
    // agree exactly with both adjoining spherical charts. The vertical
    // edges use the ordinary quadratic rational quarter circle; the
    // other edges use the stereographic t coordinate with weights 1,1,2.
    for axial in 0..3 {
        let (n0, n1) = if axial == 2 { (0, 1) } else { (2, 1 - axial) };
        for side0 in 0..2 {
            for side1 in 0..2 {
                let c0 = (side0 << n0) | (side1 << n1);
                let c1 = c0 | (1 << axial);
                let mut poles = Vec::with_capacity(6);
                let mut weights = Vec::with_capacity(6);
                for c in [c0, c1] {
                    let center = corner_point(low, high, c);
                    for offset in [(1., 0.), (1., 1.), (0., 1.)] {
                        let mut point = center;
                        point[n0] += sign(c, n0) * r * offset.0;
                        point[n1] += sign(c, n1) * r * offset.1;
                        poles.push(point);
                    }
                    weights.extend(if axial == 2 {
                        [1., W, 1.]
                    } else {
                        [1., 1., 2.]
                    });
                }
                let surface = Surface::new(axis(2)?, axis(1)?, poles, weights)
                    .map_err(|_| SolidFilletError::Geometry)?;
                let (vertices, curves) = if axial == 2 {
                    // Split the equatorial quarter seam on both sides to
                    // preserve strict adjacent-control separation.
                    let vertices = vec![
                        round_vertex(c0, n0),
                        mid_vertex(c0),
                        round_vertex(c0, n1),
                        round_vertex(c1, n1),
                        mid_vertex(c1),
                        round_vertex(c1, n0),
                    ];
                    let p = [[0., 0.], [0.5, 0.], [1., 0.], [1., 1.], [0.5, 1.], [0., 1.]];
                    let curves = (0..6)
                        .map(|i| line(p[i], p[(i + 1) % 6]))
                        .collect::<Result<Vec<_>>>()?;
                    (vertices, curves)
                } else {
                    (
                        vec![
                            round_vertex(c0, n0),
                            round_vertex(c0, n1),
                            round_vertex(c1, n1),
                            round_vertex(c1, n0),
                        ],
                        rect(domain_rect())?,
                    )
                };
                let parity = if (n1 + 1) % 3 == axial { 1. } else { -1. };
                let reversed = parity * sign(c0, n0) * sign(c0, n1) < 0.;
                faces.push(keyed_face(
                    (7 + 4 * axial + 2 * side0 + side1) as u64,
                    surface,
                    curves,
                    &vertices,
                    reversed,
                )?);
            }
        }
    }
    // In the positive octant the stereographic map is
    // (2u, 2v, 1-u²-v²)/(1+u²+v²), over u²+v²<=1.
    // Homogeneous Bernstein coefficients are exact on [0,1]^2.
    // The Jacobian never vanishes there, even at the pole and equator.
    for c in 0..8 {
        let center = corner_point(low, high, c);
        let mut poles = Vec::with_capacity(9);
        let mut weights = Vec::with_capacity(9);
        for j in 0..3 {
            for i in 0..3 {
                let q = f64::from(i == 2) + f64::from(j == 2);
                let weight = 1. + q;
                let numer = [i as f64, j as f64, 1. - q];
                poles.push(std::array::from_fn(|n| {
                    center[n] + r * sign(c, n) * numer[n] / weight
                }));
                weights.push(weight);
            }
        }
        let surface = Surface::new(axis(2)?, axis(2)?, poles, weights)
            .map_err(|_| SolidFilletError::Geometry)?;
        let quarter = UvCurve::new(
            axis(2)?,
            vec![[1., 0.], [1., 1.], [0., 1.]],
            vec![1., W, 1.],
        )
        .map_err(|_| SolidFilletError::Geometry)?;
        let (left, right) = quarter
            .split_bezier(0.5)
            .map_err(|_| SolidFilletError::Geometry)?;
        let curves = vec![
            line([0., 0.], [1., 0.])?,
            left,
            right,
            line([0., 1.], [0., 0.])?,
        ];
        let vertices = [
            round_vertex(c, 2),
            round_vertex(c, 0),
            mid_vertex(c),
            round_vertex(c, 1),
        ];
        let reversed = sign(c, 0) * sign(c, 1) * sign(c, 2) < 0.;
        faces.push(keyed_face(
            (19 + c) as u64,
            surface,
            curves,
            &vertices,
            reversed,
        )?);
    }
    Ok(faces)
}

fn exact_oriented_trim(f: &NativeSewFace, reference: &[UvCurve], reversed: bool) -> bool {
    let [ring] = f.region.loops() else {
        return false;
    };
    if f.reversed == reversed {
        super::directed_loop_offset(ring, reference).is_some()
    } else {
        // STEP encodes reversed face traversal using reversed original
        // pcurves rather than a separate native face reversal flag.
        let opposite = reference
            .iter()
            .rev()
            .map(UvCurve::reversed_bezier)
            .collect::<std::result::Result<Vec<_>, _>>();
        opposite.is_ok_and(|r| super::directed_loop_offset(ring, &r).is_some())
    }
}

/// Re-derive the exact native rounded-box profile from all stored supports
/// and directed trims. No transient operator marker or shape metadata is used.
pub(crate) fn exact_world_box_refined_order(
    shell: &NativeHoledTrimShell,
) -> Option<Vec<NativeSewFace>> {
    use crate::intersection::{
        validate_low_degree_interval_seam, validate_paired_pcurves, PcurveError,
    };
    if shell.faces().len() != 26
        || shell.edges().len() != 56
        || shell.vertex_count() != 32
        || shell.genus() != 0
        || shell.euler_characteristic() != 2
    {
        return None;
    }
    let planes: Vec<_> = shell
        .faces()
        .iter()
        .filter(|f| {
            let s = f.region.surface();
            s.axes().0.degree() == 1
                && s.axes().1.degree() == 1
                && s.poles().len() == 4
                && s.weights().iter().all(|w| *w == 1.)
        })
        .collect();
    if planes.len() != 6 {
        return None;
    }
    let (mut min, mut max) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in planes.iter().flat_map(|f| f.region.surface().poles()) {
        for k in 0..3 {
            min[k] = min[k].min(p[k]);
            max[k] = max[k].max(p[k]);
        }
    }
    let source = source_box_faces(min, max).ok()?;
    let mut radii = Vec::new();
    for f in &source {
        let actual = planes
            .iter()
            .find(|p| p.region.surface() == f.region.surface())?;
        if actual.region.loops().len() != 1 {
            return None;
        }
        let p = f.region.surface().poles();
        let lengths = [crate::distance(p[0], p[1]), crate::distance(p[0], p[2])];
        for uv in actual.region.loops()[0].iter().flat_map(UvCurve::poles) {
            for k in 0..2 {
                radii.push(uv[k].min(1. - uv[k]) * lengths[k]);
            }
        }
    }
    // Some exact charts recover r more accurately from a world-space control.
    for f in shell.faces() {
        for p in f.region.surface().poles() {
            for k in 0..3 {
                radii.push((p[k] - min[k]).abs().min((max[k] - p[k]).abs()));
            }
        }
    }
    radii.retain(|r| r.is_finite() && *r > 1e-4 && (0..3).all(|k| max[k] - min[k] - 2. * r > 1e-4));
    radii.sort_by(f64::total_cmp);
    radii.dedup_by(|a, b| a.to_bits() == b.to_bits());
    if radii.len() > 128 {
        return None;
    }
    let (order, canonical) = radii.into_iter().find_map(|r| {
        // Reject candidates on the six affine rectangles before generating
        // the other twenty exact rational regions.
        for (i, src) in source.iter().enumerate() {
            let normal = i / 2;
            let u = (normal + 1) % 3;
            let v = (normal + 2) % 3;
            let a = r / (max[u] - min[u]);
            let b = r / (max[v] - min[v]);
            let expected = rect([[a, b], [1. - a, b], [1. - a, 1. - b], [a, 1. - b]]).ok()?;
            let actual = planes
                .iter()
                .find(|f| f.region.surface() == src.region.surface())?;
            if !exact_oriented_trim(actual, &expected, src.reversed) {
                return None;
            }
        }
        let expected = all_edges_faces(min, max, r, &source).ok()?;
        let mut order = Vec::with_capacity(26);
        for e in &expected {
            let mut matching = shell.faces().iter().filter(|f| {
                f.region.surface() == e.region.surface()
                    && exact_oriented_trim(f, &e.region.loops()[0], e.reversed)
            });
            let f = matching.next()?;
            if matching.next().is_some() || order.contains(&f) {
                return None;
            }
            order.push(f);
        }
        Some((order, expected))
    })?;
    // Independently reprove every whole seam; refine only when at least one
    // original ordinary certificate needed the bounded interval alternative.
    let mut fallback = false;
    for edge in shell.edges() {
        let [mut a, mut b] = edge.uses;
        let ia = order.iter().position(|f| f.id == a.face_id)?;
        let ib = order.iter().position(|f| f.id == b.face_id)?;
        let (fa, fb) = if ia < ib {
            (order[ia], order[ib])
        } else {
            std::mem::swap(&mut a, &mut b);
            (order[ib], order[ia])
        };
        let ca = fa.region.loops()[0].get(a.arc_index)?;
        let cb = fb.region.loops()[0].get(b.arc_index)?;
        let reversed;
        let cb = if fa.arcs.get(a.arc_index)?.vertices == fb.arcs.get(b.arc_index)?.vertices {
            cb
        } else {
            reversed = cb.reversed_bezier().ok()?;
            &reversed
        };
        let sa = fa.region.surface();
        let sb = fb.region.surface();
        match validate_paired_pcurves(sa, sb, ca, cb, SEAM) {
            Ok(_) => (),
            Err(PcurveError::Tolerance {
                max_sample_gap_mm, ..
            }) if max_sample_gap_mm <= SEAM => {
                validate_low_degree_interval_seam(sa, sb, ca, cb, SEAM).ok()?;
                fallback = true;
            }
            Err(_) => return None,
        }
    }
    // The canonical integration view is geometry-equal to every stored
    // original support and directed pcurve, with only ordering normalized.
    fallback.then_some(canonical)
}

impl OrthogonalBoxSolid {
    pub fn new(min: P, max: P) -> Result<Self> {
        let faces = source_box_faces(min, max)?;
        let shell =
            sew_closed_native_region_shell(&faces, SEAM).map_err(|_| SolidFilletError::Sewing)?;
        Ok(Self { min, max, shell })
    }

    pub fn shell(&self) -> &NativeHoledTrimShell {
        &self.shell
    }

    /// Replace all sharp edges and vertices simultaneously. The exact result
    /// is the radius-r Euclidean parallel body of the inset orthogonal box.
    /// Unlike a pole-degenerate spherical tensor patch, each corner is a
    /// regular stereographic rational biquadratic quarter-disk trim.
    pub fn fillet_all_edges(&self, r: f64) -> Result<BoxFillet> {
        let faces = all_edges_faces(self.min, self.max, r, self.shell.faces())?;
        let size: P = std::array::from_fn(|i| self.max[i] - self.min[i]);
        let shell = sew_closed_native_low_degree_box_fillet_shell(&faces, SEAM)
            .map_err(|_| SolidFilletError::Sewing)?;
        let m = measure_shell(&shell).map_err(|_| SolidFilletError::Measurement)?;
        let [a, b, c] = size.map(|s| s - 2. * r);
        let pi = std::f64::consts::PI;
        let volume = a * b * c
            + 2. * r * (a * b + a * c + b * c)
            + pi * r * r * (a + b + c)
            + 4. * pi * r * r * r / 3.;
        let area = 2. * (a * b + a * c + b * c) + 2. * pi * r * (a + b + c) + 4. * pi * r * r;
        if !m.volume_mm3.is_finite()
            || m.volume_mm3 <= 0.
            || (m.volume_mm3 - volume).abs() > 1e-7 * volume.max(1.)
            || !m.area_mm2.is_finite()
            || (m.area_mm2 - area).abs() > 1e-7 * area.max(1.)
        {
            return Err(SolidFilletError::Measurement);
        }
        Ok(BoxFillet {
            original: self.clone(),
            shell,
        })
    }
}

mod parallel;

mod top_chain;

mod variable_top_edge;
