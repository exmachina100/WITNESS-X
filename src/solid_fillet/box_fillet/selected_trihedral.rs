//! Native simultaneous equal-radius rolling blends on the three box edges
//! incident at a selected corner, retaining the opposite original planes.
use super::{
    axis, keyed_face, line, mid_vertex, rect, round_vertex, sign, BoxFillet, OrthogonalBoxSolid,
    Result, SolidFilletError, P, SEAM, UV, W,
};
use crate::{
    nurbs::Surface,
    sewing::{sew_closed_native_region_shell, NativeHoledTrimShell, NativeSewFace, NativeSewUse},
    shell_boolean::measure_shell,
    trim::UvCurve,
};

fn bit(c: usize, i: usize) -> usize {
    (c >> i) & 1
}

/// Transform a canonical high-high-high UV loop into the existing original
/// plane chart. Reflect coordinates as needed, then repair loop direction
/// (not face orientation). Exact rational basis and traversal are preserved.
fn reflected_loop(
    curves: Vec<UvCurve>,
    mut vertices: Vec<u64>,
    mask: usize,
    u: usize,
    v: usize,
) -> Result<(Vec<UvCurve>, Vec<u64>)> {
    let map = |p: UV| {
        [
            if bit(mask, u) == 1 { 1. - p[0] } else { p[0] },
            if bit(mask, v) == 1 { 1. - p[1] } else { p[1] },
        ]
    };
    let mut curves = curves
        .into_iter()
        .map(|c| {
            UvCurve::new(
                c.axis().clone(),
                c.poles().iter().copied().map(map).collect(),
                c.weights().to_vec(),
            )
            .map_err(|_| SolidFilletError::Geometry)
        })
        .collect::<Result<Vec<_>>>()?;
    if bit(mask, u) != bit(mask, v) {
        curves = curves
            .into_iter()
            .rev()
            .map(|c| c.reversed_bezier().map_err(|_| SolidFilletError::Geometry))
            .collect::<Result<Vec<_>>>()?;
        vertices[1..].reverse();
    }
    Ok((curves, vertices))
}

fn source_planes(
    source: &OrthogonalBoxSolid,
    corner: usize,
    radius: f64,
    size: P,
) -> Result<Vec<NativeSewFace>> {
    let mask = 7 ^ corner;
    let mut faces = Vec::with_capacity(6);
    for n in 0..3 {
        let u = (n + 1) % 3;
        let v = (n + 2) % 3;
        let a = radius / size[u];
        let b = radius / size[v];
        for side in 0..2 {
            let id = 2 * n + side + 1;
            let src = &source.shell.faces()[id - 1];
            let (curves, vertices) = if side == bit(corner, n) {
                // the selected face is a rectangle inset at precisely
                // the two selected edges; other original edges retained.
                let base = 1 << n;
                let vertices = vec![
                    (base ^ mask) as u64 + 1,
                    round_vertex((base | (1 << u)) ^ mask, n),
                    round_vertex(7 ^ mask, n),
                    round_vertex((base | (1 << v)) ^ mask, n),
                ];
                (
                    rect([[0., 0.], [1. - a, 0.], [1. - a, 1. - b], [0., 1. - b]])?,
                    vertices,
                )
            } else {
                // the opposite original plane is a rectangle with just
                // its selected diagonal corner replaced by a true arc.
                // Its rational parameter is chosen to agree with the
                // corresponding quarter-cylinder band end.
                let c = corner ^ (1 << n);
                let (n0, _n1) = if n == 2 { (0, 1) } else { (2, 1 - n) };
                let weights = if n == 2 {
                    vec![1., W, 1.]
                } else if u == n0 {
                    vec![1., 1., 2.]
                } else {
                    vec![2., 1., 1.]
                };
                let q = UvCurve::new(
                    axis(2)?,
                    vec![[1., 1. - b], [1., 1.], [1. - a, 1.]],
                    weights,
                )
                .map_err(|_| SolidFilletError::Geometry)?;
                let mut curves = vec![line([0., 0.], [1., 0.])?, line([1., 0.], [1., 1. - b])?];
                let mut vertices = vec![
                    mask as u64 + 1,
                    ((1 << u) ^ mask) as u64 + 1,
                    round_vertex(c, u),
                ];
                if n == 2 {
                    let (a, b) = q
                        .split_bezier(0.5)
                        .map_err(|_| SolidFilletError::Geometry)?;
                    curves.extend([a, b]);
                    vertices.push(mid_vertex(c));
                } else {
                    curves.push(q);
                }
                curves.extend([line([1. - a, 1.], [0., 1.])?, line([0., 1.], [0., 0.])?]);
                vertices.extend([round_vertex(c, v), ((1 << v) ^ mask) as u64 + 1]);
                (curves, vertices)
            };
            let (curves, vertices) = reflected_loop(curves, vertices, mask, u, v)?;
            faces.push(keyed_face(
                src.id,
                src.region.surface().clone(),
                curves,
                &vertices,
                src.reversed,
            )?);
        }
    }
    Ok(faces)
}
fn three_bands(
    source: &OrthogonalBoxSolid,
    corner: usize,
    r: f64,
    inset: P,
) -> Result<Vec<NativeSewFace>> {
    let mut faces = Vec::with_capacity(3);
    for axial in 0..3 {
        let (n0, n1) = if axial == 2 { (0, 1) } else { (2, 1 - axial) };
        let c0 = corner & !(1 << axial);
        let c1 = c0 | (1 << axial);
        let mut poles = Vec::with_capacity(6);
        let mut weights = Vec::with_capacity(6);
        for c in [c0, c1] {
            let mut center = inset;
            if c != corner {
                center[axial] = if bit(c, axial) == 0 {
                    source.min[axial]
                } else {
                    source.max[axial]
                };
            }
            for offset in [(1., 0.), (1., 1.), (0., 1.)] {
                let mut p = center;
                p[n0] += sign(c, n0) * r * offset.0;
                p[n1] += sign(c, n1) * r * offset.1;
                poles.push(p);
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
                rect([[0., 0.], [1., 0.], [1., 1.], [0., 1.]])?,
            )
        };
        let parity = if (n1 + 1) % 3 == axial { 1. } else { -1. };
        let reversed = parity * sign(corner, n0) * sign(corner, n1) < 0.;
        faces.push(keyed_face(
            (7 + axial) as u64,
            surface,
            curves,
            &vertices,
            reversed,
        )?);
    }
    Ok(faces)
}
fn sphere_corner(c: usize, r: f64, center: P) -> Result<NativeSewFace> {
    // Same pole-regular stereographic quarter disk as the independently
    // verified all-edge corner; no collapsed spherical pole or miter.
    let mut poles = Vec::with_capacity(9);
    let mut weights = Vec::with_capacity(9);
    for j in 0..3 {
        for i in 0..3 {
            let q = f64::from(i == 2) + f64::from(j == 2);
            let w = 1. + q;
            let numer = [i as f64, j as f64, 1. - q];
            poles.push(std::array::from_fn(|n| {
                center[n] + r * sign(c, n) * numer[n] / w
            }));
            weights.push(w);
        }
    }
    let surface =
        Surface::new(axis(2)?, axis(2)?, poles, weights).map_err(|_| SolidFilletError::Geometry)?;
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
    keyed_face(
        10,
        surface,
        curves,
        &vertices,
        sign(c, 0) * sign(c, 1) * sign(c, 2) < 0.,
    )
}

fn signed_normal(shell: &NativeHoledTrimShell, usage: NativeSewUse, t: f64) -> Result<P> {
    let f = shell
        .faces()
        .iter()
        .find(|f| f.id == usage.face_id)
        .ok_or(SolidFilletError::Sewing)?;
    let (ring, index) = shell
        .ring_arc(usage.face_id, usage.arc_index)
        .ok_or(SolidFilletError::Sewing)?;
    let c = &f.region.loops()[ring][index];
    let [lo, hi] = c.axis().domain();
    let t = if f.arcs[usage.arc_index].vertices == usage.vertices {
        t
    } else {
        1. - t
    };
    let uv = c
        .jet(lo + (hi - lo) * t)
        .map_err(|_| SolidFilletError::Geometry)?[0];
    let j = f
        .region
        .surface()
        .jet_ordered(uv[0], uv[1], 1)
        .map_err(|_| SolidFilletError::Geometry)?;
    let n = crate::cross(j[1][0], j[0][1]);
    let length = crate::norm(n);
    if !length.is_finite() || length <= 0. {
        return Err(SolidFilletError::Geometry);
    }
    Ok(n.map(|x| if f.reversed { -x / length } else { x / length }))
}
/// Analytic law is exact for the ideal rational sphere/cylinder/plane
/// supports. On the stored rounded native result independently check
/// signed orientation/tangency at all selected original and corner seam
/// stations before returning; the actual whole lift guard remains sewing.
fn check_tangent_seams(shell: &NativeHoledTrimShell, corner: usize) -> Result<()> {
    let mut sphere = std::collections::BTreeSet::new();
    let mut planes = std::collections::BTreeSet::new();
    let mut count = 0;
    for e in shell.edges() {
        let [a, b] = e.uses.map(|x| x.face_id);
        let (f, g) = (a.min(b), a.max(b));
        let tangent = if (7..=9).contains(&f) && g == 10 {
            sphere.insert(f);
            true
        } else if f <= 6 && (7..=9).contains(&g) {
            let axial = (g - 7) as usize;
            let n = ((f - 1) / 2) as usize;
            if n != axial && ((f - 1) % 2) as usize == bit(corner, n) {
                planes.insert((f, g));
                true
            } else {
                false
            }
        } else {
            false
        };
        if !tangent {
            continue;
        }
        count += 1;
        for i in 0..=16 {
            let t = i as f64 / 16.;
            let a = signed_normal(shell, e.uses[0], t)?;
            let b = signed_normal(shell, e.uses[1], 1. - t)?;
            let d: f64 = a.into_iter().zip(b).map(|(x, y)| x * y).sum();
            let angle = crate::norm(crate::cross(a, b)).atan2(d).to_degrees();
            if !angle.is_finite() || angle > 0.1 {
                return Err(SolidFilletError::Geometry);
            }
        }
    }
    if count != 10 || sphere.len() != 3 || planes.len() != 6 {
        return Err(SolidFilletError::Sewing);
    }
    Ok(())
}

impl OrthogonalBoxSolid {
    /// Simultaneously fillet the three mutually perpendicular edges
    /// incident at one selected corner, with the same positive circular
    /// radius. Corner bits 0,1,2 choose max X,Y,Z; unset bits choose min.
    /// Exactly one smooth spherical octant and three quarter cylinders;
    /// the opposite ends terminate on the original unselected planes.
    /// Original six supports and unaffected original vertex/edge IDs are
    /// retained. This is not a heterogeneous/variable-radius corner law.
    pub fn fillet_corner_edges(&self, corner: usize, r: f64) -> Result<BoxFillet> {
        let size: P = std::array::from_fn(|i| self.max[i] - self.min[i]);
        if corner >= 8 || !r.is_finite() || r <= 1e-4 || size.iter().any(|s| s - r <= 1e-4) {
            return Err(SolidFilletError::InvalidInput);
        }
        let inset: P = std::array::from_fn(|n| {
            if bit(corner, n) == 1 {
                self.max[n] - r
            } else {
                self.min[n] + r
            }
        });
        // Conservative positional-conditioning gate before reconstructing
        // native arcs, derived using the existing world stitch budget.
        // No near-unrepresentable inset or hidden radius substitution.
        for n in 0..3 {
            let bound = if bit(corner, n) == 1 {
                self.max[n]
            } else {
                self.min[n]
            };
            if !(inset[n] > self.min[n] && inset[n] < self.max[n])
                || ((bound - inset[n]).abs() - r).abs() > SEAM / 16.
                || self.min[n].abs().max(self.max[n].abs()).max(size[n]) * f64::EPSILON * 128.
                    > SEAM
            {
                return Err(SolidFilletError::Geometry);
            }
        }
        let mut faces = source_planes(self, corner, r, size)?;
        faces.extend(three_bands(self, corner, r, inset)?);
        faces.push(sphere_corner(corner, r, inset)?);
        let shell =
            sew_closed_native_region_shell(&faces, SEAM).map_err(|_| SolidFilletError::Sewing)?;
        if shell.genus() != 0
            || shell.euler_characteristic() != 2
            || shell.faces().len() != 10
            || shell.edges().len() != 23
            || shell.vertex_count() != 15
        {
            return Err(SolidFilletError::Sewing);
        }
        check_tangent_seams(&shell, corner)?;
        // In positive local coordinates partition the box into unchanged
        // blocks, three selected edge strips length Li-r, and the shared
        // corner cube. Each strip retains an exact quarter disk, the cube
        // retains one exact sphere octant. This defines a single embedded
        // bounded family without a generic self-intersection assertion.
        let [a, b, c] = size;
        let pi = std::f64::consts::PI;
        let l = a + b + c - 3. * r;
        let v = a * b * c - (1. - pi / 4.) * r * r * l - (1. - pi / 6.) * r.powi(3);
        let area =
            (a - r) * (b - r) + (a - r) * (c - r) + (b - r) * (c - r) + a * b + a * c + b * c
                - 3. * r * r * (1. - pi / 4.)
                + pi * r * l / 2.
                + pi * r * r / 2.;
        let m = measure_shell(&shell).map_err(|_| SolidFilletError::Measurement)?;
        if !v.is_finite()
            || v <= 0.
            || !area.is_finite()
            || area <= 0.
            || !m.volume_mm3.is_finite()
            || m.volume_mm3 <= 0.
            || (m.volume_mm3 - v).abs() > 1e-7 * v.max(1.)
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
