//! Selective independent-radius rounds of parallel complete box edges.
use super::{
    corner_point, domain_rect, keyed_face, plane_vertices, rect, round_vertex, sign, BoxFillet,
    OrthogonalBoxSolid,
};
use crate::{
    nurbs::Surface,
    sewing::sew_closed_native_region_shell,
    shell_boolean::measure_shell,
    solid_fillet::{axis, line, Result, SolidFilletError, P, SEAM, UV, W},
    trim::UvCurve,
};

/// Increasing-XY (CCW) rectangle corner order, independent of face numbering.
const CORNERS: [usize; 4] = [0, 1, 3, 2];

fn corner_index(c: usize) -> usize {
    // Corner bits use X=1, Y=2; ignore the Z layer.
    match c & 3 {
        0 => 0,
        1 => 1,
        3 => 2,
        _ => 3,
    }
}

fn entry_axis(k: usize) -> usize {
    // Incoming west/east sides have fixed X; incoming south/north have fixed Y.
    k % 2
}

fn exit_axis(k: usize) -> usize {
    1 - entry_axis(k)
}

fn contact_vertex(c: usize, n: usize, radii: &[Option<f64>; 4]) -> u64 {
    if radii[corner_index(c)].is_some() {
        round_vertex(c, n)
    } else {
        c as u64 + 1
    }
}

fn contact_point(min: P, max: P, c: usize, normal: usize, radii: &[Option<f64>; 4]) -> P {
    let mut p = corner_point(min, max, c);
    if let Some(r) = radii[corner_index(c)] {
        let tangent = 1 - normal;
        p[tangent] -= r * sign(c, tangent);
    }
    p
}

impl OrthogonalBoxSolid {
    /// Simultaneously round any nonempty subset of the four complete Z-directed
    /// box edges with independently specified constant rolling radii in mm.
    /// Radius slots are XY corners (min,min), (max,min), (max,max), (min,max)
    /// in counterclockwise order, with None denoting an untouched sharp edge.
    ///
    /// The closed result extrudes a convex exact circular/linear section.
    /// Rounded edges terminate on the unmodified planar end-cap supports,
    /// whose boundaries are explicitly retrimmed; no other edges are rounded.
    pub fn fillet_parallel_z_edges(&self, radii: [Option<f64>; 4]) -> Result<BoxFillet> {
        let size: P = std::array::from_fn(|i| self.max[i] - self.min[i]);
        if radii.iter().all(Option::is_none)
            || radii
                .iter()
                .flatten()
                .any(|r| !r.is_finite() || *r <= 1e-4 || size[0] - r <= 1e-4 || size[1] - r <= 1e-4)
        {
            return Err(SolidFilletError::InvalidInput);
        }
        // Each original horizontal side must retain a positive straight
        // section. Opposite corner cut triangles occupy disjoint sum/difference
        // coordinate halfspaces because each radius is below both dimensions.
        for k in 0..4 {
            let sum = radii[k].unwrap_or(0.) + radii[(k + 1) % 4].unwrap_or(0.);
            if size[k % 2] - sum <= 1e-4 {
                return Err(SolidFilletError::InvalidInput);
            }
        }
        let mut faces = Vec::with_capacity(10);
        for n in 0..2 {
            let u = (n + 1) % 3;
            let v = (n + 2) % 3;
            for side in 0..2 {
                let id = 2 * n + side + 1;
                let cs = plane_vertices(n, side);
                let uv = cs.map(|c| {
                    let p = contact_point(self.min, self.max, c, n, &radii);
                    [
                        (p[u] - self.min[u]) / size[u],
                        (p[v] - self.min[v]) / size[v],
                    ]
                });
                let vertices = cs.map(|c| contact_vertex(c, n, &radii));
                let source = &self.shell.faces()[id - 1];
                faces.push(keyed_face(
                    source.id,
                    source.region.surface().clone(),
                    rect(uv)?,
                    &vertices,
                    source.reversed,
                )?);
            }
        }
        for layer in [0, 4] {
            let mut curves = Vec::with_capacity(8);
            let mut vertices = Vec::with_capacity(8);
            let to_uv = |p: P| -> UV {
                [
                    (p[0] - self.min[0]) / size[0],
                    (p[1] - self.min[1]) / size[1],
                ]
            };
            for k in 0..4 {
                let c = CORNERS[k] | layer;
                let next = CORNERS[(k + 1) % 4] | layer;
                let entry = contact_point(self.min, self.max, c, entry_axis(k), &radii);
                let exit = contact_point(self.min, self.max, c, exit_axis(k), &radii);
                if radii[k].is_some() {
                    curves.push(
                        UvCurve::new(
                            axis(2)?,
                            vec![
                                to_uv(entry),
                                to_uv(corner_point(self.min, self.max, c)),
                                to_uv(exit),
                            ],
                            vec![1., W, 1.],
                        )
                        .map_err(|_| SolidFilletError::Geometry)?,
                    );
                    vertices.push(contact_vertex(c, entry_axis(k), &radii));
                }
                vertices.push(contact_vertex(c, exit_axis(k), &radii));
                let next_entry =
                    contact_point(self.min, self.max, next, entry_axis((k + 1) % 4), &radii);
                curves.push(line(to_uv(exit), to_uv(next_entry))?);
            }
            let source = &self.shell.faces()[if layer == 0 { 4 } else { 5 }];
            faces.push(keyed_face(
                source.id,
                source.region.surface().clone(),
                curves,
                &vertices,
                source.reversed,
            )?);
        }
        for (k, &c) in CORNERS.iter().enumerate() {
            if radii[k].is_none() {
                continue;
            }
            let mut poles = Vec::with_capacity(6);
            for corner in [c, c | 4] {
                poles.push(contact_point(
                    self.min,
                    self.max,
                    corner,
                    entry_axis(k),
                    &radii,
                ));
                poles.push(corner_point(self.min, self.max, corner));
                poles.push(contact_point(
                    self.min,
                    self.max,
                    corner,
                    exit_axis(k),
                    &radii,
                ));
            }
            let s = Surface::new(axis(2)?, axis(1)?, poles, vec![1., W, 1., 1., W, 1.])
                .map_err(|_| SolidFilletError::Geometry)?;
            // Increasing angular UV follows the CCW section. Increasing
            // axial UV follows +Z, making Su×Sv the outward normal.
            let vertices = [
                contact_vertex(c, entry_axis(k), &radii),
                contact_vertex(c, exit_axis(k), &radii),
                contact_vertex(c | 4, exit_axis(k), &radii),
                contact_vertex(c | 4, entry_axis(k), &radii),
            ];
            faces.push(keyed_face(
                7 + k as u64,
                s,
                rect(domain_rect())?,
                &vertices,
                false,
            )?);
        }
        let shell =
            sew_closed_native_region_shell(&faces, SEAM).map_err(|_| SolidFilletError::Sewing)?;
        let m = measure_shell(&shell).map_err(|_| SolidFilletError::Measurement)?;
        let pi = std::f64::consts::PI;
        let section =
            size[0] * size[1] - (1. - pi / 4.) * radii.iter().flatten().map(|r| r * r).sum::<f64>();
        let perimeter =
            2. * (size[0] + size[1]) - (2. - pi / 2.) * radii.iter().flatten().sum::<f64>();
        let volume = section * size[2];
        let area = 2. * section + perimeter * size[2];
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
