//! Exact rational rolling radius across all twelve edges of an admitted box.
use super::{axis, face, line, Result, SolidFilletError, P, SEAM, UV, W};
use crate::{
    nurbs::Surface,
    sewing::{sew_closed_native_region_shell, NativeHoledTrimShell, NativeSewFace},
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

impl OrthogonalBoxSolid {
    pub fn new(min: P, max: P) -> Result<Self> {
        if min.iter().chain(&max).any(|v| !v.is_finite())
            || (0..3).any(|n| max[n] - min[n] <= 1e-4 || !(max[n] - min[n]).is_finite())
        {
            return Err(SolidFilletError::InvalidInput);
        }
        let mut faces = Vec::with_capacity(6);
        for normal in 0..3 {
            for side in 0..2 {
                let corners = plane_vertices(normal, side);
                let points = [corners[0], corners[1], corners[3], corners[2]]
                    .map(|c| corner_point(min, max, c));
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
        let size: P = std::array::from_fn(|i| self.max[i] - self.min[i]);
        if !r.is_finite() || r <= 1e-4 || size.iter().any(|s| s - 2. * r <= 1e-4) {
            return Err(SolidFilletError::InvalidInput);
        }
        let low = self.min.map(|x| x + r);
        let high = self.max.map(|x| x - r);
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
        let shell =
            sew_closed_native_region_shell(&faces, SEAM).map_err(|_| SolidFilletError::Sewing)?;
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

mod nonlinear_rolling;
pub use nonlinear_rolling::{
    NonlinearContactError, NonlinearContactEvidence, NonlinearRollingEnvelope,
};

mod selected_trihedral;
