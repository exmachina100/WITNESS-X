//! Native closed parallel normal layer on a verified conical frustum.
use super::{
    build_native_right_circular_frustum,
    slab_partial::{exact_add, exact_mul, exact_sub},
    EmbeddedNativeFrustum, NativeFrustumError, Positive,
};
use crate::{
    cross, distance, norm,
    nurbs::{Axis, Surface},
    sewing::{
        sew_closed_native_trim_shell, NativeSewArc, NativeSewError, NativeSewFace, NativeTrimShell,
    },
    trim::FreeTrimRegion,
    Error, Point,
};

#[derive(Clone, Debug, PartialEq)]
pub enum FrustumWallError {
    InvalidInput,
    SourceMismatch,
    Collapse,
    InexactArithmetic,
    Geometry(Error),
    Source(NativeFrustumError),
    Sewing(NativeSewError),
    Residual,
}
impl From<Error> for FrustumWallError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl From<NativeSewError> for FrustumWallError {
    fn from(e: NativeSewError) -> Self {
        Self::Sewing(e)
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct NativeFrustumWall {
    original: EmbeddedNativeFrustum,
    shell: NativeTrimShell,
    pub radial_steps_mm: [f64; 2],
    pub signed_normal_distances_mm: [f64; 2],
    pub stations: usize,
    pub max_true_normal_gap_mm: f64,
    pub max_thickness_gap_mm: f64,
    volume_bounds_mm3: [f64; 2],
}
impl NativeFrustumWall {
    pub fn original(&self) -> &EmbeddedNativeFrustum {
        &self.original
    }
    pub fn shell(&self) -> &NativeTrimShell {
        &self.shell
    }
    pub fn enclosure_verified(&self) -> bool {
        true
    }
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume_bounds_mm3
    }
    /// Output lateral face to original immutable side ID, plus native V reversal.
    /// Endpoint transition faces have no original lateral source support.
    pub fn original_side(&self, id: u64) -> Option<(u64, bool)> {
        match id {
            5..=8 => Some((id - 2, false)),
            13..=16 => Some((id - 10, true)),
            _ => None,
        }
    }
}

const Q: [[f64; 2]; 9] = [
    [1., 0.],
    [1., 1.],
    [0., 1.],
    [-1., 1.],
    [-1., 0.],
    [-1., -1.],
    [0., -1.],
    [1., -1.],
    [1., 0.],
];
type R<T> = Result<T, FrustumWallError>;
fn add(a: f64, b: f64) -> R<f64> {
    exact_add(a, b).ok_or(FrustumWallError::InexactArithmetic)
}
fn sub(a: f64, b: f64) -> R<f64> {
    exact_sub(a, b).ok_or(FrustumWallError::InexactArithmetic)
}
fn mul(a: f64, b: f64) -> R<f64> {
    exact_mul(a, b).ok_or(FrustumWallError::InexactArithmetic)
}
fn vertex(m: usize, i: usize) -> u64 {
    1 + (4 * (m % 4) + i % 4) as u64
}
fn circum(m: usize, i: usize) -> u64 {
    vertex(m, i)
}
fn along(m: usize, i: usize) -> u64 {
    16 + vertex(m, i)
}
fn world(source: &EmbeddedNativeFrustum, r: f64, z: f64, i: usize) -> R<Point> {
    let s = source.spec;
    let mut p = s.base_center_mm;
    for (k, component) in [
        mul(r, Q[i][0])?,
        mul(r, Q[i][1])?,
        mul(z, s.signed_height_mm.signum())?,
    ]
    .into_iter()
    .enumerate()
    {
        p[s.axes[k]] = add(p[s.axes[k]], component)?;
    }
    Ok(p)
}

/// Signed parallel normal layer using an exactly representable radial step d.
/// Its signed physical normal distance is d*sqrt(1+m²), where m is dr/dz.
/// The map (z,d)->(R0+m*z+d,z-m*d) is affine and bijective (det magnitude
/// 1+m²). Strictly positive radius over its rectangular parameter domain
/// proves the swept material volume embedded modulo the angular seam.
/// Endpoint caps follow the original end-ring normals, hence are conical
/// instead of incorrectly projecting offset endpoints onto fixed Z planes.
pub fn thicken_native_frustum_normal(
    original: &EmbeddedNativeFrustum,
    radial_steps_mm: [f64; 2],
) -> R<NativeFrustumWall> {
    use FrustumWallError::*;
    let s = original.spec;
    let [a, b] = radial_steps_mm;
    if !a.is_finite() || !b.is_finite() || a >= b {
        return Err(InvalidInput);
    }
    let source = build_native_right_circular_frustum(s).map_err(Source)?;
    if source != *original {
        return Err(SourceMismatch);
    }
    let l = s.signed_height_mm.abs();
    let delta = sub(s.terminal_radius_mm, s.base_radius_mm)?;
    let m = delta / l;
    if !m.is_finite() || mul(m, l)? != delta {
        return Err(InexactArithmetic);
    }
    let width = sub(b, a)?;
    let scale = m.hypot(1.);
    let signed_normal_distances_mm = [a * scale, b * scale];
    let min_radius = add(s.base_radius_mm.min(s.terminal_radius_mm), a)?;
    if min_radius <= 8. * s.position_tolerance_mm || width <= 8. * s.position_tolerance_mm {
        return Err(Collapse);
    }
    let meridian = [
        [add(s.base_radius_mm, a)?, mul(-m, a)?],
        [add(s.base_radius_mm, b)?, mul(-m, b)?],
        [add(s.terminal_radius_mm, b)?, add(l, mul(-m, b)?)?],
        [add(s.terminal_radius_mm, a)?, add(l, mul(-m, a)?)?],
    ];
    let mut faces = Vec::new();
    for k in 0..4 {
        for i in 0..4 {
            let src = original
                .shell()
                .faces()
                .iter()
                .find(|f| f.id == 3 + i as u64)
                .ok_or(SourceMismatch)?;
            let sf = src.region.surface();
            let mut poles = Vec::new();
            for [r, z] in [meridian[k], meridian[(k + 1) % 4]] {
                for j in 0..3 {
                    poles.push(world(original, r, z, 2 * i + j)?);
                }
            }
            let v = if k.is_multiple_of(2) {
                Axis::new(1, vec![0., 0., 1., 1.])?
            } else {
                sf.axes().1.clone()
            };
            let surface = Surface::new(sf.axes().0.clone(), v, poles, sf.weights().to_vec())?;
            let verts = [
                vertex(k, i),
                vertex(k, i + 1),
                vertex(k + 1, i + 1),
                vertex(k + 1, i),
            ];
            let edges = [circum(k, i), along(k, i + 1), circum(k + 1, i), along(k, i)];
            faces.push(NativeSewFace {
                id: 1 + (4 * k + i) as u64,
                region: FreeTrimRegion::untrimmed(surface)?,
                reversed: src.reversed,
                arcs: (0..4)
                    .map(|j| NativeSewArc {
                        edge_id: edges[j],
                        vertices: [verts[j], verts[(j + 1) % 4]],
                    })
                    .collect(),
            });
        }
    }
    let shell = sew_closed_native_trim_shell(&faces, s.position_tolerance_mm)?;
    if (
        shell.faces().len(),
        shell.edges().len(),
        shell.vertex_count(),
        shell.genus(),
    ) != (16, 32, 16, 1)
    {
        return Err(Residual);
    }
    let mut max_true_normal_gap_mm = 0.0_f64;
    let mut max_thickness_gap_mm = 0.0_f64;
    let mut stations = 0;
    for i in 0..4 {
        let original_face = &original.shell().faces()[2 + i];
        let outer_face = &shell.faces()[4 + i];
        let inner_face = &shell.faces()[12 + i];
        let sf = original_face.region.surface();
        let [lo, hi] = sf.axes().0.domain();
        for j in 0..=24 {
            let u = lo + (hi - lo) * j as f64 / 24.;
            for k in 0..=12 {
                let v = l * k as f64 / 12.;
                let jets = sf.jet_ordered(u, v, 1)?;
                let p = jets[0][0];
                let n = cross(jets[1][0], jets[0][1]);
                let mag = norm(n);
                if !mag.is_finite() || mag <= 0. {
                    return Err(Residual);
                }
                let n = n.map(|x| x / mag * if original_face.reversed { -1. } else { 1. });
                let q = inner_face.region.surface().jet_ordered(u, l - v, 0)?[0][0];
                let r = outer_face.region.surface().jet_ordered(u, v, 0)?[0][0];
                for (value, d) in [q, r].into_iter().zip(signed_normal_distances_mm) {
                    let expected = std::array::from_fn(|j| p[j] + d * n[j]);
                    max_true_normal_gap_mm = max_true_normal_gap_mm.max(distance(value, expected));
                }
                max_thickness_gap_mm =
                    max_thickness_gap_mm.max((distance(q, r) - width * scale).abs());
                stations += 1;
            }
        }
    }
    if max_true_normal_gap_mm > s.position_tolerance_mm
        || max_thickness_gap_mm > s.position_tolerance_mm
    {
        return Err(Residual);
    }
    // Radial integral over the exact meridian parallelogram:
    // π L (b-a)(1+m²)(R0+R1+a+b).
    let pi = Positive {
        lo: std::f64::consts::PI.next_down(),
        hi: std::f64::consts::PI.next_up(),
    };
    let slope = Positive::exact(m.abs());
    let det = Positive::exact(1.).add(slope.mul(slope));
    let radii = Positive::exact(meridian[0][0]).add(Positive::exact(meridian[2][0]));
    let volume = pi
        .mul(Positive::exact(l))
        .mul(Positive::exact(width))
        .mul(det)
        .mul(radii);
    if !volume.hi.is_finite() || volume.lo <= 0. {
        return Err(InexactArithmetic);
    }
    Ok(NativeFrustumWall {
        original: original.clone(),
        shell,
        radial_steps_mm,
        signed_normal_distances_mm,
        stations,
        max_true_normal_gap_mm,
        max_thickness_gap_mm,
        volume_bounds_mm3: [volume.lo, volume.hi],
    })
}
