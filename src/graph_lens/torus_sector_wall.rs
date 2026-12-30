//! Connected closed material wall over one to three exact angular torus
//! quarters, with real annular end-cap quadrant faces.
use super::{
    thicken_native_torus_layer, EmbeddedNativeTorusLayer, NativeRationalRevolve,
    NativeRationalRevolveSpec, Positive, TorusLayerSpec, TorusNormalOffsetError,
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
pub enum TorusSectorError {
    InvalidSector,
    SourceMismatch,
    Offset(TorusNormalOffsetError),
    Geometry(Error),
    Sewing(NativeSewError),
    Residual,
}
impl From<TorusNormalOffsetError> for TorusSectorError {
    fn from(e: TorusNormalOffsetError) -> Self {
        Self::Offset(e)
    }
}
impl From<Error> for TorusSectorError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl From<NativeSewError> for TorusSectorError {
    fn from(e: NativeSewError) -> Self {
        Self::Sewing(e)
    }
}
type R<T> = Result<T, TorusSectorError>;
#[derive(Clone, Debug, PartialEq)]
pub struct NativeTorusSectorWall {
    original: NativeRationalRevolve,
    shell: NativeTrimShell,
    source_sides: Vec<Option<(u64, bool)>>,
    pub start_quadrant: usize,
    pub quadrant_count: usize,
    pub source_stations: usize,
    pub max_true_normal_gap_mm: f64,
    pub max_thickness_gap_mm: f64,
    pub max_cap_plane_gap_mm: f64,
    pub max_cap_normal_angle_deg: f64,
    volume_bounds_mm3: [f64; 2],
}
impl NativeTorusSectorWall {
    pub fn original(&self) -> &NativeRationalRevolve {
        &self.original
    }
    pub fn shell(&self) -> &NativeTrimShell {
        &self.shell
    }
    pub fn enclosure_verified(&self) -> bool {
        true
    }
    pub fn original_side(&self, id: u64) -> Option<(u64, bool)> {
        let idx = usize::try_from(id.checked_sub(1)?).ok()?;
        self.source_sides.get(idx).copied().flatten()
    }
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume_bounds_mm3
    }
}
fn face(shell: &NativeTrimShell, m: usize, a: usize) -> R<&NativeSewFace> {
    let id = 1 + (4 * m + a) as u64;
    shell
        .faces()
        .iter()
        .find(|f| f.id == id)
        .ok_or(TorusSectorError::SourceMismatch)
}
fn cap_surface(layer: &EmbeddedNativeTorusLayer, m: usize, a: usize, end: bool) -> R<Surface> {
    use TorusSectorError::*;
    let inner = face(&layer.inner_material_shell, m, a)?;
    let outer = face(layer.outer_material_shell(), m, a)?;
    let x = inner.region.surface();
    let y = outer.region.surface();
    if x.axes() != y.axes()
        || x.weights() != y.weights()
        || x.axes().0.pole_count() != 3
        || x.axes().1.pole_count() != 3
    {
        return Err(SourceMismatch);
    }
    let start = if end { 6 } else { 0 };
    // The section cycle travels along outer surface, through terminal
    // annular cap outer->inner, along inner backwards, then base inner->outer.
    let (p, q) = if end { (y, x) } else { (x, y) };
    let poles = p.poles()[start..start + 3]
        .iter()
        .chain(&q.poles()[start..start + 3])
        .copied()
        .collect();
    let weights = p.weights()[start..start + 3]
        .iter()
        .chain(&q.weights()[start..start + 3])
        .copied()
        .collect::<Vec<_>>();
    let max = weights.iter().copied().fold(0., f64::max);
    let surface = Surface::new(
        x.axes().0.clone(),
        Axis::new(1, vec![0., 0., 1., 1.])?,
        poles,
        weights.clone(),
    )?;
    // Actual alternating meridian weights normalized by exact common gauge.
    if surface
        .weights()
        .iter()
        .zip(weights)
        .any(|(&a, b)| super::slab_partial::exact_mul(a, max) != Some(b))
    {
        return Err(SourceMismatch);
    }
    Ok(surface)
}
fn vertex(m: usize, k: usize, n: usize) -> u64 {
    1 + ((m % 4) * n + k % n) as u64
}
fn angular(m: usize, k: usize, n: usize) -> u64 {
    (4 * n) as u64 + vertex(m, k, n)
}
fn unit_normal(j: crate::Jet, reversed: bool) -> R<Point> {
    let n = cross(j[1][0], j[0][1]);
    let l = norm(n);
    if !l.is_finite() || l <= 0. {
        return Err(TorusSectorError::Residual);
    }
    Ok(n.map(|x| x / l * if reversed { -1. } else { 1. }))
}
fn angle(a: Point, b: Point) -> f64 {
    norm(cross(a, b))
        .atan2(a.into_iter().zip(b).map(|(x, y)| x * y).sum::<f64>())
        .to_degrees()
}
fn cap_direction(s: NativeRationalRevolveSpec, a: usize, end: bool) -> Point {
    let q = [[1., 0.], [0., 1.], [-1., 0.], [0., -1.]][a % 4];
    let sign = if end { 1. } else { -1. };
    let mut tangent = [0.; 3];
    tangent[s.axes[0]] = -q[1] * sign;
    tangent[s.axes[1]] = q[0] * f64::from(s.angular_sign) * sign;
    tangent
}
/// Keep a contiguous interval of 1..=3 original angular quadrants. Actual
/// radial offset torus sheets are trimmed at their existing native seams;
/// each endpoint uses four rational annular quadrant caps sharing exact
/// original meridian coefficients. In the region 0<ri<ro<R, azimuth is
/// unique on this interval (<2π), and meridian polar coordinates relative
/// to the centerline are unique except identified periodic seam. Therefore
/// the resulting connected closed genus-one material boundary is embedded.
pub fn thicken_native_torus_sector(
    original: &NativeRationalRevolve,
    source: NativeRationalRevolveSpec,
    spec: TorusLayerSpec,
    start_quadrant: usize,
    quadrant_count: usize,
) -> R<NativeTorusSectorWall> {
    use TorusSectorError::*;
    if start_quadrant >= 4 || !(1..=3).contains(&quadrant_count) {
        return Err(InvalidSector);
    }
    let layer = thicken_native_torus_layer(original, source, spec)?;
    let n = 2 * quadrant_count + 2;
    let mut faces = Vec::new();
    let mut source_sides = Vec::new();
    for m in 0..4 {
        for k in 0..n {
            let (region, reversed, from, to, origin) = if k < quadrant_count {
                let a = (start_quadrant + k) % 4;
                let f = face(layer.outer_material_shell(), m, a)?;
                (f.region.clone(), f.reversed, k, k + 1, Some((f.id, false)))
            } else if k == quadrant_count {
                let a = (start_quadrant + quadrant_count - 1) % 4;
                let f = face(layer.outer_material_shell(), m, a)?;
                (
                    FreeTrimRegion::untrimmed(cap_surface(&layer, m, a, true)?)?,
                    f.reversed,
                    k,
                    k + 1,
                    None,
                )
            } else if k < n - 1 {
                let a = (start_quadrant + n - 2 - k) % 4;
                let f = face(&layer.inner_material_shell, m, a)?;
                (f.region.clone(), f.reversed, k + 1, k, Some((f.id, true)))
            } else {
                let f = face(layer.outer_material_shell(), m, start_quadrant)?;
                (
                    FreeTrimRegion::untrimmed(cap_surface(&layer, m, start_quadrant, false)?)?,
                    f.reversed,
                    k,
                    0,
                    None,
                )
            };
            let verts = [
                vertex(m, from, n),
                vertex(m + 1, from, n),
                vertex(m + 1, to, n),
                vertex(m, to, n),
            ];
            let edges = [
                vertex(m, from, n),
                angular(m + 1, k, n),
                vertex(m, to, n),
                angular(m, k, n),
            ];
            faces.push(NativeSewFace {
                id: 1 + (m * n + k) as u64,
                region,
                reversed,
                arcs: (0..4)
                    .map(|j| NativeSewArc {
                        edge_id: edges[j],
                        vertices: [verts[j], verts[(j + 1) % 4]],
                    })
                    .collect(),
            });
            source_sides.push(origin);
        }
    }
    let shell = sew_closed_native_trim_shell(&faces, spec.position_tolerance_mm)?;
    if (
        shell.faces().len(),
        shell.edges().len(),
        shell.vertex_count(),
        shell.genus(),
    ) != (4 * n, 8 * n, 4 * n, 1)
    {
        return Err(Residual);
    }
    let mut source_stations = 0;
    let mut max_true_normal_gap_mm = 0.0_f64;
    let mut max_thickness_gap_mm = 0.0_f64;
    let mut max_cap_plane_gap_mm = 0.0_f64;
    let mut max_cap_normal_angle_deg = 0.0_f64;
    for m in 0..4 {
        for k in 0..quadrant_count {
            let a = (start_quadrant + k) % 4;
            let orig = face(&original.shell, m, a)?;
            let src = orig.region.surface();
            let outside = &shell.faces()[m * n + k];
            let inside = &shell.faces()[m * n + n - 2 - k];
            let [u0, u1] = src.axes().0.domain();
            let [v0, v1] = src.axes().1.domain();
            for i in 0..=16 {
                let u = u0 + (u1 - u0) * i as f64 / 16.;
                for j in 0..=12 {
                    let v = v0 + (v1 - v0) * j as f64 / 12.;
                    let p = src.jet_ordered(u, v, 1)?;
                    let normal = unit_normal(p, orig.reversed)?;
                    let q = inside.region.surface().jet_ordered(u, v, 0)?[0][0];
                    let r = outside.region.surface().jet_ordered(u, v, 0)?[0][0];
                    for (value, d) in [q, r]
                        .into_iter()
                        .zip([spec.inner_distance_mm, spec.outer_distance_mm])
                    {
                        let expected = std::array::from_fn(|i| p[0][0][i] + normal[i] * d);
                        max_true_normal_gap_mm =
                            max_true_normal_gap_mm.max(distance(value, expected));
                    }
                    max_thickness_gap_mm = max_thickness_gap_mm
                        .max((distance(q, r) - layer.signed_thickness_mm).abs());
                    source_stations += 1;
                }
            }
        }
        for (k, a, end) in [
            (quadrant_count, (start_quadrant + quadrant_count) % 4, true),
            (n - 1, start_quadrant, false),
        ] {
            let f = &shell.faces()[m * n + k];
            let surf = f.region.surface();
            let [lo, hi] = surf.axes().0.domain();
            let tangent = cap_direction(source, a, end);
            for i in 0..=16 {
                let u = lo + (hi - lo) * i as f64 / 16.;
                for j in 0..=8 {
                    let v = j as f64 / 8.;
                    let jet = surf.jet_ordered(u, v, 1)?;
                    // End plane includes revolution axis and endpoint radial
                    // ray. One of the world's angular coordinates is fixed.
                    let plane = source.axes[if a.is_multiple_of(2) { 1 } else { 0 }];
                    let center = source.axis_center_mm[if a.is_multiple_of(2) { 1 } else { 0 }];
                    max_cap_plane_gap_mm =
                        max_cap_plane_gap_mm.max((jet[0][0][plane] - center).abs());
                    max_cap_normal_angle_deg =
                        max_cap_normal_angle_deg.max(angle(unit_normal(jet, f.reversed)?, tangent));
                }
            }
        }
    }
    if max_true_normal_gap_mm > spec.position_tolerance_mm
        || max_thickness_gap_mm > spec.position_tolerance_mm
        || max_cap_plane_gap_mm > spec.position_tolerance_mm
        || max_cap_normal_angle_deg > spec.normal_tolerance_deg
    {
        return Err(Residual);
    }
    let [lo, hi] = layer.volume_bounds_mm3();
    let volume = Positive { lo, hi }
        .mul(Positive::exact(quadrant_count as f64))
        .div_exact(4.);
    if volume.lo <= 0. || !volume.hi.is_finite() {
        return Err(Residual);
    }
    Ok(NativeTorusSectorWall {
        original: original.clone(),
        shell,
        source_sides,
        start_quadrant,
        quadrant_count,
        source_stations,
        max_true_normal_gap_mm,
        max_thickness_gap_mm,
        max_cap_plane_gap_mm,
        max_cap_normal_angle_deg,
        volume_bounds_mm3: [volume.lo, volume.hi],
    })
}
