//! Exact signed normal offset and positive nested-shell layer of the
//! admitted original sewn native ring torus. Not directional displacement.
use super::{
    revolve_native_closed_rational_meridian,
    slab_partial::{exact_add, exact_sub},
    NativeRationalRevolve, NativeRationalRevolveError, NativeRationalRevolveSpec, Positive,
};
use crate::{
    cross, distance, norm,
    nurbs::IsoCurve,
    sewing::{sew_closed_native_trim_shell, NativeSewError, NativeTrimShell},
    Error, Point,
};
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TorusNormalOffsetSpec {
    pub signed_distance_mm: f64,
    pub position_tolerance_mm: f64,
    pub normal_tolerance_deg: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub enum TorusNormalOffsetError {
    InvalidInput,
    SourceMismatch,
    MinorRadiusCollapse {
        radius_mm: f64,
    },
    HornOrSpindle {
        radius_mm: f64,
        major_radius_mm: f64,
    },
    InvalidLayerOrder,
    InexactArithmetic,
    Geometry(Error),
    Revolve(NativeRationalRevolveError),
    Sewing(NativeSewError),
    Residual {
        metric: &'static str,
        value: f64,
        target: f64,
    },
}
impl From<Error> for TorusNormalOffsetError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl From<NativeRationalRevolveError> for TorusNormalOffsetError {
    fn from(e: NativeRationalRevolveError) -> Self {
        Self::Revolve(e)
    }
}
impl From<NativeSewError> for TorusNormalOffsetError {
    fn from(e: NativeSewError) -> Self {
        Self::Sewing(e)
    }
}
impl std::fmt::Display for TorusNormalOffsetError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "native torus normal offset: {self:?}")
    }
}
impl std::error::Error for TorusNormalOffsetError {}
type R<T> = Result<T, TorusNormalOffsetError>;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TorusNormalOffsetEvidence {
    pub stations: usize,
    pub max_true_normal_position_gap_mm: f64,
    pub max_signed_normal_distance_error_mm: f64,
    pub max_outward_normal_angle_deg: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NativeTorusNormalOffset {
    pub original: NativeRationalRevolve,
    pub offset: NativeRationalRevolve,
    pub source_spec: NativeRationalRevolveSpec,
    pub offset_spec: NativeRationalRevolveSpec,
    pub signed_distance_mm: f64,
    pub evidence: TorusNormalOffsetEvidence,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativeTorusLayerSpec {
    pub inner_distance_mm: f64,
    pub outer_distance_mm: f64,
    pub position_tolerance_mm: f64,
    pub normal_tolerance_deg: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct EmbeddedNativeTorusLayer {
    pub inner: NativeTorusNormalOffset,
    pub outer: NativeTorusNormalOffset,
    /// Actual native inner shell with reversed orientation around material.
    /// Separate closed cavity component, no false single connected shell.
    pub inner_material_shell: NativeTrimShell,
    volume: [f64; 2],
    pub signed_thickness_mm: f64,
    pub independent_thickness_stations: usize,
    pub max_thickness_position_gap_mm: f64,
}
impl EmbeddedNativeTorusLayer {
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume
    }
    pub fn enclosure_verified(&self) -> bool {
        true
    }
    pub fn outer_material_shell(&self) -> &NativeTrimShell {
        &self.outer.offset.shell
    }
}
fn add(a: f64, b: f64) -> R<f64> {
    exact_add(a, b).ok_or(TorusNormalOffsetError::InexactArithmetic)
}
fn sub(a: f64, b: f64) -> R<f64> {
    exact_sub(a, b).ok_or(TorusNormalOffsetError::InexactArithmetic)
}
fn gate(metric: &'static str, value: f64, target: f64) -> R<()> {
    if !value.is_finite() || value > target {
        return Err(TorusNormalOffsetError::Residual {
            metric,
            value,
            target,
        });
    }
    Ok(())
}
fn parameter([lo, hi]: [f64; 2], i: usize, last: usize, shift: f64) -> f64 {
    if i == 0 {
        lo
    } else if i == last {
        hi
    } else {
        lo + (hi - lo) * (i as f64 - shift) / last as f64
    }
}
fn unit(n: Point) -> R<Point> {
    let m = norm(n);
    if !m.is_finite() || m <= 0. {
        return Err(TorusNormalOffsetError::InexactArithmetic);
    }
    Ok(n.map(|v| v / m))
}
fn outward(jet: &crate::Jet, reversed: bool) -> R<Point> {
    let n = cross(jet[1][0], jet[0][1]);
    unit(if reversed { n.map(|v| -v) } else { n })
}
fn check_source(original: &NativeRationalRevolve, spec: NativeRationalRevolveSpec) -> R<()> {
    // Revalidate actual immutable original curve and every original native
    // face/edge/vertex identity, not merely a user-supplied torus label.
    let rebuilt = revolve_native_closed_rational_meridian(&original.original_meridian, spec)?;
    if rebuilt.shell != original.shell
        || rebuilt.face_sources != original.face_sources
        || rebuilt.meridian_wrap_edges != original.meridian_wrap_edges
        || rebuilt.angular_wrap_edges != original.angular_wrap_edges
        || rebuilt.certificate != original.certificate
    {
        return Err(TorusNormalOffsetError::SourceMismatch);
    }
    Ok(())
}
fn offset_meridian(original: &IsoCurve, spec: NativeRationalRevolveSpec, d: f64) -> R<IsoCurve> {
    let radial_center = add(spec.axis_center_mm[0], spec.major_radius_mm)?;
    let r = spec.minor_radius_mm;
    let mut poles = Vec::with_capacity(original.poles().len());
    for &p in original.poles() {
        let mut q = p;
        // Actual original control ordinate relative to the tube center is
        // exactly 0, +r or -r in the verified native circular profile.
        // Move original coordinates, don't reconstruct from sampled jets.
        for (k, center) in [
            (spec.axes[0], radial_center),
            (spec.axes[2], spec.axial_center_mm),
        ] {
            let v = sub(p[k], center)?;
            let shift = if v == 0. {
                0.
            } else if v == r {
                d
            } else if v == -r {
                -d
            } else {
                return Err(TorusNormalOffsetError::SourceMismatch);
            };
            q[k] = add(p[k], shift)?;
        }
        poles.push(q);
    }
    Ok(IsoCurve::new(
        original.axis().clone(),
        poles,
        original.weights().to_vec(),
    )?)
}
fn same_topology(a: &NativeTrimShell, b: &NativeTrimShell) -> bool {
    a.faces().len() == b.faces().len()
        && a.edges().len() == b.edges().len()
        && a.vertex_count() == b.vertex_count()
        && a.genus() == b.genus()
        && a.euler_characteristic() == b.euler_characteristic()
        && a.faces()
            .iter()
            .zip(b.faces())
            .all(|(x, y)| x.id == y.id && x.arcs == y.arcs && x.reversed == y.reversed)
        && a.edges()
            .iter()
            .zip(b.edges())
            .all(|(x, y)| x.id == y.id && x.uses == y.uses)
}
/// Signed true normal offset of the actual admitted ring torus. Torus
/// normal at fixed native meridian/azimuth points radially away from the
/// tube centerline, not along a constant world projection. Replacing
/// original minor radius r by r+d gives exactly S+d*n at every original
/// native parameter. Major radius, both original periodic chart families,
/// exact rational gauges and stable actual native topology are unchanged.
/// Strict 0<r+d<R avoids collapse, horn/spindle and overlap. Revalidates
/// original shell and rebuilds actual offset topology through native
/// revolve from the exact displaced original curve, independently tests
/// original differential normal direction. No arbitrary normal offset.
pub fn offset_native_torus_normal(
    original: &NativeRationalRevolve,
    source_spec: NativeRationalRevolveSpec,
    spec: TorusNormalOffsetSpec,
) -> R<NativeTorusNormalOffset> {
    use TorusNormalOffsetError::*;
    let d = spec.signed_distance_mm;
    if !d.is_finite()
        || [spec.position_tolerance_mm, spec.normal_tolerance_deg]
            .iter()
            .any(|&t| !t.is_finite() || t <= 0. || t > 0.01)
    {
        return Err(InvalidInput);
    }
    check_source(original, source_spec)?;
    let radius = add(source_spec.minor_radius_mm, d)?;
    if radius <= 0. {
        return Err(MinorRadiusCollapse { radius_mm: radius });
    }
    if radius >= source_spec.major_radius_mm {
        return Err(HornOrSpindle {
            radius_mm: radius,
            major_radius_mm: source_spec.major_radius_mm,
        });
    }
    let profile = offset_meridian(&original.original_meridian, source_spec, d)?;
    let mut offset_spec = source_spec;
    offset_spec.minor_radius_mm = radius;
    let offset = revolve_native_closed_rational_meridian(&profile, offset_spec)?;
    if !same_topology(&original.shell, &offset.shell)
        || original.face_sources != offset.face_sources
        || original.meridian_wrap_edges != offset.meridian_wrap_edges
        || original.angular_wrap_edges != offset.angular_wrap_edges
    {
        return Err(SourceMismatch);
    }
    let mut e = TorusNormalOffsetEvidence {
        stations: 0,
        max_true_normal_position_gap_mm: 0.,
        max_signed_normal_distance_error_mm: 0.,
        max_outward_normal_angle_deg: 0.,
    };
    for (a, b) in original.shell.faces().iter().zip(offset.shell.faces()) {
        let x = a.region.surface();
        let y = b.region.surface();
        if x.axes() != y.axes() {
            return Err(SourceMismatch);
        }
        for i in 0..=8 {
            let u = parameter(x.axes().0.domain(), i, 8, 0.279);
            for j in 0..=8 {
                let v = parameter(x.axes().1.domain(), j, 8, 0.391);
                let p = x.jet_ordered(u, v, 1)?;
                let q = y.jet_ordered(u, v, 1)?;
                let n = outward(&p, a.reversed)?;
                let m = outward(&q, b.reversed)?;
                let expected = std::array::from_fn(|k| p[0][0][k] + d * n[k]);
                let pg = distance(q[0][0], expected);
                let signed = (q[0][0]
                    .iter()
                    .zip(p[0][0])
                    .zip(n)
                    .map(|((a, b), n)| (a - b) * n)
                    .sum::<f64>()
                    - d)
                    .abs();
                let angle = norm(cross(n, m))
                    .atan2(n.iter().zip(m).map(|(a, b)| a * b).sum::<f64>())
                    .to_degrees();
                gate("true_normal_position_mm", pg, spec.position_tolerance_mm)?;
                gate(
                    "signed_normal_distance_mm",
                    signed,
                    spec.position_tolerance_mm,
                )?;
                gate("outward_normal_angle_deg", angle, spec.normal_tolerance_deg)?;
                e.stations += 1;
                e.max_true_normal_position_gap_mm = e.max_true_normal_position_gap_mm.max(pg);
                e.max_signed_normal_distance_error_mm =
                    e.max_signed_normal_distance_error_mm.max(signed);
                e.max_outward_normal_angle_deg = e.max_outward_normal_angle_deg.max(angle);
            }
        }
    }
    Ok(NativeTorusNormalOffset {
        original: original.clone(),
        offset,
        source_spec,
        offset_spec,
        signed_distance_mm: d,
        evidence: e,
    })
}
/// Actual bounded closed toroidal material layer between two ordered
/// signed true-normal offsets. Each native genus-1 shell sewn separately;
/// inner cavity orientation reversed and outer orientation retained.
/// Exact nested ring torus cross-sections certify enclosed layer, positive
/// constant radial thickness, volume 2*pi²*R*(r_outer²-r_inner²).
/// This is a two-component shell body, not a single connected boundary,
/// general hollowing or arbitrary variable-thickness shell solver.
pub fn thicken_native_torus_layer(
    original: &NativeRationalRevolve,
    source_spec: NativeRationalRevolveSpec,
    spec: NativeTorusLayerSpec,
) -> R<EmbeddedNativeTorusLayer> {
    use TorusNormalOffsetError::*;
    if !spec.inner_distance_mm.is_finite()
        || !spec.outer_distance_mm.is_finite()
        || spec.inner_distance_mm >= spec.outer_distance_mm
    {
        return Err(InvalidLayerOrder);
    }
    let offset_spec = |d| TorusNormalOffsetSpec {
        signed_distance_mm: d,
        position_tolerance_mm: spec.position_tolerance_mm,
        normal_tolerance_deg: spec.normal_tolerance_deg,
    };
    let inner =
        offset_native_torus_normal(original, source_spec, offset_spec(spec.inner_distance_mm))?;
    let outer =
        offset_native_torus_normal(original, source_spec, offset_spec(spec.outer_distance_mm))?;
    let signed_thickness_mm = sub(
        outer.offset_spec.minor_radius_mm,
        inner.offset_spec.minor_radius_mm,
    )?;
    if signed_thickness_mm <= 0.
        || signed_thickness_mm != sub(spec.outer_distance_mm, spec.inner_distance_mm)?
    {
        return Err(InexactArithmetic);
    }
    let mut faces = inner.offset.shell.faces().to_vec();
    for f in &mut faces {
        f.reversed = !f.reversed;
    }
    let inner_material_shell = sew_closed_native_trim_shell(&faces, spec.position_tolerance_mm)?;
    if inner_material_shell.genus() != 1
        || inner_material_shell.faces().len() != 16
        || inner_material_shell.edges().len() != 32
    {
        return Err(SourceMismatch);
    }
    let sum = add(
        inner.offset_spec.minor_radius_mm,
        outer.offset_spec.minor_radius_mm,
    )?;
    let pi = Positive {
        lo: std::f64::consts::PI.next_down(),
        hi: std::f64::consts::PI.next_up(),
    };
    let volume = Positive::exact(2.)
        .mul(pi)
        .mul(pi)
        .mul(Positive::exact(source_spec.major_radius_mm))
        .mul(Positive::exact(signed_thickness_mm))
        .mul(Positive::exact(sum));
    if !volume.hi.is_finite() || volume.lo <= 0. {
        return Err(InexactArithmetic);
    }
    let mut n = 0;
    let mut worst = 0.0_f64;
    for (a, b) in inner
        .offset
        .shell
        .faces()
        .iter()
        .zip(outer.offset.shell.faces())
    {
        let x = a.region.surface();
        let y = b.region.surface();
        for i in 0..=6 {
            let u = parameter(x.axes().0.domain(), i, 6, 0.317);
            for j in 0..=6 {
                let v = parameter(x.axes().1.domain(), j, 6, 0.437);
                let p = x.jet_ordered(u, v, 1)?;
                let q = y.jet_ordered(u, v, 0)?[0][0];
                let normal = outward(&p, a.reversed)?;
                let expected =
                    std::array::from_fn(|k| p[0][0][k] + signed_thickness_mm * normal[k]);
                let gap = distance(q, expected);
                gate("layer_normal_thickness_mm", gap, spec.position_tolerance_mm)?;
                n += 1;
                worst = worst.max(gap);
            }
        }
    }
    Ok(EmbeddedNativeTorusLayer {
        inner,
        outer,
        inner_material_shell,
        volume: [volume.lo, volume.hi],
        signed_thickness_mm,
        independent_thickness_stations: n,
        max_thickness_position_gap_mm: worst,
    })
}
