//! Exact bounded true radial normal offset of a rational circular
//! extrusion. This is not a directional graph displacement or a fitted
//! general NURBS normal-offset surface.
use super::{
    slab_partial::{exact_add, exact_mul, exact_sub},
    Positive,
};
use crate::{cross, distance, norm, nurbs::Surface, Error, Point};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CylinderNormalOffsetSpec {
    /// World radial coordinate components followed by the extrusion axis.
    pub axes: [usize; 3],
    /// Cylinder axis location in the two radial world coordinates.
    pub center_mm: [f64; 2],
    /// Claimed original radius; exactly verified against its actual support.
    pub radius_mm: f64,
    /// Signed outward radial normal offset. Negative values move inward.
    pub distance_mm: f64,
    pub tolerance_mm: f64,
    pub normal_angle_tolerance_deg: f64,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CylinderOffsetMetric {
    SourceRadius,
    OffsetRadius,
    SignedNormalPosition,
    SignedNormalDistance,
    SourceNormalAngle,
    OffsetNormalAngle,
    NormalChangeAngle,
}
#[derive(Clone, Debug, PartialEq)]
pub enum CylinderNormalOffsetError {
    InvalidInput,
    UnsupportedExtrusion,
    InexactArithmetic,
    RadiusCollapse {
        radius_mm: f64,
    },
    CircleIdentity {
        coefficient: usize,
        residual: f64,
    },
    AngularRegularity {
        coefficient: usize,
        numerator: f64,
    },
    ArcNotInOpenHalfPlane,
    UnprovedRegularity,
    Geometry(Error),
    NumericalEvidence {
        metric: CylinderOffsetMetric,
        value: f64,
        target: f64,
    },
}
impl From<Error> for CylinderNormalOffsetError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl std::fmt::Display for CylinderNormalOffsetError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "true circular extrusion normal offset: {self:?}")
    }
}
impl std::error::Error for CylinderNormalOffsetError {}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CylinderNormalOffsetCertificate {
    pub source_radius_mm: f64,
    pub offset_radius_mm: f64,
    /// Strict exact homogeneous circle coefficient identities were checked
    /// for both actual supports. Radial pole scaling preserves U,V and W.
    pub circle_identity_coefficients_per_support: usize,
    /// Strict derivative sign and conservative lower angular speed bound
    /// with respect to the original native U, for both actual supports.
    pub angular_derivative_lower_bound_rad_per_native_u: [f64; 2],
    pub axial_derivative_lower_bound_mm_per_native_v: f64,
    pub jacobian_area_lower_bound_mm2_per_native_uv: [f64; 2],
    /// An exact strict radial homogeneous control-hull half-plane witness
    /// for each support; excludes wraps and certifies the injective arc.
    pub open_half_plane_directions: [[i8; 2]; 2],
    pub angular_increasing: bool,
    pub axial_increasing: bool,
    /// Parametric U×V normal orientation; offset sign itself is always
    /// measured from the geometric outward radial normal.
    pub parametric_normal_is_outward: bool,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CylinderNormalOffsetEvidence {
    /// Original and offset independent endpoint-inclusive off-grid pairs.
    pub stations: usize,
    pub max_source_radius_error_mm: f64,
    pub max_offset_radius_error_mm: f64,
    pub max_signed_normal_position_gap_mm: f64,
    pub max_signed_normal_distance_error_mm: f64,
    pub max_source_normal_angle_deg: f64,
    pub max_offset_normal_angle_deg: f64,
    pub max_normal_change_angle_deg: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct CylinderNormalOffset {
    surface: Surface,
    spec: CylinderNormalOffsetSpec,
    certificate: CylinderNormalOffsetCertificate,
    evidence: CylinderNormalOffsetEvidence,
}
impl CylinderNormalOffset {
    pub fn surface(&self) -> &Surface {
        &self.surface
    }
    pub fn spec(&self) -> CylinderNormalOffsetSpec {
        self.spec
    }
    pub fn certificate(&self) -> &CylinderNormalOffsetCertificate {
        &self.certificate
    }
    pub fn evidence(&self) -> &CylinderNormalOffsetEvidence {
        &self.evidence
    }
}
type R<T> = Result<T, CylinderNormalOffsetError>;
fn add(a: f64, b: f64) -> R<f64> {
    exact_add(a, b).ok_or(CylinderNormalOffsetError::InexactArithmetic)
}
fn sub(a: f64, b: f64) -> R<f64> {
    exact_sub(a, b).ok_or(CylinderNormalOffsetError::InexactArithmetic)
}
fn mul(a: f64, b: f64) -> R<f64> {
    exact_mul(a, b).ok_or(CylinderNormalOffsetError::InexactArithmetic)
}
fn div(a: f64, b: f64) -> Option<f64> {
    if b == 0. {
        return None;
    }
    let q = a / b;
    let p = exact_mul(q, b)?;
    (p == a).then_some(q)
}
// Different exact arithmetic paths admit e.g. radius=3, offset radius=4
// with quarter-circle coordinates which individually scale exactly, even
// though the global binary64 ratio 4/3 is not representable.
fn radial_scale(x: f64, r: f64, target: f64) -> R<f64> {
    div(x, r)
        .and_then(|q| exact_mul(q, target))
        .or_else(|| exact_mul(x, target).and_then(|q| div(q, r)))
        .or_else(|| div(target, r).and_then(|q| exact_mul(x, q)))
        .ok_or(CylinderNormalOffsetError::InexactArithmetic)
}
struct Profile {
    angular_positive: bool,
    axial_positive: bool,
    angular_lower: f64,
    axial_lower: f64,
    area_lower: f64,
    half_plane: [i8; 2],
}
fn outward_ratio(lower: f64, upper: f64) -> R<f64> {
    let r = (lower / upper).next_down();
    if !lower.is_finite()
        || !upper.is_finite()
        || lower <= 0.
        || upper <= 0.
        || !r.is_finite()
        || r <= 0.
    {
        return Err(CylinderNormalOffsetError::UnprovedRegularity);
    }
    Ok(r)
}
fn certify(s: &Surface, spec: CylinderNormalOffsetSpec, r: f64) -> R<Profile> {
    use CylinderNormalOffsetError::*;
    let [x, y, z] = spec.axes;
    let (u, v) = s.axes();
    if u.degree() != 2
        || u.pole_count() != 3
        || v.degree() != 1
        || v.pole_count() != 2
        || s.poles().len() != 6
    {
        return Err(UnsupportedExtrusion);
    }
    let p = s.poles();
    let w = s.weights();
    let mut hx = [0.; 3];
    let mut hy = [0.; 3];
    let mut wx = [0.; 3];
    for i in 0..3 {
        if p[i][x] != p[i + 3][x]
            || p[i][y] != p[i + 3][y]
            || p[i][z] != p[0][z]
            || p[i + 3][z] != p[3][z]
            || w[i] != w[i + 3]
        {
            return Err(UnsupportedExtrusion);
        }
        wx[i] = w[i];
        hx[i] = mul(w[i], sub(p[i][x], spec.center_mm[0])?)?;
        hy[i] = mul(w[i], sub(p[i][y], spec.center_mm[1])?)?;
    }
    if p[0][z] == p[3][z] {
        return Err(UnsupportedExtrusion);
    }
    let r2 = mul(r, r)?;
    // Unnormalized Bernstein product coefficients: multiply by integer
    // C(2,i)C(2,j) and omit division by positive C(4,k). All five exact
    // zero identities prove X²+Y²=r²W² for the entire original cell.
    let bin = [1., 2., 1.];
    let mut circle = [0.; 5];
    for i in 0..3 {
        for j in 0..3 {
            let p = add(mul(hx[i], hx[j])?, mul(hy[i], hy[j])?)?;
            let q = mul(r2, mul(wx[i], wx[j])?)?;
            let term = mul(mul(bin[i], bin[j])?, sub(p, q)?)?;
            circle[i + j] = add(circle[i + j], term)?;
        }
    }
    for (k, &c) in circle.iter().enumerate() {
        if c != 0. {
            return Err(CircleIdentity {
                coefficient: k,
                residual: c,
            });
        }
    }
    // Strict signed angular derivative numerator X Y' - Y X'. The
    // positive W² denominator and exact circle prove a nonzero tangent
    // everywhere. Again omit only the positive integer binomial divisor.
    let dx = [mul(2., sub(hx[1], hx[0])?)?, mul(2., sub(hx[2], hx[1])?)?];
    let dy = [mul(2., sub(hy[1], hy[0])?)?, mul(2., sub(hy[2], hy[1])?)?];
    let mut angular = [0.; 4];
    for i in 0..3 {
        for j in 0..2 {
            angular[i + j] = add(
                angular[i + j],
                mul(bin[i], sub(mul(hx[i], dy[j])?, mul(hy[i], dx[j])?)?)?,
            )?;
        }
    }
    let positive = angular[0] > 0.;
    let mut numerator_lower = f64::INFINITY;
    for (k, &c) in angular.iter().enumerate() {
        if c == 0. || (c > 0.) != positive {
            return Err(AngularRegularity {
                coefficient: k,
                numerator: c,
            });
        }
        let q = Positive::exact(c.abs()).div_exact([1., 3., 3., 1.][k]);
        numerator_lower = numerator_lower.min(q.lo);
    }
    // Strict open half-plane containment of every homogeneous control
    // point plus one angular derivative sign forbids a wrap or self-cross.
    let directions = [
        [1, 0],
        [-1, 0],
        [0, 1],
        [0, -1],
        [1, 1],
        [1, -1],
        [-1, 1],
        [-1, -1],
    ];
    let half_plane = directions
        .into_iter()
        .find(|d: &[i8; 2]| {
            (0..3).all(|i| {
                exact_add(hx[i] * f64::from(d[0]), hy[i] * f64::from(d[1])).is_some_and(|a| a > 0.)
            })
        })
        .ok_or(ArcNotInOpenHalfPlane)?;
    let wmax = wx.into_iter().fold(0., f64::max);
    let ud = u.domain();
    let vd = v.domain();
    let denominator = Positive::exact(r2)
        .mul(Positive::exact(wmax))
        .mul(Positive::exact(wmax))
        .mul(Positive::difference(ud[1], ud[0]));
    let angular_lower = outward_ratio(numerator_lower, denominator.hi)?;
    let axial_lower = outward_ratio(
        Positive::difference(p[3][z], p[0][z]).lo,
        Positive::difference(vd[1], vd[0]).hi,
    )?;
    let area = Positive::exact(r)
        .mul(Positive::exact(angular_lower))
        .mul(Positive::exact(axial_lower));
    if !area.lo.is_finite() || area.lo <= 0. {
        return Err(UnprovedRegularity);
    }
    Ok(Profile {
        angular_positive: positive,
        axial_positive: p[3][z] > p[0][z],
        angular_lower,
        axial_lower,
        area_lower: area.lo,
        half_plane,
    })
}
fn unit(p: Point) -> R<Point> {
    let l = norm(p);
    if !l.is_finite() || l <= 0. {
        return Err(CylinderNormalOffsetError::UnprovedRegularity);
    }
    Ok(p.map(|x| x / l))
}
fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
fn angle(a: Point, b: Point) -> R<f64> {
    let a = unit(a)?;
    let b = unit(b)?;
    Ok(norm(cross(a, b)).atan2(dot(a, b)).to_degrees())
}
fn param([a, b]: [f64; 2], t: f64) -> f64 {
    if t == 0. {
        a
    } else if t == 1. {
        b
    } else {
        a + (b - a) * t
    }
}
fn metric(metric: CylinderOffsetMetric, value: f64, target: f64) -> R<()> {
    if !value.is_finite() || value > target {
        Err(CylinderNormalOffsetError::NumericalEvidence {
            metric,
            value,
            target,
        })
    } else {
        Ok(())
    }
}
fn observe(
    original: &Surface,
    offset: &Surface,
    spec: CylinderNormalOffsetSpec,
    target: f64,
    outward: bool,
) -> R<CylinderNormalOffsetEvidence> {
    use CylinderOffsetMetric::*;
    let mut e = CylinderNormalOffsetEvidence {
        stations: 0,
        max_source_radius_error_mm: 0.,
        max_offset_radius_error_mm: 0.,
        max_signed_normal_position_gap_mm: 0.,
        max_signed_normal_distance_error_mm: 0.,
        max_source_normal_angle_deg: 0.,
        max_offset_normal_angle_deg: 0.,
        max_normal_change_angle_deg: 0.,
    };
    let [x, y, _] = spec.axes;
    let sign = if outward { 1. } else { -1. };
    let (u, v) = original.axes();
    for fu in [
        0., 0.031, 0.127, 0.249, 0.371, 0.503, 0.619, 0.741, 0.877, 0.969, 1.,
    ] {
        for fv in [0., 0.173, 0.509, 0.827, 1.] {
            let uv = [param(u.domain(), fu), param(v.domain(), fv)];
            let a = original.jet_ordered(uv[0], uv[1], 1)?;
            let b = offset.jet_ordered(uv[0], uv[1], 1)?;
            let p = a[0][0];
            let q = b[0][0];
            let mut ar = [0.; 3];
            let mut br = [0.; 3];
            ar[x] = p[x] - spec.center_mm[0];
            ar[y] = p[y] - spec.center_mm[1];
            br[x] = q[x] - spec.center_mm[0];
            br[y] = q[y] - spec.center_mm[1];
            let radial = unit(ar)?;
            let an = unit(cross(a[1][0], a[0][1]))?.map(|x| x * sign);
            let bn = unit(cross(b[1][0], b[0][1]))?.map(|x| x * sign);
            let expected = std::array::from_fn(|k| p[k] + spec.distance_mm * an[k]);
            let diff = std::array::from_fn(|k| q[k] - p[k]);
            let sr = (norm(ar) - spec.radius_mm).abs();
            let or = (norm(br) - target).abs();
            let pg = distance(q, expected);
            let sd = (dot(diff, an) - spec.distance_mm).abs();
            let sa = angle(an, radial)?;
            let oa = angle(bn, unit(br)?)?;
            let na = angle(an, bn)?;
            for (m, value) in [
                (SourceRadius, sr),
                (OffsetRadius, or),
                (SignedNormalPosition, pg),
                (SignedNormalDistance, sd),
            ] {
                metric(m, value, spec.tolerance_mm)?;
            }
            for (m, value) in [
                (SourceNormalAngle, sa),
                (OffsetNormalAngle, oa),
                (NormalChangeAngle, na),
            ] {
                metric(m, value, spec.normal_angle_tolerance_deg)?;
            }
            e.max_source_radius_error_mm = e.max_source_radius_error_mm.max(sr);
            e.max_offset_radius_error_mm = e.max_offset_radius_error_mm.max(or);
            e.max_signed_normal_position_gap_mm = e.max_signed_normal_position_gap_mm.max(pg);
            e.max_signed_normal_distance_error_mm = e.max_signed_normal_distance_error_mm.max(sd);
            e.max_source_normal_angle_deg = e.max_source_normal_angle_deg.max(sa);
            e.max_offset_normal_angle_deg = e.max_offset_normal_angle_deg.max(oa);
            e.max_normal_change_angle_deg = e.max_normal_change_angle_deg.max(na);
            e.stations += 1;
        }
    }
    Ok(e)
}
/// Exact true signed radial normal offset for a genuine original rational
/// quadratic circular extrusion with one angular U span and one linear V
/// span. Native parameter ranges, rational weights and extrusion are
/// preserved exactly. Circle identities, strict angular regularity,
/// injective half-plane arc containment, positive radius and axial speed
/// are proved independently for the original and resulting support, and
/// checked exact radial control scaling establishes the entire signed-normal
/// correspondence. Independent original jet observations are additional
/// evidence, not the geometric proof. Rounded approximate-circle data or
/// arbitrary NURBS normal offsets are not silently treated as exact.
pub fn offset_circular_extrusion_normal(
    original: &Surface,
    spec: CylinderNormalOffsetSpec,
) -> R<CylinderNormalOffset> {
    use CylinderNormalOffsetError::*;
    let [x, y, z] = spec.axes;
    if spec.axes.iter().any(|&k| k >= 3)
        || x == y
        || x == z
        || y == z
        || spec.center_mm.iter().any(|v| !v.is_finite())
        || !spec.radius_mm.is_finite()
        || spec.radius_mm <= 0.
        || !spec.distance_mm.is_finite()
        || spec.distance_mm == 0.
        || !spec.tolerance_mm.is_finite()
        || !(0. < spec.tolerance_mm && spec.tolerance_mm <= 0.01)
        || !spec.normal_angle_tolerance_deg.is_finite()
        || !(0. < spec.normal_angle_tolerance_deg && spec.normal_angle_tolerance_deg <= 0.01)
    {
        return Err(InvalidInput);
    }
    let radius = add(spec.radius_mm, spec.distance_mm)?;
    if radius <= 0. {
        return Err(RadiusCollapse { radius_mm: radius });
    }
    let source = certify(original, spec, spec.radius_mm)?;
    let mut poles = original.poles().to_vec();
    for p in &mut poles {
        for (axis, center) in [(x, spec.center_mm[0]), (y, spec.center_mm[1])] {
            let relative = sub(p[axis], center)?;
            p[axis] = add(center, radial_scale(relative, spec.radius_mm, radius)?)?;
        }
    }
    let surface = Surface::new(
        original.axes().0.clone(),
        original.axes().1.clone(),
        poles,
        original.weights().to_vec(),
    )?;
    let result = certify(&surface, spec, radius)?;
    if source.angular_positive != result.angular_positive
        || source.axial_positive != result.axial_positive
    {
        return Err(UnprovedRegularity);
    }
    let permutation_positive =
        (usize::from(x > y) + usize::from(x > z) + usize::from(y > z)) % 2 == 0;
    let outward = permutation_positive == (source.angular_positive == source.axial_positive);
    let evidence = observe(original, &surface, spec, radius, outward)?;
    Ok(CylinderNormalOffset {
        surface,
        spec,
        certificate: CylinderNormalOffsetCertificate {
            source_radius_mm: spec.radius_mm,
            offset_radius_mm: radius,
            circle_identity_coefficients_per_support: 5,
            angular_derivative_lower_bound_rad_per_native_u: [
                source.angular_lower,
                result.angular_lower,
            ],
            axial_derivative_lower_bound_mm_per_native_v: source
                .axial_lower
                .min(result.axial_lower),
            jacobian_area_lower_bound_mm2_per_native_uv: [source.area_lower, result.area_lower],
            open_half_plane_directions: [source.half_plane, result.half_plane],
            angular_increasing: source.angular_positive,
            axial_increasing: source.axial_positive,
            parametric_normal_is_outward: outward,
        },
        evidence,
    })
}
