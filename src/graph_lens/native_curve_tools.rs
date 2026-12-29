//! Bounded actual native curve operations: exact rational circular normal
//! offset, original orthogonal line fillet, rational curve/line intersection.
use super::slab_partial::{exact_add, exact_mul, exact_sub};
use crate::{
    cross, distance, norm,
    nurbs::{Axis, IsoCurve},
    trim::UvCurve,
    Error, Point,
};
#[derive(Clone, Debug, PartialEq)]
pub enum NativeCurveToolError {
    InvalidInput,
    UnsupportedSource,
    UnsupportedWeights,
    RadiusCollapse,
    NoncoincidentCorner,
    IncompatibleFilletRadius,
    Noncoplanar,
    UnresolvedOrTangentIntersection(Error),
    InexactArithmetic,
    Geometry(Error),
    Residual {
        metric: &'static str,
        value: f64,
        target: f64,
    },
}
impl From<Error> for NativeCurveToolError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl std::fmt::Display for NativeCurveToolError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "native curve operation: {self:?}")
    }
}
impl std::error::Error for NativeCurveToolError {}
type R<T> = Result<T, NativeCurveToolError>;
fn add(a: f64, b: f64) -> R<f64> {
    exact_add(a, b).ok_or(NativeCurveToolError::InexactArithmetic)
}
fn sub(a: f64, b: f64) -> R<f64> {
    exact_sub(a, b).ok_or(NativeCurveToolError::InexactArithmetic)
}
fn mul(a: f64, b: f64) -> R<f64> {
    exact_mul(a, b).ok_or(NativeCurveToolError::InexactArithmetic)
}
fn div(a: f64, b: f64) -> R<f64> {
    let x = a / b;
    if exact_mul(x, b) != Some(a) {
        return Err(NativeCurveToolError::InexactArithmetic);
    }
    Ok(x)
}
fn axes_valid(mut a: [usize; 3]) -> bool {
    a.sort_unstable();
    a == [0, 1, 2]
}
fn tol_valid(v: f64) -> bool {
    v.is_finite() && v > 0. && v <= 0.01
}
fn gate(metric: &'static str, value: f64, target: f64) -> R<()> {
    if !value.is_finite() || value > target {
        return Err(NativeCurveToolError::Residual {
            metric,
            value,
            target,
        });
    }
    Ok(())
}
fn param([lo, hi]: [f64; 2], i: usize, last: usize, shift: f64) -> f64 {
    if i == 0 {
        lo
    } else if i == last {
        hi
    } else {
        lo + (hi - lo) * (i as f64 - shift) / last as f64
    }
}
fn axis(d: usize, lo: f64, hi: f64) -> R<Axis> {
    Ok(Axis::new(d, [vec![lo; d + 1], vec![hi; d + 1]].concat())?)
}
fn angle(a: Point, b: Point) -> R<f64> {
    let x = norm(a);
    let y = norm(b);
    if !x.is_finite() || !y.is_finite() || x <= 0. || y <= 0. {
        return Err(NativeCurveToolError::InexactArithmetic);
    }
    let a = a.map(|p| p / x);
    let b = b.map(|p| p / y);
    Ok(norm(cross(a, b))
        .atan2(a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>())
        .to_degrees())
}
const P: [[f64; 2]; 9] = [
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
const W: [f64; 9] = [0.5, 0.5, 1., 0.5, 0.5, 0.5, 1., 0.5, 0.5];
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CircularCurveOffsetSpec {
    pub axes: [usize; 3],
    pub center_mm: [f64; 2],
    pub plane_mm: f64,
    pub original_radius_mm: f64,
    pub signed_distance_mm: f64,
    /// Original exact quarter-axis traversal from positive first radial axis.
    pub traversal_sign: i8,
    pub quadrant_count: usize,
    pub position_tolerance_mm: f64,
    pub tangent_tolerance_deg: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct CircularCurveOffset {
    pub original: IsoCurve,
    pub offset: IsoCurve,
    pub original_radius_mm: f64,
    pub offset_radius_mm: f64,
    pub original_native_spans: Vec<[f64; 2]>,
    pub closed: bool,
    pub derivative_lower_mm_per_native_parameter: f64,
    pub independent_stations: usize,
    pub max_original_normal_position_gap_mm: f64,
    pub max_signed_distance_error_mm: f64,
    pub max_tangent_angle_deg: f64,
}
/// Exact true radial normal offset of actual original circular rational
/// source, 1..4 quarter cells starting at positive radial axis, alternating
/// dyadic weights. All original native spans preserved. Positive output
/// radius preserves regularity and full-circle closure when present.
/// Generic curves, approximate circles and collapsed radii explicitly refuse.
pub fn offset_native_circular_curve(
    original: &IsoCurve,
    spec: CircularCurveOffsetSpec,
) -> R<CircularCurveOffset> {
    use NativeCurveToolError::*;
    let r = spec.original_radius_mm;
    let d = spec.signed_distance_mm;
    let n = spec.quadrant_count;
    if !axes_valid(spec.axes)
        || ![-1, 1].contains(&spec.traversal_sign)
        || !(1..=4).contains(&n)
        || !r.is_finite()
        || r <= 0.
        || !d.is_finite()
        || !spec.plane_mm.is_finite()
        || spec.center_mm.iter().any(|x| !x.is_finite())
        || !tol_valid(spec.position_tolerance_mm)
        || !tol_valid(spec.tangent_tolerance_deg)
    {
        return Err(InvalidInput);
    }
    let r2 = add(r, d)?;
    if r2 <= 0. {
        return Err(RadiusCollapse);
    }
    if original.axis().degree() != 2 || original.axis().pole_count() != 2 * n + 1 {
        return Err(UnsupportedSource);
    }
    if original.weights() != &W[..=2 * n] {
        return Err(UnsupportedWeights);
    }
    let k = original.axis().knots();
    let mut stations = vec![k[2]];
    for i in 0..n {
        stations.push(k[3 + 2 * i]);
    }
    let mut expected_knots = vec![stations[0]; 3];
    for &v in &stations[1..n] {
        expected_knots.extend([v; 2]);
    }
    expected_knots.extend([stations[n]; 3]);
    if k != expected_knots || stations.windows(2).any(|w| w[0] >= w[1]) {
        return Err(UnsupportedSource);
    }
    let mut poles = vec![];
    for (i, &a) in original.poles().iter().enumerate() {
        let radial = [P[i][0], P[i][1] * f64::from(spec.traversal_sign)];
        let mut expected = [0.; 3];
        let mut out = a;
        for k in 0..2 {
            expected[spec.axes[k]] = add(spec.center_mm[k], mul(r, radial[k])?)?;
            out[spec.axes[k]] = add(a[spec.axes[k]], mul(d, radial[k])?)?;
            if out[spec.axes[k]] != add(spec.center_mm[k], mul(r2, radial[k])?)? {
                return Err(InexactArithmetic);
            }
        }
        expected[spec.axes[2]] = spec.plane_mm;
        if expected != a {
            return Err(UnsupportedSource);
        }
        poles.push(out);
    }
    let offset = IsoCurve::new(original.axis().clone(), poles, original.weights().to_vec())?;
    let spans = stations
        .windows(2)
        .map(|w| [w[0], w[1]])
        .collect::<Vec<_>>();
    let mut maxspan = 0.0_f64;
    for s in &spans {
        maxspan = maxspan.max(sub(s[1], s[0])?);
    }
    let lower = (r2 / maxspan * 0.5).next_down();
    if !lower.is_finite() || lower <= 0. {
        return Err(InexactArithmetic);
    }
    let mut evidence = CircularCurveOffset {
        original: original.clone(),
        offset,
        original_radius_mm: r,
        offset_radius_mm: r2,
        original_native_spans: spans,
        closed: n == 4,
        derivative_lower_mm_per_native_parameter: lower,
        independent_stations: 0,
        max_original_normal_position_gap_mm: 0.,
        max_signed_distance_error_mm: 0.,
        max_tangent_angle_deg: 0.,
    };
    for s in &evidence.original_native_spans {
        for i in 0..=20 {
            let t = param(*s, i, 20, 0.281);
            let a = original.jet_ordered(t, 1)?;
            let b = evidence.offset.jet_ordered(t, 1)?;
            let mut normal = [0.; 3];
            for k in 0..2 {
                normal[spec.axes[k]] = (a[0][spec.axes[k]] - spec.center_mm[k]) / r;
            }
            let expected = std::array::from_fn(|k| a[0][k] + d * normal[k]);
            let gap = distance(expected, b[0]);
            let signed = (b[0]
                .iter()
                .zip(a[0])
                .zip(normal)
                .map(|((x, y), n)| (x - y) * n)
                .sum::<f64>()
                - d)
                .abs();
            let tangent = angle(a[1], b[1])?;
            gate("offset_mm", gap, spec.position_tolerance_mm)?;
            gate("signed_distance_mm", signed, spec.position_tolerance_mm)?;
            gate("tangent_deg", tangent, spec.tangent_tolerance_deg)?;
            if norm(b[1]) < lower {
                return Err(InexactArithmetic);
            }
            evidence.independent_stations += 1;
            evidence.max_original_normal_position_gap_mm =
                evidence.max_original_normal_position_gap_mm.max(gap);
            evidence.max_signed_distance_error_mm =
                evidence.max_signed_distance_error_mm.max(signed);
            evidence.max_tangent_angle_deg = evidence.max_tangent_angle_deg.max(tangent);
        }
    }
    Ok(evidence)
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OrthogonalCurveFilletSpec {
    pub radius_mm: f64,
    pub position_tolerance_mm: f64,
    pub tangent_tolerance_deg: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NativeOrthogonalCurveFillet {
    pub original: [IsoCurve; 2],
    pub retained: [IsoCurve; 2],
    pub fillet: IsoCurve,
    pub original_trim_parameters: [f64; 2],
    pub center_mm: Point,
    pub radius_mm: f64,
    pub max_join_gap_mm: f64,
    pub max_join_tangent_angle_deg: f64,
    pub max_fillet_radius_gap_mm: f64,
}
fn admitted_line(c: &IsoCurve) -> bool {
    c.axis().degree() == 1 && c.poles().len() == 2 && c.weights() == [1.; 2]
}
fn line_axis(a: Point, b: Point) -> R<(usize, f64, f64)> {
    let d = [sub(b[0], a[0])?, sub(b[1], a[1])?, sub(b[2], a[2])?];
    let axes = (0..3).filter(|&k| d[k] != 0.).collect::<Vec<_>>();
    if axes.len() != 1 {
        return Err(NativeCurveToolError::UnsupportedSource);
    }
    let k = axes[0];
    Ok((k, d[k].signum(), d[k].abs()))
}
/// Exact original two orthogonal native polynomial line segments meet at
/// first end/second start. Trim native source parameters exactly by radius
/// setback, preserve original retained affine parameterization, construct
/// genuine rational quarter-circle tangent arc. Unsupported arbitrary
/// oblique angle, insufficient length, inexact parameter cut refuse.
pub fn fillet_native_orthogonal_lines(
    first: &IsoCurve,
    second: &IsoCurve,
    spec: OrthogonalCurveFilletSpec,
) -> R<NativeOrthogonalCurveFillet> {
    use NativeCurveToolError::*;
    let r = spec.radius_mm;
    if !r.is_finite()
        || r <= 0.
        || !tol_valid(spec.position_tolerance_mm)
        || !tol_valid(spec.tangent_tolerance_deg)
    {
        return Err(InvalidInput);
    }
    if !admitted_line(first) || !admitted_line(second) {
        return Err(UnsupportedSource);
    }
    let a = first.poles()[0];
    let c = first.poles()[1];
    let b = second.poles()[1];
    if c != second.poles()[0] {
        return Err(NoncoincidentCorner);
    }
    let (ka, sa, la) = line_axis(a, c)?;
    let (kb, sb, lb) = line_axis(c, b)?;
    if ka == kb {
        return Err(UnsupportedSource);
    }
    if r >= la || r >= lb {
        return Err(IncompatibleFilletRadius);
    }
    let mut p = c;
    let mut q = c;
    p[ka] = sub(c[ka], mul(r, sa)?)?;
    q[kb] = add(c[kb], mul(r, sb)?)?;
    let mut center = p;
    center[kb] = q[kb];
    let [u0, u1] = first.axis().domain();
    let [v0, v1] = second.axis().domain();
    let u = sub(u1, mul(div(r, la)?, sub(u1, u0)?)?)?;
    let v = add(v0, mul(div(r, lb)?, sub(v1, v0)?)?)?;
    let retained = [
        IsoCurve::new(axis(1, u0, u)?, vec![a, p], vec![1.; 2])?,
        IsoCurve::new(axis(1, v, v1)?, vec![q, b], vec![1.; 2])?,
    ];
    let fillet = IsoCurve::new(axis(2, 0., 1.)?, vec![p, c, q], vec![0.5, 0.5, 1.])?;
    let orig = [first.jet_ordered(u, 1)?, second.jet_ordered(v, 1)?];
    let fil = [fillet.jet_ordered(0., 1)?, fillet.jet_ordered(1., 1)?];
    let gap = distance(orig[0][0], fil[0][0]).max(distance(orig[1][0], fil[1][0]));
    let tangent = angle(orig[0][1], fil[0][1])?.max(angle(orig[1][1], fil[1][1])?);
    gate("fillet_join_mm", gap, spec.position_tolerance_mm)?;
    gate("fillet_tangent_deg", tangent, spec.tangent_tolerance_deg)?;
    let mut radius_gap = 0.0_f64;
    for i in 0..=30 {
        let t = param([0., 1.], i, 30, 0.419);
        let p = fillet.jet_ordered(t, 1)?[0];
        let e = (distance(p, center) - r).abs();
        gate("fillet_radius_mm", e, spec.position_tolerance_mm)?;
        radius_gap = radius_gap.max(e);
    }
    Ok(NativeOrthogonalCurveFillet {
        original: [first.clone(), second.clone()],
        retained,
        fillet,
        original_trim_parameters: [u, v],
        center_mm: center,
        radius_mm: r,
        max_join_gap_mm: gap,
        max_join_tangent_angle_deg: tangent,
        max_fillet_radius_gap_mm: radius_gap,
    })
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativeCurveLineIntersectionSpec {
    pub axes: [usize; 3],
    pub position_tolerance_mm: f64,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativeCurveLineHit {
    pub original_curve_parameter: f64,
    pub original_line_parameter: f64,
    pub original_curve_position_mm: Point,
    pub original_line_position_mm: Point,
    pub lift_gap_mm: f64,
    pub transverse_tangent_angle_deg: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NativeCurveLineIntersection {
    pub original_curve: IsoCurve,
    pub original_line: IsoCurve,
    pub hits: Vec<NativeCurveLineHit>,
}
/// Transverse intersections of an actual original planar positive-weight
/// rational single-cell curve and actual original polynomial line segment.
/// Exact planar coordinate projection preserves source native curve basis;
/// existing homogeneous root isolation gives curve and segment parameters.
/// Map line fraction to its original native domain, independently verify
/// original 3D lifts at each hit. Tangencies/coincidences/unresolved roots
/// explicitly refuse; empty successful result means no admitted hit.
pub fn intersect_native_rational_curve_line(
    curve: &IsoCurve,
    line: &IsoCurve,
    spec: NativeCurveLineIntersectionSpec,
) -> R<NativeCurveLineIntersection> {
    use NativeCurveToolError::*;
    if !axes_valid(spec.axes) || !tol_valid(spec.position_tolerance_mm) {
        return Err(InvalidInput);
    }
    let a = curve.axis();
    if !(1..=6).contains(&a.degree()) || a.pole_count() != a.degree() + 1 || !admitted_line(line) {
        return Err(UnsupportedSource);
    }
    let plane = curve.poles()[0][spec.axes[2]];
    if curve
        .poles()
        .iter()
        .chain(line.poles())
        .any(|p| p[spec.axes[2]] != plane)
    {
        return Err(Noncoplanar);
    }
    let project = |p: Point| [p[spec.axes[0]], p[spec.axes[1]]];
    let uv = UvCurve::new(
        a.clone(),
        curve.poles().iter().map(|&p| project(p)).collect(),
        curve.weights().to_vec(),
    )?;
    if uv.weights() != curve.weights() {
        return Err(InexactArithmetic);
    }
    let hits = uv
        .intersect_segment(project(line.poles()[0]), project(line.poles()[1]))
        .map_err(UnresolvedOrTangentIntersection)?;
    let [lo, hi] = line.axis().domain();
    let mut actual = vec![];
    for h in hits {
        let p = if h.s == 0. {
            lo
        } else if h.s == 1. {
            hi
        } else {
            lo + (hi - lo) * h.s
        };
        let a = curve.jet_ordered(h.t, 1)?;
        let b = line.jet_ordered(p, 1)?;
        let gap = distance(a[0], b[0]);
        gate("curve_line_lift_mm", gap, spec.position_tolerance_mm)?;
        let tangent = angle(a[1], b[1])?;
        let transverse = tangent.min(180. - tangent);
        if !transverse.is_finite() || transverse <= 1e-8 {
            return Err(UnresolvedOrTangentIntersection(Error::Singular));
        }
        actual.push(NativeCurveLineHit {
            original_curve_parameter: h.t,
            original_line_parameter: p,
            original_curve_position_mm: a[0],
            original_line_position_mm: b[0],
            lift_gap_mm: gap,
            transverse_tangent_angle_deg: transverse,
        });
    }
    Ok(NativeCurveLineIntersection {
        original_curve: curve.clone(),
        original_line: line.clone(),
        hits: actual,
    })
}
