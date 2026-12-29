//! Exact native full revolve of an admitted closed circular rational
//! meridian: embedded ring torus with real closed periodic sewing.
use super::{
    slab_partial::{exact_add, exact_mul, exact_sub},
    Positive,
};
use crate::{
    cross,
    differential::{compare_ordered, NormalAlignment},
    distance, norm,
    nurbs::{Axis, IsoCurve, Surface},
    sewing::{
        sew_closed_native_trim_shell, NativeSewArc, NativeSewError, NativeSewFace, NativeTrimShell,
    },
    trim::{FreeTrimRegion, UvCurve},
    Error, Point,
};
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativeRationalRevolveSpec {
    /// World radial x/y coordinate components followed by axial component.
    pub axes: [usize; 3],
    pub axis_center_mm: [f64; 2],
    pub axial_center_mm: f64,
    pub major_radius_mm: f64,
    pub minor_radius_mm: f64,
    /// Original meridian traversal sign and requested angular traversal sign.
    pub meridian_sign: i8,
    pub angular_sign: i8,
    pub position_tolerance_mm: f64,
    pub first_jet_tolerance_mm_per_native_parameter: f64,
    pub second_jet_tolerance_mm_per_native_parameter_squared: f64,
    pub normal_tolerance_deg: f64,
    pub shape_tolerance_per_mm: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub enum NativeRationalRevolveError {
    InvalidInput,
    AxisOrSpindle {
        major_radius_mm: f64,
        minor_radius_mm: f64,
    },
    /// Only the actual closed four-quadrant native circular meridian
    /// profile is admitted. Open/other/rational near-circles refuse.
    UnsupportedMeridianProfile,
    IncompatibleMeridianWeights,
    InexactArithmetic,
    Geometry(Error),
    Sewing(NativeSewError),
    Residual {
        metric: &'static str,
        value: f64,
        target: f64,
    },
}
impl From<Error> for NativeRationalRevolveError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl From<NativeSewError> for NativeRationalRevolveError {
    fn from(e: NativeSewError) -> Self {
        Self::Sewing(e)
    }
}
impl std::fmt::Display for NativeRationalRevolveError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "native rational revolve: {self:?}")
    }
}
impl std::error::Error for NativeRationalRevolveError {}
type R<T> = Result<T, NativeRationalRevolveError>;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativeRevolveFaceSource {
    pub face_id: u64,
    pub original_meridian_span: [f64; 2],
    pub meridian_span_index: usize,
    /// Native rational angular chart, not radians.
    pub angular_chart: [f64; 2],
    pub angular_quadrant: usize,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativeRevolveCertificate {
    pub source_meridian_spans: usize,
    pub exact_product_weights_per_face: usize,
    pub minimum_radial_distance_mm: f64,
    pub jacobian_area_lower_mm2_per_native_uv: f64,
    pub geometric_angular_g2: bool,
    pub geometric_meridian_g2: bool,
    /// Actual analytic torus profile is embedded modulo two periodic seams;
    /// the native shell is separately sewn. Not a generic enclosure validator.
    pub embedded_periodic_surface: bool,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativeRevolveEvidence {
    pub face_stations: usize,
    pub original_source_stations: usize,
    pub original_meridian_station_gap_mm: f64,
    pub max_position_gap_mm: f64,
    pub max_first_jet_gap_mm_per_native_parameter: f64,
    pub max_second_jet_gap_mm_per_native_parameter_squared: f64,
    pub max_mixed_jet_gap_mm_per_native_uv: f64,
    pub max_outward_normal_angle_deg: f64,
    pub min_observed_jacobian_area_mm2_per_native_uv: f64,
    pub seam_stations: usize,
    pub max_seam_position_gap_mm: f64,
    pub max_seam_normal_angle_deg: f64,
    pub max_seam_shape_gap_per_mm: f64,
    pub max_paired_lift_bound_mm: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NativeRationalRevolve {
    pub original_meridian: IsoCurve,
    pub shell: NativeTrimShell,
    pub face_sources: Vec<NativeRevolveFaceSource>,
    /// Actual stable edges identifying periodic meridian/angle wrap.
    pub meridian_wrap_edges: [u64; 4],
    pub angular_wrap_edges: [u64; 4],
    pub certificate: NativeRevolveCertificate,
    pub evidence: NativeRevolveEvidence,
}

const MERIDIAN_POINTS: [[f64; 2]; 9] = [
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
const MERIDIAN_WEIGHTS: [f64; 9] = [0.5, 0.5, 1., 0.5, 0.5, 0.5, 1., 0.5, 0.5];
fn quad_axis(lo: f64, hi: f64) -> R<Axis> {
    Ok(Axis::new(2, vec![lo, lo, lo, hi, hi, hi])?)
}
fn line(a: [f64; 2], b: [f64; 2]) -> R<UvCurve> {
    Ok(UvCurve::new(
        Axis::new(1, vec![0., 0., 1., 1.])?,
        vec![a, b],
        vec![1.; 2],
    )?)
}
fn plus(a: f64, b: f64) -> R<f64> {
    exact_add(a, b).ok_or(NativeRationalRevolveError::InexactArithmetic)
}
fn sub(a: f64, b: f64) -> R<f64> {
    exact_sub(a, b).ok_or(NativeRationalRevolveError::InexactArithmetic)
}
fn mul(a: f64, b: f64) -> R<f64> {
    exact_mul(a, b).ok_or(NativeRationalRevolveError::InexactArithmetic)
}
fn gate(metric: &'static str, value: f64, target: f64) -> R<()> {
    if !value.is_finite() || value > target {
        return Err(NativeRationalRevolveError::Residual {
            metric,
            value,
            target,
        });
    }
    Ok(())
}
fn vertex(m: usize, a: usize) -> u64 {
    1 + (m % 4 * 4 + a % 4) as u64
}
fn angular_edge(m: usize, a: usize) -> u64 {
    1 + (m % 4 * 4 + a % 4) as u64
}
fn meridian_edge(m: usize, a: usize) -> u64 {
    17 + (m % 4 * 4 + a % 4) as u64
}
fn face_id(m: usize, a: usize) -> u64 {
    1 + (m * 4 + a) as u64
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
fn native_profile_spans(c: &IsoCurve, spec: NativeRationalRevolveSpec) -> R<[f64; 5]> {
    use NativeRationalRevolveError::*;
    let a = c.axis();
    if a.degree() != 2 || a.pole_count() != 9 {
        return Err(UnsupportedMeridianProfile);
    }
    let k = a.knots();
    let stations = [k[2], k[3], k[5], k[7], k[9]];
    if stations.windows(2).any(|p| p[0] >= p[1])
        || k != [
            vec![stations[0]; 3],
            vec![stations[1]; 2],
            vec![stations[2]; 2],
            vec![stations[3]; 2],
            vec![stations[4]; 3],
        ]
        .concat()
    {
        return Err(UnsupportedMeridianProfile);
    }
    if c.weights() != MERIDIAN_WEIGHTS {
        return Err(IncompatibleMeridianWeights);
    }
    let r = spec.minor_radius_mm;
    for (i, xy) in MERIDIAN_POINTS.into_iter().enumerate() {
        let mut p = [0.; 3];
        p[spec.axes[0]] = plus(
            spec.axis_center_mm[0],
            plus(spec.major_radius_mm, mul(r, xy[0])?)?,
        )?;
        p[spec.axes[1]] = spec.axis_center_mm[1];
        p[spec.axes[2]] = plus(
            spec.axial_center_mm,
            mul(f64::from(spec.meridian_sign), mul(r, xy[1])?)?,
        )?;
        if c.poles()[i] != p {
            return Err(UnsupportedMeridianProfile);
        }
    }
    Ok(stations)
}
fn source_cell(original: &IsoCurve, m: usize, stations: [f64; 5]) -> R<IsoCurve> {
    Ok(IsoCurve::new(
        quad_axis(stations[m], stations[m + 1])?,
        original.poles()[2 * m..=2 * m + 2].to_vec(),
        original.weights()[2 * m..=2 * m + 2].to_vec(),
    )?)
}
fn make_face(
    original: &IsoCurve,
    m: usize,
    a: usize,
    stations: [f64; 5],
    spec: NativeRationalRevolveSpec,
    reversed: bool,
) -> R<NativeSewFace> {
    let cell = source_cell(original, m, stations)?;
    let u = [stations[m], stations[m + 1]];
    let v = [a as f64, (a + 1) as f64];
    let mut poles = vec![];
    let mut weights = vec![];
    for j in 0..3 {
        let xy = MERIDIAN_POINTS[2 * a + j];
        let aw = MERIDIAN_WEIGHTS[2 * a + j];
        for (&src, &w) in cell.poles().iter().zip(cell.weights()) {
            let rho = sub(src[spec.axes[0]], spec.axis_center_mm[0])?;
            let mut p = src;
            p[spec.axes[0]] = plus(spec.axis_center_mm[0], mul(rho, xy[0])?)?;
            p[spec.axes[1]] = plus(
                spec.axis_center_mm[1],
                mul(rho, mul(xy[1], f64::from(spec.angular_sign))?)?,
            )?;
            poles.push(p);
            weights.push(mul(w, aw)?);
        }
    }
    let s = Surface::new(
        cell.axis().clone(),
        quad_axis(v[0], v[1])?,
        poles,
        weights.clone(),
    )?;
    if s.weights() != weights {
        return Err(NativeRationalRevolveError::InexactArithmetic);
    }
    let corners = [[u[0], v[0]], [u[1], v[0]], [u[1], v[1]], [u[0], v[1]]];
    let ring = (0..4)
        .map(|i| line(corners[i], corners[(i + 1) % 4]))
        .collect::<R<Vec<_>>>()?;
    let vertices = [
        vertex(m, a),
        vertex(m + 1, a),
        vertex(m + 1, a + 1),
        vertex(m, a + 1),
    ];
    let edges = [
        angular_edge(m, a),
        meridian_edge(m + 1, a),
        angular_edge(m, a + 1),
        meridian_edge(m, a),
    ];
    Ok(NativeSewFace {
        id: face_id(m, a),
        region: FreeTrimRegion::new(s, ring, vec![])?,
        reversed,
        arcs: (0..4)
            .map(|i| NativeSewArc {
                edge_id: edges[i],
                vertices: [vertices[i], vertices[(i + 1) % 4]],
            })
            .collect(),
    })
}
// Independent analytic rational angular chart through order two. Alternate
// gauge [1,1/2,1/2] is the reversed first-gauge chart with start/end exchanged.
fn angular_jet(a: usize, t: f64, sign: i8) -> [[f64; 2]; 3] {
    let reverse = a % 2 == 1;
    let x = if reverse { 1. - t } else { t };
    let d = 1. + x * x;
    let f = [
        (1. - x * x) / d,
        -4. * x / (d * d),
        4. * (3. * x * x - 1.) / d.powi(3),
    ];
    let g = [
        2. * x / d,
        2. * (1. - x * x) / (d * d),
        -4. * x * (3. - x * x) / d.powi(3),
    ];
    let begin = MERIDIAN_POINTS[2 * a];
    let end = MERIDIAN_POINTS[2 * a + 2];
    std::array::from_fn(|k| {
        let p = if reverse { g[k] } else { f[k] };
        let q = if reverse { f[k] } else { g[k] };
        let flip = if reverse && k == 1 { -1. } else { 1. };
        [
            (begin[0] * p + end[0] * q) * flip,
            (begin[1] * p + end[1] * q) * flip * f64::from(sign),
        ]
    })
}
fn oriented_angle(a: Point, b: Point) -> R<f64> {
    let n = norm(a);
    let m = norm(b);
    if !n.is_finite() || !m.is_finite() || n <= 0. || m <= 0. {
        return Err(NativeRationalRevolveError::InexactArithmetic);
    }
    let a = a.map(|x| x / n);
    let b = b.map(|x| x / m);
    Ok(norm(cross(a, b))
        .atan2(a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>())
        .to_degrees())
}
/// Actual full rational revolve of an original four-span closed circular
/// meridian with positive radius throughout (major > minor). Each original
/// native meridian cell × native angular quarter yields exact product-weight
/// degree-(2,2) geometry, all original native parameters retained.
/// Alternating dyadic angular weights yield exact rational angular charts
/// tan-half-angle t and reversed t. All 16 disk faces are sewn in a 4×4
/// periodic quotient, stable wrap edges in each direction, genus 1.
/// Original meridian and angular geometry are injective modulo the periodic
/// identifications. Jacobian = r*(R+r cos(phi))*|phi'|*|theta'|, with
/// |phi'|≥1/native meridian span and |theta'|≥1 on every quarter.
/// No axis-crossing/spindle/horn, partial or arbitrary profile revolve,
/// generic enclosure/volume proof, or periodic control-basis claim.
pub fn revolve_native_closed_rational_meridian(
    original: &IsoCurve,
    spec: NativeRationalRevolveSpec,
) -> R<NativeRationalRevolve> {
    use NativeRationalRevolveError::*;
    let mut axes = spec.axes;
    axes.sort_unstable();
    let r = spec.minor_radius_mm;
    let major = spec.major_radius_mm;
    if axes != [0, 1, 2]
        || ![-1, 1].contains(&spec.meridian_sign)
        || ![-1, 1].contains(&spec.angular_sign)
        || !spec.axis_center_mm.iter().all(|x| x.is_finite())
        || !spec.axial_center_mm.is_finite()
        || !major.is_finite()
        || !r.is_finite()
        || r <= 0.
        || major <= 0.
        || [
            spec.position_tolerance_mm,
            spec.first_jet_tolerance_mm_per_native_parameter,
            spec.second_jet_tolerance_mm_per_native_parameter_squared,
            spec.normal_tolerance_deg,
            spec.shape_tolerance_per_mm,
        ]
        .iter()
        .any(|&x| !x.is_finite() || x <= 0. || x > 0.01)
    {
        return Err(InvalidInput);
    }
    if major <= r {
        return Err(AxisOrSpindle {
            major_radius_mm: major,
            minor_radius_mm: r,
        });
    }
    let radius = sub(major, r)?;
    let stations = native_profile_spans(original, spec)?;
    let mut max_span = 0.0_f64;
    for s in stations.windows(2) {
        max_span = max_span.max(sub(s[1], s[0])?);
    }
    let area_bound = Positive::exact(r)
        .mul(Positive::exact(radius))
        .div_exact(max_span)
        .div_exact(2.)
        .lo;
    if !area_bound.is_finite() || area_bound <= 0. {
        return Err(InexactArithmetic);
    }
    let odd = (spec.axes[0] > spec.axes[1]) as usize
        + (spec.axes[0] > spec.axes[2]) as usize
        + (spec.axes[1] > spec.axes[2]) as usize;
    let reversed = (odd % 2 == 0) == (spec.meridian_sign * spec.angular_sign == 1);
    let mut faces = Vec::with_capacity(16);
    let mut face_sources = Vec::with_capacity(16);
    for m in 0..4 {
        for a in 0..4 {
            faces.push(make_face(original, m, a, stations, spec, reversed)?);
            face_sources.push(NativeRevolveFaceSource {
                face_id: face_id(m, a),
                original_meridian_span: [stations[m], stations[m + 1]],
                meridian_span_index: m,
                angular_chart: [a as f64, (a + 1) as f64],
                angular_quadrant: a,
            });
        }
    }
    let shell = sew_closed_native_trim_shell(&faces, spec.position_tolerance_mm)?;
    if shell.faces().len() != 16
        || shell.edges().len() != 32
        || shell.vertex_count() != 16
        || shell.euler_characteristic() != 0
        || shell.genus() != 1
    {
        return Err(InexactArithmetic);
    }
    let mut e = NativeRevolveEvidence {
        face_stations: 0,
        original_source_stations: 0,
        original_meridian_station_gap_mm: 0.,
        max_position_gap_mm: 0.,
        max_first_jet_gap_mm_per_native_parameter: 0.,
        max_second_jet_gap_mm_per_native_parameter_squared: 0.,
        max_mixed_jet_gap_mm_per_native_uv: 0.,
        max_outward_normal_angle_deg: 0.,
        min_observed_jacobian_area_mm2_per_native_uv: f64::INFINITY,
        seam_stations: 0,
        max_seam_position_gap_mm: 0.,
        max_seam_normal_angle_deg: 0.,
        max_seam_shape_gap_per_mm: 0.,
        max_paired_lift_bound_mm: 0.,
    };
    for fs in &face_sources {
        let surface = shell.faces()[(fs.face_id - 1) as usize].region.surface();
        let cell = source_cell(original, fs.meridian_span_index, stations)?;
        for i in 0..=10 {
            let u = param(fs.original_meridian_span, i, 10, 0.283);
            // Original input native basis is evaluated independently inside
            // cells; exact cell extraction supplies source one-sided jets at
            // boundaries where second parametric speeds need not agree.
            let c = if i == 0 || i == 10 {
                cell.jet_ordered(u, 2)?
            } else {
                original.jet_ordered(u, 2)?
            };
            let full = original.jet_ordered(u, 0)?[0];
            let rho = c[0][spec.axes[0]] - spec.axis_center_mm[0];
            let axial = c[0][spec.axes[2]];
            let dr = c[1][spec.axes[0]];
            let ddr = c[2][spec.axes[0]];
            for j in 0..=10 {
                let v = param(fs.angular_chart, j, 10, 0.419);
                let [q, dq, ddq] = angular_jet(
                    fs.angular_quadrant,
                    v - fs.angular_chart[0],
                    spec.angular_sign,
                );
                let mut pos = [0.; 3];
                let mut du = [0.; 3];
                let mut dv = [0.; 3];
                let mut duu = [0.; 3];
                let mut duv = [0.; 3];
                let mut dvv = [0.; 3];
                let mut outward = [0.; 3];
                for k in 0..2 {
                    let a = spec.axes[k];
                    pos[a] = spec.axis_center_mm[k] + rho * q[k];
                    du[a] = dr * q[k];
                    dv[a] = rho * dq[k];
                    duu[a] = ddr * q[k];
                    duv[a] = dr * dq[k];
                    dvv[a] = rho * ddq[k];
                    outward[a] = (rho - major) * q[k] / r;
                }
                let z = spec.axes[2];
                pos[z] = axial;
                du[z] = c[1][z];
                duu[z] = c[2][z];
                outward[z] = (axial - spec.axial_center_mm) / r;
                let s = surface.jet_ordered(u, v, 2)?;
                let pg = distance(pos, s[0][0]);
                let fg = distance(du, s[1][0]).max(distance(dv, s[0][1]));
                let sg = distance(duu, s[2][0]).max(distance(dvv, s[0][2]));
                let mg = distance(duv, s[1][1]);
                let normal = cross(s[1][0], s[0][1]);
                let area = norm(normal);
                let angle =
                    oriented_angle(if reversed { normal.map(|v| -v) } else { normal }, outward)?;
                gate("position_mm", pg, spec.position_tolerance_mm)?;
                gate(
                    "first_jet",
                    fg,
                    spec.first_jet_tolerance_mm_per_native_parameter,
                )?;
                gate(
                    "second_jet",
                    sg,
                    spec.second_jet_tolerance_mm_per_native_parameter_squared,
                )?;
                gate(
                    "mixed_jet",
                    mg,
                    spec.second_jet_tolerance_mm_per_native_parameter_squared,
                )?;
                gate("outward_normal_deg", angle, spec.normal_tolerance_deg)?;
                if !area.is_finite() || area < area_bound {
                    return Err(InexactArithmetic);
                }
                e.face_stations += 1;
                e.max_position_gap_mm = e.max_position_gap_mm.max(pg);
                e.max_first_jet_gap_mm_per_native_parameter =
                    e.max_first_jet_gap_mm_per_native_parameter.max(fg);
                e.max_second_jet_gap_mm_per_native_parameter_squared =
                    e.max_second_jet_gap_mm_per_native_parameter_squared.max(sg);
                e.max_mixed_jet_gap_mm_per_native_uv = e.max_mixed_jet_gap_mm_per_native_uv.max(mg);
                e.max_outward_normal_angle_deg = e.max_outward_normal_angle_deg.max(angle);
                e.min_observed_jacobian_area_mm2_per_native_uv =
                    e.min_observed_jacobian_area_mm2_per_native_uv.min(area);
                if (fs.angular_quadrant == 0 && j == 0) || (fs.angular_quadrant == 3 && j == 10) {
                    let gap = distance(full, s[0][0]);
                    gate("original_meridian_mm", gap, spec.position_tolerance_mm)?;
                    e.original_source_stations += 1;
                    e.original_meridian_station_gap_mm =
                        e.original_meridian_station_gap_mm.max(gap);
                }
            }
        }
    }
    for edge in shell.edges() {
        let [a, b] = edge.uses;
        let fa = &shell.faces()[(a.face_id - 1) as usize];
        let fb = &shell.faces()[(b.face_id - 1) as usize];
        let ca = &fa.region.loops()[0][a.arc_index];
        let cb = &fb.region.loops()[0][b.arc_index];
        let same = fa.arcs[a.arc_index].vertices == fb.arcs[b.arc_index].vertices;
        for j in 0..=16 {
            let f = param([0., 1.], j, 16, 0.319);
            let ax = ca.jet(f)?[0];
            let bx = cb.jet(if same { f } else { 1. - f })?[0];
            let x = fa.region.surface().jet_ordered(ax[0], ax[1], 2)?;
            let y = fb.region.surface().jet_ordered(bx[0], bx[1], 2)?;
            let q = compare_ordered(&x, &y, NormalAlignment::Same, 2)?;
            let angle = q.normal_angle_deg.ok_or(InexactArithmetic)?;
            let shape = q.shape_operator_gap.ok_or(InexactArithmetic)?;
            gate("seam_mm", q.position_gap_mm, spec.position_tolerance_mm)?;
            gate("seam_normal_deg", angle, spec.normal_tolerance_deg)?;
            gate("seam_shape_per_mm", shape, spec.shape_tolerance_per_mm)?;
            e.seam_stations += 1;
            e.max_seam_position_gap_mm = e.max_seam_position_gap_mm.max(q.position_gap_mm);
            e.max_seam_normal_angle_deg = e.max_seam_normal_angle_deg.max(angle);
            e.max_seam_shape_gap_per_mm = e.max_seam_shape_gap_per_mm.max(shape);
        }
        e.max_paired_lift_bound_mm = e
            .max_paired_lift_bound_mm
            .max(edge.evidence.lift_gap_bound_mm);
    }
    Ok(NativeRationalRevolve {
        original_meridian: original.clone(),
        shell,
        face_sources,
        evidence: e,
        meridian_wrap_edges: std::array::from_fn(|a| meridian_edge(0, a)),
        angular_wrap_edges: std::array::from_fn(|m| angular_edge(m, 0)),
        certificate: NativeRevolveCertificate {
            source_meridian_spans: 4,
            exact_product_weights_per_face: 9,
            minimum_radial_distance_mm: radius,
            jacobian_area_lower_mm2_per_native_uv: area_bound,
            geometric_angular_g2: true,
            geometric_meridian_g2: true,
            embedded_periodic_surface: true,
        },
    })
}
