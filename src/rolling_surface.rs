//! Seeded native constant-radius rolling surface. Whole-interval seam lift
//! and local rank certificates are separate from sampled circular/contact
//! evidence. No global embedding or complete solid sewing claim.
use crate::{
    differential::certify_rational_surface_normal,
    intersection::validate_paired_pcurves,
    nurbs::{Axis, Surface},
    rolling_ball::{
        trace_rolling_ball_contacts, ContactError, ContactRequest, ContactStation,
        VariableContactStation, VariableContactTrace,
    },
    trim::UvCurve,
    Point,
};

#[derive(Clone, Copy, Debug)]
pub struct SweepOptions {
    pub tolerance_mm: f64,
    pub angle_deg: f64,
}
impl Default for SweepOptions {
    fn default() -> Self {
        Self {
            tolerance_mm: 0.01,
            angle_deg: 0.1,
        }
    }
}
#[derive(Clone, Debug, PartialEq)]
pub enum SweepError {
    InvalidInput,
    Contact(ContactError),
    UnsupportedArc,
    UncertifiedLift { span: usize, side: usize },
    UncertifiedRegularity,
    Tolerance { section_mm: f64, angle_deg: f64 },
}
#[derive(Clone, Debug)]
pub struct ContactSpan {
    /// Native cubic UV paths on the unchanged source supports.
    pub source_uv: [UvCurve; 2],
    /// Whole-span lift bounds to the two native sweep boundaries.
    pub lift_bound_mm: [f64; 2],
}
#[derive(Clone, Copy, Debug)]
pub struct SweepReport {
    pub max_lift_bound_mm: f64,
    pub max_section_error_mm: f64,
    pub max_radius_error_mm: f64,
    pub max_normal_angle_deg: f64,
    pub normal_lower_bound: f64,
    pub verified_stations: usize,
}
#[derive(Clone, Debug)]
pub struct RollingSurface {
    surface: Surface,
    sources: [Surface; 2],
    spans: Vec<ContactSpan>,
    report: SweepReport,
    signed_radii: [f64; 2],
}
impl RollingSurface {
    pub fn surface(&self) -> &Surface {
        &self.surface
    }
    pub fn spans(&self) -> &[ContactSpan] {
        &self.spans
    }
    pub fn report(&self) -> SweepReport {
        self.report
    }
    pub fn signed_radii(&self) -> [f64; 2] {
        self.signed_radii
    }
    pub fn matches_sources(&self, a: &Surface, b: &Surface) -> bool {
        self.sources[0] == *a && self.sources[1] == *b
    }
}
fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
fn len(a: Point) -> f64 {
    a[0].hypot(a[1]).hypot(a[2])
}
fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| a[i] - b[i])
}
fn unit(a: Point) -> Result<Point, SweepError> {
    let n = len(a);
    if n <= 1e-14 || !n.is_finite() {
        return Err(SweepError::UncertifiedRegularity);
    }
    Ok(a.map(|x| x / n))
}
type H = [f64; 4];
fn section(st: &ContactStation, radii: [f64; 2]) -> Result<[H; 3], SweepError> {
    let d = radii.map(|r| -r.signum());
    let n = std::array::from_fn::<_, 2, _>(|i| st.normals[i].map(|x| x * d[i]));
    let w = ((1. + dot(n[0], n[1])) * 0.5).sqrt();
    if !w.is_finite() || !(0.05..=0.999999).contains(&w) {
        return Err(SweepError::UnsupportedArc);
    }
    let radius = radii[0].abs();
    let mid: Point =
        std::array::from_fn(|i| w * st.center[i] + radius * (n[0][i] + n[1][i]) / (2. * w));
    Ok([
        [st.points[0][0], st.points[0][1], st.points[0][2], 1.],
        [mid[0], mid[1], mid[2], w],
        [st.points[1][0], st.points[1][1], st.points[1][2], 1.],
    ])
}
fn eval_section(h: [H; 3], v: f64) -> Point {
    let basis = [(1. - v).powi(2), 2. * v * (1. - v), v * v];
    let q: H = std::array::from_fn(|k| (0..3).map(|j| basis[j] * h[j][k]).sum());
    std::array::from_fn(|k| q[k] / q[3])
}
// Three-point derivative on an arbitrary increasing native gauge grid.
fn slope<const N: usize>(t: &[f64], y: &[[f64; N]], i: usize) -> [f64; N] {
    let j = i.saturating_sub(1).min(t.len() - 3);
    let x = t[i];
    let d: [f64; 3] = std::array::from_fn(|k| {
        let a = (k + 1) % 3;
        let b = (k + 2) % 3;
        ((x - t[j + a]) + (x - t[j + b])) / ((t[j + k] - t[j + a]) * (t[j + k] - t[j + b]))
    });
    // Subtract the station value to preserve constant channels exactly.
    std::array::from_fn(|k| (0..3).map(|l| d[l] * (y[j + l][k] - y[i][k])).sum())
}
fn cubic<const N: usize>(t: &[f64], y: &[[f64; N]], i: usize) -> [[f64; N]; 4] {
    let l = slope(t, y, i);
    let r = slope(t, y, i + 1);
    let dt = (t[i + 1] - t[i]) / 3.;
    [
        y[i],
        std::array::from_fn(|k| y[i][k] + dt * l[k]),
        std::array::from_fn(|k| y[i + 1][k] - dt * r[k]),
        y[i + 1],
    ]
}
fn axis(a: f64, b: f64) -> Result<Axis, SweepError> {
    Axis::new(3, [vec![a; 4], vec![b; 4]].concat()).map_err(|_| SweepError::InvalidInput)
}
/// Fits a single native rational (cubic-by-quadratic) minor-arc sweep with
/// continuous homogeneous longitudinal first derivatives. No trims or
/// solids are committed; callers must still establish global embedding.
pub fn build_rolling_surface(
    a: &Surface,
    b: &Surface,
    request: ContactRequest<'_>,
    options: SweepOptions,
) -> Result<RollingSurface, SweepError> {
    let t = request.stations;
    let dense = dense_grid(t, options)?;
    let trace = trace_rolling_ball_contacts(
        a,
        b,
        ContactRequest {
            stations: &dense,
            ..request
        },
    )
    .map_err(SweepError::Contact)?;
    let radii = trace.signed_radii();
    let samples = trace
        .contacts()
        .iter()
        .map(|st| {
            Ok(SweepSample {
                contact: st.clone(),
                section: section(st, radii)?,
                radius: radii[0].abs(),
                envelope: None,
            })
        })
        .collect::<Result<Vec<_>, SweepError>>()?;
    let fit = fit_sections(a, b, t, &dense, &samples, options)?;
    Ok(RollingSurface {
        surface: fit.surface,
        sources: [a.clone(), b.clone()],
        spans: fit.spans,
        report: fit.report,
        signed_radii: radii,
    })
}

fn dense_grid(t: &[f64], options: SweepOptions) -> Result<Vec<f64>, SweepError> {
    if !(3..=85).contains(&t.len())
        || t.windows(2).any(|w| w[0] >= w[1])
        || !options.tolerance_mm.is_finite()
        || options.tolerance_mm <= 0.
        || options.tolerance_mm > 0.01
        || !options.angle_deg.is_finite()
        || options.angle_deg <= 0.
        || options.angle_deg > 0.1
    {
        return Err(SweepError::InvalidInput);
    }
    // Interleaved stations are independent original-support correction points,
    // not interpolation anchors except every fourth.
    let mut dense = vec![t[0]];
    for w in t.windows(2) {
        dense.extend((1..=4).map(|i| {
            if i == 4 {
                w[1]
            } else {
                w[0] + (w[1] - w[0]) * i as f64 / 4.
            }
        }));
    }
    Ok(dense)
}

struct SweepSample {
    contact: ContactStation,
    section: [H; 3],
    radius: f64,
    envelope: Option<(Point, f64)>,
}
struct FittedSweep {
    surface: Surface,
    spans: Vec<ContactSpan>,
    report: SweepReport,
    max_envelope_mm: f64,
}
fn fit_sections(
    a: &Surface,
    b: &Surface,
    t: &[f64],
    dense: &[f64],
    samples: &[SweepSample],
    options: SweepOptions,
) -> Result<FittedSweep, SweepError> {
    let anchors = samples.iter().step_by(4).collect::<Vec<_>>();
    let sections = anchors.iter().map(|s| s.section).collect::<Vec<_>>();
    let mut poles = Vec::new();
    let mut weights = Vec::new();
    for row in 0..3 {
        let y = sections.iter().map(|s| s[row]).collect::<Vec<_>>();
        for i in 0..t.len() - 1 {
            let h = cubic(t, &y, i);
            for q in h.into_iter().skip(usize::from(i > 0)) {
                if q[3] <= 0. || q.iter().any(|x| !x.is_finite()) {
                    return Err(SweepError::UncertifiedRegularity);
                }
                poles.push([q[0] / q[3], q[1] / q[3], q[2] / q[3]]);
                weights.push(q[3]);
            }
        }
    }
    let mut knots = vec![t[0]; 4];
    for &k in &t[1..t.len() - 1] {
        knots.extend([k; 3]);
    }
    knots.extend([t[t.len() - 1]; 4]);
    let u = Axis::new(3, knots).map_err(|_| SweepError::InvalidInput)?;
    let v = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).map_err(|_| SweepError::InvalidInput)?;
    let surface =
        Surface::new(u, v, poles, weights).map_err(|_| SweepError::UncertifiedRegularity)?;
    let middle = surface
        .jet_ordered(t[t.len() / 2], 0.5, 1)
        .map_err(|_| SweepError::UncertifiedRegularity)?;
    let certificate = certify_rational_surface_normal(&surface, cross(middle[1][0], middle[0][1]))
        .map_err(|_| SweepError::UncertifiedRegularity)?;
    let y: [Vec<[f64; 2]>; 2] = std::array::from_fn(|j| {
        anchors
            .iter()
            .map(|s| [s.contact.parameters[2 * j], s.contact.parameters[2 * j + 1]])
            .collect()
    });
    let mut spans = Vec::new();
    let mut report = SweepReport {
        max_lift_bound_mm: 0.,
        max_section_error_mm: 0.,
        max_radius_error_mm: 0.,
        max_normal_angle_deg: 0.,
        normal_lower_bound: certificate.lower_bound,
        verified_stations: dense.len(),
    };
    for i in 0..t.len() - 1 {
        let p = axis(t[i], t[i + 1])?;
        let mut source_curves = Vec::new();
        let mut bounds = [0.; 2];
        for side in 0..2 {
            let err = || SweepError::UncertifiedLift { span: i, side };
            let source = UvCurve::new(p.clone(), cubic(t, &y[side], i).to_vec(), vec![1.; 4])
                .map_err(|_| err())?;
            let boundary = UvCurve::new(
                Axis::new(1, vec![t[i], t[i], t[i + 1], t[i + 1]]).map_err(|_| err())?,
                vec![[t[i], side as f64], [t[i + 1], side as f64]],
                vec![1.; 2],
            )
            .map_err(|_| err())?;
            let evidence = validate_paired_pcurves(
                [a, b][side],
                &surface,
                &source,
                &boundary,
                options.tolerance_mm,
            )
            .map_err(|_| err())?;
            bounds[side] = evidence.lift_gap_bound_mm;
            report.max_lift_bound_mm = report.max_lift_bound_mm.max(bounds[side]);
            source_curves.push(source);
        }
        spans.push(ContactSpan {
            source_uv: source_curves
                .try_into()
                .map_err(|_| SweepError::InvalidInput)?,
            lift_bound_mm: bounds,
        });
    }
    let mut signs = [0.; 2];
    let mut max_envelope_mm = 0.0_f64;
    for (index, sample) in samples.iter().enumerate() {
        let st = &sample.contact;
        let t = dense[index];
        let h = sample.section;
        for j in 0..=12 {
            let v = j as f64 / 12.;
            let q = surface
                .jet_ordered(t, v, 1)
                .map_err(|_| SweepError::UncertifiedRegularity)?;
            report.max_section_error_mm = report
                .max_section_error_mm
                .max(len(sub(q[0][0], eval_section(h, v))));
            report.max_radius_error_mm = report
                .max_radius_error_mm
                .max((len(sub(q[0][0], st.center)) - sample.radius).abs());
            if let Some((velocity, dr)) = sample.envelope {
                let residual = (dot(sub(q[0][0], st.center), velocity) + sample.radius * dr).abs()
                    / len(velocity);
                max_envelope_mm = max_envelope_mm.max(residual);
            }
            if j == 0 || j == 12 {
                let side = usize::from(j == 12);
                let normal = unit(cross(q[1][0], q[0][1]))?;
                let mapped = spans[(index / 4).min(spans.len() - 1)].source_uv[side]
                    .jet(t)
                    .map_err(|_| SweepError::UncertifiedRegularity)?[0];
                let original = [a, b][side]
                    .jet_ordered(mapped[0], mapped[1], 1)
                    .map_err(|_| SweepError::UncertifiedRegularity)?;
                let original_normal = unit(cross(original[1][0], original[0][1]))?;
                let align = dot(normal, original_normal);
                if index == 0 {
                    signs[side] = align.signum();
                }
                if signs[side] * align <= 0. {
                    return Err(SweepError::UncertifiedRegularity);
                }
                let angle = len(cross(normal, original_normal))
                    .atan2(align.abs())
                    .to_degrees();
                report.max_normal_angle_deg = report.max_normal_angle_deg.max(angle);
            }
        }
    }
    if max_envelope_mm > options.tolerance_mm
        || report.max_section_error_mm > options.tolerance_mm
        || report.max_radius_error_mm > options.tolerance_mm
        || report.max_normal_angle_deg > options.angle_deg
    {
        return Err(SweepError::Tolerance {
            section_mm: report
                .max_section_error_mm
                .max(report.max_radius_error_mm)
                .max(max_envelope_mm),
            angle_deg: report.max_normal_angle_deg,
        });
    }
    Ok(FittedSweep {
        surface,
        spans,
        report,
        max_envelope_mm,
    })
}
/// Native variable-radius envelope refit. Its exact reference section is a
/// small circle on the moving sphere, not a great circle through its center.
#[derive(Clone, Debug)]
pub struct VariableRollingSurface {
    surface: Surface,
    spans: Vec<ContactSpan>,
    sources: [Surface; 2],
    signs: [f64; 2],
    report: SweepReport,
    max_envelope_mm: f64,
}
impl VariableRollingSurface {
    pub fn surface(&self) -> &Surface {
        &self.surface
    }
    pub fn spans(&self) -> &[ContactSpan] {
        &self.spans
    }
    pub fn report(&self) -> SweepReport {
        self.report
    }
    pub fn max_sampled_envelope_residual_mm(&self) -> f64 {
        self.max_envelope_mm
    }
    pub fn normal_signs(&self) -> [f64; 2] {
        self.signs
    }
    pub fn matches_sources(&self, a: &Surface, b: &Surface) -> bool {
        self.sources[0] == *a && self.sources[1] == *b
    }
}
fn variable_section(st: &VariableContactStation) -> Result<SweepSample, SweepError> {
    let c = &st.contact;
    let speed = len(st.center_derivative);
    let fraction = st.radius_derivative / speed;
    if !speed.is_finite() || speed <= 1e-12 || !fraction.is_finite() || fraction.abs() >= 1. - 1e-9
    {
        return Err(SweepError::UnsupportedArc);
    }
    let direction = unit(st.center_derivative)?;
    let q: Point = std::array::from_fn(|i| c.center[i] - st.radius * fraction * direction[i]);
    let rho = st.radius * (1. - fraction * fraction).sqrt();
    let delta = c.points.map(|p| sub(p, q));
    // Both actual original contacts must belong to the same envelope plane
    // and correct section radius before rational fitting is admitted.
    for d in delta {
        if dot(d, direction).abs() > 1e-8 || (len(d) - rho).abs() > 1e-8 {
            return Err(SweepError::UnsupportedArc);
        }
    }
    let n = [unit(delta[0])?, unit(delta[1])?];
    let w = ((1. + dot(n[0], n[1])) * 0.5).sqrt();
    if !w.is_finite() || !(0.05..=0.999999).contains(&w) {
        return Err(SweepError::UnsupportedArc);
    }
    let mid: Point = std::array::from_fn(|i| w * q[i] + rho * (n[0][i] + n[1][i]) / (2. * w));
    Ok(SweepSample {
        contact: c.clone(),
        radius: st.radius,
        section: [
            [c.points[0][0], c.points[0][1], c.points[0][2], 1.],
            [mid[0], mid[1], mid[2], w],
            [c.points[1][0], c.points[1][1], c.points[1][2], 1.],
        ],
        envelope: Some((st.center_derivative, st.radius_derivative)),
    })
}
/// Replays original variable contacts on their exact immutable source charts,
/// then fits the small-circle envelope with certified whole boundary lifts
/// and sampled radius/envelope/tangency evidence. No global embedding claim.
pub fn build_variable_rolling_surface(
    a: &Surface,
    b: &Surface,
    trace: &VariableContactTrace,
    stations: &[f64],
    options: SweepOptions,
) -> Result<VariableRollingSurface, SweepError> {
    if !trace.matches_sources(a, b) {
        return Err(SweepError::InvalidInput);
    }
    let dense = dense_grid(stations, options)?;
    let samples = dense
        .iter()
        .map(|&t| variable_section(&trace.evaluate_at(t).map_err(SweepError::Contact)?))
        .collect::<Result<Vec<_>, _>>()?;
    let fit = fit_sections(a, b, stations, &dense, &samples, options)?;
    Ok(VariableRollingSurface {
        surface: fit.surface,
        spans: fit.spans,
        report: fit.report,
        sources: [a.clone(), b.clone()],
        signs: trace.normal_signs(),
        max_envelope_mm: fit.max_envelope_mm,
    })
}

/// Bounded native trimmed and sewn open variable rolling sheet.
pub mod trimmed;
