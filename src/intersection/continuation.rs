//! Pseudo-arclength continuation across turning points of native UV axes.
//! Closed means a numerically validated return to the initial paired
//! parameter station, not a certified continuous trim or all-root proof.
use super::{
    dot, normalized, scale, sub, Pair, State, TraceAxis, TraceOptions, TraceSample, TraceStatus,
};
use crate::{cross, distance, norm, nurbs::Surface, Error};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LoopTraceOptions {
    pub max_step: f64,
    pub min_step: f64,
    pub max_samples: usize,
    pub max_iterations: usize,
    pub tolerance_mm: f64,
    pub min_crossing_angle_deg: f64,
    pub reverse: bool,
}
impl Default for LoopTraceOptions {
    fn default() -> Self {
        Self {
            max_step: 0.035,
            min_step: 1e-5,
            max_samples: 2048,
            max_iterations: 24,
            tolerance_mm: 1e-9,
            min_crossing_angle_deg: 0.1,
            reverse: false,
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LoopTraceStatus {
    Closed,
    OutsideDomain,
    SingularOrTangential,
    CorrectionFailed,
    BudgetExhausted,
}
impl From<TraceStatus> for LoopTraceStatus {
    fn from(s: TraceStatus) -> Self {
        match s {
            TraceStatus::OutsideDomain => Self::OutsideDomain,
            TraceStatus::SingularOrTangential => Self::SingularOrTangential,
            TraceStatus::BudgetExhausted => Self::BudgetExhausted,
            _ => Self::CorrectionFailed,
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LoopTraceSample {
    pub sample: TraceSample,
    /// Unit tangent in normalized four-parameter space.
    pub tangent_uv: [f64; 4],
    pub gauge: TraceAxis,
    /// Accumulated normalized parameter chord length, not exact arclength.
    pub accumulated_parameter_length: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct LoopTraceReport {
    pub status: LoopTraceStatus,
    pub samples: Vec<LoopTraceSample>,
    pub max_gap_mm: f64,
    pub closure_normalized_gap: Option<f64>,
    pub closure_world_gap_mm: Option<f64>,
    pub closure_tangent_alignment: Option<f64>,
    pub correction_attempts: usize,
}
const AXES: [TraceAxis; 4] = [TraceAxis::AU, TraceAxis::AV, TraceAxis::BU, TraceAxis::BV];
const CLOSURE_UV: f64 = 1e-7;
const CLOSURE_WORLD: f64 = 1e-8;
const PLANE_TOL: f64 = 1e-11;

fn dot4(a: [f64; 4], b: [f64; 4]) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
fn norm4(a: [f64; 4]) -> f64 {
    dot4(a, a).sqrt()
}
fn sub4(a: [f64; 4], b: [f64; 4]) -> [f64; 4] {
    std::array::from_fn(|i| a[i] - b[i])
}
fn add4(a: [f64; 4], b: [f64; 4], t: f64) -> [f64; 4] {
    std::array::from_fn(|i| a[i] + b[i] * t)
}

fn gauge_pair<'a>(
    a: &'a Surface,
    b: &'a Surface,
    domains: [[f64; 2]; 4],
    axis: TraceAxis,
) -> Pair<'a> {
    let fixed = axis.index();
    let v: Vec<_> = (0..4).filter(|&i| i != fixed).collect();
    Pair {
        a,
        b,
        domains,
        fixed,
        free: [v[0], v[1], v[2]],
    }
}

fn acute_angle(s: &State) -> Option<f64> {
    let na = normalized(cross(normalized(s.columns[0])?, normalized(s.columns[1])?))?;
    let nb = normalized(cross(normalized(s.columns[2])?, normalized(s.columns[3])?))?;
    let a = norm(cross(na, nb)).atan2(dot(na, nb).abs()).to_degrees();
    a.is_finite().then_some(a)
}

// Use the native three-column solve with the strongest determinant gauge.
// Normalization removes native domain length effects before continuity.
fn tangent(
    pair: &Pair<'_>,
    s: &State,
    prefer: Option<[f64; 4]>,
    initial_axis: TraceAxis,
    options: LoopTraceOptions,
) -> Result<([f64; 4], TraceAxis, f64), LoopTraceStatus> {
    if acute_angle(s).is_none_or(|x| x < options.min_crossing_angle_deg) {
        return Err(LoopTraceStatus::SingularOrTangential);
    }
    let mut best = None;
    for axis in AXES {
        let q = gauge_pair(pair.a, pair.b, pair.domains, axis);
        if let Ok((free, det)) = q.solve(s, scale(s.columns[q.fixed], -1.)) {
            if best
                .as_ref()
                .is_none_or(|&(_, _, d): &([f64; 4], TraceAxis, f64)| det > d)
            {
                let mut t = [0.; 4];
                t[q.fixed] = 1.;
                for (i, &k) in q.free.iter().enumerate() {
                    t[k] = free[i];
                }
                let n = norm4(t);
                if n.is_finite() && n > 0. {
                    best = Some((t.map(|x| x / n), axis, det));
                }
            }
        }
    }
    let (mut t, axis, det) = best.ok_or(LoopTraceStatus::SingularOrTangential)?;
    let orientation = if let Some(previous) = prefer {
        dot4(previous, t)
    } else {
        t[initial_axis.index()] * if options.reverse { -1. } else { 1. }
    };
    if orientation.abs() < 1e-12 {
        return Err(LoopTraceStatus::SingularOrTangential);
    }
    if orientation < 0. {
        t = t.map(|x| -x);
    }
    Ok((t, axis, det))
}

// Row-scaled partial-pivot elimination. No unbounded inverse or matrix
// allocation, reject singular/ill-conditioned pivot instead of fallback.
fn solve4(mut a: [[f64; 5]; 4]) -> Result<[f64; 4], LoopTraceStatus> {
    for row in &mut a {
        let m = row[..4].iter().map(|x| x.abs()).fold(0., f64::max);
        if !m.is_finite() || m <= 0. {
            return Err(LoopTraceStatus::SingularOrTangential);
        }
        for x in row {
            *x /= m;
        }
    }
    for k in 0..4 {
        let pivot = (k..4)
            .max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs()))
            .ok_or(LoopTraceStatus::SingularOrTangential)?;
        a.swap(k, pivot);
        let p = a[k][k];
        if !p.is_finite() || p.abs() < 1e-12 {
            return Err(LoopTraceStatus::SingularOrTangential);
        }
        for x in &mut a[k][k..] {
            *x /= p;
        }
        let pivot_row = a[k];
        for (i, row) in a.iter_mut().enumerate() {
            if i == k {
                continue;
            }
            let f = row[k];
            for (x, &y) in row[k..].iter_mut().zip(&pivot_row[k..]) {
                *x -= f * y;
            }
        }
    }
    let x = a.map(|r| r[4]);
    if x.iter().any(|x| !x.is_finite()) {
        return Err(LoopTraceStatus::CorrectionFailed);
    }
    Ok(x)
}

fn residual_plane(s: &State, center: [f64; 4], t: [f64; 4]) -> f64 {
    dot4(sub4(s.p, center), t)
}
fn corrected(
    pair: &Pair<'_>,
    guess: [f64; 4],
    center: [f64; 4],
    normal: [f64; 4],
    trust: f64,
    options: LoopTraceOptions,
) -> Result<State, LoopTraceStatus> {
    let mut p = guess;
    let merit = |s: &State| {
        s.gap / options.tolerance_mm + residual_plane(s, center, normal).abs() / PLANE_TOL
    };
    for _ in 0..options.max_iterations {
        let s = pair.state(p).map_err(LoopTraceStatus::from)?;
        let plane = residual_plane(&s, center, normal);
        let rhs = sub(s.xyz_b, s.xyz_a);
        let mut mat = [[0.; 5]; 4];
        for (i, row) in mat.iter_mut().enumerate().take(3) {
            for (j, x) in row.iter_mut().enumerate().take(4) {
                *x = s.columns[j][i];
            }
            row[4] = rhs[i];
        }
        mat[3] = [normal[0], normal[1], normal[2], normal[3], -plane];
        // Even zero residual needs a nonsingular augmented gauge.
        let dx = solve4(mat)?;
        if s.gap <= options.tolerance_mm && plane.abs() <= PLANE_TOL {
            return Ok(s);
        }
        let mut accepted = None;
        for k in 0..12 {
            let trial = add4(s.p, dx, 0.5_f64.powi(k));
            if norm4(sub4(trial, guess)) > trust {
                continue;
            }
            if let Ok(next) = pair.state(trial) {
                if merit(&next) < merit(&s) {
                    accepted = Some(next.p);
                    break;
                }
            }
        }
        p = accepted.ok_or(LoopTraceStatus::CorrectionFailed)?;
    }
    Err(LoopTraceStatus::CorrectionFailed)
}

fn sample(
    pair: &Pair<'_>,
    s: &State,
    t: [f64; 4],
    axis: TraceAxis,
    det: f64,
    length: f64,
) -> Result<LoopTraceSample, LoopTraceStatus> {
    let q = gauge_pair(pair.a, pair.b, pair.domains, axis);
    let sample = q
        .sample(s, det, t[axis.index()].signum())
        .map_err(LoopTraceStatus::from)?;
    Ok(LoopTraceSample {
        sample,
        tangent_uv: t,
        gauge: axis,
        accumulated_parameter_length: length,
    })
}

/// Trace one regular local closed component from an admitted nearby seed.
/// Predictor follows a continuous four-dimensional tangent; corrector uses
/// the hyperplane perpendicular to that tangent. This crosses UV turning
/// points without fixing one global coordinate. To declare Closed, require
/// a later return crossing of the initial tangent plane, a separately
/// corrected point within both native UV and world closure tolerances,
/// and same tangent orientation. No arbitrary loop joining or snapping.
/// Open, tangential, out-of-domain and budget-limited paths are partial
/// returns, never reported as closed.
pub fn trace_regular_closed_intersection(
    a: &Surface,
    b: &Surface,
    seed: [f64; 4],
    initial_axis: TraceAxis,
    options: LoopTraceOptions,
) -> Result<LoopTraceReport, Error> {
    if !options.max_step.is_finite()
        || !options.min_step.is_finite()
        || !options.tolerance_mm.is_finite()
        || !(0. < options.min_step
            && options.min_step <= options.max_step
            && options.max_step <= 0.2)
        || !(0. < options.tolerance_mm && options.tolerance_mm <= 1e-8)
        || !(0.001..=90.).contains(&options.min_crossing_angle_deg)
        || !(2..=8192).contains(&options.max_samples)
        || !(1..=64).contains(&options.max_iterations)
        || seed.iter().any(|x| !x.is_finite())
    {
        return Err(Error::InvalidInput);
    }
    let domains = [
        a.axes().0.domain(),
        a.axes().1.domain(),
        b.axes().0.domain(),
        b.axes().1.domain(),
    ];
    if seed
        .iter()
        .zip(domains)
        .any(|(&x, [l, h])| !(l..=h).contains(&x))
    {
        return Err(Error::InvalidInput);
    }
    let pair = gauge_pair(a, b, domains, initial_axis);
    let p = std::array::from_fn(|i| pair.fraction(i, seed[i]));
    let mut report = LoopTraceReport {
        status: LoopTraceStatus::CorrectionFailed,
        samples: vec![],
        max_gap_mm: 0.,
        closure_normalized_gap: None,
        closure_world_gap_mm: None,
        closure_tangent_alignment: None,
        correction_attempts: 1,
    };
    let trace_options = TraceOptions {
        max_step: options.max_step,
        min_step: options.min_step,
        max_iterations: options.max_iterations,
        tolerance_mm: options.tolerance_mm,
        ..TraceOptions::default()
    };
    let (mut state, _) = match pair.correct(p, trace_options, 0.15) {
        Ok(x) => x,
        Err(e) => {
            report.status = e.into();
            return Ok(report);
        }
    };
    let (mut t, axis, det) = match tangent(&pair, &state, None, initial_axis, options) {
        Ok(x) => x,
        Err(e) => {
            report.status = e;
            return Ok(report);
        }
    };
    let start_p = state.p;
    let start_t = t;
    let start_a = state.xyz_a;
    let start_b = state.xyz_b;
    report.max_gap_mm = state.gap;
    report
        .samples
        .push(sample(&pair, &state, t, axis, det, 0.).map_err(|_| Error::Singular)?);
    let mut step = options.max_step;
    let mut length = 0.;
    let mut max_distance = 0.0_f64;
    while report.samples.len() < options.max_samples
        && report.correction_attempts < options.max_samples * 16
    {
        let mut h = step;
        let (next, nt, axis, det) = loop {
            report.correction_attempts += 1;
            let prediction = add4(state.p, t, h);
            let r = corrected(
                &pair,
                prediction,
                prediction,
                t,
                (h * 1.5).clamp(1e-5, 0.15),
                options,
            )
            .and_then(|next| {
                let (nt, axis, det) = tangent(&pair, &next, Some(t), initial_axis, options)?;
                // Refuse severe local turns and zero progress; refine
                // rather than jump across a sharply curved component.
                let delta = sub4(next.p, state.p);
                if dot4(t, nt) < 0.8 || dot4(delta, t) < 0.5 * h || norm4(delta) > 2. * h {
                    return Err(LoopTraceStatus::CorrectionFailed);
                }
                Ok((next, nt, axis, det))
            });
            match r {
                Ok(x) => break x,
                Err(e) => {
                    if h <= options.min_step
                        || report.correction_attempts >= options.max_samples * 16
                    {
                        report.status = if report.correction_attempts >= options.max_samples * 16 {
                            LoopTraceStatus::BudgetExhausted
                        } else {
                            e
                        };
                        return Ok(report);
                    }
                    h = (0.5 * h).max(options.min_step);
                }
            }
        };
        let previous_side = dot4(sub4(state.p, start_p), start_t);
        let next_side = dot4(sub4(next.p, start_p), start_t);
        let d = norm4(sub4(next.p, start_p));
        max_distance = max_distance.max(d);
        // A later crossing from the negative side is required. We also
        // require an excursion and a tangent-aligned neighborhood so a
        // trivial nearby start sample does not become a false loop.
        if report.samples.len() >= 8
            && length > options.min_step * 8.
            && max_distance > 3. * h
            && report.correction_attempts < options.max_samples * 16
            && previous_side < 0.
            && next_side >= 0.
            && d < 2.5 * h
            && dot4(nt, start_t) > 0.9
        {
            let f = (-previous_side / (next_side - previous_side)).clamp(0., 1.);
            let guess = add4(state.p, sub4(next.p, state.p), f);
            report.correction_attempts += 1;
            if let Ok(end) = corrected(
                &pair,
                guess,
                start_p,
                start_t,
                (2. * h).clamp(1e-5, 0.15),
                options,
            ) {
                if let Ok((et, eg, ed)) = tangent(&pair, &end, Some(t), initial_axis, options) {
                    let uv_gap = norm4(sub4(end.p, start_p));
                    let world_gap = distance(end.xyz_a, start_a).max(distance(end.xyz_b, start_b));
                    let alignment = dot4(et, start_t);
                    if uv_gap <= CLOSURE_UV && world_gap <= CLOSURE_WORLD && alignment > 0.999 {
                        length += norm4(sub4(end.p, state.p));
                        report.max_gap_mm = report.max_gap_mm.max(end.gap);
                        report.samples.push(
                            sample(&pair, &end, et, eg, ed, length).map_err(|_| Error::Singular)?,
                        );
                        report.status = LoopTraceStatus::Closed;
                        report.closure_normalized_gap = Some(uv_gap);
                        report.closure_world_gap_mm = Some(world_gap);
                        report.closure_tangent_alignment = Some(alignment);
                        return Ok(report);
                    }
                }
            }
        }
        length += norm4(sub4(next.p, state.p));
        report.max_gap_mm = report.max_gap_mm.max(next.gap);
        report
            .samples
            .push(sample(&pair, &next, nt, axis, det, length).map_err(|_| Error::Singular)?);
        state = next;
        t = nt;
        step = (h * 1.25).min(options.max_step);
    }
    report.status = LoopTraceStatus::BudgetExhausted;
    Ok(report)
}

mod automatic_open;
pub use automatic_open::{
    discover_regular_open_surface_pair, trace_regular_open_surface_pair, BoundarySide,
    OpenBoundaryContact, RegularOpenBranch, RegularOpenDiscovery, RegularOpenDiscoveryStatus,
    RegularOpenEndpoint, RegularOpenError, RegularOpenSeedAttempt, RegularOpenTraceOptions,
};
pub(super) use automatic_open::{
    trace_regular_open_from_boundary, trace_regular_open_surface_pair_with_proof,
};
