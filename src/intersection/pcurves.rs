//! Continuous paired native UV curve construction with conservative whole
//! interval lift agreement on admitted rational Bezier cells. The bound
//! compares the two source lifts, not a proof of global intersection
//! topology or a Hausdorff bound to every true intersection component.
use super::{LoopTraceReport, LoopTraceStatus};
mod interval;
use crate::{
    bernstein_pullback::{choose, compose_bezier_homogeneous},
    distance, norm,
    nurbs::{Axis, Surface},
    refine::restrict_surface,
    trim::UvCurve,
    Error,
};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PcurveOptions {
    pub tolerance_mm: f64,
    pub max_segments: usize,
    pub max_subdivision_depth: usize,
}
impl Default for PcurveOptions {
    fn default() -> Self {
        Self {
            tolerance_mm: 0.01,
            max_segments: 8192,
            max_subdivision_depth: 8,
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PcurveEvidence {
    /// Positive-denominator Bernstein hull bound over the entire common
    /// normalized parameter interval, with an outward floating margin.
    pub lift_gap_bound_mm: f64,
    pub max_sample_gap_mm: f64,
    pub denominator_lower_bound: f64,
    pub floating_margin_mm: f64,
    pub stations: usize,
}
#[derive(Clone, Debug, PartialEq)]
pub struct PairedPcurveSegment {
    pub a: UvCurve,
    pub b: UvCurve,
    pub evidence: PcurveEvidence,
}
#[derive(Clone, Debug, PartialEq)]
pub struct PairedPcurveLoop {
    pub segments: Vec<PairedPcurveSegment>,
    pub max_lift_gap_bound_mm: f64,
    pub max_sample_gap_mm: f64,
    /// Explicit periodic endpoint selection (original last to first)
    /// measured on both original source surfaces.
    pub closure_adjustment_mm: f64,
    pub normalized_closure_adjustment: f64,
    /// Maximum normalized UV first-derivative gap at consecutive joins.
    pub max_join_derivative_gap: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub enum PcurveError {
    InvalidInput,
    UnsupportedCell {
        side: usize,
    },
    UnsupportedDegree,
    Geometry(Error),
    Tolerance {
        lift_gap_bound_mm: f64,
        max_sample_gap_mm: f64,
        target_mm: f64,
    },
    Closure {
        world_gap_mm: f64,
        normalized_gap: f64,
    },
    SourceMismatch {
        station: usize,
        gap_mm: f64,
    },
    Budget {
        limit: usize,
    },
    DiscontinuousOutput,
    JoinDerivative {
        gap: f64,
        target: f64,
    },
}
impl From<Error> for PcurveError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
fn frac([a, b]: [f64; 2], f: f64) -> f64 {
    if f == 0. {
        a
    } else if f == 1. {
        b
    } else {
        a + (b - a) * f
    }
}
fn lift(s: &Surface, c: &UvCurve, f: f64) -> Result<[f64; 3], PcurveError> {
    let uv = c.jet(frac(c.axis().domain(), f))?[0];
    Ok(s.jet_ordered(uv[0], uv[1], 0)?[0][0])
}
fn valid_tolerance(t: f64) -> bool {
    t.is_finite() && 0. < t && t <= 0.01
}

// Exact affine restriction into one original native Bezier support cell,
// followed by canonical homogeneous substitution of the native UV path.
// Positive rational weights and Bezier control hull ensure the entire
// parameter curve remains inside this cell, not merely sampled points.
/// Homogeneous Bernstein poles of the lifted path, relative to `origin`.
pub(crate) fn pullback(
    s: &Surface,
    c: &UvCurve,
    side: usize,
    origin: [f64; 3],
) -> Result<Vec<[f64; 4]>, PcurveError> {
    if !(1..=3).contains(&c.axis().degree()) || c.poles().len() != c.axis().degree() + 1 {
        return Err(PcurveError::UnsupportedDegree);
    }
    let axes = [s.axes().0, s.axes().1];
    if axes.iter().any(|a| a.degree() > 6) {
        return Err(PcurveError::UnsupportedDegree);
    }
    let mut cell_bounds = [[0.; 2]; 2];
    for (i, axis) in axes.iter().enumerate() {
        let min = c.poles().iter().map(|p| p[i]).fold(f64::INFINITY, f64::min);
        let max = c
            .poles()
            .iter()
            .map(|p| p[i])
            .fold(-f64::INFINITY, f64::max);
        cell_bounds[i] = axis
            .knots()
            .windows(2)
            .find(|w| w[0] < w[1] && w[0] <= min && max <= w[1])
            .map(|w| [w[0], w[1]])
            .ok_or(PcurveError::UnsupportedCell { side })?;
    }
    let cell = restrict_surface(s, cell_bounds)?;
    if [cell.axes().0, cell.axes().1]
        .iter()
        .any(|a| a.pole_count() != a.degree() + 1)
    {
        return Err(PcurveError::UnsupportedCell { side });
    }
    let normalized = c
        .poles()
        .iter()
        .map(|p| {
            std::array::from_fn(|i| {
                (p[i] - cell_bounds[i][0]) / (cell_bounds[i][1] - cell_bounds[i][0])
            })
        })
        .collect::<Vec<_>>();
    let mut h = compose_bezier_homogeneous(&cell, &normalized, c.weights(), [0.; 2], origin)?;
    let max = h.iter().map(|p| p[3]).fold(0., f64::max);
    if !max.is_finite() || max <= 0. {
        return Err(PcurveError::Geometry(Error::Singular));
    }
    for p in &mut h {
        for x in p {
            *x /= max;
        }
    }
    Ok(h)
}

/// Validate two native positive-weight rational Bezier UV paths over
/// their respective (possibly different) native domains with a shared
/// normalized parameter. For admitted single source knot cells, compute
/// exact homogeneous Bernstein lift polynomials A=(Xa,Wa), B=(Xb,Wb).
/// Their difference is rational (Xa*Wb-Xb*Wa)/(Wa*Wb); the maximum norm
/// of its positive-weight Euclidean coefficients bounds every station
/// in real arithmetic. Include a conservative floating-point guard
/// and independent original-surface evaluations. Not interval arithmetic.
pub fn validate_paired_pcurves(
    a: &Surface,
    b: &Surface,
    ca: &UvCurve,
    cb: &UvCurve,
    tolerance_mm: f64,
) -> Result<PcurveEvidence, PcurveError> {
    validate_paired_pcurves_with_proof(a, b, ca, cb, tolerance_mm, LiftProof::Legacy)
}

/// Internal request-local lift proof mode. The public validator and all
/// prior accepted operations retain the original certificate.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum LiftProof {
    Legacy,
    BooleanInterval,
    Refined,
}

pub(crate) fn validate_paired_pcurves_with_proof(
    a: &Surface,
    b: &Surface,
    ca: &UvCurve,
    cb: &UvCurve,
    tolerance_mm: f64,
    proof: LiftProof,
) -> Result<PcurveEvidence, PcurveError> {
    if !valid_tolerance(tolerance_mm) {
        return Err(PcurveError::InvalidInput);
    }
    let origin = lift(a, ca, 0.)?;
    let h = pullback(a, ca, 0, origin)?;
    let g = pullback(b, cb, 1, origin)?;
    let m = h.len() - 1;
    let n = g.len() - 1;
    let mut num = vec![[0.; 3]; m + n + 1];
    let mut den = vec![0.; m + n + 1];
    for (i, x) in h.iter().enumerate() {
        for (j, y) in g.iter().enumerate() {
            let c = choose(m, i) * choose(n, j) / choose(m + n, i + j);
            den[i + j] += c * x[3] * y[3];
            for k in 0..3 {
                num[i + j][k] += c * (x[k] * y[3] - y[k] * x[3]);
            }
        }
    }
    let dmin = den.iter().copied().fold(f64::INFINITY, f64::min);
    if !dmin.is_finite() || dmin <= 0. || num.iter().flatten().any(|x| !x.is_finite()) {
        return Err(PcurveError::Geometry(Error::Singular));
    }
    let hull = num
        .iter()
        .zip(&den)
        .map(|(p, w)| norm(p.map(|x| x / w)))
        .fold(0., f64::max);
    // Explicit finite-precision margin scales with original world poles,
    // product degree and the smallest homogeneous denominator coefficient.
    // No interval-rounding theorem is assumed for the underlying knot
    // restriction or cancellation. Near-degenerate denominators fail closed.
    let scale = a
        .poles()
        .iter()
        .chain(b.poles())
        .flatten()
        .map(|x| x.abs())
        .fold(1., f64::max);
    let margin = (4096. * f64::EPSILON * ((m + n + 1) as f64).powi(2) * scale / dmin).next_up();
    let bound = (hull + margin).next_up();
    if !bound.is_finite() {
        return Err(PcurveError::Geometry(Error::ConstraintViolation));
    }
    let mut sample = 0.0_f64;
    const STATIONS: usize = 17;
    for i in 0..STATIONS {
        let f = i as f64 / (STATIONS - 1) as f64;
        sample = sample.max(distance(lift(a, ca, f)?, lift(b, cb, f)?));
    }
    if sample > bound || bound > tolerance_mm {
        // The legacy absolute-coordinate margin can consume most of a
        // true-mm tolerance at ordinary part scale. On original single
        // Bezier cells retry with outward arithmetic on the stored
        // homogeneous controls. Both paths use the same physical bound;
        // no sampled-only acceptance, changed support or relaxed budget.
        if proof != LiftProof::Legacy && sample <= tolerance_mm {
            if let Some(evidence) =
                interval::bound(a, b, ca, cb, (origin, sample), tolerance_mm, proof)
            {
                return Ok(evidence);
            }
        }
        return Err(PcurveError::Tolerance {
            lift_gap_bound_mm: bound,
            max_sample_gap_mm: sample,
            target_mm: tolerance_mm,
        });
    }
    Ok(PcurveEvidence {
        lift_gap_bound_mm: bound,
        max_sample_gap_mm: sample,
        denominator_lower_bound: dmin,
        floating_margin_mm: margin,
        stations: STATIONS,
    })
}

fn validate_or_split(
    a: &Surface,
    b: &Surface,
    ca: UvCurve,
    cb: UvCurve,
    opts: PcurveOptions,
    depth: usize,
    out: &mut Vec<PairedPcurveSegment>,
) -> Result<(), PcurveError> {
    if out.len() >= opts.max_segments {
        return Err(PcurveError::Budget {
            limit: opts.max_segments,
        });
    }
    match validate_paired_pcurves(a, b, &ca, &cb, opts.tolerance_mm) {
        Ok(evidence) => {
            out.push(PairedPcurveSegment {
                a: ca,
                b: cb,
                evidence,
            });
            Ok(())
        }
        Err(e) => {
            if depth >= opts.max_subdivision_depth {
                return Err(e);
            }
            let retry = match e {
                PcurveError::UnsupportedCell { .. } => true,
                PcurveError::Tolerance {
                    max_sample_gap_mm, ..
                } => max_sample_gap_mm <= opts.tolerance_mm,
                _ => false,
            };
            if !retry {
                return Err(e);
            }
            let (al, ar) = ca.split_bezier(frac(ca.axis().domain(), 0.5))?;
            let (bl, br) = cb.split_bezier(frac(cb.axis().domain(), 0.5))?;
            validate_or_split(a, b, al, bl, opts, depth + 1, out)?;
            validate_or_split(a, b, ar, br, opts, depth + 1, out)
        }
    }
}

/// Construct shared-parameter, continuous native cubic UV Bezier spans
/// from a previously validated regular closed loop. The normalized 4D
/// tangent uses the reported parameter chord length as Hermite scale.
/// Periodic endpoint selection is explicit, measured on both original
/// surfaces and bounded by the preceding numerical closure tolerance.
/// Every returned pair must pass the whole-interval lift bound. No
/// approximate unvalidated fallback, source mutation, or B-rep topology.
pub fn construct_paired_closed_pcurves(
    a: &Surface,
    b: &Surface,
    trace: &LoopTraceReport,
    opts: PcurveOptions,
) -> Result<PairedPcurveLoop, PcurveError> {
    if trace.status != LoopTraceStatus::Closed
        || trace.samples.len() < 4
        || !valid_tolerance(opts.tolerance_mm)
        || !(1..=16384).contains(&opts.max_segments)
        || opts.max_subdivision_depth > 12
    {
        return Err(PcurveError::InvalidInput);
    }
    if trace.samples.len().saturating_sub(1) > opts.max_segments {
        return Err(PcurveError::Budget {
            limit: opts.max_segments,
        });
    }
    let domains = [
        a.axes().0.domain(),
        a.axes().1.domain(),
        b.axes().0.domain(),
        b.axes().1.domain(),
    ];
    let widths = domains.map(|d| d[1] - d[0]);
    let mut p = Vec::with_capacity(trace.samples.len());
    let mut tangent = Vec::with_capacity(trace.samples.len());
    for (i, s) in trace.samples.iter().enumerate() {
        let uv = [
            s.sample.a_uv[0],
            s.sample.a_uv[1],
            s.sample.b_uv[0],
            s.sample.b_uv[1],
        ];
        if uv
            .iter()
            .zip(domains)
            .any(|(&x, d)| !x.is_finite() || !(d[0]..=d[1]).contains(&x))
            || s.tangent_uv.iter().any(|x| !x.is_finite())
            || (s.tangent_uv.iter().map(|x| x * x).sum::<f64>() - 1.).abs() > 1e-7
        {
            return Err(PcurveError::InvalidInput);
        }
        let pa = a.jet_ordered(uv[0], uv[1], 0)?[0][0];
        let pb = b.jet_ordered(uv[2], uv[3], 0)?[0][0];
        let gap = distance(pa, pb)
            .max(distance(pa, s.sample.xyz_a))
            .max(distance(pb, s.sample.xyz_b));
        if gap > 1e-8 || !gap.is_finite() {
            return Err(PcurveError::SourceMismatch {
                station: i,
                gap_mm: gap,
            });
        }
        p.push(uv);
        tangent.push(std::array::from_fn::<_, 4, _>(|k| {
            s.tangent_uv[k] * widths[k]
        }));
    }
    let last = p.len() - 1;
    let start_a = a.jet_ordered(p[0][0], p[0][1], 0)?[0][0];
    let end_a = a.jet_ordered(p[last][0], p[last][1], 0)?[0][0];
    let start_b = b.jet_ordered(p[0][2], p[0][3], 0)?[0][0];
    let end_b = b.jet_ordered(p[last][2], p[last][3], 0)?[0][0];
    let closure = distance(start_a, end_a).max(distance(start_b, end_b));
    let normalized = (0..4)
        .map(|k| ((p[0][k] - p[last][k]) / widths[k]).powi(2))
        .sum::<f64>()
        .sqrt();
    if closure > 1e-8 || normalized > 1e-7 {
        return Err(PcurveError::Closure {
            world_gap_mm: closure,
            normalized_gap: normalized,
        });
    }
    // Exact periodic endpoint equality is an explicit construction choice
    // after checking the measured original closure tolerances.
    p[last] = p[0];
    tangent[last] = tangent[0];
    let mut segments = Vec::new();
    for i in 0..last {
        let t0 = trace.samples[i].accumulated_parameter_length;
        let t1 = trace.samples[i + 1].accumulated_parameter_length;
        let dt = t1 - t0;
        if !dt.is_finite() || dt <= 1e-12 {
            return Err(PcurveError::InvalidInput);
        }
        let poles = [
            p[i],
            std::array::from_fn(|k| p[i][k] + dt * tangent[i][k] / 3.),
            std::array::from_fn(|k| p[i + 1][k] - dt * tangent[i + 1][k] / 3.),
            p[i + 1],
        ];
        let axis = Axis::new(3, [vec![t0; 4], vec![t1; 4]].concat())?;
        let ca = UvCurve::new(
            axis.clone(),
            poles.iter().map(|x| [x[0], x[1]]).collect(),
            vec![1.; 4],
        )?;
        let cb = UvCurve::new(
            axis,
            poles.iter().map(|x| [x[2], x[3]]).collect(),
            vec![1.; 4],
        )?;
        validate_or_split(a, b, ca, cb, opts, 0, &mut segments)?;
    }
    let n = segments.len();
    if n == 0 {
        return Err(PcurveError::InvalidInput);
    }
    let mut max_join_derivative_gap = 0.0_f64;
    for i in 0..n {
        let next = &segments[(i + 1) % n];
        let current = &segments[i];
        if current.a.poles().last() != next.a.poles().first()
            || current.b.poles().last() != next.b.poles().first()
        {
            return Err(PcurveError::DiscontinuousOutput);
        }
        for (side, (end, start)) in [(&current.a, &next.a), (&current.b, &next.b)]
            .into_iter()
            .enumerate()
        {
            let d = end.jet(end.axis().domain()[1])?[1];
            let e = start.jet(start.axis().domain()[0])?[1];
            let gap =
                ((d[0] - e[0]) / widths[2 * side]).hypot((d[1] - e[1]) / widths[2 * side + 1]);
            if !gap.is_finite() || gap > 1e-7 {
                return Err(PcurveError::JoinDerivative { gap, target: 1e-7 });
            }
            max_join_derivative_gap = max_join_derivative_gap.max(gap);
        }
    }
    let max_lift_gap_bound_mm = segments
        .iter()
        .map(|x| x.evidence.lift_gap_bound_mm)
        .fold(0., f64::max);
    let max_sample_gap_mm = segments
        .iter()
        .map(|x| x.evidence.max_sample_gap_mm)
        .fold(0., f64::max);
    Ok(PairedPcurveLoop {
        segments,
        max_lift_gap_bound_mm,
        max_sample_gap_mm,
        closure_adjustment_mm: closure,
        normalized_closure_adjustment: normalized,
        max_join_derivative_gap,
    })
}

#[cfg(test)]
mod scoped_proof_tests {
    #[test]
    fn scoped_boolean_interval_large_world_exact_pair_and_real_gap() {
        use super::{
            validate_paired_pcurves, validate_paired_pcurves_with_proof, LiftProof, PcurveError,
        };
        use crate::{
            nurbs::{Axis, Surface},
            trim::UvCurve,
        };
        let axis = |d| Axis::new(d, [vec![0.; d + 1], vec![1.; d + 1]].concat()).unwrap();
        let s = Surface::new(
            axis(1),
            axis(1),
            vec![
                [1024., 2048., -1024.],
                [1124., 2048., -1024.],
                [1024., 2148., -1024.],
                [1124., 2148., -1024.],
            ],
            vec![1.; 4],
        )
        .unwrap();
        let c = UvCurve::new(
            axis(3),
            vec![[0.1, 0.5], [0.3, 0.5], [0.7, 0.5], [0.9, 0.5]],
            vec![1., 0.75, 0.8, 1.],
        )
        .unwrap();
        assert!(matches!(
            validate_paired_pcurves(&s, &s, &c, &c, 1e-7),
            Err(PcurveError::Tolerance { .. })
        ));
        let e =
            validate_paired_pcurves_with_proof(&s, &s, &c, &c, 1e-7, LiftProof::BooleanInterval)
                .unwrap();
        assert!(matches!(
            validate_paired_pcurves(&s, &s, &c, &c, 1e-7),
            Err(PcurveError::Tolerance { .. })
        ));
        assert!(e.lift_gap_bound_mm <= 1e-7 && e.denominator_lower_bound > 0.);
        assert_eq!(e.max_sample_gap_mm, 0.);
        println!(
            "large world rational pair verified physical lift {:e}, interval width {:e}",
            e.lift_gap_bound_mm, e.floating_margin_mm
        );
        let shifted = UvCurve::new(
            c.axis().clone(),
            c.poles().iter().map(|p| [p[0], p[1] + 2e-9]).collect(),
            c.weights().to_vec(),
        )
        .unwrap();
        assert!(matches!(
            validate_paired_pcurves_with_proof(
                &s,
                &s,
                &c,
                &shifted,
                1e-7,
                LiftProof::BooleanInterval
            ),
            Err(PcurveError::Tolerance { .. })
        ));
    }
}
