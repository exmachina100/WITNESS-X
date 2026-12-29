//! A regular fixed-gauge open intersection branch converted into paired
//! native cubic pcurve spans. Failed lift bounds are refined by solving
//! a new intersection station on the actual source surfaces, not merely
//! by splitting the same inaccurate approximant.
use super::{
    scale, trace_surface_pair, validate_paired_pcurves, Pair, PairedPcurveSegment, PcurveError,
    PcurveOptions, State, TraceAxis, TraceOptions, TraceStatus,
};
use crate::{
    nurbs::{Axis, Surface},
    trim::UvCurve,
    Error,
};

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct OpenPcurveOptions {
    pub trace: TraceOptions,
    pub curves: PcurveOptions,
}

#[derive(Clone, Debug, PartialEq)]
pub enum OpenPcurveError {
    InvalidInput,
    UnsupportedSupport,
    Geometry(Error),
    TraceIncomplete {
        status: TraceStatus,
        samples: usize,
    },
    Refinement {
        normalized_interval: [f64; 2],
        status: TraceStatus,
    },
    Curve(PcurveError),
}
impl From<Error> for OpenPcurveError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl From<PcurveError> for OpenPcurveError {
    fn from(e: PcurveError) -> Self {
        Self::Curve(e)
    }
}
impl std::fmt::Display for OpenPcurveError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "open intersection pcurves: {self:?}")
    }
}
impl std::error::Error for OpenPcurveError {}

#[derive(Clone, Debug, PartialEq)]
pub struct OpenIntersectionPcurves {
    pub segments: Vec<PairedPcurveSegment>,
    pub initial_trace_samples: usize,
    /// Number of additional actual Newton-corrected intersection stations.
    pub refinement_samples: usize,
    pub max_lift_gap_bound_mm: f64,
    pub max_sample_gap_mm: f64,
    pub max_station_gap_mm: f64,
    pub min_station_gauge_determinant: f64,
    pub max_join_derivative_gap: f64,
}
struct Station {
    state: State,
    normalized_slope: [f64; 4],
}
impl Station {
    fn new(pair: &Pair<'_>, state: State) -> Result<(Self, f64), TraceStatus> {
        let (slopes, det) = pair.solve(&state, scale(state.columns[pair.fixed], -1.))?;
        let mut normalized_slope = [0.; 4];
        normalized_slope[pair.fixed] = 1.;
        for (i, &k) in pair.free.iter().enumerate() {
            normalized_slope[k] = slopes[i];
        }
        Ok((
            Self {
                state,
                normalized_slope,
            },
            det,
        ))
    }
}

struct Builder<'a> {
    pair: Pair<'a>,
    opts: OpenPcurveOptions,
    start: f64,
    direction: f64,
    result: OpenIntersectionPcurves,
}
impl Builder<'_> {
    fn progress(&self, s: &Station) -> f64 {
        self.direction * (s.state.p[self.pair.fixed] - self.start)
    }
    fn record(&mut self, s: &Station, det: f64) {
        self.result.max_station_gap_mm = self.result.max_station_gap_mm.max(s.state.gap);
        self.result.min_station_gauge_determinant =
            self.result.min_station_gauge_determinant.min(det);
    }
    fn curves(
        &self,
        left: &Station,
        right: &Station,
    ) -> Result<(UvCurve, UvCurve), OpenPcurveError> {
        let t0 = self.progress(left);
        let t1 = self.progress(right);
        let dt = t1 - t0;
        if dt <= 1e-12 || !dt.is_finite() {
            return Err(OpenPcurveError::InvalidInput);
        }
        let widths = self.pair.domains.map(|d| d[1] - d[0]);
        let p = [
            left.state.native,
            std::array::from_fn(|i| {
                left.state.native[i]
                    + dt * self.direction * widths[i] * left.normalized_slope[i] / 3.
            }),
            std::array::from_fn(|i| {
                right.state.native[i]
                    - dt * self.direction * widths[i] * right.normalized_slope[i] / 3.
            }),
            right.state.native,
        ];
        if p.windows(2)
            .any(|w| self.direction * (w[1][self.pair.fixed] - w[0][self.pair.fixed]) <= 0.)
        {
            return Err(OpenPcurveError::InvalidInput);
        }
        let axis = Axis::new(3, [vec![t0; 4], vec![t1; 4]].concat())?;
        let ca = UvCurve::new(
            axis.clone(),
            p.iter().map(|x| [x[0], x[1]]).collect(),
            vec![1.; 4],
        )?;
        let cb = UvCurve::new(axis, p.iter().map(|x| [x[2], x[3]]).collect(), vec![1.; 4])?;
        Ok((ca, cb))
    }
    fn refine(
        &mut self,
        left: &Station,
        right: &Station,
        depth: usize,
    ) -> Result<(), OpenPcurveError> {
        if self.result.segments.len() >= self.opts.curves.max_segments {
            return Err(PcurveError::Budget {
                limit: self.opts.curves.max_segments,
            }
            .into());
        }
        let (a, b) = self.curves(left, right)?;
        let failure = match validate_paired_pcurves(
            self.pair.a,
            self.pair.b,
            &a,
            &b,
            self.opts.curves.tolerance_mm,
        ) {
            Ok(evidence) => {
                self.result.max_lift_gap_bound_mm = self
                    .result
                    .max_lift_gap_bound_mm
                    .max(evidence.lift_gap_bound_mm);
                self.result.max_sample_gap_mm = self
                    .result
                    .max_sample_gap_mm
                    .max(evidence.max_sample_gap_mm);
                self.result
                    .segments
                    .push(PairedPcurveSegment { a, b, evidence });
                return Ok(());
            }
            Err(e) => e,
        };
        if depth >= self.opts.curves.max_subdivision_depth
            || !matches!(
                failure,
                PcurveError::Tolerance { .. } | PcurveError::UnsupportedCell { .. }
            )
        {
            return Err(failure.into());
        }
        if self.result.refinement_samples >= self.opts.curves.max_segments {
            return Err(PcurveError::Budget {
                limit: self.opts.curves.max_segments,
            }
            .into());
        }
        let q0 = left.state.p;
        let q1 = right.state.p;
        let delta = q1[self.pair.fixed] - q0[self.pair.fixed];
        let interval = [self.progress(left), self.progress(right)];
        // Exact analytic cubic midpoint estimate in normalized four-space.
        // A bounded Newton solve on the original sources fixes the
        // midpoint gauge coordinate; if it leaves the local trust box,
        // the operation refuses. This local trust box does not prove
        // uniqueness of the implicit root at that gauge.
        let mut guess = std::array::from_fn(|k| {
            (q0[k] + q1[k]) * 0.5
                + delta * (left.normalized_slope[k] - right.normalized_slope[k]) / 8.
        });
        guess[self.pair.fixed] = (q0[self.pair.fixed] + q1[self.pair.fixed]) * 0.5;
        if guess
            .iter()
            .any(|x| !x.is_finite() || !(0. ..=1.).contains(x))
        {
            guess = std::array::from_fn(|k| (q0[k] + q1[k]) * 0.5);
        }
        let trust = (2. * delta.abs()).clamp(1e-5, 0.15);
        let (state, _) = self
            .pair
            .correct(guess, self.opts.trace, trust)
            .map_err(|status| OpenPcurveError::Refinement {
                normalized_interval: interval,
                status,
            })?;
        let (mid, det) =
            Station::new(&self.pair, state).map_err(|status| OpenPcurveError::Refinement {
                normalized_interval: interval,
                status,
            })?;
        self.result.refinement_samples += 1;
        self.record(&mid, det);
        self.refine(left, &mid, depth + 1)?;
        self.refine(&mid, right, depth + 1)
    }
}

/// Trace a bounded, locally regular, single-gauge branch between two
/// source parameter stations, and create actual paired native cubic UV
/// spans with a shared increasing normalized progress parameter. Both
/// original supports must be single Bezier knot cells, degree <= 6.
/// Each span's lift gap is validated over its full interval. When a
/// cubic fails, new actual intersection midpoint stations are solved
/// and Hermite curves rebuilt. Endpoints and analytic tangent joins
/// are checked; no source mutation, global component recovery, or
/// certified uniqueness/regularity between numerical stations.
pub fn trace_open_intersection_pcurves(
    a: &Surface,
    b: &Surface,
    seed: [f64; 4],
    axis: TraceAxis,
    target: f64,
    mut opts: OpenPcurveOptions,
) -> Result<OpenIntersectionPcurves, OpenPcurveError> {
    if !opts.curves.tolerance_mm.is_finite()
        || !(0. < opts.curves.tolerance_mm && opts.curves.tolerance_mm <= 0.01)
        || !(1..=16384).contains(&opts.curves.max_segments)
        || opts.curves.max_subdivision_depth > 12
    {
        return Err(OpenPcurveError::InvalidInput);
    }
    if [a.axes().0, a.axes().1, b.axes().0, b.axes().1]
        .iter()
        .any(|x| x.degree() > 6 || x.pole_count() != x.degree() + 1)
    {
        return Err(OpenPcurveError::UnsupportedSupport);
    }
    // End station accuracy is never weaker than the requested curve
    // budget. Explicitly refuse unusable user trace options via the
    // original trace validator.
    if !opts.trace.tolerance_mm.is_finite()
        || !(0. < opts.trace.tolerance_mm && opts.trace.tolerance_mm <= 1e-8)
    {
        return Err(OpenPcurveError::InvalidInput);
    }
    opts.trace.tolerance_mm = opts
        .trace
        .tolerance_mm
        .min(opts.curves.tolerance_mm * 0.125);
    let initial = trace_surface_pair(a, b, seed, axis, target, opts.trace)?;
    if initial.status != TraceStatus::ReachedTarget || initial.samples.len() < 2 {
        return Err(OpenPcurveError::TraceIncomplete {
            status: initial.status,
            samples: initial.samples.len(),
        });
    }
    if initial.samples.len() - 1 > opts.curves.max_segments {
        return Err(PcurveError::Budget {
            limit: opts.curves.max_segments,
        }
        .into());
    }
    let fixed = axis.index();
    let free: Vec<_> = (0..4).filter(|&i| i != fixed).collect();
    let pair = Pair {
        a,
        b,
        domains: [
            a.axes().0.domain(),
            a.axes().1.domain(),
            b.axes().0.domain(),
            b.axes().1.domain(),
        ],
        fixed,
        free: [free[0], free[1], free[2]],
    };
    let mut builder = Builder {
        start: pair.fraction(fixed, seed[fixed]),
        direction: (target - seed[fixed]).signum(),
        pair,
        opts,
        result: OpenIntersectionPcurves {
            segments: Vec::new(),
            initial_trace_samples: initial.samples.len(),
            refinement_samples: 0,
            max_lift_gap_bound_mm: 0.,
            max_sample_gap_mm: 0.,
            max_station_gap_mm: 0.,
            min_station_gauge_determinant: f64::INFINITY,
            max_join_derivative_gap: 0.,
        },
    };
    let mut stations = Vec::with_capacity(initial.samples.len());
    for s in initial.samples {
        let uv = [s.a_uv[0], s.a_uv[1], s.b_uv[0], s.b_uv[1]];
        let state = builder
            .pair
            .state(std::array::from_fn(|k| builder.pair.fraction(k, uv[k])))
            .map_err(|status| OpenPcurveError::TraceIncomplete {
                status,
                samples: stations.len(),
            })?;
        if state.gap > opts.trace.tolerance_mm {
            return Err(PcurveError::SourceMismatch {
                station: stations.len(),
                gap_mm: state.gap,
            }
            .into());
        }
        let (station, det) = Station::new(&builder.pair, state).map_err(|status| {
            OpenPcurveError::TraceIncomplete {
                status,
                samples: stations.len(),
            }
        })?;
        builder.record(&station, det);
        stations.push(station);
    }
    // Record the actual first normalized gauge station, rather than
    // re-rounding the provided native seed at each span.
    builder.start = stations[0].state.p[fixed];
    for w in stations.windows(2) {
        builder.refine(&w[0], &w[1], 0)?;
    }
    let widths = builder.pair.domains.map(|d| d[1] - d[0]);
    for w in builder.result.segments.windows(2) {
        for (side, (end, start)) in [(&w[0].a, &w[1].a), (&w[0].b, &w[1].b)]
            .into_iter()
            .enumerate()
        {
            if end.poles().last() != start.poles().first()
                || end.axis().domain()[1] != start.axis().domain()[0]
            {
                return Err(PcurveError::DiscontinuousOutput.into());
            }
            let x = end.jet(end.axis().domain()[1])?[1];
            let y = start.jet(start.axis().domain()[0])?[1];
            let gap =
                ((x[0] - y[0]) / widths[2 * side]).hypot((x[1] - y[1]) / widths[2 * side + 1]);
            if !gap.is_finite() || gap > 1e-7 {
                return Err(PcurveError::JoinDerivative { gap, target: 1e-7 }.into());
            }
            builder.result.max_join_derivative_gap =
                builder.result.max_join_derivative_gap.max(gap);
        }
    }
    Ok(builder.result)
}
