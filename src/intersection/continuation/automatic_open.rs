//! General local boundary-to-boundary continuation for independently
//! charted positive rational single-cell source surfaces. The existing
//! conservative seed screen, native corrector and full-span pcurve
//! validator are reused. No claim of global component enumeration.
use super::{
    acute_angle, add4, corrected, dot4, gauge_pair, norm4, sample, sub4, tangent, LoopTraceOptions,
    LoopTraceSample, LoopTraceStatus,
};
use crate::{
    distance,
    intersection::{
        discover_surface_pair_seeds, validate_paired_pcurves_with_proof, LiftProof, Pair,
        PairedPcurveSegment, PcurveError, PcurveOptions, SeedSearchOptions, SeedSearchReport,
        SeedSearchStatus, State, TraceAxis, TraceOptions,
    },
    nurbs::{Axis, Surface},
    trim::UvCurve,
    Error,
};

const AXES: [TraceAxis; 4] = [TraceAxis::AU, TraceAxis::AV, TraceAxis::BU, TraceAxis::BV];
const MIN_EXIT_COMPONENT: f64 = 1e-6;
const MIN_CHORD: f64 = 1e-11;
const NEAR_BOUNDARY: f64 = 1e-10;
const CLOSURE_UV: f64 = 1e-7;
const CLOSURE_WORLD: f64 = 1e-8;
const JOIN_TOL: f64 = 1e-7;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RegularOpenTraceOptions {
    /// Existing local continuation options, including crossing-angle guard.
    pub trace: LoopTraceOptions,
    /// Existing original-source full-span paired curve certificate options.
    pub curves: PcurveOptions,
    /// Used only by automatic discovery; its conservative screening report
    /// is retained verbatim even when a usable branch is found.
    pub seeds: SeedSearchOptions,
    pub max_seed_attempts: usize,
    /// When a corrected side contact lands within rounding reach of further
    /// sides, solve again with all of them pinned exactly and accept only a
    /// residual at the rounding level of the original supports. Sides that
    /// are merely close stay ambiguous. Off keeps the strict behaviour.
    pub resolve_coincident_sides: bool,
}
impl Default for RegularOpenTraceOptions {
    fn default() -> Self {
        Self {
            trace: LoopTraceOptions::default(),
            curves: PcurveOptions {
                tolerance_mm: 1e-7,
                ..PcurveOptions::default()
            },
            seeds: SeedSearchOptions::default(),
            max_seed_attempts: 8,
            resolve_coincident_sides: false,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BoundarySide {
    Lower,
    Upper,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OpenBoundaryContact {
    pub axis: TraceAxis,
    pub side: BoundarySide,
    /// Exact original native domain endpoint of the pinned coordinate.
    pub native_value: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct RegularOpenEndpoint {
    /// The actual corrected native paired station (tangents oriented in
    /// the returned branch direction, not necessarily outward).
    pub sample: LoopTraceSample,
    pub contacts: Vec<OpenBoundaryContact>,
}
#[derive(Clone, Debug, PartialEq)]
pub struct RegularOpenBranch {
    pub start: RegularOpenEndpoint,
    pub end: RegularOpenEndpoint,
    /// All actual corrected stations used as paired span endpoints, in
    /// continuous branch order, including any refinement stations.
    pub samples: Vec<LoopTraceSample>,
    pub segments: Vec<PairedPcurveSegment>,
    pub initial_trace_samples: usize,
    pub refinement_samples: usize,
    pub correction_attempts: usize,
    pub max_station_gap_mm: f64,
    pub min_station_crossing_angle_deg: f64,
    pub max_lift_gap_bound_mm: f64,
    pub max_join_derivative_gap: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub enum RegularOpenError {
    InvalidInput,
    UnsupportedSupport,
    Geometry(Error),
    SeedNotInterior,
    TraceIncomplete {
        direction: i8,
        status: LoopTraceStatus,
        samples: usize,
    },
    AmbiguousBoundary {
        direction: i8,
        samples: usize,
    },
    ClosedOrRevisited {
        direction: i8,
        samples: usize,
    },
    Curve(PcurveError),
    CurveRefinement {
        status: LoopTraceStatus,
    },
    DiscontinuousOutput,
}
impl From<Error> for RegularOpenError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl From<PcurveError> for RegularOpenError {
    fn from(e: PcurveError) -> Self {
        Self::Curve(e)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RegularOpenDiscoveryStatus {
    Separated,
    /// One usable locally traced branch; no global count or completeness.
    BranchFound,
    Unresolved,
    BudgetExhausted,
}
#[derive(Clone, Debug, PartialEq)]
pub struct RegularOpenSeedAttempt {
    pub seed_index: usize,
    pub error: Option<RegularOpenError>,
}
#[derive(Clone, Debug, PartialEq)]
pub struct RegularOpenDiscovery {
    pub status: RegularOpenDiscoveryStatus,
    pub seed_report: SeedSearchReport,
    pub attempts: Vec<RegularOpenSeedAttempt>,
    /// Other seeds are deliberately not consumed once one branch succeeds.
    pub unattempted_seeds: usize,
    pub branch: Option<RegularOpenBranch>,
}

fn validate(
    a: &Surface,
    b: &Surface,
    opts: RegularOpenTraceOptions,
) -> Result<(), RegularOpenError> {
    let t = opts.trace;
    if !t.min_step.is_finite()
        || !t.max_step.is_finite()
        || !(0. < t.min_step && t.min_step <= t.max_step && t.max_step <= 0.2)
        || !t.tolerance_mm.is_finite()
        || !(0. < t.tolerance_mm && t.tolerance_mm <= 1e-8)
        || !(0.001..=90.).contains(&t.min_crossing_angle_deg)
        || !(2..=8192).contains(&t.max_samples)
        || !(1..=64).contains(&t.max_iterations)
        || !opts.curves.tolerance_mm.is_finite()
        || !(0. < opts.curves.tolerance_mm && opts.curves.tolerance_mm <= 0.01)
        || !(1..=16384).contains(&opts.curves.max_segments)
        || opts.curves.max_subdivision_depth > 12
        || !(1..=64).contains(&opts.max_seed_attempts)
    {
        return Err(RegularOpenError::InvalidInput);
    }
    if [a.axes().0, a.axes().1, b.axes().0, b.axes().1]
        .iter()
        .any(|x| !(1..=6).contains(&x.degree()) || x.pole_count() != x.degree() + 1)
    {
        return Err(RegularOpenError::UnsupportedSupport);
    }
    Ok(())
}
fn fixed_options(t: LoopTraceOptions) -> TraceOptions {
    TraceOptions {
        max_step: t.max_step,
        min_step: t.min_step,
        max_samples: t.max_samples.min(4096),
        max_iterations: t.max_iterations,
        tolerance_mm: t.tolerance_mm,
    }
}
fn interior(p: [f64; 4]) -> bool {
    p.into_iter().all(|v| v > 0. && v < 1.)
}

struct Station {
    state: State,
    t: [f64; 4],
    gauge: TraceAxis,
    det: f64,
}
impl Station {
    fn new(
        pair: &Pair<'_>,
        state: State,
        prefer: Option<[f64; 4]>,
        initial: TraceAxis,
        opts: LoopTraceOptions,
    ) -> Result<Self, LoopTraceStatus> {
        let (t, gauge, det) = tangent(pair, &state, prefer, initial, opts)?;
        Ok(Self {
            state,
            t,
            gauge,
            det,
        })
    }
    fn as_sample(&self, pair: &Pair<'_>, length: f64) -> Result<LoopTraceSample, LoopTraceStatus> {
        sample(pair, &self.state, self.t, self.gauge, self.det, length)
    }
}
fn incomplete(direction: i8, status: LoopTraceStatus, samples: usize) -> RegularOpenError {
    RegularOpenError::TraceIncomplete {
        direction,
        status,
        samples,
    }
}

fn best_initial_gauge(pair: &Pair<'_>, state: &State) -> Option<TraceAxis> {
    AXES.into_iter()
        .filter_map(|axis| {
            let q = gauge_pair(pair.a, pair.b, pair.domains, axis);
            q.solve(state, [0.; 3]).ok().map(|(_, det)| (axis, det))
        })
        .max_by(|a, b| a.1.total_cmp(&b.1))
        .map(|(axis, _)| axis)
}

#[derive(Default)]
struct TraceBudget {
    corrections: usize,
    stations: usize,
}

struct BoundaryHit {
    station: Station,
    contacts: Vec<OpenBoundaryContact>,
}

fn exact_contacts(pair: &Pair<'_>, station: &Station) -> Option<Vec<OpenBoundaryContact>> {
    let mut contacts = Vec::new();
    for (i, axis) in AXES.into_iter().enumerate() {
        let p = station.state.p[i];
        let t = station.t[i];
        if p == 0. || p == 1. {
            let (side, outward) = if p == 0. {
                (BoundarySide::Lower, -t)
            } else {
                (BoundarySide::Upper, t)
            };
            if outward <= MIN_EXIT_COMPONENT {
                return None;
            }
            contacts.push(OpenBoundaryContact {
                axis,
                side,
                native_value: pair.native(i, p),
            });
        } else if (p < NEAR_BOUNDARY && t < -MIN_EXIT_COMPONENT)
            || (p > 1. - NEAR_BOUNDARY && t > MIN_EXIT_COMPONENT)
        {
            // A near-simultaneous second boundary must not silently be
            // promoted to a bit-exact contact or an invented edge hit.
            return None;
        }
    }
    (!contacts.is_empty()).then_some(contacts)
}

/// Rounding-level residual limit for truly coincident sides, far below any
/// geometric tolerance: 256 eps at the scale of the original supports.
fn coincidence_limit(pair: &Pair<'_>) -> f64 {
    let scale = pair
        .a
        .poles()
        .iter()
        .chain(pair.b.poles())
        .flatten()
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    256. * f64::EPSILON * scale
}

/// Paired station with every touched or rounding-near side pinned to its
/// exact native end. The at most two remaining coordinates are solved in
/// the least-squares sense against all three spatial equations, so an
/// inconsistent (distinct) pair of sides keeps a visible residual.
fn coincident_sides(pair: &Pair<'_>, station: &Station, opts: LoopTraceOptions) -> Option<Station> {
    let mut p = station.state.p;
    let mut free = Vec::with_capacity(4);
    for (i, x) in p.iter_mut().enumerate() {
        if *x <= NEAR_BOUNDARY {
            *x = 0.;
        } else if *x >= 1. - NEAR_BOUNDARY {
            *x = 1.;
        } else {
            free.push(i);
        }
    }
    if free.len() > 2 {
        return None;
    }
    let dot = |x: crate::Point, y: crate::Point| -> f64 {
        x.into_iter().zip(y).map(|(a, b)| a * b).sum()
    };
    let mut best = pair.state(p).ok()?;
    for _ in 0..8 {
        let r = std::array::from_fn(|k| best.xyz_b[k] - best.xyz_a[k]);
        let mut next = best.p;
        match free[..] {
            [i] => next[i] += dot(best.columns[i], r) / dot(best.columns[i], best.columns[i]),
            [i, j] => {
                let (x, y) = (best.columns[i], best.columns[j]);
                let (xx, xy, yy) = (dot(x, x), dot(x, y), dot(y, y));
                let det = xx * yy - xy * xy;
                if !det.is_finite() || det <= 1e-12 * xx * yy {
                    return None;
                }
                next[i] += (yy * dot(x, r) - xy * dot(y, r)) / det;
                next[j] += (xx * dot(y, r) - xy * dot(x, r)) / det;
            }
            _ => break,
        }
        match pair.state(next) {
            Ok(s) if s.gap < best.gap => best = s,
            _ => break,
        }
    }
    if best.gap > coincidence_limit(pair).min(opts.tolerance_mm)
        || norm4(sub4(best.p, station.state.p)) > 4. * NEAR_BOUNDARY
    {
        return None;
    }
    Station::new(pair, best, Some(station.t), station.gauge, opts).ok()
}

/// Candidate domain events are predicted along the current normalized
/// paired tangent and corrected with the actual boundary coordinate
/// pinned. Prediction alone is never an endpoint. Distinct competing
/// corrected exits fail closed rather than choosing an arbitrary one.
fn try_boundary(
    pair: &Pair<'_>,
    current: &Station,
    h: f64,
    opts: LoopTraceOptions,
    coincident: bool,
    budget: &mut TraceBudget,
    direction: i8,
) -> Result<Option<BoundaryHit>, RegularOpenError> {
    let mut hits: Vec<BoundaryHit> = Vec::new();
    let mut independently_pinned = Vec::new();
    for axis in AXES {
        let i = axis.index();
        let velocity = current.t[i];
        if velocity.abs() <= MIN_EXIT_COMPONENT {
            continue;
        }
        let fixed = if velocity > 0. { 1. } else { 0. };
        let predicted_distance = (fixed - current.state.p[i]) / velocity;
        if !(0. < predicted_distance && predicted_distance <= 1.25 * h) {
            continue;
        }
        if budget.corrections >= opts.max_samples * 16 {
            return Err(incomplete(
                direction,
                LoopTraceStatus::BudgetExhausted,
                budget.stations,
            ));
        }
        budget.corrections += 1;
        let raw = add4(current.state.p, current.t, predicted_distance);
        let mut guess = raw.map(|v| v.clamp(0., 1.));
        guess[i] = fixed;
        // Clipping this numerical initial guess is not an output snap.
        // Refuse large deviations, then solve the actual original charts.
        if norm4(sub4(raw, guess)) > h * 0.25 {
            continue;
        }
        let gauge = gauge_pair(pair.a, pair.b, pair.domains, axis);
        let Ok((state, _)) = gauge.correct(guess, fixed_options(opts), (1.5 * h).clamp(1e-5, 0.15))
        else {
            continue;
        };
        let Ok(next) = Station::new(pair, state, Some(current.t), current.gauge, opts) else {
            continue;
        };
        let delta = sub4(next.state.p, current.state.p);
        if next.state.p[i] != fixed
            || dot4(current.t, next.t) < 0.8
            || dot4(current.t, delta) <= MIN_CHORD
            || norm4(delta) > 2. * h
        {
            continue;
        }
        let (next, contacts) = match exact_contacts(pair, &next) {
            Some(contacts) => (next, Some(contacts)),
            None if coincident => match coincident_sides(pair, &next, opts) {
                Some(joint) => {
                    let contacts = exact_contacts(pair, &joint);
                    // Every joined side was itself pinned in that solve.
                    independently_pinned.extend(contacts.iter().flatten().map(|c| c.axis));
                    (joint, contacts)
                }
                None => (next, None),
            },
            None => (next, None),
        };
        let Some(contacts) = contacts else {
            return Err(RegularOpenError::AmbiguousBoundary {
                direction,
                samples: budget.stations,
            });
        };
        if let Some(prior) = hits.first() {
            if norm4(sub4(prior.station.state.p, next.state.p)) > CLOSURE_UV
                || distance(prior.station.state.xyz_a, next.state.xyz_a)
                    .max(distance(prior.station.state.xyz_b, next.state.xyz_b))
                    > CLOSURE_WORLD
                || prior.contacts != contacts
            {
                return Err(RegularOpenError::AmbiguousBoundary {
                    direction,
                    samples: budget.stations,
                });
            }
        }
        independently_pinned.push(axis);
        hits.push(BoundaryHit {
            station: next,
            contacts,
        });
    }
    let hit = hits.into_iter().next();
    if hit.as_ref().is_some_and(|h| {
        h.contacts
            .iter()
            .any(|c| !independently_pinned.contains(&c.axis))
    }) {
        // Each reported exact simultaneous contact must also have its
        // own actual fixed-coordinate solve at the same numerical root,
        // not be inferred from the source corrector's tiny domain clamp.
        return Err(RegularOpenError::AmbiguousBoundary {
            direction,
            samples: budget.stations,
        });
    }
    Ok(hit)
}

struct DirectionTrace {
    stations: Vec<Station>,
    contacts: Vec<OpenBoundaryContact>,
}
fn trace_direction(
    pair: &Pair<'_>,
    seed: &Station,
    direction: i8,
    opts: LoopTraceOptions,
    coincident: bool,
    budget: &mut TraceBudget,
) -> Result<DirectionTrace, RegularOpenError> {
    let start = Station::new(
        pair,
        pair.state(seed.state.p)
            .map_err(|s| incomplete(direction, s.into(), budget.stations))?,
        Some(seed.t.map(|v| v * f64::from(direction))),
        seed.gauge,
        opts,
    )
    .map_err(|s| incomplete(direction, s, budget.stations))?;
    let mut stations: Vec<Station> = Vec::new();
    let mut step = opts.max_step;
    let mut length = 0.;
    loop {
        if budget.stations >= opts.max_samples || budget.corrections >= opts.max_samples * 16 {
            return Err(incomplete(
                direction,
                LoopTraceStatus::BudgetExhausted,
                budget.stations,
            ));
        }
        let current = stations.last().unwrap_or(&start);
        let mut h = step;
        let next = loop {
            if let Some(hit) = try_boundary(pair, current, h, opts, coincident, budget, direction)?
            {
                stations.push(hit.station);
                budget.stations += 1;
                return Ok(DirectionTrace {
                    stations,
                    contacts: hit.contacts,
                });
            }
            if budget.corrections >= opts.max_samples * 16 {
                return Err(incomplete(
                    direction,
                    LoopTraceStatus::BudgetExhausted,
                    budget.stations,
                ));
            }
            budget.corrections += 1;
            let prediction = add4(current.state.p, current.t, h);
            let corrected = corrected(
                pair,
                prediction,
                prediction,
                current.t,
                (1.5 * h).clamp(1e-5, 0.15),
                opts,
            )
            .and_then(|state| Station::new(pair, state, Some(current.t), current.gauge, opts))
            .and_then(|next| {
                let delta = sub4(next.state.p, current.state.p);
                if !interior(next.state.p)
                    || dot4(current.t, next.t) < 0.8
                    || dot4(current.t, delta) < 0.5 * h
                    || norm4(delta) > 2. * h
                {
                    return Err(LoopTraceStatus::CorrectionFailed);
                }
                Ok(next)
            });
            match corrected {
                Ok(next) => break next,
                Err(status) => {
                    if h <= opts.min_step {
                        return Err(incomplete(direction, status, budget.stations));
                    }
                    h = (h * 0.5).max(opts.min_step);
                }
            }
        };
        // Explicitly reject a later corrected return to the initial
        // tangent plane near the starting point. This is not a closed
        // branch cutter. Also refuse numerical nonadjacent revisits.
        let previous_side = dot4(sub4(current.state.p, start.state.p), start.t);
        let next_side = dot4(sub4(next.state.p, start.state.p), start.t);
        if stations.len() >= 8
            && length > 3. * h
            && previous_side < 0.
            && next_side >= 0.
            && norm4(sub4(next.state.p, start.state.p)) < 2.5 * h
            && dot4(next.t, start.t) > 0.9
        {
            let f = (-previous_side / (next_side - previous_side)).clamp(0., 1.);
            let guess = add4(current.state.p, sub4(next.state.p, current.state.p), f);
            if budget.corrections >= opts.max_samples * 16 {
                return Err(incomplete(
                    direction,
                    LoopTraceStatus::BudgetExhausted,
                    budget.stations,
                ));
            }
            budget.corrections += 1;
            if let Ok(end) = corrected(
                pair,
                guess,
                start.state.p,
                start.t,
                (2. * h).clamp(1e-5, 0.15),
                opts,
            ) {
                if norm4(sub4(end.p, start.state.p)) <= CLOSURE_UV
                    && distance(end.xyz_a, start.state.xyz_a)
                        .max(distance(end.xyz_b, start.state.xyz_b))
                        <= CLOSURE_WORLD
                {
                    return Err(RegularOpenError::ClosedOrRevisited {
                        direction,
                        samples: budget.stations,
                    });
                }
            }
        }
        if stations
            .iter()
            .take(stations.len().saturating_sub(2))
            .any(|s| norm4(sub4(s.state.p, next.state.p)) <= CLOSURE_UV)
        {
            return Err(RegularOpenError::ClosedOrRevisited {
                direction,
                samples: budget.stations,
            });
        }
        length += norm4(sub4(next.state.p, current.state.p));
        stations.push(next);
        budget.stations += 1;
        step = (1.25 * h).min(opts.max_step);
    }
}

struct Builder<'a> {
    proof: LiftProof,
    pair: Pair<'a>,
    opts: RegularOpenTraceOptions,
    segments: Vec<PairedPcurveSegment>,
    samples: Vec<LoopTraceSample>,
    progress: f64,
    refinements: usize,
    corrections: usize,
    min_angle: f64,
    max_station: f64,
    max_lift: f64,
}
impl Builder<'_> {
    fn record(&mut self, s: &Station, length: f64) -> Result<(), RegularOpenError> {
        self.samples.push(
            s.as_sample(&self.pair, length)
                .map_err(|status| RegularOpenError::CurveRefinement { status })?,
        );
        self.min_angle = self.min_angle.min(acute_angle(&s.state).ok_or(
            RegularOpenError::CurveRefinement {
                status: LoopTraceStatus::SingularOrTangential,
            },
        )?);
        self.max_station = self.max_station.max(s.state.gap);
        Ok(())
    }
    fn curves(
        &self,
        left: &Station,
        right: &Station,
        length: f64,
    ) -> Result<(UvCurve, UvCurve), RegularOpenError> {
        let p = [
            left.state.p,
            add4(left.state.p, left.t, length / 3.),
            add4(right.state.p, right.t, -length / 3.),
            right.state.p,
        ];
        // No independent per-curve parameterization, no source-cell
        // escape or rounded endpoint snapping. Subdivide a bad hull.
        for side in 0..2 {
            if p.iter().any(|q| {
                q[side * 2..side * 2 + 2]
                    .iter()
                    .any(|v| !(0. ..=1.).contains(v))
            }) {
                return Err(PcurveError::UnsupportedCell { side }.into());
            }
        }
        let end = self.progress + length;
        if !end.is_finite() || end <= self.progress {
            return Err(RegularOpenError::InvalidInput);
        }
        let axis = Axis::new(3, [vec![self.progress; 4], vec![end; 4]].concat())?;
        let ca = UvCurve::new(
            axis.clone(),
            p.iter()
                .map(|q| [self.pair.native(0, q[0]), self.pair.native(1, q[1])])
                .collect(),
            vec![1.; 4],
        )?;
        let cb = UvCurve::new(
            axis,
            p.iter()
                .map(|q| [self.pair.native(2, q[2]), self.pair.native(3, q[3])])
                .collect(),
            vec![1.; 4],
        )?;
        Ok((ca, cb))
    }
    fn refine(
        &mut self,
        left: &Station,
        right: &Station,
        depth: usize,
    ) -> Result<(), RegularOpenError> {
        if self.segments.len() >= self.opts.curves.max_segments {
            return Err(PcurveError::Budget {
                limit: self.opts.curves.max_segments,
            }
            .into());
        }
        let delta = sub4(right.state.p, left.state.p);
        let length = norm4(delta);
        if length <= MIN_CHORD || !length.is_finite() {
            return Err(RegularOpenError::DiscontinuousOutput);
        }
        let cert = self.curves(left, right, length).and_then(|(a, b)| {
            let ev = validate_paired_pcurves_with_proof(
                self.pair.a,
                self.pair.b,
                &a,
                &b,
                self.opts.curves.tolerance_mm,
                self.proof,
            )?;
            Ok((a, b, ev))
        });
        let error = match cert {
            Ok((a, b, evidence)) => {
                self.progress = a.axis().domain()[1];
                self.max_lift = self.max_lift.max(evidence.lift_gap_bound_mm);
                self.segments.push(PairedPcurveSegment { a, b, evidence });
                self.record(right, self.progress)?;
                return Ok(());
            }
            Err(error) => error,
        };
        if depth >= self.opts.curves.max_subdivision_depth
            || !matches!(
                error,
                RegularOpenError::Curve(
                    PcurveError::Tolerance { .. } | PcurveError::UnsupportedCell { .. }
                )
            )
        {
            return Err(error);
        }
        if self.refinements >= self.opts.curves.max_segments {
            return Err(PcurveError::Budget {
                limit: self.opts.curves.max_segments,
            }
            .into());
        }
        // Solve a *new* original paired station on the secant's midpoint
        // plane rather than subdividing an inaccurate fitted curve.
        let center = std::array::from_fn(|k| (left.state.p[k] + right.state.p[k]) * 0.5);
        let normal = delta.map(|x| x / length);
        let guess = std::array::from_fn(|k| center[k] + length * (left.t[k] - right.t[k]) / 8.);
        let guess = if interior(guess) { guess } else { center };
        self.corrections += 1;
        let state = corrected(
            &self.pair,
            guess,
            center,
            normal,
            (1.5 * length).clamp(1e-5, 0.15),
            self.opts.trace,
        )
        .map_err(|status| RegularOpenError::CurveRefinement { status })?;
        let mid = Station::new(&self.pair, state, Some(left.t), left.gauge, self.opts.trace)
            .map_err(|status| RegularOpenError::CurveRefinement { status })?;
        let progress = dot4(sub4(mid.state.p, left.state.p), normal);
        if !interior(mid.state.p)
            || !(0.25 * length < progress && progress < 0.75 * length)
            || norm4(sub4(mid.state.p, center)) > 0.5 * length
            || dot4(left.t, mid.t) < 0.8
            || dot4(mid.t, right.t) < 0.8
        {
            return Err(RegularOpenError::CurveRefinement {
                status: LoopTraceStatus::CorrectionFailed,
            });
        }
        self.refinements += 1;
        self.refine(left, &mid, depth + 1)?;
        self.refine(&mid, right, depth + 1)
    }
}

/// Trace one corrected local transversal branch automatically to two
/// actual rectangular-domain boundaries, without a caller-selected
/// gauge or boundary target. Both original positive rational Bezier
/// charts are retained. Native paired pcurve output is whole-span
/// checked, with adaptive actual corrected stations. Supports one
/// simple regular open branch only; not a global uniqueness proof.
pub fn trace_regular_open_surface_pair(
    a: &Surface,
    b: &Surface,
    seed: [f64; 4],
    opts: RegularOpenTraceOptions,
) -> Result<RegularOpenBranch, RegularOpenError> {
    trace_regular_open_surface_pair_with_proof(a, b, seed, opts, LiftProof::Legacy)
}

pub(in crate::intersection) fn trace_regular_open_surface_pair_with_proof(
    a: &Surface,
    b: &Surface,
    seed: [f64; 4],
    mut opts: RegularOpenTraceOptions,
    proof: LiftProof,
) -> Result<RegularOpenBranch, RegularOpenError> {
    validate(a, b, opts)?;
    let domains = [
        a.axes().0.domain(),
        a.axes().1.domain(),
        b.axes().0.domain(),
        b.axes().1.domain(),
    ];
    if seed
        .iter()
        .zip(domains)
        .any(|(&p, [l, h])| !(l..=h).contains(&p))
    {
        return Err(RegularOpenError::InvalidInput);
    }
    opts.trace.tolerance_mm = opts
        .trace
        .tolerance_mm
        .min(opts.curves.tolerance_mm * 0.125);
    let base = gauge_pair(a, b, domains, TraceAxis::AU);
    let p = std::array::from_fn(|i| base.fraction(i, seed[i]));
    if !interior(p) {
        return Err(RegularOpenError::SeedNotInterior);
    }
    let near = base.state(p).map_err(|s| incomplete(0, s.into(), 0))?;
    let initial = best_initial_gauge(&base, &near)
        .ok_or_else(|| incomplete(0, LoopTraceStatus::SingularOrTangential, 0))?;
    let q = gauge_pair(a, b, domains, initial);
    let (state, _) = q
        .correct(p, fixed_options(opts.trace), 0.15)
        .map_err(|s| incomplete(0, s.into(), 0))?;
    if !interior(state.p) {
        return Err(RegularOpenError::SeedNotInterior);
    }
    let seed =
        Station::new(&base, state, None, initial, opts.trace).map_err(|s| incomplete(0, s, 0))?;
    let mut budget = TraceBudget {
        corrections: 1,
        stations: 1,
    };
    let back = trace_direction(
        &base,
        &seed,
        -1,
        opts.trace,
        opts.resolve_coincident_sides,
        &mut budget,
    )?;
    let forward = trace_direction(
        &base,
        &seed,
        1,
        opts.trace,
        opts.resolve_coincident_sides,
        &mut budget,
    )?;
    let back_contacts = back.contacts;
    let forward_contacts = forward.contacts;
    let mut stations = back
        .stations
        .into_iter()
        .rev()
        .map(|mut s| {
            s.t = s.t.map(|v| -v);
            s
        })
        .collect::<Vec<_>>();
    stations.push(seed);
    stations.extend(forward.stations);
    assemble(
        base,
        stations,
        [back_contacts, forward_contacts],
        budget.corrections,
        opts,
        proof,
    )
}

/// Continue one branch into a single-cell pair from a known root lying
/// exactly on the listed cell sides. The root is solved again on these
/// charts with the first listed coordinate pinned; the branch must leave
/// every listed side strictly inward. Used for knot events, where an
/// interior seed would have to be invented.
pub(in crate::intersection) fn trace_regular_open_from_boundary(
    a: &Surface,
    b: &Surface,
    start: [f64; 4],
    entry: &[TraceAxis],
    mut opts: RegularOpenTraceOptions,
    proof: LiftProof,
) -> Result<RegularOpenBranch, RegularOpenError> {
    validate(a, b, opts)?;
    let domains = [
        a.axes().0.domain(),
        a.axes().1.domain(),
        b.axes().0.domain(),
        b.axes().1.domain(),
    ];
    let pinned = *entry.first().ok_or(RegularOpenError::InvalidInput)?;
    if entry
        .iter()
        .any(|x| !domains[x.index()].contains(&start[x.index()]))
        || start
            .iter()
            .zip(domains)
            .any(|(&p, [l, h])| !(l..=h).contains(&p))
    {
        return Err(RegularOpenError::InvalidInput);
    }
    opts.trace.tolerance_mm = opts
        .trace
        .tolerance_mm
        .min(opts.curves.tolerance_mm * 0.125);
    let base = gauge_pair(a, b, domains, TraceAxis::AU);
    let p = std::array::from_fn(|i| base.fraction(i, start[i]));
    let (state, _) = gauge_pair(a, b, domains, pinned)
        .correct(p, fixed_options(opts.trace), 1e-6)
        .map_err(|s| incomplete(1, s.into(), 0))?;
    let mut seed =
        Station::new(&base, state, None, pinned, opts.trace).map_err(|s| incomplete(1, s, 0))?;
    let inward = |s: &Station, i: usize| {
        if s.state.p[i] == 0. {
            s.t[i]
        } else {
            -s.t[i]
        }
    };
    if inward(&seed, pinned.index()) < 0. {
        seed.t = seed.t.map(|x| -x);
    }
    let mut contacts = Vec::new();
    for (i, axis) in AXES.into_iter().enumerate() {
        let x = seed.state.p[i];
        let listed = entry.contains(&axis);
        let on_side = x == 0. || x == 1.;
        // Every side touched must be a declared entry and left inward;
        // a merely near side is ambiguous rather than rounded onto.
        if listed != on_side
            || (listed && inward(&seed, i) <= MIN_EXIT_COMPONENT)
            || (!listed && !(NEAR_BOUNDARY..=1. - NEAR_BOUNDARY).contains(&x))
        {
            return Err(RegularOpenError::AmbiguousBoundary {
                direction: 1,
                samples: 0,
            });
        }
        if listed {
            contacts.push(OpenBoundaryContact {
                axis,
                side: if x == 0. {
                    BoundarySide::Lower
                } else {
                    BoundarySide::Upper
                },
                native_value: base.native(i, x),
            });
        }
    }
    let mut budget = TraceBudget {
        corrections: 1,
        stations: 1,
    };
    let forward = trace_direction(
        &base,
        &seed,
        1,
        opts.trace,
        opts.resolve_coincident_sides,
        &mut budget,
    )?;
    let mut stations = vec![seed];
    stations.extend(forward.stations);
    assemble(
        base,
        stations,
        [contacts, forward.contacts],
        budget.corrections,
        opts,
        proof,
    )
}

/// Certified paired pcurves through already corrected ordered stations.
fn assemble(
    base: Pair<'_>,
    stations: Vec<Station>,
    [back_contacts, forward_contacts]: [Vec<OpenBoundaryContact>; 2],
    corrections: usize,
    opts: RegularOpenTraceOptions,
    proof: LiftProof,
) -> Result<RegularOpenBranch, RegularOpenError> {
    let widths = base.domains.map(|d| d[1] - d[0]);
    if norm4(sub4(stations[0].state.p, stations.last().unwrap().state.p)) <= CLOSURE_UV {
        return Err(RegularOpenError::ClosedOrRevisited {
            direction: 0,
            samples: stations.len(),
        });
    }
    let initial_trace_samples = stations.len();
    let mut builder = Builder {
        proof,
        pair: base,
        opts,
        segments: vec![],
        samples: vec![],
        progress: 0.,
        refinements: 0,
        corrections: 0,
        min_angle: f64::INFINITY,
        max_station: 0.,
        max_lift: 0.,
    };
    builder.record(&stations[0], 0.)?;
    for w in stations.windows(2) {
        builder.refine(&w[0], &w[1], 0)?;
    }
    let mut max_join_derivative_gap = 0.0_f64;
    for w in builder.segments.windows(2) {
        for (side, (a, b)) in [(&w[0].a, &w[1].a), (&w[0].b, &w[1].b)]
            .into_iter()
            .enumerate()
        {
            if a.poles().last() != b.poles().first() || a.axis().domain()[1] != b.axis().domain()[0]
            {
                return Err(RegularOpenError::DiscontinuousOutput);
            }
            let p = a.jet(a.axis().domain()[1])?[1];
            let q = b.jet(b.axis().domain()[0])?[1];
            let g = ((p[0] - q[0]) / widths[2 * side]).hypot((p[1] - q[1]) / widths[2 * side + 1]);
            if !g.is_finite() || g > JOIN_TOL {
                return Err(PcurveError::JoinDerivative {
                    gap: g,
                    target: JOIN_TOL,
                }
                .into());
            }
            max_join_derivative_gap = max_join_derivative_gap.max(g);
        }
    }
    let start = RegularOpenEndpoint {
        sample: *builder
            .samples
            .first()
            .ok_or(RegularOpenError::DiscontinuousOutput)?,
        contacts: back_contacts,
    };
    let end = RegularOpenEndpoint {
        sample: *builder
            .samples
            .last()
            .ok_or(RegularOpenError::DiscontinuousOutput)?,
        contacts: forward_contacts,
    };
    Ok(RegularOpenBranch {
        start,
        end,
        samples: builder.samples,
        segments: builder.segments,
        initial_trace_samples,
        refinement_samples: builder.refinements,
        correction_attempts: corrections + builder.corrections,
        max_station_gap_mm: builder.max_station,
        min_station_crossing_angle_deg: builder.min_angle,
        max_lift_gap_bound_mm: builder.max_lift,
        max_join_derivative_gap,
    })
}

/// Conservative automatic seed screening followed by bounded attempts to
/// recover one usable regular open branch. A seed-screen separation is
/// preserved; untraced or failed seeds are not evidence of no other
/// branches. The first successful branch is returned with all upstream
/// seed diagnostics and remaining unattempted count.
pub fn discover_regular_open_surface_pair(
    a: &Surface,
    b: &Surface,
    opts: RegularOpenTraceOptions,
) -> Result<RegularOpenDiscovery, RegularOpenError> {
    validate(a, b, opts)?;
    let seed_report = discover_surface_pair_seeds(a, b, opts.seeds)?;
    if seed_report.status == SeedSearchStatus::Separated {
        return Ok(RegularOpenDiscovery {
            status: RegularOpenDiscoveryStatus::Separated,
            seed_report,
            attempts: vec![],
            unattempted_seeds: 0,
            branch: None,
        });
    }
    let mut attempts = Vec::new();
    for (seed_index, seed) in seed_report
        .seeds
        .iter()
        .take(opts.max_seed_attempts)
        .enumerate()
    {
        let s = seed.sample;
        match trace_regular_open_surface_pair(
            a,
            b,
            [s.a_uv[0], s.a_uv[1], s.b_uv[0], s.b_uv[1]],
            opts,
        ) {
            Ok(branch) => {
                attempts.push(RegularOpenSeedAttempt {
                    seed_index,
                    error: None,
                });
                let unattempted_seeds = seed_report.seeds.len() - attempts.len();
                return Ok(RegularOpenDiscovery {
                    status: RegularOpenDiscoveryStatus::BranchFound,
                    seed_report,
                    attempts,
                    unattempted_seeds,
                    branch: Some(branch),
                });
            }
            Err(error) => attempts.push(RegularOpenSeedAttempt {
                seed_index,
                error: Some(error),
            }),
        }
    }
    let unattempted_seeds = seed_report.seeds.len() - attempts.len();
    let budget = unattempted_seeds > 0
        || seed_report.status == SeedSearchStatus::BudgetExhausted
        || attempts.iter().any(|a| {
            matches!(
                a.error,
                Some(
                    RegularOpenError::TraceIncomplete {
                        status: LoopTraceStatus::BudgetExhausted,
                        ..
                    } | RegularOpenError::Curve(PcurveError::Budget { .. })
                )
            )
        });
    Ok(RegularOpenDiscovery {
        status: if budget {
            RegularOpenDiscoveryStatus::BudgetExhausted
        } else {
            RegularOpenDiscoveryStatus::Unresolved
        },
        seed_report,
        attempts,
        unattempted_seeds,
        branch: None,
    })
}
