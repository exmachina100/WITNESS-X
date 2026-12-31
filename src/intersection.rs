//! Local predictor/corrector intersection tracing in paired native UV spaces.
//! This is a known-seed, fixed-coordinate continuation, not a global
//! intersection discovery algorithm or a fitted trim curve.
use crate::{cross, distance, norm, nurbs::Surface, Error, Point};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TraceAxis {
    AU,
    AV,
    BU,
    BV,
}
impl TraceAxis {
    /// Index in a paired native parameter tuple [A.u, A.v, B.u, B.v].
    pub fn index(self) -> usize {
        match self {
            Self::AU => 0,
            Self::AV => 1,
            Self::BU => 2,
            Self::BV => 3,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TraceOptions {
    /// Normalized step of the selected parameter axis.
    pub max_step: f64,
    pub min_step: f64,
    pub max_samples: usize,
    pub max_iterations: usize,
    /// Stronger than the X0.4 0.01 mm intersection target.
    pub tolerance_mm: f64,
}
impl Default for TraceOptions {
    fn default() -> Self {
        Self {
            max_step: 0.05,
            min_step: 1e-5,
            max_samples: 256,
            max_iterations: 24,
            tolerance_mm: 1e-8,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TraceStatus {
    ReachedTarget,
    SingularOrTangential,
    CorrectionFailed,
    OutsideDomain,
    BudgetExhausted,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TraceSample {
    pub a_uv: [f64; 2],
    pub b_uv: [f64; 2],
    pub xyz_a: Point,
    pub xyz_b: Point,
    pub tangent_xyz: Point,
    pub gap_mm: f64,
    /// Column-normalized determinant magnitude for the chosen gauge.
    pub gauge_determinant: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct SurfacePairTrace {
    pub samples: Vec<TraceSample>,
    pub status: TraceStatus,
    pub max_gap_mm: f64,
    pub correction_attempts: usize,
    /// Last attempted selected native parameter. Not an intersection point
    /// unless it appears in samples.
    pub last_attempted_parameter: f64,
}

const RANK_EPS: f64 = 1e-10;
const DOMAIN_EPS: f64 = 1e-12;

fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
fn scale(v: Point, c: f64) -> Point {
    v.map(|x| x * c)
}
fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| a[i] - b[i])
}
fn normalized(v: Point) -> Option<Point> {
    let n = norm(v);
    (n.is_finite() && n > 0.).then(|| scale(v, 1. / n))
}
struct Pair<'a> {
    a: &'a Surface,
    b: &'a Surface,
    domains: [[f64; 2]; 4],
    fixed: usize,
    free: [usize; 3],
}
struct State {
    p: [f64; 4],
    native: [f64; 4],
    xyz_a: Point,
    xyz_b: Point,
    tangent_xyz: Point,
    columns: [Point; 4],
    gap: f64,
}
impl Pair<'_> {
    fn native(&self, i: usize, x: f64) -> f64 {
        let [a, b] = self.domains[i];
        if x == 0. {
            a
        } else if x == 1. {
            b
        } else {
            a + (b - a) * x
        }
    }
    fn fraction(&self, i: usize, x: f64) -> f64 {
        let [a, b] = self.domains[i];
        (x - a) / (b - a)
    }
    fn state(&self, p: [f64; 4]) -> Result<State, TraceStatus> {
        if p.iter()
            .any(|x| !x.is_finite() || *x < -DOMAIN_EPS || *x > 1. + DOMAIN_EPS)
        {
            return Err(TraceStatus::OutsideDomain);
        }
        let p = p.map(|x| x.clamp(0., 1.));
        let native = std::array::from_fn(|i| self.native(i, p[i]));
        let a = self
            .a
            .jet_ordered(native[0], native[1], 1)
            .map_err(|_| TraceStatus::CorrectionFailed)?;
        let b = self
            .b
            .jet_ordered(native[2], native[3], 1)
            .map_err(|_| TraceStatus::CorrectionFailed)?;
        let mut columns = [a[1][0], a[0][1], scale(b[1][0], -1.), scale(b[0][1], -1.)];
        for (i, c) in columns.iter_mut().enumerate() {
            *c = scale(*c, self.domains[i][1] - self.domains[i][0]);
        }
        // Normalize the individual derivatives before crossing to avoid
        // conflating a tiny physical patch with angular singularity.
        let normals = |x: Point, y: Point| -> Option<Point> {
            let n = cross(normalized(x)?, normalized(y)?);
            (norm(n) > RANK_EPS).then(|| normalized(n)).flatten()
        };
        let na = normals(columns[0], columns[1]).ok_or(TraceStatus::SingularOrTangential)?;
        let nb = normals(columns[2], columns[3]).ok_or(TraceStatus::SingularOrTangential)?;
        let t = cross(na, nb);
        if norm(t) <= RANK_EPS {
            return Err(TraceStatus::SingularOrTangential);
        }
        let tangent_xyz = normalized(t).ok_or(TraceStatus::SingularOrTangential)?;
        let gap = distance(a[0][0], b[0][0]);
        if !gap.is_finite() {
            return Err(TraceStatus::CorrectionFailed);
        }
        Ok(State {
            p,
            native,
            xyz_a: a[0][0],
            xyz_b: b[0][0],
            tangent_xyz,
            columns,
            gap,
        })
    }
    fn solve(&self, s: &State, rhs: Point) -> Result<([f64; 3], f64), TraceStatus> {
        let columns = self.free.map(|i| s.columns[i]);
        let lengths = columns.map(norm);
        let a = normalized(columns[0]).ok_or(TraceStatus::SingularOrTangential)?;
        let b = normalized(columns[1]).ok_or(TraceStatus::SingularOrTangential)?;
        let c = normalized(columns[2]).ok_or(TraceStatus::SingularOrTangential)?;
        let det = dot(a, cross(b, c));
        if !det.is_finite() || det.abs() < RANK_EPS {
            return Err(TraceStatus::SingularOrTangential);
        }
        let x = [
            dot(rhs, cross(b, c)) / det / lengths[0],
            dot(a, cross(rhs, c)) / det / lengths[1],
            dot(a, cross(b, rhs)) / det / lengths[2],
        ];
        if x.iter().any(|x| !x.is_finite()) {
            return Err(TraceStatus::CorrectionFailed);
        }
        Ok((x, det.abs()))
    }
    fn correct(
        &self,
        mut guess: [f64; 4],
        options: TraceOptions,
        trust: f64,
    ) -> Result<(State, f64), TraceStatus> {
        let center = guess;
        for _ in 0..options.max_iterations {
            let s = self.state(guess)?;
            // Even an exact residual must pass the rank test; coincident/
            // tangent surfaces are not regular traced intersection curves.
            let (delta, det) = self.solve(&s, sub(s.xyz_b, s.xyz_a))?;
            if s.gap <= options.tolerance_mm {
                return Ok((s, det));
            }
            let mut accepted = None;
            for j in 0..12 {
                let factor = 0.5_f64.powi(j);
                let mut trial = s.p;
                for (k, &index) in self.free.iter().enumerate() {
                    trial[index] += delta[k] * factor;
                }
                if self
                    .free
                    .iter()
                    .any(|&i| (trial[i] - center[i]).abs() > trust)
                {
                    continue;
                }
                if let Ok(next) = self.state(trial) {
                    if next.gap < s.gap {
                        accepted = Some(next.p);
                        break;
                    }
                }
            }
            guess = accepted.ok_or(TraceStatus::CorrectionFailed)?;
        }
        let s = self.state(guess)?;
        let (_, det) = self.solve(&s, [0.; 3])?;
        if s.gap <= options.tolerance_mm {
            Ok((s, det))
        } else {
            Err(TraceStatus::CorrectionFailed)
        }
    }
    fn sample(&self, s: &State, det: f64, direction: f64) -> Result<TraceSample, TraceStatus> {
        let (dp, _) = self.solve(s, scale(s.columns[self.fixed], -1.))?;
        let mut four = [0.; 4];
        four[self.fixed] = 1.;
        for (k, &i) in self.free.iter().enumerate() {
            four[i] = dp[k];
        }
        let world = std::array::from_fn(|j| s.columns[0][j] * four[0] + s.columns[1][j] * four[1]);
        let t = if dot(world, s.tangent_xyz) * direction < 0. {
            scale(s.tangent_xyz, -1.)
        } else {
            s.tangent_xyz
        };
        Ok(TraceSample {
            a_uv: [s.native[0], s.native[1]],
            b_uv: [s.native[2], s.native[3]],
            xyz_a: s.xyz_a,
            xyz_b: s.xyz_b,
            tangent_xyz: t,
            gap_mm: s.gap,
            gauge_determinant: det,
        })
    }
}

/// Trace an admitted local branch from a nearby seed toward a target on
/// one chosen native parameter. Every successful sample is independently
/// evaluated on both original surfaces. The normalized predictor uses the
/// analytic four-parameter Jacobian; a damped Newton solve fixes the
/// selected coordinate, refusing ill-conditioned or out-of-domain steps.
/// ReachedTarget means the requested gauge interval was sampled, not
/// global branch uniqueness or a certified curve between samples.
/// No geometric mutation or trim reconstruction occurs.
pub fn trace_surface_pair(
    a: &Surface,
    b: &Surface,
    seed: [f64; 4],
    axis: TraceAxis,
    target: f64,
    options: TraceOptions,
) -> Result<SurfacePairTrace, Error> {
    if !options.max_step.is_finite()
        || !options.min_step.is_finite()
        || !options.tolerance_mm.is_finite()
        || !(0. < options.min_step
            && options.min_step <= options.max_step
            && options.max_step <= 0.25)
        || !(0. < options.tolerance_mm && options.tolerance_mm <= 1e-8)
        || !(2..=4096).contains(&options.max_samples)
        || !(1..=64).contains(&options.max_iterations)
        || !target.is_finite()
        || seed.iter().any(|x| !x.is_finite())
    {
        return Err(Error::InvalidInput);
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
    if seed
        .iter()
        .zip(pair.domains)
        .any(|(&x, [lo, hi])| !(lo..=hi).contains(&x))
        || !(pair.domains[fixed][0]..=pair.domains[fixed][1]).contains(&target)
    {
        return Err(Error::InvalidInput);
    }
    let p = std::array::from_fn(|i| pair.fraction(i, seed[i]));
    let target_fraction = pair.fraction(fixed, target);
    if p[fixed] == target_fraction {
        return Err(Error::InvalidInput);
    }
    let direction = (target_fraction - p[fixed]).signum();
    let mut report = SurfacePairTrace {
        samples: vec![],
        status: TraceStatus::CorrectionFailed,
        max_gap_mm: 0.,
        correction_attempts: 1,
        last_attempted_parameter: seed[fixed],
    };
    let (mut state, det) = match pair.correct(p, options, 0.25) {
        Ok(x) => x,
        Err(e) => {
            report.status = e;
            return Ok(report);
        }
    };
    report.samples.push(
        pair.sample(&state, det, direction)
            .map_err(|_| Error::Singular)?,
    );
    report.max_gap_mm = state.gap;
    let mut step = options.max_step;
    loop {
        if state.p[fixed] == target_fraction {
            report.status = TraceStatus::ReachedTarget;
            return Ok(report);
        }
        if report.samples.len() >= options.max_samples
            || report.correction_attempts >= options.max_samples * 16
        {
            report.status = TraceStatus::BudgetExhausted;
            return Ok(report);
        }
        let distance = (target_fraction - state.p[fixed]).abs();
        // Land on the exact target when the remaining normalized step is
        // equal within floating roundoff. Otherwise repeated decimal
        // steps can leave a nonrepresentably short terminal pcurve span.
        let mut attempt = if distance - step <= 64. * f64::EPSILON * step.max(distance) {
            distance
        } else {
            step
        };
        let (slopes, _) = match pair.solve(&state, scale(state.columns[fixed], -1.)) {
            Ok(x) => x,
            Err(e) => {
                report.status = e;
                return Ok(report);
            }
        };
        let (next, det) = loop {
            let desired = if attempt == distance {
                target_fraction
            } else {
                state.p[fixed] + direction * attempt
            };
            report.last_attempted_parameter = if desired == target_fraction {
                target
            } else {
                pair.native(fixed, desired)
            };
            if desired == state.p[fixed] {
                report.status = TraceStatus::CorrectionFailed;
                return Ok(report);
            }
            let mut guess = state.p;
            guess[fixed] = desired;
            for (k, &i) in pair.free.iter().enumerate() {
                guess[i] += slopes[k] * (desired - state.p[fixed]);
            }
            report.correction_attempts += 1;
            match pair.correct(guess, options, (attempt * 2.).clamp(1e-5, 0.15)) {
                Ok(x) => break x,
                Err(e) => {
                    if attempt <= options.min_step
                        || report.correction_attempts >= options.max_samples * 16
                    {
                        report.status = if report.correction_attempts >= options.max_samples * 16 {
                            TraceStatus::BudgetExhausted
                        } else {
                            e
                        };
                        return Ok(report);
                    }
                    attempt = (attempt * 0.5).max(options.min_step.min(distance));
                }
            }
        };
        report.max_gap_mm = report.max_gap_mm.max(next.gap);
        report.samples.push(
            pair.sample(&next, det, direction)
                .map_err(|_| Error::Singular)?,
        );
        state = next;
        step = (attempt * 1.5).min(options.max_step);
    }
}

mod seeds;
pub use seeds::{
    discover_surface_pair_seeds, IntersectionSeed, SeedSearchOptions, SeedSearchReport,
    SeedSearchStatus,
};

mod continuation;
use continuation::trace_regular_open_from_boundary;
pub use continuation::{
    discover_regular_open_surface_pair, trace_regular_closed_intersection,
    trace_regular_open_surface_pair, BoundarySide, LoopTraceOptions, LoopTraceReport,
    LoopTraceSample, LoopTraceStatus, OpenBoundaryContact, RegularOpenBranch, RegularOpenDiscovery,
    RegularOpenDiscoveryStatus, RegularOpenEndpoint, RegularOpenError, RegularOpenSeedAttempt,
    RegularOpenTraceOptions,
};

mod pcurves;
pub(crate) use pcurves::pullback;
pub use pcurves::{
    construct_paired_closed_pcurves, validate_paired_pcurves, PairedPcurveLoop,
    PairedPcurveSegment, PcurveError, PcurveEvidence, PcurveOptions,
};

mod partition;
pub use partition::{
    partition_surface_pair_by_pcurves, PairedPartitionError, PairedSurfacePartition,
    SurfaceLoopPartition,
};

mod open_pcurves;
pub use open_pcurves::{
    trace_open_intersection_pcurves, OpenIntersectionPcurves, OpenPcurveError, OpenPcurveOptions,
};

mod open_partition;
pub(crate) use open_partition::partition_open_pcurve_segments;
pub use open_partition::{
    partition_surface_pair_by_open_pcurves, OpenPartitionArcUse, OpenPartitionError,
    OpenPartitionSeamUse, OpenSurfacePartition, PairedOpenSurfacePartition,
};

mod knot_cells;
pub(crate) use knot_cells::unexplained_boxes;
pub use knot_cells::{
    native_knot_cells, screen_knot_cell_pairs, CellPairDisposition, CellPairRecord, CellPairScreen,
    CellPairScreenOptions, CellPairScreenState, KnotCellId, NativeKnotCell,
};

mod multicell;
pub use multicell::{
    discover_multicell_surface_pair, trace_multicell_surface_pair, CellPairCoverage, KnotEvent,
    KnotJoint, MulticellBranch, MulticellDiscovery, MulticellDiscoveryStatus, MulticellError,
    MulticellFailure, MulticellLeg, MulticellOptions,
};

mod cross_cell;
pub use cross_cell::{
    trace_cross_cell_intersection, CrossCellError, CrossCellEventEvidence, CrossCellIntersection,
    CrossCellLeg,
};

mod disconnected_graph;
pub use disconnected_graph::{
    discover_disconnected_quadratic_graph_branches, DisconnectedGraphBranch,
    DisconnectedGraphError, DisconnectedGraphIntersection,
};

mod curve_graph;
pub use curve_graph::{
    intersect_cubic_curve_quadratic_graph, CurveGraphError, CurveGraphEvent, CurveGraphEventKind,
    CurveGraphIntersection,
};

pub mod certified;
pub use certified::{
    intersect_surfaces_certified, intersect_surfaces_certified_with_mode,
    intersect_surfaces_stored_net_certified, intersect_trimmed_surfaces_certified,
    intersect_trimmed_surfaces_certified_with_mode,
    intersect_trimmed_surfaces_stored_net_certified, BranchEndpointRef, CertifiedBranchKind,
    CertifiedSsiBranch, CertifiedSsiError, CertifiedSsiMode, CertifiedSsiOptions,
    CertifiedSsiReport, ClassifiedSingularity, CompletenessStatus, SingularityKind,
    UnresolvedSsiBox, UnresolvedSsiReason,
};
