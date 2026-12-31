//! Certified discovery, singularity classification, and completeness proofs
//! for arbitrary non-coincident trimmed rational NURBS surface pairs.
//!
//! Combines:
//! - Direct original-support outward interval & Mean-Value separation bounds,
//! - Conservative outward-padded curved `FreeTrimRegion` exclusion,
//! - Unified transverse continuation across multi-span knots (open, multi-cell
//!   closed, and single-cell closed loops),
//! - Interval Implicit-Function Tube single-branch uniqueness certificates,
//! - 4D Morse/Krawczyk singularity discovery and classification (`IsolatedTangency`,
//!   `BranchPoint` with 4-leg continuation, and rank-1 `TangentialCurve` tracing),
//! - Honest typed unresolved box reporting for higher-order/coincident or
//!   budget-limited regions.
mod big_float;
mod exact_rat;
mod interval;
mod singularity;
mod sub_ulp;

use crate::{
    cross,
    enclosure::RefinedCandidate,
    intersection::{
        construct_paired_closed_pcurves, native_knot_cells, trace_multicell_surface_pair,
        trace_regular_closed_intersection, validate_paired_pcurves, KnotCellId, KnotEvent,
        LoopTraceOptions, LoopTraceStatus, MulticellError, MulticellOptions, NativeKnotCell, Pair,
        PairedPcurveSegment, PcurveOptions, RegularOpenError, RegularOpenTraceOptions, TraceAxis,
        TraceOptions,
    },
    norm,
    nurbs::{Axis, Surface},
    trim::{clip_paired_branch, ClipError, FreeTrimRegion, OutlineContact, TrimLocation},
    Error, Point,
};
use exact_rat::segment_certified_exact_zero_tangential_q;
use interval::{
    active_span_indices, certified_box_separation, certified_ift_tube_explains_box,
    certified_trim_excludes,
};
use singularity::{
    branch_point_asymptotic_rays, certified_second_order_monge_separation,
    certified_tangential_tube_explains_box, certify_morse_stationary_box, micro_loop_seed_guesses,
    solve_tangential_stationary_point, trace_branch_point_ray, trace_certified_micro_ellipse,
    trace_tangential_curve_branch, MorseBoxCertificate, RawTracedSupportBranch,
};
use sub_ulp::{
    analyze_and_trace_sub_ulp_ridge_bf, box4_touches_branch_segments,
    certify_near_miss_ridge_strip_chart_bf, certify_twin_ridge_strip_chart_bf,
    precertified_ridge_chart_covers_box, ridge_precert_boxes,
    trace_and_certify_sub_ulp_micro_ellipse_bf, trace_and_certify_sub_ulp_saddle_bf,
    PreCertifiedMongeRidgeChart, SubUlpRidgeClassification,
};

/// Certified SSI algebraic resolution mode.
///
/// - [`CertifiedSsiMode::BaselineConservative`] (default for [`intersect_surfaces_certified`]
///   and [`intersect_trimmed_surfaces_certified`]): preserves the conservative `f64`-interval +
///   exact-`Q`-zero singularity baseline contract. Sub-ULP contacts whose `f64` Monge height
///   enclosure contains `0` without an exact rational zero root return
///   [`CompletenessStatus::IncompleteUnresolved`] with typed reasons (`0` false singularities,
///   `0` retired singularity cores).
/// - [`CertifiedSsiMode::StoredControlNet192`] (opt-in via
///   [`intersect_surfaces_stored_net_certified`],
///   [`intersect_trimmed_surfaces_stored_net_certified`], or `*_with_mode`): evaluates the
///   exact IEEE-754 `f64` stored rational control nets in 192-bit directed-rounded arithmetic
///   (`Bf` / `BfIv` / `Taylor8Bf`) to certify sub-ULP micro-ellipses, dual saddle hyperbolas,
///   twin-ridge branches, and sub-ULP near-miss separation while retaining typed refusals on
///   genuinely pinched, higher-order, or under-resolved boxes.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum CertifiedSsiMode {
    #[default]
    BaselineConservative,
    StoredControlNet192,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CertifiedSsiOptions {
    /// Whole-span Bernstein paired world lift gap bound target, in `(0, 0.01]` mm.
    pub curve_tolerance_mm: f64,
    /// Pointwise station residual target on original supports, in `(0, 1e-8]` mm.
    pub station_tolerance_mm: f64,
    /// Minimum acute normal crossing angle (deg) for transverse branch tracing.
    pub min_transverse_angle_deg: f64,
    /// Maximum normalized predictor step per knot cell, in `[min_step, 0.2]`.
    pub max_step: f64,
    pub min_step: f64,
    /// Maximum 4D interval branch-and-bound boxes evaluated across all cell pairs.
    pub box_budget: usize,
    /// Maximum 4D binary splits per knot-cell pair.
    pub max_box_depth: usize,
    /// Maximum knot-cell legs per multi-cell branch.
    pub max_legs: usize,
}

impl Default for CertifiedSsiOptions {
    fn default() -> Self {
        Self {
            curve_tolerance_mm: 1e-5,
            station_tolerance_mm: 1e-9,
            min_transverse_angle_deg: 0.1,
            max_step: 0.05,
            min_step: 1e-5,
            box_budget: 98_304,
            max_box_depth: 104,
            max_legs: 128,
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum CertifiedSsiError {
    InvalidOptions,
    UnsupportedDegree,
    TooManyCells,
    Geometry(Error),
    TrimClip { branch: usize, source: ClipError },
}

impl std::fmt::Display for CertifiedSsiError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "certified trimmed SSI: {self:?}")
    }
}

impl std::error::Error for CertifiedSsiError {}

impl From<Error> for CertifiedSsiError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CertifiedBranchKind {
    Transverse,
    Tangential,
    DiagnosticUncertified,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum BranchEndpointRef {
    /// Terminates on one or both face trim outlines.
    TrimOutline([Option<OutlineContact>; 2]),
    /// Terminates at an interior saddle `BranchPoint` singularity.
    BranchPoint { singularity_index: usize },
}

#[derive(Clone, Debug, PartialEq)]
pub struct CertifiedSsiBranch {
    pub kind: CertifiedBranchKind,
    pub closed: bool,
    pub segments: Vec<PairedPcurveSegment>,
    pub endpoints: Option<[BranchEndpointRef; 2]>,
    pub knot_events: Vec<KnotEvent>,
    pub cells: Vec<[KnotCellId; 2]>,
    pub max_lift_gap_bound_mm: f64,
    pub max_sample_gap_mm: f64,
    pub min_crossing_angle_deg: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub enum SingularityKind {
    /// Elliptic contact (`det(H_rel) > 0`): isolated point, 0 emanating 1D branches.
    IsolatedTangency,
    /// Hyperbolic saddle contact (`det(H_rel) < 0`): self-crossing branch point.
    BranchPoint {
        crossing_angle_deg: f64,
        tangents_xyz: [Point; 2],
        incident_branches: Vec<usize>,
    },
    /// Rank-1 tangential intersection curve (`det(H_rel) == 0`, `k_perp != 0`).
    TangentialCurve {
        branch_index: Option<usize>,
        max_transverse_curvature_per_mm: f64,
    },
}

#[derive(Clone, Debug, PartialEq)]
pub struct ClassifiedSingularity {
    pub kind: SingularityKind,
    pub uv: [f64; 4],
    pub xyz_a: Point,
    pub xyz_b: Point,
    pub gap_mm: f64,
    pub normal_angle_deg: f64,
    pub relative_curvatures_per_mm: [f64; 2],
    pub gaussian_relative_det_per_mm2: f64,
    pub core_box: RefinedCandidate,
    pub krawczyk_certified: bool,
    pub exact_zero_normal_gap: bool,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum UnresolvedSsiReason {
    BudgetExhausted,
    MaxDepthReached,
    HigherOrderOrCoincident { max_relative_curvature_per_mm: f64 },
    TrimBoundarySingularity,
    UncertifiedStationaryGap { approx_gap_mm: f64 },
    UncertifiedTangentialRidge { max_lift_gap_bound_mm: f64 },
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct UnresolvedSsiBox {
    pub cells: [KnotCellId; 2],
    pub candidate: RefinedCandidate,
    pub reason: UnresolvedSsiReason,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum CompletenessStatus {
    /// Every 4D domain box is `TrimExcluded` or `Separated` (`0 notin F(B)`).
    CertifiedNoIntersection {
        min_separation_lower_mm: Option<f64>,
    },
    /// One or more active transverse branches; every 4D box is `TrimExcluded`,
    /// `Separated`, or `ExplainedUnique` by the Interval Implicit-Function Tube.
    CertifiedTransverseComplete { max_parametric_tube_bound: f64 },
    /// Zero unresolved boxes; all non-singular boxes are certified and remaining
    /// boxes lie in classified, Krawczyk/Monge-verified singularity neighborhoods.
    CertifiedModuloClassifiedSingularities,
    /// One or more 4D boxes could not be certified; see `unresolved_boxes`.
    IncompleteUnresolved,
}

#[derive(Clone, Debug, PartialEq)]
pub struct CertifiedSsiReport {
    pub completeness: CompletenessStatus,
    pub branches: Vec<CertifiedSsiBranch>,
    pub singularities: Vec<ClassifiedSingularity>,
    pub unresolved_boxes: Vec<UnresolvedSsiBox>,
    pub total_cell_pairs: usize,
    pub checked_boxes: usize,
    pub separated_boxes: usize,
    pub trim_excluded_boxes: usize,
    pub explained_unique_boxes: usize,
    pub singularity_core_boxes: usize,
    pub max_lift_gap_bound_mm: f64,
}

const AXES: [TraceAxis; 4] = [TraceAxis::AU, TraceAxis::AV, TraceAxis::BU, TraceAxis::BV];

fn validate_options(o: CertifiedSsiOptions) -> Result<(), CertifiedSsiError> {
    if !o.curve_tolerance_mm.is_finite()
        || !(0.0 < o.curve_tolerance_mm && o.curve_tolerance_mm <= 0.01)
        || !o.station_tolerance_mm.is_finite()
        || !(0.0 < o.station_tolerance_mm && o.station_tolerance_mm <= 1e-8)
        || !o.min_transverse_angle_deg.is_finite()
        || !(0.001..=90.0).contains(&o.min_transverse_angle_deg)
        || !o.min_step.is_finite()
        || !o.max_step.is_finite()
        || !(0.0 < o.min_step && o.min_step <= o.max_step && o.max_step <= 0.2)
        || !(1..=262_144).contains(&o.box_budget)
        || !(1..=128).contains(&o.max_box_depth)
        || !(1..=2048).contains(&o.max_legs)
    {
        return Err(CertifiedSsiError::InvalidOptions);
    }
    Ok(())
}

fn characteristic_length(a: &Surface, b: &Surface) -> f64 {
    let mut mn = [f64::INFINITY; 3];
    let mut mx = [f64::NEG_INFINITY; 3];
    for p in a.poles().iter().chain(b.poles()) {
        for k in 0..3 {
            mn[k] = mn[k].min(p[k]);
            mx[k] = mx[k].max(p[k]);
        }
    }
    let diag = (mx[0] - mn[0]).hypot(mx[1] - mn[1]).hypot(mx[2] - mn[2]);
    if diag.is_finite() && diag > 1e-6 {
        diag
    } else {
        1.0
    }
}

fn normalized_dist4(p: [f64; 4], q: [f64; 4], domains: [[f64; 2]; 4]) -> f64 {
    (0..4)
        .map(|k| ((p[k] - q[k]) / (domains[k][1] - domains[k][0])).powi(2))
        .sum::<f64>()
        .sqrt()
}

fn distance_to_segments_norm(
    segments: &[PairedPcurveSegment],
    p: [f64; 4],
    domains: [[f64; 2]; 4],
) -> Result<f64, Error> {
    let mut best = f64::INFINITY;
    for s in segments {
        let [l, r] = s.a.axis().domain();
        let at = |t: f64| -> Result<f64, Error> {
            let ua = s.a.bezier_point(t)?;
            let ub = s.b.bezier_point(t)?;
            Ok(normalized_dist4([ua[0], ua[1], ub[0], ub[1]], p, domains))
        };
        let step = (r - l) / 8.0;
        let mut near = (f64::INFINITY, l);
        for k in 0..=8 {
            let t = if k == 8 { r } else { l + step * k as f64 };
            let d = at(t)?;
            if d < near.0 {
                near = (d, t);
            }
        }
        if near.0 < best + 0.05 {
            let (mut x, mut y) = ((near.1 - step).max(l), (near.1 + step).min(r));
            for _ in 0..40 {
                let (m, n) = (x + (y - x) / 3.0, y - (y - x) / 3.0);
                if at(m)? <= at(n)? {
                    y = n;
                } else {
                    x = m;
                }
            }
            near.0 = near.0.min(at(0.5 * (x + y))?);
        }
        best = best.min(near.0);
    }
    Ok(best)
}

fn box4_contains(outer: [[f64; 2]; 4], inner: [[f64; 2]; 4]) -> bool {
    (0..4).all(|k| outer[k][0] <= inner[k][0] && inner[k][1] <= outer[k][1])
}

fn box4_contains_point(b: [[f64; 2]; 4], p: [f64; 4]) -> bool {
    (0..4).all(|k| b[k][0] <= p[k] && p[k] <= b[k][1])
}

fn split_4d_candidate(work: RefinedCandidate, scale: [f64; 4]) -> Option<[RefinedCandidate; 2]> {
    let ranges = [work.a_uv[0], work.a_uv[1], work.b_uv[0], work.b_uv[1]];
    let axis = (0..4).max_by(|&i, &j| {
        let w = |k: usize| (ranges[k][1] - ranges[k][0]) / scale[k];
        w(i).total_cmp(&w(j)).then_with(|| j.cmp(&i))
    })?;
    let [lo, hi] = ranges[axis];
    let mid = lo + 0.5 * (hi - lo);
    if mid <= lo || mid >= hi {
        return None;
    }
    let mut pair = [work; 2];
    for (k, w) in pair.iter_mut().enumerate() {
        w.depth += 1;
        let r = if axis < 2 {
            &mut w.a_uv[axis]
        } else {
            &mut w.b_uv[axis - 2]
        };
        r[1 - k] = mid;
    }
    Some(pair)
}

fn try_find_transverse_seed(
    ca: &Surface,
    cb: &Surface,
    box4: [[f64; 2]; 4],
    station_tol_mm: f64,
    min_angle_deg: f64,
) -> Option<([f64; 4], TraceAxis)> {
    let cell_doms = [
        ca.axes().0.domain(),
        ca.axes().1.domain(),
        cb.axes().0.domain(),
        cb.axes().1.domain(),
    ];
    let norm_rect: [[f64; 2]; 4] = std::array::from_fn(|i| {
        box4[i].map(|x| (x - cell_doms[i][0]) / (cell_doms[i][1] - cell_doms[i][0]))
    });
    let mid = norm_rect.map(|r| r[0] + 0.5 * (r[1] - r[0]));
    let widths = norm_rect.map(|r| r[1] - r[0]);
    let trust = widths.into_iter().fold(0.0_f64, f64::max).clamp(1e-5, 0.25);
    let topts = TraceOptions {
        tolerance_mm: station_tol_mm,
        ..TraceOptions::default()
    };
    for gauge in AXES {
        let fixed = gauge.index();
        let free_vec: Vec<usize> = (0..4).filter(|&i| i != fixed).collect();
        let pair = Pair {
            a: ca,
            b: cb,
            domains: cell_doms,
            fixed,
            free: [free_vec[0], free_vec[1], free_vec[2]],
        };
        for frac in [0.5, 0.25, 0.75] {
            let mut guess = mid;
            guess[fixed] = norm_rect[fixed][0] + widths[fixed] * frac;
            let Ok((s, _)) = pair.correct(guess, topts, trust) else {
                continue;
            };
            if s.p
                .iter()
                .zip(norm_rect)
                .any(|(&x, r)| x < r[0] - 1e-9 || x > r[1] + 1e-9)
            {
                continue;
            }
            // Enforce strict cell interior so owning knot cell is unambiguous.
            if s.p.iter().any(|&x| !(1e-11..=1.0 - 1e-11).contains(&x)) {
                continue;
            }
            let c0 = norm(s.columns[0]);
            let c1 = norm(s.columns[1]);
            let c2 = norm(s.columns[2]);
            let c3 = norm(s.columns[3]);
            if [c0, c1, c2, c3].iter().any(|&l| l <= 1e-15) {
                continue;
            }
            let na = cross(s.columns[0].map(|x| x / c0), s.columns[1].map(|x| x / c1));
            let nb = cross(s.columns[2].map(|x| x / c2), s.columns[3].map(|x| x / c3));
            let lna = norm(na);
            let lnb = norm(nb);
            if lna <= 1e-12 || lnb <= 1e-12 {
                continue;
            }
            let ua = na.map(|x| x / lna);
            let ub = nb.map(|x| x / lnb);
            let dot_ab = ua[0] * ub[0] + ua[1] * ub[1] + ua[2] * ub[2];
            let angle = norm(cross(ua, ub)).atan2(dot_ab.abs()).to_degrees();
            if angle.is_finite() && angle >= min_angle_deg {
                return Some((s.native, gauge));
            }
        }
    }
    None
}

/// Unified transverse branch tracer:
/// 1. Tries multi-cell continuation (`trace_multicell_surface_pair`) across all
///    interior knots (handling both open multi-cell branches and multi-cell loops).
/// 2. If the branch closes wholly inside its single owning knot-cell pair
///    (`RegularOpenError::ClosedOrRevisited`), automatically invokes
///    `trace_regular_closed_intersection` + `construct_paired_closed_pcurves`
///    and re-certifies every span on the full unmodified original supports!
#[allow(clippy::too_many_arguments)]
fn trace_transverse_support_branch(
    sa: &Surface,
    sb: &Surface,
    ca: &NativeKnotCell,
    cb: &NativeKnotCell,
    seed: [f64; 4],
    initial_gauge: TraceAxis,
    local_step: f64,
    options: CertifiedSsiOptions,
) -> Option<RawTracedSupportBranch> {
    let station_tol = options
        .station_tolerance_mm
        .min(options.curve_tolerance_mm * 0.125);
    let step = local_step.clamp(options.min_step, options.max_step);
    let mopts = MulticellOptions {
        trace: RegularOpenTraceOptions {
            trace: LoopTraceOptions {
                max_step: options.max_step,
                min_step: options.min_step,
                max_samples: 2048,
                max_iterations: 24,
                tolerance_mm: station_tol,
                min_crossing_angle_deg: options.min_transverse_angle_deg,
                reverse: false,
            },
            curves: PcurveOptions {
                tolerance_mm: options.curve_tolerance_mm,
                max_segments: 8192,
                max_subdivision_depth: 8,
            },
            resolve_coincident_sides: true,
            ..RegularOpenTraceOptions::default()
        },
        max_legs: options.max_legs,
        ..MulticellOptions::default()
    };

    match trace_multicell_surface_pair(sa, sb, seed, mopts) {
        Ok(mb) => {
            let min_ang = mb
                .legs
                .iter()
                .map(|l| l.min_station_crossing_angle_deg)
                .fold(f64::INFINITY, f64::min);
            let cells = mb.legs.iter().map(|l| l.cells).collect();
            Some(RawTracedSupportBranch {
                segments: mb.segments,
                closed: mb.closed,
                knot_events: mb.events,
                cells,
                min_crossing_angle_deg: min_ang,
                branch_point_ends: [None, None],
            })
        }
        Err(MulticellError::Leg {
            leg: 0,
            cells,
            source: RegularOpenError::ClosedOrRevisited { .. },
        }) => {
            // Single-cell closed loop inside `(ca, cb)`!
            for try_step in [
                (step * 1.5).min(0.2),
                step,
                (step * 0.5).max(options.min_step),
                (step * 0.25).max(options.min_step),
            ] {
                let lopts = LoopTraceOptions {
                    max_step: try_step,
                    min_step: options.min_step,
                    max_samples: 4096,
                    max_iterations: 24,
                    tolerance_mm: station_tol,
                    min_crossing_angle_deg: options.min_transverse_angle_deg,
                    reverse: false,
                };
                let Ok(loop_rep) = trace_regular_closed_intersection(
                    &ca.surface,
                    &cb.surface,
                    seed,
                    initial_gauge,
                    lopts,
                ) else {
                    continue;
                };
                if loop_rep.status != LoopTraceStatus::Closed {
                    continue;
                }
                let popts = PcurveOptions {
                    tolerance_mm: options.curve_tolerance_mm * 0.9,
                    max_segments: 256,
                    max_subdivision_depth: 8,
                };
                let Ok(pcurve_loop) =
                    construct_paired_closed_pcurves(&ca.surface, &cb.surface, &loop_rep, popts)
                else {
                    continue;
                };
                // Re-certify every segment on the full unmodified original supports `(sa, sb)`!
                let mut re_certified = Vec::with_capacity(pcurve_loop.segments.len());
                let mut ok = true;
                for seg in pcurve_loop.segments {
                    match validate_paired_pcurves(
                        sa,
                        sb,
                        &seg.a,
                        &seg.b,
                        options.curve_tolerance_mm,
                    ) {
                        Ok(evidence) => re_certified.push(PairedPcurveSegment {
                            a: seg.a,
                            b: seg.b,
                            evidence,
                        }),
                        Err(_) => {
                            ok = false;
                            break;
                        }
                    }
                }
                if !ok || re_certified.is_empty() || re_certified.len() > 256 {
                    continue;
                }
                // Measure min crossing angle across stations:
                let mut min_ang = 90.0_f64;
                for st in &loop_rep.samples {
                    let p = [
                        st.sample.a_uv[0],
                        st.sample.a_uv[1],
                        st.sample.b_uv[0],
                        st.sample.b_uv[1],
                    ];
                    if let (Ok(ja), Ok(jb)) =
                        (sa.jet_ordered(p[0], p[1], 1), sb.jet_ordered(p[2], p[3], 1))
                    {
                        let na = cross(ja[1][0], ja[0][1]);
                        let nb = cross(jb[1][0], jb[0][1]);
                        let (la, lb) = (norm(na), norm(nb));
                        if la > 1e-12 && lb > 1e-12 {
                            let ua = na.map(|x| x / la);
                            let ub = nb.map(|x| x / lb);
                            let d = ua[0] * ub[0] + ua[1] * ub[1] + ua[2] * ub[2];
                            min_ang = min_ang.min(norm(cross(ua, ub)).atan2(d.abs()).to_degrees());
                        }
                    }
                }
                return Some(RawTracedSupportBranch {
                    segments: re_certified,
                    closed: true,
                    knot_events: Vec::new(),
                    cells: vec![cells],
                    min_crossing_angle_deg: min_ang,
                    branch_point_ends: [None, None],
                });
            }
            None
        }
        Err(_) => None,
    }
}

struct PendingSingularity {
    kind: PendingSingularityKind,
    uv: [f64; 4],
    xyz_a: Point,
    xyz_b: Point,
    gap_mm: f64,
    normal_angle_deg: f64,
    relative_curvatures_per_mm: [f64; 2],
    gaussian_relative_det_per_mm2: f64,
    core_box: RefinedCandidate,
    krawczyk_certified: bool,
    exact_zero_normal_gap: bool,
}

enum PendingSingularityKind {
    IsolatedTangency,
    BranchPoint {
        crossing_angle_deg: f64,
        tangents_xyz: [Point; 2],
    },
    TangentialCurve {
        raw_tangential_index: usize,
        max_transverse_curvature_per_mm: f64,
    },
}

/// Certified intersection discovery, singularity classification, and completeness
/// verification on two untrimmed rational NURBS supports using the default
/// [`CertifiedSsiMode::BaselineConservative`] contract.
pub fn intersect_surfaces_certified(
    a: &Surface,
    b: &Surface,
    options: CertifiedSsiOptions,
) -> Result<CertifiedSsiReport, CertifiedSsiError> {
    intersect_surfaces_certified_with_mode(a, b, options, CertifiedSsiMode::BaselineConservative)
}

/// Opt-in 192-bit exact stored-control-net certified intersection discovery,
/// sub-ULP topology resolution, and completeness verification on two untrimmed
/// rational NURBS supports ([`CertifiedSsiMode::StoredControlNet192`]).
pub fn intersect_surfaces_stored_net_certified(
    a: &Surface,
    b: &Surface,
    options: CertifiedSsiOptions,
) -> Result<CertifiedSsiReport, CertifiedSsiError> {
    intersect_surfaces_certified_with_mode(a, b, options, CertifiedSsiMode::StoredControlNet192)
}

/// Mode-parameterized certified intersection discovery on two untrimmed rational
/// NURBS supports.
pub fn intersect_surfaces_certified_with_mode(
    a: &Surface,
    b: &Surface,
    options: CertifiedSsiOptions,
    mode: CertifiedSsiMode,
) -> Result<CertifiedSsiReport, CertifiedSsiError> {
    let ta = FreeTrimRegion::untrimmed(a.clone())?;
    let tb = FreeTrimRegion::untrimmed(b.clone())?;
    intersect_trimmed_surfaces_certified_with_mode(&ta, &tb, options, mode)
}

/// Certified intersection discovery, singularity classification, trimmed clipping,
/// and global 4D completeness verification on two `FreeTrimRegion` faces using the
/// default [`CertifiedSsiMode::BaselineConservative`] contract.
///
/// Original support surfaces and trim curves are preserved without mutation or refit.
pub fn intersect_trimmed_surfaces_certified(
    trim_a: &FreeTrimRegion,
    trim_b: &FreeTrimRegion,
    options: CertifiedSsiOptions,
) -> Result<CertifiedSsiReport, CertifiedSsiError> {
    intersect_trimmed_surfaces_certified_with_mode(
        trim_a,
        trim_b,
        options,
        CertifiedSsiMode::BaselineConservative,
    )
}

/// Opt-in 192-bit exact stored-control-net certified intersection discovery,
/// sub-ULP topology resolution, trimmed clipping, and global 4D completeness
/// verification on two `FreeTrimRegion` faces ([`CertifiedSsiMode::StoredControlNet192`]).
///
/// Original support surfaces and trim curves are preserved without mutation or refit.
pub fn intersect_trimmed_surfaces_stored_net_certified(
    trim_a: &FreeTrimRegion,
    trim_b: &FreeTrimRegion,
    options: CertifiedSsiOptions,
) -> Result<CertifiedSsiReport, CertifiedSsiError> {
    intersect_trimmed_surfaces_certified_with_mode(
        trim_a,
        trim_b,
        options,
        CertifiedSsiMode::StoredControlNet192,
    )
}

/// Mode-parameterized certified intersection discovery, singularity classification,
/// trimmed clipping, and global 4D completeness verification on two `FreeTrimRegion`
/// faces.
pub fn intersect_trimmed_surfaces_certified_with_mode(
    trim_a: &FreeTrimRegion,
    trim_b: &FreeTrimRegion,
    options: CertifiedSsiOptions,
    mode: CertifiedSsiMode,
) -> Result<CertifiedSsiReport, CertifiedSsiError> {
    validate_options(options)?;
    let allow_sub_ulp = matches!(mode, CertifiedSsiMode::StoredControlNet192);
    let sa = trim_a.surface();
    let sb = trim_b.surface();
    let axes = [sa.axes().0, sa.axes().1, sb.axes().0, sb.axes().1];
    if axes.iter().any(|ax| !(1..=6).contains(&ax.degree())) {
        return Err(CertifiedSsiError::UnsupportedDegree);
    }
    let a_cells = native_knot_cells(sa).map_err(|e| match e {
        Error::InvalidInput => CertifiedSsiError::TooManyCells,
        other => CertifiedSsiError::Geometry(other),
    })?;
    let b_cells = native_knot_cells(sb).map_err(|e| match e {
        Error::InvalidInput => CertifiedSsiError::TooManyCells,
        other => CertifiedSsiError::Geometry(other),
    })?;

    let u_spans_a = active_span_indices(sa.axes().0);
    let v_spans_a = active_span_indices(sa.axes().1);
    let u_spans_b = active_span_indices(sb.axes().0);
    let v_spans_b = active_span_indices(sb.axes().1);
    let full_domains = axes.map(Axis::domain);
    let char_len = characteristic_length(sa, sb);
    let station_tol = options
        .station_tolerance_mm
        .min(options.curve_tolerance_mm * 0.125);

    let total_cell_pairs = a_cells.len() * b_cells.len();
    let mut checked_boxes = 0usize;
    let mut separated_boxes = 0usize;
    let mut trim_excluded_boxes = 0usize;
    let mut explained_unique_boxes = 0usize;
    let mut singularity_core_boxes = 0usize;
    let mut min_sep_mm: Option<f64> = None;
    let mut max_tube_eta = 0.0_f64;

    let mut transverse_support_branches: Vec<RawTracedSupportBranch> = Vec::new();
    let mut tangential_support_branches: Vec<RawTracedSupportBranch> = Vec::new();
    let mut diagnostic_support_branches: Vec<RawTracedSupportBranch> = Vec::new();
    let mut near_miss_ridge_branches: Vec<RawTracedSupportBranch> = Vec::new();
    let mut twin_ridge_pairs: Vec<(usize, usize)> = Vec::new();
    let mut pending_singularities: Vec<PendingSingularity> = Vec::new();
    let mut cached_separated_morse_boxes: Vec<([[f64; 2]; 4], f64)> = Vec::new();
    let mut cached_explained_boxes: Vec<([[f64; 2]; 4], f64)> = Vec::new();
    let mut cached_nm_ridge_charts: Vec<PreCertifiedMongeRidgeChart> = Vec::new();
    let mut cached_twin_ridge_charts: Vec<PreCertifiedMongeRidgeChart> = Vec::new();
    let mut higher_order_witnesses: Vec<([f64; 4], f64)> = Vec::new();
    let mut uncertified_stationary_witnesses: Vec<([f64; 4], f64)> = Vec::new();
    let mut probed_stationary_centers: Vec<[f64; 4]> = Vec::new();
    let mut unresolved_boxes: Vec<UnresolvedSsiBox> = Vec::new();

    let is_known_point = |p: [f64; 4],
                          t_branches: &[RawTracedSupportBranch],
                          tan_branches: &[RawTracedSupportBranch],
                          diag_branches: &[RawTracedSupportBranch],
                          nm_ridges: &[RawTracedSupportBranch],
                          sings: &[PendingSingularity]|
     -> Result<bool, Error> {
        if sings
            .iter()
            .any(|s| normalized_dist4(s.uv, p, full_domains) <= 5e-5)
        {
            return Ok(true);
        }
        for br in t_branches
            .iter()
            .chain(tan_branches.iter())
            .chain(diag_branches.iter())
            .chain(nm_ridges.iter())
        {
            if distance_to_segments_norm(&br.segments, p, full_domains)? <= 5e-5 {
                return Ok(true);
            }
        }
        Ok(false)
    };

    #[allow(clippy::too_many_arguments)]
    let register_stationary_probe = |ca: &NativeKnotCell,
                                     cb: &NativeKnotCell,
                                     cell_bounds: [[f64; 2]; 4],
                                     guess: [f64; 4],
                                     ref_cand: RefinedCandidate,
                                     t_branches: &mut Vec<RawTracedSupportBranch>,
                                     tan_branches: &mut Vec<RawTracedSupportBranch>,
                                     diag_branches: &mut Vec<RawTracedSupportBranch>,
                                     nm_ridges: &mut Vec<RawTracedSupportBranch>,
                                     twin_pairs: &mut Vec<(usize, usize)>,
                                     sings: &mut Vec<PendingSingularity>,
                                     sep_morse: &mut Vec<([[f64; 2]; 4], f64)>,
                                     exp_boxes: &mut Vec<([[f64; 2]; 4], f64)>,
                                     nm_charts: &mut Vec<PreCertifiedMongeRidgeChart>,
                                     twin_charts: &mut Vec<PreCertifiedMongeRidgeChart>,
                                     ho_witnesses: &mut Vec<([f64; 4], f64)>,
                                     uncert_stat: &mut Vec<([f64; 4], f64)>,
                                     probed_centers: &mut Vec<[f64; 4]>|
     -> Result<(), CertifiedSsiError> {
        let Some((p_star, info)) =
            solve_tangential_stationary_point(sa, sb, cell_bounds, guess, char_len)
        else {
            return Ok(());
        };
        if probed_centers
            .iter()
            .any(|&q| normalized_dist4(q, p_star, full_domains) <= 5e-5)
        {
            return Ok(());
        }
        probed_centers.push(p_star);
        let cell_scale = cell_bounds.map(|r| r[1] - r[0]);
        let [k1, k2] = info.eigenvalues;
        let dim_min = k1.abs().min(k2.abs()) * char_len;
        let dim_max = k1.abs().max(k2.abs()) * char_len;

        if dim_max <= 1e-4 && info.gap_mm <= 1e-6 * char_len {
            if !ho_witnesses
                .iter()
                .any(|&(q, _)| normalized_dist4(q, p_star, full_domains) <= 5e-5)
            {
                ho_witnesses.push((p_star, k1.abs().max(k2.abs())));
            }
        } else if dim_max > 1e-3
            && dim_min <= 1e-4 * dim_max
            && info.gap_mm <= station_tol
            && info.normal_angle_deg <= 1e-4
        {
            if !is_known_point(
                p_star,
                t_branches,
                tan_branches,
                diag_branches,
                nm_ridges,
                sings,
            )? {
                if let Some((tan_br, max_kp)) = trace_tangential_curve_branch(
                    sa,
                    sb,
                    p_star,
                    &info,
                    char_len,
                    options.max_step,
                    options.min_step,
                    station_tol,
                    options.curve_tolerance_mm,
                    options.max_legs,
                ) {
                    // Verify whether EVERY segment of `tan_br` is proven identically zero
                    // world & normal gap in exact rational (`Q`) arithmetic:
                    let mut all_exact_zero = !tan_br.segments.is_empty();
                    for seg in &tan_br.segments {
                        let h = interval::exact_pole_4d_box(seg);
                        let mid_seg = h.map(|r| 0.5 * (r[0] + r[1]));
                        let owning = a_cells
                            .iter()
                            .find(|c| {
                                c.native_uv[0][0] <= mid_seg[0]
                                    && mid_seg[0] <= c.native_uv[0][1]
                                    && c.native_uv[1][0] <= mid_seg[1]
                                    && mid_seg[1] <= c.native_uv[1][1]
                            })
                            .zip(b_cells.iter().find(|c| {
                                c.native_uv[0][0] <= mid_seg[2]
                                    && mid_seg[2] <= c.native_uv[0][1]
                                    && c.native_uv[1][0] <= mid_seg[3]
                                    && mid_seg[3] <= c.native_uv[1][1]
                            }));
                        let Some((oca, ocb)) = owning else {
                            all_exact_zero = false;
                            break;
                        };
                        let osp_a = [u_spans_a[oca.id.u], v_spans_a[oca.id.v]];
                        let osp_b = [u_spans_b[ocb.id.u], v_spans_b[ocb.id.v]];
                        let o_bounds = [
                            oca.native_uv[0],
                            oca.native_uv[1],
                            ocb.native_uv[0],
                            ocb.native_uv[1],
                        ];
                        if !segment_certified_exact_zero_tangential_q(
                            sa, osp_a, sb, osp_b, o_bounds, seg,
                        )? {
                            all_exact_zero = false;
                            break;
                        }
                    }
                    if all_exact_zero {
                        let raw_idx = tan_branches.len();
                        tan_branches.push(tan_br);
                        sings.push(PendingSingularity {
                            kind: PendingSingularityKind::TangentialCurve {
                                raw_tangential_index: raw_idx,
                                max_transverse_curvature_per_mm: max_kp,
                            },
                            uv: p_star,
                            xyz_a: info.xyz_a,
                            xyz_b: info.xyz_b,
                            gap_mm: 0.0,
                            normal_angle_deg: info.normal_angle_deg,
                            relative_curvatures_per_mm: info.eigenvalues,
                            gaussian_relative_det_per_mm2: info.det,
                            core_box: ref_cand,
                            krawczyk_certified: true,
                            exact_zero_normal_gap: true,
                        });
                    } else if !allow_sub_ulp {
                        // Default `BaselineConservative` contract (`v2` parity):
                        // do not run 192-bit sub-ULP ridge resolution unless opted in.
                        diag_branches.push(tan_br);
                    } else {
                        // Opt-in `StoredControlNet192` mode: classify non-exact-zero sub-ULP ridge
                        // in 192-bit exact stored-control-net arithmetic into certified near-miss,
                        // twin transverse branches, or honest refusal!
                        match analyze_and_trace_sub_ulp_ridge_bf(
                            sa,
                            sb,
                            &u_spans_a,
                            &v_spans_a,
                            &u_spans_b,
                            &v_spans_b,
                            tan_br,
                            char_len,
                            options.curve_tolerance_mm,
                        )? {
                            SubUlpRidgeClassification::NearMissSameSign(nm_br) => {
                                let extra_x2 = 0.055 * char_len;
                                for &pair_id in &nm_br.cells {
                                    let Some((oca, ocb)) = a_cells
                                        .iter()
                                        .find(|c| c.id == pair_id[0])
                                        .zip(b_cells.iter().find(|c| c.id == pair_id[1]))
                                    else {
                                        continue;
                                    };
                                    let osp_a = [u_spans_a[oca.id.u], v_spans_a[oca.id.v]];
                                    let osp_b = [u_spans_b[ocb.id.u], v_spans_b[ocb.id.v]];
                                    let o_bounds = [
                                        oca.native_uv[0],
                                        oca.native_uv[1],
                                        ocb.native_uv[0],
                                        ocb.native_uv[1],
                                    ];
                                    for b4 in ridge_precert_boxes(
                                        &nm_br.segments,
                                        o_bounds,
                                        full_domains,
                                    )? {
                                        if certified_trim_excludes(trim_a, [b4[0], b4[1]])?
                                            || certified_trim_excludes(trim_b, [b4[2], b4[3]])?
                                        {
                                            continue;
                                        }
                                        let cand = RefinedCandidate {
                                            a_uv: [b4[0], b4[1]],
                                            b_uv: [b4[2], b4[3]],
                                            depth: 16,
                                        };
                                        if let Some(ch) = certify_near_miss_ridge_strip_chart_bf(
                                            sa, osp_a, sb, osp_b, pair_id, o_bounds, &cand, &nm_br,
                                            char_len, extra_x2,
                                        )? {
                                            sep_morse.push((b4, ch.metric_value));
                                            nm_charts.push(ch);
                                        }
                                    }
                                }
                                nm_ridges.push(nm_br);
                            }
                            SubUlpRidgeClassification::TwinTransverse([br_m, br_p]) => {
                                let extra_x2 = 0.055 * char_len;
                                for &pair_id in &br_m.cells {
                                    let Some((oca, ocb)) = a_cells
                                        .iter()
                                        .find(|c| c.id == pair_id[0])
                                        .zip(b_cells.iter().find(|c| c.id == pair_id[1]))
                                    else {
                                        continue;
                                    };
                                    let osp_a = [u_spans_a[oca.id.u], v_spans_a[oca.id.v]];
                                    let osp_b = [u_spans_b[ocb.id.u], v_spans_b[ocb.id.v]];
                                    let o_bounds = [
                                        oca.native_uv[0],
                                        oca.native_uv[1],
                                        ocb.native_uv[0],
                                        ocb.native_uv[1],
                                    ];
                                    for b4 in
                                        ridge_precert_boxes(&br_m.segments, o_bounds, full_domains)?
                                    {
                                        if certified_trim_excludes(trim_a, [b4[0], b4[1]])?
                                            || certified_trim_excludes(trim_b, [b4[2], b4[3]])?
                                        {
                                            continue;
                                        }
                                        let cand = RefinedCandidate {
                                            a_uv: [b4[0], b4[1]],
                                            b_uv: [b4[2], b4[3]],
                                            depth: 16,
                                        };
                                        if let Some(ch) = certify_twin_ridge_strip_chart_bf(
                                            sa, osp_a, sb, osp_b, pair_id, o_bounds, &cand, &br_m,
                                            &br_p, extra_x2,
                                        )? {
                                            exp_boxes.push((b4, ch.metric_value));
                                            twin_charts.push(ch);
                                        }
                                    }
                                }
                                let idx_m = t_branches.len();
                                t_branches.push(br_m);
                                t_branches.push(br_p);
                                twin_pairs.push((idx_m, idx_m + 1));
                            }
                            SubUlpRidgeClassification::PinchedOrUnresolvable(diag_br) => {
                                diag_branches.push(diag_br);
                            }
                        }
                    }
                }
            }
        } else if k1 * k2 > 0.0 && dim_min > 1e-4 {
            let mut handled = sings
                .iter()
                .any(|s| normalized_dist4(s.uv, p_star, full_domains) <= 5e-5)
                || sep_morse
                    .iter()
                    .any(|&(b, _)| box4_contains_point(b, p_star))
                || exp_boxes
                    .iter()
                    .any(|&(b, _)| box4_contains_point(b, p_star));

            if !handled {
                for &r_frac in &[
                    0.20, 0.12, 0.06, 0.03, 0.015, 0.008, 0.004, 0.002, 0.001, 2e-4, 5e-5,
                ] {
                    let cand_box: [[f64; 2]; 4] = std::array::from_fn(|k| {
                        let hw = r_frac * cell_scale[k];
                        [
                            (p_star[k] - hw).max(cell_bounds[k][0]),
                            (p_star[k] + hw).min(cell_bounds[k][1]),
                        ]
                    });
                    let Some(cert) = certify_morse_stationary_box(
                        sa,
                        sb,
                        cell_bounds,
                        cand_box,
                        p_star,
                        &info,
                        char_len,
                        allow_sub_ulp,
                    )?
                    else {
                        continue;
                    };
                    match cert {
                        MorseBoxCertificate::NearMissSeparated { gap_lower_mm } => {
                            sep_morse.push((cand_box, gap_lower_mm));
                            handled = true;
                            break;
                        }
                        MorseBoxCertificate::IsolatedTangency => {
                            sings.push(PendingSingularity {
                                kind: PendingSingularityKind::IsolatedTangency,
                                uv: p_star,
                                xyz_a: info.xyz_a,
                                xyz_b: info.xyz_b,
                                gap_mm: 0.0,
                                normal_angle_deg: info.normal_angle_deg,
                                relative_curvatures_per_mm: info.eigenvalues,
                                gaussian_relative_det_per_mm2: info.det,
                                core_box: RefinedCandidate {
                                    a_uv: [cand_box[0], cand_box[1]],
                                    b_uv: [cand_box[2], cand_box[3]],
                                    depth: ref_cand.depth,
                                },
                                krawczyk_certified: true,
                                exact_zero_normal_gap: true,
                            });
                            handled = true;
                            break;
                        }
                        MorseBoxCertificate::PenetrationMicroLoop => {
                            if let Some(micro_br) = trace_certified_micro_ellipse(
                                sa,
                                sb,
                                [ca.id, cb.id],
                                cell_bounds,
                                p_star,
                                &info,
                                station_tol,
                                options.curve_tolerance_mm,
                            ) {
                                let p_on_loop = [
                                    micro_br.segments[0].a.poles()[0][0],
                                    micro_br.segments[0].a.poles()[0][1],
                                    micro_br.segments[0].b.poles()[0][0],
                                    micro_br.segments[0].b.poles()[0][1],
                                ];
                                if !is_known_point(
                                    p_on_loop,
                                    t_branches,
                                    tan_branches,
                                    diag_branches,
                                    nm_ridges,
                                    sings,
                                )? {
                                    t_branches.push(micro_br);
                                }
                                handled = true;
                            }
                            break;
                        }
                        MorseBoxCertificate::SubUlpPenetrationMicroLoop {
                            p_star_bf,
                            signed_height_bf,
                        } => {
                            if let Some((micro_br, bowl_box, eta)) =
                                trace_and_certify_sub_ulp_micro_ellipse_bf(
                                    sa,
                                    sb,
                                    [ca.id, cb.id],
                                    cell_bounds,
                                    p_star_bf,
                                    signed_height_bf,
                                    &info,
                                    char_len,
                                    options.curve_tolerance_mm,
                                )?
                            {
                                let p_on_loop = [
                                    micro_br.segments[0].a.poles()[0][0],
                                    micro_br.segments[0].a.poles()[0][1],
                                    micro_br.segments[0].b.poles()[0][0],
                                    micro_br.segments[0].b.poles()[0][1],
                                ];
                                if !is_known_point(
                                    p_on_loop,
                                    t_branches,
                                    tan_branches,
                                    diag_branches,
                                    nm_ridges,
                                    sings,
                                )? {
                                    t_branches.push(micro_br);
                                }
                                exp_boxes.push((bowl_box, eta));
                                handled = true;
                            }
                            break;
                        }
                        MorseBoxCertificate::BranchPoint
                        | MorseBoxCertificate::SubUlpSaddleHyperbolas { .. } => {}
                    }
                }
            }

            // Fallback seeding for larger penetration bowls (`signed_normal_gap * k1 < 0`)
            // whose 1.8x radius crosses or approaches a knot boundary:
            if !handled && info.signed_normal_gap_mm * k1 < 0.0 && info.gap_mm > 1e-12 {
                if let Some(micro_br) = trace_certified_micro_ellipse(
                    sa,
                    sb,
                    [ca.id, cb.id],
                    cell_bounds,
                    p_star,
                    &info,
                    station_tol,
                    options.curve_tolerance_mm,
                ) {
                    let p_on_loop = [
                        micro_br.segments[0].a.poles()[0][0],
                        micro_br.segments[0].a.poles()[0][1],
                        micro_br.segments[0].b.poles()[0][0],
                        micro_br.segments[0].b.poles()[0][1],
                    ];
                    if !is_known_point(
                        p_on_loop,
                        t_branches,
                        tan_branches,
                        diag_branches,
                        nm_ridges,
                        sings,
                    )? {
                        t_branches.push(micro_br);
                    }
                    handled = true;
                }
                if !handled {
                    let seeds = micro_loop_seed_guesses(p_star, &info, cell_bounds);
                    for seed_guess in seeds {
                        let tiny_box: [[f64; 2]; 4] = std::array::from_fn(|k| {
                            let d = (seed_guess[k] - p_star[k]).abs().max(1e-6 * cell_scale[k]);
                            [
                                (seed_guess[k] - 0.5 * d).max(cell_bounds[k][0]),
                                (seed_guess[k] + 0.5 * d).min(cell_bounds[k][1]),
                            ]
                        });
                        if let Some((sp, gauge)) = try_find_transverse_seed(
                            &ca.surface,
                            &cb.surface,
                            tiny_box,
                            station_tol,
                            options.min_transverse_angle_deg,
                        ) {
                            if !is_known_point(
                                sp,
                                t_branches,
                                tan_branches,
                                diag_branches,
                                nm_ridges,
                                sings,
                            )? {
                                let r_norm = normalized_dist4(sp, p_star, full_domains);
                                let loop_step =
                                    (0.25 * r_norm).clamp(options.min_step, options.max_step);
                                if let Some(new_br) = trace_transverse_support_branch(
                                    sa, sb, ca, cb, sp, gauge, loop_step, options,
                                ) {
                                    t_branches.push(new_br);
                                    handled = true;
                                    break;
                                }
                            }
                        }
                    }
                }
            }

            if !handled
                && info.gap_mm <= 1e-9
                && !uncert_stat
                    .iter()
                    .any(|&(q, _)| normalized_dist4(q, p_star, full_domains) <= 5e-5)
            {
                uncert_stat.push((p_star, info.gap_mm));
            }
        } else if k1 < 0.0
            && k2 > 0.0
            && dim_min > 1e-4
            && !sings
                .iter()
                .any(|s| normalized_dist4(s.uv, p_star, full_domains) <= 5e-5)
            && !exp_boxes
                .iter()
                .any(|&(b, _)| box4_contains_point(b, p_star))
        {
            let mut core = None;
            let mut sub_ulp_saddle = None;
            if info.gap_mm <= station_tol {
                for &r_frac in &[
                    0.20, 0.12, 0.06, 0.03, 0.015, 0.008, 0.004, 0.002, 0.001, 4e-4, 1e-4,
                ] {
                    let cand_box: [[f64; 2]; 4] = std::array::from_fn(|k| {
                        let hw = r_frac * cell_scale[k];
                        [
                            (p_star[k] - hw).max(cell_bounds[k][0]),
                            (p_star[k] + hw).min(cell_bounds[k][1]),
                        ]
                    });
                    match certify_morse_stationary_box(
                        sa,
                        sb,
                        cell_bounds,
                        cand_box,
                        p_star,
                        &info,
                        char_len,
                        allow_sub_ulp,
                    )? {
                        Some(MorseBoxCertificate::BranchPoint) => {
                            core = Some(cand_box);
                            break;
                        }
                        Some(MorseBoxCertificate::SubUlpSaddleHyperbolas {
                            p_star_bf,
                            signed_height_bf,
                        }) => {
                            sub_ulp_saddle = Some((p_star_bf, signed_height_bf));
                            break;
                        }
                        _ => {}
                    }
                }
            }
            let mut handled = false;
            if let (Some(cand_box), Some((tangents_xyz, rays, ang))) =
                (core, branch_point_asymptotic_rays(&info, full_domains))
            {
                let sing_idx = sings.len();
                let mut traced_rays = Vec::with_capacity(4);
                for ray in rays {
                    if let Some(ray_br) = trace_branch_point_ray(
                        sa,
                        sb,
                        sing_idx,
                        p_star,
                        ray,
                        options.max_step,
                        options.min_step,
                        station_tol,
                        options.curve_tolerance_mm,
                        options.max_legs,
                    ) {
                        traced_rays.push(ray_br);
                    }
                }
                if traced_rays.len() == 4 {
                    sings.push(PendingSingularity {
                        kind: PendingSingularityKind::BranchPoint {
                            crossing_angle_deg: ang,
                            tangents_xyz,
                        },
                        uv: p_star,
                        xyz_a: info.xyz_a,
                        xyz_b: info.xyz_b,
                        gap_mm: 0.0,
                        normal_angle_deg: info.normal_angle_deg,
                        relative_curvatures_per_mm: info.eigenvalues,
                        gaussian_relative_det_per_mm2: info.det,
                        core_box: RefinedCandidate {
                            a_uv: [cand_box[0], cand_box[1]],
                            b_uv: [cand_box[2], cand_box[3]],
                            depth: ref_cand.depth,
                        },
                        krawczyk_certified: true,
                        exact_zero_normal_gap: true,
                    });
                    t_branches.extend(traced_rays);
                    handled = true;
                }
            }

            if !handled {
                if let Some((p_star_bf, signed_height_bf)) = sub_ulp_saddle {
                    if !is_known_point(
                        p_star,
                        t_branches,
                        tan_branches,
                        diag_branches,
                        nm_ridges,
                        sings,
                    )? {
                        if let Some(([br_m, br_p], neck_box, eta)) =
                            trace_and_certify_sub_ulp_saddle_bf(
                                sa,
                                sb,
                                [ca.id, cb.id],
                                cell_bounds,
                                &u_spans_a,
                                &v_spans_a,
                                &u_spans_b,
                                &v_spans_b,
                                p_star_bf,
                                signed_height_bf,
                                &info,
                                char_len,
                                options.max_step,
                                options.min_step,
                                options.curve_tolerance_mm,
                                options.max_legs,
                            )?
                        {
                            t_branches.push(br_m);
                            t_branches.push(br_p);
                            exp_boxes.push((neck_box, eta));
                            handled = true;
                        }
                    } else {
                        handled = true;
                    }
                }
            }

            // When saddle gap is non-zero (`!exact_zero_root`), the true level set is two
            // disjoint smooth hyperbolas: seed both hyperbola vertices if transverse!
            if !handled && info.gap_mm > 1e-11 && info.gap_mm <= 1e-2 * char_len {
                let dn = info.signed_normal_gap_mm;
                let (eig_idx, k_act) = if -2.0 * dn / k1 > 0.0 {
                    (0usize, k1)
                } else {
                    (1usize, k2)
                };
                let r = (-2.0 * dn / k_act).sqrt();
                if r.is_finite() && r > 0.0 {
                    let w = info.eigenvectors_2d[eig_idx];
                    for sign in [-1.0, 1.0] {
                        let dx = [sign * r * w[0], sign * r * w[1]];
                        let cand = [
                            p_star[0] + info.ja_inv[0][0] * dx[0] + info.ja_inv[0][1] * dx[1],
                            p_star[1] + info.ja_inv[1][0] * dx[0] + info.ja_inv[1][1] * dx[1],
                            p_star[2] + info.jb_inv[0][0] * dx[0] + info.jb_inv[0][1] * dx[1],
                            p_star[3] + info.jb_inv[1][0] * dx[0] + info.jb_inv[1][1] * dx[1],
                        ];
                        if (0..4).all(|k| {
                            cand[k].is_finite()
                                && cell_bounds[k][0] < cand[k]
                                && cand[k] < cell_bounds[k][1]
                        }) {
                            let tiny_box: [[f64; 2]; 4] = std::array::from_fn(|k| {
                                let d = (cand[k] - p_star[k]).abs().max(1e-6 * cell_scale[k]);
                                [
                                    (cand[k] - 0.5 * d).max(cell_bounds[k][0]),
                                    (cand[k] + 0.5 * d).min(cell_bounds[k][1]),
                                ]
                            });
                            if let Some((sp, gauge)) = try_find_transverse_seed(
                                &ca.surface,
                                &cb.surface,
                                tiny_box,
                                station_tol,
                                options.min_transverse_angle_deg,
                            ) {
                                if !is_known_point(
                                    sp,
                                    t_branches,
                                    tan_branches,
                                    diag_branches,
                                    nm_ridges,
                                    sings,
                                )? {
                                    if let Some(new_br) = trace_transverse_support_branch(
                                        sa,
                                        sb,
                                        ca,
                                        cb,
                                        sp,
                                        gauge,
                                        options.max_step,
                                        options,
                                    ) {
                                        t_branches.push(new_br);
                                        handled = true;
                                    }
                                }
                            }
                        }
                    }
                }
            }

            if !handled
                && info.gap_mm <= 1e-9
                && !uncert_stat
                    .iter()
                    .any(|&(q, _)| normalized_dist4(q, p_star, full_domains) <= 5e-5)
            {
                uncert_stat.push((p_star, info.gap_mm));
            }
        }
        Ok(())
    };

    // Phase 1: Global stationary & singularity pre-pass across all non-separated cell pairs:
    for ca in &a_cells {
        for cb in &b_cells {
            if certified_trim_excludes(trim_a, ca.native_uv)?
                || certified_trim_excludes(trim_b, cb.native_uv)?
            {
                continue;
            }
            let span_a = [u_spans_a[ca.id.u], v_spans_a[ca.id.v]];
            let span_b = [u_spans_b[cb.id.u], v_spans_b[cb.id.v]];
            if certified_box_separation(sa, span_a, ca.native_uv, sb, span_b, cb.native_uv)?
                .is_some()
            {
                continue;
            }
            let cell_bounds = [
                ca.native_uv[0],
                ca.native_uv[1],
                cb.native_uv[0],
                cb.native_uv[1],
            ];
            let root_cand = RefinedCandidate {
                a_uv: ca.native_uv,
                b_uv: cb.native_uv,
                depth: 0,
            };
            for frac in [
                [0.5, 0.5, 0.5, 0.5],
                [0.3, 0.3, 0.3, 0.3],
                [0.7, 0.3, 0.7, 0.3],
                [0.3, 0.7, 0.3, 0.7],
                [0.7, 0.7, 0.7, 0.7],
            ] {
                let guess = std::array::from_fn(|k| {
                    cell_bounds[k][0] + frac[k] * (cell_bounds[k][1] - cell_bounds[k][0])
                });
                register_stationary_probe(
                    ca,
                    cb,
                    cell_bounds,
                    guess,
                    root_cand,
                    &mut transverse_support_branches,
                    &mut tangential_support_branches,
                    &mut diagnostic_support_branches,
                    &mut near_miss_ridge_branches,
                    &mut twin_ridge_pairs,
                    &mut pending_singularities,
                    &mut cached_separated_morse_boxes,
                    &mut cached_explained_boxes,
                    &mut cached_nm_ridge_charts,
                    &mut cached_twin_ridge_charts,
                    &mut higher_order_witnesses,
                    &mut uncertified_stationary_witnesses,
                    &mut probed_stationary_centers,
                )?;
            }
        }
    }

    // Phase 2 & 3: Global 4D breadth-first branch-and-bound completeness & discovery:
    let mut queue: std::collections::VecDeque<(usize, usize, RefinedCandidate)> =
        std::collections::VecDeque::with_capacity(total_cell_pairs);
    for (ia, ca) in a_cells.iter().enumerate() {
        for (ib, cb) in b_cells.iter().enumerate() {
            queue.push_back((
                ia,
                ib,
                RefinedCandidate {
                    a_uv: ca.native_uv,
                    b_uv: cb.native_uv,
                    depth: 0,
                },
            ));
        }
    }

    while let Some((ia, ib, work)) = queue.pop_front() {
        let ca = &a_cells[ia];
        let cb = &b_cells[ib];
        let pair_id = [ca.id, cb.id];
        if checked_boxes >= options.box_budget {
            unresolved_boxes.push(UnresolvedSsiBox {
                cells: pair_id,
                candidate: work,
                reason: UnresolvedSsiReason::BudgetExhausted,
            });
            for (ra, rb, rw) in queue {
                unresolved_boxes.push(UnresolvedSsiBox {
                    cells: [a_cells[ra].id, b_cells[rb].id],
                    candidate: rw,
                    reason: UnresolvedSsiReason::BudgetExhausted,
                });
            }
            break;
        }
        checked_boxes += 1;

        // 1. Certified outward-interval curved-trim exclusion:
        if certified_trim_excludes(trim_a, work.a_uv)?
            || certified_trim_excludes(trim_b, work.b_uv)?
        {
            trim_excluded_boxes += 1;
            continue;
        }

        let span_a = [u_spans_a[ca.id.u], v_spans_a[ca.id.v]];
        let span_b = [u_spans_b[cb.id.u], v_spans_b[cb.id.v]];
        let cell_bounds = [
            ca.native_uv[0],
            ca.native_uv[1],
            cb.native_uv[0],
            cb.native_uv[1],
        ];
        let work_box = [work.a_uv[0], work.a_uv[1], work.b_uv[0], work.b_uv[1]];

        // 2. Certified real-arithmetic separation (cached Morse/ridge, 1st-order MVT, 2nd-order Monge, or 192-bit ridge):
        if let Some(&(_, gap)) = cached_separated_morse_boxes
            .iter()
            .find(|&&(b, _)| box4_contains(b, work_box))
        {
            separated_boxes += 1;
            min_sep_mm = Some(min_sep_mm.map_or(gap, |m| m.min(gap)));
            continue;
        }
        if work.depth >= 12 && !cached_nm_ridge_charts.is_empty() {
            if let Some(gap) = precertified_ridge_chart_covers_box(
                sa,
                sb,
                pair_id,
                &work,
                &cached_nm_ridge_charts,
                true,
            )? {
                separated_boxes += 1;
                min_sep_mm = Some(min_sep_mm.map_or(gap, |m| m.min(gap)));
                continue;
            }
        }
        if let Some(gap) = certified_box_separation(sa, span_a, work.a_uv, sb, span_b, work.b_uv)? {
            separated_boxes += 1;
            min_sep_mm = Some(min_sep_mm.map_or(gap, |m| m.min(gap)));
            continue;
        }
        if work.depth >= 12 {
            let ca_mid = work.a_uv.map(|r| r[0] + 0.5 * (r[1] - r[0]));
            let cb_mid = work.b_uv.map(|r| r[0] + 0.5 * (r[1] - r[0]));
            let near_tangential = if let (Ok(ja_m), Ok(jb_m)) = (
                sa.jet_ordered(ca_mid[0], ca_mid[1], 1),
                sb.jet_ordered(cb_mid[0], cb_mid[1], 1),
            ) {
                let na_m = cross(ja_m[1][0], ja_m[0][1]);
                let nb_m = cross(jb_m[1][0], jb_m[0][1]);
                let denom = norm(na_m) * norm(nb_m);
                denom > 1e-18 && norm(cross(na_m, nb_m)) <= 0.15 * denom
            } else {
                false
            };
            if near_tangential {
                if let Some(gap) = certified_second_order_monge_separation(
                    sa,
                    span_a,
                    work.a_uv,
                    sb,
                    span_b,
                    work.b_uv,
                    cell_bounds,
                )? {
                    separated_boxes += 1;
                    min_sep_mm = Some(min_sep_mm.map_or(gap, |m| m.min(gap)));
                    continue;
                }
                if allow_sub_ulp && work.depth >= 24 {
                    let mut nm_sep = None;
                    for nm_br in &near_miss_ridge_branches {
                        if !nm_br.cells.contains(&pair_id)
                            || !box4_touches_branch_segments(
                                work_box,
                                &nm_br.segments,
                                full_domains,
                            )
                        {
                            continue;
                        }
                        let ch_opt = match certify_near_miss_ridge_strip_chart_bf(
                            sa,
                            span_a,
                            sb,
                            span_b,
                            pair_id,
                            cell_bounds,
                            &work,
                            nm_br,
                            char_len,
                            0.02 * char_len,
                        )? {
                            Some(ch) => Some(ch),
                            None => certify_near_miss_ridge_strip_chart_bf(
                                sa,
                                span_a,
                                sb,
                                span_b,
                                pair_id,
                                cell_bounds,
                                &work,
                                nm_br,
                                char_len,
                                0.0,
                            )?,
                        };
                        if let Some(ch) = ch_opt {
                            nm_sep = Some(ch.metric_value);
                            cached_nm_ridge_charts.push(ch);
                            break;
                        }
                    }
                    if let Some(gap) = nm_sep {
                        separated_boxes += 1;
                        min_sep_mm = Some(min_sep_mm.map_or(gap, |m| m.min(gap)));
                        continue;
                    }
                }
            }
        }

        // 3. Certified exact-zero singularity core containment:
        if pending_singularities.iter().any(|s| {
            s.krawczyk_certified
                && s.exact_zero_normal_gap
                && !matches!(s.kind, PendingSingularityKind::TangentialCurve { .. })
                && box4_contains(
                    [
                        s.core_box.a_uv[0],
                        s.core_box.a_uv[1],
                        s.core_box.b_uv[0],
                        s.core_box.b_uv[1],
                    ],
                    work_box,
                )
        }) {
            singularity_core_boxes += 1;
            continue;
        }

        // 4. Certified Transverse Branch Completeness (cached 192-bit bowl/neck/ridge, 3D Krawczyk Tube, or 192-bit Twin-Ridge Strip):
        if let Some(&(_, eta)) = cached_explained_boxes
            .iter()
            .find(|&&(b, _)| box4_contains(b, work_box))
        {
            explained_unique_boxes += 1;
            max_tube_eta = max_tube_eta.max(eta);
            continue;
        }
        if work.depth >= 12 && !cached_twin_ridge_charts.is_empty() {
            if let Some(eta) = precertified_ridge_chart_covers_box(
                sa,
                sb,
                pair_id,
                &work,
                &cached_twin_ridge_charts,
                false,
            )? {
                explained_unique_boxes += 1;
                max_tube_eta = max_tube_eta.max(eta);
                continue;
            }
        }
        let mut explained = false;
        for br in &transverse_support_branches {
            if !br.cells.contains(&pair_id) {
                continue;
            }
            if let Some(eta) = certified_ift_tube_explains_box(
                sa,
                span_a,
                sb,
                span_b,
                cell_bounds,
                &work,
                &br.segments,
                br.closed,
            )? {
                explained_unique_boxes += 1;
                max_tube_eta = max_tube_eta.max(eta);
                explained = true;
                break;
            }
        }
        if explained {
            continue;
        }
        if allow_sub_ulp && work.depth >= 24 {
            for &(idx_m, idx_p) in &twin_ridge_pairs {
                let br_m = &transverse_support_branches[idx_m];
                let br_p = &transverse_support_branches[idx_p];
                if (!br_m.cells.contains(&pair_id) && !br_p.cells.contains(&pair_id))
                    || (!box4_touches_branch_segments(work_box, &br_m.segments, full_domains)
                        && !box4_touches_branch_segments(work_box, &br_p.segments, full_domains))
                {
                    continue;
                }
                let ch_opt = match certify_twin_ridge_strip_chart_bf(
                    sa,
                    span_a,
                    sb,
                    span_b,
                    pair_id,
                    cell_bounds,
                    &work,
                    br_m,
                    br_p,
                    0.02 * char_len,
                )? {
                    Some(ch) => Some(ch),
                    None => certify_twin_ridge_strip_chart_bf(
                        sa,
                        span_a,
                        sb,
                        span_b,
                        pair_id,
                        cell_bounds,
                        &work,
                        br_m,
                        br_p,
                        0.0,
                    )?,
                };
                if let Some(ch) = ch_opt {
                    explained_unique_boxes += 1;
                    max_tube_eta = max_tube_eta.max(ch.metric_value);
                    cached_twin_ridge_charts.push(ch);
                    explained = true;
                    break;
                }
            }
            if explained {
                continue;
            }
        }

        // 5. Certified exact-zero tangential ridge tube:
        let mut tan_explained = false;
        for tbr in &tangential_support_branches {
            if !tbr.cells.contains(&pair_id) {
                continue;
            }
            if certified_tangential_tube_explains_box(
                sa,
                span_a,
                sb,
                span_b,
                cell_bounds,
                &work,
                &tbr.segments,
                tbr.closed,
                char_len,
                true,
            )? {
                singularity_core_boxes += 1;
                tan_explained = true;
                break;
            }
        }
        if tan_explained {
            continue;
        }

        // 6. On-demand branch & fallback singularity discovery probe:
        if (work.depth & 3) == 0 || work.depth >= options.max_box_depth {
            let cell_scale = cell_bounds.map(|r| r[1] - r[0]);
            let rel_width = (0..4)
                .map(|k| (work_box[k][1] - work_box[k][0]) / cell_scale[k])
                .fold(0.0_f64, f64::max);

            if let Some((seed_p, gauge)) = try_find_transverse_seed(
                &ca.surface,
                &cb.surface,
                work_box,
                station_tol,
                options.min_transverse_angle_deg,
            ) {
                if !is_known_point(
                    seed_p,
                    &transverse_support_branches,
                    &tangential_support_branches,
                    &diagnostic_support_branches,
                    &near_miss_ridge_branches,
                    &pending_singularities,
                )? {
                    let local_step = options.max_step.min(0.5 * rel_width).max(options.min_step);
                    if let Some(new_br) = trace_transverse_support_branch(
                        sa, sb, ca, cb, seed_p, gauge, local_step, options,
                    ) {
                        transverse_support_branches.push(new_br);
                        let last = transverse_support_branches.last().unwrap();
                        if last.cells.contains(&pair_id) {
                            if let Some(eta) = certified_ift_tube_explains_box(
                                sa,
                                span_a,
                                sb,
                                span_b,
                                cell_bounds,
                                &work,
                                &last.segments,
                                last.closed,
                            )? {
                                explained_unique_boxes += 1;
                                max_tube_eta = max_tube_eta.max(eta);
                                continue;
                            }
                        }
                    }
                }
            }

            if work.depth == 16 || work.depth == 32 {
                let mid_guess = work_box.map(|r| r[0] + 0.5 * (r[1] - r[0]));
                register_stationary_probe(
                    ca,
                    cb,
                    cell_bounds,
                    mid_guess,
                    work,
                    &mut transverse_support_branches,
                    &mut tangential_support_branches,
                    &mut diagnostic_support_branches,
                    &mut near_miss_ridge_branches,
                    &mut twin_ridge_pairs,
                    &mut pending_singularities,
                    &mut cached_separated_morse_boxes,
                    &mut cached_explained_boxes,
                    &mut cached_nm_ridge_charts,
                    &mut cached_twin_ridge_charts,
                    &mut higher_order_witnesses,
                    &mut uncertified_stationary_witnesses,
                    &mut probed_stationary_centers,
                )?;
            }
        }

        // 7. Subdivide `work` or record honest typed unresolved box (NEVER retiring uncertified cores!):
        let cell_scale = cell_bounds.map(|r| r[1] - r[0]);
        let rel_width = (0..4)
            .map(|k| (work_box[k][1] - work_box[k][0]) / cell_scale[k])
            .fold(0.0_f64, f64::max);
        let work_mid = work_box.map(|r| r[0] + 0.5 * (r[1] - r[0]));
        if rel_width <= 0.10 {
            if let Some(&(_, max_k)) = higher_order_witnesses.iter().find(|&&(p, _)| {
                box4_contains_point(work_box, p)
                    || normalized_dist4(work_mid, p, full_domains) <= 0.10
            }) {
                unresolved_boxes.push(UnresolvedSsiBox {
                    cells: pair_id,
                    candidate: work,
                    reason: UnresolvedSsiReason::HigherOrderOrCoincident {
                        max_relative_curvature_per_mm: max_k,
                    },
                });
                continue;
            }
        }
        if rel_width <= 0.02 {
            let mut diag_lift: Option<f64> = None;
            for dbr in &diagnostic_support_branches {
                if !dbr.cells.contains(&pair_id) {
                    continue;
                }
                for seg in &dbr.segments {
                    let h = interval::exact_pole_4d_box(seg);
                    if (0..4).all(|k| h[k][1] >= work_box[k][0] && work_box[k][1] >= h[k][0]) {
                        diag_lift = Some(diag_lift.map_or(seg.evidence.lift_gap_bound_mm, |m| {
                            m.max(seg.evidence.lift_gap_bound_mm)
                        }));
                    }
                }
            }
            if let Some(max_lift_gap_bound_mm) = diag_lift {
                unresolved_boxes.push(UnresolvedSsiBox {
                    cells: pair_id,
                    candidate: work,
                    reason: UnresolvedSsiReason::UncertifiedTangentialRidge {
                        max_lift_gap_bound_mm,
                    },
                });
                continue;
            }
        }
        if rel_width <= 5e-4 {
            if let Some(&(_, approx_gap_mm)) = uncertified_stationary_witnesses
                .iter()
                .find(|&&(p, _)| box4_contains_point(work_box, p))
            {
                unresolved_boxes.push(UnresolvedSsiBox {
                    cells: pair_id,
                    candidate: work,
                    reason: UnresolvedSsiReason::UncertifiedStationaryGap { approx_gap_mm },
                });
                continue;
            }
        }
        if work.depth < options.max_box_depth {
            if let Some([left, right]) = split_4d_candidate(work, cell_scale) {
                queue.push_back((ia, ib, left));
                queue.push_back((ia, ib, right));
                continue;
            }
        }
        let reason = higher_order_witnesses
            .iter()
            .find(|&&(p, _)| {
                box4_contains_point(work_box, p)
                    || normalized_dist4(work_mid, p, full_domains) <= 0.10
            })
            .map(|&(_, max_k)| UnresolvedSsiReason::HigherOrderOrCoincident {
                max_relative_curvature_per_mm: max_k,
            })
            .or_else(|| {
                uncertified_stationary_witnesses
                    .iter()
                    .find(|&&(p, _)| box4_contains_point(work_box, p))
                    .map(
                        |&(_, approx_gap_mm)| UnresolvedSsiReason::UncertifiedStationaryGap {
                            approx_gap_mm,
                        },
                    )
            })
            .unwrap_or(UnresolvedSsiReason::MaxDepthReached);
        unresolved_boxes.push(UnresolvedSsiBox {
            cells: pair_id,
            candidate: work,
            reason,
        });
    }

    // Phase 4: Filter singularities to `(trim_a, trim_b)` and clip all support branches!
    let mut final_singularities: Vec<ClassifiedSingularity> = Vec::new();
    let mut pending_to_final_sing: Vec<Option<usize>> = vec![None; pending_singularities.len()];

    for (p_idx, ps) in pending_singularities.iter().enumerate() {
        match ps.kind {
            PendingSingularityKind::TangentialCurve { .. } => {
                // Handled after tangential branch clipping below so active trim status is exact.
            }
            PendingSingularityKind::IsolatedTangency
            | PendingSingularityKind::BranchPoint { .. } => {
                let loc_a = trim_a.classify([ps.uv[0], ps.uv[1]])?;
                let loc_b = trim_b.classify([ps.uv[2], ps.uv[3]])?;
                if loc_a == TrimLocation::Outside || loc_b == TrimLocation::Outside {
                    continue;
                }
                if loc_a == TrimLocation::Boundary || loc_b == TrimLocation::Boundary {
                    let c = ps.core_box;
                    unresolved_boxes.push(UnresolvedSsiBox {
                        cells: [KnotCellId { u: 0, v: 0 }; 2],
                        candidate: c,
                        reason: UnresolvedSsiReason::TrimBoundarySingularity,
                    });
                    continue;
                }
                let final_idx = final_singularities.len();
                pending_to_final_sing[p_idx] = Some(final_idx);
                let kind = match ps.kind {
                    PendingSingularityKind::IsolatedTangency => SingularityKind::IsolatedTangency,
                    PendingSingularityKind::BranchPoint {
                        crossing_angle_deg,
                        tangents_xyz,
                    } => SingularityKind::BranchPoint {
                        crossing_angle_deg,
                        tangents_xyz,
                        incident_branches: Vec::new(),
                    },
                    PendingSingularityKind::TangentialCurve { .. } => unreachable!(),
                };
                final_singularities.push(ClassifiedSingularity {
                    kind,
                    uv: ps.uv,
                    xyz_a: ps.xyz_a,
                    xyz_b: ps.xyz_b,
                    gap_mm: ps.gap_mm,
                    normal_angle_deg: ps.normal_angle_deg,
                    relative_curvatures_per_mm: ps.relative_curvatures_per_mm,
                    gaussian_relative_det_per_mm2: ps.gaussian_relative_det_per_mm2,
                    core_box: ps.core_box,
                    krawczyk_certified: ps.krawczyk_certified,
                    exact_zero_normal_gap: ps.exact_zero_normal_gap,
                });
            }
        }
    }

    let mut final_branches: Vec<CertifiedSsiBranch> = Vec::new();
    let mut max_lift_gap_bound_mm = 0.0_f64;

    // Clip transverse (and branch-point ray) branches:
    for (b_idx, raw) in transverse_support_branches.iter().enumerate() {
        let clipped_list =
            clip_paired_branch(trim_a, trim_b, &raw.segments, options.curve_tolerance_mm).map_err(
                |source| CertifiedSsiError::TrimClip {
                    branch: b_idx,
                    source,
                },
            )?;
        for piece in clipped_list {
            let mut max_lift = 0.0_f64;
            let mut max_samp = 0.0_f64;
            for seg in &piece.segments {
                max_lift = max_lift.max(seg.evidence.lift_gap_bound_mm);
                max_samp = max_samp.max(seg.evidence.max_sample_gap_mm);
            }
            max_lift_gap_bound_mm = max_lift_gap_bound_mm.max(max_lift);
            let out_branch_idx = final_branches.len();

            let endpoints = piece.ends.map(|ends| {
                [0usize, 1].map(|end_k| {
                    let e = ends[end_k];
                    // Check if this clipped endpoint corresponds to an active `BranchPoint`!
                    for p_sing_idx in raw.branch_point_ends.into_iter().flatten() {
                        if let Some(f_sing_idx) = pending_to_final_sing[p_sing_idx] {
                            let bp_uv = final_singularities[f_sing_idx].uv;
                            if normalized_dist4(e.uv, bp_uv, full_domains) <= 1e-7 {
                                if let SingularityKind::BranchPoint {
                                    incident_branches, ..
                                } = &mut final_singularities[f_sing_idx].kind
                                {
                                    if !incident_branches.contains(&out_branch_idx) {
                                        incident_branches.push(out_branch_idx);
                                    }
                                }
                                return BranchEndpointRef::BranchPoint {
                                    singularity_index: f_sing_idx,
                                };
                            }
                        }
                    }
                    BranchEndpointRef::TrimOutline(e.contacts)
                })
            });

            // Filter knot_events to those lying inside both trimmed faces:
            let active_events: Vec<KnotEvent> = raw
                .knot_events
                .iter()
                .copied()
                .filter(|ev| {
                    trim_a
                        .classify([ev.native[0], ev.native[1]])
                        .is_ok_and(|l| l != TrimLocation::Outside)
                        && trim_b
                            .classify([ev.native[2], ev.native[3]])
                            .is_ok_and(|l| l != TrimLocation::Outside)
                })
                .collect();

            final_branches.push(CertifiedSsiBranch {
                kind: CertifiedBranchKind::Transverse,
                closed: piece.closed,
                segments: piece.segments,
                endpoints,
                knot_events: active_events,
                cells: raw.cells.clone(),
                max_lift_gap_bound_mm: max_lift,
                max_sample_gap_mm: max_samp,
                min_crossing_angle_deg: raw.min_crossing_angle_deg,
            });
        }
    }

    // Clip certified exact-zero tangential curve branches and emit active `TangentialCurve` singularities:
    for ps in &pending_singularities {
        let PendingSingularityKind::TangentialCurve {
            raw_tangential_index,
            max_transverse_curvature_per_mm,
        } = ps.kind
        else {
            continue;
        };
        let raw = &tangential_support_branches[raw_tangential_index];
        let clipped_list =
            clip_paired_branch(trim_a, trim_b, &raw.segments, options.curve_tolerance_mm).map_err(
                |source| CertifiedSsiError::TrimClip {
                    branch: transverse_support_branches.len() + raw_tangential_index,
                    source,
                },
            )?;
        for piece in clipped_list {
            let mut max_lift = 0.0_f64;
            let mut max_samp = 0.0_f64;
            for seg in &piece.segments {
                max_lift = max_lift.max(seg.evidence.lift_gap_bound_mm);
                max_samp = max_samp.max(seg.evidence.max_sample_gap_mm);
            }
            max_lift_gap_bound_mm = max_lift_gap_bound_mm.max(max_lift);
            let out_branch_idx = final_branches.len();
            let endpoints = piece
                .ends
                .map(|ends| ends.map(|e| BranchEndpointRef::TrimOutline(e.contacts)));
            let active_events: Vec<KnotEvent> = raw
                .knot_events
                .iter()
                .copied()
                .filter(|ev| {
                    trim_a
                        .classify([ev.native[0], ev.native[1]])
                        .is_ok_and(|l| l != TrimLocation::Outside)
                        && trim_b
                            .classify([ev.native[2], ev.native[3]])
                            .is_ok_and(|l| l != TrimLocation::Outside)
                })
                .collect();

            let mid_seg = &piece.segments[piece.segments.len() / 2];
            let [d0, d1] = mid_seg.a.axis().domain();
            let tm = d0 + 0.5 * (d1 - d0);
            let uva = mid_seg.a.bezier_point(tm)?;
            let uvb = mid_seg.b.bezier_point(tm)?;
            let pa = sa.jet_ordered(uva[0], uva[1], 0)?[0][0];
            let pb = sb.jet_ordered(uvb[0], uvb[1], 0)?[0][0];

            final_branches.push(CertifiedSsiBranch {
                kind: CertifiedBranchKind::Tangential,
                closed: piece.closed,
                segments: piece.segments,
                endpoints,
                knot_events: active_events,
                cells: raw.cells.clone(),
                max_lift_gap_bound_mm: max_lift,
                max_sample_gap_mm: max_samp,
                min_crossing_angle_deg: 0.0,
            });
            final_singularities.push(ClassifiedSingularity {
                kind: SingularityKind::TangentialCurve {
                    branch_index: Some(out_branch_idx),
                    max_transverse_curvature_per_mm,
                },
                uv: [uva[0], uva[1], uvb[0], uvb[1]],
                xyz_a: pa,
                xyz_b: pb,
                gap_mm: crate::distance(pa, pb),
                normal_angle_deg: ps.normal_angle_deg,
                relative_curvatures_per_mm: ps.relative_curvatures_per_mm,
                gaussian_relative_det_per_mm2: ps.gaussian_relative_det_per_mm2,
                core_box: ps.core_box,
                krawczyk_certified: true,
                exact_zero_normal_gap: ps.exact_zero_normal_gap,
            });
        }
    }

    // Clip diagnostic uncertified candidate ridges (never retire cores or claim completeness!):
    let mut has_diagnostic_branch = false;
    for (d_idx, raw) in diagnostic_support_branches.iter().enumerate() {
        let Ok(clipped_list) =
            clip_paired_branch(trim_a, trim_b, &raw.segments, options.curve_tolerance_mm)
        else {
            let _ = d_idx;
            continue;
        };
        for piece in clipped_list {
            let mut max_lift = 0.0_f64;
            let mut max_samp = 0.0_f64;
            for seg in &piece.segments {
                max_lift = max_lift.max(seg.evidence.lift_gap_bound_mm);
                max_samp = max_samp.max(seg.evidence.max_sample_gap_mm);
            }
            max_lift_gap_bound_mm = max_lift_gap_bound_mm.max(max_lift);
            let endpoints = piece
                .ends
                .map(|ends| ends.map(|e| BranchEndpointRef::TrimOutline(e.contacts)));
            let active_events: Vec<KnotEvent> = raw
                .knot_events
                .iter()
                .copied()
                .filter(|ev| {
                    trim_a
                        .classify([ev.native[0], ev.native[1]])
                        .is_ok_and(|l| l != TrimLocation::Outside)
                        && trim_b
                            .classify([ev.native[2], ev.native[3]])
                            .is_ok_and(|l| l != TrimLocation::Outside)
                })
                .collect();
            has_diagnostic_branch = true;
            final_branches.push(CertifiedSsiBranch {
                kind: CertifiedBranchKind::DiagnosticUncertified,
                closed: piece.closed,
                segments: piece.segments,
                endpoints,
                knot_events: active_events,
                cells: raw.cells.clone(),
                max_lift_gap_bound_mm: max_lift,
                max_sample_gap_mm: max_samp,
                min_crossing_angle_deg: 0.0,
            });
        }
    }

    let completeness = if !unresolved_boxes.is_empty() || has_diagnostic_branch {
        CompletenessStatus::IncompleteUnresolved
    } else if !final_singularities.is_empty() || singularity_core_boxes > 0 {
        CompletenessStatus::CertifiedModuloClassifiedSingularities
    } else if final_branches.is_empty() {
        CompletenessStatus::CertifiedNoIntersection {
            min_separation_lower_mm: min_sep_mm,
        }
    } else {
        CompletenessStatus::CertifiedTransverseComplete {
            max_parametric_tube_bound: max_tube_eta,
        }
    };

    Ok(CertifiedSsiReport {
        completeness,
        branches: final_branches,
        singularities: final_singularities,
        unresolved_boxes,
        total_cell_pairs,
        checked_boxes,
        separated_boxes,
        trim_excluded_boxes,
        explained_unique_boxes,
        singularity_core_boxes,
        max_lift_gap_bound_mm,
    })
}
