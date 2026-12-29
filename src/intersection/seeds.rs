//! Bounded automatic seed discovery using the existing exact rational
//! subdivision envelopes and the native four-parameter local corrector.
//! The broad phase is conservative; successful seeds are numerical,
//! independently evaluated points, not an all-branch certificate.
use super::{dot, normalized, Pair, TraceAxis, TraceOptions, TraceSample, TraceStatus};
use crate::{
    cross,
    enclosure::{refine_surface_pair, RefinedCandidate, RefinedScreenState},
    norm,
    nurbs::Surface,
    Error,
};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SeedSearchOptions {
    pub pair_budget: usize,
    pub node_budget: usize,
    pub max_depth: usize,
    pub max_corrections: usize,
    pub max_seeds: usize,
    /// Positive native position tolerance, never larger than 1e-8 mm.
    pub tolerance_mm: f64,
    /// Minimum acute angle between independently evaluated face normals.
    /// Smaller apparent crossings stay unresolved, never accepted as a
    /// regular seed merely because their position residual is small.
    pub min_crossing_angle_deg: f64,
}
impl Default for SeedSearchOptions {
    fn default() -> Self {
        Self {
            pair_budget: 65536,
            node_budget: 4096,
            max_depth: 8,
            max_corrections: 4096,
            max_seeds: 512,
            tolerance_mm: 1e-10,
            min_crossing_angle_deg: 0.1,
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SeedSearchStatus {
    /// All admitted broad-phase support pairs proven separate.
    Separated,
    /// One or more regular local numerical seeds found, coverage unknown.
    SeedsFound,
    /// No regular seed found; cannot infer separation or no intersection.
    Unresolved,
    /// At least one explicit broad/narrow-phase budget prevented trying all
    /// candidate leaves. Seeds already found may still be useful.
    BudgetExhausted,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IntersectionSeed {
    pub sample: TraceSample,
    /// Gauge axis with nonsingular local Jacobian at the seed.
    pub gauge: TraceAxis,
    pub cell: RefinedCandidate,
    pub crossing_angle_deg: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct SeedSearchReport {
    pub status: SeedSearchStatus,
    pub screening_state: RefinedScreenState,
    pub initial_checked_pairs: usize,
    pub initial_total_pairs: usize,
    pub checked_nodes: usize,
    pub candidate_leaves: usize,
    pub correction_attempts: usize,
    pub seeded_leaves: usize,
    /// Attempted leaves for which no regular root was found.
    pub unresolved_leaves: usize,
    /// Leaves that were not tried due to a correction or seed budget.
    /// Initial-stage broad-phase exhaustion can additionally omit spans;
    /// see screening_state and initial checked/total pairs.
    pub unvisited_leaves: usize,
    pub near_tangent_rejections: usize,
    pub seeds: Vec<IntersectionSeed>,
}
const AXES: [TraceAxis; 4] = [TraceAxis::AU, TraceAxis::AV, TraceAxis::BU, TraceAxis::BV];

fn acute_crossing_angle(columns: [crate::Point; 4]) -> Option<f64> {
    let a = normalized(cross(normalized(columns[0])?, normalized(columns[1])?))?;
    let b = normalized(cross(normalized(columns[2])?, normalized(columns[3])?))?;
    let angle = norm(cross(a, b)).atan2(dot(a, b).abs()).to_degrees();
    angle.is_finite().then_some(angle)
}

fn normalized_coords(pair: &Pair<'_>, p: [f64; 4]) -> [f64; 4] {
    std::array::from_fn(|i| pair.fraction(i, p[i]))
}

fn same_seed(pair: &Pair<'_>, a: &TraceSample, b: &TraceSample) -> bool {
    let av = normalized_coords(pair, [a.a_uv[0], a.a_uv[1], a.b_uv[0], a.b_uv[1]]);
    let bv = normalized_coords(pair, [b.a_uv[0], b.a_uv[1], b.b_uv[0], b.b_uv[1]]);
    av.into_iter().zip(bv).all(|(x, y)| (x - y).abs() <= 1e-7)
}

/// Discover candidate regular points without caller-selected UV seeds.
/// Uses the canonical conservative exact subdivision to discard proven
/// separated support rectangles. At each remaining rectangle, try
/// deterministic gauge stations and the analytic local native solver.
/// A root must lie in the original candidate rectangle (up to rounding),
/// have point residual within tolerance and pass a minimum crossing angle.
/// Never interprets missing seeds as a proof of no intersection.
pub fn discover_surface_pair_seeds(
    a: &Surface,
    b: &Surface,
    options: SeedSearchOptions,
) -> Result<SeedSearchReport, Error> {
    if !(1..=65536).contains(&options.pair_budget)
        || !(1..=4096).contains(&options.node_budget)
        || options.max_depth > 12
        || !(1..=65536).contains(&options.max_corrections)
        || !(1..=4096).contains(&options.max_seeds)
        || !options.tolerance_mm.is_finite()
        || !(0. < options.tolerance_mm && options.tolerance_mm <= 1e-8)
        || !options.min_crossing_angle_deg.is_finite()
        || !(0.001..=90.).contains(&options.min_crossing_angle_deg)
    {
        return Err(Error::InvalidInput);
    }
    let screen = refine_surface_pair(
        a,
        b,
        options.tolerance_mm,
        options.pair_budget,
        options.node_budget,
        options.max_depth,
    )?;
    let mut report = SeedSearchReport {
        status: SeedSearchStatus::Unresolved,
        screening_state: screen.state,
        initial_checked_pairs: screen.initial_checked_pairs,
        initial_total_pairs: screen.initial_total_pairs,
        checked_nodes: screen.checked_nodes,
        candidate_leaves: screen.candidates.len(),
        correction_attempts: 0,
        seeded_leaves: 0,
        unresolved_leaves: 0,
        unvisited_leaves: 0,
        near_tangent_rejections: 0,
        seeds: Vec::new(),
    };
    if screen.state == RefinedScreenState::Separated {
        report.status = SeedSearchStatus::Separated;
        return Ok(report);
    }
    let domains = [
        a.axes().0.domain(),
        a.axes().1.domain(),
        b.axes().0.domain(),
        b.axes().1.domain(),
    ];
    let trace_options = TraceOptions {
        tolerance_mm: options.tolerance_mm,
        ..TraceOptions::default()
    };
    for (leaf, cell) in screen.candidates.iter().copied().enumerate() {
        let rect = [cell.a_uv[0], cell.a_uv[1], cell.b_uv[0], cell.b_uv[1]];
        let normalized_rect: [[f64; 2]; 4] = std::array::from_fn(|i| {
            rect[i].map(|x| (x - domains[i][0]) / (domains[i][1] - domains[i][0]))
        });
        let midpoint = normalized_rect.map(|r| r[0] + (r[1] - r[0]) * 0.5);
        let widths = normalized_rect.map(|r| r[1] - r[0]);
        let mut covered = false;
        let mut attempted_leaf = false;
        'gauges: for gauge in AXES {
            let fixed = gauge.index();
            let free: Vec<_> = (0..4).filter(|&i| i != fixed).collect();
            let pair = Pair {
                a,
                b,
                domains,
                fixed,
                free: [free[0], free[1], free[2]],
            };
            // Center, then quarter and three-quarter station. Fixed axis
            // is varied deterministically rather than assuming a graph in
            // any common XYZ projection. Only validated local roots count.
            for f in [0.5, 0.25, 0.75] {
                if report.correction_attempts >= options.max_corrections
                    || report.seeds.len() >= options.max_seeds
                {
                    report.status = SeedSearchStatus::BudgetExhausted;
                    report.unresolved_leaves += usize::from(attempted_leaf);
                    report.unvisited_leaves =
                        screen.candidates.len() - leaf - usize::from(attempted_leaf);
                    return Ok(report);
                }
                let mut p = midpoint;
                p[fixed] = normalized_rect[fixed][0] + widths[fixed] * f;
                report.correction_attempts += 1;
                attempted_leaf = true;
                let candidate = pair.correct(
                    p,
                    trace_options,
                    widths.into_iter().fold(0.0_f64, f64::max).clamp(1e-5, 0.25),
                );
                let (s, det) = match candidate {
                    Ok(x) => x,
                    Err(TraceStatus::SingularOrTangential) => {
                        report.near_tangent_rejections += 1;
                        continue;
                    }
                    Err(_) => continue,
                };
                if s.p
                    .iter()
                    .zip(normalized_rect)
                    .any(|(&x, r)| x < r[0] - 1e-10 || x > r[1] + 1e-10)
                {
                    continue;
                }
                let Some(angle) = acute_crossing_angle(s.columns) else {
                    report.near_tangent_rejections += 1;
                    continue;
                };
                if angle < options.min_crossing_angle_deg {
                    report.near_tangent_rejections += 1;
                    continue;
                }
                let Ok(sample) = pair.sample(&s, det, 1.) else {
                    continue;
                };
                if !report
                    .seeds
                    .iter()
                    .any(|x| same_seed(&pair, &x.sample, &sample))
                {
                    report.seeds.push(IntersectionSeed {
                        sample,
                        gauge,
                        cell,
                        crossing_angle_deg: angle,
                    });
                }
                covered = true;
                break 'gauges;
            }
        }
        if covered {
            report.seeded_leaves += 1;
        } else {
            report.unresolved_leaves += 1;
        }
    }
    report.status = if screen.state == RefinedScreenState::BudgetExhausted {
        SeedSearchStatus::BudgetExhausted
    } else if report.seeds.is_empty() {
        SeedSearchStatus::Unresolved
    } else {
        SeedSearchStatus::SeedsFound
    };
    Ok(report)
}
