//! Known-event cross-cell continuation. Cell extraction is exact native knot
//! insertion; each local approximation must pass the original lift hull proof.
use super::{
    trace_open_intersection_pcurves, validate_paired_pcurves, OpenPcurveError, OpenPcurveOptions,
    PairedPcurveSegment, PcurveError, TraceAxis,
};
use crate::{
    distance, norm,
    nurbs::{Axis, Surface},
    refine::restrict_surface,
    trim::UvCurve,
    Error,
};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CrossCellLeg {
    /// One original nonzero native knot interval for each of AU, AV, BU, BV.
    pub cells: [[f64; 2]; 4],
    /// Known paired UV endpoint; exact native knot coordinates at each event.
    pub end: [f64; 4],
}
#[derive(Clone, Debug, PartialEq)]
pub enum CrossCellError {
    InvalidInput,
    Geometry(Error),
    Local {
        leg: usize,
        source: OpenPcurveError,
    },
    Lift {
        leg: usize,
        source: PcurveError,
    },
    Endpoint {
        leg: usize,
        normalized_gap: Option<f64>,
        world_gap_mm: f64,
    },
    KnotContinuity {
        event: usize,
        axis: usize,
        required: usize,
        available: usize,
    },
    EventJet {
        event: usize,
        side: usize,
        order: usize,
        relative_gap: f64,
    },
    Join {
        segment: usize,
        normalized_gap: f64,
    },
    CrossingDerivative {
        event: usize,
        axis: usize,
        signed_before: f64,
        signed_after: f64,
    },
    OffGrid {
        leg: usize,
        gap_mm: f64,
        bound_mm: f64,
    },
    DiscontinuousOutput {
        segment: usize,
    },
    Budget,
}
impl std::fmt::Display for CrossCellError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "cross-cell intersection: {self:?}")
    }
}
impl std::error::Error for CrossCellError {}
impl From<Error> for CrossCellError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CrossCellEventEvidence {
    pub native: [f64; 4],
    pub crossed_axes: [bool; 4],
    pub max_relative_first_jet_gap: f64,
    pub max_relative_second_jet_gap: Option<f64>,
}
#[derive(Clone, Debug, PartialEq)]
pub struct CrossCellIntersection {
    pub segments: Vec<PairedPcurveSegment>,
    pub events: Vec<CrossCellEventEvidence>,
    /// Start/end segment indices (end exclusive) for every caller supplied leg.
    pub leg_segment_ranges: Vec<[usize; 2]>,
    pub max_lift_gap_bound_mm: f64,
    pub max_off_grid_original_gap_mm: f64,
    pub max_normalized_join_derivative_gap: f64,
}
const JOIN_TOL: f64 = 1e-7;
const EVENT_TOL: f64 = 1e-7;
const MAX_LEGS: usize = 32;
fn in_cell(p: [f64; 4], c: [[f64; 2]; 4]) -> bool {
    p.into_iter()
        .zip(c)
        .all(|(x, [l, h])| x.is_finite() && l <= x && x <= h)
}
fn original_gap(a: &Surface, b: &Surface, p: [f64; 4]) -> Result<f64, Error> {
    Ok(distance(
        a.jet_ordered(p[0], p[1], 0)?[0][0],
        b.jet_ordered(p[2], p[3], 0)?[0][0],
    ))
}
fn interior_probe(x: f64, c: [f64; 2]) -> f64 {
    if x == c[0] {
        x.next_up()
    } else if x == c[1] {
        x.next_down()
    } else {
        x
    }
}
fn transition(
    a: &Surface,
    b: &Surface,
    axes: [&Axis; 4],
    left: &CrossCellLeg,
    right: &CrossCellLeg,
    event: usize,
    order: usize,
) -> Result<CrossCellEventEvidence, CrossCellError> {
    let p = left.end;
    let crossed = std::array::from_fn(|i| left.cells[i] != right.cells[i]);
    if !crossed.iter().any(|x| *x) {
        return Err(CrossCellError::InvalidInput);
    }
    for i in 0..4 {
        if crossed[i] {
            let l = left.cells[i];
            let r = right.cells[i];
            if !((l[1] == p[i] && r[0] == p[i]) || (l[0] == p[i] && r[1] == p[i])) {
                return Err(CrossCellError::InvalidInput);
            }
            let multiplicity = axes[i].knots().iter().filter(|&&x| x == p[i]).count();
            let available = axes[i].degree().saturating_sub(multiplicity);
            if available < order {
                return Err(CrossCellError::KnotContinuity {
                    event,
                    axis: i,
                    required: order,
                    available,
                });
            }
        }
    }
    let mut first: f64 = 0.;
    let mut second: f64 = 0.;
    for (side, s) in [a, b].into_iter().enumerate() {
        let i = 2 * side;
        let l = s.jet_ordered(
            interior_probe(p[i], left.cells[i]),
            interior_probe(p[i + 1], left.cells[i + 1]),
            order,
        )?;
        let r = s.jet_ordered(
            interior_probe(p[i], right.cells[i]),
            interior_probe(p[i + 1], right.cells[i + 1]),
            order,
        )?;
        for k in 1..=order {
            for du in 0..=k {
                let dv = k - du;
                let x = l[du][dv];
                let y = r[du][dv];
                let gap = distance(x, y) / norm(x).max(norm(y)).max(1.);
                if !gap.is_finite() || gap > EVENT_TOL {
                    return Err(CrossCellError::EventJet {
                        event,
                        side,
                        order: k,
                        relative_gap: gap,
                    });
                }
                if k == 1 {
                    first = first.max(gap);
                } else {
                    second = second.max(gap);
                }
            }
        }
    }
    Ok(CrossCellEventEvidence {
        native: p,
        crossed_axes: crossed,
        max_relative_first_jet_gap: first,
        max_relative_second_jet_gap: (order == 2).then_some(second),
    })
}
fn global_curve(
    c: &UvCurve,
    interval: [f64; 2],
    first: Option<[f64; 2]>,
    last: Option<[f64; 2]>,
) -> Result<UvCurve, Error> {
    let mut p = c.poles().to_vec();
    let n = p.len();
    if let Some(v) = first {
        p[0] = v;
    }
    if let Some(v) = last {
        p[n - 1] = v;
    }
    let d = c.axis().degree();
    UvCurve::new(
        Axis::new(
            d,
            [vec![interval[0]; d + 1], vec![interval[1]; d + 1]].concat(),
        )?,
        p,
        c.weights().to_vec(),
    )
}
fn vs(p: [f64; 4], i: usize) -> [f64; 2] {
    [p[2 * i], p[2 * i + 1]]
}
/// Continue a known regular branch through supplied adjacent native knot cells.
/// Crossing stations are caller-supplied exact UV events, not discovered globally.
/// Every output interval uses original-support Bernstein lift bounds and a common
/// global normalized gauge. Only C1 or C2 nominal support knots are admitted,
/// with additional one-sided original derivative checks. No global uniqueness
/// or between-station regularity theorem is asserted.
pub fn trace_cross_cell_intersection(
    a: &Surface,
    b: &Surface,
    seed: [f64; 4],
    axis: TraceAxis,
    legs: &[CrossCellLeg],
    order: usize,
    opts: OpenPcurveOptions,
) -> Result<CrossCellIntersection, CrossCellError> {
    if !(2..=MAX_LEGS).contains(&legs.len())
        || !(1..=2).contains(&order)
        || !opts.curves.tolerance_mm.is_finite()
        || !(0. < opts.curves.tolerance_mm && opts.curves.tolerance_mm <= 0.01)
    {
        return Err(CrossCellError::InvalidInput);
    }
    let axes = [a.axes().0, a.axes().1, b.axes().0, b.axes().1];
    let widths = axes.map(|x| {
        let [l, h] = x.domain();
        h - l
    });
    let fixed = axis.index();
    let direction = (legs.last().unwrap().end[fixed] - seed[fixed]).signum();
    if direction == 0. || !direction.is_finite() {
        return Err(CrossCellError::InvalidInput);
    }
    let progress = |x: f64| direction * (x - seed[fixed]) / widths[fixed];
    let mut result = CrossCellIntersection {
        segments: vec![],
        events: vec![],
        leg_segment_ranges: vec![],
        max_lift_gap_bound_mm: 0.,
        max_off_grid_original_gap_mm: 0.,
        max_normalized_join_derivative_gap: 0.,
    };
    // Validate every cell/event before running any expensive continuation.
    let mut start = seed;
    for (i, leg) in legs.iter().enumerate() {
        for (k, &ax) in axes.iter().enumerate() {
            if !ax
                .knots()
                .windows(2)
                .any(|w| w[0] < w[1] && w == leg.cells[k])
            {
                return Err(CrossCellError::InvalidInput);
            }
        }
        if !in_cell(start, leg.cells)
            || !in_cell(leg.end, leg.cells)
            || progress(leg.end[fixed]) <= progress(start[fixed])
        {
            return Err(CrossCellError::InvalidInput);
        }
        if i > 0 {
            result
                .events
                .push(transition(a, b, axes, &legs[i - 1], leg, i - 1, order)?);
        }
        start = leg.end;
    }
    let mut start = seed;
    for (i, leg) in legs.iter().enumerate() {
        let gap = original_gap(a, b, start)?.max(original_gap(a, b, leg.end)?);
        if gap
            > opts
                .trace
                .tolerance_mm
                .min(opts.curves.tolerance_mm * 0.125)
        {
            return Err(CrossCellError::Endpoint {
                leg: i,
                normalized_gap: None,
                world_gap_mm: gap,
            });
        }
        let ca = restrict_surface(a, [leg.cells[0], leg.cells[1]])?;
        let cb = restrict_surface(b, [leg.cells[2], leg.cells[3]])?;
        let local = trace_open_intersection_pcurves(&ca, &cb, start, axis, leg.end[fixed], opts)
            .map_err(|source| CrossCellError::Local { leg: i, source })?;
        if result.segments.len() + local.segments.len() > opts.curves.max_segments {
            return Err(CrossCellError::Budget);
        }
        let first = local.segments.first().ok_or(CrossCellError::InvalidInput)?;
        let last = local.segments.last().ok_or(CrossCellError::InvalidInput)?;
        let diff = |s: &PairedPcurveSegment, p: [f64; 4], end: bool| {
            let q = |c: &UvCurve| {
                if end {
                    *c.poles().last().unwrap()
                } else {
                    c.poles()[0]
                }
            };
            let u = q(&s.a);
            let v = q(&s.b);
            [u[0], u[1], v[0], v[1]]
                .into_iter()
                .zip(p)
                .zip(widths)
                .map(|((x, y), w)| ((x - y) / w).abs())
                .fold(0., f64::max)
        };
        let delta = diff(first, start, false).max(diff(last, leg.end, true));
        if delta > JOIN_TOL {
            return Err(CrossCellError::Endpoint {
                leg: i,
                normalized_gap: Some(delta),
                world_gap_mm: gap,
            });
        }
        let begin = result.segments.len();
        let n = local.segments.len();
        let local_width = leg.cells[fixed][1] - leg.cells[fixed][0];
        for (j, s) in local.segments.into_iter().enumerate() {
            let d = s.a.axis().domain();
            let interval = [
                if j == 0 {
                    progress(start[fixed])
                } else {
                    progress(start[fixed]) + d[0] * local_width / widths[fixed]
                },
                if j + 1 == n {
                    progress(leg.end[fixed])
                } else {
                    progress(start[fixed]) + d[1] * local_width / widths[fixed]
                },
            ];
            let x = global_curve(
                &s.a,
                interval,
                (j == 0).then_some(vs(start, 0)),
                (j + 1 == n).then_some(vs(leg.end, 0)),
            )?;
            let y = global_curve(
                &s.b,
                interval,
                (j == 0).then_some(vs(start, 1)),
                (j + 1 == n).then_some(vs(leg.end, 1)),
            )?;
            let evidence = validate_paired_pcurves(a, b, &x, &y, opts.curves.tolerance_mm)
                .map_err(|source| CrossCellError::Lift { leg: i, source })?;
            result.max_lift_gap_bound_mm =
                result.max_lift_gap_bound_mm.max(evidence.lift_gap_bound_mm);
            for f in [0.071, 0.193, 0.419, 0.731, 0.927] {
                let t = interval[0] + f * (interval[1] - interval[0]);
                let u = x.jet(t)?[0];
                let v = y.jet(t)?[0];
                let g = original_gap(a, b, [u[0], u[1], v[0], v[1]])?;
                if g > evidence.lift_gap_bound_mm {
                    return Err(CrossCellError::OffGrid {
                        leg: i,
                        gap_mm: g,
                        bound_mm: evidence.lift_gap_bound_mm,
                    });
                }
                result.max_off_grid_original_gap_mm = result.max_off_grid_original_gap_mm.max(g);
            }
            result.segments.push(PairedPcurveSegment {
                a: x,
                b: y,
                evidence,
            });
        }
        result
            .leg_segment_ranges
            .push([begin, result.segments.len()]);
        start = leg.end;
    }
    for (i, w) in result.segments.windows(2).enumerate() {
        for (side, (x, y)) in [(&w[0].a, &w[1].a), (&w[0].b, &w[1].b)]
            .into_iter()
            .enumerate()
        {
            if x.poles().last() != y.poles().first() || x.axis().domain()[1] != y.axis().domain()[0]
            {
                return Err(CrossCellError::DiscontinuousOutput { segment: i });
            }
            let u = x.jet(x.axis().domain()[1])?[1];
            let v = y.jet(y.axis().domain()[0])?[1];
            let gap =
                ((u[0] - v[0]) / widths[side * 2]).hypot((u[1] - v[1]) / widths[side * 2 + 1]);
            if !gap.is_finite() || gap > JOIN_TOL {
                return Err(CrossCellError::Join {
                    segment: i,
                    normalized_gap: gap,
                });
            }
            result.max_normalized_join_derivative_gap =
                result.max_normalized_join_derivative_gap.max(gap);
        }
    }
    // Each changed native coordinate must genuinely cross its event, not
    // follow or merely touch the knot. Check signed one-sided UV derivatives.
    for (i, event) in result.events.iter().enumerate() {
        let k = result.leg_segment_ranges[i][1];
        let before = &result.segments[k - 1];
        let after = &result.segments[k];
        for (j, crossed) in event.crossed_axes.into_iter().enumerate() {
            if !crossed {
                continue;
            }
            let direction = if legs[i].cells[j][1] == event.native[j] {
                1.
            } else {
                -1.
            };
            let (x, y) = if j < 2 {
                (&before.a, &after.a)
            } else {
                (&before.b, &after.b)
            };
            let dx = x.jet(x.axis().domain()[1])?[1][j % 2] / widths[j];
            let dy = y.jet(y.axis().domain()[0])?[1][j % 2] / widths[j];
            if direction * dx <= 1e-10 || direction * dy <= 1e-10 {
                return Err(CrossCellError::CrossingDerivative {
                    event: i,
                    axis: j,
                    signed_before: direction * dx,
                    signed_after: direction * dy,
                });
            }
        }
    }
    Ok(result)
}
