//! Automatic regular surface intersection across original native knots.
//!
//! Each original knot-cell pair is traced by the existing single-cell
//! solver with its own whole-span certificate. A cell exit pinned to an
//! interior knot becomes one canonical event shared by both neighbours;
//! the branch then re-enters the adjacent cell from that same root. All
//! output spans are certified again on the unmodified original supports.
//! Nothing is averaged or snapped, and no global completeness is claimed.
use super::{
    discover_surface_pair_seeds,
    knot_cells::{
        screen_knot_cell_pairs, spans, CellPairDisposition, CellPairScreen, CellPairScreenOptions,
        CellPairScreenState, KnotCellId, NativeKnotCell,
    },
    trace_regular_open_from_boundary, trace_regular_open_surface_pair_with_proof,
    validate_paired_pcurves_with_proof, LiftProof, LoopTraceStatus, OpenBoundaryContact,
    PairedPcurveSegment, PcurveError, RegularOpenBranch, RegularOpenEndpoint, RegularOpenError,
    RegularOpenTraceOptions, SeedSearchStatus, TraceAxis,
};
use crate::{
    cross, distance, norm,
    nurbs::{Axis, Surface},
    trim::UvCurve,
    Error, Point,
};

/// Same thresholds as the existing single-cell closure and join checks.
const EVENT_UV: f64 = 1e-7;
const EVENT_WORLD: f64 = 1e-8;
const JOIN_TOL: f64 = 1e-7;
/// Closer than this but not equal is ambiguous, never merged.
const EVENT_AMBIGUOUS_UV: f64 = 1e-5;
/// Leave room for the original-support margin in the final certificate.
const LEG_TOLERANCE: f64 = 0.9;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MulticellOptions {
    pub trace: RegularOpenTraceOptions,
    pub screen: CellPairScreenOptions,
    pub max_legs: usize,
    /// Discovery only: seeds traced per original cell pair.
    pub max_seeds_per_pair: usize,
}
impl Default for MulticellOptions {
    fn default() -> Self {
        Self {
            // Faces sharing an outline meet both sides at one point.
            trace: RegularOpenTraceOptions {
                resolve_coincident_sides: true,
                ..RegularOpenTraceOptions::default()
            },
            screen: CellPairScreenOptions::default(),
            max_legs: 128,
            max_seeds_per_pair: 16,
        }
    }
}

/// Parametric character of the branch across one knot event. This is
/// about the paired UV curve; see world_turn_deg for the spatial angle.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum KnotJoint {
    /// Measured C1 within the existing 1e-7 relative join limit.
    Smooth,
    /// Position-continuous only. Possible solely at full-multiplicity
    /// knots; at any smoother knot the same gap is an error.
    Crease,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct KnotEvent {
    /// Canonical paired native parameters. Crossed ones equal their knot.
    pub native: [f64; 4],
    pub crossed: [bool; 4],
    pub joint: KnotJoint,
    pub relative_derivative_gap: f64,
    pub world_turn_deg: f64,
    /// Distance between the two original supports at this event.
    pub world_gap_mm: f64,
    /// Independently re-solved neighbour root versus the canonical event.
    pub normalized_restart_gap: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct MulticellLeg {
    pub cells: [KnotCellId; 2],
    /// Half-open index range in the branch segments.
    pub segments: [usize; 2],
    pub min_station_crossing_angle_deg: f64,
    pub stations: usize,
}

#[derive(Clone, Debug, PartialEq)]
pub struct MulticellBranch {
    pub closed: bool,
    /// Actual outer-domain ends; absent on a closed component.
    pub start: Option<RegularOpenEndpoint>,
    pub end: Option<RegularOpenEndpoint>,
    pub legs: Vec<MulticellLeg>,
    /// Event i joins leg i to i+1; a closed branch adds last-to-first.
    pub events: Vec<KnotEvent>,
    /// Paired spans in original native UV with one increasing parameter.
    pub segments: Vec<PairedPcurveSegment>,
    pub max_lift_gap_bound_mm: f64,
    pub max_sample_gap_mm: f64,
    pub max_smooth_join_gap: f64,
    /// Independently solved last root versus the first event.
    pub closure_normalized_gap: Option<f64>,
}

#[derive(Clone, Debug, PartialEq)]
pub enum MulticellError {
    InvalidInput,
    Geometry(Error),
    /// The owning cell of a seed on a knot is ambiguous; move the seed.
    SeedOnKnot,
    Leg {
        leg: usize,
        cells: [KnotCellId; 2],
        source: RegularOpenError,
    },
    EventMismatch {
        event: usize,
        normalized_gap: f64,
        world_gap_mm: f64,
    },
    /// Returned near, but not onto, the first event.
    AmbiguousClosure {
        normalized_gap: f64,
        world_gap_mm: f64,
    },
    JoinDerivative {
        segment: usize,
        relative_gap: f64,
    },
    Certificate {
        segment: usize,
        source: PcurveError,
    },
    LegBudget {
        limit: usize,
    },
}
impl std::fmt::Display for MulticellError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "multi-cell intersection: {self:?}")
    }
}
impl std::error::Error for MulticellError {}
impl From<Error> for MulticellError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MulticellDiscoveryStatus {
    /// Certified separation of every original cell pair.
    Separated,
    /// Verified branches exist. Other components may remain unresolved.
    BranchesFound,
    Unresolved,
    BudgetExhausted,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum CellPairCoverage {
    Separated,
    /// Crossed by these branches; not proof of no further component.
    Traced {
        branches: Vec<usize>,
    },
    Unresolved,
}
#[derive(Clone, Debug, PartialEq)]
pub struct MulticellFailure {
    pub cells: [KnotCellId; 2],
    pub seed: [f64; 4],
    pub error: MulticellError,
}
#[derive(Clone, Debug, PartialEq)]
pub struct MulticellDiscovery {
    pub status: MulticellDiscoveryStatus,
    pub screen: CellPairScreen,
    pub branches: Vec<MulticellBranch>,
    /// Parallel to screen.records.
    pub coverage: Vec<CellPairCoverage>,
    pub unresolved_pairs: usize,
    pub seeds: usize,
    /// Seeds found to lie on an already certified branch.
    pub repeated_seeds: usize,
    pub untried_seeds: usize,
    pub failures: Vec<MulticellFailure>,
}

struct Context<'a> {
    a: &'a Surface,
    b: &'a Surface,
    spans: [Vec<[f64; 2]>; 4],
    domains: [[f64; 2]; 4],
}
/// One traced cell pair, before global parameterization.
struct Leg {
    cells: [KnotCellId; 2],
    curves: Vec<[UvCurve; 2]>,
    start: RegularOpenEndpoint,
    end: RegularOpenEndpoint,
    /// Canonical native ends shared bit-exactly with neighbouring legs.
    ends: [[f64; 4]; 2],
    restart_gap: f64,
    min_angle: f64,
    stations: usize,
}
type CellPair<'c> = [&'c NativeKnotCell; 2];

fn axes4<'s>(a: &'s Surface, b: &'s Surface) -> [&'s Axis; 4] {
    [a.axes().0, a.axes().1, b.axes().0, b.axes().1]
}
fn native(e: &RegularOpenEndpoint) -> [f64; 4] {
    let s = e.sample.sample;
    [s.a_uv[0], s.a_uv[1], s.b_uv[0], s.b_uv[1]]
}
fn indices(c: [KnotCellId; 2]) -> [usize; 4] {
    [c[0].u, c[0].v, c[1].u, c[1].v]
}
fn dot4(a: [f64; 4], b: [f64; 4]) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
fn uv4(a: [f64; 2], b: [f64; 2]) -> [f64; 4] {
    [a[0], a[1], b[0], b[1]]
}

impl<'a> Context<'a> {
    fn new(a: &'a Surface, b: &'a Surface) -> Self {
        let axes = axes4(a, b);
        Self {
            a,
            b,
            spans: axes.map(spans),
            domains: axes.map(Axis::domain),
        }
    }
    fn normalized(&self, d: [f64; 4]) -> [f64; 4] {
        std::array::from_fn(|i| d[i] / (self.domains[i][1] - self.domains[i][0]))
    }
    fn distance4(&self, p: [f64; 4], q: [f64; 4]) -> f64 {
        let d = self.normalized(std::array::from_fn(|i| p[i] - q[i]));
        dot4(d, d).sqrt()
    }
    fn lift(&self, p: [f64; 4]) -> Result<[Point; 2], Error> {
        Ok([
            self.a.jet_ordered(p[0], p[1], 0)?[0][0],
            self.b.jet_ordered(p[2], p[3], 0)?[0][0],
        ])
    }
    fn world(&self, p: [f64; 4], q: [f64; 4]) -> Result<f64, Error> {
        let (x, y) = (self.lift(p)?, self.lift(q)?);
        Ok(distance(x[0], y[0]).max(distance(x[1], y[1])))
    }
    /// Adjacent cells through the crossed knots, or None at any true
    /// outer edge. An outer edge wins: the original support ends there.
    fn neighbour(
        &self,
        cells: [KnotCellId; 2],
        contacts: &[OpenBoundaryContact],
    ) -> Option<([KnotCellId; 2], Vec<TraceAxis>)> {
        let mut at = indices(cells);
        let mut entry = Vec::with_capacity(contacts.len());
        for c in contacts {
            let i = c.axis.index();
            if self.domains[i].contains(&c.native_value) {
                return None;
            }
            at[i] = if c.native_value == self.spans[i][at[i]][1] {
                at[i] + 1
            } else {
                at[i].checked_sub(1)?
            };
            entry.push(c.axis);
        }
        let id = |u, v| KnotCellId { u, v };
        Some(([id(at[0], at[1]), id(at[2], at[3])], entry))
    }
    /// Derivative of a paired span at one end, normalized over the whole
    /// original domains so neighbouring cells of any width compare.
    fn derivative(&self, c: &[UvCurve; 2], end: usize) -> Result<[f64; 4], Error> {
        let d = |x: &UvCurve| -> Result<[f64; 2], Error> { Ok(x.jet(x.axis().domain()[end])?[1]) };
        Ok(self.normalized(uv4(d(&c[0])?, d(&c[1])?)))
    }
}

struct Cells<'c> {
    a: &'c [NativeKnotCell],
    b: &'c [NativeKnotCell],
    nu: [usize; 2],
}
impl<'c> Cells<'c> {
    fn new(a: &'c [NativeKnotCell], b: &'c [NativeKnotCell], cx: &Context<'_>) -> Self {
        Self {
            a,
            b,
            nu: [cx.spans[0].len(), cx.spans[2].len()],
        }
    }
    fn get(&self, id: [KnotCellId; 2]) -> CellPair<'c> {
        [
            &self.a[id[0].v * self.nu[0] + id[0].u],
            &self.b[id[1].v * self.nu[1] + id[1].u],
        ]
    }
}

fn into_leg(cells: [KnotCellId; 2], r: RegularOpenBranch) -> Leg {
    Leg {
        cells,
        ends: [native(&r.start), native(&r.end)],
        curves: r.segments.into_iter().map(|s| [s.a, s.b]).collect(),
        start: r.start,
        end: r.end,
        restart_gap: 0.,
        min_angle: r.min_station_crossing_angle_deg,
        stations: r.samples.len(),
    }
}
fn reverse_endpoint(e: &mut RegularOpenEndpoint) {
    e.sample.tangent_uv = e.sample.tangent_uv.map(|x| -x);
    e.sample.sample.tangent_xyz = e.sample.sample.tangent_xyz.map(|x| -x);
}
impl Leg {
    fn reversed(mut self) -> Result<Self, Error> {
        self.curves.reverse();
        for c in &mut self.curves {
            *c = [c[0].reversed_bezier()?, c[1].reversed_bezier()?];
        }
        std::mem::swap(&mut self.start, &mut self.end);
        reverse_endpoint(&mut self.start);
        reverse_endpoint(&mut self.end);
        self.ends.swap(0, 1);
        Ok(self)
    }
}

/// A closing return found by the outward march.
struct Closure {
    normalized_gap: f64,
}

/// Walk cell to cell from an endpoint until an outer edge or a return to
/// the origin event.
fn march(
    cx: &Context<'_>,
    cells: &Cells<'_>,
    from: ([KnotCellId; 2], &RegularOpenEndpoint),
    origin: Option<([KnotCellId; 2], &RegularOpenEndpoint)>,
    budget: &mut usize,
    opts: &MulticellOptions,
    proof: LiftProof,
) -> Result<(Vec<Leg>, Option<Closure>), MulticellError> {
    let mut legs: Vec<Leg> = Vec::new();
    let mut at = from.0;
    let mut end = from.1.clone();
    while let Some((next, entry)) = cx.neighbour(at, &end.contacts) {
        let event = native(&end);
        if let Some((_, first)) = origin.filter(|(home, _)| *home == next) {
            let target = native(first);
            let uv = cx.distance4(event, target);
            let world = cx.world(event, target)?;
            let same_sides = entry.len() == first.contacts.len()
                && first.contacts.iter().all(|c| entry.contains(&c.axis));
            if uv <= EVENT_UV && world <= EVENT_WORLD && same_sides {
                if let Some(last) = legs.last_mut() {
                    last.ends[1] = target;
                }
                return Ok((legs, Some(Closure { normalized_gap: uv })));
            }
            if uv <= EVENT_AMBIGUOUS_UV {
                return Err(MulticellError::AmbiguousClosure {
                    normalized_gap: uv,
                    world_gap_mm: world,
                });
            }
        }
        if *budget == 0 {
            return Err(MulticellError::LegBudget {
                limit: opts.max_legs,
            });
        }
        *budget -= 1;
        let index = opts.max_legs - *budget;
        let [ca, cb] = cells.get(next);
        let traced = trace_regular_open_from_boundary(
            &ca.surface,
            &cb.surface,
            event,
            &entry,
            opts.trace,
            proof,
        )
        .map_err(|source| MulticellError::Leg {
            leg: index,
            cells: next,
            source,
        })?;
        let mut leg = into_leg(next, traced);
        let uv = cx.distance4(leg.ends[0], event);
        let world = cx.world(leg.ends[0], event)?;
        if uv > EVENT_UV || world > EVENT_WORLD {
            return Err(MulticellError::EventMismatch {
                event: index,
                normalized_gap: uv,
                world_gap_mm: world,
            });
        }
        leg.restart_gap = uv;
        leg.ends[0] = event;
        at = next;
        end = leg.end.clone();
        legs.push(leg);
    }
    Ok((legs, None))
}

/// Affine reparameterization onto [l,r] with a canonical end root. The
/// neighbouring control point moves by the same amount, which keeps the
/// end derivative; the result is certified again by the caller.
fn placed(
    c: &[UvCurve; 2],
    range: [f64; 2],
    ends: [Option<[f64; 4]>; 2],
) -> Result<[UvCurve; 2], Error> {
    let one = |side: usize| -> Result<UvCurve, Error> {
        let mut p = c[side].poles().to_vec();
        let last = p.len() - 1;
        for (e, (k, near)) in ends.iter().zip([(0, 1), (last, last - 1)]) {
            if let Some(e) = e {
                for x in 0..2 {
                    let v = e[2 * side + x];
                    p[near][x] += v - p[k][x];
                    p[k][x] = v;
                }
            }
        }
        let d = c[side].axis().degree();
        UvCurve::new(
            Axis::new(d, [vec![range[0]; d + 1], vec![range[1]; d + 1]].concat())?,
            p,
            c[side].weights().to_vec(),
        )
    };
    Ok([one(0)?, one(1)?])
}

fn turn(x: Point, y: Point) -> f64 {
    let d: f64 = x.into_iter().zip(y).map(|(a, b)| a * b).sum();
    norm(cross(x, y)).atan2(d).to_degrees()
}

fn assemble(
    cx: &Context<'_>,
    legs: Vec<Leg>,
    closure: Option<Closure>,
    tolerance_mm: f64,
    proof: LiftProof,
) -> Result<MulticellBranch, MulticellError> {
    let closed = closure.is_some();
    let mut out = MulticellBranch {
        closed,
        start: (!closed).then(|| legs[0].start.clone()),
        end: (!closed).then(|| legs[legs.len() - 1].end.clone()),
        legs: Vec::with_capacity(legs.len()),
        events: Vec::with_capacity(legs.len()),
        segments: Vec::new(),
        max_lift_gap_bound_mm: 0.,
        max_sample_gap_mm: 0.,
        max_smooth_join_gap: 0.,
        closure_normalized_gap: closure.map(|c| c.normalized_gap),
    };
    let mut cursor = 0.;
    let mut speed: Option<f64> = None;
    for leg in &legs {
        let begin = out.segments.len();
        // Cells have different widths, so equal chord speed inside each
        // cell is a jump globally. One affine factor per leg removes it.
        let first = cx.derivative(&leg.curves[0], 0)?;
        let length = dot4(first, first).sqrt();
        let factor = speed.map_or(1., |s| length / s);
        if !factor.is_finite() || factor <= 0. {
            return Err(Error::Singular.into());
        }
        let count = leg.curves.len();
        for (k, c) in leg.curves.iter().enumerate() {
            let [l, r] = c[0].axis().domain();
            let next = cursor + (r - l) * factor;
            if !(next.is_finite() && next > cursor) {
                return Err(Error::Singular.into());
            }
            let ends = [
                (k == 0).then_some(leg.ends[0]),
                (k + 1 == count).then_some(leg.ends[1]),
            ];
            let [a, b] = placed(c, [cursor, next], ends)?;
            let evidence =
                validate_paired_pcurves_with_proof(cx.a, cx.b, &a, &b, tolerance_mm, proof)
                    .map_err(|source| MulticellError::Certificate {
                        segment: out.segments.len(),
                        source,
                    })?;
            out.max_lift_gap_bound_mm = out.max_lift_gap_bound_mm.max(evidence.lift_gap_bound_mm);
            out.max_sample_gap_mm = out.max_sample_gap_mm.max(evidence.max_sample_gap_mm);
            out.segments.push(PairedPcurveSegment { a, b, evidence });
            cursor = next;
        }
        let last = cx.derivative(&leg.curves[count - 1], 1)?;
        speed = Some(dot4(last, last).sqrt() / factor);
        out.legs.push(MulticellLeg {
            cells: leg.cells,
            segments: [begin, out.segments.len()],
            min_station_crossing_angle_deg: leg.min_angle,
            stations: leg.stations,
        });
    }
    let n = out.segments.len();
    let mut next_leg = 1;
    for k in 1..=n {
        if k == n && !closed {
            break;
        }
        let j = k % n;
        let pair = |s: &PairedPcurveSegment| [s.a.clone(), s.b.clone()];
        let p = cx.derivative(&pair(&out.segments[k - 1]), 1)?;
        let mut q = cx.derivative(&pair(&out.segments[j]), 0)?;
        let size = dot4(p, p).sqrt();
        if k == n {
            // The seam of a loop may differ by one affine speed factor.
            let s = size / dot4(q, q).sqrt();
            q = q.map(|x| x * s);
        }
        let d: [f64; 4] = std::array::from_fn(|i| p[i] - q[i]);
        let relative_gap = dot4(d, d).sqrt() / size;
        if !relative_gap.is_finite() {
            return Err(Error::Singular.into());
        }
        let is_event = k == n || (next_leg < legs.len() && out.legs[next_leg].segments[0] == k);
        if !is_event {
            if relative_gap > JOIN_TOL {
                return Err(MulticellError::JoinDerivative {
                    segment: k - 1,
                    relative_gap,
                });
            }
            out.max_smooth_join_gap = out.max_smooth_join_gap.max(relative_gap);
            continue;
        }
        let (before, after) = (&legs[next_leg - 1], &legs[next_leg % legs.len()]);
        next_leg += 1;
        let (x, y) = (indices(before.cells), indices(after.cells));
        let crossed: [bool; 4] = std::array::from_fn(|i| x[i] != y[i]);
        let at = before.ends[1];
        let axes = axes4(cx.a, cx.b);
        let may_crease = (0..4).any(|i| {
            crossed[i]
                && axes[i].knots().iter().filter(|&&t| t == at[i]).count() >= axes[i].degree()
        });
        let joint = if relative_gap <= JOIN_TOL {
            out.max_smooth_join_gap = out.max_smooth_join_gap.max(relative_gap);
            KnotJoint::Smooth
        } else if may_crease {
            KnotJoint::Crease
        } else {
            return Err(MulticellError::JoinDerivative {
                segment: k - 1,
                relative_gap,
            });
        };
        let [xa, xb] = cx.lift(at)?;
        out.events.push(KnotEvent {
            native: at,
            crossed,
            joint,
            relative_derivative_gap: relative_gap,
            world_turn_deg: turn(
                before.end.sample.sample.tangent_xyz,
                after.start.sample.sample.tangent_xyz,
            ),
            world_gap_mm: distance(xa, xb),
            normalized_restart_gap: before.restart_gap.max(after.restart_gap),
        });
    }
    Ok(out)
}

fn leg_options(mut o: MulticellOptions) -> Result<MulticellOptions, MulticellError> {
    if !(1..=4096).contains(&o.max_legs)
        || !(1..=512).contains(&o.max_seeds_per_pair)
        || !o.trace.curves.tolerance_mm.is_finite()
    {
        return Err(MulticellError::InvalidInput);
    }
    o.trace.curves.tolerance_mm *= LEG_TOLERANCE;
    Ok(o)
}

fn trace(
    cx: &Context<'_>,
    cells: &Cells<'_>,
    home: [KnotCellId; 2],
    seed: [f64; 4],
    opts: &MulticellOptions,
    tolerance_mm: f64,
    proof: LiftProof,
) -> Result<MulticellBranch, MulticellError> {
    let [ca, cb] = cells.get(home);
    let first = trace_regular_open_surface_pair_with_proof(
        &ca.surface,
        &cb.surface,
        seed,
        opts.trace,
        proof,
    )
    .map_err(|source| MulticellError::Leg {
        leg: 0,
        cells: home,
        source,
    })?;
    let first = into_leg(home, first);
    let mut budget = opts.max_legs - 1;
    let (forward, closure) = march(
        cx,
        cells,
        (home, &first.end),
        Some((home, &first.start)),
        &mut budget,
        opts,
        proof,
    )?;
    let mut legs = Vec::new();
    if closure.is_none() {
        let (back, _) = march(
            cx,
            cells,
            (home, &first.start),
            None,
            &mut budget,
            opts,
            proof,
        )?;
        for leg in back.into_iter().rev() {
            legs.push(leg.reversed()?);
        }
    }
    legs.push(first);
    legs.extend(forward);
    assemble(cx, legs, closure, tolerance_mm, proof)
}

/// Trace the regular component through a nearby interior seed across all
/// original knot cells, to true outer edges or back onto itself. Both
/// supports stay untouched. Local transverse branch only: tangency, near
/// corners, and unmatched events are typed errors. A component lying
/// entirely inside one cell pair remains the existing closed tracer's.
pub fn trace_multicell_surface_pair(
    a: &Surface,
    b: &Surface,
    seed: [f64; 4],
    options: MulticellOptions,
) -> Result<MulticellBranch, MulticellError> {
    trace_multicell_surface_pair_with_proof(a, b, seed, options, LiftProof::Legacy)
}

pub(crate) fn trace_multicell_surface_pair_with_proof(
    a: &Surface,
    b: &Surface,
    seed: [f64; 4],
    options: MulticellOptions,
    proof: LiftProof,
) -> Result<MulticellBranch, MulticellError> {
    let tolerance_mm = options.trace.curves.tolerance_mm;
    let opts = leg_options(options)?;
    let cx = Context::new(a, b);
    let mut at = [0; 4];
    for i in 0..4 {
        let s = seed[i];
        let [l, h] = cx.domains[i];
        if !(l..=h).contains(&s) {
            return Err(MulticellError::InvalidInput);
        }
        at[i] = cx.spans[i]
            .iter()
            .position(|r| r[0] < s && s < r[1])
            .ok_or(MulticellError::SeedOnKnot)?;
    }
    let home = [
        KnotCellId { u: at[0], v: at[1] },
        KnotCellId { u: at[2], v: at[3] },
    ];
    let ca = super::native_knot_cells(a)?;
    let cb = super::native_knot_cells(b)?;
    trace(
        &cx,
        &Cells::new(&ca, &cb, &cx),
        home,
        seed,
        &opts,
        tolerance_mm,
        proof,
    )
}

/// Smallest normalized paired-UV distance from a root to one leg.
fn distance_to_leg(
    cx: &Context<'_>,
    branch: &MulticellBranch,
    leg: &MulticellLeg,
    p: [f64; 4],
) -> Result<f64, Error> {
    const COARSE: usize = 8;
    let mut best = f64::INFINITY;
    for s in &branch.segments[leg.segments[0]..leg.segments[1]] {
        let [l, r] = s.a.axis().domain();
        let at = |t: f64| -> Result<f64, Error> {
            Ok(cx.distance4(uv4(s.a.jet(t)?[0], s.b.jet(t)?[0]), p))
        };
        let step = (r - l) / COARSE as f64;
        let mut near = (f64::INFINITY, l);
        for k in 0..=COARSE {
            let t = if k == COARSE { r } else { l + step * k as f64 };
            let d = at(t)?;
            if d < near.0 {
                near = (d, t);
            }
        }
        // Only refine where the coarse station could still matter.
        if near.0 < best + step {
            let (mut x, mut y) = ((near.1 - step).max(l), (near.1 + step).min(r));
            for _ in 0..60 {
                let (m, n) = (x + (y - x) / 3., y - (y - x) / 3.);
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

/// Bounded automatic search over every original knot-cell pair not proven
/// separate. Seeds already lying on a certified branch are not retraced.
/// Coverage reports exactly which pairs were separated, crossed, or left
/// unresolved; branches found are never called the complete set.
pub fn discover_multicell_surface_pair(
    a: &Surface,
    b: &Surface,
    options: MulticellOptions,
) -> Result<MulticellDiscovery, MulticellError> {
    discover_multicell_surface_pair_with_proof(a, b, options, LiftProof::Legacy)
}

pub(crate) fn discover_multicell_surface_pair_with_proof(
    a: &Surface,
    b: &Surface,
    options: MulticellOptions,
    proof: LiftProof,
) -> Result<MulticellDiscovery, MulticellError> {
    let tolerance_mm = options.trace.curves.tolerance_mm;
    let opts = leg_options(options)?;
    let screen = screen_knot_cell_pairs(a, b, options.screen)?;
    let cx = Context::new(a, b);
    let mut branches: Vec<MulticellBranch> = Vec::new();
    let mut failures = Vec::new();
    let (mut seeds, mut repeated_seeds, mut untried_seeds) = (0, 0, 0);
    let mut exhausted = screen.state == CellPairScreenState::BudgetExhausted;
    {
        let cells = Cells::new(&screen.a_cells, &screen.b_cells, &cx);
        for record in screen.records.iter().filter(|r| !r.disposition.separated()) {
            let id = [record.a, record.b];
            let [ca, cb] = cells.get(id);
            let found = discover_surface_pair_seeds(&ca.surface, &cb.surface, opts.trace.seeds)?;
            exhausted |= found.status == SeedSearchStatus::BudgetExhausted;
            seeds += found.seeds.len();
            let mut tried = 0;
            for s in &found.seeds {
                let p = uv4(s.sample.a_uv, s.sample.b_uv);
                let mut known = false;
                for branch in &branches {
                    for leg in branch.legs.iter().filter(|l| l.cells == id) {
                        known |= distance_to_leg(&cx, branch, leg, p)? <= EVENT_UV;
                    }
                }
                if known {
                    repeated_seeds += 1;
                    continue;
                }
                if tried == opts.max_seeds_per_pair {
                    untried_seeds += 1;
                    exhausted = true;
                    continue;
                }
                tried += 1;
                match trace(&cx, &cells, id, p, &opts, tolerance_mm, proof) {
                    Ok(branch) => {
                        if branches.iter().any(|x| same_branch(&cx, x, &branch)) {
                            repeated_seeds += 1;
                        } else {
                            branches.push(branch);
                        }
                    }
                    Err(error) => {
                        exhausted |= matches!(
                            error,
                            MulticellError::LegBudget { .. }
                                | MulticellError::Leg {
                                    source: RegularOpenError::TraceIncomplete {
                                        status: LoopTraceStatus::BudgetExhausted,
                                        ..
                                    } | RegularOpenError::Curve(PcurveError::Budget { .. }),
                                    ..
                                }
                        );
                        failures.push(MulticellFailure {
                            cells: id,
                            seed: p,
                            error,
                        });
                    }
                }
            }
        }
    }
    let coverage: Vec<_> = screen
        .records
        .iter()
        .map(|r| {
            let on: Vec<_> = branches
                .iter()
                .enumerate()
                .filter(|(_, x)| x.legs.iter().any(|l| l.cells == [r.a, r.b]))
                .map(|(i, _)| i)
                .collect();
            match (&r.disposition, on.is_empty()) {
                (_, false) => CellPairCoverage::Traced { branches: on },
                (
                    CellPairDisposition::SeparatedHull
                    | CellPairDisposition::SeparatedSubdivided { .. },
                    true,
                ) => CellPairCoverage::Separated,
                _ => CellPairCoverage::Unresolved,
            }
        })
        .collect();
    let unresolved_pairs = coverage
        .iter()
        .filter(|c| **c == CellPairCoverage::Unresolved)
        .count();
    let status = if screen.state == CellPairScreenState::Separated {
        MulticellDiscoveryStatus::Separated
    } else if !branches.is_empty() {
        MulticellDiscoveryStatus::BranchesFound
    } else if exhausted {
        MulticellDiscoveryStatus::BudgetExhausted
    } else {
        MulticellDiscoveryStatus::Unresolved
    };
    Ok(MulticellDiscovery {
        status,
        screen,
        branches,
        coverage,
        unresolved_pairs,
        seeds,
        repeated_seeds,
        untried_seeds,
        failures,
    })
}

/// Identical cell path and matching canonical events or ends, in either
/// direction and from any starting leg of a loop.
fn same_branch(cx: &Context<'_>, x: &MulticellBranch, y: &MulticellBranch) -> bool {
    let nodes = |b: &MulticellBranch| -> Vec<[f64; 4]> {
        let mut v: Vec<_> = b.events.iter().map(|e| e.native).collect();
        v.extend([&b.start, &b.end].into_iter().flatten().map(native));
        v
    };
    let (p, q) = (nodes(x), nodes(y));
    x.closed == y.closed
        && x.legs.len() == y.legs.len()
        && x.legs
            .iter()
            .all(|l| y.legs.iter().any(|m| m.cells == l.cells))
        && p.iter()
            .all(|s| q.iter().any(|t| cx.distance4(*s, *t) <= EVENT_UV))
}
