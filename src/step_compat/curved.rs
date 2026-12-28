//! Guarded rational Bézier trim composition and monotone curved regions.
use super::{enum_is, list, reference, ImportedPcurve, StepCurve, StepError, StepFile, Value, R};
use crate::nurbs::Surface;
use crate::trim::{MonotoneTrimLoop, MonotoneTrimRegion, TrimLocation, UvCurve};
use crate::{Jet, Point};
use std::collections::BTreeMap;

pub(super) const MATCH_MM: f64 = 1e-9;
const MAX_COORD: f64 = 1e6;

fn choose(n: usize, k: usize) -> f64 {
    if k > n {
        return 0.0;
    }
    (0..k).fold(1.0, |v, i| v * (n - i) as f64 / (i + 1) as f64)
}

// Duplicate the UV row to reuse native rational knot insertion.
fn uv_strip(pc: &UvCurve) -> R<Surface> {
    let row: Vec<_> = pc.poles().iter().map(|&[u, v]| [u, v, 0.]).collect();
    Ok(Surface::new(
        pc.axis().clone(),
        crate::nurbs::Axis::new(1, vec![0., 0., 1., 1.])?,
        row.repeat(2),
        pc.weights().repeat(2),
    )?)
}

fn uv_span(strip: &Surface, start: f64, end: f64) -> R<UvCurve> {
    let part = crate::refine::restrict_surface(strip, [[start, end], [0., 1.]])?;
    let axis = part.axes().0;
    let n = axis.pole_count();
    Ok(UvCurve::new(
        axis.clone(),
        part.poles()[..n].iter().map(|q| [q[0], q[1]]).collect(),
        part.weights()[..n].to_vec(),
    )?)
}

fn bezier_arc(c: &UvCurve) -> bool {
    let n = c.axis().degree();
    (1..=3).contains(&n) && c.poles().len() == n + 1
}

// Multiply two Bernstein polynomials, without changing basis or
// sampling. All degrees are bounded by the caller to at most twelve.
fn product(a: &[f64], b: &[f64]) -> Vec<f64> {
    let m = a.len() - 1;
    let n = b.len() - 1;
    let mut out = vec![0.0; m + n + 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            out[i + j] += x * y * choose(m, i) * choose(n, j) / choose(m + n, i + j);
        }
    }
    out
}

// The degree-p tensor basis evaluated in homogeneous rational UV
// coordinates: binomial(p,i) U^i (W-U)^(p-i), and likewise for V.
fn homogeneous_basis(low: &[f64], high: &[f64], degree: usize) -> Vec<Vec<f64>> {
    (0..=degree)
        .map(|i| {
            let mut poly = vec![choose(degree, i)];
            for _ in 0..i {
                poly = product(&poly, high);
            }
            for _ in i..degree {
                poly = product(&poly, low);
            }
            poly
        })
        .collect()
}

/// Compose a single-span rational tensor surface with a rational UV
/// Bézier arc. A bounded homogeneous coefficient comparison establishes
/// a pointwise world-space discrepancy bound; no samples or refitting.
/// Diagnostic detail supplements, never replaces, the original STEP error.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TrimIssue {
    SourceSpanLimit,
    DepthLimit,
    PieceLimit,
    UnresolvedCut,
    CellValidation,
    BoundExceeded,
    Composition,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct TrimTrace {
    pub pcurve_id: u64,
    pub support_id: u64,
    pub uv_curve_id: u64,
    pub source_spans: usize,
    pub checked_cells: usize,
    pub max_depth: usize,
    /// None for an iso check or a failure before a finite comparison.
    pub max_bound_mm: Option<f64>,
    /// Current source parameter interval on failure.
    pub interval: Option<[f64; 2]>,
    pub failure: Option<TrimIssue>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct TrimAudit {
    pub edge_id: u64,
    pub surface_curve_id: u64,
    pub world_id: u64,
    pub trims: Vec<TrimTrace>,
    /// Surface-curve validation only. Vertex and winding checks require edge/face admission.
    pub result: Result<(), StepError>,
}

fn check_cell(
    s: &Surface,
    pc: &UvCurve,
    c: &StepCurve,
    curve_id: u64,
    trace: &mut TrimTrace,
) -> R<()> {
    trace.interval = Some(pc.axis().domain());
    trace.checked_cells += 1;
    let result = compare_cell(s, pc, c, curve_id, trace);
    if result.is_err() {
        trace.failure.get_or_insert(TrimIssue::CellValidation);
    } else {
        trace.interval = None;
    }
    result
}

fn compare_cell(
    s: &Surface,
    pc: &UvCurve,
    c: &StepCurve,
    curve_id: u64,
    trace: &mut TrimTrace,
) -> R<()> {
    let (u, v) = s.axes();
    let n = pc.axis().degree();
    let (du, dv) = (u.degree(), v.degree());
    let unsupported = StepError::UnsupportedEntity(curve_id);
    if !(1..=3).contains(&du)
        || !(1..=3).contains(&dv)
        || u.pole_count() != du + 1
        || v.pole_count() != dv + 1
        || !bezier_arc(pc)
    {
        return Err(unsupported);
    }
    let degree = (du + dv) * n;
    if degree > 12
        || c.axis().degree() != degree
        || c.axis().pole_count() != degree + 1
        || c.axis().domain() != pc.axis().domain()
    {
        return Err(unsupported);
    }
    let count = degree + 1;
    let domains = [u.domain(), v.domain()];
    let mut u_low = Vec::new();
    let mut u_high = Vec::new();
    let mut v_low = Vec::new();
    let mut v_high = Vec::new();
    for (&point, &w) in pc.poles().iter().zip(pc.weights()) {
        if !point
            .iter()
            .zip(domains)
            .all(|(&x, d)| x >= d[0] && x <= d[1])
        {
            return Err(StepError::Malformed);
        }
        let q: [f64; 2] =
            std::array::from_fn(|i| (point[i] - domains[i][0]) / (domains[i][1] - domains[i][0]));
        u_low.push(w * (1.0 - q[0]));
        u_high.push(w * q[0]);
        v_low.push(w * (1.0 - q[1]));
        v_high.push(w * q[1]);
    }
    let ub = homogeneous_basis(&u_low, &u_high, du);
    let vb = homogeneous_basis(&v_low, &v_high, dv);
    let poles = s.poles();
    let world = &c.surface.poles()[..count];
    if poles
        .iter()
        .chain(world)
        .flatten()
        .any(|x| x.abs() > MAX_COORD)
    {
        return Err(StepError::Limit);
    }
    let origin = poles[0];
    let mut numerators = vec![[0.0; 3]; count];
    let mut denominators = vec![0.0; count];
    for (j, v_poly) in vb.iter().enumerate() {
        for (i, u_poly) in ub.iter().enumerate() {
            let index = j * (du + 1) + i;
            let pole = poles[index];
            let weight = s.weights()[index];
            let basis = product(u_poly, v_poly);
            for (k, b) in basis.into_iter().enumerate() {
                let f = b * weight;
                denominators[k] += f;
                for (l, sum) in numerators[k].iter_mut().enumerate() {
                    *sum += f * (pole[l] - origin[l]);
                }
            }
        }
    }
    let mut pole_gap = 0.0_f64;
    let mut radius = 0.0_f64;
    let mut min_ratio = f64::INFINITY;
    let mut max_ratio = 0.0_f64;
    for (k, (&actual, &actual_weight)) in world.iter().zip(c.surface.weights()).enumerate() {
        let denominator = denominators[k];
        if !denominator.is_finite() || denominator <= 0.0 {
            return Err(StepError::Malformed);
        }
        let expected = numerators[k].map(|x| x / denominator);
        let actual: Point = std::array::from_fn(|i| actual[i] - origin[i]);
        let gap = (actual[0] - expected[0])
            .hypot(actual[1] - expected[1])
            .hypot(actual[2] - expected[2]);
        let r = expected[0].hypot(expected[1]).hypot(expected[2]);
        let ratio = actual_weight / denominator;
        if !gap.is_finite() || !r.is_finite() || !ratio.is_finite() || ratio <= 0.0 {
            return Err(StepError::Malformed);
        }
        pole_gap = pole_gap.max(gap);
        radius = radius.max(r);
        min_ratio = min_ratio.min(ratio);
        max_ratio = max_ratio.max(ratio);
    }
    // A positive rational Bernstein reweighting changes normalized
    // coefficients by at most (max/min - 1) in L1. Global scale cancels.
    let bound = pole_gap + radius * ((max_ratio - min_ratio) / min_ratio);
    if bound.is_finite() {
        trace.max_bound_mm = Some(trace.max_bound_mm.map_or(bound, |m| m.max(bound)));
    }
    if !bound.is_finite() || bound > MATCH_MM {
        trace.failure = Some(TrimIssue::BoundExceeded);
        return Err(StepError::Malformed);
    }
    Ok(())
}

// Select a native knot rectangle containing the entire positive-weight
// UV control hull. No inference from samples.
fn containing_span(axis: &crate::nurbs::Axis, pc: &UvCurve, k: usize) -> Option<[f64; 2]> {
    let lo = pc
        .poles()
        .iter()
        .map(|p| p[k])
        .fold(f64::INFINITY, f64::min);
    let hi = pc
        .poles()
        .iter()
        .map(|p| p[k])
        .fold(f64::NEG_INFINITY, f64::max);
    axis.knots()
        .windows(2)
        .find(|w| w[0] < w[1] && w[0] <= lo && hi <= w[1])
        .map(|w| [w[0], w[1]])
}

fn cell_for(s: &Surface, pc: &UvCurve) -> R<Option<Surface>> {
    let (u, v) = s.axes();
    let Some(ur) = containing_span(u, pc, 0) else {
        return Ok(None);
    };
    let Some(vr) = containing_span(v, pc, 1) else {
        return Ok(None);
    };
    Ok(Some(crate::refine::restrict_surface(s, [ur, vr])?))
}

// A candidate cut never establishes correspondence. Both children must
// independently pass full hull containment and homogeneous comparison.
fn crossing_cut(s: &Surface, arc: &UvCurve) -> Option<f64> {
    let [a, b] = arc.axis().domain();
    let poles = arc.poles();
    for (k, axis) in [s.axes().0, s.axes().1].into_iter().enumerate() {
        let first = poles[0][k];
        let last = poles.last()?[k];
        let Some(&line) = axis
            .knots()
            .iter()
            .find(|&&x| first.min(last) < x && x < first.max(last))
        else {
            continue;
        };
        let (mut lo, mut hi) = (a, b);
        for _ in 0..54 {
            let t = lo + (hi - lo) * 0.5;
            if !(lo < t && t < hi) {
                break;
            }
            let (left, _) = arc.split_bezier(t).ok()?;
            let x = left.poles().last()?[k];
            if x == line {
                return Some(t);
            }
            if (x < line) == (first < last) {
                lo = t;
            } else {
                hi = t;
            }
        }
        return None;
    }
    // Equal-side endpoints may hide multiple crossings or a tangency.
    let mid = a + (b - a) * 0.5;
    (a < mid && mid < b).then_some(mid)
}

fn split_budget(source_spans: usize) -> Result<usize, TrimIssue> {
    64usize
        .checked_sub(source_spans)
        .ok_or(TrimIssue::SourceSpanLimit)
}

fn allow_split(depth: usize, budget: usize) -> Result<(), TrimIssue> {
    if depth >= 12 {
        Err(TrimIssue::DepthLimit)
    } else if budget == 0 {
        Err(TrimIssue::PieceLimit)
    } else {
        Ok(())
    }
}

fn check_pieces(
    s: &Surface,
    arc: UvCurve,
    c: &StepCurve,
    id: u64,
    budget: &mut usize,
    trace: &mut TrimTrace,
) -> R<()> {
    let mut pending = vec![(arc, 0)];
    while let Some((piece, depth)) = pending.pop() {
        trace.interval = Some(piece.axis().domain());
        trace.max_depth = trace.max_depth.max(depth);
        if let Some(cell) = cell_for(s, &piece)? {
            let world = StepCurve {
                surface: crate::refine::restrict_surface(
                    &c.surface,
                    [piece.axis().domain(), [0., 1.]],
                )?,
            };
            check_cell(&cell, &piece, &world, id, trace)?;
        } else {
            if let Err(issue) = allow_split(depth, *budget) {
                trace.failure = Some(issue);
                return Err(StepError::UnsupportedEntity(id));
            }
            *budget -= 1;
            let t = crossing_cut(s, &piece).ok_or_else(|| {
                trace.failure = Some(TrimIssue::UnresolvedCut);
                StepError::UnsupportedEntity(id)
            })?;
            let (left, right) = piece.split_bezier(t)?;
            pending.push((right, depth + 1));
            pending.push((left, depth + 1));
        }
    }
    Ok(())
}

/// Validate a rational UV spline against the original 3D curve.
/// For crossings, both source knot vectors supply explicit candidate
/// parameters. Rational de Casteljau subdivision and positive-weight
/// control-hull containment certify each subarc belongs to one knot cell.
/// This avoids root guessing, approximate snapping, or sampled matching.
pub(super) fn check_bezier_composition(
    s: &Surface,
    p: &ImportedPcurve,
    c: &StepCurve,
    trace: &mut TrimTrace,
) -> R<()> {
    let pc = p.curve();
    let unsupported = StepError::UnsupportedEntity(p.curve_id());
    if !(1..=3).contains(&pc.axis().degree()) || pc.axis().domain() != c.axis().domain() {
        return Err(unsupported);
    }
    if bezier_arc(pc) {
        if let Some(cell) = cell_for(s, pc)? {
            trace.source_spans = 1;
            return check_cell(&cell, pc, c, p.curve_id(), trace);
        }
    }
    let (u, v) = s.axes();
    if !(1..=3).contains(&u.degree()) || !(1..=3).contains(&v.degree()) {
        return Err(unsupported);
    }
    let domains = [u.domain(), v.domain()];
    if pc
        .poles()
        .iter()
        .any(|p| p.iter().zip(domains).any(|(&x, d)| x < d[0] || x > d[1]))
    {
        return Err(StepError::Malformed);
    }
    let [lo, hi] = pc.axis().domain();
    let mut cuts: Vec<_> = c
        .axis()
        .knots()
        .iter()
        .copied()
        .filter(|&t| lo < t && t < hi)
        .collect();
    // Work on the common refinement without changing either source curve.
    cuts.extend(
        pc.axis()
            .knots()
            .iter()
            .copied()
            .filter(|&t| lo < t && t < hi),
    );
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    trace.source_spans = cuts.len() + 1;
    let mut budget = split_budget(trace.source_spans).map_err(|issue| {
        trace.failure = Some(issue);
        unsupported
    })?;
    cuts.push(hi);
    let strip = (!bezier_arc(pc)).then(|| uv_strip(pc)).transpose()?;
    let mut remaining = pc.clone();
    let mut start = lo;
    for end in cuts {
        let arc = if let Some(strip) = &strip {
            uv_span(strip, start, end)?
        } else if end == hi {
            remaining.clone()
        } else {
            let (left, right) = remaining.split_bezier(end)?;
            remaining = right;
            left
        };
        check_pieces(s, arc, c, p.curve_id(), &mut budget, trace)?;
        start = end;
    }
    Ok(())
}

// Native partial derivative order is not certified at an interior knot
// whose continuity is below that order. Point evaluation remains valid.
fn knot_guard(axis: &crate::nurbs::Axis, t: f64, order: usize) -> R<()> {
    let [a, b] = axis.domain();
    if order > 3 || !(a..=b).contains(&t) {
        return Err(StepError::Malformed);
    }
    if t > a && t < b {
        let m = axis.knots().iter().filter(|&&k| k == t).count();
        if m > 0 && axis.degree() - m < order {
            return Err(StepError::Malformed);
        }
    }
    Ok(())
}

/// Determine winding of a previously validated simple monotone loop.
/// A rightmost transverse crossing is upward for CCW. Reject uncertainty,
/// rather than using a sampled area or the control polygon as the trim.
fn ccw(loop_: &MonotoneTrimLoop) -> R<bool> {
    let domains = loop_.bounds();
    let normalize = |p: [f64; 2]| -> [f64; 2] {
        std::array::from_fn(|i| (p[i] - domains[i][0]) / (domains[i][1] - domains[i][0]))
    };
    let mut levels: Vec<_> = loop_
        .curves()
        .iter()
        .map(|c| normalize(c.poles()[0])[1])
        .collect();
    levels.sort_by(f64::total_cmp);
    let span = levels
        .windows(2)
        .max_by(|a, b| (a[1] - a[0]).total_cmp(&(b[1] - b[0])))
        .ok_or(StepError::Malformed)?;
    if span[1] - span[0] <= 1e-10 {
        return Err(StepError::Malformed);
    }
    let y = span[0] + 0.5 * (span[1] - span[0]);
    let mut crossings = Vec::new();
    for c in loop_.curves() {
        let a = normalize(c.poles()[0]);
        let b = normalize(c.poles()[c.poles().len() - 1]);
        if y <= a[1].min(b[1]) || y >= a[1].max(b[1]) {
            continue;
        }
        let up = b[1] > a[1];
        let [lo, hi] = c.axis().domain();
        let eval = |t: f64| -> R<[f64; 2]> {
            Ok(normalize(c.bezier_point(if t == 1.0 {
                hi
            } else {
                lo + t * (hi - lo)
            })?))
        };
        let (mut l, mut r) = (0.0, 1.0);
        for _ in 0..64 {
            let m = l + 0.5 * (r - l);
            if (eval(m)?[1] < y) == up {
                l = m;
            } else {
                r = m;
            }
        }
        let q = eval(l + 0.5 * (r - l))?;
        let min_weight = c.weights().iter().copied().fold(f64::INFINITY, f64::min);
        // Bound normalized rational coordinate derivative using quotient
        // rule and bounded positive weights; include arithmetic guard.
        let error =
            4.0 * c.axis().degree() as f64 / min_weight * (r - l + 8.0 * f64::EPSILON) + 1e-10;
        if !error.is_finite() || (q[1] - y).abs() > error {
            return Err(StepError::Malformed);
        }
        crossings.push((q[0] - error, q[0] + error, up));
    }
    if crossings.len() < 2 || crossings.len() % 2 != 0 {
        return Err(StepError::Malformed);
    }
    crossings.sort_by(|a, b| a.0.total_cmp(&b.0));
    let right = crossings[crossings.len() - 1];
    if crossings[..crossings.len() - 1]
        .iter()
        .any(|c| c.1 >= right.0)
    {
        return Err(StepError::Malformed);
    }
    Ok(right.2)
}

fn flag(v: &Value) -> R<bool> {
    if enum_is(v, "T") {
        Ok(true)
    } else if enum_is(v, "F") {
        Ok(false)
    } else {
        Err(StepError::Malformed)
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct CurvedNurbsFace {
    id: u64,
    support_id: u64,
    same_sense: bool,
    surface: Surface,
    domain: MonotoneTrimRegion,
    edges: BTreeMap<u64, (UvCurve, bool)>,
    /// Source vertices ordered by effective face traversal.
    pub(super) endpoints: BTreeMap<u64, (u64, u64)>,
}
impl CurvedNurbsFace {
    pub fn id(&self) -> u64 {
        self.id
    }
    pub fn support_id(&self) -> u64 {
        self.support_id
    }
    pub fn same_sense(&self) -> bool {
        self.same_sense
    }
    pub fn surface(&self) -> &Surface {
        &self.surface
    }
    pub fn domain(&self) -> &MonotoneTrimRegion {
        &self.domain
    }
    pub fn jet(&self, u: f64, v: f64) -> R<Jet> {
        self.jet_ordered(u, v, 3)
    }
    pub fn jet_ordered(&self, u: f64, v: f64, order: usize) -> R<Jet> {
        if self.domain.classify([u, v])? == TrimLocation::Outside {
            return Err(StepError::Malformed);
        }
        let (ua, va) = self.surface.axes();
        knot_guard(ua, u, order)?;
        knot_guard(va, v, order)?;
        Ok(self.surface.jet_ordered(u, v, order)?)
    }
    pub fn point(&self, u: f64, v: f64) -> R<Point> {
        Ok(self.jet_ordered(u, v, 0)?[0][0])
    }
    /// Original imported UV geometry, in source curve parameter order.
    pub fn boundary_source_uv(&self, edge: u64) -> R<&UvCurve> {
        Ok(&self
            .edges
            .get(&edge)
            .ok_or(StepError::MissingReference(edge))?
            .0)
    }
    /// Lift in normalized traversal; refuse ambiguous derivative orders
    /// at internal support knots, while retaining exact point evaluation.
    pub fn boundary_jet(&self, edge: u64, t: f64) -> R<[Point; 4]> {
        self.boundary_jet_ordered(edge, t, 3)
    }
    pub fn boundary_jet_ordered(&self, edge: u64, t: f64, order: usize) -> R<[Point; 4]> {
        if !(0.0..=1.0).contains(&t) || order > 3 {
            return Err(StepError::Malformed);
        }
        let (c, reversed) = self
            .edges
            .get(&edge)
            .ok_or(StepError::MissingReference(edge))?;
        let [a, b] = c.axis().domain();
        let (a, b) = if *reversed { (b, a) } else { (a, b) };
        let h = b - a;
        let u = if t == 1.0 { b } else { a + t * h };
        knot_guard(c.axis(), u, order)?;
        let uv = c.jet(u)?[0];
        let (ua, va) = self.surface.axes();
        for (k, axis) in [ua, va].into_iter().enumerate() {
            let constant = c.poles().iter().all(|p| p[k] == c.poles()[0][k]);
            knot_guard(axis, uv[k], if constant { 0 } else { order })?;
        }
        if order == 0 {
            return Ok([
                self.surface.jet_ordered(uv[0], uv[1], 0)?[0][0],
                [0.; 3],
                [0.; 3],
                [0.; 3],
            ]);
        }
        let mut j = c.lifted_jet(&self.surface, u)?;
        for (k, p) in j.iter_mut().enumerate().skip(1) {
            if k > order {
                *p = [0.; 3];
                continue;
            }
            for x in p {
                *x *= h.powi(k as i32);
            }
        }
        if !j.iter().flatten().all(|x| x.is_finite()) {
            return Err(StepError::Malformed);
        }
        Ok(j)
    }
}

pub(super) fn compare_edge(
    a: &CurvedNurbsFace,
    b: &CurvedNurbsFace,
    edge_id: u64,
) -> R<([bool; 2], f64, f64)> {
    if a.support_id == b.support_id {
        return Err(StepError::UnsupportedEntity(b.id));
    }
    let reversed = [a.edges[&edge_id].1, b.edges[&edge_id].1];
    if reversed[0] == reversed[1] {
        return Err(StepError::Malformed);
    }
    let gap_bound_mm = 2. * MATCH_MM;
    let mut max_sample_gap_mm = 0_f64;
    for i in 0..=20 {
        let p = a.boundary_jet_ordered(edge_id, f64::from(i) / 20., 0)?[0];
        let q = b.boundary_jet_ordered(edge_id, f64::from(20 - i) / 20., 0)?[0];
        let gap = (p[0] - q[0]).hypot(p[1] - q[1]).hypot(p[2] - q[2]);
        if !gap.is_finite() || gap > gap_bound_mm {
            return Err(StepError::Malformed);
        }
        max_sample_gap_mm = max_sample_gap_mm.max(gap);
    }
    Ok((reversed, gap_bound_mm, max_sample_gap_mm))
}

/// One common source edge. This positional check makes no G1-G3 claim.
#[derive(Debug, Clone, PartialEq)]
pub struct CurvedAdjacency {
    pub face_ids: [u64; 2],
    pub support_ids: [u64; 2],
    pub edge_id: u64,
    /// Per-face traversal relative to the original 3D curve.
    pub reversed: [bool; 2],
    /// Sum of the two admitted pointwise tolerances in mm.
    pub gap_bound_mm: f64,
    /// Largest observed separation at 21 equally spaced edge parameters.
    pub max_sample_gap_mm: f64,
}

impl StepFile {
    /// Require exactly one shared topological edge on distinct supports.
    /// Each pcurve must already match the same world curve over its full domain.
    pub fn curved_adjacency(&self, first: u64, second: u64) -> R<CurvedAdjacency> {
        if first == second {
            return Err(StepError::Malformed);
        }
        let a = self.curved_nurbs_face(first)?;
        let b = self.curved_nurbs_face(second)?;
        if a.support_id == b.support_id {
            return Err(StepError::UnsupportedEntity(second));
        }
        let mut shared = a.edges.keys().filter(|id| b.edges.contains_key(id));
        let &edge_id = shared.next().ok_or(StepError::Malformed)?;
        if shared.next().is_some() {
            return Err(StepError::UnsupportedEntity(second));
        }
        let (reversed, gap_bound_mm, max_sample_gap_mm) = compare_edge(&a, &b, edge_id)?;
        Ok(CurvedAdjacency {
            face_ids: [first, second],
            support_ids: [a.support_id, b.support_id],
            edge_id,
            reversed,
            gap_bound_mm,
            max_sample_gap_mm,
        })
    }
}

impl StepFile {
    /// Exact original NURBS support with monotone rational trim arcs.
    /// Explicit face orientation and separated holes; no refitting or healing.
    pub fn curved_nurbs_face(&self, id: u64) -> R<CurvedNurbsFace> {
        let a = self.simple(id, "ADVANCED_FACE", 4)?;
        let support_id = reference(&a[2])?;
        let surface = self.surface(support_id)?;
        let same_sense = flag(&a[3])?;
        let bounds = list(&a[1])?;
        if !(1..=17).contains(&bounds.len()) {
            return Err(StepError::Limit);
        }
        let (u, v) = surface.axes();
        let domains = [u.domain(), v.domain()];
        let mut outer = None;
        let mut holes = Vec::new();
        let mut edges = BTreeMap::new();
        let mut endpoints = BTreeMap::new();
        for bound in bounds {
            let bid = reference(bound)?;
            let is_outer = self.get(bid)?.args("FACE_OUTER_BOUND").is_some();
            let b = self.simple(
                bid,
                if is_outer {
                    "FACE_OUTER_BOUND"
                } else {
                    "FACE_BOUND"
                },
                3,
            )?;
            let mut oriented = self.edge_loop(reference(&b[1])?)?;
            if !(3..=64).contains(&oriented.len()) {
                return Err(StepError::Limit);
            }
            if !flag(&b[2])? {
                oriented.reverse();
                for e in &mut oriented {
                    e.orientation = !e.orientation;
                }
            }
            let mut arcs = Vec::new();
            for e in oriented {
                if edges.len() >= 256 {
                    return Err(StepError::Limit);
                }
                let edge = self.edge(e.edge)?;
                endpoints.insert(
                    e.edge,
                    if e.orientation {
                        (edge.start, edge.end)
                    } else {
                        (edge.end, edge.start)
                    },
                );
                let sc = self.surface_curve(edge.geometry)?;
                let mut pc = None;
                for &pid in sc.pcurve_ids() {
                    let p = self.pcurve(pid)?;
                    if p.support_id() == support_id {
                        pc = Some(p);
                    }
                }
                let p = pc.ok_or(StepError::UnsupportedEntity(edge.geometry))?;
                let c = p.curve();
                let reversed = edge.same_sense != e.orientation;
                if edges.insert(e.edge, (c.clone(), reversed)).is_some() {
                    return Err(StepError::Malformed);
                }
                if bezier_arc(c) {
                    arcs.push(if reversed {
                        c.reversed_bezier()?
                    } else {
                        c.clone()
                    });
                    continue;
                }
                let spans: Vec<_> = c
                    .axis()
                    .knots()
                    .windows(2)
                    .filter(|w| w[0] < w[1])
                    .collect();
                if !(1..=3).contains(&c.axis().degree()) || spans.len() > 64 {
                    return Err(StepError::UnsupportedEntity(p.curve_id()));
                }
                let strip = uv_strip(c)?;
                let first = arcs.len();
                for span in spans {
                    let arc = uv_span(&strip, span[0], span[1])?;
                    arcs.push(if reversed {
                        arc.reversed_bezier()?
                    } else {
                        arc
                    });
                }
                if reversed {
                    arcs[first..].reverse();
                }
            }
            let loop_ = MonotoneTrimLoop::new(domains, arcs)?;
            if ccw(&loop_)? != (is_outer == same_sense) {
                return Err(StepError::Malformed);
            }
            if is_outer {
                if outer.replace(loop_).is_some() {
                    return Err(StepError::Malformed);
                }
            } else {
                holes.push(loop_);
            }
        }
        let domain = MonotoneTrimRegion::new(outer.ok_or(StepError::Malformed)?, holes)?;
        Ok(CurvedNurbsFace {
            id,
            support_id,
            same_sense,
            surface,
            domain,
            edges,
            endpoints,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::nurbs::Axis;

    #[test]
    fn exhausted_partition_budget_rejects_before_subdivision() {
        let linear = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
        let arc = UvCurve::new(linear.clone(), vec![[0., 0.], [1., 1.]], vec![1.; 2]).unwrap();
        let support = Surface::new(
            Axis::new(1, vec![0., 0., 0.5, 1., 1.]).unwrap(),
            linear,
            vec![[0.; 3]; 6],
            vec![1.; 6],
        )
        .unwrap();
        let world = StepCurve {
            surface: uv_strip(&arc).unwrap(),
        };
        let mut trace = TrimTrace::default();
        let mut budget = 0;
        assert!(matches!(
            check_pieces(&support, arc, &world, 17, &mut budget, &mut trace),
            Err(StepError::UnsupportedEntity(17))
        ));
        assert_eq!(trace.failure, Some(TrimIssue::PieceLimit));
    }

    #[test]
    fn source_span_budget_boundary() {
        assert_eq!(split_budget(63), Ok(1));
        assert_eq!(split_budget(64), Ok(0));
        assert_eq!(split_budget(65), Err(TrimIssue::SourceSpanLimit));
    }

    #[test]
    fn subdivision_depth_boundary() {
        assert_eq!(allow_split(11, 1), Ok(()));
        assert_eq!(allow_split(12, 1), Err(TrimIssue::DepthLimit));
        assert_eq!(allow_split(13, 1), Err(TrimIssue::DepthLimit));
        assert_eq!(allow_split(12, 0), Err(TrimIssue::DepthLimit));
        assert_eq!(allow_split(11, 0), Err(TrimIssue::PieceLimit));
    }

    #[test]
    fn unresolved_crossing_reports_original_interval() {
        let linear = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
        let arc = UvCurve::new(linear.clone(), vec![[0., 0.], [1., 1.]], vec![1.; 2]).unwrap();
        // This knot cannot be reached within 54 midpoint iterations.
        let support = Surface::new(
            Axis::new(1, vec![0., 0., 2f64.powi(-55), 1., 1.]).unwrap(),
            linear,
            vec![[0.; 3]; 6],
            vec![1.; 6],
        )
        .unwrap();
        let world = StepCurve {
            surface: uv_strip(&arc).unwrap(),
        };
        let mut trace = TrimTrace::default();
        let mut budget = 63;
        assert_eq!(
            check_pieces(&support, arc, &world, 17, &mut budget, &mut trace),
            Err(StepError::UnsupportedEntity(17))
        );
        assert_eq!(trace.failure, Some(TrimIssue::UnresolvedCut));
        assert_eq!(trace.interval, Some([0., 1.]));
        assert_eq!(trace.max_bound_mm, None);
    }
}
