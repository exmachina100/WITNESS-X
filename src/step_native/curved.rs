//! Guarded rational Bézier trim composition and monotone curved regions.
use super::{enum_is, list, reference, ImportedPcurve, StepCurve, StepError, StepFile, Value, R};
use crate::nurbs::Surface;
use crate::trim::{MonotoneTrimLoop, MonotoneTrimRegion, TrimLocation, UvCurve};
use crate::{Jet, Point};
use std::collections::BTreeMap;

const MATCH_MM: f64 = 1e-9;
const MAX_COORD: f64 = 1e6;

fn choose(n: usize, k: usize) -> f64 {
    if k > n {
        return 0.0;
    }
    (0..k).fold(1.0, |v, i| v * (n - i) as f64 / (i + 1) as f64)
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
fn check_cell(s: &Surface, pc: &UvCurve, c: &StepCurve, curve_id: u64) -> R<()> {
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
    if !bound.is_finite() || bound > MATCH_MM {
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

/// Extract native UV Bézier pieces without altering the source curve.
fn uv_pieces(pc: &UvCurve, id: u64) -> R<Vec<UvCurve>> {
    let n = pc.axis().degree();
    if !(1..=3).contains(&n) {
        return Err(StepError::UnsupportedEntity(id));
    }
    if bezier_arc(pc) {
        return Ok(vec![pc.clone()]);
    }
    let cuts: Vec<_> = pc
        .axis()
        .knots()
        .windows(2)
        .filter(|w| w[0] < w[1])
        .map(|w| w[1])
        .collect();
    if cuts.len() > 64 {
        return Err(StepError::Limit);
    }
    let points: Vec<_> = pc.poles().iter().map(|p| [p[0], p[1], 0.]).collect();
    let mut poles = points.clone();
    poles.extend(points);
    let mut weights = pc.weights().to_vec();
    weights.extend_from_slice(pc.weights());
    let mut strip = Surface::new(
        pc.axis().clone(),
        crate::nurbs::Axis::new(1, vec![0., 0., 1., 1.])?,
        poles,
        weights,
    )?;
    let mut result = Vec::new();
    let hi = pc.axis().domain()[1];
    for end in cuts {
        let piece = if end == hi {
            strip.clone()
        } else {
            let (left, right) =
                crate::refine::split_surface(&strip, crate::refine::Direction::U, end)?;
            strip = right;
            left
        };
        let axis = piece.axes().0.clone();
        if axis.pole_count() != n + 1 {
            return Err(StepError::Malformed);
        }
        result.push(UvCurve::new(
            axis,
            piece.poles()[..n + 1]
                .iter()
                .map(|p| [p[0], p[1]])
                .collect(),
            piece.weights()[..n + 1].to_vec(),
        )?);
    }
    if result
        .windows(2)
        .any(|w| w[0].poles().last() != w[1].poles().first())
    {
        return Err(StepError::Malformed);
    }
    Ok(result)
}

/// Validate every source UV span against the corresponding source world
/// interval, retaining the original source knots and topological edge.
pub(super) fn check_bezier_composition(s: &Surface, p: &ImportedPcurve, c: &StepCurve) -> R<()> {
    let pc = p.curve();
    if pc.axis().domain() != c.axis().domain() {
        return Err(StepError::Malformed);
    }
    if bezier_arc(pc) {
        return check_arc_composition(s, pc, c, p.curve_id());
    }
    for arc in uv_pieces(pc, p.curve_id())? {
        let world = StepCurve {
            surface: crate::refine::restrict_surface(&c.surface, [arc.axis().domain(), [0., 1.]])?,
        };
        check_arc_composition(s, &arc, &world, p.curve_id())?;
    }
    Ok(())
}

/// Validate a single-span UV Bézier arc against the original 3D curve.
/// For crossings, the source 3D internal knots supply explicit candidate
/// parameters. Rational de Casteljau subdivision and positive-weight
/// control-hull containment certify each subarc belongs to one knot cell.
/// This avoids root guessing, approximate snapping, or sampled matching.
fn check_arc_composition(s: &Surface, pc: &UvCurve, c: &StepCurve, curve_id: u64) -> R<()> {
    let unsupported = StepError::UnsupportedEntity(curve_id);
    if !bezier_arc(pc) || pc.axis().domain() != c.axis().domain() {
        return Err(unsupported);
    }
    if let Some(cell) = cell_for(s, pc)? {
        return check_cell(&cell, pc, c, curve_id);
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
    cuts.dedup();
    if cuts.is_empty() || cuts.len() > 63 {
        return Err(unsupported);
    }
    cuts.push(hi);
    let mut remaining = pc.clone();
    let mut start = lo;
    for end in cuts {
        let arc = if end == hi {
            remaining.clone()
        } else {
            let (left, right) = remaining.split_bezier(end)?;
            remaining = right;
            left
        };
        let cell = cell_for(s, &arc)?.ok_or(StepError::UnsupportedEntity(curve_id))?;
        let world = StepCurve {
            surface: crate::refine::restrict_surface(&c.surface, [[start, end], [0., 1.]])?,
        };
        check_cell(&cell, &arc, &world, curve_id)?;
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
        let (c, forward) = self
            .edges
            .get(&edge)
            .ok_or(StepError::MissingReference(edge))?;
        let [a, b] = c.axis().domain();
        let h = if *forward { b - a } else { a - b };
        let u = if *forward {
            if t == 1.0 {
                b
            } else {
                a + t * h
            }
        } else if t == 1.0 {
            a
        } else {
            b + t * h
        };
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
                let forward = edge.same_sense == e.orientation;
                let pieces = uv_pieces(c, p.curve_id())?;
                if arcs.len() + pieces.len() > 64 {
                    return Err(StepError::Limit);
                }
                if edges.insert(e.edge, (c.clone(), forward)).is_some() {
                    return Err(StepError::Malformed);
                }
                if forward {
                    arcs.extend(pieces);
                } else {
                    for piece in pieces.iter().rev() {
                        arcs.push(piece.reversed_bezier()?);
                    }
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
        })
    }
}
