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

/// Compose the original rational bilinear surface with a rational UV
/// Bézier arc in homogeneous Bernstein coefficients. Positive weights
/// allow a global coefficient-based world-space discrepancy bound.
pub(super) fn check_bilinear(s: &Surface, p: &ImportedPcurve, c: &StepCurve) -> R<()> {
    let (u, v) = s.axes();
    let pc = p.curve();
    let n = pc.axis().degree();
    let unsupported = StepError::UnsupportedEntity(p.curve_id());
    if u.degree() != 1
        || v.degree() != 1
        || u.pole_count() != 2
        || v.pole_count() != 2
        || !bezier_arc(pc)
    {
        return Err(unsupported);
    }
    let count = 2 * n + 1;
    if c.axis().degree() != 2 * n
        || c.axis().pole_count() != count
        || c.axis().domain() != pc.axis().domain()
    {
        return Err(unsupported);
    }
    let domains = [u.domain(), v.domain()];
    let mut uv = Vec::new();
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
        // Two nonnegative homogeneous Bernstein coordinate pairs.
        uv.push(([w * (1.0 - q[0]), w * q[0]], [w * (1.0 - q[1]), w * q[1]]));
    }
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
    let mut pole_gap = 0.0_f64;
    let mut radius = 0.0_f64;
    let mut min_ratio = f64::INFINITY;
    let mut max_ratio = 0.0_f64;
    for (k, (&actual, &actual_weight)) in world.iter().zip(c.surface.weights()).enumerate() {
        let mut numerator = [0.0; 3];
        let mut denominator = 0.0;
        for i in k.saturating_sub(n)..=k.min(n) {
            let j = k - i;
            let factor = choose(n, i) * choose(n, j) / choose(2 * n, k);
            for (index, (&pole, &w)) in poles.iter().zip(s.weights()).enumerate() {
                let f = factor * uv[i].0[index % 2] * uv[j].1[index / 2] * w;
                denominator += f;
                for (l, sum) in numerator.iter_mut().enumerate() {
                    *sum += f * (pole[l] - origin[l]);
                }
            }
        }
        if !denominator.is_finite() || denominator <= 0.0 {
            return Err(StepError::Malformed);
        }
        let expected = numerator.map(|x| x / denominator);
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
    // Reweighting a positive rational Bernstein convex combination changes
    // its normalized coefficients by at most (max/min - 1) in L1.
    // Apply this to the local-origin control hull; global weight scale cancels.
    let bound = pole_gap + radius * ((max_ratio - min_ratio) / min_ratio);
    if !bound.is_finite() || bound > MATCH_MM {
        return Err(StepError::Malformed);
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
    edges: BTreeMap<u64, UvCurve>,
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
        if self.domain.classify([u, v])? == TrimLocation::Outside {
            return Err(StepError::Malformed);
        }
        Ok(self.surface.jet(u, v)?)
    }
    pub fn point(&self, u: f64, v: f64) -> R<Point> {
        Ok(self.jet(u, v)?[0][0])
    }
    /// Lift the original pcurve with derivatives in normalized face traversal.
    pub fn boundary_jet(&self, edge: u64, t: f64) -> R<[Point; 4]> {
        if !(0.0..=1.0).contains(&t) {
            return Err(StepError::Malformed);
        }
        let c = self
            .edges
            .get(&edge)
            .ok_or(StepError::MissingReference(edge))?;
        let [a, b] = c.axis().domain();
        let h = b - a;
        let u = if t == 1.0 { b } else { a + t * h };
        let mut j = c.lifted_jet(&self.surface, u)?;
        for (k, p) in j.iter_mut().enumerate().skip(1) {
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
                if !bezier_arc(c) {
                    return Err(StepError::UnsupportedEntity(p.curve_id()));
                }
                let c = if edge.same_sense == e.orientation {
                    c.clone()
                } else {
                    c.reversed_bezier()?
                };
                if edges.insert(e.edge, c.clone()).is_some() {
                    return Err(StepError::Malformed);
                }
                arcs.push(c);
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
