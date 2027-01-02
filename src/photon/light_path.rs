//! PHOTON-020: bounded secondary light-leg visibility on actual native
//! single-cell polynomial fast path and bounded multispan exact affine
//! rational projected graphs with exact trim profiles.
use super::{
    camera_rational_chart::{certify_secondary_affine_chart, SecondaryAffineChart},
    connected::polynomial_cell,
    evaluate_light_bar, map_trimmed_camera_stroke,
    protected_trim_mode::conic_zero_coefficients,
    CameraStrokeRequest, NativeTrimmedPhotonPanel, TrimmedStrokeError,
};
use crate::{trim::FreeTrimRegion, Error, Point};
use std::collections::BTreeSet;

const LIMIT: f64 = 1e6;
const RAY_GAP_MM: f64 = 1e-7;
const SUBDIVISION_BUDGET: usize = 16_384;
const MAX_DEPTH: usize = 48;

#[derive(Clone, Debug, PartialEq)]
pub struct LightPathIntersection {
    pub source_id: String,
    /// Directed enclosing fraction of the finite segment, not a raw ray.
    pub segment_fraction: [f64; 2],
    pub native_uv_box: [[f64; 2]; 2],
    pub world_box_mm: [[f64; 2]; 3],
}
#[derive(Clone, Debug, PartialEq)]
pub enum LightPathVisibility {
    Clear {
        through_apertures: Vec<LightPathIntersection>,
    },
    /// At least one rigorously bracketed material contact; blocker is
    /// deterministic in supplied panel order, not claimed nearest.
    Blocked { blocker: LightPathIntersection },
}
#[derive(Clone, Debug, PartialEq)]
pub enum LightPathError {
    InvalidRequest,
    UnsupportedSupport {
        source_id: String,
    },
    Unresolved {
        source_id: String,
        segment_fraction: [f64; 2],
    },
    Primary(TrimmedStrokeError),
    Optics(Error),
}
impl std::fmt::Display for LightPathError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "PHOTON light leg: {self:?}")
    }
}
impl std::error::Error for LightPathError {}
type R<T> = Result<T, LightPathError>;

#[derive(Clone, Debug, PartialEq)]
pub struct LightPathAudit {
    pub source_id: String,
    pub native_uv: [f64; 2],
    pub correspondence_gap_mm: f64,
    pub desired: LightPathVisibility,
    pub correspondence: LightPathVisibility,
}
#[derive(Clone, Copy, Debug)]
struct I {
    lo: f64,
    hi: f64,
}
impl I {
    fn exact(v: f64) -> Self {
        Self { lo: v, hi: v }
    }
    fn bound(self) -> [f64; 2] {
        [self.lo, self.hi]
    }
    fn finite(self) -> bool {
        self.lo.is_finite() && self.hi.is_finite() && self.lo <= self.hi
    }
    fn add(self, b: Self) -> Self {
        Self {
            lo: (self.lo + b.lo).next_down(),
            hi: (self.hi + b.hi).next_up(),
        }
    }
    fn sub(self, b: Self) -> Self {
        Self {
            lo: (self.lo - b.hi).next_down(),
            hi: (self.hi - b.lo).next_up(),
        }
    }
    fn mul(self, b: Self) -> Self {
        let a = [
            self.lo * b.lo,
            self.lo * b.hi,
            self.hi * b.lo,
            self.hi * b.hi,
        ];
        Self {
            lo: a.iter().copied().fold(f64::INFINITY, f64::min).next_down(),
            hi: a
                .iter()
                .copied()
                .fold(f64::NEG_INFINITY, f64::max)
                .next_up(),
        }
    }
    fn div(self, b: Self) -> Option<Self> {
        if !b.finite() || b.lo <= 0. && b.hi >= 0. {
            return None;
        }
        let a = [
            self.lo / b.lo,
            self.lo / b.hi,
            self.hi / b.lo,
            self.hi / b.hi,
        ];
        let q = Self {
            lo: a.iter().copied().fold(f64::INFINITY, f64::min).next_down(),
            hi: a
                .iter()
                .copied()
                .fold(f64::NEG_INFINITY, f64::max)
                .next_up(),
        };
        q.finite().then_some(q)
    }
    fn abs_upper(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }
    fn square(self) -> Self {
        let hi = self.abs_upper();
        let lo = if self.lo <= 0. && self.hi >= 0. {
            0.
        } else {
            self.lo.abs().min(self.hi.abs())
        };
        Self {
            lo: (lo * lo).next_down().max(0.),
            hi: (hi * hi).next_up(),
        }
    }
    fn sign(self) -> Option<bool> {
        if self.lo > 0. {
            Some(true)
        } else if self.hi < 0. {
            Some(false)
        } else {
            None
        }
    }
    fn strictly_in_unit(self) -> bool {
        self.lo > 0. && self.hi < 1.
    }
    fn clipped_unit(self) -> Option<Self> {
        let q = Self {
            lo: self.lo.max(0.),
            hi: self.hi.min(1.),
        };
        q.finite().then_some(q)
    }
}
fn bounded(p: Point) -> bool {
    p.iter().all(|a| a.is_finite() && a.abs() <= LIMIT)
}
// Error-free difference of bounded normal binary64 operands.
fn exact_difference(a: f64, b: f64) -> Option<f64> {
    let q = a - b;
    let bp = q - a;
    let e = (a - (q - bp)) + (-b - bp);
    (e == 0. && q.is_finite() && [a, b, q].iter().all(|v| *v == 0. || v.abs() >= 1e-200))
        .then_some(q)
}
fn blend(a: I, b: I, t: I) -> I {
    let q = a.mul(I::exact(1.).sub(t)).add(b.mul(t));
    // Convexity of true Bezier blend for all t in [0,1].
    I {
        lo: q.lo.max(a.lo.min(b.lo)),
        hi: q.hi.min(a.hi.max(b.hi)),
    }
}
fn casteljau(mut row: Vec<I>, t: I) -> I {
    for n in (1..row.len()).rev() {
        for k in 0..n {
            row[k] = blend(row[k], row[k + 1], t);
        }
    }
    row[0]
}
struct Chart<'a> {
    panel: &'a NativeTrimmedPhotonPanel,
    xy: [[f64; 2]; 2],
    extent: [f64; 2],
    derivative_bound: [f64; 2],
    hole: bool,
    secondary: Option<SecondaryAffineChart>,
}
fn outer_unit(region: &FreeTrimRegion) -> bool {
    let Some(outer) = region.loops().first() else {
        return false;
    };
    if outer.len() != 4 {
        return false;
    }
    let corners = [[0., 0.], [1., 0.], [1., 1.], [0., 1.]];
    let mut seen = [false; 4];
    for arc in outer {
        if arc.axis().degree() != 1 || arc.poles().len() != 2 {
            return false;
        }
        let Some(a) = corners.iter().position(|p| p == &arc.poles()[0]) else {
            return false;
        };
        let Some(b) = corners.iter().position(|p| p == &arc.poles()[1]) else {
            return false;
        };
        if seen[a] || !((a + 1) % 4 == b || (b + 1) % 4 == a) {
            return false;
        }
        seen[a] = true;
    }
    seen.into_iter().all(|b| b)
}
fn exact_hole(region: &FreeTrimRegion) -> bool {
    let [_, ring] = region.loops() else {
        return false;
    };
    if conic_zero_coefficients(region) != Some(20) {
        return false;
    }
    // The four exact cardinal endpoints and respective quadrant hulls
    // prove a single complete circle, not merely points on that circle.
    let cardinal = [[0.75, 0.5], [0.5, 0.75], [0.25, 0.5], [0.5, 0.25]];
    let mut seen = [false; 4];
    let mut quadrants = BTreeSet::new();
    for arc in ring {
        let Some(a) = cardinal.iter().position(|p| p == &arc.poles()[0]) else {
            return false;
        };
        let Some(b) = cardinal.iter().position(|p| p == &arc.poles()[2]) else {
            return false;
        };
        if seen[a] || !((a + 1) % 4 == b || (b + 1) % 4 == a) {
            return false;
        }
        seen[a] = true;
        let k = if (a + 1) % 4 == b { a } else { b };
        if !quadrants.insert(k) {
            return false;
        }
        for p in arc.poles() {
            let x = p[0] - 0.5;
            let y = p[1] - 0.5;
            if match k {
                0 => x < 0. || y < 0.,
                1 => x > 0. || y < 0.,
                2 => x > 0. || y > 0.,
                _ => x < 0. || y > 0.,
            } {
                return false;
            }
        }
    }
    seen.into_iter().all(|b| b) && quadrants.len() == 4
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum TrimBox {
    Material,
    Aperture,
    Boundary,
}
impl<'a> Chart<'a> {
    fn new(panel: &'a NativeTrimmedPhotonPanel) -> Option<Self> {
        Self::new_single(panel).or_else(|| {
            if !outer_unit(&panel.region) {
                return None;
            }
            let hole = match panel.region.loops().len() {
                1 => false,
                2 if exact_hole(&panel.region) => true,
                _ => return None,
            };
            let secondary = certify_secondary_affine_chart(panel.region.surface())?;
            Some(Self {
                panel,
                xy: secondary.xy,
                extent: secondary.extent,
                derivative_bound: secondary.slope,
                hole,
                secondary: Some(secondary),
            })
        })
    }
    fn new_single(panel: &'a NativeTrimmedPhotonPanel) -> Option<Self> {
        let s = panel.region.surface();
        let (u, v) = s.axes();
        if !polynomial_cell(s)
            || [u, v].iter().any(|a| {
                a.degree() == 0
                    || a.domain() != [0., 1.]
                    || a.knots()[..=a.degree()].iter().any(|q| *q != 0.)
                    || a.knots()[a.degree() + 1..].iter().any(|q| *q != 1.)
            })
            || s.poles().iter().any(|p| !bounded(*p))
            || !outer_unit(&panel.region)
        {
            return None;
        }
        let hole = match panel.region.loops().len() {
            1 => false,
            2 if exact_hole(&panel.region) => true,
            _ => return None,
        };
        let (nu, nv) = (u.pole_count(), v.pole_count());
        let p = s.poles();
        let xs = (0..nu).map(|i| p[i][0]).collect::<Vec<_>>();
        let ys = (0..nv).map(|j| p[j * nu][1]).collect::<Vec<_>>();
        let grid = |g: &[f64]| -> Option<([f64; 2], f64)> {
            let first = exact_difference(g[1], g[0])?;
            if first == 0.
                || g.windows(2)
                    .any(|w| exact_difference(w[1], w[0]) != Some(first))
            {
                return None;
            }
            let end = *g.last()?;
            let extent = exact_difference(end, g[0])?;
            (extent.abs() >= 1e-6).then_some(([g[0], end], extent))
        };
        let (x, ex) = grid(&xs)?;
        let (y, ey) = grid(&ys)?;
        let mut dz = [0.0_f64; 2];
        for (j, &yy) in ys.iter().enumerate() {
            for (i, &xx) in xs.iter().enumerate() {
                let k = j * nu + i;
                if p[k][0] != xx || p[k][1] != yy {
                    return None;
                }
                if i + 1 < nu {
                    dz[0] = dz[0].max(I::exact(p[k + 1][2]).sub(I::exact(p[k][2])).abs_upper());
                }
                if j + 1 < nv {
                    dz[1] = dz[1].max(I::exact(p[k + nu][2]).sub(I::exact(p[k][2])).abs_upper());
                }
            }
        }
        let slope = std::array::from_fn(|k| {
            I::exact(dz[k])
                .mul(I::exact([u.degree(), v.degree()][k] as f64))
                .div(I::exact([ex, ey][k].abs()))
                .map_or(f64::INFINITY, |q| q.hi)
        });
        slope.iter().all(|x| x.is_finite()).then_some(Self {
            panel,
            xy: [x, y],
            extent: [ex, ey],
            derivative_bound: slope,
            hole,
            secondary: None,
        })
    }
    fn height(&self, uv: [I; 2]) -> Option<I> {
        if let Some(chart) = &self.secondary {
            // Directed intersection with every touched original native cell.
            // A UV enclosure crossing a knot includes both sides; take the
            // union hull. No rounded extracted substitute or nearest cell.
            let mut hull: Option<I> = None;
            for cell in &chart.cells {
                if (0..2).any(|k| uv[k].hi < cell.uv[k][0] || uv[k].lo > cell.uv[k][1]) {
                    continue;
                }
                let local = |k: usize| -> Option<I> {
                    let p = I {
                        lo: uv[k].lo.max(cell.uv[k][0]),
                        hi: uv[k].hi.min(cell.uv[k][1]),
                    };
                    let width = I::exact(cell.uv[k][1]).sub(I::exact(cell.uv[k][0]));
                    p.sub(I::exact(cell.uv[k][0])).div(width)?.clipped_unit()
                };
                let [u, v] = [local(0)?, local(1)?];
                let n = cell.degree[0] + 1;
                let eval = |values: &[I]| {
                    let rows = values
                        .chunks_exact(n)
                        .map(|p| casteljau(p.to_vec(), u))
                        .collect();
                    casteljau(rows, v)
                };
                let hz = cell
                    .hz
                    .iter()
                    .map(|x| I { lo: x[0], hi: x[1] })
                    .collect::<Vec<_>>();
                let w = cell
                    .weights
                    .iter()
                    .copied()
                    .map(I::exact)
                    .collect::<Vec<_>>();
                let q = eval(&hz).div(eval(&w))?;
                hull = Some(hull.map_or(q, |p| I {
                    lo: p.lo.min(q.lo),
                    hi: p.hi.max(q.hi),
                }));
            }
            return hull;
        }
        let s = self.panel.region.surface();
        let nu = s.axes().0.pole_count();
        let rows = s
            .poles()
            .chunks_exact(nu)
            .map(|p| casteljau(p.iter().map(|q| I::exact(q[2])).collect(), uv[0]))
            .collect();
        Some(casteljau(rows, uv[1]))
    }
    fn origin(&self, uv: [f64; 2]) -> Option<[I; 3]> {
        let uv = uv.map(I::exact);
        let x = I::exact(self.xy[0][0]).add(I::exact(self.extent[0]).mul(uv[0]));
        let y = I::exact(self.xy[1][0]).add(I::exact(self.extent[1]).mul(uv[1]));
        Some([x, y, self.height(uv)?])
    }
    fn normalized(&self, q: [I; 3]) -> Option<[I; 2]> {
        Some([
            q[0].sub(I::exact(self.xy[0][0]))
                .div(I::exact(self.extent[0]))?,
            q[1].sub(I::exact(self.xy[1][0]))
                .div(I::exact(self.extent[1]))?,
        ])
    }
    fn trim(&self, uv: [I; 2]) -> TrimBox {
        if !uv.into_iter().all(I::strictly_in_unit) {
            return TrimBox::Boundary;
        }
        if !self.hole {
            return TrimBox::Material;
        }
        let p = uv[0]
            .mul(I::exact(4.))
            .sub(I::exact(2.))
            .square()
            .add(uv[1].mul(I::exact(4.)).sub(I::exact(2.)).square())
            .sub(I::exact(1.));
        match p.sign() {
            Some(true) => TrimBox::Material,
            Some(false) => TrimBox::Aperture,
            None => TrimBox::Boundary,
        }
    }
    fn monotone(&self, d: [I; 3]) -> bool {
        let rate = I::exact(self.derivative_bound[0])
            .mul(I::exact(d[0].abs_upper()))
            .add(I::exact(self.derivative_bound[1]).mul(I::exact(d[1].abs_upper())))
            .hi;
        d[2].lo > rate || d[2].hi < -rate
    }
}
struct Segment {
    p: [I; 3],
    d: [I; 3],
    length_upper: f64,
}
impl Segment {
    fn new(p: [I; 3], end: Point) -> Option<Self> {
        let d = std::array::from_fn(|k| I::exact(end[k]).sub(p[k]));
        let length_upper = d.iter().map(|v| I::exact(v.abs_upper())).reduce(I::add)?.hi;
        (d.iter().all(|v| v.finite()) && length_upper.is_finite() && length_upper > 0.)
            .then_some(Self { p, d, length_upper })
    }
    fn at(&self, t: I) -> [I; 3] {
        std::array::from_fn(|k| self.p[k].add(self.d[k].mul(t)))
    }
}
// Conservative projected parameter bounds. Outer includes every possible
// support hit; inner is guaranteed within projection for the exact segment.
// A direction interval containing zero is safe only if that whole axis
// is inside, otherwise keep outer and use conservative subdivision.
fn clip(c: &Chart<'_>, s: &Segment) -> Option<([f64; 2], Option<[f64; 2]>)> {
    let mut outer = [0.0_f64, 1.0_f64];
    let mut inner = outer;
    let all = s.at(I { lo: 0., hi: 1. });
    for (k, axis) in c.xy.iter().enumerate() {
        let lo = axis[0].min(axis[1]);
        let hi = axis[0].max(axis[1]);
        if all[k].hi < lo || all[k].lo > hi {
            return None;
        }
        if all[k].lo >= lo && all[k].hi <= hi {
            continue;
        }
        let d = s.d[k];
        let Some(a) = I::exact(lo).sub(s.p[k]).div(d) else {
            inner = [1., 0.];
            continue;
        };
        let Some(b) = I::exact(hi).sub(s.p[k]).div(d) else {
            inner = [1., 0.];
            continue;
        };
        let (enter, exit) = if d.lo > 0. { (a, b) } else { (b, a) };
        outer[0] = outer[0].max(enter.lo);
        outer[1] = outer[1].min(exit.hi);
        inner[0] = inner[0].max(enter.hi);
        inner[1] = inner[1].min(exit.lo);
    }
    (outer[0] <= outer[1]).then_some((outer, (inner[0] < inner[1]).then_some(inner)))
}
// Outer interval of F where the segment's XY lies on this support,
// and the clipped normalized UV box. None means support projection
// is provably disjoint (all arithmetic inside the admitted finite domain).
fn field(c: &Chart<'_>, s: &Segment, t: I) -> R<Option<(I, [I; 2])>> {
    let q = s.at(t);
    let raw = c.normalized(q).ok_or_else(|| unresolved(c, t.bound()))?;
    if raw.iter().any(|x| !x.finite()) {
        return Err(unresolved(c, t.bound()));
    }
    if raw.iter().any(|x| x.hi < 0. || x.lo > 1.) {
        return Ok(None);
    }
    let uv = [
        raw[0]
            .clipped_unit()
            .ok_or_else(|| unresolved(c, t.bound()))?,
        raw[1]
            .clipped_unit()
            .ok_or_else(|| unresolved(c, t.bound()))?,
    ];
    let h = c.height(uv).ok_or_else(|| unresolved(c, t.bound()))?;
    Ok(Some((h.sub(q[2]), uv)))
}
// Only call on the inner, directed-proved guaranteed projection
// interval (or its subinterval). The true UV is in the closed chart;
// clipping a slightly outward-rounded UV enclosure is therefore sound.
// It would not be sound to use this as a root proof on the outer band.
fn strict_sign_inside(c: &Chart<'_>, s: &Segment, t: f64) -> Option<bool> {
    let (f, _) = field(c, s, I::exact(t)).ok()??;
    f.sign()
}
fn unresolved(c: &Chart<'_>, t: [f64; 2]) -> LightPathError {
    LightPathError::Unresolved {
        source_id: c.panel.source_id.clone(),
        segment_fraction: t,
    }
}
fn refine(
    c: &Chart<'_>,
    s: &Segment,
    mut bracket: [f64; 2],
    sign: bool,
) -> R<(TrimBox, LightPathIntersection)> {
    for _ in 0..64 {
        let t = I {
            lo: bracket[0],
            hi: bracket[1],
        };
        let q = s.at(t);
        let uv = c.normalized(q).ok_or_else(|| unresolved(c, bracket))?;
        let location = c.trim(uv);
        let width = I::exact(bracket[1])
            .sub(I::exact(bracket[0]))
            .mul(I::exact(s.length_upper))
            .hi;
        if location != TrimBox::Boundary
            && bracket[0] > 0.
            && bracket[1] < 1.
            && width <= RAY_GAP_MM
        {
            return Ok((
                location,
                LightPathIntersection {
                    source_id: c.panel.source_id.clone(),
                    segment_fraction: bracket,
                    native_uv_box: uv.map(I::bound),
                    world_box_mm: q.map(I::bound),
                },
            ));
        }
        let delta = bracket[1] - bracket[0];
        let points = [
            bracket[0] + 0.25 * delta,
            bracket[0] + 0.5 * delta,
            bracket[0] + 0.75 * delta,
        ];
        let old = bracket;
        // Preserve strict endpoint sign proofs even if the exact root
        // equals the midpoint and its evaluation encloses zero.
        for x in points {
            if x <= bracket[0] || x >= bracket[1] {
                continue;
            }
            if let Some(sx) = strict_sign_inside(c, s, x) {
                if sx == sign {
                    bracket[0] = x;
                } else {
                    bracket[1] = x;
                }
            }
        }
        if bracket == old {
            break;
        }
    }
    Err(unresolved(c, bracket))
}
fn exclude(c: &Chart<'_>, s: &Segment, outer: [f64; 2]) -> R<()> {
    let mut stack = vec![(outer, 0usize)];
    let mut budget = SUBDIVISION_BUDGET;
    while let Some((t, depth)) = stack.pop() {
        budget = budget.checked_sub(1).ok_or_else(|| unresolved(c, t))?;
        let Some((f, uv)) = field(c, s, I { lo: t[0], hi: t[1] })? else {
            continue;
        };
        if !f.finite() {
            return Err(unresolved(c, t));
        }
        if f.sign().is_some() || c.trim(uv) == TrimBox::Aperture {
            continue;
        }
        if depth >= MAX_DEPTH {
            return Err(unresolved(c, t));
        }
        let m = t[0] + (t[1] - t[0]) * 0.5;
        if m == t[0] || m == t[1] {
            return Err(unresolved(c, t));
        }
        stack.push(([m, t[1]], depth + 1));
        stack.push(([t[0], m], depth + 1));
    }
    Ok(())
}
/// One directed segment subinterval in the G3-only source self-contact
/// proof. None denotes certified disjoint XY projection; otherwise the
/// strictly positive lower bound on the required signed height rate.
#[derive(Clone, Debug, PartialEq)]
pub struct G3SourceDirectionalLeaf {
    pub segment_fraction: [f64; 2],
    pub margin_lower: Option<f64>,
}
#[derive(Clone, Debug, PartialEq)]
pub struct G3SourceDirectionalProof {
    pub source_id: String,
    pub native_uv: [f64; 2],
    pub emitter_mm: Point,
    pub projected_fraction: [f64; 2],
    pub upward: bool,
    pub leaves: Vec<G3SourceDirectionalLeaf>,
}
/// Only the old exact-affine single-span polynomial source profile.
/// Directed derivatives on all projected original parameter subintervals
/// replace the coarse global absolute slope screen, not the geometry.
fn source_directional_proof(
    c: &Chart<'_>,
    s: &Segment,
    native_uv: [f64; 2],
    emitter_mm: Point,
) -> R<G3SourceDirectionalProof> {
    if c.secondary.is_some() {
        return Err(unresolved(c, [0., 1.]));
    }
    let upward = if s.d[2].lo > 0. {
        true
    } else if s.d[2].hi < 0. {
        false
    } else {
        return Err(unresolved(c, [0., 1.]));
    };
    let Some((outer, _)) = clip(c, s) else {
        return Err(unresolved(c, [0., 1.]));
    };
    // The exact selected source point lies in strict material at t=0.
    // Its convex affine projection is a connected interval containing 0.
    if outer[0] != 0. {
        return Err(unresolved(c, outer));
    }
    let surface = c.panel.region.surface();
    let (u, v) = surface.axes();
    let (nu, nv) = (u.pole_count(), v.pole_count());
    let p = surface.poles();
    let du = (0..nv)
        .flat_map(|j| {
            (0..nu - 1).map(move |i| {
                I::exact(p[j * nu + i + 1][2])
                    .sub(I::exact(p[j * nu + i][2]))
                    .mul(I::exact(u.degree() as f64))
            })
        })
        .collect::<Vec<_>>();
    let dv = (0..nv - 1)
        .flat_map(|j| {
            (0..nu).map(move |i| {
                I::exact(p[(j + 1) * nu + i][2])
                    .sub(I::exact(p[j * nu + i][2]))
                    .mul(I::exact(v.degree() as f64))
            })
        })
        .collect::<Vec<_>>();
    let rate = [
        s.d[0].div(I::exact(c.extent[0])),
        s.d[1].div(I::exact(c.extent[1])),
    ];
    let (Some(ru), Some(rv)) = (rate[0], rate[1]) else {
        return Err(unresolved(c, outer));
    };
    let mut leaves = Vec::new();
    let mut work = vec![(outer, 0usize)];
    let mut budget = SUBDIVISION_BUDGET;
    while let Some((t, depth)) = work.pop() {
        budget = budget.checked_sub(1).ok_or_else(|| unresolved(c, t))?;
        let raw = c
            .normalized(s.at(I { lo: t[0], hi: t[1] }))
            .ok_or_else(|| unresolved(c, t))?;
        if raw.iter().any(|q| !q.finite()) {
            return Err(unresolved(c, t));
        }
        if raw.iter().any(|q| q.hi < 0. || q.lo > 1.) {
            leaves.push(G3SourceDirectionalLeaf {
                segment_fraction: t,
                margin_lower: None,
            });
            continue;
        }
        let uv = [
            raw[0].clipped_unit().ok_or_else(|| unresolved(c, t))?,
            raw[1].clipped_unit().ok_or_else(|| unresolved(c, t))?,
        ];
        let eval = |h: &[I], n: usize| {
            casteljau(
                h.chunks_exact(n)
                    .map(|row| casteljau(row.to_vec(), uv[0]))
                    .collect(),
                uv[1],
            )
        };
        let fprime = eval(&du, nu - 1)
            .mul(ru)
            .add(eval(&dv, nu).mul(rv))
            .sub(s.d[2]);
        let margin = if upward { -fprime.hi } else { fprime.lo };
        if fprime.finite() && margin > 0. {
            leaves.push(G3SourceDirectionalLeaf {
                segment_fraction: t,
                margin_lower: Some(margin),
            });
            continue;
        }
        if depth >= MAX_DEPTH {
            return Err(unresolved(c, t));
        }
        let m = t[0] + (t[1] - t[0]) * 0.5;
        if m == t[0] || m == t[1] {
            return Err(unresolved(c, t));
        }
        work.push(([m, t[1]], depth + 1));
        work.push(([t[0], m], depth + 1));
    }
    Ok(G3SourceDirectionalProof {
        source_id: c.panel.source_id.clone(),
        native_uv,
        emitter_mm,
        projected_fraction: outer,
        upward,
        leaves,
    })
}
/// Certify the finite illumination segment from the actual native material
/// point to one specified emitter point. This is visibility, not radiance.
pub fn certify_light_segment(
    panels: &[NativeTrimmedPhotonPanel],
    source_id: &str,
    native_uv: [f64; 2],
    light_mm: Point,
) -> R<LightPathVisibility> {
    certify_light_segment_impl(panels, source_id, native_uv, light_mm, None)
}
fn certify_light_segment_impl(
    panels: &[NativeTrimmedPhotonPanel],
    source_id: &str,
    native_uv: [f64; 2],
    light_mm: Point,
    proofs: Option<&mut Vec<G3SourceDirectionalProof>>,
) -> R<LightPathVisibility> {
    if panels.is_empty()
        || panels.len() > 8
        || !bounded(light_mm)
        || native_uv
            .iter()
            .any(|q| !q.is_finite() || *q <= 0. || *q >= 1.)
    {
        return Err(LightPathError::InvalidRequest);
    }
    let mut ids = BTreeSet::new();
    let charts = panels
        .iter()
        .map(|p| {
            if p.source_id.is_empty()
                || p.source_id.len() > 128
                || !ids.insert(p.source_id.as_str())
            {
                return Err(LightPathError::InvalidRequest);
            }
            Chart::new(p).ok_or_else(|| LightPathError::UnsupportedSupport {
                source_id: p.source_id.clone(),
            })
        })
        .collect::<R<Vec<_>>>()?;
    let source = charts
        .iter()
        .find(|c| c.panel.source_id == source_id)
        .ok_or(LightPathError::InvalidRequest)?;
    if source.trim(native_uv.map(I::exact)) != TrimBox::Material {
        return Err(unresolved(source, [0., 0.]));
    }
    let s = Segment::new(
        source
            .origin(native_uv)
            .ok_or_else(|| unresolved(source, [0., 0.]))?,
        light_mm,
    )
    .ok_or(LightPathError::InvalidRequest)?;
    // Starting point is defined by the exact original stored graph at
    // native UV. Strict global derivative sign rules out another root.
    if !source.monotone(s.d) {
        let Some(proofs) = proofs else {
            return Err(unresolved(source, [0., 1.]));
        };
        proofs.push(source_directional_proof(source, &s, native_uv, light_mm)?);
    }
    let mut through_apertures = Vec::new();
    for c in &charts {
        if c.panel.source_id == source_id {
            continue;
        }
        match trace_occluder(c, &s)? {
            OccluderOutcome::Clear => {}
            OccluderOutcome::Blocked(blocker) => {
                return Ok(LightPathVisibility::Blocked { blocker })
            }
            OccluderOutcome::Aperture(hit) => through_apertures.push(hit),
        }
    }
    through_apertures.sort_by(|a, b| a.segment_fraction[0].total_cmp(&b.segment_fraction[0]));
    Ok(LightPathVisibility::Clear { through_apertures })
}
// Shared unchanged single-occluder tracing proof. The caller supplies
// the same finite physical segment in the chart's ordered coordinates.
enum OccluderOutcome {
    Clear,
    Blocked(LightPathIntersection),
    Aperture(LightPathIntersection),
}
fn trace_occluder(c: &Chart<'_>, s: &Segment) -> R<OccluderOutcome> {
    let Some((outer, inner)) = clip(c, s) else {
        return Ok(OccluderOutcome::Clear);
    };
    if c.monotone(s.d) {
        if let Some(br) = inner {
            let margin = (br[1] - br[0]) * 0.0625;
            let modest = [br[0] + margin, br[1] - margin];
            // Inner clipping endpoints may be within interval-rounding
            // of a projection boundary. A second interior bracket is
            // only an existence probe; it never excludes omitted roots.
            if let Some((br, a)) = [br, modest].into_iter().find_map(|q| {
                let a = strict_sign_inside(c, s, q[0])?;
                let b = strict_sign_inside(c, s, q[1])?;
                (a != b).then_some((q, a))
            }) {
                let (location, hit) = refine(c, s, br, a)?;
                match location {
                    TrimBox::Material => return Ok(OccluderOutcome::Blocked(hit)),
                    TrimBox::Aperture => {
                        return Ok(OccluderOutcome::Aperture(hit));
                    }
                    TrimBox::Boundary => return Err(unresolved(c, br)),
                }
            }
        }
    }
    // Both children must prove absence. No approximate sign root,
    // omitted endpoint or unsupported/grazing support is declared clear.
    exclude(c, s, outer)?;
    Ok(OccluderOutcome::Clear)
}

/// The ordered world axes of the exact native-U and native-V affine
/// projections, followed by the remaining height axis. This is a coordinate
/// index permutation, not a geometric transform or an inferred chart.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SecondaryCoordinateProjection {
    Xy,
    Xz,
    Yx,
    Yz,
    Zx,
    Zy,
}
impl SecondaryCoordinateProjection {
    fn axes(self) -> [usize; 3] {
        match self {
            Self::Xy => [0, 1, 2],
            Self::Xz => [0, 2, 1],
            Self::Yx => [1, 0, 2],
            Self::Yz => [1, 2, 0],
            Self::Zx => [2, 0, 1],
            Self::Zy => [2, 1, 0],
        }
    }
    pub(super) fn local<T: Copy>(self, world: [T; 3]) -> [T; 3] {
        self.axes().map(|axis| world[axis])
    }
    pub(super) fn world<T: Copy>(self, local: [T; 3]) -> [T; 3] {
        let mut world = local;
        for (i, axis) in self.axes().into_iter().enumerate() {
            world[axis] = local[i];
        }
        world
    }
    fn segment(self, world: &Segment) -> Segment {
        Segment {
            p: self.local(world.p),
            d: self.local(world.d),
            length_upper: world.length_upper,
        }
    }
}

fn bit_slice_equal(a: &[f64], b: &[f64]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits())
}

/// Private read-only exact coordinate view. No fitting, translation,
/// evaluation, or floating-point arithmetic is used to reorder the poles.
/// By construction the original native trim curves and support chart
/// are copied unchanged. Check the exact inverse before admission.
pub(super) fn projection_panel(
    original: &NativeTrimmedPhotonPanel,
    projection: SecondaryCoordinateProjection,
) -> Option<NativeTrimmedPhotonPanel> {
    if projection == SecondaryCoordinateProjection::Xy {
        return Some(original.clone());
    }
    let s = original.region.surface();
    let (u, v) = s.axes();
    let local = crate::nurbs::Surface::new(
        u.clone(),
        v.clone(),
        s.poles().iter().map(|&p| projection.local(p)).collect(),
        s.weights().to_vec(),
    )
    .ok()?;
    if !bit_slice_equal(local.axes().0.knots(), u.knots())
        || !bit_slice_equal(local.axes().1.knots(), v.knots())
        || local.axes().0.degree() != u.degree()
        || local.axes().1.degree() != v.degree()
        || !bit_slice_equal(local.weights(), s.weights())
        || local.poles().len() != s.poles().len()
        || local
            .poles()
            .iter()
            .zip(s.poles())
            .any(|(&p, q)| !bit_slice_equal(&projection.world(p), q))
    {
        return None;
    }
    let rings = original.region.loops();
    let (outer, holes) = rings.split_first()?;
    let region = FreeTrimRegion::new(local, outer.clone(), holes.to_vec()).ok()?;
    if region.loops().len() != rings.len()
        || region.loops().iter().zip(rings).any(|(a, b)| {
            a.len() != b.len()
                || a.iter().zip(b).any(|(x, y)| {
                    x.axis().degree() != y.axis().degree()
                        || !bit_slice_equal(x.axis().knots(), y.axis().knots())
                        || !bit_slice_equal(x.weights(), y.weights())
                        || x.poles().len() != y.poles().len()
                        || x.poles()
                            .iter()
                            .zip(y.poles())
                            .any(|(v, w)| !bit_slice_equal(v, w))
                })
        })
    {
        return None;
    }
    Some(NativeTrimmedPhotonPanel {
        source_id: original.source_id.clone(),
        region,
    })
}

/// Secondary visibility only on explicitly mapped original native graphs.
/// Every supplied source must have exactly one ordered projection. The
/// selected point and emitter define one directed world segment; each
/// chart sees only its exact reordered components. Returned coordinate
/// boxes are mapped back to the original world axes. This does not change
/// primary-camera visibility or any protected G2/G3 document contract.
pub fn certify_light_segment_with_coordinate_projections(
    panels: &[NativeTrimmedPhotonPanel],
    projections: &[(&str, SecondaryCoordinateProjection)],
    source_id: &str,
    native_uv: [f64; 2],
    light_mm: Point,
) -> R<LightPathVisibility> {
    if panels.is_empty()
        || panels.len() > 8
        || panels.len() != projections.len()
        || !bounded(light_mm)
        || native_uv
            .iter()
            .any(|q| !q.is_finite() || *q <= 0. || *q >= 1.)
    {
        return Err(LightPathError::InvalidRequest);
    }
    let mut mapping = std::collections::BTreeMap::new();
    for &(id, projection) in projections {
        if mapping.insert(id, projection).is_some() {
            return Err(LightPathError::InvalidRequest);
        }
    }
    let mut ids = BTreeSet::new();
    let mut ordered = Vec::with_capacity(panels.len());
    for p in panels {
        if p.source_id.is_empty() || p.source_id.len() > 128 || !ids.insert(p.source_id.as_str()) {
            return Err(LightPathError::InvalidRequest);
        }
        let projection = *mapping
            .get(p.source_id.as_str())
            .ok_or(LightPathError::InvalidRequest)?;
        ordered.push(projection);
    }
    let source_index = panels
        .iter()
        .position(|p| p.source_id == source_id)
        .ok_or(LightPathError::InvalidRequest)?;
    let views = panels
        .iter()
        .zip(&ordered)
        .map(|(p, &projection)| {
            projection_panel(p, projection).ok_or_else(|| LightPathError::UnsupportedSupport {
                source_id: p.source_id.clone(),
            })
        })
        .collect::<R<Vec<_>>>()?;
    // Admission of the complete scene must finish before reporting even
    // an early material blocker; no unsupported panel may be skipped.
    let charts = views
        .iter()
        .map(|p| {
            Chart::new(p).ok_or_else(|| LightPathError::UnsupportedSupport {
                source_id: p.source_id.clone(),
            })
        })
        .collect::<R<Vec<_>>>()?;
    let source = &charts[source_index];
    let projection = ordered[source_index];
    if source.trim(native_uv.map(I::exact)) != TrimBox::Material {
        return Err(unresolved(source, [0., 0.]));
    }
    let world = Segment::new(
        projection.world(
            source
                .origin(native_uv)
                .ok_or_else(|| unresolved(source, [0., 0.]))?,
        ),
        light_mm,
    )
    .ok_or(LightPathError::InvalidRequest)?;
    // This opt-in secondary API retains the ordinary strict source
    // self-contact test; it does not generalize the previous G3-only lane.
    if !source.monotone(projection.segment(&world).d) {
        return Err(unresolved(source, [0., 1.]));
    }
    let mut through_apertures = Vec::new();
    for (i, (c, projection)) in charts.iter().zip(ordered).enumerate() {
        if i == source_index {
            continue;
        }
        let segment = projection.segment(&world);
        match trace_occluder(c, &segment)? {
            OccluderOutcome::Clear => {}
            OccluderOutcome::Blocked(mut blocker) => {
                blocker.world_box_mm = projection.world(blocker.world_box_mm);
                return Ok(LightPathVisibility::Blocked { blocker });
            }
            OccluderOutcome::Aperture(mut hit) => {
                hit.world_box_mm = projection.world(hit.world_box_mm);
                through_apertures.push(hit);
            }
        }
    }
    through_apertures.sort_by(|a, b| a.segment_fraction[0].total_cmp(&b.segment_fraction[0]));
    Ok(LightPathVisibility::Clear { through_apertures })
}

/// Actual primary camera selection followed by both requested and closest
/// bar emitter light-path certificates. No residual is waived if blocked.
pub fn audit_light_paths(
    panels: &[NativeTrimmedPhotonPanel],
    request: &CameraStrokeRequest,
) -> R<Vec<LightPathAudit>> {
    audit_light_paths_impl(panels, request, None)
}
/// Complete mixed-coordinate primary camera and desired/closest finite
/// emitter audit. No new optimizer, document mutation, or G2/G3 scope.
pub fn audit_light_paths_with_coordinate_projections(
    panels: &[NativeTrimmedPhotonPanel],
    projections: &[(&str, SecondaryCoordinateProjection)],
    request: &CameraStrokeRequest,
) -> R<Vec<LightPathAudit>> {
    let pixels = request.samples.iter().map(|s| s.pixel).collect::<Vec<_>>();
    let hits = super::map_trimmed_camera_stroke_with_coordinate_projections(
        &request.camera,
        panels,
        projections,
        &pixels,
    )
    .map_err(LightPathError::Primary)?;
    audit_from_hits(panels, request, hits, |source, uv, light| {
        certify_light_segment_with_coordinate_projections(panels, projections, source, uv, light)
    })
}

fn audit_light_paths_impl(
    panels: &[NativeTrimmedPhotonPanel],
    request: &CameraStrokeRequest,
    mut proofs: Option<&mut Vec<G3SourceDirectionalProof>>,
) -> R<Vec<LightPathAudit>> {
    let pixels = request.samples.iter().map(|s| s.pixel).collect::<Vec<_>>();
    let hits = map_trimmed_camera_stroke(&request.camera, panels, &pixels)
        .map_err(LightPathError::Primary)?;
    audit_from_hits(panels, request, hits, |source, uv, light| {
        certify_light_segment_impl(panels, source, uv, light, proofs.as_deref_mut())
    })
}
fn audit_from_hits(
    panels: &[NativeTrimmedPhotonPanel],
    request: &CameraStrokeRequest,
    hits: Vec<super::TrimmedCameraHit>,
    mut certify: impl FnMut(&str, [f64; 2], Point) -> R<LightPathVisibility>,
) -> R<Vec<LightPathAudit>> {
    let camera = request.camera.calibration().origin_mm;
    request
        .samples
        .iter()
        .zip(hits)
        .map(|(sample, h)| {
            if !(0. ..=1.).contains(&sample.desired_bar_fraction) {
                return Err(LightPathError::InvalidRequest);
            }
            let source_id = h.selected.source_id;
            let native_uv = h.selected.hit.native_uv;
            let p = panels
                .iter()
                .find(|p| p.source_id == source_id)
                .ok_or(LightPathError::InvalidRequest)?;
            let r = evaluate_light_bar(p.region.surface(), native_uv, camera, &request.bar)
                .map_err(LightPathError::Optics)?;
            if r.ray_distance_mm <= 0. {
                return Err(LightPathError::InvalidRequest);
            }
            let target = std::array::from_fn(|k| {
                request.bar.start[k]
                    + sample.desired_bar_fraction * request.bar.length * request.bar.direction[k]
            });
            let desired = certify(&source_id, native_uv, target)?;
            let correspondence = certify(&source_id, native_uv, r.light_point_mm)?;
            Ok(LightPathAudit {
                source_id,
                native_uv,
                correspondence_gap_mm: r.gap_mm,
                desired,
                correspondence,
            })
        })
        .collect()
}

/// Opt-in wrapper around the existing actual G2 protected transaction.
/// Separate fixed scene supports may participate in visibility without
/// being editable or appearing in the connected native solver graph.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LightPathPhase {
    Original,
    Candidate,
}
#[derive(Clone, Debug, PartialEq)]
pub enum ShadowSafeG2Error {
    Native(Box<super::ProtectedTrimModeError>),
    Path {
        view_id: String,
        phase: LightPathPhase,
        cause: Box<LightPathError>,
    },
    PrimaryChanged {
        view_id: String,
        phase: LightPathPhase,
        sample: usize,
        original_source: String,
        scene_source: String,
    },
    Blocked {
        view_id: String,
        phase: LightPathPhase,
        sample: usize,
        desired_target: bool,
        blocker: Box<LightPathIntersection>,
    },
    StaleProposal,
    ReplayMismatch,
}
impl std::fmt::Display for ShadowSafeG2Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "PHOTON shadow-safe G2: {self:?}")
    }
}
impl std::error::Error for ShadowSafeG2Error {}
impl From<super::ProtectedTrimModeError> for ShadowSafeG2Error {
    fn from(value: super::ProtectedTrimModeError) -> Self {
        Self::Native(Box::new(value))
    }
}
type GuardR<T> = Result<T, ShadowSafeG2Error>;

fn guarded_views(
    panels: &[NativeTrimmedPhotonPanel],
    fixed_scene: &[NativeTrimmedPhotonPanel],
    views: &[super::CameraStrokeView],
    phase: LightPathPhase,
) -> GuardR<Vec<Vec<LightPathAudit>>> {
    guarded_views_impl(panels, fixed_scene, views, phase, None)
}
fn guarded_views_impl(
    panels: &[NativeTrimmedPhotonPanel],
    fixed_scene: &[NativeTrimmedPhotonPanel],
    views: &[super::CameraStrokeView],
    phase: LightPathPhase,
    mut proofs: Option<&mut Vec<G3SourceDirectionalProof>>,
) -> GuardR<Vec<Vec<LightPathAudit>>> {
    if !(2..=4).contains(&views.len())
        || views.iter().map(|v| v.stroke.samples.len()).sum::<usize>() > 256
    {
        return Err(super::ProtectedTrimModeError::InvalidRequest.into());
    }
    let mut scene = panels.to_vec();
    scene.extend_from_slice(fixed_scene);
    views
        .iter()
        .map(|view| {
            let request = &view.stroke;
            let path_error = |cause| ShadowSafeG2Error::Path {
                view_id: view.view_id.clone(),
                phase,
                cause: Box::new(cause),
            };
            let pixels = request.samples.iter().map(|s| s.pixel).collect::<Vec<_>>();
            let network = map_trimmed_camera_stroke(&request.camera, panels, &pixels)
                .map_err(|e| path_error(LightPathError::Primary(e)))?;
            let audits = audit_light_paths_impl(&scene, request, proofs.as_deref_mut())
                .map_err(path_error)?;
            for (sample, (h, a)) in network.iter().zip(&audits).enumerate() {
                if h.selected.source_id != a.source_id || h.selected.hit.native_uv != a.native_uv {
                    return Err(ShadowSafeG2Error::PrimaryChanged {
                        view_id: view.view_id.clone(),
                        phase,
                        sample,
                        original_source: h.selected.source_id.clone(),
                        scene_source: a.source_id.clone(),
                    });
                }
                for (desired_target, path) in [(true, &a.desired), (false, &a.correspondence)] {
                    if let LightPathVisibility::Blocked { blocker } = path {
                        return Err(ShadowSafeG2Error::Blocked {
                            view_id: view.view_id.clone(),
                            phase,
                            sample,
                            desired_target,
                            blocker: Box::new(blocker.clone()),
                        });
                    }
                }
            }
            Ok(audits)
        })
        .collect()
}
#[derive(Debug)]
pub struct PhotonShadowSafeG2Document {
    inner: super::PhotonProtectedG2MovingSeamModeDocument,
    fixed_scene: Vec<NativeTrimmedPhotonPanel>,
}
#[derive(Debug)]
pub struct PhotonShadowSafeG2Proposal {
    revision: u64,
    request: Vec<super::CameraStrokeView>,
    native: super::PhotonProtectedG2MovingSeamModeProposal,
    original_audits: Vec<Vec<LightPathAudit>>,
    candidate_audits: Vec<Vec<LightPathAudit>>,
}
impl PhotonShadowSafeG2Proposal {
    pub fn preview(&self) -> &super::ProtectedG2MovingSeamModePreview {
        self.native.preview()
    }
    pub fn original_audits(&self) -> &[Vec<LightPathAudit>] {
        &self.original_audits
    }
    pub fn candidate_audits(&self) -> &[Vec<LightPathAudit>] {
        &self.candidate_audits
    }
}
impl PhotonShadowSafeG2Document {
    pub fn new(
        panels: Vec<NativeTrimmedPhotonPanel>,
        seams: Vec<crate::network::Seam>,
        source_ids: [String; 2],
        fixed_scene: Vec<NativeTrimmedPhotonPanel>,
    ) -> GuardR<Self> {
        let mut ids = BTreeSet::new();
        if panels.len() + fixed_scene.len() > 8
            || panels
                .iter()
                .chain(&fixed_scene)
                .any(|p| !ids.insert(p.source_id.as_str()))
        {
            return Err(ShadowSafeG2Error::Native(Box::new(
                super::ProtectedTrimModeError::InvalidRequest,
            )));
        }
        Ok(Self {
            inner: super::PhotonProtectedG2MovingSeamModeDocument::new(panels, seams, source_ids)?,
            fixed_scene,
        })
    }
    pub fn revision(&self) -> u64 {
        self.inner.revision()
    }
    pub fn panels(&self) -> GuardR<Vec<NativeTrimmedPhotonPanel>> {
        Ok(self.inner.panels()?)
    }
    pub fn preview(
        &self,
        request: &[super::CameraStrokeView],
        options: &[super::ProtectedTrimModeOptions; 2],
        max_seam_amplitude_mm: f64,
    ) -> GuardR<PhotonShadowSafeG2Proposal> {
        let panels = self.inner.panels()?;
        let original_audits = guarded_views(
            &panels,
            &self.fixed_scene,
            request,
            LightPathPhase::Original,
        )?;
        let native = self
            .inner
            .preview(request, options, max_seam_amplitude_mm)?;
        let candidate_audits = guarded_views(
            &native.preview().candidate_panels,
            &self.fixed_scene,
            request,
            LightPathPhase::Candidate,
        )?;
        Ok(PhotonShadowSafeG2Proposal {
            revision: self.revision(),
            request: request.to_vec(),
            native,
            original_audits,
            candidate_audits,
        })
    }
    pub fn commit(&mut self, proposal: PhotonShadowSafeG2Proposal) -> GuardR<()> {
        if proposal.revision != self.revision() {
            return Err(ShadowSafeG2Error::StaleProposal);
        }
        let original = guarded_views(
            &self.inner.panels()?,
            &self.fixed_scene,
            &proposal.request,
            LightPathPhase::Original,
        )?;
        let candidate = guarded_views(
            &proposal.native.preview().candidate_panels,
            &self.fixed_scene,
            &proposal.request,
            LightPathPhase::Candidate,
        )?;
        if original != proposal.original_audits || candidate != proposal.candidate_audits {
            return Err(ShadowSafeG2Error::ReplayMismatch);
        }
        // Original native commit independently replays its exact source,
        // request, candidate and document identity before any mutation.
        self.inner.commit(proposal.native)?;
        Ok(())
    }
    pub fn undo(&mut self) -> GuardR<()> {
        Ok(self.inner.undo()?)
    }
    pub fn redo(&mut self) -> GuardR<()> {
        Ok(self.inner.redo()?)
    }
}

/// PHOTON-022: bounded both-leg protected G3 transaction. Uses the existing
/// native G3 solver, source templates and document identity; no new solver
/// or weakened camera/material/seam acceptance. Fixed scene participates
/// in both legs but is never part of the editable seam network.
#[derive(Clone, Debug, PartialEq)]
pub enum ShadowSafeG3Error {
    Native(Box<super::ProtectedTrimModeError>),
    Path {
        view_id: String,
        phase: LightPathPhase,
        cause: Box<LightPathError>,
    },
    PrimaryChanged {
        view_id: String,
        phase: LightPathPhase,
        sample: usize,
        original_source: String,
        scene_source: String,
    },
    Blocked {
        view_id: String,
        phase: LightPathPhase,
        sample: usize,
        desired_target: bool,
        blocker: Box<LightPathIntersection>,
    },
    StaleProposal,
    ReplayMismatch,
}
impl std::fmt::Display for ShadowSafeG3Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "PHOTON shadow-safe G3: {self:?}")
    }
}
impl std::error::Error for ShadowSafeG3Error {}
impl From<super::ProtectedTrimModeError> for ShadowSafeG3Error {
    fn from(value: super::ProtectedTrimModeError) -> Self {
        Self::Native(Box::new(value))
    }
}
// Shared actual scene audit, with a G3-specific public typed diagnostic.
// G2 API and behavior remain unchanged.
impl From<ShadowSafeG2Error> for ShadowSafeG3Error {
    fn from(value: ShadowSafeG2Error) -> Self {
        match value {
            ShadowSafeG2Error::Native(e) => Self::Native(e),
            ShadowSafeG2Error::Path {
                view_id,
                phase,
                cause,
            } => Self::Path {
                view_id,
                phase,
                cause,
            },
            ShadowSafeG2Error::PrimaryChanged {
                view_id,
                phase,
                sample,
                original_source,
                scene_source,
            } => Self::PrimaryChanged {
                view_id,
                phase,
                sample,
                original_source,
                scene_source,
            },
            ShadowSafeG2Error::Blocked {
                view_id,
                phase,
                sample,
                desired_target,
                blocker,
            } => Self::Blocked {
                view_id,
                phase,
                sample,
                desired_target,
                blocker,
            },
            ShadowSafeG2Error::StaleProposal => Self::StaleProposal,
            ShadowSafeG2Error::ReplayMismatch => Self::ReplayMismatch,
        }
    }
}
type G3GuardR<T> = Result<T, ShadowSafeG3Error>;
#[derive(Debug)]
pub struct PhotonShadowSafeG3Document {
    inner: super::PhotonProtectedG3MovingSeamModeDocument,
    fixed_scene: Vec<NativeTrimmedPhotonPanel>,
}
#[derive(Debug)]
pub struct PhotonShadowSafeG3Proposal {
    revision: u64,
    request: Vec<super::CameraStrokeView>,
    native: super::PhotonProtectedG3MovingSeamModeProposal,
    original_audits: Vec<Vec<LightPathAudit>>,
    candidate_audits: Vec<Vec<LightPathAudit>>,
    original_source_proofs: Vec<G3SourceDirectionalProof>,
    candidate_source_proofs: Vec<G3SourceDirectionalProof>,
}
impl PhotonShadowSafeG3Proposal {
    pub fn preview(&self) -> &super::ProtectedG3MovingSeamModePreview {
        self.native.preview()
    }
    pub fn original_audits(&self) -> &[Vec<LightPathAudit>] {
        &self.original_audits
    }
    pub fn candidate_audits(&self) -> &[Vec<LightPathAudit>] {
        &self.candidate_audits
    }
    pub fn original_source_proofs(&self) -> &[G3SourceDirectionalProof] {
        &self.original_source_proofs
    }
    pub fn candidate_source_proofs(&self) -> &[G3SourceDirectionalProof] {
        &self.candidate_source_proofs
    }
}
impl PhotonShadowSafeG3Document {
    pub fn new(
        panels: Vec<NativeTrimmedPhotonPanel>,
        seams: Vec<crate::network::Seam>,
        source_ids: [String; 2],
        fixed_scene: Vec<NativeTrimmedPhotonPanel>,
    ) -> G3GuardR<Self> {
        let mut ids = BTreeSet::new();
        if panels.len() + fixed_scene.len() > 8
            || panels
                .iter()
                .chain(&fixed_scene)
                .any(|p| !ids.insert(p.source_id.as_str()))
        {
            return Err(super::ProtectedTrimModeError::InvalidRequest.into());
        }
        Ok(Self {
            inner: super::PhotonProtectedG3MovingSeamModeDocument::new(panels, seams, source_ids)?,
            fixed_scene,
        })
    }
    pub fn revision(&self) -> u64 {
        self.inner.revision()
    }
    pub fn panels(&self) -> G3GuardR<Vec<NativeTrimmedPhotonPanel>> {
        Ok(self.inner.panels()?)
    }
    pub fn preview(
        &self,
        request: &[super::CameraStrokeView],
        options: &[super::ProtectedTrimModeOptions; 2],
        max_seam_amplitude_mm: f64,
    ) -> G3GuardR<PhotonShadowSafeG3Proposal> {
        let panels = self.inner.panels()?;
        let mut original_source_proofs = Vec::new();
        let original_audits = guarded_views_impl(
            &panels,
            &self.fixed_scene,
            request,
            LightPathPhase::Original,
            Some(&mut original_source_proofs),
        )?;
        let native = self
            .inner
            .preview(request, options, max_seam_amplitude_mm)?;
        let mut candidate_source_proofs = Vec::new();
        let candidate_audits = guarded_views_impl(
            &native.preview().candidate_panels,
            &self.fixed_scene,
            request,
            LightPathPhase::Candidate,
            Some(&mut candidate_source_proofs),
        )?;
        Ok(PhotonShadowSafeG3Proposal {
            revision: self.revision(),
            request: request.to_vec(),
            native,
            original_audits,
            candidate_audits,
            original_source_proofs,
            candidate_source_proofs,
        })
    }
    pub fn commit(&mut self, proposal: PhotonShadowSafeG3Proposal) -> G3GuardR<()> {
        if proposal.revision != self.revision() {
            return Err(ShadowSafeG3Error::StaleProposal);
        }
        let mut original_source_proofs = Vec::new();
        let mut candidate_source_proofs = Vec::new();
        let original = guarded_views_impl(
            &self.inner.panels()?,
            &self.fixed_scene,
            &proposal.request,
            LightPathPhase::Original,
            Some(&mut original_source_proofs),
        )?;
        let candidate = guarded_views_impl(
            &proposal.native.preview().candidate_panels,
            &self.fixed_scene,
            &proposal.request,
            LightPathPhase::Candidate,
            Some(&mut candidate_source_proofs),
        )?;
        if original != proposal.original_audits
            || candidate != proposal.candidate_audits
            || original_source_proofs != proposal.original_source_proofs
            || candidate_source_proofs != proposal.candidate_source_proofs
        {
            return Err(ShadowSafeG3Error::ReplayMismatch);
        }
        // Native protected G3 commit separately checks identity and revision,
        // replays exact solver/third-order/no-sacrifice evidence, then mutates.
        self.inner.commit(proposal.native)?;
        Ok(())
    }
    pub fn undo(&mut self) -> G3GuardR<()> {
        Ok(self.inner.undo()?)
    }
    pub fn redo(&mut self) -> G3GuardR<()> {
        Ok(self.inner.redo()?)
    }
}

#[cfg(test)]
mod g3_directional_refusal_tests {
    use super::*;
    use crate::{
        nurbs::{Axis, Surface},
        trim::UvCurve,
    };
    #[test]
    fn g3_opt_in_source_proof_refuses_second_root_and_near_grazing() {
        // z(u)=u², world X=u. Source at u=.25. A secant emitter
        // makes a second positive root; another approaches tangency at
        // t=0. Neither may pass the whole projected strict sign proof.
        let u = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        let v = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
        let corners = [[0., 0.], [1., 0.], [1., 1.], [0., 1.]];
        let outer = (0..4)
            .map(|i| {
                UvCurve::new(
                    v.clone(),
                    vec![corners[i], corners[(i + 1) % 4]],
                    vec![1.; 2],
                )
                .unwrap()
            })
            .collect();
        let surface = Surface::new(
            u,
            v,
            vec![
                [0., 0., 0.],
                [0.5, 0., 0.],
                [1., 0., 1.],
                [0., 1., 0.],
                [0.5, 1., 0.],
                [1., 1., 1.],
            ],
            vec![1.; 6],
        )
        .unwrap();
        let panel = NativeTrimmedPhotonPanel {
            source_id: "quadratic".into(),
            region: FreeTrimRegion::new(surface, outer, vec![]).unwrap(),
        };
        for dz in [0.375, 0.25 + 2.0_f64.powi(-40)] {
            let mut proofs = Vec::new();
            assert!(matches!(
                certify_light_segment_impl(
                    std::slice::from_ref(&panel),
                    "quadratic",
                    [0.25, 0.5],
                    [0.75, 0.5, 0.0625 + dz],
                    Some(&mut proofs)
                ),
                Err(LightPathError::Unresolved { .. })
            ));
            assert!(proofs.is_empty());
        }
    }
}
