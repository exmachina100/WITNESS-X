//! Exact topology of a proved interior ellipse clipped by admitted rectangular
//! trim rings in either original native chart. No sampled clipping or fitted
//! result curve. Ambiguous radial ordering, tangent or corner contact refuses.
use super::{
    certify_quadratic_graph_ssi, ExactConic, ExactRatio, Map, PairedRootEnclosure,
    QuadraticGraphProof, QuadraticUnresolved, D, I,
};
use crate::trim::FreeTrimRegion;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TrimmedConicUnresolved {
    Underlying(QuadraticUnresolved),
    UnsupportedTrim,
    ResourceLimit,
    TrimTangencyOrCorner,
    ArithmeticOrOrdering,
}
impl From<QuadraticUnresolved> for TrimmedConicUnresolved {
    fn from(e: QuadraticUnresolved) -> Self {
        Self::Underlying(e)
    }
}
type R<T> = Result<T, TrimmedConicUnresolved>;
const MAX_RINGS: usize = 16;
const MAX_EVENTS: usize = 8 * MAX_RINGS;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AlgebraicRootSign {
    Lower,
    Double,
    Upper,
}

/// Provenance of the admitted original rectangular trim side.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TrimBoundaryRef {
    pub operand: usize,
    pub ring: usize,
    pub common_axis: usize,
    pub common_upper: bool,
    pub native_axis: usize,
    pub native_upper: bool,
}
/// Exact algebraic endpoint identity: fix one common normalized coordinate
/// at the given exact rational; choose the lower/upper root of the remaining
/// quadratic. point is an outward enclosure of that algebraic point.
#[derive(Clone, Debug, PartialEq)]
pub struct ConicTrimEndpoint {
    pub fixed_axis: usize,
    pub fixed: ExactRatio,
    pub root: AlgebraicRootSign,
    pub point: PairedRootEnclosure,
    pub sources: Vec<TrimBoundaryRef>,
    /// True when the CCW conic direction enters retained material.
    pub enters_material: bool,
}
/// The unique counterclockwise portion of the exact convex conic from start
/// to end in the common normalized chart. Not a fitted NURBS pcurve.
#[derive(Clone, Debug, PartialEq)]
pub struct TrimmedConicArc {
    pub start: ConicTrimEndpoint,
    pub end: ConicTrimEndpoint,
}
#[derive(Clone, Debug, PartialEq)]
pub enum TrimmedConicProof {
    Disjoint,
    IsolatedTangency {
        conic: ExactConic,
        point: PairedRootEnclosure,
    },
    ClosedLoop {
        conic: ExactConic,
    },
    OpenArcs {
        conic: ExactConic,
        arcs: Vec<TrimmedConicArc>,
    },
    Unresolved {
        reason: TrimmedConicUnresolved,
    },
}
#[derive(Clone)]
struct Rect {
    bounds: [[ExactRatio; 2]; 2],
    hole: bool,
    sources: Vec<(usize, usize)>,
}
fn exact_rect(region: &FreeTrimRegion, ring: usize, map: Map, operand: usize) -> R<Rect> {
    let curves = &region.loops()[ring];
    if curves.len() != 4 {
        return Err(TrimmedConicUnresolved::UnsupportedTrim);
    }
    let mut corners = [[0.; 2]; 4];
    for (i, c) in curves.iter().enumerate() {
        if c.axis().degree() != 1
            || c.axis().pole_count() != 2
            || c.poles().len() != 2
            || c.weights().len() != 2
            || c.weights()[0] != c.weights()[1]
        {
            return Err(TrimmedConicUnresolved::UnsupportedTrim);
        }
        let p = c.poles();
        if p[1] != curves[(i + 1) % 4].poles()[0]
            || ((p[0][0] != p[1][0]) as usize + (p[0][1] != p[1][1]) as usize) != 1
        {
            return Err(TrimmedConicUnresolved::UnsupportedTrim);
        }
        corners[i] = p[0];
    }
    let native: [[f64; 2]; 2] = std::array::from_fn(|k| {
        corners
            .iter()
            .fold([f64::INFINITY, f64::NEG_INFINITY], |r, p| {
                [r[0].min(p[k]), r[1].max(p[k])]
            })
    });
    if native.iter().any(|r| r[0] >= r[1]) {
        return Err(TrimmedConicUnresolved::UnsupportedTrim);
    }
    let mut used = [false; 4];
    for p in corners {
        let mut id = 0;
        for (k, r) in native.iter().enumerate() {
            if p[k] == r[1] {
                id |= 1 << k;
            } else if p[k] != r[0] {
                return Err(TrimmedConicUnresolved::UnsupportedTrim);
            }
        }
        if used[id] {
            return Err(TrimmedConicUnresolved::UnsupportedTrim);
        }
        used[id] = true;
    }
    let domain = [
        region.surface().axes().0.domain(),
        region.surface().axes().1.domain(),
    ];
    let mut bounds = [[ExactRatio::integer(D::ZERO); 2]; 2];
    for k in 0..2 {
        let origin = D::from_float(domain[k][0])?;
        let den = D::from_float(domain[k][1])?.sub(origin)?;
        let n0 = D::from_float(native[k][0])?.sub(origin)?;
        let n1 = D::from_float(native[k][1])?.sub(origin)?;
        if n0.sign() < 0 || den.sub(n1)?.sign() < 0 {
            return Err(TrimmedConicUnresolved::UnsupportedTrim);
        }
        let [lo, hi] = if map.flips[k] {
            [den.sub(n1)?, den.sub(n0)?]
        } else {
            [n0, n1]
        };
        bounds[map.perm[k]] = [ExactRatio::new(lo, den)?, ExactRatio::new(hi, den)?];
    }
    Ok(Rect {
        bounds,
        hole: ring > 0,
        sources: vec![(operand, ring)],
    })
}
fn strict_inside(a: &Rect, b: &Rect) -> R<bool> {
    for k in 0..2 {
        if a.bounds[k][0].cmp(b.bounds[k][0])? <= 0 || a.bounds[k][1].cmp(b.bounds[k][1])? >= 0 {
            return Ok(false);
        }
    }
    Ok(true)
}
fn rects_separate(a: &Rect, b: &Rect) -> R<bool> {
    for k in 0..2 {
        if a.bounds[k][1].cmp(b.bounds[k][0])? < 0 || b.bounds[k][1].cmp(a.bounds[k][0])? < 0 {
            return Ok(true);
        }
    }
    Ok(false)
}
fn same(a: &Rect, b: &Rect) -> R<bool> {
    if a.hole != b.hole {
        return Ok(false);
    }
    for k in 0..2 {
        for j in 0..2 {
            if a.bounds[k][j].cmp(b.bounds[k][j])? != 0 {
                return Ok(false);
            }
        }
    }
    Ok(true)
}
fn rectangles(a: &FreeTrimRegion, b: &FreeTrimRegion, map_b: Map) -> R<Vec<Rect>> {
    if a.loops().len() + b.loops().len() > MAX_RINGS {
        return Err(TrimmedConicUnresolved::ResourceLimit);
    }
    let mut all: Vec<Rect> = vec![];
    for (op, (r, map)) in [(a, Map::ID), (b, map_b)].into_iter().enumerate() {
        let mut own = vec![];
        for k in 0..r.loops().len() {
            own.push(exact_rect(r, k, map, op)?);
        }
        for i in 1..own.len() {
            if !strict_inside(&own[i], &own[0])? {
                return Err(TrimmedConicUnresolved::UnsupportedTrim);
            }
            for j in 1..i {
                if !rects_separate(&own[i], &own[j])? {
                    return Err(TrimmedConicUnresolved::UnsupportedTrim);
                }
            }
        }
        for q in own {
            let mut duplicate = None;
            for (i, p) in all.iter().enumerate() {
                if same(p, &q)? {
                    duplicate = Some(i);
                    break;
                }
            }
            if let Some(i) = duplicate {
                all[i].sources.extend(q.sources);
            } else {
                all.push(q);
            }
        }
    }
    Ok(all)
}
#[derive(Clone, Copy, PartialEq, Eq)]
enum Location {
    Outside,
    Inside,
    Ambiguous,
}
fn axis_location(x: I, b: [ExactRatio; 2]) -> R<Location> {
    let lo = b[0].interval()?;
    let hi = b[1].interval()?;
    Ok(if x.hi < lo.lo || x.lo > hi.hi {
        Location::Outside
    } else if x.lo > lo.hi && x.hi < hi.lo {
        Location::Inside
    } else {
        Location::Ambiguous
    })
}
fn rect_location(p: [I; 2], r: &Rect) -> R<Location> {
    let mut ambiguous = false;
    for (k, v) in p.into_iter().enumerate() {
        match axis_location(v, r.bounds[k])? {
            Location::Outside => return Ok(Location::Outside),
            Location::Ambiguous => ambiguous = true,
            Location::Inside => (),
        }
    }
    Ok(if ambiguous {
        Location::Ambiguous
    } else {
        Location::Inside
    })
}
/// Classify material, or all material restrictions except the owning
/// boundary. A strict exclusion overrides ambiguity in an unrelated ring.
fn material(p: [I; 2], rects: &[Rect], except: Option<usize>) -> R<Option<bool>> {
    let mut uncertain = false;
    for (i, r) in rects.iter().enumerate() {
        if Some(i) == except {
            continue;
        }
        let loc = rect_location(p, r)?;
        match loc {
            Location::Ambiguous => uncertain = true,
            Location::Inside if r.hole => return Ok(Some(false)),
            Location::Outside if !r.hole => return Ok(Some(false)),
            _ => (),
        }
    }
    Ok(if uncertain { None } else { Some(true) })
}

/// Exact discriminant of restriction to a rational-gauge line. Multiply
/// by denominator² before applying the quadratic formula; no floating
/// approximation of a native trim gauge is used in its sign predicate.
fn line_roots(
    conic: &ExactConic,
    axis: usize,
    fixed: ExactRatio,
) -> R<Vec<([I; 2], AlgebraicRootSign)>> {
    let [a, b, c, d, e, f] = conic.coeff;
    let (q0, q1, l0, l1) = if axis == 0 {
        (a, c, d, e)
    } else {
        (c, a, e, d)
    };
    let n = fixed.numerator;
    let den = fixed.denominator;
    let dd = den.mul(den)?;
    let qa = q1.mul(dd)?;
    let qb = b.mul(n)?.add(l1.mul(den)?)?.mul(den)?;
    let qc = q0
        .mul(n)?
        .mul(n)?
        .add(l0.mul(n)?.mul(den)?)?
        .add(f.mul(dd)?)?;
    let disc = qb.mul(qb)?.sub(qa.mul(qc)?.twice()?.twice()?)?;
    if disc.sign() < 0 {
        return Ok(vec![]);
    }
    let x = fixed.interval()?.unit()?;
    let d = qa.twice()?.interval()?;
    let l = qb.neg()?.interval()?;
    let pair = |y: I| -> R<[I; 2]> {
        let y = y.unit()?;
        Ok(if axis == 0 { [x, y] } else { [y, x] })
    };
    if disc.sign() == 0 {
        return Ok(vec![(pair(l.div_pos(d)?)?, AlgebraicRootSign::Double)]);
    }
    let s = disc.interval()?.sqrt_positive()?;
    let low = l.sub(s)?.div_pos(d)?.unit()?;
    let high = l.add(s)?.div_pos(d)?.unit()?;
    if low.hi >= high.lo {
        return Err(TrimmedConicUnresolved::ArithmeticOrOrdering);
    }
    Ok(vec![
        (pair(low)?, AlgebraicRootSign::Lower),
        (pair(high)?, AlgebraicRootSign::Upper),
    ])
}
fn sign(x: I) -> Option<i8> {
    if x.lo > 0. {
        Some(1)
    } else if x.hi < 0. {
        Some(-1)
    } else {
        None
    }
}
fn ccw_tangent(conic: &ExactConic, p: [I; 2]) -> R<[I; 2]> {
    let [a, b, c, d, e, _] = conic.coeff;
    let gu = a
        .twice()?
        .interval()?
        .mul(p[0])?
        .add(b.interval()?.mul(p[1])?)?
        .add(d.interval()?)?;
    let gv = b
        .interval()?
        .mul(p[0])?
        .add(c.twice()?.interval()?.mul(p[1])?)?
        .add(e.interval()?)?;
    Ok([gv.neg(), gu])
}
struct Event {
    endpoint: ConicTrimEndpoint,
    radial: [I; 2],
}
fn crossings(conic: &ExactConic, rects: &[Rect]) -> R<Vec<Event>> {
    let center = [conic.center[0].interval()?, conic.center[1].interval()?];
    let mut out = vec![];
    for (index, r) in rects.iter().enumerate() {
        for axis in 0..2 {
            for upper in [false, true] {
                let fixed = r.bounds[axis][usize::from(upper)];
                for (p, root) in line_roots(conic, axis, fixed)? {
                    match axis_location(p[1 - axis], r.bounds[1 - axis])? {
                        Location::Outside => continue,
                        Location::Ambiguous => {
                            return Err(TrimmedConicUnresolved::TrimTangencyOrCorner)
                        }
                        Location::Inside => (),
                    }
                    if root == AlgebraicRootSign::Double {
                        return Err(TrimmedConicUnresolved::TrimTangencyOrCorner);
                    }
                    match material(p, rects, Some(index))? {
                        Some(false) => continue,
                        None => return Err(TrimmedConicUnresolved::TrimTangencyOrCorner),
                        Some(true) => (),
                    }
                    let t = ccw_tangent(conic, p)?;
                    let s = sign(t[axis]).ok_or(TrimmedConicUnresolved::ArithmeticOrOrdering)?;
                    let rectangle_enter = if upper { s < 0 } else { s > 0 };
                    let enters_material = rectangle_enter != r.hole;
                    let sources = r
                        .sources
                        .iter()
                        .map(|&(operand, ring)| {
                            let map = if operand == 0 { Map::ID } else { conic.map_b };
                            let native_axis = usize::from(map.perm[1] == axis);
                            TrimBoundaryRef {
                                operand,
                                ring,
                                common_axis: axis,
                                common_upper: upper,
                                native_axis,
                                native_upper: upper != map.flips[native_axis],
                            }
                        })
                        .collect();
                    let endpoint = ConicTrimEndpoint {
                        fixed_axis: axis,
                        fixed,
                        root,
                        point: conic.sample(p)?,
                        sources,
                        enters_material,
                    };
                    out.push(Event {
                        endpoint,
                        radial: [p[0].sub(center[0])?, p[1].sub(center[1])?],
                    });
                    if out.len() > MAX_EVENTS {
                        return Err(TrimmedConicUnresolved::ResourceLimit);
                    }
                }
            }
        }
    }
    Ok(out)
}
/// Order by radial direction: each ray from the exact stationary center
/// meets a strictly convex ellipse once. Strict interval half-plane and
/// cross-product signs give the CCW order. Try exact alternate half-plane
/// cuts to avoid an event lying on a chosen sorting seam.
fn cyclic_order(events: &[Event]) -> R<Vec<usize>> {
    for direction in [
        [1., 0.],
        [0., 1.],
        [1., 1.],
        [1., -1.],
        [2., 1.],
        [1., 2.],
        [2., -1.],
        [1., -2.],
        [3., 1.],
        [1., 3.],
    ] {
        let mut half = vec![];
        for e in events {
            let h = e.radial[0]
                .mul(I::point(direction[0])?)?
                .add(e.radial[1].mul(I::point(direction[1])?)?)?;
            if let Some(s) = sign(h) {
                half.push(usize::from(s < 0));
            } else {
                break;
            }
        }
        if half.len() != events.len() {
            continue;
        }
        let cmp = |i: usize, j: usize| -> R<Option<bool>> {
            if half[i] != half[j] {
                return Ok(Some(half[i] < half[j]));
            }
            let a = events[i].radial;
            let b = events[j].radial;
            Ok(sign(a[0].mul(b[1])?.sub(a[1].mul(b[0])?)?).map(|s| s > 0))
        };
        let mut order = vec![];
        let mut good = true;
        for i in 0..events.len() {
            let mut j = order.len();
            while j > 0 {
                match cmp(i, order[j - 1])? {
                    Some(true) => j -= 1,
                    Some(false) => break,
                    None => {
                        good = false;
                        break;
                    }
                }
            }
            if !good {
                break;
            }
            order.insert(j, i);
        }
        if good {
            // Audit every pair in the proposed strict total order.
            for i in 0..order.len() {
                for j in i + 1..order.len() {
                    if cmp(order[i], order[j])? != Some(true) {
                        good = false;
                    }
                }
            }
            if good {
                return Ok(order);
            }
        }
    }
    Err(TrimmedConicUnresolved::ArithmeticOrOrdering)
}
fn prove(a: &FreeTrimRegion, b: &FreeTrimRegion) -> R<TrimmedConicProof> {
    let (conic, isolated) = match certify_quadratic_graph_ssi(a.surface(), b.surface()) {
        QuadraticGraphProof::Disjoint { .. } => return Ok(TrimmedConicProof::Disjoint),
        QuadraticGraphProof::Unresolved { reason } => {
            return Err(TrimmedConicUnresolved::Underlying(reason))
        }
        QuadraticGraphProof::ClosedEllipse { conic, .. } => (conic, None),
        QuadraticGraphProof::IsolatedTangency { conic, center } => (conic, Some(center)),
    };
    let rects = rectangles(a, b, conic.map_b)?;
    if let Some(point) = isolated {
        let uv = [
            I::new(point.normalized_uv[0][0], point.normalized_uv[0][1])?,
            I::new(point.normalized_uv[1][0], point.normalized_uv[1][1])?,
        ];
        return Ok(match material(uv, &rects, None)? {
            Some(true) => TrimmedConicProof::IsolatedTangency { conic, point },
            Some(false) => TrimmedConicProof::Disjoint,
            None => return Err(TrimmedConicUnresolved::TrimTangencyOrCorner),
        });
    }
    let events = crossings(&conic, &rects)?;
    if events.is_empty() {
        // All finite sides have been accounted for; no material-active
        // crossing means membership is constant along the connected conic.
        let mut witnessed = None;
        for (p, _) in line_roots(&conic, 0, conic.center[0])? {
            if let Some(m) = material(p, &rects, None)? {
                if witnessed.is_some_and(|w| w != m) {
                    return Err(TrimmedConicUnresolved::ArithmeticOrOrdering);
                }
                witnessed = Some(m);
            }
        }
        return Ok(match witnessed {
            Some(true) => TrimmedConicProof::ClosedLoop { conic },
            Some(false) => TrimmedConicProof::Disjoint,
            None => return Err(TrimmedConicUnresolved::ArithmeticOrOrdering),
        });
    }
    let order = cyclic_order(&events)?;
    if order.len() % 2 != 0 {
        return Err(TrimmedConicUnresolved::ArithmeticOrOrdering);
    }
    let mut arcs = vec![];
    for (i, &j) in order.iter().enumerate() {
        let start = &events[j].endpoint;
        let end = &events[order[(i + 1) % order.len()]].endpoint;
        if start.enters_material == end.enters_material {
            return Err(TrimmedConicUnresolved::ArithmeticOrOrdering);
        }
        if start.enters_material {
            arcs.push(TrimmedConicArc {
                start: start.clone(),
                end: end.clone(),
            });
        }
    }
    Ok(TrimmedConicProof::OpenArcs { conic, arcs })
}
/// Exact material topology for admitted rectangular rings on an already
/// certified fully interior ellipse or isolated graph tangency. Unsupported
/// curved outlines, original-support-clipped conics, and ambiguous proof
/// paths return a typed unresolved result without approximate clipping.
pub fn certify_trimmed_quadratic_graph_ssi(
    a: &FreeTrimRegion,
    b: &FreeTrimRegion,
) -> TrimmedConicProof {
    prove(a, b).unwrap_or_else(|reason| TrimmedConicProof::Unresolved { reason })
}
