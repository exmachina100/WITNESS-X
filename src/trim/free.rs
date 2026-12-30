use super::{
    arc_box, boxes_separated, cross, dot, length, refined_arc_separation, sub, Error, Jet, Point,
    Surface, TrimLocation, Uv, UvCurve, EPS, MAX_VERTICES,
};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SegmentHit {
    /// Native arc parameter.
    pub t: f64,
    /// Fraction along the finite segment.
    pub s: f64,
}

impl UvCurve {
    /// Isolate transverse roots of the homogeneous signed distance polynomial.
    /// Unresolved, coincident and tangent cases fail closed.
    pub fn intersect_segment(&self, start: Uv, end: Uv) -> Result<Vec<SegmentHit>, Error> {
        let dir = sub(end, start);
        let size = length(dir);
        if !size.is_finite() || size <= EPS || self.poles.len() != self.axis.degree() + 1 {
            return Err(Error::InvalidInput);
        }
        let unit = dir.map(|x| x / size);
        let signed = |p| cross(unit, sub(p, start));
        let mut roots = vec![];
        let mut stack = vec![(self.clone(), 0)];
        let mut budget = 4096usize;
        while let Some((arc, depth)) = stack.pop() {
            budget = budget.checked_sub(1).ok_or(Error::ConstraintViolation)?;
            let values: Vec<_> = arc.poles.iter().map(|&p| signed(p)).collect();
            if values.iter().any(|v| !v.is_finite()) {
                return Err(Error::InvalidInput);
            }
            if values.iter().all(|&v| v > 0.) || values.iter().all(|&v| v < 0.) {
                continue;
            }
            let mut prev = 0.;
            let mut changes = 0;
            for &v in &values {
                if v != 0. {
                    if prev != 0. && (prev > 0.) != (v > 0.) {
                        changes += 1;
                    }
                    prev = v;
                }
            }
            if prev == 0. {
                return Err(Error::ConstraintViolation);
            }
            let [mut lo, mut hi] = arc.axis.domain();
            let first = values[0];
            let last = *values.last().unwrap();
            if changes == 0 {
                if first == 0. {
                    roots.push(lo);
                }
                if last == 0. {
                    roots.push(hi);
                }
            } else if changes == 1 && first != 0. && last != 0. {
                for _ in 0..70 {
                    let mid = lo + (hi - lo) * 0.5;
                    if mid == lo || mid == hi {
                        break;
                    }
                    let v = signed(self.bezier_point(mid)?);
                    if !v.is_finite() {
                        return Err(Error::Singular);
                    }
                    if v == 0. {
                        lo = mid;
                        hi = mid;
                        break;
                    }
                    if (v > 0.) == (first > 0.) {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                roots.push(lo + (hi - lo) * 0.5);
            } else {
                if depth >= 48 {
                    return Err(Error::ConstraintViolation);
                }
                let (l, r) = arc.split_bezier(lo + (hi - lo) * 0.5)?;
                stack.push((r, depth + 1));
                stack.push((l, depth + 1));
            }
        }
        roots.sort_by(f64::total_cmp);
        roots.dedup();
        let mut hits = vec![];
        for t in roots {
            let jet = self.jet(t)?;
            let s = dot(sub(jet[0], start), unit) / size;
            if !s.is_finite() || signed(jet[0]).abs() > EPS {
                return Err(Error::ConstraintViolation);
            }
            if !(-EPS..=1. + EPS).contains(&s) {
                continue;
            }
            let speed = length(jet[1]);
            if !speed.is_finite() || cross(unit, jet[1]).abs() <= EPS * speed {
                return Err(Error::Singular);
            }
            let s = s.clamp(0., 1.);
            if length(sub(jet[0], [start[0] + s * dir[0], start[1] + s * dir[1]])) > EPS {
                return Err(Error::ConstraintViolation);
            }
            hits.push(SegmentHit { t, s });
        }
        Ok(hits)
    }
}

type Bounds = [[f64; 2]; 2];
fn normalized(p: Uv, b: Bounds) -> Uv {
    std::array::from_fn(|k| (p[k] - b[k][0]) / (b[k][1] - b[k][0]))
}
fn direction(d: Uv) -> Result<Uv, Error> {
    let m = length(d);
    if !m.is_finite() || m <= EPS {
        return Err(Error::InvalidInput);
    }
    Ok(d.map(|x| x / m))
}
// A narrow analytic simple-loop profile that the generic strict
// adjacent convex-control separator cannot admit: two exact rational
// quarter-circle arcs and the vertical diameter. No arbitrary
// adjacent-contact relaxation. The explicit cardinal points, tangent
// control corners and exact rational weights prove a simple semicircle
// plus its diameter, entirely within the native chart.
fn exact_vertical_semicircle(ring: &[UvCurve], b: Bounds) -> bool {
    if ring.len() != 3 {
        return false;
    }
    let Some(line) = ring.iter().position(|c| c.axis.degree() == 1) else {
        return false;
    };
    let a = &ring[(line + 1) % 3];
    let c = &ring[(line + 2) % 3];
    let l = &ring[line];
    if l.poles.len() != 2
        || l.weights != [1., 1.]
        || [a, c].iter().any(|q| {
            q.axis.degree() != 2
                || q.poles.len() != 3
                || (q.weights != [1., 0.5, 0.5] && q.weights != [0.5, 0.5, 1.])
        })
    {
        return false;
    }
    let [p, m, n] = [a.poles[0], a.poles[2], c.poles[2]];
    if c.poles[0] != m || l.poles != [n, p] || p[0] != n[0] {
        return false;
    }
    let exact_add = |x: f64, y: f64| {
        let z = x + y;
        let t = z - x;
        (z.is_finite()
            && (x - (z - t)) + (y - t) == 0.
            && [x, y, z].iter().all(|v| *v == 0. || v.abs() >= 1e-180))
        .then_some(z)
    };
    let Some(d) = exact_add(p[1], -m[1]) else {
        return false;
    };
    let Some(e) = exact_add(m[0], -p[0]) else {
        return false;
    };
    let radius = d.abs();
    if radius <= 0.
        || e.abs() != radius
        || exact_add(m[1], -d) != Some(n[1])
        || a.poles[1] != [m[0], p[1]]
        || c.poles[1] != [m[0], n[1]]
    {
        return false;
    }
    if (0..2).any(|k| radius / (b[k][1] - b[k][0]) <= EPS * 8.) {
        return false;
    }
    ring.iter().all(|q| {
        q.poles
            .iter()
            .all(|p| (0..2).all(|k| b[k][0] <= p[k] && p[k] <= b[k][1]))
    })
}
fn validate(ring: &[UvCurve], b: Bounds, budget: &mut usize) -> Result<(), Error> {
    if exact_vertical_semicircle(ring, b) {
        return Ok(());
    }
    if ring.len() < 3 {
        return Err(Error::InvalidInput);
    }
    for (i, a) in ring.iter().enumerate() {
        if a.poles.len() != a.axis.degree() + 1
            || a.poles
                .iter()
                .any(|p| (0..2).any(|k| p[k] < b[k][0] || p[k] > b[k][1]))
        {
            return Err(Error::InvalidInput);
        }
        let next = &ring[(i + 1) % ring.len()];
        if a.poles.last() != next.poles.first() {
            return Err(Error::InvalidInput);
        }
        let p: Vec<_> = a.poles.iter().map(|&x| normalized(x, b)).collect();
        let n = p.len();
        let end = p[n - 1];
        let axis = direction(sub(end, p[0]))?;
        // Strict monotonicity of the projected control polygon prevents self crossings.
        if p.windows(2).any(|w| dot(axis, sub(w[1], w[0])) <= EPS) {
            return Err(Error::ConstraintViolation);
        }
        // A separating line through the joint excludes any other adjacent contact.
        let u = direction(sub(end, p[n - 2]))?;
        let v = direction(sub(normalized(next.poles[1], b), end))?;
        // The old equal-angle bisector is one possible separator,
        // not a necessary one. For example an exact quarter circle
        // joined to its radial line has a far control endpoint on the
        // bisector. Try a bounded family of weighted directions, but
        // retain the original strict all-control EPS separation proof.
        let separated = [1., 2., 0.5, 4., 0.25].into_iter().any(|w| {
            let Ok(sep) = direction([u[0] + w * v[0], u[1] + w * v[1]]) else {
                return false;
            };
            p[..n - 1].iter().all(|&x| dot(sep, sub(end, x)) > EPS)
                && next.poles[1..]
                    .iter()
                    .all(|&x| dot(sep, sub(normalized(x, b), end)) > EPS)
        });
        if !separated {
            return Err(Error::ConstraintViolation);
        }
        for (j, c) in ring.iter().enumerate().skip(i + 2) {
            if i != 0 || j + 1 != ring.len() {
                refined_arc_separation(a, c, b, budget)?;
            }
        }
    }
    Ok(())
}

// Replacing a segment by its chord preserves winding about a query outside
// the closed control box. Subdivide only ambiguous boxes near the query.
fn locate(ring: &[UvCurve], p: Uv, b: Bounds) -> Result<TrimLocation, Error> {
    let p = normalized(p, b);
    let mut inside = false;
    let mut budget = 8192usize;
    for arc in ring {
        let mut stack = vec![(arc.clone(), 0)];
        while let Some((c, depth)) = stack.pop() {
            budget = budget.checked_sub(1).ok_or(Error::ConstraintViolation)?;
            let bb = arc_box(&c, b);
            let a = normalized(c.poles[0], b);
            let z = normalized(*c.poles.last().unwrap(), b);
            if length(sub(a, p)) <= EPS || length(sub(z, p)) <= EPS {
                return Ok(TrimLocation::Boundary);
            }
            if (0..2).any(|k| p[k] < bb[k][0] - EPS || p[k] > bb[k][1] + EPS) {
                if (a[1] > p[1]) != (z[1] > p[1])
                    && a[0] + (p[1] - a[1]) * (z[0] - a[0]) / (z[1] - a[1]) > p[0]
                {
                    inside = !inside;
                }
            } else {
                if depth >= 52 {
                    return Err(Error::ConstraintViolation);
                }
                let [lo, hi] = c.axis.domain();
                let (l, r) = c.split_bezier(lo + (hi - lo) * 0.5)?;
                stack.push((r, depth + 1));
                stack.push((l, depth + 1));
            }
        }
    }
    Ok(if inside {
        TrimLocation::Inside
    } else {
        TrimLocation::Outside
    })
}

/// Positive rational weights confine every curve, and the enclosed
/// simple ring, to its normalized control hull box. Strict separation
/// (the original EPS margin) proves two hole rings neither intersect nor
/// contain one another; ambiguous boxes use the original exact refinement.
fn ring_box(ring: &[UvCurve], bounds: Bounds) -> Bounds {
    let mut out = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
    for curve in ring {
        for (axis, interval) in out.iter_mut().zip(arc_box(curve, bounds)) {
            axis[0] = axis[0].min(interval[0]);
            axis[1] = axis[1].max(interval[1]);
        }
    }
    out
}
/// Non-radial univariate rational Bezier loops over a NURBS support.
/// Loop zero is the outer boundary. Subsequent loops subtract disjoint holes.
#[derive(Clone, Debug, PartialEq)]
pub struct FreeTrimRegion {
    surface: Surface,
    rings: Vec<Vec<UvCurve>>,
    bounds: Bounds,
    ring_boxes: Vec<Bounds>,
}
impl FreeTrimRegion {
    pub fn new(
        surface: Surface,
        outer: Vec<UvCurve>,
        holes: Vec<Vec<UvCurve>>,
    ) -> Result<Self, Error> {
        // Keep the existing global arc and refinement budgets, rather
        // than imposing a second arbitrary limit of 16 holes. Every
        // ring has at least three arcs, so the total cap also bounds
        // the number of broad-phase ring pairs (at most 84 holes).
        if outer.len() < 3
            || outer.len() > MAX_VERTICES
            || holes.len() > (MAX_VERTICES - 3) / 3
            || holes.iter().any(|r| r.len() < 3)
        {
            return Err(Error::InvalidInput);
        }
        if holes
            .iter()
            .try_fold(outer.len(), |sum, ring| {
                sum.checked_add(ring.len()).filter(|n| *n <= MAX_VERTICES)
            })
            .is_none()
        {
            return Err(Error::InvalidInput);
        }
        let bounds = [surface.axes().0.domain(), surface.axes().1.domain()];
        let rings: Vec<_> = std::iter::once(outer).chain(holes).collect();
        let mut budget = 65536;
        let mut ring_boxes = Vec::with_capacity(rings.len());
        for (i, r) in rings.iter().enumerate() {
            validate(r, bounds, &mut budget)?;
            let bb = ring_box(r, bounds);
            for (j, other) in rings[..i].iter().enumerate() {
                if j != 0 && boxes_separated(bb, ring_boxes[j]) {
                    continue;
                }
                for a in r {
                    for b in other {
                        refined_arc_separation(a, b, bounds, &mut budget)?;
                    }
                }
                let expected = if j == 0 {
                    TrimLocation::Inside
                } else {
                    TrimLocation::Outside
                };
                if locate(other, r[0].poles[0], bounds)? != expected
                    || locate(r, other[0].poles[0], bounds)? != TrimLocation::Outside
                {
                    return Err(Error::ConstraintViolation);
                }
            }
            ring_boxes.push(bb);
        }
        Ok(Self {
            surface,
            rings,
            bounds,
            ring_boxes,
        })
    }
    /// The complete native support, bounded by its four straight domain
    /// sides in increasing-U-first order.
    pub fn untrimmed(surface: Surface) -> Result<Self, Error> {
        let [u0, u1] = surface.axes().0.domain();
        let [v0, v1] = surface.axes().1.domain();
        let corners = [[u0, v0], [u1, v0], [u1, v1], [u0, v1]];
        let outer = (0..4)
            .map(|i| {
                UvCurve::new(
                    crate::nurbs::Axis::new(1, vec![0., 0., 1., 1.])?,
                    vec![corners[i], corners[(i + 1) % 4]],
                    vec![1.; 2],
                )
            })
            .collect::<Result<_, _>>()?;
        Self::new(surface, outer, vec![])
    }
    pub fn surface(&self) -> &Surface {
        &self.surface
    }
    pub fn loops(&self) -> &[Vec<UvCurve>] {
        &self.rings
    }
    pub fn classify(&self, p: Uv) -> Result<TrimLocation, Error> {
        if p.iter().any(|v| !v.is_finite()) {
            return Err(Error::InvalidInput);
        }
        if (0..2).any(|k| p[k] < self.bounds[k][0] || p[k] > self.bounds[k][1]) {
            return Ok(TrimLocation::Outside);
        }
        let outer = locate(&self.rings[0], p, self.bounds)?;
        if outer != TrimLocation::Inside {
            return Ok(outer);
        }
        let q = normalized(p, self.bounds);
        for (r, bb) in self.rings[1..].iter().zip(&self.ring_boxes[1..]) {
            if boxes_separated([[q[0]; 2], [q[1]; 2]], *bb) {
                continue;
            }
            match locate(r, p, self.bounds)? {
                TrimLocation::Inside => return Ok(TrimLocation::Outside),
                TrimLocation::Boundary => return Ok(TrimLocation::Boundary),
                _ => {}
            }
        }
        Ok(TrimLocation::Inside)
    }
    pub fn jet(&self, p: Uv) -> Result<Jet, Error> {
        if self.classify(p)? == TrimLocation::Outside {
            return Err(Error::ConstraintViolation);
        }
        self.surface.jet(p[0], p[1])
    }
    pub fn boundary_jet(&self, ring: usize, arc: usize, t: f64) -> Result<[Point; 4], Error> {
        self.rings
            .get(ring)
            .and_then(|r| r.get(arc))
            .ok_or(Error::InvalidInput)?
            .lifted_jet(&self.surface, t)
    }
}
use crate::network::{Edit, NetworkError};
use crate::spline_network::{SplineDocument, SplineNetwork, SplineProposal};

impl FreeTrimRegion {
    /// Positive-length interior intervals as fractions along a native UV segment.
    /// Tangencies, coincident arcs and numerically ambiguous cuts are errors.
    pub fn clip_segment(&self, start: Uv, end: Uv) -> Result<Vec<[f64; 2]>, Error> {
        let a = normalized(start, self.bounds);
        let b = normalized(end, self.bounds);
        let d = sub(b, a);
        direction(d)?;
        let mut cuts = vec![0., 1.];
        for arc in self.rings.iter().flatten() {
            let bb = arc_box(arc, self.bounds);
            if (0..2).any(|k| bb[k][0] > a[k].max(b[k]) + EPS || bb[k][1] < a[k].min(b[k]) - EPS) {
                continue;
            }
            let c = UvCurve::new(
                arc.axis.clone(),
                arc.poles
                    .iter()
                    .map(|&p| normalized(p, self.bounds))
                    .collect(),
                arc.weights.clone(),
            )?;
            for hit in c.intersect_segment(a, b)? {
                cuts.push(hit.s);
            }
        }
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let delta = sub(end, start);
        let mut spans = vec![];
        for w in cuts.windows(2) {
            if (w[1] - w[0]) * length(d) <= EPS {
                return Err(Error::ConstraintViolation);
            }
            let mid = (w[0] + w[1]) * 0.5;
            match self.classify(std::array::from_fn(|k| start[k] + mid * delta[k]))? {
                TrimLocation::Boundary => return Err(Error::ConstraintViolation),
                TrimLocation::Inside => spans.push([w[0], w[1]]),
                TrimLocation::Outside => {}
            }
        }
        Ok(spans)
    }
}

/// Single support with immutable UV topology and mandatory projected-normal guard.
pub struct FreeTrimDocument {
    region: FreeTrimRegion,
    doc: SplineDocument,
}
#[derive(Debug)]
pub struct FreeTrimProposal {
    region: FreeTrimRegion,
    inner: SplineProposal,
}
impl FreeTrimProposal {
    pub fn region(&self) -> &FreeTrimRegion {
        &self.region
    }
    pub fn max_edit_residual(&self) -> f64 {
        self.inner.candidate().max_edit_residual
    }
}
impl FreeTrimDocument {
    pub fn new(region: FreeTrimRegion, normal: Point) -> Result<Self, NetworkError> {
        let n = SplineNetwork::new_sparse(vec![region.surface.clone()], vec![])?
            .with_projected_normals(vec![normal])?;
        Ok(Self {
            region,
            doc: SplineDocument::new(n)?,
        })
    }
    pub fn region(&self) -> &FreeTrimRegion {
        &self.region
    }
    pub fn revision(&self) -> u64 {
        self.doc.revision()
    }
    pub fn preview(&self, edits: &[Edit]) -> Result<FreeTrimProposal, NetworkError> {
        for e in edits {
            if let Edit::Point { uv, .. } = e {
                if self.region.classify(*uv).map_err(NetworkError::Geometry)?
                    == TrimLocation::Outside
                {
                    return Err(NetworkError::InvalidInput);
                }
            }
        }
        let inner = self.doc.preview(edits)?;
        let mut region = self.region.clone();
        region.surface = inner.candidate().surfaces[0].clone();
        Ok(FreeTrimProposal { region, inner })
    }
    pub fn commit(&mut self, p: FreeTrimProposal) -> Result<(), NetworkError> {
        self.doc.commit(p.inner)?;
        self.region = p.region;
        Ok(())
    }
    pub fn undo(&mut self) -> Result<(), NetworkError> {
        self.doc.undo()?;
        self.region.surface = self.doc.network().surfaces()[0].clone();
        Ok(())
    }
}

/// Native parameters of a transverse UV crossing on two Bezier spans.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ArcHit {
    pub a: f64,
    pub b: f64,
    pub gap: f64,
}

fn transverse(a: &UvCurve, b: &UvCurve) -> bool {
    // Every positive-weight Bezier tangent is a positive combination of
    // forward control edges. Strictly separated cones imply at most one hit.
    let mut sign = 0.;
    for x in a.poles.windows(2) {
        let u = sub(x[1], x[0]);
        for y in b.poles.windows(2) {
            let v = sub(y[1], y[0]);
            let d = cross(u, v);
            if !d.is_finite() || d.abs() <= 1e-7 * length(u) * length(v) {
                return false;
            }
            if sign != 0. && d.signum() != sign {
                return false;
            }
            sign = d.signum();
        }
    }
    true
}
fn refine_hit(a: &UvCurve, b: &UvCurve) -> Result<Option<ArcHit>, Error> {
    let [l, r] = a.axis.domain();
    let [p, q] = b.axis.domain();
    let mut x = l + (r - l) * 0.5;
    let mut y = p + (q - p) * 0.5;
    for _ in 0..20 {
        let u = a.jet(x)?;
        let v = b.jet(y)?;
        let e = sub(v[0], u[0]);
        let det = cross(u[1], v[1]);
        if !det.is_finite() || det.abs() <= 1e-7 * length(u[1]) * length(v[1]) {
            return Ok(None);
        }
        let dx = cross(e, v[1]) / det;
        let dy = cross(e, u[1]) / det;
        if !dx.is_finite() || !dy.is_finite() {
            return Err(Error::Singular);
        }
        if length(e) <= 1e-12 && dx.abs() <= (r - l) * 1e-11 && dy.abs() <= (q - p) * 1e-11 {
            return Ok(Some(ArcHit {
                a: x,
                b: y,
                gap: length(e),
            }));
        }
        let nx = (x + dx).clamp(l, r);
        let ny = (y + dy).clamp(p, q);
        if nx == x && ny == y {
            break;
        }
        x = nx;
        y = ny;
    }
    Ok(None)
}
impl UvCurve {
    /// Bounded pair subdivision. Reject unresolved contacts instead of
    /// returning an incomplete list of crossings.
    pub fn intersect_bezier(&self, other: &Self) -> Result<Vec<ArcHit>, Error> {
        if [self, other].iter().any(|c| {
            c.poles.len() != c.axis.degree() + 1 || c.poles.iter().flatten().any(|x| x.abs() > 1e6)
        }) {
            return Err(Error::InvalidInput);
        }
        let mut stack = vec![(self.clone(), other.clone(), 0)];
        let mut budget = 16384usize;
        let mut hits = vec![];
        let bounds = [[0., 1.]; 2];
        let width = |c: Bounds| (c[0][1] - c[0][0]).max(c[1][1] - c[1][0]);
        while let Some((a, b, depth)) = stack.pop() {
            budget = budget.checked_sub(1).ok_or(Error::ConstraintViolation)?;
            let aa = arc_box(&a, bounds);
            let bb = arc_box(&b, bounds);
            if super::boxes_separated(aa, bb) {
                continue;
            }
            if transverse(&a, &b) {
                if let Some(mut hit) = refine_hit(&a, &b)? {
                    hit.gap = length(sub(self.bezier_point(hit.a)?, other.bezier_point(hit.b)?));
                    if !hit.gap.is_finite() || hit.gap > EPS {
                        return Err(Error::ConstraintViolation);
                    }
                    hits.push(hit);
                    continue;
                }
            }
            if depth >= 64 || width(aa).max(width(bb)) <= EPS {
                return Err(Error::ConstraintViolation);
            }
            if width(aa) >= width(bb) {
                let [l, r] = a.axis.domain();
                let (x, y) = a.split_bezier(l + (r - l) * 0.5)?;
                stack.push((x, b.clone(), depth + 1));
                stack.push((y, b, depth + 1));
            } else {
                let [l, r] = b.axis.domain();
                let (x, y) = b.split_bezier(l + (r - l) * 0.5)?;
                stack.push((a.clone(), x, depth + 1));
                stack.push((a, y, depth + 1));
            }
        }
        hits.sort_by(|x, y| x.a.total_cmp(&y.a).then(x.b.total_cmp(&y.b)));
        let [l, r] = self.axis.domain();
        let [p, q] = other.axis.domain();
        hits.dedup_by(|x, y| {
            (x.a - y.a).abs() <= 1e-11 * (r - l) && (x.b - y.b).abs() <= 1e-11 * (q - p)
        });
        Ok(hits)
    }
}

impl FreeTrimRegion {
    /// Retain the interior portions of a rational UV path by homogeneous
    /// subdivision. Children retain native domains and traversal direction.
    pub fn clip_bezier(&self, path: &UvCurve) -> Result<Vec<UvCurve>, Error> {
        let convert = |c: &UvCurve| {
            UvCurve::new(
                c.axis.clone(),
                c.poles
                    .iter()
                    .map(|&p| normalized(p, self.bounds))
                    .collect(),
                c.weights.clone(),
            )
        };
        let query = convert(path)?;
        let [a, b] = path.axis.domain();
        direction(sub(*query.poles.last().unwrap(), query.poles[0]))?;
        let mut cuts = vec![a, b];
        for arc in self.rings.iter().flatten() {
            for h in query.intersect_bezier(&convert(arc)?)? {
                cuts.push(h.a);
            }
        }
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let mut result = Vec::new();
        let mut rest = path.clone();
        for pair in cuts.windows(2) {
            let [lo, hi] = [pair[0], pair[1]];
            if hi - lo <= EPS * (b - a) {
                return Err(Error::ConstraintViolation);
            }
            let piece = if hi == b {
                rest.clone()
            } else {
                let (l, r) = rest.split_bezier(hi)?;
                rest = r;
                l
            };
            match self.classify(path.bezier_point(lo + (hi - lo) * 0.5)?)? {
                TrimLocation::Boundary => return Err(Error::ConstraintViolation),
                TrimLocation::Outside => {}
                TrimLocation::Inside => result.push(piece),
            }
        }
        Ok(result)
    }
}
