//! Bounded simple-root clipping of the original transverse homogeneous
//! plane/ruled graph. Only distinct, exhaustively isolated simple crossings
//! are admitted; downstream trim, topology and sewing remain mandatory.
use super::*;

fn signed(c: &[I]) -> Option<bool> {
    if c.iter().all(|x| x.lo > 0.) {
        Some(true)
    } else if c.iter().all(|x| x.hi < 0.) {
        Some(false)
    } else {
        None
    }
}
fn split(c: &[I], t: I) -> Option<(Vec<I>, Vec<I>)> {
    let q = I::point(1.)?.sub(t)?;
    let mut w = c.to_vec();
    let mut l = vec![w[0]];
    let mut r = vec![w[w.len() - 1]];
    for d in 1..c.len() {
        for j in 0..c.len() - d {
            w[j] = w[j].mul(q)?.add(w[j + 1].mul(t)?)?;
        }
        l.push(w[0]);
        r.push(w[c.len() - 1 - d]);
    }
    r.reverse();
    Some((l, r))
}
fn restrict(c: &[I], lo: f64, hi: f64) -> Option<Vec<I>> {
    if !(0. <= lo && lo < hi && hi <= 1.) {
        return None;
    }
    let p = if hi == 1. {
        c.to_vec()
    } else {
        split(c, I::point(hi)?)?.0
    };
    if lo == 0. {
        Some(p)
    } else {
        Some(split(&p, I::point(lo)?.div(I::point(hi)?)?)?.1)
    }
}
fn at(c: &[I], t: f64) -> Option<I> {
    if t == 0. {
        return c.first().copied();
    }
    if t == 1. {
        return c.last().copied();
    }
    split(c, I::point(t)?)?.0.last().copied()
}
/// Exhaustively cover the domain by Bernstein sign-proven cells or narrow
/// simple-root brackets. Derivative signs certify uniqueness on brackets.
/// An uncertain endpoint, repeated root, coincident polynomial, or limit
/// exhaustion declines rather than guessing a branch.
fn brackets(c: &[I]) -> Option<Vec<[f64; 2]>> {
    signed(&[c[0]])?;
    signed(&[c[c.len() - 1]])?;
    let mut work = vec![(0., 1., c.to_vec(), 0u8)];
    let mut roots = Vec::new();
    let mut visited = 0;
    while let Some((lo, hi, cc, depth)) = work.pop() {
        visited += 1;
        if visited > 2048 || depth > 60 {
            return None;
        }
        if signed(&cc).is_some() {
            continue;
        }
        let sl = signed(&[cc[0]])?;
        let sr = signed(&[cc[cc.len() - 1]])?;
        let d = cc
            .windows(2)
            .map(|w| w[1].sub(w[0]))
            .collect::<Option<Vec<_>>>()?;
        if hi - lo <= 2e-12 && sl != sr && signed(&d).is_some() {
            roots.push([lo, hi]);
            continue;
        }
        if depth == 60 {
            return None;
        }
        let mut next = None;
        for f in [0.5, 0.375, 0.625] {
            let mid = lo + f * (hi - lo);
            if !(lo < mid && mid < hi) {
                continue;
            }
            let t = I::point(mid)?
                .sub(I::point(lo)?)?
                .div(I::point(hi)?.sub(I::point(lo)?)?)?;
            let (l, r) = split(&cc, t)?;
            if signed(&[l[l.len() - 1]]).is_some() {
                next = Some((mid, l, r));
                break;
            }
        }
        let (mid, l, r) = next?;
        work.push((mid, hi, r, depth + 1));
        work.push((lo, mid, l, depth + 1));
    }
    roots.sort_by(|a, b| a[0].total_cmp(&b[0]));
    Some(roots)
}
#[derive(Clone, Copy)]
struct Root {
    range: [f64; 2],
    owner: usize,
}
impl Root {
    fn mid(self) -> f64 {
        self.range[0] + 0.5 * (self.range[1] - self.range[0])
    }
}
fn restrict_uv(c: &UvCurve, lo: f64, hi: f64) -> Option<UvCurve> {
    let c = if hi == 1. {
        c.clone()
    } else {
        c.split_bezier(hi).ok()?.0
    };
    let c = if lo == 0. {
        c
    } else {
        c.split_bezier(lo).ok()?.1
    };
    curve(c.poles().to_vec(), c.weights().to_vec())
}
struct Graph {
    den: Vec<I>,
    num: [Vec<I>; 2],
    inequalities: [Vec<I>; 6],
    ca: UvCurve,
    cb: UvCurve,
}
fn graph(s: &Surface, p: Plane) -> Option<Graph> {
    let (u, v) = s.axes();
    if u.degree() != 2 || u.pole_count() != 3 || v.degree() != 1 || v.pole_count() != 2 {
        return None;
    }
    let w = s.weights();
    let pp = s.poles();
    let k = p.const_axis;
    if (0..3).any(|i| w[i] != w[i + 3] || w[i] <= 0.) {
        return None;
    }
    let sign = if pp[3][k] > pp[0][k] { 1. } else { -1. };
    let (mut en, mut nn, mut wi) = (vec![], vec![], vec![]);
    let (mut ef, mut nf, mut points) = (vec![], vec![], vec![]);
    for i in 0..3 {
        let g = I::point(w[i])?;
        let d = I::point(pp[i + 3][k])?
            .sub(I::point(pp[i][k])?)?
            .mul(I::point(sign)?)?;
        let n = I::point(p.constant)?
            .sub(I::point(pp[i][k])?)?
            .mul(I::point(sign)?)?;
        if d.lo <= 0. {
            return None;
        }
        en.push(g.mul(d)?);
        nn.push(g.mul(n)?);
        wi.push(g);
        let d = (pp[i + 3][k] - pp[i][k]) * sign;
        let n = (p.constant - pp[i][k]) * sign;
        let t = n / d;
        let x: Point = std::array::from_fn(|a| pp[i][a] + t * (pp[i + 3][a] - pp[i][a]));
        points.push(p.project(x));
        ef.push(w[i] * d);
        nf.push(w[i] * n);
    }
    let den = product(&wi, &en)?;
    if signed(&den) != Some(true) {
        return None;
    }
    let cap = en
        .iter()
        .zip(&nn)
        .map(|(&e, &n)| e.sub(n))
        .collect::<Option<Vec<_>>>()?;
    let mut inequalities = [nn.clone(), cap, vec![], vec![], vec![], vec![]];
    let mut num = [vec![], vec![]];
    for j in 0..2 {
        let ax = p.world[j];
        let origin = p.start[j].min(p.end[j]);
        let extent = I::point(p.end[j].max(p.start[j]))?.sub(I::point(origin)?)?;
        let a = (0..3)
            .map(|i| wi[i].mul(I::point(pp[i][ax])?.sub(I::point(origin)?)?))
            .collect::<Option<Vec<_>>>()?;
        let b = (0..3)
            .map(|i| wi[i].mul(I::point(pp[i + 3][ax])?.sub(I::point(pp[i][ax])?)?))
            .collect::<Option<Vec<_>>>()?;
        num[j] = product(&a, &en)?
            .into_iter()
            .zip(product(&b, &nn)?)
            .map(|(x, y)| x.add(y))
            .collect::<Option<Vec<_>>>()?;
        inequalities[2 + 2 * j] = num[j].clone();
        inequalities[3 + 2 * j] = den
            .iter()
            .zip(&num[j])
            .map(|(&d, &n)| extent.mul(d)?.sub(n))
            .collect::<Option<Vec<_>>>()?;
    }
    let ca = curve(points, w[..3].to_vec())?;
    let (ud, vd) = (u.domain(), v.domain());
    let (mut cp, mut cw) = (vec![], vec![]);
    for i in 0..4 {
        let a = (3 - i) as f64 / 3.;
        let b = i as f64 / 3.;
        let e0 = if i < 3 { a * ef[i] } else { 0. };
        let e1 = if i > 0 { b * ef[i - 1] } else { 0. };
        let n0 = if i < 3 { a * nf[i] } else { 0. };
        let n1 = if i > 0 { b * nf[i - 1] } else { 0. };
        let d = e0 + e1;
        let x = if i == 0 {
            ud[0]
        } else if i == 3 {
            ud[1]
        } else {
            (e0 * ud[0] + e1 * ud[1]) / d
        };
        cp.push([x, vd[0] + (vd[1] - vd[0]) * (n0 + n1) / d]);
        cw.push(d);
    }
    Some(Graph {
        den,
        num,
        inequalities,
        ca,
        cb: curve(cp, cw)?,
    })
}
fn set_endpoint(c: &UvCurve, last: bool, axis: usize, value: f64) -> Option<UvCurve> {
    let mut pp = c.poles().to_vec();
    let i = if last { pp.len() - 1 } else { 0 };
    pp[i][axis] = value;
    curve(pp, c.weights().to_vec())
}
fn owned_endpoint(
    p: Plane,
    s: &Surface,
    ca: &mut UvCurve,
    cb: &mut UvCurve,
    r: Root,
    last: bool,
) -> Option<()> {
    if r.owner < 2 {
        *cb = set_endpoint(cb, last, 1, s.axes().1.domain()[r.owner])?;
    } else {
        let j = (r.owner - 2) / 2;
        let upper = (r.owner - 2) % 2 == 1;
        let endpoint = usize::from(upper == (p.end[j] > p.start[j]));
        *ca = set_endpoint(ca, last, j, p.uv[j][endpoint])?;
    }
    Some(())
}
fn in_domain(c: &UvCurve, bounds: [[f64; 2]; 2]) -> bool {
    c.poles()
        .iter()
        .all(|q| (0..2).all(|j| bounds[j][0] <= q[j] && q[j] <= bounds[j][1]))
}
fn actual_controls(g: &Graph, lo: f64, hi: f64) -> Option<(Vec<I>, [Vec<I>; 2])> {
    Some((
        restrict(&g.den, lo, hi)?,
        [restrict(&g.num[0], lo, hi)?, restrict(&g.num[1], lo, hi)?],
    ))
}
fn source_regular(den: &[I], num: &[Vec<I>; 2]) -> Option<()> {
    let cart = [
        num[0]
            .iter()
            .zip(den)
            .map(|(&n, &d)| n.div(d))
            .collect::<Option<Vec<_>>>()?,
        num[1]
            .iter()
            .zip(den)
            .map(|(&n, &d)| n.div(d))
            .collect::<Option<Vec<_>>>()?,
    ];
    [
        [1., 0.],
        [0., 1.],
        [1., 1.],
        [1., -1.],
        [2., 1.],
        [2., -1.],
        [1., 2.],
        [1., -2.],
    ]
    .into_iter()
    .any(|[x, y]| {
        cart[0]
            .iter()
            .zip(&cart[1])
            .map(|(&a, &b)| a.mul(I::point(x)?)?.add(b.mul(I::point(y)?)?))
            .collect::<Option<Vec<_>>>()
            .is_some_and(|q| monotone(&q))
    })
    .then_some(())
}
fn original_error(p: Plane, ca: &UvCurve, den: &[I], num: &[Vec<I>; 2]) -> Option<f64> {
    let pw = ca
        .weights()
        .iter()
        .map(|&x| I::point(x))
        .collect::<Option<Vec<_>>>()?;
    let dd = product(den, &pw)?;
    if signed(&dd) != Some(true) {
        return None;
    }
    let min = dd.iter().map(|d| d.lo).fold(f64::INFINITY, f64::min);
    let mut error = 0.;
    for (j, n) in num.iter().enumerate() {
        let origin = p.start[j].min(p.end[j]);
        let cp = ca
            .poles()
            .iter()
            .zip(&pw)
            .map(|(q, &w)| {
                let [lo, hi] = p.uv[j];
                let t = I::point(q[j])?
                    .sub(I::point(lo)?)?
                    .div(I::point(hi)?.sub(I::point(lo)?)?)?;
                w.mul(affine(p.start[j], p.end[j], t)?.sub(I::point(origin)?)?)
            })
            .collect::<Option<Vec<_>>>()?;
        let e = product(n, &pw)?
            .into_iter()
            .zip(product(&cp, den)?)
            .map(|(a, b)| a.sub(b).map(I::abs))
            .collect::<Option<Vec<_>>>()?
            .into_iter()
            .fold(0., f64::max);
        error = (error + (e / min).next_up()).next_up();
    }
    Some(error)
}
/// The exact root and any lost/gained tiny terminal interval are inside
/// this bracket hull; bound their distance to the emitted endpoint on
/// the actual plane. The endpoint boundary coordinate is assigned only
/// to its unique proved owner, never inferred from proximity.
fn endpoint_error(p: Plane, ca: &UvCurve, g: &Graph, r: Root, last: bool) -> Option<f64> {
    let (d, n) = actual_controls(g, r.range[0], r.range[1])?;
    let i = if last { ca.poles().len() - 1 } else { 0 };
    let q = ca.poles()[i];
    let mut e = 0.;
    for j in 0..2 {
        let [lo, hi] = p.uv[j];
        let o = p.start[j].min(p.end[j]);
        let t = I::point(q[j])?
            .sub(I::point(lo)?)?
            .div(I::point(hi)?.sub(I::point(lo)?)?)?;
        let x = affine(p.start[j], p.end[j], t)?.sub(I::point(o)?)?;
        let z = n[j]
            .iter()
            .zip(&d)
            .map(|(&n, &d)| n.div(d)?.sub(x).map(I::abs))
            .collect::<Option<Vec<_>>>()?
            .into_iter()
            .fold(0., f64::max);
        e = (e + z).next_up();
    }
    Some(e)
}
/// Root-free original graph entirely in both finite supports, even
/// when one of its coarse control hulls extends outside. Prove absence
/// of every simple or ambiguous boundary root and strict positive sign
/// of all six inequalities before considering any emitted section.
/// The entire original graph is one injective branch. Subdivide only
/// its stored pcurves, never the source chart; a grouped branch preserves
/// internal junctions and degree <=3 for existing sewing validators.
pub(super) fn root_free(
    plane_s: &Surface,
    s: &Surface,
    p: Plane,
    tol: f64,
) -> Option<Vec<PairedPcurveSegment>> {
    if !tol.is_finite() || tol <= 0. {
        return None;
    }
    let g = graph(s, p)?;
    for c in &g.inequalities {
        if !brackets(c)?.is_empty() || signed(&[at(c, 0.5)?]) != Some(true) {
            return None;
        }
    }
    let (den, num) = actual_controls(&g, 0., 1.)?;
    source_regular(&den, &num)?;
    const MAX_SPANS: usize = 16;
    let bounds = [s.axes().0.domain(), s.axes().1.domain()];
    let mut work = vec![(0., 1., g.ca.clone(), g.cb.clone())];
    let mut out = Vec::new();
    while let Some((lo, hi, ca, cb)) = work.pop() {
        if !in_domain(&ca, p.uv) || !in_domain(&cb, bounds) {
            if work.len() + out.len() + 2 > MAX_SPANS {
                return None;
            }
            let mid = lo + 0.5 * (hi - lo);
            if !(lo < mid && mid < hi) {
                return None;
            }
            let (al, ar) = ca.split_bezier(mid).ok()?;
            let (bl, br) = cb.split_bezier(mid).ok()?;
            // The common original parameter point is stored identically
            // on adjacent child controls, on both original supports.
            if al.poles().last() != ar.poles().first() || bl.poles().last() != br.poles().first() {
                return None;
            }
            work.push((mid, hi, ar, br));
            work.push((lo, mid, al, bl));
            continue;
        }
        let (den, num) = actual_controls(&g, lo, hi)?;
        let error = original_error(p, &ca, &den, &num)?;
        let pair = segment(plane_s, s, ca.clone(), cb.clone(), tol).or_else(|| {
            let evidence = directed_pair(plane_s, s, &ca, &cb, tol)?;
            Some(PairedPcurveSegment {
                a: ca,
                b: cb,
                evidence,
            })
        })?;
        if (error + pair.evidence.lift_gap_bound_mm).next_up() > tol {
            return None;
        }
        out.push(pair);
    }
    if out.is_empty()
        || out.windows(2).any(|w| {
            w[0].a.poles().last() != w[1].a.poles().first()
                || w[0].b.poles().last() != w[1].b.poles().first()
        })
    {
        return None;
    }
    Some(out)
}

pub(super) fn clipped(
    plane_s: &Surface,
    s: &Surface,
    p: Plane,
    tol: f64,
) -> Option<Vec<PairedPcurveSegment>> {
    if !tol.is_finite() || tol <= 0. {
        return None;
    }
    let g = graph(s, p)?;
    let mut roots = vec![];
    for (owner, c) in g.inequalities.iter().enumerate() {
        for range in brackets(c)? {
            roots.push(Root { range, owner });
        }
    }
    roots.sort_by(|a, b| a.range[0].total_cmp(&b.range[0]));
    if roots.is_empty() || roots.windows(2).any(|q| q[0].range[1] >= q[1].range[0]) {
        return None;
    }
    let mut out = vec![];
    for i in 0..=roots.len() {
        let left = i.checked_sub(1).map(|j| roots[j]);
        let right = roots.get(i).copied();
        let l = left.map_or(0., |r| r.range[1]);
        let h = right.map_or(1., |r| r.range[0]);
        if l >= h {
            return None;
        }
        let mid = l + 0.5 * (h - l);
        let signs = g
            .inequalities
            .iter()
            .map(|c| signed(&[at(c, mid)?]))
            .collect::<Option<Vec<_>>>()?;
        if signs.iter().any(|&x| !x) {
            continue;
        }
        let lo = left.map_or(0., Root::mid);
        let hi = right.map_or(1., Root::mid);
        let (den, num) = actual_controls(&g, lo, hi)?;
        source_regular(&den, &num)?;
        let mut ca = restrict_uv(&g.ca, lo, hi)?;
        let mut cb = restrict_uv(&g.cb, lo, hi)?;
        let mut end: f64 = 0.;
        for (r, last) in [(left, false), (right, true)] {
            if let Some(r) = r {
                owned_endpoint(p, s, &mut ca, &mut cb, r, last)?;
                end = end.max(endpoint_error(p, &ca, &g, r, last)?);
            }
        }
        if !in_domain(&ca, p.uv) || !in_domain(&cb, [s.axes().0.domain(), s.axes().1.domain()]) {
            return None;
        }
        let error = original_error(p, &ca, &den, &num)?;
        let pair = segment(plane_s, s, ca.clone(), cb.clone(), tol).or_else(|| {
            let evidence = directed_pair(plane_s, s, &ca, &cb, tol)?;
            Some(PairedPcurveSegment {
                a: ca,
                b: cb,
                evidence,
            })
        })?;
        if ((error + end).next_up() + pair.evidence.lift_gap_bound_mm).next_up() > tol {
            return None;
        }
        out.push(pair);
    }
    if out.is_empty() {
        None
    } else {
        Some(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn poly(c: &[f64]) -> Vec<I> {
        c.iter().map(|&v| I::point(v).unwrap()).collect()
    }
    #[test]
    fn exhaustive_simple_crossing_brackets_refuse_repeated_and_boundary_roots() {
        let two = brackets(&poly(&[3., -5., 3.])).unwrap();
        assert_eq!(two.len(), 2);
        for (r, x) in two.into_iter().zip([0.25, 0.75]) {
            assert!(r[0] < x && x < r[1] && r[1] - r[0] <= 2e-12);
        }
        assert!(brackets(&poly(&[1., -1., 1.])).is_none());
        assert!(brackets(&poly(&[0., 1., 1.])).is_none());
        assert!(brackets(&poly(&[0., 0., 0.])).is_none());
        assert!(brackets(&poly(&[1., 2., 1.])).unwrap().is_empty());
    }
}
