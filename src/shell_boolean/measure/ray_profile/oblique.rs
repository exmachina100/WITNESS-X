//! Directed ray proof on original bounded positive rational one-cell charts.
//! Never changes source or caller tolerance; every inconclusive ray declines.
use super::{clear, split, H, I};
use crate::{
    sewing::{NativeHoledTrimShell, NativeSewFace},
    Point,
};
type H4 = [I; 4];

fn hull(p: &[I]) -> Option<I> {
    let first = p.first()?;
    Some(p.iter().fold(*first, |h, x| I {
        lo: h.lo.min(x.lo),
        hi: h.hi.max(x.hi),
    }))
}
fn neg(a: I) -> I {
    I {
        lo: -a.hi,
        hi: -a.lo,
    }
}
fn div(a: I, b: I) -> Option<I> {
    if b.lo > 0. {
        a.div_pos(b)
    } else if b.hi < 0. {
        neg(a).div_pos(neg(b))
    } else {
        None
    }
}
fn fixed(x: f64) -> Option<I> {
    I::point(x)
}
fn lerp(a: I, b: I, t: I) -> Option<I> {
    let r = a.mul(fixed(1.)?.sub(t)?)?.add(b.mul(t)?)?;
    // For a parameter subset of [0,1], every convex mixture stays in
    // its coefficient hull; intersect two independently valid bounds.
    let h = hull(&[a, b])?;
    let z = I {
        lo: r.lo.max(h.lo),
        hi: r.hi.min(h.hi),
    };
    (z.lo <= z.hi).then_some(z)
}
fn eval(mut p: Vec<I>, t: I) -> Option<I> {
    if t.lo < 0. || t.hi > 1. {
        return None;
    }
    while p.len() > 1 {
        p = p
            .windows(2)
            .map(|w| lerp(w[0], w[1], t))
            .collect::<Option<_>>()?;
    }
    p.pop()
}
fn split_poly(mut p: Vec<I>) -> Option<(Vec<I>, Vec<I>)> {
    let mut l = vec![*p.first()?];
    let mut r = vec![*p.last()?];
    while p.len() > 1 {
        p = p
            .windows(2)
            .map(|w| lerp(w[0], w[1], fixed(0.5)?))
            .collect::<Option<_>>()?;
        l.push(*p.first()?);
        r.push(*p.last()?);
    }
    r.reverse();
    Some((l, r))
}
fn choose(n: usize, k: usize) -> f64 {
    (0..k).fold(1., |a, i| a * (n - i) as f64 / (i + 1) as f64)
}
fn product(a: &[I], b: &[I]) -> Option<Vec<I>> {
    let (m, n) = (a.len() - 1, b.len() - 1);
    (0..=m + n)
        .map(|k| {
            let mut r = fixed(0.)?;
            for (i, &ai) in a
                .iter()
                .enumerate()
                .take(m.min(k) + 1)
                .skip(k.saturating_sub(n))
            {
                let j = k - i;
                let c = fixed(choose(m, i) * choose(n, j))?.div_pos(fixed(choose(m + n, k))?)?;
                r = r.add(ai.mul(b[j])?.mul(c)?)?;
            }
            Some(r)
        })
        .collect()
}
fn derivative(p: &[I]) -> Option<I> {
    hull(
        &p.windows(2)
            .map(|w| w[1].sub(w[0]))
            .collect::<Option<Vec<_>>>()?,
    )
}
/// Strict hull and monotonicity isolate all simple roots. If a root is
/// exactly on a split, no branch invents a sign; that ray is refused.
fn roots(p: Vec<I>, budget: &mut usize) -> Option<Vec<(I, bool)>> {
    let mut ready = vec![];
    let mut todo = vec![(p, 0., 1., 0usize)];
    while let Some((p, a, b, depth)) = todo.pop() {
        *budget = budget.checked_sub(1)?;
        if hull(&p)?.sign().is_some() {
            continue;
        }
        let deriv = derivative(&p)?.sign();
        let endpoints = (p.first()?.sign(), p.last()?.sign());
        if let (Some(d), (Some(sa), Some(sb))) = (deriv, endpoints) {
            if sa == sb {
                continue;
            }
            // Refine a single certified root monotonically, retaining
            // exact dyadic parameter interval and strict endpoint signs.
            let (mut p, mut a, mut b) = (p, a, b);
            for _ in depth..44 {
                let (l, r) = split_poly(p.clone())?;
                let Some(sm) = l.last()?.sign() else { break };
                let mid = (a + b) * 0.5;
                if sm == sa {
                    p = r;
                    a = mid
                } else {
                    p = l;
                    b = mid
                }
                if b - a <= 2.0_f64.powi(-34) {
                    break;
                }
            }
            ready.push((I { lo: a, hi: b }, d));
        } else {
            if depth >= 44 {
                return None;
            }
            let (l, r) = split_poly(p)?;
            let mid = (a + b) * 0.5;
            todo.push((r, mid, b, depth + 1));
            todo.push((l, a, mid, depth + 1));
        }
    }
    Some(ready)
}
// Directed signed winding of certified chord homotopies. The sign of
// the outer ring at an admitted point establishes chart orientation;
// no floating quadrature area or sampled normal decides this crossing.
fn signed_winding(chords: &[[H; 2]], k: f64) -> Option<i32> {
    let k = fixed(k)?;
    let project =
        |h: H| -> Option<[I; 2]> { Some([h[0].add(h[1].mul(k)?)?, h[1].sub(h[0].mul(k)?)?]) };
    let mut sum = 0;
    for &[a, b] in chords {
        let a = project(a)?;
        let b = project(b)?;
        let sa = a[1].sign()?;
        let sb = b[1].sign()?;
        if sa != sb && a[0].mul(b[1])?.sub(a[1].mul(b[0])?)?.sign()? == sb {
            sum += if sb { 1 } else { -1 };
        }
    }
    (-1..=1).contains(&sum).then_some(sum)
}
struct Chart<'a> {
    face: &'a NativeSewFace,
    rows: [Vec<H4>; 2],
    swap: bool,
    domain: [[f64; 2]; 2],
}
impl<'a> Chart<'a> {
    fn new(face: &'a NativeSewFace, q: Point) -> Option<Self> {
        let s = face.region.surface();
        let axes = [s.axes().0, s.axes().1];
        let n = axes.map(|a| a.pole_count());
        if axes.iter().any(|a| a.pole_count() != a.degree() + 1) {
            return None;
        }
        for long in [1, 0] {
            let short = 1 - long;
            if n[long] != 2 || !(2..=3).contains(&n[short]) {
                continue;
            }
            let idx = |i, j| {
                if long == 1 {
                    j * n[0] + i
                } else {
                    i * n[0] + j
                }
            };
            if (0..n[short]).any(|i| s.weights()[idx(i, 0)] != s.weights()[idx(i, 1)]) {
                continue;
            }
            let row = |j| -> Option<Vec<H4>> {
                (0..n[short])
                    .map(|i| {
                        let k = idx(i, j);
                        let p = s.poles()[k];
                        let w = fixed(s.weights()[k])?;
                        Some([
                            fixed(p[0])?.sub(fixed(q[0])?)?.mul(w)?,
                            fixed(p[1])?.sub(fixed(q[1])?)?.mul(w)?,
                            fixed(p[2])?.sub(fixed(q[2])?)?.mul(w)?,
                            w,
                        ])
                    })
                    .collect()
            };
            return Some(Self {
                face,
                rows: [row(0)?, row(1)?],
                swap: long == 0,
                domain: axes.map(|a| a.domain()),
            });
        }
        None
    }
    fn coord(&self, j: usize, k: usize) -> Vec<I> {
        self.rows[j].iter().map(|p| p[k]).collect()
    }
    fn h(&self, p: [I; 2], k: usize) -> Option<I> {
        let a = eval(self.coord(0, k), p[0])?;
        let b = eval(self.coord(1, k), p[0])?;
        lerp(a, b, p[1])
    }
    fn world(&self, p: [I; 2]) -> Option<[I; 3]> {
        let w = eval(self.coord(0, 3), p[0])?;
        Some([
            self.h(p, 0)?.div_pos(w)?,
            self.h(p, 1)?.div_pos(w)?,
            self.h(p, 2)?.div_pos(w)?,
        ])
    }
    // Full untrimmed support exclusion. Proves either point-clearance
    // or no projection intersection by strict interval separation.
    fn excludes(&self, ks: &[usize], tol: f64, budget: &mut usize) -> Option<bool> {
        let all = I { lo: 0., hi: 1. };
        let mut todo = vec![([all; 2], 0usize)];
        while let Some((p, depth)) = todo.pop() {
            *budget = budget.checked_sub(1)?;
            let w = self.world(p)?;
            if ks.iter().any(|&k| w[k].lo > tol || w[k].hi < -tol) {
                continue;
            }
            if depth >= 36 {
                return Some(false);
            }
            let k = depth % 2;
            let mut a = p;
            let mut b = p;
            let mid = (p[k].lo + p[k].hi) * 0.5;
            a[k].hi = mid;
            b[k].lo = mid;
            todo.push((b, depth + 1));
            todo.push((a, depth + 1));
        }
        Some(true)
    }
    fn trim_chords(&self, p: [I; 2], hit: [I; 3], tol: f64, budget: &mut usize) -> Option<i32> {
        let mut ins = vec![];
        for ring in self.face.region.loops() {
            let mut cs = vec![];
            for c in ring {
                if c.axis().pole_count() != c.axis().degree() + 1 || c.axis().degree() > 3 {
                    return None;
                }
                let v = c
                    .poles()
                    .iter()
                    .zip(c.weights())
                    .map(|(uv, &w)| {
                        let w = fixed(w)?;
                        let mut h = [w; 3];
                        for k in 0..2 {
                            let j = if self.swap { 1 - k } else { k };
                            let [lo, hi] = self.domain[j];
                            h[k] = fixed(uv[j])?
                                .sub(fixed(lo)?)?
                                .div_pos(fixed(hi)?.sub(fixed(lo)?)?)?
                                .sub(p[k])?
                                .mul(w)?;
                        }
                        Some(h)
                    })
                    .collect::<Option<Vec<_>>>()?;
                let mut work = vec![(v, 0)];
                while let Some((v, depth)) = work.pop() {
                    *budget = budget.checked_sub(1)?;
                    let mut uv = [I { lo: 0., hi: 1. }; 2];
                    for k in 0..2 {
                        let h = hull(
                            &v.iter()
                                .map(|a| a[k].div_pos(a[2]))
                                .collect::<Option<Vec<_>>>()?,
                        )?
                        .add(p[k])?;
                        uv[k] = I {
                            lo: h.lo.max(0.),
                            hi: h.hi.min(1.),
                        };
                        if uv[k].lo > uv[k].hi {
                            return None;
                        }
                    }
                    let w = self.world(uv)?;
                    let away =
                        (0..3).any(|k| w[k].sub(hit[k]).is_some_and(|d| d.lo > tol || d.hi < -tol));
                    if clear(&v, 0.)? && away {
                        cs.push([*v.first()?, *v.last()?]);
                    } else {
                        if depth >= 28 {
                            return None;
                        }
                        let (a, b) = split(v)?;
                        work.push((b, depth + 1));
                        work.push((a, depth + 1));
                    }
                }
            }
            ins.push(
                [0., 1., -1., 2., -2.]
                    .into_iter()
                    .find_map(|k| signed_winding(&cs, k))?,
            );
        }
        let outer = *ins.first()?;
        if outer == 0 {
            return ins[1..].iter().all(|&w| w == 0).then_some(0);
        }
        if ins[1..].iter().any(|&w| w != 0 && w != -outer) {
            return None;
        }
        let holes = ins[1..].iter().filter(|&&w| w != 0).count();
        match holes {
            0 => Some(outer),
            1 => Some(0),
            _ => None,
        }
    }
    fn crossings(
        &self,
        axis: usize,
        slopes: [f64; 2],
        tol: f64,
        budget: &mut usize,
    ) -> Option<i32> {
        let x = (axis + 1) % 3;
        let y = (axis + 2) % 3;
        // Cyclic projected axes annihilate the exact ray d=(sx,sy,1)
        // in cyclic coordinates. Their oriented cross product is d.
        let projected = |row: usize, k: usize| -> Option<Vec<I>> {
            let coordinate = [x, y][k];
            self.rows[row]
                .iter()
                .map(|h| h[coordinate].sub(h[axis].mul(fixed(slopes[k])?)?))
                .collect()
        };
        let f = [projected(0, 0)?, projected(0, 1)?];
        let e = [projected(1, 0)?, projected(1, 1)?];
        for k in 0..2 {
            if hull(&f[k].iter().chain(&e[k]).copied().collect::<Vec<_>>())?
                .sign()
                .is_some()
            {
                return Some(0);
            }
        }
        let g = (0..2)
            .map(|k| {
                e[k].iter()
                    .zip(&f[k])
                    .map(|(a, b)| a.sub(*b))
                    .collect::<Option<Vec<_>>>()
            })
            .collect::<Option<Vec<_>>>()?;
        let r = product(&f[0], &g[1])?
            .into_iter()
            .zip(product(&f[1], &g[0])?)
            .map(|(a, b)| a.sub(b))
            .collect::<Option<Vec<_>>>()?;
        if hull(&r)?.sign().is_some() {
            return Some(0);
        }
        let mut root_budget = 4096;
        let Some(roots) = roots(r, &mut root_budget) else {
            return if slopes == [0., 0.] {
                self.excludes(&[x, y], 0., budget)?.then_some(0)
            } else {
                None
            };
        };
        let mut sum = 0;
        for (u, positive) in roots {
            let mut v = None;
            for k in 0..2 {
                if eval(g[k].clone(), u)?.sign().is_some() {
                    v = div(neg(eval(f[k].clone(), u)?), eval(g[k].clone(), u)?);
                    break;
                }
            }
            let v = v?;
            if v.hi < 0. || v.lo > 1. {
                continue;
            }
            if u.lo <= 0. || u.hi >= 1. || v.lo <= 0. || v.hi >= 1. {
                return None;
            }
            let p = [u, v];
            let hit = self.world(p)?;
            if hit[axis].hi < -tol {
                continue;
            }
            if hit[axis].lo <= tol {
                return None;
            }
            let orientation = self.trim_chords(p, hit, tol, budget)?;
            if orientation != 0 {
                // The determinant and trim orientation use the same normalized
                // possibly transposed chart, so the swap cancels.
                let outward = positive ^ (orientation < 0) ^ self.face.reversed;
                sum += if outward { 1 } else { -1 };
            }
        }
        Some(sum)
    }
}
pub(super) fn classify(shell: &NativeHoledTrimShell, q: Point, tol: f64) -> Option<bool> {
    if !tol.is_finite()
        || tol < 0.
        || q.iter().any(|x| !x.is_finite())
        || shell.edges().iter().any(|e| {
            !e.evidence.lift_gap_bound_mm.is_finite() || e.evidence.lift_gap_bound_mm > tol
        })
    {
        return None;
    }
    let charts = shell
        .faces()
        .iter()
        .map(|f| Chart::new(f, q))
        .collect::<Option<Vec<_>>>()?;
    let mut budget = 65536;
    for c in &charts {
        if !c.excludes(&[0, 1, 2], tol, &mut budget)? {
            return None;
        }
    }
    for (axis, slopes) in [
        (2, [0., 0.]),
        (0, [0., 0.]),
        (1, [0., 0.]),
        (2, [0.5, 0.25]),
        (2, [-0.25, 0.5]),
        (0, [0.5, -0.25]),
    ] {
        let mut budget = 65536;
        let sum = charts.iter().try_fold(0, |a, c| {
            Some(a + c.crossings(axis, slopes, tol, &mut budget)?)
        });
        match sum {
            Some(0) => return Some(false),
            Some(1) => return Some(true),
            _ => {}
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    fn polynomial(values: &[f64]) -> Vec<I> {
        values.iter().map(|&x| fixed(x).unwrap()).collect()
    }
    #[test]
    fn bounded_resultant_roots_cover_simple_signs_but_refuse_tangent_and_endpoint() {
        let p = roots(polynomial(&[-0.375, 0.625]), &mut 4096).unwrap();
        assert_eq!(p.len(), 1);
        assert!(p[0].1 && p[0].0.lo <= 0.375 && p[0].0.hi >= 0.375);
        let p = roots(polynomial(&[0.375, -0.625]), &mut 4096).unwrap();
        assert_eq!(p.len(), 1);
        assert!(!p[0].1 && p[0].0.lo <= 0.375 && p[0].0.hi >= 0.375);
        assert!(roots(polynomial(&[1., 0.5, 1.]), &mut 4096)
            .unwrap()
            .is_empty());
        assert!(roots(polynomial(&[0.25, -0.25, 0.25]), &mut 4096).is_none());
        assert!(roots(polynomial(&[0., 1.]), &mut 4096).is_none());
        assert!(roots(polynomial(&[0., 0., 0.]), &mut 4096).is_none());
    }
}

#[cfg(test)]
#[test]
fn transposed_chart_crossing_sign_is_certified_directly() {
    use crate::{
        nurbs::{Axis, Surface},
        trim::{FreeTrimRegion, UvCurve},
    };
    let a = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    let b = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let s = Surface::new(
        a.clone(),
        b,
        vec![
            [0., 0., 0.],
            [1., 0., 0.],
            [0., 0.5, 0.],
            [1., 0.5, 0.],
            [0., 1., 0.],
            [1., 1., 0.],
        ],
        vec![1.; 6],
    )
    .unwrap();
    let corners = [[0., 0.], [1., 0.], [1., 1.], [0., 1.]];
    let r = (0..4)
        .map(|i| {
            UvCurve::new(
                a.clone(),
                vec![corners[i], corners[(i + 1) % 4]],
                vec![1.; 2],
            )
            .unwrap()
        })
        .collect();
    let mut f = NativeSewFace {
        id: 1,
        reversed: false,
        region: FreeTrimRegion::new(s, r, vec![]).unwrap(),
        arcs: vec![],
    };
    let q = [0.3, 0.4, -1.];
    let chart = Chart::new(&f, q).unwrap();
    assert!(chart.swap);
    assert_eq!(chart.crossings(2, [0., 0.], 1e-6, &mut 65536), Some(1));
    f.reversed = true;
    assert_eq!(
        Chart::new(&f, q)
            .unwrap()
            .crossings(2, [0., 0.], 1e-6, &mut 65536),
        Some(-1)
    );
}
