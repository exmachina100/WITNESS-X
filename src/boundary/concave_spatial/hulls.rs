//! Strict projected control-hull separation for non-overlapping curved
//! ear regions. The analytic radial geometry remains inside these hulls.
use super::{Uv, EPS};

#[derive(Clone, Copy, Debug)]
pub(super) struct HullPoint {
    pub p: Uv,
    /// Original endpoint identity; only intended common vertices may
    /// contact another hull. Interior source poles have no vertex ID.
    pub vertex: Option<usize>,
}
pub(super) struct HullRegion {
    pub vertices: [usize; 3],
    pub points: Vec<HullPoint>,
}
pub(super) struct HullFailure {
    pub first: usize,
    pub second: usize,
    pub shared_vertices: usize,
    pub best_margin: Option<f64>,
}
fn sub(a: Uv, b: Uv) -> Uv {
    [a[0] - b[0], a[1] - b[1]]
}
fn dot(a: Uv, b: Uv) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}
fn norm(a: Uv) -> f64 {
    a[0].hypot(a[1])
}
fn vertex(region: &HullRegion, id: usize) -> Option<Uv> {
    region
        .points
        .iter()
        .find(|p| p.vertex == Some(id))
        .map(|p| p.p)
}

fn shared_edge(a: &HullRegion, b: &HullRegion, shared: [usize; 2]) -> Option<f64> {
    let p = vertex(a, shared[0])?;
    let q = vertex(a, shared[1])?;
    if vertex(b, shared[0])? != p || vertex(b, shared[1])? != q {
        return None;
    }
    let d = sub(q, p);
    let len = norm(d);
    if !len.is_finite() || len <= EPS {
        return None;
    }
    let mut n = [-d[1] / len, d[0] / len];
    let unique = vertex(a, *a.vertices.iter().find(|i| !shared.contains(i))?)?;
    if dot(n, sub(unique, p)) < 0. {
        n = n.map(|v| -v);
    }
    let margin = |r: &HullRegion, sign: f64| {
        r.points
            .iter()
            .filter(|q| !q.vertex.is_some_and(|i| shared.contains(&i)))
            .map(|q| sign * dot(n, sub(q.p, p)))
            .fold(f64::INFINITY, f64::min)
    };
    let m = margin(a, 1.).min(margin(b, -1.));
    m.is_finite().then_some(m)
}

fn shared_vertex(a: &HullRegion, b: &HullRegion, id: usize) -> Option<f64> {
    let p = vertex(a, id)?;
    if vertex(b, id)? != p {
        return None;
    }
    // A strict line through p exists iff vectors from A and negated
    // vectors from B fit inside one open semicircle. Use the largest
    // angular gap only to find a candidate normal; final signed distances
    // verify strict separation independently of trigonometric rounding.
    let mut vectors = Vec::new();
    for (r, sign) in [(a, 1.), (b, -1.)] {
        for q in r.points.iter().filter(|q| q.vertex != Some(id)) {
            let v = sub(q.p, p).map(|x| sign * x);
            if !norm(v).is_finite() || norm(v) <= EPS {
                return Some(0.);
            }
            vectors.push(v);
        }
    }
    let mut angles: Vec<_> = vectors.iter().map(|v| v[1].atan2(v[0])).collect();
    angles.sort_by(f64::total_cmp);
    let mut biggest = 0.;
    let mut start = 0.;
    for i in 0..angles.len() {
        let next = if i + 1 == angles.len() {
            angles[0] + std::f64::consts::TAU
        } else {
            angles[i + 1]
        };
        let gap = next - angles[i];
        if gap > biggest {
            biggest = gap;
            start = next;
        }
    }
    let theta = start + (std::f64::consts::TAU - biggest) * 0.5;
    let n = [theta.cos(), theta.sin()];
    let m = vectors
        .into_iter()
        .map(|v| dot(n, v))
        .fold(f64::INFINITY, f64::min);
    m.is_finite().then_some(m)
}

fn disjoint(a: &HullRegion, b: &HullRegion) -> Option<f64> {
    let interval = |r: &HullRegion, n: Uv| {
        r.points
            .iter()
            .map(|p| dot(n, p.p))
            .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], x| {
                [lo.min(x), hi.max(x)]
            })
    };
    let gap = |n| {
        let [al, ah] = interval(a, n);
        let [bl, bh] = interval(b, n);
        (bl - ah).max(al - bh)
    };
    let mut best = gap([1., 0.]).max(gap([0., 1.]));
    if best > EPS {
        return Some(best);
    }
    // Convex polygon separating axes are perpendicular to hull edges.
    // Enumerating all pairs includes every possible hull edge without an
    // additional floating-point convex-hull reconstruction or sampling.
    for r in [a, b] {
        for i in 0..r.points.len() {
            for j in i + 1..r.points.len() {
                let d = sub(r.points[j].p, r.points[i].p);
                let len = norm(d);
                if len.is_finite() && len > EPS {
                    best = best.max(gap([-d[1] / len, d[0] / len]));
                    if best > EPS {
                        return Some(best);
                    }
                }
            }
        }
    }
    best.is_finite().then_some(best)
}

/// Each pair must separate strictly except for exactly their common
/// original vertex or intended ear diagonal. A failed conservative proof
/// does not establish actual intersection, and returns no partial fill.
pub(super) fn certify(regions: &[HullRegion]) -> Result<Option<f64>, HullFailure> {
    let mut minimum = f64::INFINITY;
    for (i, a) in regions.iter().enumerate() {
        for (j, b) in regions.iter().enumerate().skip(i + 1) {
            let shared: Vec<_> = a
                .vertices
                .iter()
                .copied()
                .filter(|v| b.vertices.contains(v))
                .collect();
            let margin = match shared.as_slice() {
                [] => disjoint(a, b),
                &[v] => shared_vertex(a, b, v),
                &[v, w] => shared_edge(a, b, [v, w]),
                _ => None,
            };
            if !margin.is_some_and(|v| v > EPS) {
                return Err(HullFailure {
                    first: i,
                    second: j,
                    shared_vertices: shared.len(),
                    best_margin: margin,
                });
            }
            minimum = minimum.min(margin.unwrap());
        }
    }
    Ok(minimum.is_finite().then_some(minimum))
}

#[cfg(test)]
mod tests {
    use super::*;
    fn region(ids: [usize; 3], p: [Uv; 3], extra: &[Uv]) -> HullRegion {
        let mut points: Vec<_> = ids
            .into_iter()
            .zip(p)
            .map(|(i, p)| HullPoint { p, vertex: Some(i) })
            .collect();
        points.extend(extra.iter().copied().map(|p| HullPoint { p, vertex: None }));
        HullRegion {
            vertices: ids,
            points,
        }
    }
    #[test]
    fn shared_diagonal_accepts_outside_bow_only_on_own_side() {
        let a = region([0, 1, 2], [[0., 0.], [2., 0.], [1., 2.]], &[[0.6, 2.5]]);
        let b = region([1, 0, 3], [[2., 0.], [0., 0.], [1., -2.]], &[[1.3, -2.5]]);
        assert!(certify(&[a, b]).ok().flatten().is_some_and(|m| m > EPS));
        let a = region([0, 1, 2], [[0., 0.], [2., 0.], [1., 2.]], &[[1., -0.2]]);
        let b = region([1, 0, 3], [[2., 0.], [0., 0.], [1., -2.]], &[]);
        assert!(matches!(
            certify(&[a, b]),
            Err(HullFailure {
                shared_vertices: 2,
                ..
            })
        ));
    }
    #[test]
    fn vertex_contact_requires_strict_semicircle_not_collinear_overlap() {
        let a = region([0, 1, 2], [[0., 0.], [2., 1.], [1., 2.]], &[[2., 2.]]);
        let b = region([0, 3, 4], [[0., 0.], [-2., 1.], [-1., -2.]], &[[-2., -2.]]);
        assert!(certify(&[a, b]).ok().flatten().is_some_and(|m| m > EPS));
        let a = region([0, 1, 2], [[0., 0.], [2., 1.], [1., 2.]], &[]);
        let b = region([0, 3, 4], [[0., 0.], [4., 2.], [-1., -2.]], &[]);
        assert!(matches!(
            certify(&[a, b]),
            Err(HullFailure {
                shared_vertices: 1,
                ..
            })
        ));
    }
    #[test]
    fn disjoint_nonincident_hulls_use_diagonal_sat_and_reject_touch() {
        let a = region([0, 1, 2], [[0., 0.], [2., 0.], [0., 2.]], &[]);
        let b = region([3, 4, 5], [[1.5, 1.5], [3., 1.5], [1.5, 3.]], &[]);
        assert!(certify(&[a, b]).ok().flatten().is_some_and(|m| m > EPS));
        let a = region([0, 1, 2], [[0., 0.], [2., 0.], [0., 2.]], &[]);
        let b = region([3, 4, 5], [[1., 1.], [3., 1.], [1., 3.]], &[]);
        assert!(matches!(
            certify(&[a, b]),
            Err(HullFailure {
                shared_vertices: 0,
                ..
            })
        ));
    }
}
