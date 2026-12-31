//! Complete axis-aligned plane sections of exact native affine rectangles
//! and single-cell positive rational quadratic axial extrusions. The
//! original supports, UV charts and physical tolerance are unchanged.
//! Unsupported or ambiguous/tangent cases leave discovery unchanged.
use crate::{
    intersection::{validate_paired_pcurves, PairedPcurveSegment},
    nurbs::{Axis, Surface},
    trim::UvCurve,
    Point,
};
type Uv = [f64; 2];
mod interval;
mod oblique;
#[derive(Clone, Copy)]
struct Plane {
    const_axis: usize,
    constant: f64,
    world: [usize; 2],
    start: [f64; 2],
    end: [f64; 2],
    uv: [[f64; 2]; 2],
}
fn changed(a: Point, b: Point) -> Option<usize> {
    let axes = (0..3).filter(|&k| a[k] != b[k]).collect::<Vec<_>>();
    if axes.len() == 1 {
        Some(axes[0])
    } else {
        None
    }
}
fn plane(s: &Surface) -> Option<Plane> {
    let p = s.poles();
    if s.axes().0.degree() != 1
        || s.axes().1.degree() != 1
        || p.len() != 4
        || s.weights() != [1.; 4]
    {
        return None;
    }
    let a = changed(p[0], p[1])?;
    let b = changed(p[0], p[2])?;
    if a == b {
        return None;
    }
    let c = 3 - a - b;
    if p[3][a] != p[1][a] || p[3][b] != p[2][b] || p[3][c] != p[0][c] {
        return None;
    }
    Some(Plane {
        const_axis: c,
        constant: p[0][c],
        world: [a, b],
        start: [p[0][a], p[0][b]],
        end: [p[1][a], p[2][b]],
        uv: [s.axes().0.domain(), s.axes().1.domain()],
    })
}
impl Plane {
    fn interval(self, k: usize) -> Option<[f64; 2]> {
        let i = self.world.iter().position(|&x| x == k)?;
        Some([
            self.start[i].min(self.end[i]),
            self.start[i].max(self.end[i]),
        ])
    }
    fn project(self, p: Point) -> Uv {
        std::array::from_fn(|i| {
            let [lo, hi] = self.uv[i];
            lo + (p[self.world[i]] - self.start[i]) / (self.end[i] - self.start[i]) * (hi - lo)
        })
    }
    fn map(self, p: Point) -> Option<Uv> {
        let mut q = [0.; 2];
        for i in 0..2 {
            let x = p[self.world[i]];
            let [lo, hi] = self.uv[i];
            q[i] = if x == self.start[i] {
                lo
            } else if x == self.end[i] {
                hi
            } else {
                let ratio = (x - self.start[i]) / (self.end[i] - self.start[i]);
                if !(0. ..=1.).contains(&ratio) {
                    return None;
                }
                lo + ratio * (hi - lo)
            };
            if !q[i].is_finite() || q[i] < lo || q[i] > hi {
                return None;
            }
        }
        Some(q)
    }
}
fn curve(p: Vec<Uv>, w: Vec<f64>) -> Option<UvCurve> {
    let d = p.len() - 1;
    UvCurve::new(
        Axis::new(d, [vec![0.; d + 1], vec![1.; d + 1]].concat()).ok()?,
        p,
        w,
    )
    .ok()
}
fn line(a: Uv, b: Uv) -> Option<UvCurve> {
    curve(vec![a, b], vec![1.; 2])
}
fn segment(
    a: &Surface,
    b: &Surface,
    ca: UvCurve,
    cb: UvCurve,
    tol: f64,
) -> Option<PairedPcurveSegment> {
    let evidence = validate_paired_pcurves(a, b, &ca, &cb, tol)
        .ok()
        .or_else(|| interval::bound(a, b, &ca, &cb, tol))?;
    Some(PairedPcurveSegment {
        a: ca,
        b: cb,
        evidence,
    })
}
fn planes(
    a: &Surface,
    b: &Surface,
    pa: Plane,
    pb: Plane,
    tol: f64,
    separation: f64,
) -> Option<Vec<PairedPcurveSegment>> {
    if pa.const_axis == pb.const_axis {
        return None;
    } // Coincident or strictly parallel plane handled as before.
    let i = 3 - pa.const_axis - pb.const_axis;
    let ai = pa.interval(pb.const_axis)?;
    let bi = pb.interval(pa.const_axis)?;
    if !(ai[0]..=ai[1]).contains(&pb.constant) || !(bi[0]..=bi[1]).contains(&pa.constant) {
        return if (ai[0] - pb.constant)
            .max(pb.constant - ai[1])
            .max(bi[0] - pa.constant)
            .max(pa.constant - bi[1])
            > separation
        {
            Some(vec![])
        } else {
            None
        };
    }
    let aa = pa.interval(i)?;
    let bb = pb.interval(i)?;
    let lo = aa[0].max(bb[0]);
    let hi = aa[1].min(bb[1]);
    if lo > hi {
        return if lo - hi > separation {
            Some(vec![])
        } else {
            None
        };
    }
    if lo == hi {
        return None;
    } // Point contact needs generic contact policy.
    let point = |q: f64| {
        let mut p = [0.; 3];
        p[pa.const_axis] = pa.constant;
        p[pb.const_axis] = pb.constant;
        p[i] = q;
        p
    };
    let (p, q) = (point(lo), point(hi));
    let ca = line(pa.map(p)?, pa.map(q)?)?;
    let cb = line(pb.map(p)?, pb.map(q)?)?;
    Some(vec![segment(a, b, ca, cb, tol)?])
}
/// Exact original tensor extrusion: U single quadratic Bezier, V single
/// linear Bezier with row-constant axial coordinate and equal row weights,
/// all other coordinates equal across V.
fn extrusion(s: &Surface) -> Option<usize> {
    let (u, v) = s.axes();
    if u.degree() != 2 || u.pole_count() != 3 || v.degree() != 1 || v.pole_count() != 2 {
        return None;
    }
    let p = s.poles();
    let w = s.weights();
    let k = changed(p[0], p[3])?;
    if (0..3).any(|i| {
        w[i] != w[i + 3]
            || p[i][k] != p[0][k]
            || p[i + 3][k] != p[3][k]
            || (0..3).any(|j| j != k && p[i][j] != p[i + 3][j])
    }) {
        return None;
    }
    let regular_interior = (0..3).filter(|&j| j != k).any(|j| {
        let x = [p[0][j], p[1][j], p[2][j]];
        x[0] != x[2] && ((x[0] <= x[1] && x[1] <= x[2]) || (x[0] >= x[1] && x[1] >= x[2]))
    });
    if !regular_interior || p[0] == p[1] || p[1] == p[2] {
        return None;
    }
    Some(k)
}
fn fraction(x: f64, a: f64, b: f64, [lo, hi]: [f64; 2]) -> Option<f64> {
    if x == a {
        return Some(lo);
    }
    if x == b {
        return Some(hi);
    }
    let q = (x - a) / (b - a);
    if !(0. < q && q < 1.) {
        return None;
    }
    Some(lo + q * (hi - lo))
}
/// A monotone positive rational Bezier coordinate has a unique root
/// in the interior of its endpoint range. The comparison of all stored
/// controls is exact. Bisection is only the numerical location of that
/// root; the complete section still needs the original whole-lift bound.
fn root(s: &Surface, k: usize, target: f64, endpoint: bool) -> Option<Option<f64>> {
    let p = s.poles();
    let x = [p[0][k], p[1][k], p[2][k]];
    let inc = x[0] < x[2];
    if x[0] == x[2]
        || if inc {
            x[0] > x[1] || x[1] > x[2]
        } else {
            x[0] < x[1] || x[1] < x[2]
        }
    {
        return None;
    }
    if target < x[0].min(x[2]) || target > x[0].max(x[2]) {
        return Some(None);
    }
    let [a, b] = s.axes().0.domain();
    if target == x[0] {
        return (endpoint || x[0] != x[1]).then_some(Some(a));
    }
    if target == x[2] {
        return (endpoint || x[1] != x[2]).then_some(Some(b));
    }
    let v = s.axes().1.domain()[0];
    let mut lo = a;
    let mut hi = b;
    let mut best = (a, f64::INFINITY);
    for _ in 0..64 {
        let q = lo + (hi - lo) * 0.5;
        let x = s.jet_ordered(q, v, 0).ok()?[0][0][k];
        let err = (x - target).abs();
        if err < best.1 {
            best = (q, err);
        }
        if x == target || q == lo || q == hi {
            break;
        }
        if (x < target) == inc {
            lo = q;
        } else {
            hi = q;
        }
    }
    Some(Some(best.0))
}
fn section(
    plane_s: &Surface,
    curved: &Surface,
    p: Plane,
    axial: usize,
    tol: f64,
    separation: f64,
) -> Option<Vec<PairedPcurveSegment>> {
    let (u, v) = (curved.axes().0.domain(), curved.axes().1.domain());
    let poles = curved.poles();
    let k = p.const_axis;
    if k == axial {
        let a = poles[0][k];
        let b = poles[3][k];
        if p.constant < a.min(b) || p.constant > a.max(b) {
            return if (a.min(b) - p.constant).max(p.constant - a.max(b)) > separation {
                Some(vec![])
            } else {
                None
            };
        }
        let t = fraction(p.constant, a, b, v)?;
        // Clip the original one-cell profile against the two original
        // plane rectangle axes. Every coordinate requiring clipping is
        // verified monotone; its boundary root is unique, not sampled.
        let mut range = u;
        for j in p.world {
            let [lo, hi] = p.interval(j)?;
            let values = [poles[0][j], poles[1][j], poles[2][j]];
            let min = values.into_iter().fold(f64::INFINITY, f64::min);
            let max = values.into_iter().fold(f64::NEG_INFINITY, f64::max);
            if min >= lo && max <= hi {
                continue;
            }
            if max < lo || min > hi {
                return if (lo - max).max(min - hi) > separation {
                    Some(vec![])
                } else {
                    None
                };
            }
            let inc = values[0] < values[2];
            if (inc && (values[0] > values[1] || values[1] > values[2]))
                || (!inc && (values[0] < values[1] || values[1] < values[2]))
                || values[0] == values[2]
            {
                return None;
            }
            if min < lo {
                let q = root(curved, j, lo, true)??;
                if inc {
                    range[0] = range[0].max(q);
                } else {
                    range[1] = range[1].min(q);
                }
            }
            if max > hi {
                let q = root(curved, j, hi, true)??;
                if inc {
                    range[1] = range[1].min(q);
                } else {
                    range[0] = range[0].max(q);
                }
            }
        }
        if range[0] >= range[1] {
            return None;
        }
        let points = poles[..3].iter().map(|q| p.project(*q)).collect();
        let mut ca = curve(points, curved.weights()[..3].to_vec())?;
        let to_unit = |q: f64| (q - u[0]) / (u[1] - u[0]);
        if range[0] > u[0] {
            ca = ca.split_bezier(to_unit(range[0])).ok()?.1;
        }
        if range[1] < u[1] {
            ca = ca.split_bezier(to_unit(range[1])).ok()?.0;
        }
        // De Casteljau and root evaluation can round a boundary pole
        // outside the target rectangle by a last bit. Correct only the
        // new pcurve and require a final actual whole-lift certificate.
        let mut points = ca.poles().to_vec();
        for q in &mut points {
            for i in 0..2 {
                let [lo, hi] = p.uv[i];
                let x = q[i].clamp(lo, hi);
                if (q[i] - x).abs() * (p.end[i] - p.start[i]).abs() / (hi - lo) > tol * 0.01 {
                    return None;
                }
                q[i] = x;
            }
        }
        ca = UvCurve::new(ca.axis().clone(), points, ca.weights().to_vec()).ok()?;
        let cb = line([range[0], t], [range[1], t])?;
        return Some(vec![segment(plane_s, curved, ca, cb, tol)?]);
    }
    let Some(t) = root(curved, k, p.constant, false)? else {
        let a = poles[0][k];
        let b = poles[2][k];
        return if (a.min(b) - p.constant).max(p.constant - a.max(b)) > separation {
            Some(vec![])
        } else {
            None
        };
    };
    let mut q = curved.jet_ordered(t, v[0], 1).ok()?[0][0];
    // Verify the original root numerically at the unchanged world
    // tolerance; no snapping of the original UV or source.
    if (q[k] - p.constant).abs() > tol {
        return None;
    }
    q[k] = p.constant;
    let mut r = q;
    r[axial] = poles[3][axial];
    q[axial] = poles[0][axial];
    // Intersect the original affine extrusion axial domain with the
    // original plane support axial domain (no extrapolation).
    let span = p.interval(axial)?;
    let lo = q[axial].min(r[axial]).max(span[0]);
    let hi = q[axial].max(r[axial]).min(span[1]);
    if lo > hi {
        return if lo - hi > separation {
            Some(vec![])
        } else {
            None
        };
    }
    if lo == hi {
        return None;
    }
    let a = fraction(lo, q[axial], r[axial], v)?;
    let b = fraction(hi, q[axial], r[axial], v)?;
    q[axial] = lo;
    r[axial] = hi;
    // A root may be outside the second plane coordinate. Leave this
    // uncertain at rounding level to the generic solver.
    let ca = line(p.map(q)?, p.map(r)?)?;
    let cb = line([t, a], [t, b])?;
    Some(vec![segment(plane_s, curved, ca, cb, tol)?])
}
/// Some contains all complete regular branches on the original support
/// rectangles. The existing one-segment analytic lanes remain one branch
/// per segment; a root-free source graph may need multiple certified
/// degree-2/3 spans, kept together as a single original branch.
/// None leaves the existing solver responsible for the pair.
pub(super) fn complete(
    a: &Surface,
    b: &Surface,
    tol: f64,
    separation: f64,
) -> Option<Vec<Vec<PairedPcurveSegment>>> {
    let singletons = |v: Vec<PairedPcurveSegment>| v.into_iter().map(|s| vec![s]).collect();
    let one_plane = |flat: &Surface, ruled: &Surface, p: Plane| {
        extrusion(ruled)
            .and_then(|k| section(flat, ruled, p, k, tol, separation))
            .or_else(|| oblique::complete(flat, ruled, p, tol))
            .or_else(|| oblique::clipped(flat, ruled, p, tol))
            .map(singletons)
            .or_else(|| oblique::root_free(flat, ruled, p, tol).map(|v| vec![v]))
    };
    match (plane(a), plane(b)) {
        (Some(pa), Some(pb)) => planes(a, b, pa, pb, tol, separation).map(singletons),
        (Some(pa), None) => one_plane(a, b, pa),
        (None, Some(pb)) => one_plane(b, a, pb).map(|v| {
            v.into_iter()
                .map(|branch| {
                    branch
                        .into_iter()
                        .map(|s| PairedPcurveSegment {
                            a: s.b,
                            b: s.a,
                            evidence: s.evidence,
                        })
                        .collect()
                })
                .collect()
        }),
        _ => None,
    }
}
