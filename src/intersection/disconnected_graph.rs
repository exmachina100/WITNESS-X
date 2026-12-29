//! Bounded disconnected surface intersection discovery on exact shared XY
//! polynomial graph charts. A univariate quadratic height-difference
//! identity reduces the admitted geometry to two strict monotone root
//! brackets. No sampling-based component count or general topology claim.
use super::{dot, validate_paired_pcurves, PairedPcurveSegment, PcurveError};
use crate::{
    cross, norm,
    nurbs::{Axis, Surface},
    trim::UvCurve,
    Error, Point,
};

#[derive(Clone, Debug, PartialEq)]
pub struct DisconnectedGraphBranch {
    /// Disjoint normalized U interval with robust opposite signs on its endpoints.
    pub normalized_u_bracket: [f64; 2],
    pub normalized_u: f64,
    pub min_height_derivative_mm: f64,
    /// Conservative lower angle bound from the entire graph gradient hull.
    pub min_crossing_angle_deg: f64,
    pub independent_min_crossing_angle_deg: f64,
    pub paired: PairedPcurveSegment,
}
#[derive(Clone, Debug, PartialEq)]
pub struct DisconnectedGraphIntersection {
    pub height_difference_bernstein_mm: [f64; 3],
    pub critical_normalized_u: f64,
    pub critical_height_mm: f64,
    pub branches: [DisconnectedGraphBranch; 2],
}
#[derive(Clone, Debug, PartialEq)]
pub enum DisconnectedGraphError {
    InvalidInput,
    UnsupportedProfile {
        feature: &'static str,
        residual: f64,
    },
    UnresolvedQuadratic {
        endpoint_heights_mm: [f64; 2],
        critical_normalized_u: f64,
        critical_height_mm: f64,
    },
    RootBracket {
        interval: [f64; 2],
        endpoint_heights_mm: [f64; 2],
    },
    Tangential {
        branch: usize,
        min_crossing_angle_deg: f64,
        target_deg: f64,
    },
    Paired(PcurveError),
    Geometry(Error),
}
impl From<Error> for DisconnectedGraphError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl From<PcurveError> for DisconnectedGraphError {
    fn from(e: PcurveError) -> Self {
        Self::Paired(e)
    }
}
fn profile(feature: &'static str, residual: f64) -> DisconnectedGraphError {
    DisconnectedGraphError::UnsupportedProfile { feature, residual }
}
fn evaluate(c: [f64; 3], t: f64) -> f64 {
    let a = (1. - t) * c[0] + t * c[1];
    let b = (1. - t) * c[1] + t * c[2];
    (1. - t) * a + t * b
}
fn derivative(c: [f64; 3], t: f64) -> f64 {
    (1. - t) * 2. * (c[1] - c[0]) + t * 2. * (c[2] - c[1])
}
fn robust_opposite(a: f64, b: f64, margin: f64) -> bool {
    a.is_finite()
        && b.is_finite()
        && a.abs() > margin
        && b.abs() > margin
        && a.is_sign_positive() != b.is_sign_positive()
}
fn bracket_root(
    c: [f64; 3],
    interval: [f64; 2],
    margin: f64,
) -> Result<[f64; 2], DisconnectedGraphError> {
    let [mut lo, mut hi] = interval;
    let mut fl = evaluate(c, lo);
    let fh = evaluate(c, hi);
    let fail = || DisconnectedGraphError::RootBracket {
        interval,
        endpoint_heights_mm: [evaluate(c, interval[0]), evaluate(c, interval[1])],
    };
    if !robust_opposite(fl, fh, margin) {
        return Err(fail());
    }
    for _ in 0..80 {
        if hi - lo <= 2e-12 {
            return Ok([lo, hi]);
        }
        let mid = lo + 0.5 * (hi - lo);
        let fm = evaluate(c, mid);
        if fm.abs() <= margin {
            // A numerically tiny midpoint is not accepted as a root on its
            // own. Obtain new robust opposite signs in the same monotone
            // interval, with width scaled to the derivative bound.
            let slope = derivative(c, mid).abs();
            if !slope.is_finite() || slope <= margin {
                return Err(fail());
            }
            let half = (4. * margin / slope).max(1e-12);
            let a = (mid - half).max(lo);
            let b = (mid + half).min(hi);
            if robust_opposite(evaluate(c, a), evaluate(c, b), margin) && b - a <= 1e-8 {
                return Ok([a, b]);
            }
            return Err(fail());
        }
        if fm.is_sign_positive() == fl.is_sign_positive() {
            lo = mid;
            fl = fm;
        } else {
            hi = mid;
        }
    }
    Err(fail())
}
fn frac([a, b]: [f64; 2], t: f64) -> f64 {
    if t == 0. {
        a
    } else if t == 1. {
        b
    } else {
        a + (b - a) * t
    }
}
fn line(s: &Surface, t: f64) -> Result<UvCurve, Error> {
    let u = frac(s.axes().0.domain(), t);
    let [a, b] = s.axes().1.domain();
    UvCurve::new(
        Axis::new(1, vec![0., 0., 1., 1.])?,
        vec![[u, a], [u, b]],
        vec![1.; 2],
    )
}
fn normal(s: &Surface, uv: [f64; 2]) -> Result<Point, Error> {
    let j = s.jet_ordered(uv[0], uv[1], 1)?;
    let n = cross(j[1][0], j[0][1]);
    let len = norm(n);
    if !len.is_finite() || len <= 0. {
        return Err(Error::Singular);
    }
    Ok(n.map(|x| x / len))
}
fn norm_upper(s: &Surface, lu: f64, lv: f64) -> f64 {
    let nu = s.axes().0.pole_count();
    let nv = s.axes().1.pole_count();
    let mut u = 0.0_f64;
    let mut v = 0.0_f64;
    for j in 0..nv {
        for i in 0..nu {
            let h = s.poles()[j * nu + i][2];
            if i + 1 < nu {
                u = u.max((s.poles()[j * nu + i + 1][2] - h).abs() * (nu - 1) as f64 / lu);
            }
            if j + 1 < nv {
                v = v.max((s.poles()[(j + 1) * nu + i][2] - h).abs() * (nv - 1) as f64 / lv);
            }
        }
    }
    (1. + u * u + v * v).sqrt().next_up()
}
/// Discover and independently certify two disconnected open transverse
/// components in a deliberately bounded graph class: two positive-orientation
/// polynomial single-span XY graph charts, common XY coefficient net, same
/// degree (U=2; V=1..6), and an exactly V-independent quadratic Z difference.
/// Native parameter domains may differ. Outside this exact coefficient
/// profile, or at tangency/ambiguous signs, refuse; not a global intersection
/// completeness promise for arbitrary NURBS surfaces.
pub fn discover_disconnected_quadratic_graph_branches(
    a: &Surface,
    b: &Surface,
    tolerance_mm: f64,
    min_angle_deg: f64,
) -> Result<DisconnectedGraphIntersection, DisconnectedGraphError> {
    if !(0. < tolerance_mm && tolerance_mm <= 0.01) || !(0.001..=90.).contains(&min_angle_deg) {
        return Err(DisconnectedGraphError::InvalidInput);
    }
    let nv = a.axes().1.pole_count();
    for s in [a, b] {
        let u = s.axes().0;
        let v = s.axes().1;
        if u.degree() != 2
            || u.pole_count() != 3
            || !(1..=6).contains(&v.degree())
            || v.pole_count() != v.degree() + 1
            || v.pole_count() != nv
            || s.weights().iter().any(|&w| w != 1.)
        {
            return Err(profile(
                "single-span shared polynomial quadratic graph",
                u.degree() as f64,
            ));
        }
    }
    let x0 = a.poles()[0][0];
    let y0 = a.poles()[0][1];
    let lu = a.poles()[2][0] - x0;
    let lv = a.poles()[(nv - 1) * 3][1] - y0;
    if !lu.is_finite() || !lv.is_finite() || lu <= 1e-8 || lv <= 1e-8 {
        return Err(profile(
            "positive nondegenerate graph projection extent",
            lu.min(lv),
        ));
    }
    let mut projection_gap = 0.0_f64;
    for s in [a, b] {
        for j in 0..nv {
            for i in 0..3 {
                let p = s.poles()[j * 3 + i];
                let x = x0 + lu * (i as f64 / 2.);
                let y = y0 + lv * (j as f64 / (nv - 1) as f64);
                projection_gap = projection_gap.max((p[0] - x).abs()).max((p[1] - y).abs());
            }
        }
    }
    if projection_gap != 0. {
        return Err(profile(
            "exact common affine XY Bernstein net",
            projection_gap,
        ));
    }
    let c: [f64; 3] = std::array::from_fn(|i| b.poles()[i][2] - a.poles()[i][2]);
    if c.iter().any(|x| !x.is_finite()) {
        return Err(profile("finite quadratic height difference", f64::MAX));
    }
    let mut variation = 0.0_f64;
    for j in 0..nv {
        for (i, &h) in c.iter().enumerate() {
            variation =
                variation.max((b.poles()[j * 3 + i][2] - a.poles()[j * 3 + i][2] - h).abs());
        }
    }
    if variation != 0. {
        return Err(profile("exact V-independent height difference", variation));
    }
    let scale = a
        .poles()
        .iter()
        .chain(b.poles())
        .map(|p| p[2].abs())
        .chain(c.iter().map(|x| x.abs()))
        .fold(1., f64::max);
    let margin = 128. * f64::EPSILON * scale;
    let d0 = derivative(c, 0.);
    let d1 = derivative(c, 1.);
    if !robust_opposite(d0, d1, margin) {
        return Err(profile(
            "quadratic derivative lacks strict opposite endpoint signs",
            d0.abs().min(d1.abs()),
        ));
    }
    let critical = d0 / (d0 - d1);
    let height = evaluate(c, critical);
    if !(0. < critical && critical < 1.)
        || !robust_opposite(c[0], height, margin)
        || !robust_opposite(height, c[2], margin)
    {
        return Err(DisconnectedGraphError::UnresolvedQuadratic {
            endpoint_heights_mm: [c[0], c[2]],
            critical_normalized_u: critical,
            critical_height_mm: height,
        });
    }
    let intervals = [
        bracket_root(c, [0., critical], margin)?,
        bracket_root(c, [critical, 1.], margin)?,
    ];
    if intervals[0][1] >= intervals[1][0] {
        return Err(profile(
            "disjoint transverse root brackets",
            intervals[1][0] - intervals[0][1],
        ));
    }
    let norms = (norm_upper(a, lu, lv) * norm_upper(b, lu, lv)).next_up();
    let mut branches = Vec::new();
    for (index, bracket) in intervals.into_iter().enumerate() {
        let lower = (derivative(c, bracket[0])
            .abs()
            .min(derivative(c, bracket[1]).abs())
            - margin * 4.)
            .max(0.);
        let angle = (lower / (lu * norms)).clamp(0., 1.).asin().to_degrees();
        if !angle.is_finite() || angle < min_angle_deg {
            return Err(DisconnectedGraphError::Tangential {
                branch: index,
                min_crossing_angle_deg: angle,
                target_deg: min_angle_deg,
            });
        }
        let t = bracket[0] + 0.5 * (bracket[1] - bracket[0]);
        let ca = line(a, t)?;
        let cb = line(b, t)?;
        let evidence = validate_paired_pcurves(a, b, &ca, &cb, tolerance_mm)?;
        let mut measured = 90.0_f64;
        for station in 0..=64 {
            let f = station as f64 / 64.;
            let x = normal(a, ca.jet(f)?[0])?;
            let y = normal(b, cb.jet(f)?[0])?;
            let angle = norm(cross(x, y)).atan2(dot(x, y).abs()).to_degrees();
            measured = measured.min(angle);
        }
        if !measured.is_finite() || measured < min_angle_deg || measured + 1e-8 < angle {
            return Err(DisconnectedGraphError::Tangential {
                branch: index,
                min_crossing_angle_deg: measured,
                target_deg: min_angle_deg.max(angle),
            });
        }
        branches.push(DisconnectedGraphBranch {
            normalized_u_bracket: bracket,
            normalized_u: t,
            min_height_derivative_mm: lower,
            min_crossing_angle_deg: angle,
            independent_min_crossing_angle_deg: measured,
            paired: PairedPcurveSegment {
                a: ca,
                b: cb,
                evidence,
            },
        });
    }
    let branches = branches
        .try_into()
        .map_err(|_| DisconnectedGraphError::InvalidInput)?;
    Ok(DisconnectedGraphIntersection {
        height_difference_bernstein_mm: c,
        critical_normalized_u: critical,
        critical_height_mm: height,
        branches,
    })
}
