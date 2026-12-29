//! Bounded two-sided native bridges; independent G1 seam evidence.
use super::*;
use crate::{
    differential::{compare_ordered, NormalAlignment},
    network::Edge,
};

#[derive(Clone, Debug, PartialEq)]
pub struct G1Bridge {
    pub patch: BoundaryPatch,
    pub max_position_gap_mm: f64,
    pub max_normal_angle_deg: f64,
    pub stations_per_edge: usize,
}

fn guarded(surface: Surface, normal: Point) -> Result<BoundaryPatch, Error> {
    let q = certify_rational_surface_normal(&surface, normal)?;
    Ok(BoundaryPatch {
        surface,
        projected_normal_lower_bound: q.lower_bound,
    })
}

/// Two opposite boundary curves, exact rational ruled interpolation
/// on aligned native spline bases. No neighboring face continuity is
/// implied by this standalone two-curve construction.
pub fn bridge_two_curves(
    a: &IsoCurve,
    b: &IsoCurve,
    reverse_b: bool,
    normal: Point,
) -> Result<BoundaryPatch, Error> {
    guarded(ruled_surface(a, b, reverse_b)?, normal)
}

/// Higher-degree exact native boundary composition is admitted only by
/// the explicitly selected-trim bridge workflow, with the identical
/// coefficient-cone and aggregate pair budget used by trim matching.
/// No public general bridge normal guard or tolerance is relaxed.
pub fn bridge_two_curves_for_trim(
    a: &IsoCurve,
    b: &IsoCurve,
    reverse_b: bool,
    normal: Point,
) -> Result<BoundaryPatch, Error> {
    let surface = ruled_surface(a, b, reverse_b)?;
    let q = crate::differential::certify_composed_trim_normal(&surface, normal)?;
    Ok(BoundaryPatch {
        surface,
        projected_normal_lower_bound: q.lower_bound,
    })
}
/// Seed for two explicitly selected trimmed G1/G2 neighbors whose original
/// rational boundary denominator profiles need not be proportional.
///
/// With incompatible along-edge weights, ordinary degree elevation of a
/// ruled seed would retain a nonzero transverse denominator derivative,
/// preventing the existing fixed-weight native seam equations from matching
/// an original trim collar with stationary denominator. A degree-five
/// transverse seed repeats each boundary's own denominator at its nearest
/// three rows, so its first and second transverse denominator derivatives
/// are exactly zero at both ends. Boundary 3D curves remain unchanged.
/// The existing strict native trim normal certificate is mandatory. This
/// does not admit a source collar whose denominator jets themselves are
/// incompatible with the later native seam equations.
///
/// Returns whether the distinct denominator seed was actually needed.
/// Compatible denominators retain the original ruled construction exactly.
pub fn bridge_two_curves_for_trim_denominators(
    a: &IsoCurve,
    b: &IsoCurve,
    reverse_b: bool,
    normal: Point,
) -> Result<(BoundaryPatch, bool), Error> {
    let (left, right) = super::layout::align(a, false, b, reverse_b)?;
    let ratio = left.weights()[0] / right.weights()[0];
    // Same coefficient comparison envelope used by the native seam
    // denominator equations; only selects a seed, never accepts a seam.
    let proportional = left.weights().iter().zip(right.weights()).all(|(&x, &y)| {
        let y = ratio * y;
        (x - y).abs() <= 1e-12 * (x.abs() + y.abs()).max(1e-12)
    });
    if proportional {
        let patch = if a.axis().degree() > 6 || b.axis().degree() > 6 {
            bridge_two_curves_for_trim(a, b, reverse_b, normal)?
        } else {
            bridge_two_curves(a, b, reverse_b, normal)?
        };
        return Ok((patch, false));
    }
    let nu = left.axis().pole_count();
    let mut poles = Vec::with_capacity(6 * nu);
    let mut weights = Vec::with_capacity(6 * nu);
    for j in 0..6 {
        let t = j as f64 / 5.;
        for i in 0..nu {
            let a = left.poles()[i];
            let b = right.poles()[i];
            poles.push(match j {
                0 => a,
                5 => b,
                _ => std::array::from_fn(|k| a[k] * (1. - t) + b[k] * t),
            });
            weights.push(if j < 3 {
                left.weights()[i]
            } else {
                right.weights()[i]
            });
        }
    }
    let surface = Surface::new(
        left.axis().clone(),
        Axis::new(5, [vec![0.; 6], vec![1.; 6]].concat())?,
        poles,
        weights,
    )?;
    let q = crate::differential::certify_composed_trim_normal(&surface, normal)?;
    Ok((
        BoundaryPatch {
            surface,
            projected_normal_lower_bound: q.lower_bound,
        },
        true,
    ))
}

fn ruled_surface(a: &IsoCurve, b: &IsoCurve, reverse_b: bool) -> Result<Surface, Error> {
    let (a, b) = super::layout::align(a, false, b, reverse_b)?;
    let points = a.poles().iter().chain(b.poles()).copied().collect();
    let weights = a.weights().iter().chain(b.weights()).copied().collect();
    Surface::new(
        a.axis().clone(),
        Axis::new(1, vec![0., 0., 1., 1.])?,
        points,
        weights,
    )
}

struct EdgeFrame {
    axis: Axis,
    points: Vec<Point>,
    outward: Vec<Point>,
    weights: Vec<f64>,
}

/// Extract full native boundary control points and the exact outward
/// derivative coefficients for an admitted positive-weight rectangular
/// support. The adjacent cross-row weights must have a constant ratio
/// to boundary weights, making a shared rational along-edge basis.
fn frame(s: &Surface, edge: Edge, reverse: bool) -> Result<EdgeFrame, Error> {
    let (u, v) = s.axes();
    let (along, cross) = match edge {
        Edge::VMin | Edge::VMax => (u, v),
        _ => (v, u),
    };
    let degree = cross.degree();
    let count = cross.pole_count();
    let k = cross.knots();
    let at_min = matches!(edge, Edge::UMin | Edge::VMin);
    let span = if at_min {
        k[degree + 1] - k[degree]
    } else {
        k[count] - k[count - 1]
    };
    if !span.is_finite() || span <= 0. {
        return Err(Error::InvalidInput);
    }
    let boundary = if at_min { 0 } else { count - 1 };
    let inside = if at_min { 1 } else { count - 2 };
    let index = |a, c| match edge {
        Edge::VMin | Edge::VMax => c * u.pole_count() + a,
        _ => a * u.pole_count() + c,
    };
    let first = index(0, boundary);
    let adjacent = index(0, inside);
    let ratio = s.weights()[adjacent] / s.weights()[first];
    let factor = ratio * degree as f64 / span;
    if !factor.is_finite() || factor <= 0. {
        return Err(Error::InvalidInput);
    }
    let mut points = Vec::new();
    let mut outward = Vec::new();
    let mut weights = Vec::new();
    let n = along.pole_count();
    for i in 0..n {
        let a = if reverse { n - 1 - i } else { i };
        let b = index(a, boundary);
        let c = index(a, inside);
        if s.weights()[c] / s.weights()[b] != ratio {
            return Err(Error::ConstraintViolation);
        }
        let p = s.poles()[b];
        let d = sub(p, s.poles()[c]).map(|x| x * factor);
        if !d.iter().all(|x| x.is_finite()) {
            return Err(Error::InvalidInput);
        }
        points.push(p);
        outward.push(d);
        weights.push(s.weights()[b]);
    }
    let w0 = weights[0];
    for w in &mut weights {
        *w /= w0;
    }
    let [lo, hi] = along.domain();
    let mut knots: Vec<_> = along
        .knots()
        .iter()
        .map(|x| {
            if reverse {
                (hi - x) / (hi - lo)
            } else {
                (x - lo) / (hi - lo)
            }
        })
        .collect();
    if reverse {
        knots.reverse();
    }
    let axis = Axis::new(along.degree(), knots)?;
    Ok(EdgeFrame {
        axis,
        points,
        outward,
        weights,
    })
}

fn edge_uv(surface: &Surface, edge: Edge, f: f64) -> [f64; 2] {
    let (u, v) = surface.axes();
    let [a, b] = u.domain();
    let [c, d] = v.domain();
    let at = |lo, hi| {
        if f == 0. {
            lo
        } else if f == 1. {
            hi
        } else {
            lo + (hi - lo) * f
        }
    };
    match edge {
        Edge::UMin => [a, at(c, d)],
        Edge::UMax => [b, at(c, d)],
        Edge::VMin => [at(a, b), c],
        Edge::VMax => [at(a, b), d],
    }
}

/// Construct a cubic Hermite transverse bridge between two full
/// neighboring faces. Preserve both sources and their exact boundary
/// curves. Positive scales map native outward derivatives to the
/// bridge's normalized transverse parameter. Opposite along-edge bases
/// and normalized rational weight profiles must match exactly; a
/// nonconstant adjacent-row weight ratio is presently unsupported.
/// Independent world-space G1 seam residuals are sampled at 33 stations
/// per edge and checked with the native projected-normal guard.
pub fn bridge_g1(
    a: &Surface,
    edge_a: Edge,
    b: &Surface,
    edge_b: Edge,
    reverse_b: bool,
    tangent_scales: [f64; 2],
    normal_direction: Point,
) -> Result<G1Bridge, Error> {
    if !tangent_scales.iter().all(|x| x.is_finite() && *x > 0.) {
        return Err(Error::InvalidInput);
    }
    let fa = frame(a, edge_a, false)?;
    let fb = frame(b, edge_b, reverse_b)?;
    if fa.axis != fb.axis || fa.weights != fb.weights {
        return Err(Error::ConstraintViolation);
    }
    let mut points = fa.points.clone();
    let interior =
        |p: &Point, d: &Point, scale: f64| std::array::from_fn(|i| p[i] + d[i] * (scale / 3.));
    points.extend(
        fa.points
            .iter()
            .zip(&fa.outward)
            .map(|(p, d)| interior(p, d, tangent_scales[0])),
    );
    // The end derivative is into b, opposite b's outward derivative.
    points.extend(
        fb.points
            .iter()
            .zip(&fb.outward)
            .map(|(p, d)| interior(p, d, tangent_scales[1])),
    );
    points.extend(fb.points.iter().copied());
    let weights = (0..4).flat_map(|_| fa.weights.iter().copied()).collect();
    let surface = Surface::new(
        fa.axis,
        Axis::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.])?,
        points,
        weights,
    )?;
    let patch = guarded(surface, normal_direction)?;
    let mut gap = 0.0_f64;
    let mut angle = 0.0_f64;
    const STATIONS: usize = 33;
    for i in 0..STATIONS {
        let f = i as f64 / (STATIONS - 1) as f64;
        for (src, edge, t, side) in [
            (a, edge_a, f, 0.),
            (b, edge_b, if reverse_b { 1. - f } else { f }, 1.),
        ] {
            let uv = edge_uv(src, edge, t);
            let x = src.jet_ordered(uv[0], uv[1], 1)?;
            let y = patch.surface.jet_ordered(f, side, 1)?;
            let nx = crate::cross(x[1][0], x[0][1]);
            let ny = crate::cross(y[1][0], y[0][1]);
            let alignment = if dot(nx, ny) >= 0. {
                NormalAlignment::Same
            } else {
                NormalAlignment::Opposite
            };
            let report = compare_ordered(&x, &y, alignment, 1)?;
            let q = report.normal_angle_deg.ok_or(Error::ConstraintViolation)?;
            if report.position_gap_mm > 1e-8 || q > 0.1 {
                return Err(Error::ConstraintViolation);
            }
            gap = gap.max(report.position_gap_mm);
            angle = angle.max(q);
        }
    }
    Ok(G1Bridge {
        patch,
        max_position_gap_mm: gap,
        max_normal_angle_deg: angle,
        stations_per_edge: STATIONS,
    })
}

#[derive(Clone, Debug, PartialEq)]
pub struct G2Bridge {
    pub patch: BoundaryPatch,
    pub max_position_gap_mm: f64,
    pub max_normal_angle_deg: f64,
    pub max_shape_operator_gap: f64,
    pub stations_per_edge: usize,
}

/// Exact second transverse derivative coefficients for a tensor surface
/// with the same rational weight row in every cross-axis control row.
/// Unsupported weight variation is rejected, not approximated.
fn second_frame(s: &Surface, edge: Edge, reverse: bool) -> Result<Vec<Point>, Error> {
    let (u, v) = s.axes();
    let (along, cross) = match edge {
        Edge::VMin | Edge::VMax => (u, v),
        _ => (v, u),
    };
    let at_min = matches!(edge, Edge::UMin | Edge::VMin);
    let domain = cross.domain();
    let basis = cross.basis_derivatives(if at_min { domain[0] } else { domain[1] }, 2)?;
    let n = along.pole_count();
    let index = |a, c| match edge {
        Edge::VMin | Edge::VMax => c * u.pole_count() + a,
        _ => a * u.pole_count() + c,
    };
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let a = if reverse { n - 1 - i } else { i };
        let w = s.weights()[index(a, 0)];
        let mut q = [0.; 3];
        for (j, b) in basis.iter().enumerate() {
            let k = index(a, j);
            if s.weights()[k] != w {
                return Err(Error::ConstraintViolation);
            }
            for (f, p) in q.iter_mut().zip(s.poles()[k]) {
                *f += b[2] * p;
            }
        }
        if !q.iter().all(|x| x.is_finite()) {
            return Err(Error::InvalidInput);
        }
        out.push(q);
    }
    Ok(out)
}

/// Two-sided quintic Hermite bridge matching native first and second
/// transverse derivatives under positive affine parameter scale. In
/// addition to the G1 admission, each source must have invariant
/// cross-axis weight rows. Reports independently sampled G2 shape-
/// operator mismatch, not general curved/trimmed-edge certification.
pub fn bridge_g2(
    a: &Surface,
    edge_a: Edge,
    b: &Surface,
    edge_b: Edge,
    reverse_b: bool,
    tangent_scales: [f64; 2],
    normal_direction: Point,
) -> Result<G2Bridge, Error> {
    if !tangent_scales.iter().all(|x| x.is_finite() && *x > 0.) {
        return Err(Error::InvalidInput);
    }
    let fa = frame(a, edge_a, false)?;
    let fb = frame(b, edge_b, reverse_b)?;
    if fa.axis != fb.axis || fa.weights != fb.weights {
        return Err(Error::ConstraintViolation);
    }
    let da = second_frame(a, edge_a, false)?;
    let db = second_frame(b, edge_b, reverse_b)?;
    let row = |p: &Point, d: &Point, scale: f64| -> Point {
        std::array::from_fn(|i| p[i] + d[i] * (scale / 5.))
    };
    let second = |p: &Point, d: &Point, q: &Point, scale: f64| -> Point {
        std::array::from_fn(|i| p[i] + d[i] * (2. * scale / 5.) + q[i] * (scale * scale / 20.))
    };
    let mut poles = fa.points.clone();
    poles.extend(
        fa.points
            .iter()
            .zip(&fa.outward)
            .map(|(p, d)| row(p, d, tangent_scales[0])),
    );
    poles.extend(
        fa.points
            .iter()
            .zip(&fa.outward)
            .zip(&da)
            .map(|((p, d), q)| second(p, d, q, tangent_scales[0])),
    );
    poles.extend(
        fb.points
            .iter()
            .zip(&fb.outward)
            .zip(&db)
            .map(|((p, d), q)| second(p, d, q, tangent_scales[1])),
    );
    poles.extend(
        fb.points
            .iter()
            .zip(&fb.outward)
            .map(|(p, d)| row(p, d, tangent_scales[1])),
    );
    poles.extend(fb.points.iter().copied());
    let weights = (0..6).flat_map(|_| fa.weights.iter().copied()).collect();
    let surface = Surface::new(
        fa.axis,
        Axis::new(5, vec![0.; 6].into_iter().chain(vec![1.; 6]).collect())?,
        poles,
        weights,
    )?;
    let patch = guarded(surface, normal_direction)?;
    let mut gap = 0.0_f64;
    let mut angle = 0.0_f64;
    let mut curvature = 0.0_f64;
    const STATIONS: usize = 33;
    for i in 0..STATIONS {
        let f = i as f64 / (STATIONS - 1) as f64;
        for (src, edge, t, side) in [
            (a, edge_a, f, 0.),
            (b, edge_b, if reverse_b { 1. - f } else { f }, 1.),
        ] {
            let uv = edge_uv(src, edge, t);
            let x = src.jet_ordered(uv[0], uv[1], 2)?;
            let y = patch.surface.jet_ordered(f, side, 2)?;
            let alignment = if dot(
                crate::cross(x[1][0], x[0][1]),
                crate::cross(y[1][0], y[0][1]),
            ) >= 0.
            {
                NormalAlignment::Same
            } else {
                NormalAlignment::Opposite
            };
            let r = compare_ordered(&x, &y, alignment, 2)?;
            let ang = r.normal_angle_deg.ok_or(Error::ConstraintViolation)?;
            let curv = r.shape_operator_gap.ok_or(Error::ConstraintViolation)?;
            if r.position_gap_mm > 1e-8 || ang > 0.1 || curv > 1e-7 {
                return Err(Error::ConstraintViolation);
            }
            gap = gap.max(r.position_gap_mm);
            angle = angle.max(ang);
            curvature = curvature.max(curv);
        }
    }
    Ok(G2Bridge {
        patch,
        max_position_gap_mm: gap,
        max_normal_angle_deg: angle,
        max_shape_operator_gap: curvature,
        stations_per_edge: STATIONS,
    })
}
