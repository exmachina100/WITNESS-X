//! Exact closed conic branch over original compatible bicubic knot graphs.
//! The global difference is proved in the original spline coefficient space,
//! not by reducing either original to one Bezier patch. Each rational arc
//! has an independently verified original support-cell owner.
use super::{
    slab_partial::{exact_add, exact_mul, exact_sub},
    GraphEllipseSpec,
};
use crate::{
    distance,
    intersection::{
        validate_paired_pcurves, CrossCellEventEvidence, PairedPcurveLoop, PairedPcurveSegment,
        PcurveError,
    },
    norm,
    nurbs::{Axis, Surface},
    trim::UvCurve,
    Error,
};

#[derive(Clone, Debug, PartialEq)]
pub enum MultiCellEllipseError {
    InvalidInput,
    UnsupportedProjection {
        side: usize,
        feature: &'static str,
        residual: f64,
    },
    InexactArithmetic,
    BoundaryContact,
    CoefficientMismatch {
        pole: [usize; 2],
        actual: f64,
        expected: f64,
    },
    UnsupportedKnotEvent {
        axis: usize,
        world_knot: f64,
        quadrant: usize,
    },
    KnotContinuity {
        join: usize,
        axis: usize,
        required: usize,
        available: usize,
    },
    EventJet {
        join: usize,
        side: usize,
        order: usize,
        relative_gap: f64,
    },
    Crossing {
        join: usize,
        axis: usize,
        before: f64,
        after: f64,
    },
    CellOwnership {
        segment: usize,
        axis: usize,
    },
    Join {
        join: usize,
        position_gap_mm: f64,
        normalized_derivative_gap: f64,
    },
    Pcurve {
        segment: usize,
        cause: PcurveError,
    },
    BranchEvent {
        join: usize,
        side: usize,
        position_gap_mm: f64,
        relative_tangent_gap: f64,
    },
    Geometry(Error),
    InsufficientCrossings,
}
impl From<Error> for MultiCellEllipseError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MultiCellEllipseEvent {
    /// Join from segment i to (i+1) modulo the closed branch.
    pub join_index: usize,
    pub periodic_closure: bool,
    pub evidence: CrossCellEventEvidence,
    /// Independent original one-sided world position and lifted tangent.
    pub max_one_sided_position_gap_mm: f64,
    pub max_relative_branch_tangent_gap: f64,
    /// Measured support second-jet jump even when only C1 was requested.
    /// This is observation, not a C2 acceptance claim.
    pub observed_relative_second_jet_jump: f64,
    /// Parameter-invariant world curvature-vector difference per mm.
    pub observed_branch_curvature_jump_per_mm: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct MultiCellEllipseIntersection {
    pub paired: PairedPcurveLoop,
    pub required_support_order: usize,
    /// Exact original nonzero native cells for each segment: AU,AV,BU,BV.
    pub segment_cells: Vec<[[f64; 2]; 4]>,
    pub events: Vec<MultiCellEllipseEvent>,
    pub transverse_gradient_lower_bound: f64,
    pub max_independent_original_gap_mm: f64,
    pub max_independent_conic_residual: f64,
    pub independent_stations: usize,
}
type R<T> = Result<T, MultiCellEllipseError>;
fn add(a: f64, b: f64) -> R<f64> {
    exact_add(a, b).ok_or(MultiCellEllipseError::InexactArithmetic)
}
fn sub(a: f64, b: f64) -> R<f64> {
    exact_sub(a, b).ok_or(MultiCellEllipseError::InexactArithmetic)
}
fn mul(a: f64, b: f64) -> R<f64> {
    exact_mul(a, b).ok_or(MultiCellEllipseError::InexactArithmetic)
}
fn div(a: f64, b: f64) -> R<f64> {
    let q = a / b;
    if !q.is_finite() || exact_mul(q, b) != Some(a) {
        Err(MultiCellEllipseError::InexactArithmetic)
    } else {
        Ok(q)
    }
}
struct Chart {
    domains: [[f64; 2]; 2],
    world: [[f64; 2]; 2],
    knots: [Vec<f64>; 2],
    counts: [usize; 2],
}
impl Chart {
    fn new(s: &Surface, side: usize) -> R<Self> {
        let (u, v) = s.axes();
        let [nu, nv] = [u.pole_count(), v.pole_count()];
        let bad = |feature, residual| MultiCellEllipseError::UnsupportedProjection {
            side,
            feature,
            residual,
        };
        if u.degree() != 3
            || v.degree() != 3
            || nu > 12
            || nv > 12
            || s.weights().iter().any(|&w| w != 1.)
        {
            return Err(bad("bounded unit bicubic spline", nu.max(nv) as f64));
        }
        let world = [
            [s.poles()[0][0], s.poles()[nu - 1][0]],
            [s.poles()[0][1], s.poles()[(nv - 1) * nu][1]],
        ];
        let domains = [u.domain(), v.domain()];
        if world.iter().any(|p| p[1] <= p[0]) {
            return Err(bad("positive world XY chart", 0.));
        }
        let mut knots = [Vec::new(), Vec::new()];
        for (k, axis) in [u, v].into_iter().enumerate() {
            let scale = div(
                sub(world[k][1], world[k][0])?,
                sub(domains[k][1], domains[k][0])?,
            )?;
            for &t in axis.knots() {
                knots[k].push(add(world[k][0], mul(sub(t, domains[k][0])?, scale)?)?);
            }
        }
        let greville = |k: usize, i: usize| {
            div(
                add(add(knots[k][i + 1], knots[k][i + 2])?, knots[k][i + 3])?,
                3.,
            )
        };
        for j in 0..nv {
            for i in 0..nu {
                let p = s.poles()[j * nu + i];
                let x = greville(0, i)?;
                let y = greville(1, j)?;
                if p[0] != x || p[1] != y {
                    return Err(bad(
                        "exact affine Greville XY net",
                        (p[0] - x).abs().max((p[1] - y).abs()),
                    ));
                }
            }
        }
        Ok(Self {
            domains,
            world,
            knots,
            counts: [nu, nv],
        })
    }
    fn native(&self, p: [f64; 2]) -> R<[f64; 2]> {
        let map = |k: usize| {
            add(
                self.domains[k][0],
                mul(
                    sub(p[k], self.world[k][0])?,
                    div(
                        sub(self.domains[k][1], self.domains[k][0])?,
                        sub(self.world[k][1], self.world[k][0])?,
                    )?,
                )?,
            )
        };
        Ok([map(0)?, map(1)?])
    }
    fn width(&self, k: usize) -> f64 {
        self.domains[k][1] - self.domains[k][0]
    }
}
/// Cubic B-spline coefficients of a quadratic polynomial are its quadratic
/// blossom averaged over the three distinct omitted arguments.
fn quadratic_coefficients(k: &[f64], count: usize, center: f64, scale: f64) -> R<Vec<f64>> {
    let scale = div(scale, 3.)?;
    (0..count)
        .map(|i| {
            let a = sub(k[i + 1], center)?;
            let b = sub(k[i + 2], center)?;
            let c = sub(k[i + 3], center)?;
            mul(scale, add(add(mul(a, b)?, mul(a, c)?)?, mul(b, c)?)?)
        })
        .collect()
}
fn lerp(a: [f64; 3], b: [f64; 3]) -> R<[f64; 3]> {
    let f = |k: usize| mul(add(a[k], b[k])?, 0.5);
    Ok([f(0)?, f(1)?, f(2)?])
}
/// Split exact homogeneous quarter at half. For the forward gauge,
/// projective weight progression uses lambda=7/8 on the first half
/// and 25/32 on the second half, then reciprocal factors on the
/// mirrored quarter. Normalized weights stay exact dyadics near unity,
/// conditioning the original whole-interval lift certificate.
/// The segment duration recurrence L_next=lambda_i*lambda_next*L_i
/// gives [1,175/256,175/256,1] per two quarters; all joins have the
/// same first derivative, including periodic closure.
pub(super) type HalfArcs = ([[[f64; 2]; 3]; 2], [[f64; 3]; 2]);
pub(super) fn half_arcs(points: [[f64; 2]; 3], w: [f64; 3]) -> R<HalfArcs> {
    let h = |i: usize| -> R<[f64; 3]> {
        Ok([mul(points[i][0], w[i])?, mul(points[i][1], w[i])?, w[i]])
    };
    let [a, b, c] = [h(0)?, h(1)?, h(2)?];
    let ab = lerp(a, b)?;
    let bc = lerp(b, c)?;
    let mid = lerp(ab, bc)?;
    let mut poles = [[[0.; 2]; 3]; 2];
    for (part, net) in [[a, ab, mid], [mid, bc, c]].into_iter().enumerate() {
        for (i, h) in net.into_iter().enumerate() {
            poles[part][i] = [div(h[0], h[2])?, div(h[1], h[2])?];
        }
    }
    // For original forward quarter [1,1,2], the half weights are
    // [1,1,5/4] and [5/4,3/2,2]. Multiply by the geometric progression
    // and normalize exactly. Reverse for the complementary quarter.
    let mut weights = [[1., 7. / 8., 245. / 256.], [1., 15. / 16., 125. / 128.]];
    if w == [2., 1., 1.] {
        weights.reverse();
        for row in &mut weights {
            row.reverse();
        }
    } else if w != [1., 1., 2.] {
        return Err(MultiCellEllipseError::InvalidInput);
    }
    Ok((poles, weights))
}
fn owner(axis: &Axis, curve: &UvCurve, coord: usize) -> Option<[f64; 2]> {
    let [min, max] = curve
        .poles()
        .iter()
        .fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], p| {
            [a.min(p[coord]), b.max(p[coord])]
        });
    axis.knots()
        .windows(2)
        .find(|w| w[0] < w[1] && w[0] <= min && max <= w[1])
        .map(|w| [w[0], w[1]])
}
fn probe(t: f64, cell: [f64; 2]) -> f64 {
    if t == cell[0] {
        t.next_up()
    } else if t == cell[1] {
        t.next_down()
    } else {
        t
    }
}
/// Evaluate the original lifted branch jet, then eliminate parameter
/// acceleration from its curvature vector. This permits C1 with actual
/// curvature discontinuity without confusing gauge changes with shape.
fn branch_tangent_curvature(
    j: &crate::Jet,
    d: [f64; 2],
    dd: [f64; 2],
) -> R<(crate::Point, crate::Point)> {
    let t: crate::Point = std::array::from_fn(|i| j[1][0][i] * d[0] + j[0][1][i] * d[1]);
    let a: crate::Point = std::array::from_fn(|i| {
        j[2][0][i] * d[0] * d[0]
            + 2. * j[1][1][i] * d[0] * d[1]
            + j[0][2][i] * d[1] * d[1]
            + j[1][0][i] * dd[0]
            + j[0][1][i] * dd[1]
    });
    let speed = norm(t);
    if !speed.is_finite() || speed <= 1e-10 {
        return Err(Error::Singular.into());
    }
    let unit = t.map(|x| x / speed);
    let along = unit.into_iter().zip(a).map(|(x, y)| x * y).sum::<f64>();
    let k: crate::Point = std::array::from_fn(|i| (a[i] - unit[i] * along) / (speed * speed));
    if k.iter().any(|x| !x.is_finite()) {
        return Err(Error::Singular.into());
    }
    Ok((t, k))
}
/// Exact conic intersection of genuine original compatible bicubic
/// tensor spline graphs. The common world knot basis permits a direct
/// coefficient proof, while native parameter domains may differ.
/// Only knot crossings at exact quadrant or half-angle events are
/// admitted; every output segment belongs to an original cell on both
/// sources. No sampled fit or arbitrary multispan topology claim.
pub fn intersect_multicell_graph_ellipse(
    a: &Surface,
    b: &Surface,
    spec: GraphEllipseSpec,
    tolerance_mm: f64,
) -> R<MultiCellEllipseIntersection> {
    intersect_multicell_graph_ellipse_impl(a, b, spec, tolerance_mm, 2)
}

/// Explicit C1 continuation of the same exact native closed intersection.
/// Retains C1 original support knots even if their second derivatives
/// genuinely differ. Requires actual one-sided world position and lifted
/// tangent agreement; reports second-jet and curvature jumps separately.
pub fn intersect_multicell_graph_ellipse_c1(
    a: &Surface,
    b: &Surface,
    spec: GraphEllipseSpec,
    tolerance_mm: f64,
) -> R<MultiCellEllipseIntersection> {
    intersect_multicell_graph_ellipse_impl(a, b, spec, tolerance_mm, 1)
}
fn intersect_multicell_graph_ellipse_impl(
    a: &Surface,
    b: &Surface,
    spec: GraphEllipseSpec,
    tolerance_mm: f64,
    required_support_order: usize,
) -> R<MultiCellEllipseIntersection> {
    use MultiCellEllipseError::*;
    if spec.center.iter().any(|x| !x.is_finite())
        || spec.radii.iter().any(|x| !x.is_finite() || *x <= 0.)
        || !spec.height_scale_mm.is_finite()
        || spec.height_scale_mm == 0.
        || !(0. < tolerance_mm && tolerance_mm <= 0.01)
    {
        return Err(InvalidInput);
    }
    let pa = Chart::new(a, 0)?;
    let pb = Chart::new(b, 1)?;
    if pa.world != pb.world || pa.knots != pb.knots || pa.counts != pb.counts {
        return Err(UnsupportedProjection {
            side: 1,
            feature: "same exact original world knot basis",
            residual: 1.,
        });
    }
    let mut bounds = [[0.; 2]; 2];
    let mut terms = [Vec::new(), Vec::new()];
    for k in 0..2 {
        bounds[k] = [
            sub(spec.center[k], spec.radii[k])?,
            add(spec.center[k], spec.radii[k])?,
        ];
        if !(pa.world[k][0] < bounds[k][0] && bounds[k][1] < pa.world[k][1]) {
            return Err(BoundaryContact);
        }
        let alpha = div(spec.height_scale_mm, mul(spec.radii[k], spec.radii[k])?)?;
        terms[k] = quadratic_coefficients(&pa.knots[k], pa.counts[k], spec.center[k], alpha)?;
        // A knot at a projection extremum is a touch, not a transverse event.
        if pa.knots[k].iter().any(|&x| bounds[k].contains(&x)) {
            return Err(UnsupportedKnotEvent {
                axis: k,
                world_knot: *pa.knots[k]
                    .iter()
                    .find(|x| bounds[k].contains(x))
                    .ok_or(InvalidInput)?,
                quadrant: 0,
            });
        }
    }
    let [nu, nv] = pa.counts;
    for j in 0..nv {
        for i in 0..nu {
            let actual = sub(a.poles()[j * nu + i][2], b.poles()[j * nu + i][2])?;
            let expected = sub(add(terms[0][i], terms[1][j])?, spec.height_scale_mm)?;
            if actual != expected {
                return Err(CoefficientMismatch {
                    pole: [i, j],
                    actual,
                    expected,
                });
            }
        }
    }
    let gradient =
        (mul(2., spec.height_scale_mm.abs())? / spec.radii[0].max(spec.radii[1])).next_down();
    if !gradient.is_finite() || gradient <= 0. {
        return Err(InexactArithmetic);
    }
    let [[xl, xh], [yl, yh]] = bounds;
    let [cx, cy] = spec.center;
    let ends = [[xh, cy], [cx, yh], [xl, cy], [cx, yl]];
    let corners = [[xh, yh], [xl, yh], [xl, yl], [xh, yl]];
    let axes = [a.axes().0, a.axes().1, b.axes().0, b.axes().1];
    let mut segments = Vec::new();
    let mut cells = Vec::new();
    let mut max_gap = 0.0_f64;
    let mut max_conic = 0.0_f64;
    let mut parameter = 0.;
    for q in 0..4 {
        let [p, r] = [ends[q], ends[(q + 1) % 4]];
        let w = if q % 2 == 0 {
            [1., 1., 2.]
        } else {
            [2., 1., 1.]
        };
        let (parts, weights) = half_arcs([p, corners[q], r], w)?;
        let mid = parts[0][2];
        for k in 0..2 {
            for &knot in &pa.knots[k] {
                if p[k].min(r[k]) < knot && knot < p[k].max(r[k]) && knot != mid[k] {
                    return Err(UnsupportedKnotEvent {
                        axis: k,
                        world_knot: knot,
                        quadrant: q,
                    });
                }
            }
        }
        for j in 0..2 {
            let i = segments.len();
            let duration = if (q % 2 == 0 && j == 0) || (q % 2 == 1 && j == 1) {
                1.
            } else {
                175. / 256.
            };
            let t = parameter;
            let end = add(t, duration)?;
            parameter = end;
            let axis = Axis::new(2, vec![t, t, t, end, end, end])?;
            let ca = UvCurve::new(
                axis.clone(),
                parts[j]
                    .iter()
                    .map(|&p| pa.native(p))
                    .collect::<R<Vec<_>>>()?,
                weights[j].to_vec(),
            )?;
            let cb = UvCurve::new(
                axis,
                parts[j]
                    .iter()
                    .map(|&p| pb.native(p))
                    .collect::<R<Vec<_>>>()?,
                weights[j].to_vec(),
            )?;
            let curves = [&ca, &cb];
            let mut owned = [[0.; 2]; 4];
            for k in 0..4 {
                owned[k] = owner(axes[k], curves[k / 2], k % 2).ok_or(CellOwnership {
                    segment: i,
                    axis: k,
                })?;
            }
            let evidence = validate_paired_pcurves(a, b, &ca, &cb, tolerance_mm)
                .map_err(|cause| Pcurve { segment: i, cause })?;
            for k in 0..=64 {
                let s = if k == 64 {
                    end
                } else {
                    t + duration * k as f64 / 64.
                };
                let p = ca.jet(s)?[0];
                let r = cb.jet(s)?[0];
                let x = a.jet_ordered(p[0], p[1], 0)?[0][0];
                let y = b.jet_ordered(r[0], r[1], 0)?[0][0];
                let gap = distance(x, y);
                max_gap = max_gap.max(gap);
                let conic = (((x[0] - cx) / spec.radii[0]).powi(2)
                    + ((x[1] - cy) / spec.radii[1]).powi(2)
                    - 1.)
                    .abs();
                max_conic = max_conic.max(conic);
                if gap > evidence.lift_gap_bound_mm || conic > 1e-10 {
                    return Err(Join {
                        join: i,
                        position_gap_mm: gap,
                        normalized_derivative_gap: conic,
                    });
                }
            }
            cells.push(owned);
            segments.push(PairedPcurveSegment {
                a: ca,
                b: cb,
                evidence,
            });
        }
    }
    let mut events = Vec::new();
    let mut max_join = 0.0_f64;
    for i in 0..segments.len() {
        let j = (i + 1) % segments.len();
        let l = &segments[i];
        let r = &segments[j];
        let mut native = [0.; 4];
        let mut ld = [0.; 4];
        let mut rd = [0.; 4];
        let mut ldd = [0.; 4];
        let mut rdd = [0.; 4];
        for (side, (lc, rc, ch)) in [(&l.a, &r.a, &pa), (&l.b, &r.b, &pb)]
            .into_iter()
            .enumerate()
        {
            if lc.poles().last() != rc.poles().first() {
                return Err(Join {
                    join: i,
                    position_gap_mm: f64::INFINITY,
                    normalized_derivative_gap: f64::INFINITY,
                });
            }
            let x = lc.jet(lc.axis().domain()[1])?;
            let y = rc.jet(rc.axis().domain()[0])?;
            let g = ((x[1][0] - y[1][0]) / ch.width(0)).hypot((x[1][1] - y[1][1]) / ch.width(1));
            if !g.is_finite() || g > 1e-10 {
                return Err(Join {
                    join: i,
                    position_gap_mm: 0.,
                    normalized_derivative_gap: g,
                });
            }
            max_join = max_join.max(g);
            for k in 0..2 {
                native[2 * side + k] = lc.poles()[2][k];
                ld[2 * side + k] = x[1][k];
                rd[2 * side + k] = y[1][k];
                ldd[2 * side + k] = x[2][k];
                rdd[2 * side + k] = y[2][k];
            }
        }
        let crossed = std::array::from_fn(|k| cells[i][k] != cells[j][k]);
        if !crossed.iter().any(|&x| x) {
            continue;
        }
        for k in 0..4 {
            if !crossed[k] {
                continue;
            }
            let p = native[k];
            let left = cells[i][k];
            let right = cells[j][k];
            let direction = if left[1] == p && right[0] == p {
                1.
            } else if left[0] == p && right[1] == p {
                -1.
            } else {
                return Err(CellOwnership {
                    segment: i,
                    axis: k,
                });
            };
            if ld[k] * direction <= 1e-10 || rd[k] * direction <= 1e-10 {
                return Err(Crossing {
                    join: i,
                    axis: k,
                    before: ld[k],
                    after: rd[k],
                });
            }
            let multiplicity = axes[k].knots().iter().filter(|&&x| x == p).count();
            let available = axes[k].degree().saturating_sub(multiplicity);
            if available < required_support_order {
                return Err(KnotContinuity {
                    join: i,
                    axis: k,
                    required: required_support_order,
                    available,
                });
            }
        }
        let mut max_first = 0.0_f64;
        let mut max_second = 0.0_f64;
        let mut max_position = 0.0_f64;
        let mut max_tangent = 0.0_f64;
        let mut max_curvature = 0.0_f64;
        for (side, s) in [a, b].into_iter().enumerate() {
            let k = side * 2;
            let l = s.jet_ordered(
                probe(native[k], cells[i][k]),
                probe(native[k + 1], cells[i][k + 1]),
                2,
            )?;
            let r = s.jet_ordered(
                probe(native[k], cells[j][k]),
                probe(native[k + 1], cells[j][k + 1]),
                2,
            )?;
            let position = distance(l[0][0], r[0][0]);
            let (lt, lk) = branch_tangent_curvature(&l, [ld[k], ld[k + 1]], [ldd[k], ldd[k + 1]])?;
            let (rt, rk) = branch_tangent_curvature(&r, [rd[k], rd[k + 1]], [rdd[k], rdd[k + 1]])?;
            let tangent = distance(lt, rt) / norm(lt).max(norm(rt)).max(1.);
            let curvature = distance(lk, rk);
            if !position.is_finite()
                || position > 1e-8
                || !tangent.is_finite()
                || tangent > 1e-7
                || !curvature.is_finite()
            {
                return Err(BranchEvent {
                    join: i,
                    side,
                    position_gap_mm: position,
                    relative_tangent_gap: tangent,
                });
            }
            max_position = max_position.max(position);
            max_tangent = max_tangent.max(tangent);
            max_curvature = max_curvature.max(curvature);
            for order in 1..=2 {
                for (du, row) in l.iter().enumerate().take(order + 1) {
                    let dv = order - du;
                    let x = row[dv];
                    let y = r[du][dv];
                    let gap = distance(x, y) / norm(x).max(norm(y)).max(1.);
                    if !gap.is_finite() || (order <= required_support_order && gap > 1e-7) {
                        return Err(EventJet {
                            join: i,
                            side,
                            order,
                            relative_gap: gap,
                        });
                    }
                    if order == 1 {
                        max_first = max_first.max(gap);
                    } else {
                        max_second = max_second.max(gap);
                    }
                }
            }
        }
        events.push(MultiCellEllipseEvent {
            join_index: i,
            periodic_closure: j == 0,
            evidence: CrossCellEventEvidence {
                native,
                crossed_axes: crossed,
                max_relative_first_jet_gap: max_first,
                max_relative_second_jet_gap: (required_support_order == 2).then_some(max_second),
            },
            max_one_sided_position_gap_mm: max_position,
            max_relative_branch_tangent_gap: max_tangent,
            observed_relative_second_jet_jump: max_second,
            observed_branch_curvature_jump_per_mm: max_curvature,
        });
    }
    if events.len() < 2 {
        return Err(InsufficientCrossings);
    }
    let paired = PairedPcurveLoop {
        max_lift_gap_bound_mm: segments
            .iter()
            .map(|s| s.evidence.lift_gap_bound_mm)
            .fold(0., f64::max),
        max_sample_gap_mm: segments
            .iter()
            .map(|s| s.evidence.max_sample_gap_mm)
            .fold(0., f64::max),
        segments,
        closure_adjustment_mm: 0.,
        normalized_closure_adjustment: 0.,
        max_join_derivative_gap: max_join,
    };
    Ok(MultiCellEllipseIntersection {
        paired,
        required_support_order,
        segment_cells: cells,
        events,
        transverse_gradient_lower_bound: gradient,
        max_independent_original_gap_mm: max_gap,
        max_independent_conic_residual: max_conic,
        independent_stations: 8 * 65,
    })
}
