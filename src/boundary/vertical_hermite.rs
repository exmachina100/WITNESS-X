//! Direct polynomial Hermite construction for two actual vertical
//! neighboring faces. Unlike a general numerical network projection,
//! native control-row constraints are assembled explicitly; a vertical
//! first or second derivative therefore need not acquire a small
//! spurious negative projected component. Admission is deliberately
//! restricted, and the separate exact projected/spatial bridge
//! certificate still validates the actual returned binary64 surface.
use super::{
    bridge_regularity::parallel_differences, certify_boundary_degenerate_bridge, BoundaryPatch,
    BridgeRegularityCertificate, EdgeMatch, EdgeMatchReport,
};
use crate::{
    differential::{certify_projected_normal, compare_ordered, NormalAlignment},
    network::{Edge, NetworkError},
    nurbs::{Axis, Surface},
    refine::restrict_surface,
    Point,
};

#[derive(Clone, Debug, PartialEq)]
pub struct DirectHermiteBridge {
    pub patch: BoundaryPatch,
    pub edges: Vec<EdgeMatchReport>,
    pub regularity: BridgeRegularityCertificate,
    pub max_protected_edge_gap_mm: f64,
}
type Result<T> = std::result::Result<T, NetworkError>;

struct Frame {
    boundary: Vec<Point>,
    first: Vec<Point>,
    second: Vec<Point>,
}

fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
fn delta(a: Point, b: Point) -> Point {
    std::array::from_fn(|k| a[k] - b[k])
}
fn only_affine(m: EdgeMatch<'_>) -> bool {
    matches!(m.order, 1 | 2)
        && m.widths.iter().all(|x| (1e-3..=1e3).contains(x))
        && (1e-3..=1e3).contains(&m.map.scale)
        && m.map.acceleration == 0.
        && m.map.jerk == 0.
        && m.shear == [0.; 2]
}
fn bezier(axis: &Axis) -> bool {
    axis.pole_count() == axis.degree() + 1
}
fn parameter([a, b]: [f64; 2], f: f64) -> f64 {
    if f == 0. {
        a
    } else if f == 1. {
        b
    } else {
        a + (b - a) * f
    }
}
fn edge_uv(s: &Surface, e: Edge, t: f64) -> [f64; 2] {
    let (u, v) = s.axes();
    match e {
        Edge::UMin => [u.domain()[0], t],
        Edge::UMax => [u.domain()[1], t],
        Edge::VMin => [t, v.domain()[0]],
        Edge::VMax => [t, v.domain()[1]],
    }
}
fn source_frame(m: EdgeMatch<'_>, candidate_along: &Axis, normal: Point) -> Result<Frame> {
    if !only_affine(m) || m.neighbor.weights().iter().any(|w| *w != 1.) {
        return Err(NetworkError::Unsupported);
    }
    let (u, v) = m.neighbor.axes();
    let a_index = usize::from(matches!(m.neighbor_edge, Edge::UMin | Edge::UMax));
    let mut rect = [u.domain(), v.domain()];
    rect[a_index] = m.neighbor_span;
    let s = restrict_surface(m.neighbor, rect).map_err(NetworkError::Geometry)?;
    let (u, v) = s.axes();
    let axes = [u, v];
    let along = axes[a_index];
    let transverse = axes[1 - a_index];
    if !bezier(along) || along.degree() != candidate_along.degree() {
        return Err(NetworkError::Unsupported);
    }
    let count = along.pole_count();
    let m_count = transverse.pole_count();
    let at_min = matches!(m.neighbor_edge, Edge::UMin | Edge::VMin);
    let border = if at_min { 0 } else { m_count - 1 };
    let pole = |i: usize, j: usize| -> Point {
        let k = if a_index == 0 {
            j * u.pole_count() + i
        } else {
            i * u.pole_count() + j
        };
        s.poles()[k]
    };
    // Prove every original source cross leg parallel to the reference
    // direction using exact dyadic signs, not an angular tolerance.
    // With a straight monotone seam this establishes a true vertical
    // polynomial plane, even when its cross parameterization is nonlinear.
    for i in 0..count {
        for j in 0..m_count - 1 {
            if !parallel_differences([pole(i, j), pole(i, j + 1)], [[0.; 3], normal]) {
                return Err(NetworkError::Unsupported);
            }
        }
    }
    let source_edge = [pole(0, border), pole(count - 1, border)];
    let chord = delta(source_edge[1], source_edge[0]);
    if crate::norm(chord) <= 0. || parallel_differences(source_edge, [[0.; 3], normal]) {
        return Err(NetworkError::Unsupported);
    }
    for i in 0..count - 1 {
        let a = [pole(i, border), pole(i + 1, border)];
        let d = delta(a[1], a[0]);
        let positive = dot(chord, d);
        let margin = 1e-12 * crate::norm(chord) * crate::norm(d);
        if !parallel_differences(source_edge, a)
            || !positive.is_finite()
            || !margin.is_finite()
            || positive <= margin
        {
            return Err(NetworkError::Unsupported);
        }
    }
    // The reference normal is tangent to a vertical wall. Prove its
    // independent regularity using the actual oriented source normal,
    // without pretending it is regular in the bridge's graph plane.
    let [a, b] = u.domain();
    let [c, d] = v.domain();
    let j = s
        .jet_ordered(parameter([a, b], 0.5), parameter([c, d], 0.5), 1)
        .map_err(NetworkError::Geometry)?;
    certify_projected_normal(&s, crate::cross(j[1][0], j[0][1])).map_err(NetworkError::Geometry)?;

    let [lo, hi] = transverse.domain();
    let extent = hi - lo;
    let basis = transverse
        .basis_derivatives(if at_min { lo } else { hi }, m.order)
        .map_err(NetworkError::Geometry)?;
    // D_c(normalized inward)= -scale * (width_a/width_b)
    // D_b(normalized inward), where source_outward is the negative of
    // its normalized inward derivative. Second order has squared scale.
    let scale = m.map.scale * m.widths[0] / m.widths[1];
    if !scale.is_finite() || scale <= 0. {
        return Err(NetworkError::InvalidInput);
    }
    let outward_sign = if at_min { -1. } else { 1. };
    let mut out = Frame {
        boundary: vec![],
        first: vec![],
        second: vec![],
    };
    for i in 0..count {
        let i = if m.reverse { count - 1 - i } else { i };
        let base = pole(i, border);
        let mut first = [0.; 3];
        let mut second = [0.; 3];
        for (j, b) in basis.iter().enumerate() {
            // Evaluate derivative coefficients against differences from
            // this boundary pole. In a coordinate-vertical plane, its
            // unchanged projection components remain bitwise constant.
            let diff = delta(pole(i, j), base);
            for k in 0..3 {
                first[k] += b[1] * diff[k];
                if m.order == 2 {
                    second[k] += b[2] * diff[k];
                }
            }
        }
        first = first.map(|x| x * extent * outward_sign * scale);
        second = second.map(|x| x * extent * extent * scale * scale);
        if first.iter().chain(&second).any(|x| !x.is_finite()) {
            return Err(NetworkError::Validation);
        }
        out.boundary.push(base);
        out.first.push(first);
        out.second.push(second);
    }
    Ok(out)
}

fn row(frame: &Frame, degree: usize, second: bool) -> Vec<Point> {
    let n = degree as f64;
    frame
        .boundary
        .iter()
        .zip(&frame.first)
        .zip(&frame.second)
        .map(|((p, d), q)| {
            std::array::from_fn(|k| {
                if second {
                    p[k] + d[k] * (2. / n) + q[k] / (n * (n - 1.))
                } else {
                    p[k] + d[k] / n
                }
            })
        })
        .collect()
}

/// Direct Hermite construction for exactly two original opposing
/// V-boundaries, both requesting G1 or G2, with free generated U rails.
/// The two source planes must be polynomial, individually regular and
/// cross-vertical in the supplied reference direction, with an exactly
/// straight monotone seam and matching single-span along basis. Source
/// degree/weight compatibility and exact original boundary control
/// coefficients are hard admissions, not fitted or healed.
/// Supports original native partial selections and reversal. Restricts
/// the correspondence to positive affine transverse scaling, zero
/// shear, acceleration and jerk. Mixed orders create a quintic, with a
/// neutral zero second-derivative choice at an unconstrained G1 side;
/// G2 is not reported there. The exact output regularity certificate
/// and endpoint-inclusive original-source residual checks are mandatory.
pub fn bridge_opposite_vertical_neighbors(
    candidate: &Surface,
    matches: &[EdgeMatch<'_>],
    normal_direction: Point,
) -> Result<DirectHermiteBridge> {
    if matches.len() != 2
        || !normal_direction.iter().all(|x| x.is_finite())
        || normal_direction.iter().all(|x| *x == 0.)
        || candidate.weights().iter().any(|w| *w != 1.)
    {
        return Err(NetworkError::InvalidInput);
    }
    let along = candidate.axes().0;
    if !bezier(along) || along.degree() > 6 {
        return Err(NetworkError::Unsupported);
    }
    let low = *matches
        .iter()
        .find(|m| m.candidate_edge == Edge::VMin)
        .ok_or(NetworkError::InvalidInput)?;
    let high = *matches
        .iter()
        .find(|m| m.candidate_edge == Edge::VMax)
        .ok_or(NetworkError::InvalidInput)?;
    let a = source_frame(low, along, normal_direction)?;
    let b = source_frame(high, along, normal_direction)?;
    let nu = along.pole_count();
    let nv = candidate.axes().1.pole_count();
    // The caller's original supplied boundary geometry never changes.
    // For matching admitted polynomial along bases, exact coefficient
    // equality is an exact position-curve identity.
    if candidate.poles()[..nu] != a.boundary || candidate.poles()[(nv - 1) * nu..] != b.boundary {
        return Err(NetworkError::Validation);
    }
    let degree = if low.order == 2 || high.order == 2 {
        5
    } else {
        3
    };
    let mut poles = a.boundary.clone();
    poles.extend(row(&a, degree, false));
    if degree == 5 {
        poles.extend(row(&a, degree, true));
        poles.extend(row(&b, degree, true));
    }
    poles.extend(row(&b, degree, false));
    poles.extend(b.boundary);
    let [c, d] = candidate.axes().1.domain();
    let surface = Surface::new(
        along.clone(),
        Axis::new(degree, [vec![c; degree + 1], vec![d; degree + 1]].concat())
            .map_err(NetworkError::Geometry)?,
        poles,
        vec![1.; nu * (degree + 1)],
    )
    .map_err(NetworkError::Geometry)?;
    let regularity = certify_boundary_degenerate_bridge(&surface, normal_direction)
        .map_err(NetworkError::Geometry)?;
    const STATIONS: usize = 33;
    let mut edges = vec![];
    let mut protected = 0.0_f64;
    for m in matches {
        let mut gap = 0.0_f64;
        let mut angle = 0.0_f64;
        let mut curvature = 0.0_f64;
        for i in 0..STATIONS {
            let f = i as f64 / (STATIONS - 1) as f64;
            let t = parameter(along.domain(), f);
            let uv = edge_uv(&surface, m.candidate_edge, t);
            let orig_t = parameter(m.neighbor_span, if m.reverse { 1. - f } else { f });
            let orig_uv = edge_uv(m.neighbor, m.neighbor_edge, orig_t);
            // The independent original native surface, not its
            // restricted coefficient copy, provides the seam jets.
            let x = surface
                .jet_ordered(uv[0], uv[1], m.order)
                .map_err(NetworkError::Geometry)?;
            let y = m
                .neighbor
                .jet_ordered(orig_uv[0], orig_uv[1], m.order)
                .map_err(NetworkError::Geometry)?;
            let n = crate::cross(x[1][0], x[0][1]);
            let other = crate::cross(y[1][0], y[0][1]);
            let alignment = if dot(n, other) >= 0. {
                NormalAlignment::Same
            } else {
                NormalAlignment::Opposite
            };
            let r = compare_ordered(&x, &y, alignment, m.order).map_err(NetworkError::Geometry)?;
            gap = gap.max(r.position_gap_mm);
            angle = angle.max(r.normal_angle_deg.ok_or(NetworkError::Validation)?);
            if m.order == 2 {
                curvature = curvature.max(r.shape_operator_gap.ok_or(NetworkError::Validation)?);
            }
            let saved = candidate
                .jet_ordered(uv[0], uv[1], 0)
                .map_err(NetworkError::Geometry)?[0][0];
            protected = protected.max(crate::norm(delta(x[0][0], saved)));
        }
        if gap > 1e-8 || angle > 0.1 || curvature > 1e-7 || protected > 1e-8 {
            return Err(NetworkError::Validation);
        }
        edges.push(EdgeMatchReport {
            candidate_edge: m.candidate_edge,
            neighbor_edge: m.neighbor_edge,
            neighbor_span: m.neighbor_span,
            reverse: m.reverse,
            requested_order: m.order,
            max_gap_mm: gap,
            max_normal_angle_deg: Some(angle),
            max_shape_operator_gap: (m.order == 2).then_some(curvature),
            stations: STATIONS,
        });
    }
    Ok(DirectHermiteBridge {
        patch: BoundaryPatch {
            surface,
            projected_normal_lower_bound: regularity.projected_normal_lower_bound,
        },
        edges,
        regularity,
        max_protected_edge_gap_mm: protected,
    })
}
