//! Infer the canonical constant transverse scale/acceleration and affine
//! tangential shear from *immutable* selected-edge corner geometry.
//!
//! This is a preflight for the existing constrained solver, not a new
//! tessellation, refit or all-seam continuity certificate.
use super::EdgeMatch;
use crate::{
    network::Edge, nurbs::Surface, refine::restrict_surface, spline_network::TransverseMap, Error,
    Point,
};

const TOL: f64 = 1e-8;
const MIN_LENGTH: f64 = 1e-10;
const MIN_FRAME_SINE: f64 = 1e-8;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EdgeMapEndpointEvidence {
    pub candidate_parameter: f64,
    pub neighbor_parameter: f64,
    pub position_gap_mm: f64,
    /// Along derivative in normalized selected-edge coordinates (mm).
    pub along_tangent_gap_mm: f64,
    pub along_second_derivative_gap_mm: Option<f64>,
    pub candidate_frame_sine: f64,
    pub neighbor_frame_sine: f64,
    pub normal_angle_deg: f64,
    /// Physical inward-distance first derivative difference.
    pub first_derivative_residual: f64,
    /// Physical inward-distance second derivative difference (1/mm).
    /// Only present for requested G2, along the locked exterior trace.
    pub second_derivative_residual: Option<f64>,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct InferredEdgeMap {
    pub map: TransverseMap,
    /// Canonical shear per mm at increasing candidate edge endpoints.
    pub shear: [f64; 2],
    /// Evidence only for immutable transverse traces. Unlocked endpoint
    /// is deliberately not represented as a verified tangency.
    pub endpoints: [Option<EdgeMapEndpointEvidence>; 2],
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum EdgeMapInferenceError {
    InvalidInput,
    Geometry(Error),
    BoundaryMismatch {
        endpoint: usize,
        position_gap_mm: f64,
        along_tangent_gap_mm: f64,
        along_second_derivative_gap_mm: Option<f64>,
    },
    IllConditioned {
        endpoint: usize,
        candidate_frame_sine: f64,
        neighbor_frame_sine: f64,
    },
    MapOutOfBounds {
        endpoint: usize,
        scale: f64,
        shear: f64,
        acceleration: Option<f64>,
    },
    FirstDerivativeMismatch {
        endpoint: usize,
        residual: f64,
        normal_angle_deg: f64,
    },
    SecondDerivativeMismatch {
        endpoint: usize,
        residual: f64,
        acceleration: f64,
    },
    ScaleMismatch {
        first: f64,
        last: f64,
    },
    AccelerationMismatch {
        first: f64,
        last: f64,
    },
}
impl From<Error> for EdgeMapInferenceError {
    fn from(value: Error) -> Self {
        Self::Geometry(value)
    }
}

#[derive(Clone, Copy)]
struct Frame {
    parameter: f64,
    point: Point,
    along: Point,
    inward: Point,
    along_along: Point,
    inward_along: Point,
    inward_inward: Point,
}
fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
fn add(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| a[i] + b[i])
}
fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| a[i] - b[i])
}
fn mul(a: Point, s: f64) -> Point {
    a.map(|x| x * s)
}
fn length(a: Point) -> f64 {
    crate::norm(a)
}
fn unit(a: Point) -> Option<Point> {
    let len = length(a);
    (len.is_finite() && len > MIN_LENGTH).then(|| mul(a, 1. / len))
}
fn along_domain(s: &Surface, e: Edge) -> [f64; 2] {
    match e {
        Edge::UMin | Edge::UMax => s.axes().1.domain(),
        _ => s.axes().0.domain(),
    }
}
fn frame(
    s: &Surface,
    e: Edge,
    endpoint: usize,
    reverse: bool,
    width: f64,
    order: usize,
) -> Result<Frame, EdgeMapInferenceError> {
    let (u, v) = s.axes();
    let [ua, ub] = u.domain();
    let [va, vb] = v.domain();
    let transverse_u = matches!(e, Edge::UMin | Edge::UMax);
    let sign = if matches!(e, Edge::UMax | Edge::VMax) {
        -1.
    } else {
        1.
    };
    let along = along_domain(s, e);
    let i = if reverse { 1 - endpoint } else { endpoint };
    let parameter = along[i];
    let uv = match e {
        Edge::UMin => [ua, parameter],
        Edge::UMax => [ub, parameter],
        Edge::VMin => [parameter, va],
        Edge::VMax => [parameter, vb],
    };
    let rs = sign * (if transverse_u { ub - ua } else { vb - va }) / width;
    let ts = (along[1] - along[0]) * if reverse { -1. } else { 1. };
    let j = s.jet_ordered(uv[0], uv[1], order)?;
    let d = |r: usize, t: usize| {
        let p = if transverse_u { j[r][t] } else { j[t][r] };
        mul(p, rs.powi(r as i32) * ts.powi(t as i32))
    };
    let f = Frame {
        parameter,
        point: j[0][0],
        along: d(0, 1),
        inward: d(1, 0),
        along_along: if order == 2 { d(0, 2) } else { [0.; 3] },
        inward_along: if order == 2 { d(1, 1) } else { [0.; 3] },
        inward_inward: if order == 2 { d(2, 0) } else { [0.; 3] },
    };
    if ![
        f.point,
        f.along,
        f.inward,
        f.along_along,
        f.inward_along,
        f.inward_inward,
    ]
    .into_iter()
    .flatten()
    .all(f64::is_finite)
    {
        return Err(EdgeMapInferenceError::InvalidInput);
    }
    Ok(f)
}

struct Local {
    a: Frame,
    b: Frame,
    scale: f64,
    shear: f64,
    acceleration: f64,
    evidence: EdgeMapEndpointEvidence,
}
fn sine_normal(t: Point, r: Point) -> (f64, Option<Point>) {
    if let (Some(t), Some(r)) = (unit(t), unit(r)) {
        let n = crate::cross(t, r);
        let sin = length(n);
        (sin, unit(n))
    } else {
        (0., None)
    }
}
fn first_residual(a: &Frame, b: &Frame, scale: f64, shear: f64) -> f64 {
    length(sub(
        a.inward,
        add(mul(b.inward, -scale), mul(b.along, shear)),
    ))
}
fn second_base(b: &Frame, scale: f64, shear: f64) -> Point {
    // Existing solver's local map: r_B=-scale*r_A + acceleration*r_A²/2;
    // t_B=t_A+shear*r_A. Along shear is affine for different seam points,
    // but at each fixed point its value is constant along the local r jet.
    add(
        add(
            mul(b.inward_inward, scale * scale),
            mul(b.inward_along, -2. * scale * shear),
        ),
        mul(b.along_along, shear * shear),
    )
}
fn second_residual(a: &Frame, b: &Frame, scale: f64, shear: f64, acceleration: f64) -> f64 {
    length(sub(
        a.inward_inward,
        add(second_base(b, scale, shear), mul(b.inward, acceleration)),
    ))
}
fn old_limits(
    endpoint: usize,
    scale: f64,
    shear: f64,
    acceleration: Option<f64>,
) -> Result<(), EdgeMapInferenceError> {
    if !(1e-3..=1e3).contains(&scale)
        || !(-1.0..=1.0).contains(&shear)
        || acceleration.is_some_and(|a| !(-1.0..=1.0).contains(&a))
    {
        return Err(EdgeMapInferenceError::MapOutOfBounds {
            endpoint,
            scale,
            shear,
            acceleration,
        });
    }
    Ok(())
}
fn local(
    a: Frame,
    b: Frame,
    endpoint: usize,
    order: usize,
) -> Result<Local, EdgeMapInferenceError> {
    let (sa, na) = sine_normal(a.along, a.inward);
    let (sb, nb) = sine_normal(b.along, b.inward);
    let bad = || EdgeMapInferenceError::IllConditioned {
        endpoint,
        candidate_frame_sine: sa,
        neighbor_frame_sine: sb,
    };
    if !sa.is_finite() || !sb.is_finite() || sa < MIN_FRAME_SINE || sb < MIN_FRAME_SINE {
        return Err(bad());
    }
    let (na, nb) = (na.ok_or_else(bad)?, nb.ok_or_else(bad)?);
    let angle = length(crate::cross(na, nb))
        .atan2(dot(na, nb).abs())
        .to_degrees();
    let t = unit(b.along).ok_or_else(bad)?;
    let y_perp = sub(b.inward, mul(t, dot(b.inward, t)));
    let q = unit(y_perp).ok_or_else(bad)?;
    let scale = -dot(a.inward, q) / length(y_perp);
    let shear = dot(add(a.inward, mul(b.inward, scale)), t) / length(b.along);
    old_limits(endpoint, scale, shear, None)?;
    let first = first_residual(&a, &b, scale, shear);
    if !first.is_finite() || first > TOL || !angle.is_finite() || angle > 0.1 {
        return Err(EdgeMapInferenceError::FirstDerivativeMismatch {
            endpoint,
            residual: first,
            normal_angle_deg: angle,
        });
    }
    let (acceleration, second) = if order == 2 {
        let delta = sub(a.inward_inward, second_base(&b, scale, shear));
        let yr = unit(b.inward).ok_or_else(bad)?;
        let accel = dot(delta, yr) / length(b.inward);
        old_limits(endpoint, scale, shear, Some(accel))?;
        let residual = second_residual(&a, &b, scale, shear, accel);
        if !residual.is_finite() || residual > TOL {
            return Err(EdgeMapInferenceError::SecondDerivativeMismatch {
                endpoint,
                residual,
                acceleration: accel,
            });
        }
        (accel, Some(residual))
    } else {
        (0., None)
    };
    let evidence = EdgeMapEndpointEvidence {
        candidate_parameter: a.parameter,
        neighbor_parameter: b.parameter,
        position_gap_mm: length(sub(a.point, b.point)),
        along_tangent_gap_mm: length(sub(a.along, b.along)),
        along_second_derivative_gap_mm: (order == 2)
            .then(|| length(sub(a.along_along, b.along_along))),
        candidate_frame_sine: sa,
        neighbor_frame_sine: sb,
        normal_angle_deg: angle,
        first_derivative_residual: first,
        second_derivative_residual: second,
    };
    Ok(Local {
        a,
        b,
        scale,
        shear,
        acceleration,
        evidence,
    })
}

/// Recover a local native selected-edge map from one or two immutable
/// corner traces, using the exact selected source span and orientation.
/// An endpoint is locked if its adjacent transverse curve will be held
/// exact in the later solver. Both endpoint positions and selected-edge
/// along derivatives must agree in the affine selected correspondence;
/// the inward derivatives are tested only at requested locked endpoints.
///
/// One locked endpoint: extend its recovered scale, acceleration and
/// shear as a constant seed across the free opposite corner. No tangent
/// claim is made there. Two locked endpoints: constant scale and
/// acceleration are required, affine shear uses both actual values.
/// Every returned coefficient obeys the existing solver's limits, and
/// each locked first/second derivative residual is rechecked with the
/// final combined map. For G2 this tests only the fixed transverse
/// trace, not the as-yet-unsolved mixed/interior surface jet.
///
/// Source restriction is exact native refinement; derivatives at a
/// selected interior knot use the appropriate one-sided restricted jet.
/// This is only an inference/preflight; the actual spline network must
/// solve and independently verify all selected seams/regularity.
pub fn infer_edge_match_map(
    candidate: &Surface,
    selected: EdgeMatch<'_>,
    locked_endpoints: [bool; 2],
) -> Result<InferredEdgeMap, EdgeMapInferenceError> {
    if !matches!(selected.order, 1 | 2)
        || !locked_endpoints.into_iter().any(|x| x)
        || selected
            .widths
            .into_iter()
            .any(|w| !w.is_finite() || w <= 0.)
    {
        return Err(EdgeMapInferenceError::InvalidInput);
    }
    let span = selected.neighbor_span;
    let original = along_domain(selected.neighbor, selected.neighbor_edge);
    if !span.into_iter().all(f64::is_finite)
        || span[0] < original[0]
        || span[1] > original[1]
        || span[1] <= span[0]
    {
        return Err(EdgeMapInferenceError::InvalidInput);
    }
    let (u, v) = selected.neighbor.axes();
    let mut bounds = [u.domain(), v.domain()];
    let axis = if matches!(selected.neighbor_edge, Edge::UMin | Edge::UMax) {
        1
    } else {
        0
    };
    bounds[axis] = span;
    let restricted = if span == original {
        selected.neighbor.clone()
    } else {
        restrict_surface(selected.neighbor, bounds)?
    };
    let mut local_results: [Option<Local>; 2] = [None, None];
    for endpoint in 0..2 {
        let a = frame(
            candidate,
            selected.candidate_edge,
            endpoint,
            false,
            selected.widths[0],
            selected.order,
        )?;
        let b = frame(
            &restricted,
            selected.neighbor_edge,
            endpoint,
            selected.reverse,
            selected.widths[1],
            selected.order,
        )?;
        let g = length(sub(a.point, b.point));
        let gt = length(sub(a.along, b.along));
        let gtt = (selected.order == 2).then(|| length(sub(a.along_along, b.along_along)));
        if !g.is_finite()
            || !gt.is_finite()
            || g > TOL
            || gt > TOL
            || gtt.is_some_and(|x| !x.is_finite() || x > TOL)
        {
            return Err(EdgeMapInferenceError::BoundaryMismatch {
                endpoint,
                position_gap_mm: g,
                along_tangent_gap_mm: gt,
                along_second_derivative_gap_mm: gtt,
            });
        }
        if locked_endpoints[endpoint] {
            local_results[endpoint] = Some(local(a, b, endpoint, selected.order)?);
        }
    }
    let (scale, shear, acceleration) = match &local_results {
        [Some(a), Some(b)] => {
            if (a.scale - b.scale).abs() > TOL * a.scale.abs().max(b.scale.abs()).max(1.) {
                return Err(EdgeMapInferenceError::ScaleMismatch {
                    first: a.scale,
                    last: b.scale,
                });
            }
            if selected.order == 2
                && (a.acceleration - b.acceleration).abs()
                    > TOL * a.acceleration.abs().max(b.acceleration.abs()).max(1.)
            {
                return Err(EdgeMapInferenceError::AccelerationMismatch {
                    first: a.acceleration,
                    last: b.acceleration,
                });
            }
            (
                (a.scale + b.scale) * 0.5,
                [a.shear, b.shear],
                (a.acceleration + b.acceleration) * 0.5,
            )
        }
        [Some(a), None] | [None, Some(a)] => (a.scale, [a.shear; 2], a.acceleration),
        [None, None] => return Err(EdgeMapInferenceError::InvalidInput),
    };
    let mut endpoint_evidence = [None; 2];
    for (i, result) in local_results.into_iter().enumerate() {
        if let Some(result) = result {
            old_limits(
                i,
                scale,
                shear[i],
                (selected.order == 2).then_some(acceleration),
            )?;
            let mut evidence = result.evidence;
            evidence.first_derivative_residual =
                first_residual(&result.a, &result.b, scale, shear[i]);
            if !evidence.first_derivative_residual.is_finite()
                || evidence.first_derivative_residual > TOL
            {
                return Err(EdgeMapInferenceError::FirstDerivativeMismatch {
                    endpoint: i,
                    residual: evidence.first_derivative_residual,
                    normal_angle_deg: evidence.normal_angle_deg,
                });
            }
            if selected.order == 2 {
                let residual = second_residual(&result.a, &result.b, scale, shear[i], acceleration);
                if !residual.is_finite() || residual > TOL {
                    return Err(EdgeMapInferenceError::SecondDerivativeMismatch {
                        endpoint: i,
                        residual,
                        acceleration,
                    });
                }
                evidence.second_derivative_residual = Some(residual);
            }
            endpoint_evidence[i] = Some(evidence);
        }
    }
    Ok(InferredEdgeMap {
        map: TransverseMap {
            scale,
            acceleration,
            jerk: 0.,
        },
        shear,
        endpoints: endpoint_evidence,
    })
}
