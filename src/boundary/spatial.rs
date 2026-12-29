//! Native hole closure for spatial rational boundaries with a radially
//! admissible planar projection. No fitted/tessellated boundary or collapsed
//! apex: a regular ring of rational tensor patches joins an exact planar cap.
use super::{BoundaryPatch, PlaneFrame};
use crate::{
    differential::{certify_rational_surface_normal, compare_ordered, NormalAlignment},
    nurbs::{Axis, IsoCurve, Surface},
    refine::{split_surface, Direction},
    trim::{CurvedTrimmedSurface, RadialTrimDomain, UvCurve},
    Error, Point,
};

const MAX_ARCS: usize = 64;
const MAX_DEPTH: usize = 6;
const GAP_MM: f64 = 1e-8;
const ANGLE_DEG: f64 = 0.1;
const SHAPE_GAP: f64 = 1e-7;

#[derive(Clone, Debug, PartialEq)]
pub enum SpatialFillError {
    InvalidInput,
    /// Original edge endpoint does not coincide exactly with the next one.
    OpenLoop {
        source_curve: usize,
        gap_mm: f64,
    },
    /// Conservative radial admission failed; not a claim of no valid fill.
    ProjectionNotRadial {
        arc_count: usize,
    },
    /// Bounded regularity refinement did not certify this native span.
    RegularityUnresolved {
        source_curve: usize,
        source_range: [f64; 2],
        subdivision_depth: usize,
    },
    Geometry(Error),
    BoundaryResidual {
        source_curve: usize,
        source_range: [f64; 2],
        gap_mm: f64,
    },
    InternalResidual {
        ring_patch: usize,
        gap_mm: f64,
        normal_angle_deg: f64,
        shape_operator_gap: f64,
    },
}
impl From<Error> for SpatialFillError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl std::fmt::Display for SpatialFillError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "spatial boundary closure: {self:?}")
    }
}
impl std::error::Error for SpatialFillError {}

/// Ring patch with the original boundary exactly at VMin (v=0) and
/// the planar cap trim at VMax (v=1). U retains the source's native domain.
#[derive(Clone, Debug, PartialEq)]
pub struct SpatialBoundaryPatch {
    pub patch: BoundaryPatch,
    pub source_curve_index: usize,
    pub source_range: [f64; 2],
    pub center_trim_arc: usize,
    pub center_trim_reversed: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub struct SpatialClosure {
    pub ring: Vec<SpatialBoundaryPatch>,
    pub center: CurvedTrimmedSurface,
    pub max_boundary_gap_mm: f64,
    pub max_internal_gap_mm: f64,
    /// Measured specifically on the ring-to-central-cap join.
    pub max_center_normal_angle_deg: f64,
    pub max_center_shape_operator_gap: f64,
}

fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(a, b)| a * b).sum()
}
fn uv(p: Point, frame: PlaneFrame) -> [f64; 2] {
    let d = std::array::from_fn(|i| p[i] - frame.origin_mm[i]);
    [dot(d, frame.u_direction), dot(d, frame.v_direction)]
}
fn world(p: [f64; 2], frame: PlaneFrame) -> Point {
    std::array::from_fn(|i| {
        frame.origin_mm[i] + p[0] * frame.u_direction[i] + p[1] * frame.v_direction[i]
    })
}
fn frame_normal(frame: PlaneFrame) -> Result<Point, SpatialFillError> {
    if !frame
        .origin_mm
        .iter()
        .chain(&frame.u_direction)
        .chain(&frame.v_direction)
        .all(|x| x.is_finite())
        || (crate::norm(frame.u_direction) - 1.).abs() > 1e-12
        || (crate::norm(frame.v_direction) - 1.).abs() > 1e-12
        || dot(frame.u_direction, frame.v_direction).abs() > 1e-12
    {
        return Err(SpatialFillError::InvalidInput);
    }
    Ok(crate::cross(frame.u_direction, frame.v_direction))
}

// The exact same two-row strip refinement contract as the boundary
// module, but sequential splits preserve their common control endpoint.
fn strip(curve: &IsoCurve) -> Result<Surface, Error> {
    Surface::new(
        curve.axis().clone(),
        Axis::new(1, vec![0., 0., 1., 1.])?,
        curve
            .poles()
            .iter()
            .cycle()
            .take(2 * curve.poles().len())
            .copied()
            .collect(),
        curve
            .weights()
            .iter()
            .cycle()
            .take(2 * curve.weights().len())
            .copied()
            .collect(),
    )
}
fn curve_of(s: &Surface) -> Result<IsoCurve, Error> {
    let a = s.axes().0;
    IsoCurve::new(
        a.clone(),
        s.poles()[..a.pole_count()].to_vec(),
        s.weights()[..a.pole_count()].to_vec(),
    )
}
fn arcs(curve: &IsoCurve) -> Result<Vec<IsoCurve>, Error> {
    let mut s = strip(curve)?;
    let [lo, hi] = curve.axis().domain();
    let mut knots = curve
        .axis()
        .knots()
        .iter()
        .copied()
        .filter(|k| *k > lo && *k < hi)
        .collect::<Vec<_>>();
    knots.dedup();
    let mut arcs = Vec::with_capacity(knots.len() + 1);
    for k in knots {
        let (a, b) = split_surface(&s, Direction::U, k)?;
        arcs.push(curve_of(&a)?);
        s = b;
    }
    arcs.push(curve_of(&s)?);
    Ok(arcs)
}
fn bisect(c: &IsoCurve) -> Result<(IsoCurve, IsoCurve), Error> {
    let [a, b] = c.axis().domain();
    let (l, r) = split_surface(&strip(c)?, Direction::U, a + (b - a) * 0.5)?;
    Ok((curve_of(&l)?, curve_of(&r)?))
}
fn scaled_uv(p: [f64; 2], center: [f64; 2], scale: f64) -> [f64; 2] {
    std::array::from_fn(|k| center[k] + scale * (p[k] - center[k]))
}

// Let projected XY = center + (1-(1-inner_scale)*v)*(XY(u)-center)
// and signed height = (1-v)^3*z(u). Equal weights in all transverse
// rows make this an exact rational tensor product of degree (p,3).
// First and second height derivatives vanish at v=1: a G2 join to
// the central plane, without imposing arbitrary external continuity.
fn ring_patch(
    c: &IsoCurve,
    frame: PlaneFrame,
    center_uv: [f64; 2],
    inner_scale: f64,
    normal: Point,
    clockwise: bool,
) -> Result<BoundaryPatch, Error> {
    let mut poles = Vec::with_capacity(4 * c.poles().len());
    for j in 0..4 {
        let scale = 1. - (1. - inner_scale) * (j as f64 / 3.);
        for &p in c.poles() {
            poles.push(if j == 0 {
                p
            } else {
                world(
                    scaled_uv(
                        uv(p, frame),
                        center_uv,
                        if j == 3 { inner_scale } else { scale },
                    ),
                    frame,
                )
            });
        }
    }
    let s = Surface::new(
        c.axis().clone(),
        Axis::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.])?,
        poles,
        c.weights()
            .iter()
            .cycle()
            .take(4 * c.weights().len())
            .copied()
            .collect(),
    )?;
    let direction = if clockwise {
        normal.map(|x| -x)
    } else {
        normal
    };
    let proof = certify_rational_surface_normal(&s, direction)?;
    Ok(BoundaryPatch {
        surface: s,
        projected_normal_lower_bound: proof.lower_bound,
    })
}

#[derive(Clone, Copy)]
struct Settings {
    frame: PlaneFrame,
    center_uv: [f64; 2],
    inner_scale: f64,
    normal: Point,
    clockwise: bool,
}

struct RingArc {
    source_curve: usize,
    curve: IsoCurve,
    patch: BoundaryPatch,
}
fn admit_arc(
    source_curve: usize,
    c: IsoCurve,
    settings: Settings,
    depth: usize,
    out: &mut Vec<RingArc>,
) -> Result<(), SpatialFillError> {
    if out.len() >= MAX_ARCS {
        return Err(SpatialFillError::RegularityUnresolved {
            source_curve,
            source_range: c.axis().domain(),
            subdivision_depth: depth,
        });
    }
    let attempt = ring_patch(
        &c,
        settings.frame,
        settings.center_uv,
        settings.inner_scale,
        settings.normal,
        settings.clockwise,
    );
    if let Ok(patch) = attempt {
        out.push(RingArc {
            source_curve,
            curve: c,
            patch,
        });
        return Ok(());
    }
    if depth == MAX_DEPTH {
        return Err(SpatialFillError::RegularityUnresolved {
            source_curve,
            source_range: c.axis().domain(),
            subdivision_depth: depth,
        });
    }
    let (a, b) = bisect(&c)?;
    admit_arc(source_curve, a, settings, depth + 1, out)?;
    admit_arc(source_curve, b, settings, depth + 1, out)
}

fn expanded_bounds(curves: &[UvCurve]) -> Result<[[f64; 2]; 2], SpatialFillError> {
    let mut b = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
    for c in curves {
        for p in c.poles() {
            for k in 0..2 {
                b[k][0] = b[k][0].min(p[k]);
                b[k][1] = b[k][1].max(p[k]);
            }
        }
    }
    for r in &mut b {
        let m = r[0].abs().max(r[1].abs()) * 64. * f64::EPSILON;
        r[0] = (r[0] - m).next_down();
        r[1] = (r[1] + m).next_up();
        if !(r[1] - r[0]).is_finite() || r[1] - r[0] <= GAP_MM {
            return Err(SpatialFillError::InvalidInput);
        }
    }
    Ok(b)
}

fn radial_domain(
    curves: Vec<UvCurve>,
    center_uv: [f64; 2],
    clockwise: bool,
) -> Result<RadialTrimDomain, SpatialFillError> {
    let count = curves.len();
    let bounds = expanded_bounds(&curves)?;
    let curves = if clockwise {
        curves
            .iter()
            .rev()
            .map(UvCurve::reversed_bezier)
            .collect::<Result<Vec<_>, _>>()?
    } else {
        curves
    };
    RadialTrimDomain::new(bounds, center_uv, curves)
        .map_err(|_| SpatialFillError::ProjectionNotRadial { arc_count: count })
}

/// Same as [fill_spatial_boundary_curves] for one closed native curve.
pub fn fill_spatial_closed_curve(
    curve: &IsoCurve,
    frame: PlaneFrame,
    center_uv: [f64; 2],
    inner_scale: f64,
) -> Result<SpatialClosure, SpatialFillError> {
    fill_spatial_boundary_curves(std::slice::from_ref(curve), frame, center_uv, inner_scale)
}

/// Fill an ordered, exactly closed 3D loop of positive-weight native rational
/// curves with a star-shaped projection onto the explicit frame. The supplied
/// center is in frame UV coordinates (mm), and inner_scale must be in (0,1).
/// Bounded Bezier subdivision and radial admission reject unresolved loops.
/// Native boundary positions remain exact up to arithmetic roundoff.
/// Ring-to-plane G2 is built analytically and independently sampled;
/// neighboring ring strips share their spoke positions but may meet at a
/// crease when the original boundary has a kink. Not a general variational
/// solver, arbitrary non-star-shaped projection, or single-patch promise.
pub fn fill_spatial_boundary_curves(
    curves: &[IsoCurve],
    frame: PlaneFrame,
    center_uv: [f64; 2],
    inner_scale: f64,
) -> Result<SpatialClosure, SpatialFillError> {
    let normal = frame_normal(frame)?;
    if curves.is_empty()
        || curves.len() > MAX_ARCS
        || !center_uv.iter().all(|x| x.is_finite())
        || !(0. < inner_scale && inner_scale < 1.)
        || curves.iter().any(|c| c.axis().degree() > 6)
    {
        return Err(SpatialFillError::InvalidInput);
    }
    let mut parts = Vec::new();
    let mut area = 0.0;
    for (i, c) in curves.iter().enumerate() {
        let a = *c.poles().last().ok_or(SpatialFillError::InvalidInput)?;
        let b = curves[(i + 1) % curves.len()].poles()[0];
        if a != b {
            return Err(SpatialFillError::OpenLoop {
                source_curve: i,
                gap_mm: crate::distance(a, b),
            });
        }
        for w in c.poles().windows(2) {
            let a = uv(w[0], frame);
            let b = uv(w[1], frame);
            area += (a[0] - center_uv[0]) * (b[1] - center_uv[1])
                - (a[1] - center_uv[1]) * (b[0] - center_uv[0]);
        }
        for arc in arcs(c)? {
            parts.push((i, arc));
            if parts.len() > MAX_ARCS {
                return Err(SpatialFillError::InvalidInput);
            }
        }
    }
    if !area.is_finite() || area == 0. {
        return Err(SpatialFillError::ProjectionNotRadial {
            arc_count: parts.len(),
        });
    }
    let clockwise = area < 0.;
    while parts.len() < 3 {
        let (index, c) = parts.remove(0);
        let (a, b) = bisect(&c)?;
        parts.splice(0..0, [(index, a), (index, b)]);
    }
    let settings = Settings {
        frame,
        center_uv,
        inner_scale,
        normal,
        clockwise,
    };
    let mut ring = Vec::new();
    for (i, c) in parts {
        admit_arc(i, c, settings, 0, &mut ring)?;
    }
    let mut outer = Vec::new();
    let mut inner = Vec::new();
    for r in &ring {
        let p: Vec<_> = r.curve.poles().iter().map(|&p| uv(p, frame)).collect();
        let q = p
            .iter()
            .map(|&p| scaled_uv(p, center_uv, inner_scale))
            .collect();
        outer.push(UvCurve::new(
            r.curve.axis().clone(),
            p,
            r.curve.weights().to_vec(),
        )?);
        inner.push(UvCurve::new(
            r.curve.axis().clone(),
            q,
            r.curve.weights().to_vec(),
        )?);
    }
    // Radial domain certifies one winding, strictly increasing angular
    // control-pole rays in each sector. Together with strictly monotone
    // positive radial scale, this prevents overlap/folding in projection
    // between strips and with the inner trimmed cap in real arithmetic.
    radial_domain(outer, center_uv, clockwise)?;
    let domain = radial_domain(inner, center_uv, clockwise)?;
    let [[a, b], [c, d]] = domain.bounds();
    let plane = Surface::new(
        Axis::new(1, vec![a, a, b, b])?,
        Axis::new(1, vec![c, c, d, d])?,
        vec![
            world([a, c], frame),
            world([b, c], frame),
            world([a, d], frame),
            world([b, d], frame),
        ],
        vec![1.; 4],
    )?;
    let center = CurvedTrimmedSurface::new(plane, domain)?;
    let mut max_boundary_gap_mm = 0.0_f64;
    let mut max_internal_gap_mm = 0.0_f64;
    let mut max_center_normal_angle_deg = 0.0_f64;
    let mut max_center_shape_operator_gap = 0.0_f64;
    let mut result = Vec::new();
    for (i, r) in ring.iter().enumerate() {
        let source_range = r.curve.axis().domain();
        let [a, b] = source_range;
        let trim_arc = if clockwise { ring.len() - 1 - i } else { i };
        let next = &ring[(i + 1) % ring.len()];
        let next_start = next.curve.axis().domain()[0];
        for k in 0..=32 {
            let f = k as f64 / 32.;
            let t = if k == 32 { b } else { a + (b - a) * f };
            let s = &r.patch.surface;
            let src = curves[r.source_curve].jet_ordered(t, 0)?[0];
            let gap = crate::distance(s.jet_ordered(t, 0., 0)?[0][0], src);
            if !gap.is_finite() || gap > GAP_MM {
                return Err(SpatialFillError::BoundaryResidual {
                    source_curve: r.source_curve,
                    source_range,
                    gap_mm: gap,
                });
            }
            max_boundary_gap_mm = max_boundary_gap_mm.max(gap);
            let spoke = crate::distance(
                s.jet_ordered(b, f, 0)?[0][0],
                next.patch.surface.jet_ordered(next_start, f, 0)?[0][0],
            );
            // Preserve original native endpoints on reversed, non-dyadic
            // intervals; a + (b - a) need not round back to b.
            let ct = if clockwise {
                match k {
                    0 => b,
                    32 => a,
                    _ => (a + (b - t)).clamp(a, b),
                }
            } else {
                t
            };
            let uv = center.domain().curves()[trim_arc].jet(ct)?[0];
            let sj = s.jet_ordered(t, 1., 2)?;
            let cj = center.surface().jet_ordered(uv[0], uv[1], 2)?;
            let report = compare_ordered(
                &sj,
                &cj,
                if clockwise {
                    NormalAlignment::Opposite
                } else {
                    NormalAlignment::Same
                },
                2,
            )?;
            let gap = spoke.max(report.position_gap_mm);
            let angle = report.normal_angle_deg.ok_or(Error::Singular)?;
            let shape = report.shape_operator_gap.ok_or(Error::Singular)?;
            if !gap.is_finite() || gap > GAP_MM || angle > ANGLE_DEG || shape > SHAPE_GAP {
                return Err(SpatialFillError::InternalResidual {
                    ring_patch: i,
                    gap_mm: gap,
                    normal_angle_deg: angle,
                    shape_operator_gap: shape,
                });
            }
            max_internal_gap_mm = max_internal_gap_mm.max(gap);
            max_center_normal_angle_deg = max_center_normal_angle_deg.max(angle);
            max_center_shape_operator_gap = max_center_shape_operator_gap.max(shape);
        }
        result.push(SpatialBoundaryPatch {
            patch: r.patch.clone(),
            source_curve_index: r.source_curve,
            source_range,
            center_trim_arc: trim_arc,
            center_trim_reversed: clockwise,
        });
    }
    Ok(SpatialClosure {
        ring: result,
        center,
        max_boundary_gap_mm,
        max_internal_gap_mm,
        max_center_normal_angle_deg,
        max_center_shape_operator_gap,
    })
}
