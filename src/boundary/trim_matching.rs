//! Exact trimmed-edge continuity over a bounded rational Bezier pullback.
//!
//! A trim pcurve C(t) and caller-chosen transverse UV offset d define the
//! strip F(t,s) = S(C(t) + s*d), on 0 <= s <= 1. All trim and offset
//! control points must fit a single native source knot rectangle. The
//! homogeneous bivariate Bernstein composition below is algebraic; no
//! sampled fit, polyline substitution or approximate boundary is used.
use super::{matching::match_boundary_neighbors_impl, BoundaryPatch, EdgeMatch, EdgeMatchReport};
use crate::{
    differential::{certify_composed_trim_normal, compare_ordered, NormalAlignment},
    network::{Edge, NetworkError},
    nurbs::{Axis, Surface},
    refine::restrict_surface,
    spline_network::TransverseMap,
    trim::FreeTrimRegion,
    Error, Point,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TrimStripIssue {
    InvalidArcOrInterval,
    DegenerateTransverse,
    OutsideSingleKnotCell,
    DegreeLimit,
    TransverseSide,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum TrimMatchError {
    Unsupported(TrimStripIssue),
    Geometry(Error),
    Network(NetworkError),
    /// Preflight distance only. Angular and curvature tests were not run.
    BoundaryGap {
        ring: usize,
        arc: usize,
        gap_mm: f64,
    },
    Residual {
        ring: usize,
        arc: usize,
        gap_mm: f64,
        normal_angle_deg: Option<f64>,
        shape_operator_gap: Option<f64>,
    },
}
impl From<Error> for TrimMatchError {
    fn from(value: Error) -> Self {
        Self::Geometry(value)
    }
}
impl From<NetworkError> for TrimMatchError {
    fn from(value: NetworkError) -> Self {
        Self::Network(value)
    }
}

#[derive(Clone, Copy, Debug)]
pub struct TrimEdgeMatch<'a> {
    pub candidate_edge: Edge,
    pub neighbor: &'a FreeTrimRegion,
    pub ring: usize,
    pub arc: usize,
    pub span: [f64; 2],
    pub reverse: bool,
    pub order: usize,
    /// Native UV vector from the trim towards the retained neighboring face.
    /// The auxiliary strip is an exact local support representation, not a
    /// newly trimmed face. The caller selects the inward orientation.
    pub uv_offset: [f64; 2],
    pub widths: [f64; 2],
    pub map: TransverseMap,
    pub shear: [f64; 2],
}
impl<'a> TrimEdgeMatch<'a> {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        candidate_edge: Edge,
        neighbor: &'a FreeTrimRegion,
        ring: usize,
        arc: usize,
        span: [f64; 2],
        reverse: bool,
        order: usize,
        uv_offset: [f64; 2],
    ) -> Self {
        Self {
            candidate_edge,
            neighbor,
            ring,
            arc,
            span,
            reverse,
            order,
            uv_offset,
            widths: [1.; 2],
            map: TransverseMap {
                scale: 1.,
                acceleration: 0.,
                jerk: 0.,
            },
            shear: [0.; 2],
        }
    }
}
#[derive(Clone, Debug, PartialEq)]
pub struct TrimMatchReport {
    pub candidate_edge: Edge,
    pub ring: usize,
    pub arc: usize,
    pub neighbor_span: [f64; 2],
    pub reverse: bool,
    pub requested_order: usize,
    pub max_gap_mm: f64,
    pub max_normal_angle_deg: Option<f64>,
    pub max_shape_operator_gap: Option<f64>,
    pub stations: usize,
}
#[derive(Clone, Debug, PartialEq)]
pub struct TrimMatchedBoundary {
    pub patch: BoundaryPatch,
    pub native_edges: Vec<EdgeMatchReport>,
    pub edges: Vec<TrimMatchReport>,
    pub max_protected_edge_gap_mm: f64,
}

#[derive(Clone)]
struct Bernstein {
    u: usize,
    v: usize,
    coefficients: Vec<f64>,
}
fn choose(n: usize, k: usize) -> f64 {
    (0..k).fold(1.0, |x, j| x * (n - j) as f64 / (j + 1) as f64)
}
impl Bernstein {
    fn scalar(value: f64) -> Self {
        Self {
            u: 0,
            v: 0,
            coefficients: vec![value],
        }
    }
    fn multiply(&self, b: &Self) -> Self {
        let u = self.u + b.u;
        let v = self.v + b.v;
        let mut coefficients = vec![0.; (u + 1) * (v + 1)];
        for j in 0..=self.v {
            for i in 0..=self.u {
                let a = self.coefficients[j * (self.u + 1) + i];
                for l in 0..=b.v {
                    let fv = choose(self.v, j) * choose(b.v, l) / choose(v, j + l);
                    for k in 0..=b.u {
                        let fu = choose(self.u, i) * choose(b.u, k) / choose(u, i + k);
                        coefficients[(j + l) * (u + 1) + i + k] +=
                            a * b.coefficients[l * (b.u + 1) + k] * fu * fv;
                    }
                }
            }
        }
        Self { u, v, coefficients }
    }
    fn pow(&self, n: usize) -> Self {
        (0..n).fold(Self::scalar(1.), |a, _| a.multiply(self))
    }
}

/// Construct homogeneous numerator for a normalized support coordinate and
/// its complement. For a rational pcurve, numerator and complement are
/// both multiplied by the common pcurve denominator; hence the composed
/// surface numerator naturally includes a common W^(p+q) factor.
fn coordinate(
    points: &[[f64; 2]],
    weights: &[f64],
    k: usize,
    offset: f64,
) -> (Bernstein, Bernstein) {
    let v = usize::from(offset != 0.);
    let u = points.len() - 1;
    let mut numerator = vec![];
    let mut complement = vec![];
    for row in 0..=v {
        for (p, w) in points.iter().zip(weights) {
            let x = p[k] + row as f64 * offset;
            numerator.push(x * w);
            complement.push((1. - x) * w);
        }
    }
    (
        Bernstein {
            u,
            v,
            coefficients: numerator,
        },
        Bernstein {
            u,
            v,
            coefficients: complement,
        },
    )
}
fn basis(n: usize, numerator: &Bernstein, complement: &Bernstein) -> Vec<Bernstein> {
    (0..=n)
        .map(|i| {
            let mut value = numerator.pow(i).multiply(&complement.pow(n - i));
            let k = choose(n, i);
            for c in &mut value.coefficients {
                *c *= k;
            }
            value
        })
        .collect()
}

/// Exact rational trim-arc strip. Output U is the selected original arc's
/// native parameter interval and V is [0,1], with V=0 on the trim. The
/// trim may be non-isoparametric, polynomial or rational, and curved in
/// UV. Non-transversal offsets, multi-cell crossings and compositions
/// beyond native degree 12 are explicitly refused. A regular map is
/// guaranteed by a strictly signed derivative cone on the rational arc.
pub fn trim_edge_strip(
    neighbor: &FreeTrimRegion,
    ring: usize,
    arc: usize,
    span: [f64; 2],
    uv_offset: [f64; 2],
) -> Result<Surface, TrimMatchError> {
    Ok(prepare_strip(neighbor, ring, arc, span, uv_offset)?.0)
}

// Keep the exact source knot cell for independent one-sided native jets,
// including trim arcs ending at an internal derivative discontinuity.
fn prepare_strip(
    neighbor: &FreeTrimRegion,
    ring: usize,
    arc: usize,
    span: [f64; 2],
    uv_offset: [f64; 2],
) -> Result<(Surface, Surface), TrimMatchError> {
    use TrimStripIssue::*;
    let original = neighbor
        .loops()
        .get(ring)
        .and_then(|r| r.get(arc))
        .ok_or(TrimMatchError::Unsupported(InvalidArcOrInterval))?;
    let [lo, hi] = original.axis().domain();
    if !(lo <= span[0] && span[0] < span[1] && span[1] <= hi)
        || !uv_offset.iter().all(|x| x.is_finite())
    {
        return Err(TrimMatchError::Unsupported(InvalidArcOrInterval));
    }
    let mut curve = original.clone();
    if span[0] > lo {
        curve = curve.split_bezier(span[0])?.1;
    }
    if span[1] < hi {
        curve = curve.split_bezier(span[1])?.0;
    }

    let source = neighbor.surface();
    let axes = [source.axes().0, source.axes().1];
    // The whole strip control hull must fit independently in one span
    // per source axis. Deterministically choose the first containing span.
    let mut bounds = [[0.; 2]; 2];
    for k in 0..2 {
        let mut min = f64::INFINITY;
        let mut max = f64::NEG_INFINITY;
        for p in curve.poles() {
            min = min.min(p[k]).min(p[k] + uv_offset[k]);
            max = max.max(p[k]).max(p[k] + uv_offset[k]);
        }
        bounds[k] = axes[k]
            .knots()
            .windows(2)
            .find(|w| w[0] < w[1] && w[0] <= min && max <= w[1])
            .map(|w| [w[0], w[1]])
            .ok_or(TrimMatchError::Unsupported(OutsideSingleKnotCell))?;
    }
    let range = bounds.map(|b| b[1] - b[0]);
    let normalized: Vec<[f64; 2]> = curve
        .poles()
        .iter()
        .map(|p| std::array::from_fn(|k| (p[k] - bounds[k][0]) / range[k]))
        .collect();
    let offset: [f64; 2] = std::array::from_fn(|k| uv_offset[k] / range[k]);
    if offset[0].hypot(offset[1]) <= 1e-12 {
        return Err(TrimMatchError::Unsupported(DegenerateTransverse));
    }
    let mut sign = 0.;
    for edge in normalized.windows(2) {
        let d = [edge[1][0] - edge[0][0], edge[1][1] - edge[0][1]];
        let cross = d[0] * offset[1] - d[1] * offset[0];
        if !cross.is_finite()
            || cross.abs() <= 1e-10 * d[0].hypot(d[1]) * offset[0].hypot(offset[1])
            || (sign != 0. && cross.signum() != sign)
        {
            return Err(TrimMatchError::Unsupported(DegenerateTransverse));
        }
        sign = cross.signum();
    }

    let [p, q] = [axes[0].degree(), axes[1].degree()];
    let d = curve.axis().degree();
    let u_degree = d * (p + q);
    let v_degree = usize::from(offset[0] != 0.) * p + usize::from(offset[1] != 0.) * q;
    if u_degree > 12 || v_degree > 12 || v_degree == 0 {
        return Err(TrimMatchError::Unsupported(DegreeLimit));
    }
    let cell = restrict_surface(source, bounds)?;
    if cell.axes().0.pole_count() != p + 1 || cell.axes().1.pole_count() != q + 1 {
        return Err(TrimMatchError::Unsupported(OutsideSingleKnotCell));
    }
    let (a, ac) = coordinate(&normalized, curve.weights(), 0, offset[0]);
    let (b, bc) = coordinate(&normalized, curve.weights(), 1, offset[1]);
    let u_basis = basis(p, &a, &ac);
    let v_basis = basis(q, &b, &bc);
    let mut homogeneous = vec![[0.; 4]; (u_degree + 1) * (v_degree + 1)];
    for (j, v) in v_basis.iter().enumerate() {
        for (i, u) in u_basis.iter().enumerate() {
            let x = u.multiply(v);
            let index = j * (p + 1) + i;
            let w = cell.weights()[index];
            let pole = cell.poles()[index];
            for (h, c) in homogeneous.iter_mut().zip(&x.coefficients) {
                let factor = c * w;
                for k in 0..3 {
                    h[k] += factor * pole[k];
                }
                h[3] += factor;
            }
        }
    }
    let mut poles = vec![];
    let mut weights = vec![];
    for h in homogeneous {
        if h.iter().any(|x| !x.is_finite()) || h[3] <= 0. {
            return Err(TrimMatchError::Geometry(Error::ConstraintViolation));
        }
        poles.push([h[0] / h[3], h[1] / h[3], h[2] / h[3]]);
        weights.push(h[3]);
    }
    let axis = |degree: usize, [lo, hi]: [f64; 2]| {
        Axis::new(
            degree,
            [vec![lo; degree + 1], vec![hi; degree + 1]].concat(),
        )
    };
    Ok((
        Surface::new(
            axis(u_degree, span)?,
            axis(v_degree, [0., 1.])?,
            poles,
            weights,
        )?,
        cell,
    ))
}

fn uv(surface: &Surface, edge: Edge, f: f64) -> [f64; 2] {
    let (u, v) = surface.axes();
    let a = u.domain();
    let b = v.domain();
    let t = |r: [f64; 2]| {
        if f == 1. {
            r[1]
        } else {
            r[0] + (r[1] - r[0]) * f
        }
    };
    match edge {
        Edge::UMin => [a[0], t(b)],
        Edge::UMax => [a[1], t(b)],
        Edge::VMin => [t(a), b[0]],
        Edge::VMax => [t(a), b[1]],
    }
}

/// One simultaneous exact mixed-order solve across native and trim edges.
/// All original candidate boundary poles and every neighbor pole are hard
/// locked. A trim match does not rewrite the source face or trim topology.
/// Source-space residuals use the original pcurve, not the auxiliary strip.
pub fn match_mixed_neighbors(
    candidate: &Surface,
    native: &[EdgeMatch<'_>],
    trimmed: &[TrimEdgeMatch<'_>],
    normal_direction: Point,
) -> Result<TrimMatchedBoundary, TrimMatchError> {
    if native.len() + trimmed.len() == 0
        || native.len() + trimmed.len() > 4
        || trimmed.iter().any(|m| m.order > 2)
    {
        return Err(NetworkError::InvalidInput.into());
    }
    const STATIONS: usize = 33;
    let mut strips = vec![];
    let mut cells = vec![];
    for m in trimmed {
        let (strip, cell) = prepare_strip(m.neighbor, m.ring, m.arc, m.span, m.uv_offset)?;
        // A single transverse segment through the arc midpoint must
        // enter the retained trim region exactly once. The strictly signed
        // derivative cone and nonintersecting trim topology make that side
        // consistent along the regular interior of the selected arc.
        let midpoint = m.span[0] + (m.span[1] - m.span[0]) * 0.5;
        let curve = &m.neighbor.loops()[m.ring][m.arc];
        let mid = curve.jet(midpoint)?[0];
        let inward = (0..4).any(|k| {
            let scale = 0.1_f64.powi(k + 1);
            let a = std::array::from_fn(|i| mid[i] - m.uv_offset[i] * scale);
            let b = std::array::from_fn(|i| mid[i] + m.uv_offset[i] * scale);
            m.neighbor.clip_segment(a, b).is_ok_and(|segments| {
                segments.len() == 1
                    && (segments[0][0] - 0.5).abs() <= 1e-6
                    && (segments[0][1] - 1.).abs() <= 1e-8
            })
        });
        if !inward {
            return Err(TrimMatchError::Unsupported(TrimStripIssue::TransverseSide));
        }
        // Numeric preflight for an incompatible immutable boundary. This
        // permits a useful measured refusal; successful results still
        // require exact homogeneous network constraints.
        let mut input_gap = 0.0_f64;
        for i in 0..STATIONS {
            let f = i as f64 / (STATIONS - 1) as f64;
            let [a, b] = uv(candidate, m.candidate_edge, f);
            let k = if m.reverse { 1. - f } else { f };
            let t = if k == 1. {
                m.span[1]
            } else {
                m.span[0] + (m.span[1] - m.span[0]) * k
            };
            let [u, v] = curve.jet(t)?[0];
            let p = candidate.jet_ordered(a, b, 0)?[0][0];
            let q = m.neighbor.surface().jet_ordered(u, v, 0)?[0][0];
            input_gap = input_gap.max(crate::norm(std::array::from_fn(|j| p[j] - q[j])));
        }
        if input_gap > 1e-8 {
            return Err(TrimMatchError::BoundaryGap {
                ring: m.ring,
                arc: m.arc,
                gap_mm: input_gap,
            });
        }
        if m.order > 0 {
            // Prevent unchecked singular normals, including between source
            // stations, on this admitted exact support strip.
            let t = m.span[0] + (m.span[1] - m.span[0]) * 0.5;
            let j = strip.jet_ordered(t, 0., 1)?;
            let n = crate::cross(j[1][0], j[0][1]);
            let sign = if n
                .into_iter()
                .zip(normal_direction)
                .map(|(a, b)| a * b)
                .sum::<f64>()
                < 0.
            {
                -1.
            } else {
                1.
            };
            certify_composed_trim_normal(&strip, normal_direction.map(|x| sign * x))?;
        }
        strips.push(strip);
        cells.push(cell);
    }
    let mut matches = native.to_vec();
    for (m, strip) in trimmed.iter().zip(&strips) {
        let mut edge = EdgeMatch::new(
            m.candidate_edge,
            strip,
            Edge::VMin,
            m.span,
            m.reverse,
            m.order,
        );
        edge.widths = m.widths;
        edge.map = m.map;
        edge.shear = m.shear;
        matches.push(edge);
    }
    let solved = match_boundary_neighbors_impl(candidate, &matches, normal_direction, true)?;
    let mut reports = vec![];
    for (m, cell) in trimmed.iter().zip(&cells) {
        let mut gap = 0.0_f64;
        let mut angle = 0.0_f64;
        let mut curvature = 0.0_f64;
        for i in 0..STATIONS {
            let f = i as f64 / (STATIONS - 1) as f64;
            let [a, b] = uv(&solved.patch.surface, m.candidate_edge, f);
            let k = if m.reverse { 1. - f } else { f };
            let t = if k == 1. {
                m.span[1]
            } else {
                m.span[0] + (m.span[1] - m.span[0]) * k
            };
            let [u, v] = m.neighbor.loops()[m.ring][m.arc].jet(t)?[0];
            let x = solved.patch.surface.jet_ordered(a, b, m.order)?;
            let y = cell.jet_ordered(u, v, m.order)?;
            let alignment = if m.order == 0 {
                NormalAlignment::Same
            } else {
                let p = crate::cross(x[1][0], x[0][1]);
                let q = crate::cross(y[1][0], y[0][1]);
                if p.into_iter().zip(q).map(|(a, b)| a * b).sum::<f64>() >= 0. {
                    NormalAlignment::Same
                } else {
                    NormalAlignment::Opposite
                }
            };
            let q = compare_ordered(&x, &y, alignment, m.order)?;
            gap = gap.max(q.position_gap_mm);
            angle = angle.max(q.normal_angle_deg.unwrap_or(0.));
            curvature = curvature.max(q.shape_operator_gap.unwrap_or(0.));
        }
        if gap > 1e-8 || angle > 0.1 || curvature > 1e-7 {
            return Err(TrimMatchError::Residual {
                ring: m.ring,
                arc: m.arc,
                gap_mm: gap,
                normal_angle_deg: (m.order > 0).then_some(angle),
                shape_operator_gap: (m.order > 1).then_some(curvature),
            });
        }
        reports.push(TrimMatchReport {
            candidate_edge: m.candidate_edge,
            ring: m.ring,
            arc: m.arc,
            neighbor_span: m.span,
            reverse: m.reverse,
            requested_order: m.order,
            max_gap_mm: gap,
            max_normal_angle_deg: (m.order > 0).then_some(angle),
            max_shape_operator_gap: (m.order > 1).then_some(curvature),
            stations: STATIONS,
        });
    }
    Ok(TrimMatchedBoundary {
        patch: solved.patch,
        native_edges: solved.edges[..native.len()].to_vec(),
        edges: reports,
        max_protected_edge_gap_mm: solved.max_protected_edge_gap_mm,
    })
}
pub fn match_trimmed_neighbors(
    candidate: &Surface,
    matches: &[TrimEdgeMatch<'_>],
    normal_direction: Point,
) -> Result<TrimMatchedBoundary, TrimMatchError> {
    match_mixed_neighbors(candidate, &[], matches, normal_direction)
}
