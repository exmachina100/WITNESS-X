//! G2 closure of a single smooth closed native polynomial curve against a
//! complete original trimmed hole of a bilinear (nonplanar) graph support.
//! Exact radial chart jets; no fitting or remapping through sampled points.
use super::{
    fill_spatial_closed_curve, BoundaryPatch, PlaneFrame, SpatialClosure, SpatialFillError,
};
use crate::{
    bernstein_pullback::choose,
    differential::{certify_rational_surface_normal, compare_ordered, NormalAlignment},
    nurbs::{IsoCurve, Surface},
    refine::{elevate_degree, Direction},
    trim::{FreeTrimRegion, TrimLocation},
    Error, Point,
};

const GAP: f64 = 1e-8;
const SHAPE: f64 = 1e-7;
const ANGLE: f64 = 0.1;
const STATIONS: usize = 33;
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ClosedTrimArc {
    /// Exact native interval of the single closed spatial curve.
    pub closed_span: [f64; 2],
    /// Original hole arc, entire native arc domain, without refitting.
    pub source_arc: usize,
    pub reverse: bool,
}
#[derive(Clone, Debug, PartialEq)]
pub struct ClosedTrimRingReport {
    pub source_arc: usize,
    pub closed_span: [f64; 2],
    pub source_span: [f64; 2],
    pub reverse: bool,
    pub max_gap_mm: f64,
    pub max_normal_angle_deg: f64,
    pub max_shape_operator_gap: f64,
    pub stations: usize,
}
#[derive(Clone, Debug, PartialEq)]
pub struct MatchedClosedTrimRing {
    pub closure: SpatialClosure,
    pub boundary: Vec<ClosedTrimRingReport>,
    pub max_projected_gap_mm: f64,
    pub max_original_curve_gap_mm: f64,
    pub max_spoke_jet_coefficient_gap: f64,
    pub max_spoke_gap_mm: f64,
    pub max_spoke_normal_angle_deg: f64,
    pub max_spoke_shape_operator_gap: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub enum ClosedTrimRingError {
    Unsupported(&'static str),
    Geometry(Error),
    Closure(SpatialFillError),
    Correspondence {
        patch: usize,
        gap_mm: f64,
    },
    Residual {
        patch: usize,
        kind: &'static str,
        gap_mm: f64,
        normal_angle_deg: f64,
        shape_operator_gap: f64,
    },
}
impl From<Error> for ClosedTrimRingError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl From<SpatialFillError> for ClosedTrimRingError {
    fn from(e: SpatialFillError) -> Self {
        Self::Closure(e)
    }
}
impl std::fmt::Display for ClosedTrimRingError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "closed trim ring: {self:?}")
    }
}
impl std::error::Error for ClosedTrimRingError {}
fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
fn local(p: Point, f: PlaneFrame, n: Point) -> Point {
    let q = std::array::from_fn(|i| p[i] - f.origin_mm[i]);
    [dot(q, f.u_direction), dot(q, f.v_direction), dot(q, n)]
}
fn param([a, b]: [f64; 2], t: f64) -> f64 {
    if t == 0. {
        a
    } else if t == 1. {
        b
    } else {
        a + (b - a) * t
    }
}
fn product(a: &[f64], b: &[f64]) -> Vec<f64> {
    let p = a.len() - 1;
    let q = b.len() - 1;
    let mut z = vec![0.; p + q + 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            z[i + j] += x * y * choose(p, i) * choose(q, j) / choose(p + q, i + j);
        }
    }
    z
}
fn elevate(a: &[f64], degree: usize) -> Vec<f64> {
    product(a, &vec![1.; degree + 2 - a.len()])
}
fn require(
    patch: usize,
    kind: &'static str,
    r: &crate::differential::OrderedSeamReport,
) -> Result<(), ClosedTrimRingError> {
    let angle = r.normal_angle_deg.ok_or(Error::Singular)?;
    let shape = r.shape_operator_gap.ok_or(Error::Singular)?;
    if !r.position_gap_mm.is_finite()
        || !angle.is_finite()
        || !shape.is_finite()
        || r.position_gap_mm > GAP
        || angle > ANGLE
        || shape > SHAPE
    {
        return Err(ClosedTrimRingError::Residual {
            patch,
            kind,
            gap_mm: r.position_gap_mm,
            normal_angle_deg: angle,
            shape_operator_gap: shape,
        });
    }
    Ok(())
}

// Verify a complete, constant endpoint chart reparameterization at every
// transverse Bernstein coefficient (not merely sampled G2 normals). Along
// direction is normalized, and both ring arcs traverse the loop forward.
fn spoke_jet_identity(a: &Surface, b: &Surface, n: Point) -> Result<f64, ClosedTrimRingError> {
    let rows = |s: &Surface, row: usize, end: bool| {
        let p = s.axes().0.degree();
        let nu = p + 1;
        let k = if end { p } else { 0 };
        let j = if end { p - 1 } else { 1 };
        let l = if end { p - 2 } else { 2 };
        let x = s.poles()[row * nu + k];
        let y = s.poles()[row * nu + j];
        let z = s.poles()[row * nu + l];
        let d = std::array::from_fn(|i| (p as f64) * (if end { x[i] - y[i] } else { y[i] - x[i] }));
        let dd = std::array::from_fn(|i| ((p * (p - 1)) as f64) * (x[i] - 2. * y[i] + z[i]));
        [x, d, dd]
    };
    let x = rows(a, 0, true);
    let y = rows(b, 0, false);
    let project = |p: Point| {
        let h = dot(p, n);
        std::array::from_fn(|k| p[k] - h * n[k])
    };
    let t = project(y[1]);
    let den = dot(t, t);
    if !den.is_finite() || den <= 1e-20 {
        return Err(ClosedTrimRingError::Unsupported("degenerate spoke chart"));
    }
    let lambda = dot(project(x[1]), t) / den;
    let mu = dot(
        project(std::array::from_fn(|i| x[2][i] - lambda * lambda * y[2][i])),
        t,
    ) / den;
    if !(1e-3..=1e3).contains(&lambda) || !mu.is_finite() || mu.abs() > 1e3 {
        return Err(ClosedTrimRingError::Unsupported("nonregular spoke chart"));
    }
    let mut gap = 0.0_f64;
    for row in 0..7 {
        let x = rows(a, row, true);
        let y = rows(b, row, false);
        gap = gap
            .max(crate::distance(x[0], y[0]))
            .max(crate::distance(x[1], y[1].map(|v| lambda * v)))
            .max(crate::distance(
                x[2],
                std::array::from_fn(|i| lambda * lambda * y[2][i] + mu * y[1][i]),
            ));
    }
    if !gap.is_finite() || gap > GAP {
        return Err(ClosedTrimRingError::Unsupported(
            "incompatible exact closed spoke jets",
        ));
    }
    Ok(gap)
}

/// Fill one original closed native curve and match the complete selected
/// hole of an immutable single-cell bilinear unit-weight graph. The source
/// native u/v are the declared frame coordinates. Polynomial pcurve pieces
/// (degree <=3) correspond affinely to exact native closed-curve spans.
/// Radially blend exact original graph height jets into the existing planar
/// cap. All outer and spoke joins are independently G2-audited, including
/// the closing seam; incompatible or non-smooth loops explicitly refuse.
pub fn fill_closed_trim_ring_g2(
    curve: &IsoCurve,
    neighbor: &FreeTrimRegion,
    hole_ring: usize,
    correspondence: &[ClosedTrimArc],
    frame: PlaneFrame,
    center_uv: [f64; 2],
    inner_scale: f64,
) -> Result<MatchedClosedTrimRing, ClosedTrimRingError> {
    let source = neighbor.surface();
    let arcs = neighbor
        .loops()
        .get(hole_ring)
        .filter(|_| hole_ring > 0)
        .ok_or(ClosedTrimRingError::Unsupported(
            "selected original hole required",
        ))?;
    let n = crate::cross(frame.u_direction, frame.v_direction);
    if source.axes().0.degree() != 1
        || source.axes().1.degree() != 1
        || source.poles().len() != 4
        || source.weights().iter().any(|w| *w != 1.)
        || curve.weights().iter().any(|w| *w != 1.)
        || arcs.len() != correspondence.len()
        || arcs.iter().any(|a| {
            a.axis().degree() > 3
                || a.axis().pole_count() != a.axis().degree() + 1
                || a.weights().iter().any(|w| *w != 1.)
        })
    {
        return Err(ClosedTrimRingError::Unsupported(
            "single-cell polynomial graph and complete polynomial hole arcs required",
        ));
    }
    let bounds = [source.axes().0.domain(), source.axes().1.domain()];
    let mut heights = [0.; 4];
    for (i, &p) in source.poles().iter().enumerate() {
        let l = local(p, frame, n);
        if (l[0] - bounds[0][i % 2]).abs() > 1e-10 || (l[1] - bounds[1][i / 2]).abs() > 1e-10 {
            return Err(ClosedTrimRingError::Unsupported(
                "native UV must equal frame coordinates",
            ));
        }
        heights[i] = l[2];
    }
    let [lo, hi] = curve.axis().domain();
    let mut end = lo;
    let mut seen = vec![false; arcs.len()];
    for c in correspondence {
        if c.source_arc >= arcs.len()
            || seen[c.source_arc]
            || c.closed_span[0] != end
            || c.closed_span[1] <= end
            || !c.closed_span[1].is_finite()
        {
            return Err(ClosedTrimRingError::Unsupported(
                "complete ordered unique closed-span correspondence",
            ));
        }
        seen[c.source_arc] = true;
        end = c.closed_span[1];
    }
    if end != hi || neighbor.classify(center_uv)? != TrimLocation::Outside {
        return Err(ClosedTrimRingError::Unsupported(
            "closed interval and hole interior center required",
        ));
    }
    let mut closure = fill_spatial_closed_curve(curve, frame, center_uv, inner_scale)?;
    let mut reports = Vec::new();
    let mut max_projected_gap_mm = 0.0_f64;
    let mut max_original_curve_gap_mm = 0.0_f64;
    let [z00, z10, z01, z11] = heights;
    let [b, c, d] = [z10 - z00, z01 - z00, z11 - z10 - z01 + z00];
    let normal_uv = |p: [f64; 2]| {
        std::array::from_fn::<_, 2, _>(|i| (p[i] - bounds[i][0]) / (bounds[i][1] - bounds[i][0]))
    };
    let center = normal_uv(center_uv);
    for (i, r) in closure.ring.iter_mut().enumerate() {
        let span = r.source_range;
        let m = correspondence
            .iter()
            .find(|m| m.closed_span[0] <= span[0] && span[1] <= m.closed_span[1])
            .ok_or(ClosedTrimRingError::Unsupported(
                "native span crosses correspondence",
            ))?;
        let original = &arcs[m.source_arc];
        let domain = original.axis().domain();
        let map = |t: f64| {
            let f = (t - m.closed_span[0]) / (m.closed_span[1] - m.closed_span[0]);
            param(domain, if m.reverse { 1. - f } else { f })
        };
        let mapped = [map(span[0]), map(span[1])];
        let [a, z] = if m.reverse {
            [mapped[1], mapped[0]]
        } else {
            mapped
        };
        let mut piece = original.clone();
        if a > domain[0] {
            piece = piece.split_bezier(a)?.1;
        }
        if z < domain[1] {
            piece = piece.split_bezier(z)?.0;
        }
        if m.reverse {
            piece = piece.reversed_bezier()?;
        }
        let uv: Vec<_> = piece.poles().iter().map(|&p| normal_uv(p)).collect();
        let u: Vec<_> = uv.iter().map(|p| p[0]).collect();
        let v: Vec<_> = uv.iter().map(|p| p[1]).collect();
        let du: Vec<_> = u
            .iter()
            .map(|x| (center[0] - x) * (1. - inner_scale))
            .collect();
        let dv: Vec<_> = v
            .iter()
            .map(|x| (center[1] - x) * (1. - inner_scale))
            .collect();
        let mut s = r.patch.surface.clone();
        let degree = s.axes().0.degree().max(2 * piece.axis().degree());
        while s.axes().0.degree() < degree {
            s = elevate_degree(&s, Direction::U)?;
        }
        while s.axes().1.degree() < 6 {
            s = elevate_degree(&s, Direction::V)?;
        }
        let uu = elevate(&u, degree);
        let vv = elevate(&v, degree);
        let ud = elevate(&du, degree);
        let vd = elevate(&dv, degree);
        let uv = elevate(&product(&u, &v), degree);
        let duv = elevate(&product(&du, &v), degree);
        let udv = elevate(&product(&u, &dv), degree);
        let dudv = elevate(&product(&du, &dv), degree);
        let nu = degree + 1;
        let mut poles = s.poles().to_vec();
        for k in 0..nu {
            let old = local(poles[k], frame, n);
            let h = z00 + b * uu[k] + c * vv[k] + d * uv[k];
            let expected = [
                bounds[0][0] + (bounds[0][1] - bounds[0][0]) * uu[k],
                bounds[1][0] + (bounds[1][1] - bounds[1][0]) * vv[k],
                h,
            ];
            let gap = crate::distance(old, expected);
            if gap > GAP || !gap.is_finite() {
                return Err(ClosedTrimRingError::Correspondence {
                    patch: i,
                    gap_mm: gap,
                });
            }
            let first = b * ud[k] + c * vd[k] + d * (duv[k] + udv[k]);
            let second = 2. * d * dudv[k];
            for (row, target) in [
                (1, old[2] + first / 6.),
                (2, old[2] + first / 3. + second / 30.),
            ] {
                let p = &mut poles[row * nu + k];
                let delta = target - local(*p, frame, n)[2];
                for j in 0..3 {
                    p[j] += delta * n[j];
                }
            }
        }
        // Independent elevated control-net projection audit. Exact original
        // outer and final three cap rows have not been edited.
        for (&old, &new) in s.poles().iter().zip(&poles) {
            let a = local(old, frame, n);
            let b = local(new, frame, n);
            max_projected_gap_mm = max_projected_gap_mm.max((a[0] - b[0]).hypot(a[1] - b[1]));
        }
        if max_projected_gap_mm > GAP {
            return Err(ClosedTrimRingError::Unsupported(
                "projected control invariant",
            ));
        }
        let s = Surface::new(
            s.axes().0.clone(),
            s.axes().1.clone(),
            poles,
            s.weights().to_vec(),
        )?;
        let j = s.jet_ordered(param(span, 0.5), 0., 1)?;
        let sign = dot(crate::cross(j[1][0], j[0][1]), n).signum();
        let regular = certify_rational_surface_normal(&s, n.map(|x| x * sign))?;
        let align = if sign > 0. {
            NormalAlignment::Same
        } else {
            NormalAlignment::Opposite
        };
        let mut report = ClosedTrimRingReport {
            source_arc: m.source_arc,
            closed_span: span,
            source_span: [a, z],
            reverse: m.reverse,
            max_gap_mm: 0.,
            max_normal_angle_deg: 0.,
            max_shape_operator_gap: 0.,
            stations: STATIONS,
        };
        for k in 0..STATIONS {
            let t = param(span, k as f64 / (STATIONS - 1) as f64);
            let p = original.jet(map(t))?[0];
            let gap = crate::distance(s.jet_ordered(t, 0., 0)?[0][0], curve.jet_ordered(t, 0)?[0]);
            if gap > GAP || !gap.is_finite() {
                return Err(ClosedTrimRingError::Correspondence {
                    patch: i,
                    gap_mm: gap,
                });
            }
            max_original_curve_gap_mm = max_original_curve_gap_mm.max(gap);
            let q = compare_ordered(
                &s.jet_ordered(t, 0., 2)?,
                &source.jet_ordered(p[0], p[1], 2)?,
                align,
                2,
            )?;
            require(i, "original trim", &q)?;
            report.max_gap_mm = report.max_gap_mm.max(q.position_gap_mm);
            report.max_normal_angle_deg =
                report.max_normal_angle_deg.max(q.normal_angle_deg.unwrap());
            report.max_shape_operator_gap = report
                .max_shape_operator_gap
                .max(q.shape_operator_gap.unwrap());
        }
        reports.push(report);
        r.patch = BoundaryPatch {
            surface: s,
            projected_normal_lower_bound: regular.lower_bound,
        };
    }
    let mut spoke = [0.0_f64; 3];
    let mut cap = [0.0_f64; 3];
    let mut max_spoke_jet_coefficient_gap = 0.0_f64;
    for (i, r) in closure.ring.iter().enumerate() {
        let next = &closure.ring[(i + 1) % closure.ring.len()];
        let s = &r.patch.surface;
        max_spoke_jet_coefficient_gap =
            max_spoke_jet_coefficient_gap.max(spoke_jet_identity(s, &next.patch.surface, n)?);
        for k in 0..STATIONS {
            let f = k as f64 / (STATIONS - 1) as f64;
            let r1 = compare_ordered(
                &s.jet_ordered(r.source_range[1], f, 2)?,
                &next.patch.surface.jet_ordered(next.source_range[0], f, 2)?,
                NormalAlignment::Same,
                2,
            )?;
            require(i, "closed ring spoke", &r1)?;
            for (x, y) in spoke.iter_mut().zip([
                r1.position_gap_mm,
                r1.normal_angle_deg.unwrap(),
                r1.shape_operator_gap.unwrap(),
            ]) {
                *x = x.max(y);
            }
            let t = param(r.source_range, f);
            let ct = param(
                r.source_range,
                if r.center_trim_reversed { 1. - f } else { f },
            );
            let uv = closure.center.domain().curves()[r.center_trim_arc].jet(ct)?[0];
            let r2 = compare_ordered(
                &s.jet_ordered(t, 1., 2)?,
                &closure.center.surface().jet_ordered(uv[0], uv[1], 2)?,
                if r.center_trim_reversed {
                    NormalAlignment::Opposite
                } else {
                    NormalAlignment::Same
                },
                2,
            )?;
            require(i, "original cap", &r2)?;
            for (x, y) in cap.iter_mut().zip([
                r2.position_gap_mm,
                r2.normal_angle_deg.unwrap(),
                r2.shape_operator_gap.unwrap(),
            ]) {
                *x = x.max(y);
            }
        }
    }
    closure.max_boundary_gap_mm = reports
        .iter()
        .map(|r| r.max_gap_mm)
        .fold(max_original_curve_gap_mm, f64::max);
    closure.max_internal_gap_mm = spoke[0].max(cap[0]);
    closure.max_center_normal_angle_deg = cap[1];
    closure.max_center_shape_operator_gap = cap[2];
    Ok(MatchedClosedTrimRing {
        closure,
        boundary: reports,
        max_projected_gap_mm,
        max_original_curve_gap_mm,
        max_spoke_jet_coefficient_gap,
        max_spoke_gap_mm: spoke[0],
        max_spoke_normal_angle_deg: spoke[1],
        max_spoke_shape_operator_gap: spoke[2],
    })
}
