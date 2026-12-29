//! Native spatial trimmed closure on an admitted affine-projected Coons
//! graph. Complete original hole curves are projected into exact native
//! rational pcurves and independently verified over the whole interval
//! by homogeneous Bernstein lift-difference bounds. No tessellation.
use super::{coons_patch, PlaneFrame};
use crate::{
    bernstein_pullback::{choose, compose_bezier_homogeneous},
    differential::certify_rational_surface_normal,
    nurbs::{Axis, IsoCurve, Surface},
    refine::{bezier_cells, restrict_surface},
    trim::{FreeTrimRegion, UvCurve},
    Error, Point,
};
const GAP: f64 = 1e-8;
const STATIONS: usize = 33;
const MAX_ARCS: usize = 64;
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SpatialHoleProjection {
    pub frame: PlaneFrame,
    pub projected_bounds: [[f64; 2]; 2],
    pub native_bounds: [[f64; 2]; 2],
}
impl SpatialHoleProjection {
    /// Affine world-to-native UV correspondence; no closest-point fitting.
    pub fn project(&self, p: Point) -> [f64; 2] {
        let local = frame_uv(p, self.frame);
        std::array::from_fn(|k| {
            let [a, b] = self.projected_bounds[k];
            let [u, v] = self.native_bounds[k];
            u + (local[k] - a) * (v - u) / (b - a)
        })
    }
}
#[derive(Clone, Debug, PartialEq)]
pub struct SpatialHoleArcReport {
    /// Ring zero = four original outer edges; following rings are holes.
    pub ring: usize,
    pub arc: usize,
    /// Outer order bottom/top/left/right; holes: original curve index.
    pub source_curve: usize,
    pub source_span: [f64; 2],
    pub reverse: bool,
    /// Whole interval positive-denominator Bernstein hull plus floating margin.
    pub lift_gap_bound_mm: f64,
    pub max_sample_gap_mm: f64,
    pub denominator_lower_bound: f64,
    pub floating_margin_mm: f64,
    pub stations: usize,
}
#[derive(Clone, Debug, PartialEq)]
pub struct SpatialHolesClosure {
    pub region: FreeTrimRegion,
    pub projection: SpatialHoleProjection,
    pub source_arcs: Vec<SpatialHoleArcReport>,
    pub projected_normal_lower_bound: f64,
    pub max_support_projection_gap_mm: f64,
    pub max_lift_gap_bound_mm: f64,
    pub max_sample_gap_mm: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub enum SpatialHolesError {
    Unsupported(&'static str),
    Geometry(Error),
    Projection {
        pole: usize,
        gap_mm: f64,
    },
    BoundaryMismatch {
        ring: usize,
        source_curve: usize,
        source_span: [f64; 2],
        lift_gap_bound_mm: f64,
        max_sample_gap_mm: f64,
        target_mm: f64,
    },
    InvalidTopology {
        cause: Error,
    },
}
impl From<Error> for SpatialHolesError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl std::fmt::Display for SpatialHolesError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "spatial holes closure: {self:?}")
    }
}
impl std::error::Error for SpatialHolesError {}
fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
fn frame_uv(p: Point, f: PlaneFrame) -> [f64; 2] {
    let q = std::array::from_fn(|i| p[i] - f.origin_mm[i]);
    [dot(q, f.u_direction), dot(q, f.v_direction)]
}
fn param([a, b]: [f64; 2], f: f64) -> f64 {
    if f == 0. {
        a
    } else if f == 1. {
        b
    } else {
        a + (b - a) * f
    }
}
fn strip(c: &IsoCurve) -> Result<Surface, Error> {
    Surface::new(
        c.axis().clone(),
        Axis::new(1, vec![0., 0., 1., 1.])?,
        c.poles().iter().chain(c.poles()).copied().collect(),
        c.weights().iter().chain(c.weights()).copied().collect(),
    )
}
fn curve_of(s: &Surface) -> Result<IsoCurve, Error> {
    let a = s.axes().0;
    let n = a.pole_count();
    IsoCurve::new(
        a.clone(),
        s.poles()[..n].to_vec(),
        s.weights()[..n].to_vec(),
    )
}
fn pieces(c: &IsoCurve) -> Result<Vec<IsoCurve>, SpatialHolesError> {
    if c.axis().degree() > 6 {
        return Err(SpatialHolesError::Unsupported(
            "source curve degree limit 6",
        ));
    }
    Ok(bezier_cells(&strip(c)?)?
        .iter()
        .map(curve_of)
        .collect::<Result<_, _>>()?)
}
fn normalize(h: &mut [[f64; 4]]) -> Result<(), SpatialHolesError> {
    let max = h.iter().map(|p| p[3]).fold(0., f64::max);
    if !max.is_finite() || max <= 0. {
        return Err(Error::Singular.into());
    }
    for p in h {
        for x in p {
            *x /= max;
        }
    }
    Ok(())
}
// Direct original-curve lift proof: homogeneous rational difference
// (A_xyz*B_w-B_xyz*A_w)/(A_w*B_w) in a common Bernstein basis. Positive
// denominator ⇒ whole-interval hull. Floating margin follows the native
// paired-pcurve proof; this is not an interval-arithmetic theorem.
struct SourceArcRef {
    ring: usize,
    index: usize,
    arc: usize,
    reverse: bool,
}
fn validate_lift(
    s: &Surface,
    c: &IsoCurve,
    original: &IsoCurve,
    uv: &UvCurve,
    meta: SourceArcRef,
) -> Result<SpatialHoleArcReport, SpatialHolesError> {
    let SourceArcRef {
        ring,
        index,
        arc,
        reverse,
    } = meta;
    let source_span = c.axis().domain();
    let origin = c.jet_ordered(param(source_span, if reverse { 1. } else { 0. }), 0)?[0];
    // Admit only a native support cell containing the entire positive-weight
    // projected control hull. The original source surface remains the
    // independent evaluation target; no crossing is inferred from samples.
    let mut bounds = [[0.; 2]; 2];
    for (k, axis) in [s.axes().0, s.axes().1].into_iter().enumerate() {
        let [min, max] = uv
            .poles()
            .iter()
            .fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], p| {
                [a.min(p[k]), b.max(p[k])]
            });
        bounds[k] = axis
            .knots()
            .windows(2)
            .find(|w| w[0] < w[1] && w[0] <= min && max <= w[1])
            .map(|w| [w[0], w[1]])
            .ok_or(SpatialHolesError::Unsupported(
                "projected source arc requires native-cell containment",
            ))?;
    }
    let cell = restrict_surface(s, bounds)?;
    let normalized: Vec<_> = uv
        .poles()
        .iter()
        .map(|p| std::array::from_fn(|i| (p[i] - bounds[i][0]) / (bounds[i][1] - bounds[i][0])))
        .collect();
    if normalized
        .iter()
        .flatten()
        .any(|x| !x.is_finite() || !(0. ..=1.).contains(x))
    {
        return Err(SpatialHolesError::Unsupported(
            "projected curve control hull outside support",
        ));
    }
    let mut h = compose_bezier_homogeneous(&cell, &normalized, uv.weights(), [0.; 2], origin)?;
    let mut g: Vec<_> = c
        .poles()
        .iter()
        .zip(c.weights())
        .map(|(p, w)| {
            [
                (p[0] - origin[0]) * w,
                (p[1] - origin[1]) * w,
                (p[2] - origin[2]) * w,
                *w,
            ]
        })
        .collect();
    if reverse {
        g.reverse();
    }
    normalize(&mut h)?;
    normalize(&mut g)?;
    let m = h.len() - 1;
    let n = g.len() - 1;
    let mut num = vec![[0.; 3]; m + n + 1];
    let mut den = vec![0.; m + n + 1];
    for (i, x) in h.iter().enumerate() {
        for (j, y) in g.iter().enumerate() {
            let f = choose(m, i) * choose(n, j) / choose(m + n, i + j);
            den[i + j] += f * x[3] * y[3];
            for k in 0..3 {
                num[i + j][k] += f * (x[k] * y[3] - y[k] * x[3]);
            }
        }
    }
    let dmin = den.iter().copied().fold(f64::INFINITY, f64::min);
    if !dmin.is_finite() || dmin <= 0. || num.iter().flatten().any(|x| !x.is_finite()) {
        return Err(Error::Singular.into());
    }
    let hull = num
        .iter()
        .zip(&den)
        .map(|(p, w)| crate::norm(p.map(|x| x / w)))
        .fold(0., f64::max);
    let scale = s
        .poles()
        .iter()
        .chain(c.poles())
        .chain(original.poles())
        .flatten()
        .map(|x| x.abs())
        .fold(1., f64::max);
    let margin = (4096. * f64::EPSILON * ((m + n + 1) as f64).powi(2) * scale / dmin).next_up();
    let bound = (hull + margin).next_up();
    let mut sample = 0.0_f64;
    for k in 0..STATIONS {
        let f = k as f64 / (STATIONS - 1) as f64;
        let p = uv.jet(param(uv.axis().domain(), f))?[0];
        let x = s.jet_ordered(p[0], p[1], 0)?[0][0];
        let y = original.jet_ordered(param(source_span, if reverse { 1. - f } else { f }), 0)?[0];
        sample = sample.max(crate::distance(x, y));
    }
    if !bound.is_finite() || !sample.is_finite() || bound > GAP || sample > bound {
        return Err(SpatialHolesError::BoundaryMismatch {
            ring,
            source_curve: index,
            source_span,
            lift_gap_bound_mm: bound,
            max_sample_gap_mm: sample,
            target_mm: GAP,
        });
    }
    Ok(SpatialHoleArcReport {
        ring,
        arc,
        source_curve: index,
        source_span,
        reverse,
        lift_gap_bound_mm: bound,
        max_sample_gap_mm: sample,
        denominator_lower_bound: dmin,
        floating_margin_mm: margin,
        stations: STATIONS,
    })
}
/// Construct a bounded native multi-span polynomial Coons graph from the four unchanged outer edges, bottom/top/left/right in increasing native U/V. Native hole curves are projected by an affine chart, retaining native parameter and weights; every actual original lift is checked. No planar approximation, arbitrary non-affine support or geometric healing.
pub fn fill_spatial_holes(
    outer: [&IsoCurve; 4],
    holes: &[Vec<IsoCurve>],
    frame: PlaneFrame,
) -> Result<SpatialHolesClosure, SpatialHolesError> {
    if holes.is_empty()
        || holes.len() > 16
        || holes.iter().any(|r| r.is_empty() || r.len() > MAX_ARCS)
        || !frame
            .origin_mm
            .iter()
            .chain(&frame.u_direction)
            .chain(&frame.v_direction)
            .all(|x| x.is_finite())
        || (crate::norm(frame.u_direction) - 1.).abs() > 1e-12
        || (crate::norm(frame.v_direction) - 1.).abs() > 1e-12
        || dot(frame.u_direction, frame.v_direction).abs() > 1e-12
        || outer.iter().any(|c| {
            c.axis().degree() > 3
                || c.axis().pole_count() > 15
                || c.weights().iter().any(|w| *w != 1.)
        })
    {
        return Err(SpatialHolesError::Unsupported(
            "bounded multi-span unit-weight outer Coons graph and complete holes required",
        ));
    }
    let n = crate::cross(frame.u_direction, frame.v_direction);
    let patch = coons_patch(outer[0], outer[1], outer[2], outer[3], n)?;
    let raw = patch.surface;
    if raw.weights().iter().any(|w| (*w - 1.).abs() > 1e-12) {
        return Err(SpatialHolesError::Unsupported(
            "polynomial Coons denominator mismatch",
        ));
    }
    let s = Surface::new(
        raw.axes().0.clone(),
        raw.axes().1.clone(),
        raw.poles().to_vec(),
        vec![1.; raw.poles().len()],
    )?;
    let native_bounds = [s.axes().0.domain(), s.axes().1.domain()];
    let start = frame_uv(outer[0].poles()[0], frame);
    let end_u = frame_uv(*outer[0].poles().last().unwrap(), frame);
    let end_v = frame_uv(*outer[2].poles().last().unwrap(), frame);
    let projected_bounds = [[start[0], end_u[0]], [start[1], end_v[1]]];
    if projected_bounds
        .iter()
        .any(|[a, b]| !a.is_finite() || !b.is_finite() || b - a < 1e-6 || b - a > 1e3)
    {
        return Err(SpatialHolesError::Unsupported(
            "bounded increasing affine projected coordinates required",
        ));
    }
    let projection = SpatialHoleProjection {
        frame,
        projected_bounds,
        native_bounds,
    };
    let nu = s.axes().0.pole_count();
    let greville = |axis: &Axis, i: usize| {
        let degree = axis.degree();
        let [a, b] = axis.domain();
        let native = axis.knots()[i + 1..=i + degree].iter().sum::<f64>() / degree as f64;
        (native - a) / (b - a)
    };
    let mut graph_gap = 0.0_f64;
    for (i, &p) in s.poles().iter().enumerate() {
        let uv = frame_uv(p, frame);
        let e = [
            param(projected_bounds[0], greville(s.axes().0, i % nu)),
            param(projected_bounds[1], greville(s.axes().1, i / nu)),
        ];
        let gap = (uv[0] - e[0]).hypot(uv[1] - e[1]);
        if !gap.is_finite() || gap > 1e-10 {
            return Err(SpatialHolesError::Projection {
                pole: i,
                gap_mm: gap,
            });
        }
        graph_gap = graph_gap.max(gap);
    }
    let cert = certify_rational_surface_normal(&s, n)?;
    let mut reports = Vec::new();
    let mut outer_uv = Vec::new();
    for (index, reverse) in [(0, false), (3, false), (1, true), (2, true)] {
        let c = outer[index];
        let mut spans = pieces(c)?;
        if reverse {
            spans.reverse();
        }
        for piece in spans {
            if reports.len() >= MAX_ARCS {
                return Err(SpatialHolesError::Unsupported("native arc budget"));
            }
            let p = piece.axis().degree();
            let along_span = piece.axis().domain();
            let mut uv: Vec<_> = (0..=p)
                .map(|i| {
                    let t = param(along_span, i as f64 / p as f64);
                    match index {
                        0 => [t, native_bounds[1][0]],
                        1 => [t, native_bounds[1][1]],
                        2 => [native_bounds[0][0], t],
                        _ => [native_bounds[0][1], t],
                    }
                })
                .collect();
            if reverse {
                uv.reverse();
            }
            let pc = UvCurve::new(piece.axis().clone(), uv, piece.weights().to_vec())?;
            reports.push(validate_lift(
                &s,
                &piece,
                c,
                &pc,
                SourceArcRef {
                    ring: 0,
                    index,
                    arc: outer_uv.len(),
                    reverse,
                },
            )?);
            outer_uv.push(pc);
        }
    }
    let mut result_holes = Vec::new();
    for (hole, curves) in holes.iter().enumerate() {
        let ring = hole + 1;
        let mut loop_uv = Vec::new();
        for (i, c) in curves.iter().enumerate() {
            if c.poles().last() != curves[(i + 1) % curves.len()].poles().first() {
                return Err(SpatialHolesError::Unsupported(
                    "original hole is not exactly closed",
                ));
            }
            for piece in pieces(c)? {
                if reports.len() >= MAX_ARCS {
                    return Err(SpatialHolesError::Unsupported("native arc budget"));
                }
                let pc = UvCurve::new(
                    piece.axis().clone(),
                    piece
                        .poles()
                        .iter()
                        .map(|&p| projection.project(p))
                        .collect(),
                    piece.weights().to_vec(),
                )?;
                reports.push(validate_lift(
                    &s,
                    &piece,
                    c,
                    &pc,
                    SourceArcRef {
                        ring,
                        index: i,
                        arc: loop_uv.len(),
                        reverse: false,
                    },
                )?);
                loop_uv.push(pc);
            }
        }
        result_holes.push(loop_uv);
    }
    let region = FreeTrimRegion::new(s, outer_uv, result_holes)
        .map_err(|cause| SpatialHolesError::InvalidTopology { cause })?;
    let max_lift_gap_bound_mm = reports
        .iter()
        .map(|r| r.lift_gap_bound_mm)
        .fold(0., f64::max);
    let max_sample_gap_mm = reports
        .iter()
        .map(|r| r.max_sample_gap_mm)
        .fold(0., f64::max);
    Ok(SpatialHolesClosure {
        region,
        projection,
        source_arcs: reports,
        projected_normal_lower_bound: cert.lower_bound,
        max_support_projection_gap_mm: graph_gap,
        max_lift_gap_bound_mm,
        max_sample_gap_mm,
    })
}
