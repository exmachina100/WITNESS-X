//! Close admitted planar rational loops with a native trimmed plane.
//! Exact affine projection and rational Bezier refinement, no tessellation.
use super::*;
use crate::{
    refine::bezier_cells,
    trim::{MonotoneTrimLoop, RadialTrimDomain, TrimLocation, UvCurve},
};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PlaneFrame {
    pub origin_mm: Point,
    pub u_direction: Point,
    pub v_direction: Point,
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum PlanarTrimKind {
    Monotone,
    Radial,
}
#[derive(Clone, Debug, PartialEq)]
enum Trim {
    Monotone(MonotoneTrimLoop),
    Radial(RadialTrimDomain),
}
#[derive(Clone, Debug, PartialEq)]
pub struct PlanarClosure {
    surface: Surface,
    trim: Trim,
    arcs: Vec<UvCurve>,
    /// For each native Bezier arc, original curve index.
    pub source_curve_indices: Vec<usize>,
    /// Conservative control-point distance bound to the supplied plane
    /// in real arithmetic, checked against 1e-8 mm.
    pub max_planarity_gap_mm: f64,
}
impl PlanarClosure {
    pub fn surface(&self) -> &Surface {
        &self.surface
    }
    pub fn trim_kind(&self) -> PlanarTrimKind {
        match self.trim {
            Trim::Monotone(_) => PlanarTrimKind::Monotone,
            Trim::Radial(_) => PlanarTrimKind::Radial,
        }
    }
    pub fn arcs(&self) -> &[UvCurve] {
        &self.arcs
    }
    pub fn classify(&self, p: [f64; 2]) -> Result<TrimLocation, Error> {
        match &self.trim {
            Trim::Monotone(t) => t.classify(p),
            Trim::Radial(t) => t.classify(p),
        }
    }
    pub fn jet(&self, u: f64, v: f64) -> Result<crate::Jet, Error> {
        if self.classify([u, v])? == TrimLocation::Outside {
            return Err(Error::ConstraintViolation);
        }
        self.surface.jet(u, v)
    }
    pub fn boundary_jet(&self, arc: usize, t: f64) -> Result<[Point; 4], Error> {
        self.arcs
            .get(arc)
            .ok_or(Error::InvalidInput)?
            .lifted_jet(&self.surface, t)
    }
}
fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| a[i] - b[i])
}
fn plane_point(f: PlaneFrame, u: f64, v: f64) -> Point {
    std::array::from_fn(|i| f.origin_mm[i] + f.u_direction[i] * u + f.v_direction[i] * v)
}
fn admit(f: PlaneFrame) -> Result<Point, Error> {
    if !f
        .origin_mm
        .iter()
        .chain(&f.u_direction)
        .chain(&f.v_direction)
        .all(|x| x.is_finite())
        || (crate::norm(f.u_direction) - 1.).abs() > 1e-12
        || (crate::norm(f.v_direction) - 1.).abs() > 1e-12
        || dot(f.u_direction, f.v_direction).abs() > 1e-12
    {
        return Err(Error::InvalidInput);
    }
    Ok(crate::cross(f.u_direction, f.v_direction))
}

/// A single clamped closed curve, including a multi-span rational circle
/// or ellipse, may be a complete planar hole boundary. Source parameter
/// spans and weights are retained. Unsupported nonplanar/free-form or
/// unresolved loops fail closed.
pub fn fill_planar_closed_curve(
    curve: &IsoCurve,
    frame: PlaneFrame,
) -> Result<PlanarClosure, Error> {
    fill_planar_boundary_curves(std::slice::from_ref(curve), frame)
}

/// Ordered closed planar edge loop, 1–64 admitted Bezier arcs after
/// exact native subdivision. Monotone simple-loop validation first,
/// then a bounded radial-loop alternative if the input is star-shaped.
/// No silent approximation of genuinely nonplanar data.
pub fn fill_planar_boundary_curves(
    curves: &[IsoCurve],
    frame: PlaneFrame,
) -> Result<PlanarClosure, Error> {
    if curves.is_empty() || curves.len() > 64 {
        return Err(Error::InvalidInput);
    }
    let n = admit(frame)?;
    let mut arcs = Vec::new();
    let mut indices = Vec::new();
    let mut low = [f64::INFINITY; 2];
    let mut high = [f64::NEG_INFINITY; 2];
    let mut gap = 0.0_f64;
    for (i, c) in curves.iter().enumerate() {
        if c.poles().last() != curves[(i + 1) % curves.len()].poles().first() {
            return Err(Error::ConstraintViolation);
        }
        let mut projected = Vec::with_capacity(c.poles().len());
        for p in c.poles() {
            let d = sub(*p, frame.origin_mm);
            let deviation = dot(d, n).abs();
            let u = dot(d, frame.u_direction);
            let v = dot(d, frame.v_direction);
            if !deviation.is_finite() || deviation > 1e-8 || !u.is_finite() || !v.is_finite() {
                return Err(Error::ConstraintViolation);
            }
            let reconstruction = crate::norm(sub(*p, plane_point(frame, u, v)));
            if !reconstruction.is_finite() || reconstruction > 1e-8 {
                return Err(Error::ConstraintViolation);
            }
            gap = gap.max(deviation).max(reconstruction);
            low[0] = low[0].min(u);
            low[1] = low[1].min(v);
            high[0] = high[0].max(u);
            high[1] = high[1].max(v);
            projected.push([u, v, 0.]);
        }
        let strip = Surface::new(
            c.axis().clone(),
            Axis::new(1, vec![0., 0., 1., 1.])?,
            projected.iter().chain(&projected).copied().collect(),
            c.weights().iter().chain(c.weights()).copied().collect(),
        )?;
        for cell in bezier_cells(&strip)? {
            let a = cell.axes().0;
            let size = a.pole_count();
            let p = cell.poles()[..size].iter().map(|p| [p[0], p[1]]).collect();
            arcs.push(UvCurve::new(a.clone(), p, cell.weights()[..size].to_vec())?);
            indices.push(i);
            if arcs.len() > 64 {
                return Err(Error::InvalidInput);
            }
        }
    }
    // Existing trim kernels require at least three arcs. Splitting a
    // Bezier arc at its native midpoint preserves the curve geometrically.
    while arcs.len() < 3 {
        let [a, b] = arcs[0].axis().domain();
        let (left, right) = arcs[0].split_bezier(a + (b - a) * 0.5)?;
        arcs.splice(0..1, [left, right]);
        indices.insert(0, indices[0]);
    }
    // Expand the disposable rectangular support outward for roundoff;
    // the native trim curves, not this support box, define the closed face.
    for k in 0..2 {
        let margin = low[k].abs().max(high[k].abs()) * (64.0 * f64::EPSILON);
        low[k] = (low[k] - margin).next_down();
        high[k] = (high[k] + margin).next_up();
    }
    let bounds = [[low[0], high[0]], [low[1], high[1]]];
    if bounds
        .iter()
        .any(|b| !(b[1] - b[0]).is_finite() || b[1] - b[0] <= 1e-8)
    {
        return Err(Error::ConstraintViolation);
    }
    let surface = Surface::new(
        Axis::new(1, vec![low[0], low[0], high[0], high[0]])?,
        Axis::new(1, vec![low[1], low[1], high[1], high[1]])?,
        vec![
            plane_point(frame, low[0], low[1]),
            plane_point(frame, high[0], low[1]),
            plane_point(frame, low[0], high[1]),
            plane_point(frame, high[0], high[1]),
        ],
        vec![1.; 4],
    )?;
    let trim = if let Ok(t) = MonotoneTrimLoop::new(bounds, arcs.clone()) {
        Trim::Monotone(t)
    } else {
        let count = arcs.len() as f64;
        let center = std::array::from_fn(|k| arcs.iter().map(|a| a.poles()[0][k] / count).sum());
        let t = RadialTrimDomain::new(bounds, center, arcs.clone()).or_else(|_| {
            let reversed = arcs
                .iter()
                .rev()
                .map(UvCurve::reversed_bezier)
                .collect::<Result<Vec<_>, _>>()?;
            RadialTrimDomain::new(bounds, center, reversed)
        })?;
        Trim::Radial(t)
    };
    Ok(PlanarClosure {
        surface,
        trim,
        arcs,
        source_curve_indices: indices,
        max_planarity_gap_mm: gap,
    })
}
