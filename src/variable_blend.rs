//! Exact rational circular sections along an admitted straight, oblique planar edge.
//! The longitudinal radius is an arbitrary positive C1 polynomial B-spline.
use crate::{
    nurbs::{Axis, Surface},
    Point,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum VariableBlendError {
    InvalidLaw,
    UnsupportedSource,
    DegenerateEdge,
    OutsideSupport,
    Numerical,
}

#[derive(Clone, Debug)]
pub struct VariableRadiusLaw {
    axis: Axis,
    poles: Vec<f64>,
}
impl VariableRadiusLaw {
    pub fn new(axis: Axis, poles: Vec<f64>) -> Result<Self, VariableBlendError> {
        if poles.len() != axis.pole_count() || poles.iter().any(|p| !p.is_finite() || *p <= 0.) {
            return Err(VariableBlendError::InvalidLaw);
        }
        let knots = axis.knots();
        let p = axis.degree();
        let mut i = p + 1;
        while i < axis.pole_count() {
            let x = knots[i];
            let mut n = 1;
            while i + n < axis.pole_count() && knots[i + n] == x {
                n += 1;
            }
            if n >= p {
                return Err(VariableBlendError::InvalidLaw);
            }
            i += n;
        }
        Ok(Self { axis, poles })
    }
    /// Native gauge domain of this positive C1 radius law.
    pub fn domain(&self) -> [f64; 2] {
        self.axis.domain()
    }
    /// Radius and its derivative with respect to the native law parameter.
    pub fn radius_jet(&self, t: f64) -> Result<[f64; 2], VariableBlendError> {
        let b = self
            .axis
            .basis_derivatives(t, 1)
            .map_err(|_| VariableBlendError::InvalidLaw)?;
        let mut out = [0.; 2];
        for (basis, pole) in b.iter().zip(&self.poles) {
            out[0] += basis[0] * pole;
            out[1] += basis[1] * pole;
        }
        if out.iter().any(|x| !x.is_finite()) || out[0] <= 0. {
            return Err(VariableBlendError::Numerical);
        }
        Ok(out)
    }
    pub fn radius(&self, t: f64) -> Result<f64, VariableBlendError> {
        let b = self
            .axis
            .basis_derivatives(t, 0)
            .map_err(|_| VariableBlendError::InvalidLaw)?;
        let r = b
            .iter()
            .zip(&self.poles)
            .map(|(b, p)| b[0] * p)
            .sum::<f64>();
        if !r.is_finite() || r <= 0. {
            return Err(VariableBlendError::Numerical);
        }
        Ok(r)
    }
}
#[derive(Clone, Debug)]
pub struct VariableAngleBlend {
    pub surface: Surface,
    source: [Surface; 2],
    law: VariableRadiusLaw,
    u_domains: [[f64; 2]; 2],
    v_domains: [[f64; 2]; 2],
    reverse: [bool; 2],
    widths: [f64; 2],
    contact_factor: f64,
    /// Largest difference between original affine source poles and their ideal wedge.
    /// Convex interpolation bounds source position mismatch throughout the source domain.
    pub source_pole_gap_mm: f64,
}
impl VariableAngleBlend {
    pub fn sources(&self) -> [&Surface; 2] {
        [&self.source[0], &self.source[1]]
    }
    /// Original source UV locations on both contact curves at the native law parameter.
    pub fn contacts(&self, t: f64) -> Result<[[f64; 2]; 2], VariableBlendError> {
        let radius = self.law.radius(t)?;
        let [lo, hi] = self.law.axis.domain();
        let f = (t - lo) / (hi - lo);
        Ok(std::array::from_fn(|i| {
            let [u0, u1] = self.u_domains[i];
            let [v0, v1] = self.v_domains[i];
            let g = if self.reverse[i] { 1. - f } else { f };
            [
                u0 + (u1 - u0) * radius * self.contact_factor / self.widths[i],
                v0 + (v1 - v0) * g,
            ]
        }))
    }
}
fn add(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| a[i] + b[i])
}
fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| a[i] - b[i])
}
fn scale(a: Point, k: f64) -> Point {
    a.map(|x| x * k)
}
fn dot(a: Point, b: Point) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn norm(a: Point) -> f64 {
    a.into_iter().fold(0., f64::hypot)
}
fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
/// Admit affine bilinear source faces using u=umin as the common straight edge.
/// Their v endpoints may be reversed. Transverse directions must be perpendicular
/// to that edge and form a nondegenerate wedge. No trim or global solid claim.
pub fn blend_variable_angle(
    sources: [&Surface; 2],
    law: &VariableRadiusLaw,
) -> Result<VariableAngleBlend, VariableBlendError> {
    const GAP: f64 = 1e-10;
    for s in sources {
        let (u, v) = s.axes();
        if u.degree() != 1
            || v.degree() != 1
            || u.pole_count() != 2
            || v.pole_count() != 2
            || s.weights().iter().any(|w| *w != 1.)
        {
            return Err(VariableBlendError::UnsupportedSource);
        }
    }
    let a = sources[0].poles();
    let origin = a[0];
    let edge = sub(a[2], origin);
    let len = norm(edge);
    if !len.is_finite() || len < 1e-6 {
        return Err(VariableBlendError::DegenerateEdge);
    }
    let axis = scale(edge, 1. / len);
    let rev = norm(sub(sources[1].poles()[2], origin)) < norm(sub(sources[1].poles()[0], origin));
    let reverse = [false, rev];
    let mut widths = [0.; 2];
    let mut dirs = [[0.; 3]; 2];
    let mut source_gap = 0.0_f64;
    for (i, s) in sources.iter().enumerate() {
        let q = s.poles();
        let base = if reverse[i] { 2 } else { 0 };
        let trans = sub(q[base + 1], q[base]);
        let perp = sub(trans, scale(axis, dot(trans, axis)));
        let width = norm(perp);
        if !width.is_finite() || width < 1e-6 {
            return Err(VariableBlendError::DegenerateEdge);
        }
        let d = scale(perp, 1. / width);
        widths[i] = width;
        dirs[i] = d;
        for (j, p) in q.iter().enumerate() {
            let along = (j / 2 == 1) ^ reverse[i];
            let ideal = add(
                add(origin, if along { edge } else { [0.; 3] }),
                if j % 2 == 1 { perp } else { [0.; 3] },
            );
            source_gap = source_gap.max(norm(sub(*p, ideal)));
        }
    }
    if source_gap > GAP || !source_gap.is_finite() {
        return Err(VariableBlendError::UnsupportedSource);
    }
    let cos = dot(dirs[0], dirs[1]);
    let sin = norm(cross(dirs[0], dirs[1]));
    if sin < 1e-3 || !(-1.0..1.0).contains(&cos) {
        return Err(VariableBlendError::DegenerateEdge);
    }
    let factor = (1. + cos) / sin;
    let w = ((1. - cos) * 0.5).sqrt();
    let max_radius = law.poles.iter().copied().fold(0., f64::max);
    let min_radius = law.poles.iter().copied().fold(f64::INFINITY, f64::min);
    if min_radius * factor < 1e-6
        || widths
            .iter()
            .any(|width| max_radius * factor >= *width - GAP)
    {
        return Err(VariableBlendError::OutsideSupport);
    }
    let [lo, hi] = law.axis.domain();
    let degree = law.axis.degree();
    let knots = law.axis.knots();
    let mut poles = Vec::new();
    let mut weights = Vec::new();
    for (j, r) in law.poles.iter().enumerate() {
        let greville = knots[j + 1..=j + degree].iter().sum::<f64>() / degree as f64;
        let z = add(origin, scale(edge, (greville - lo) / (hi - lo)));
        poles.extend([
            add(z, scale(dirs[0], factor * r)),
            z,
            add(z, scale(dirs[1], factor * r)),
        ]);
        weights.extend([1., w, 1.]);
    }
    let surface = Surface::new(
        Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).map_err(|_| VariableBlendError::Numerical)?,
        law.axis.clone(),
        poles,
        weights,
    )
    .map_err(|_| VariableBlendError::Numerical)?;
    Ok(VariableAngleBlend {
        surface,
        source: [sources[0].clone(), sources[1].clone()],
        law: law.clone(),
        u_domains: sources.map(|s| s.axes().0.domain()),
        v_domains: sources.map(|s| s.axes().1.domain()),
        reverse,
        widths,
        contact_factor: factor,
        source_pole_gap_mm: source_gap,
    })
}
