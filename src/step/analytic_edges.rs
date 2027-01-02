//! Bounded elementary geometry and edge topology profile.
//! ISO 10303-42 analytic parameterizations; native mm/radians.
use super::{
    enumeration, invalid, list, name, number, reference, Placement, StepError, StepFile, Value,
};
use crate::nurbs::{Axis, IsoCurve};
use crate::{distance, Error, Jet, Point};
use std::collections::BTreeSet;
use std::f64::consts::{FRAC_PI_2, TAU};

mod circle_certificate;
mod circular_planar_face;
pub use circular_planar_face::{
    CircularPlanarArcSource, CircularPlanarStepFace, MultiCircularPlanarStepFace,
};
mod mixed_shell;
pub use mixed_shell::{
    StepFaceEdgeUse, StepSeamReport, StepShellEdge, StepShellFace, TopologicalStepShell,
};
mod planar_faces;
mod rational_faces;
pub use planar_faces::{
    export_box, export_orthogonal, PlanarStepEdge, PlanarStepFace, PlanarStepShell,
};
pub use rational_faces::{NurbsStepFace, NurbsStepPcurve};

const ENDPOINT_MM: f64 = 1e-8;
const MAX_LOOP_EDGES: usize = 256;

fn positive(x: f64, id: u64) -> Result<f64, StepError> {
    if !x.is_finite() || x <= 0.0 {
        return Err(invalid(id));
    }
    Ok(x)
}

fn boolean(v: &Value, id: u64) -> Result<bool, StepError> {
    match enumeration(v, id)? {
        "T" => Ok(true),
        "F" => Ok(false),
        _ => Err(invalid(id)),
    }
}

fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}

fn vector(p: &Placement, x: f64, y: f64, z: f64) -> Point {
    std::array::from_fn(|k| x * p.x[k] + y * p.y[k] + z * p.z[k])
}

fn trig(t: f64) -> ([f64; 4], [f64; 4]) {
    let (s, c) = t.sin_cos();
    ([c, -s, -c, s], [s, c, -s, -c])
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum SurfaceKind {
    Plane,
    Cylinder(f64),
    Cone { radius: f64, slope: f64 },
    Sphere(f64),
    Torus { major: f64, minor: f64 },
}

/// Untrimmed elementary support, normalized to native mm and radians.
/// Parameters of planar and axial directions are in mm. Not a NURBS fit.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AnalyticSurface {
    placement: Placement,
    kind: SurfaceKind,
}

impl AnalyticSurface {
    pub fn placement(&self) -> &Placement {
        &self.placement
    }

    pub fn jet(&self, u: f64, v: f64, order: usize) -> Result<Jet, StepError> {
        if order > 3 || !u.is_finite() || !v.is_finite() {
            return Err(Error::InvalidInput.into());
        }
        let p = &self.placement;
        let mut out = [[[0.0; 3]; 4]; 4];
        if self.kind == SurfaceKind::Plane {
            out[0][0] = p.transform([u, v, 0.0])?;
            if order > 0 {
                out[1][0] = p.x;
                out[0][1] = p.y;
            }
            return Ok(out);
        }
        if !(0.0..=TAU).contains(&u) {
            return Err(Error::InvalidInput.into());
        }
        let (cu, su) = trig(u);
        let (r, z) = match self.kind {
            SurfaceKind::Cylinder(r) => ([r, 0.0, 0.0, 0.0], [v, 1.0, 0.0, 0.0]),
            SurfaceKind::Cone { radius, slope } => {
                let r = radius + v * slope;
                if !r.is_finite() || r <= 0.0 {
                    return Err(Error::Singular.into());
                }
                ([r, slope, 0.0, 0.0], [v, 1.0, 0.0, 0.0])
            }
            SurfaceKind::Sphere(radius) => {
                // Pole positions are valid, but the UV Jacobian is singular.
                if !(-FRAC_PI_2..=FRAC_PI_2).contains(&v) {
                    return Err(Error::InvalidInput.into());
                }
                if v.abs() == FRAC_PI_2 && order > 0 {
                    return Err(Error::Singular.into());
                }
                if v.abs() == FRAC_PI_2 {
                    out[0][0] = p.transform([0.0, 0.0, radius * v.signum()])?;
                    return Ok(out);
                }
                let (c, s) = trig(v);
                (c.map(|x| radius * x), s.map(|x| radius * x))
            }
            SurfaceKind::Torus { major, minor } => {
                if !(0.0..=TAU).contains(&v) {
                    return Err(Error::InvalidInput.into());
                }
                let (c, s) = trig(v);
                let mut r = c.map(|x| minor * x);
                r[0] += major;
                (r, s.map(|x| minor * x))
            }
            SurfaceKind::Plane => return Err(Error::InvalidInput.into()),
        };
        for (a, row) in out.iter_mut().enumerate().take(order + 1) {
            for (b, q) in row.iter_mut().enumerate().take(order + 1 - a) {
                let zz = if a == 0 { z[b] } else { 0.0 };
                *q = if a + b == 0 {
                    p.transform([r[b] * cu[a], r[b] * su[a], zz])?
                } else {
                    vector(p, r[b] * cu[a], r[b] * su[a], zz)
                };
            }
        }
        if !out.iter().flatten().flatten().all(|x| x.is_finite()) {
            return Err(Error::Singular.into());
        }
        Ok(out)
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum CurveKind {
    Line {
        origin: Point,
        direction: Point,
        magnitude: f64,
    },
    Ellipse {
        placement: Placement,
        major: f64,
        minor: f64,
    },
}

/// Native analytic curve. LINE parameter follows the original VECTOR
/// magnitude (dimensionless t), conics use radians.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AnalyticCurve {
    kind: CurveKind,
}

impl AnalyticCurve {
    pub fn jet(&self, t: f64, order: usize) -> Result<[Point; 4], StepError> {
        if order > 3 || !t.is_finite() {
            return Err(Error::InvalidInput.into());
        }
        let mut out = [[0.0; 3]; 4];
        match self.kind {
            CurveKind::Line {
                origin,
                direction,
                magnitude,
            } => {
                let step = direction.map(|x| x * magnitude);
                out[0] = std::array::from_fn(|k| origin[k] + t * step[k]);
                if order > 0 {
                    out[1] = step;
                }
            }
            CurveKind::Ellipse {
                placement,
                major,
                minor,
            } => {
                if !(0.0..=TAU).contains(&t) {
                    return Err(Error::InvalidInput.into());
                }
                let (c, s) = trig(t);
                out[0] = placement.transform([major * c[0], minor * s[0], 0.0])?;
                for (k, p) in out.iter_mut().enumerate().take(order + 1).skip(1) {
                    *p = vector(&placement, major * c[k], minor * s[k], 0.0);
                }
            }
        }
        if !out.iter().flatten().all(|x| x.is_finite()) {
            return Err(Error::Singular.into());
        }
        Ok(out)
    }

    // Direct CIRCLE only. The ordered endpoints determine one directed
    // sweep, with a shared vertex identity explicitly denoting one turn.
    fn circle_parameter(&self, p: Point, id: u64) -> Result<f64, StepError> {
        let CurveKind::Ellipse {
            placement,
            major,
            minor,
        } = self.kind
        else {
            return Err(StepError::UnsupportedEntity(id));
        };
        if major != minor || major <= ENDPOINT_MM {
            return Err(StepError::UnsupportedEntity(id));
        }
        let d = std::array::from_fn(|k| p[k] - placement.origin[k]);
        let xy = [dot(d, placement.x), dot(d, placement.y)];
        if !xy.iter().all(|x| x.is_finite()) || xy[0].hypot(xy[1]) <= ENDPOINT_MM {
            return Err(StepError::UnsupportedEntity(id));
        }
        let t = xy[1].atan2(xy[0]).rem_euclid(TAU);
        let gap = distance(self.jet(t, 0)?[0], p);
        if !gap.is_finite() || gap > ENDPOINT_MM {
            // Keep the original unsupported direct-circle mismatch profile.
            return Err(StepError::UnsupportedEntity(id));
        }
        Ok(t)
    }

    /// Exact rational quadratic geometric representation of the directed
    /// arc, using at most four positive-weight conic spans. Its local spline
    /// parameter is not the original analytic angle.
    fn rational_circle(&self, [a, b]: [f64; 2], closed: bool) -> Result<IsoCurve, StepError> {
        let CurveKind::Ellipse {
            placement,
            major,
            minor,
        } = self.kind
        else {
            return Err(Error::InvalidInput.into());
        };
        if major != minor {
            return Err(Error::InvalidInput.into());
        }
        let dt = b - a;
        let n = (dt.abs() / FRAC_PI_2).ceil().clamp(1., 4.) as usize;
        let mut knots = vec![0.; 3];
        let mut poles = vec![self.jet(a.rem_euclid(TAU), 0)?[0]];
        let mut weights = vec![1.];
        for i in 0..n {
            let lo = a + dt * i as f64 / n as f64;
            let hi = if i + 1 == n {
                b
            } else {
                a + dt * (i + 1) as f64 / n as f64
            };
            let mid = lo + (hi - lo) / 2.;
            let weight = ((hi - lo) / 2.).cos();
            if !weight.is_finite() || weight <= 0. {
                return Err(Error::Singular.into());
            }
            let (sin, cos) = mid.sin_cos();
            poles.push(placement.transform([major * cos / weight, major * sin / weight, 0.])?);
            weights.push(weight);
            poles.push(if closed && i + 1 == n {
                poles[0]
            } else {
                self.jet(hi.rem_euclid(TAU), 0)?[0]
            });
            weights.push(1.);
            if i + 1 != n {
                knots.extend([(i + 1) as f64 / n as f64; 2]);
            }
        }
        knots.extend([1.; 3]);
        let curve = IsoCurve::new(Axis::new(2, knots)?, poles, weights)?;
        circle_certificate::certify(&curve, &placement, major, dt > 0.)?;
        Ok(curve)
    }

    fn line_parameter(&self, p: Point) -> Result<f64, StepError> {
        let CurveKind::Line {
            origin,
            direction,
            magnitude,
        } = self.kind
        else {
            return Err(Error::InvalidInput.into());
        };
        let delta = std::array::from_fn(|k| p[k] - origin[k]);
        let t = dot(delta, direction) / magnitude;
        let q = self.jet(t, 0)?[0];
        if distance(q, p) > ENDPOINT_MM || !distance(q, p).is_finite() {
            return Err(Error::ConstraintViolation.into());
        }
        Ok(t)
    }
}

impl StepFile {
    fn require_radians(&self) -> Result<(), StepError> {
        let mut found = false;
        for e in self.entities.values() {
            if let Some(a) = e.component("GLOBAL_UNIT_ASSIGNED_CONTEXT") {
                let [units] = a else {
                    return Err(invalid(e.id));
                };
                let mut count = 0;
                for u in list(units, e.id)? {
                    let id = reference(u, e.id)?;
                    let unit = self.entity(id)?;
                    if unit.component("PLANE_ANGLE_UNIT").is_none() {
                        continue;
                    }
                    count += 1;
                    if unit.components.len() != 3
                        || unit.component("PLANE_ANGLE_UNIT") != Some(&[][..])
                        || unit.component("NAMED_UNIT") != Some(&[Value::Derived][..])
                        || unit.component("SI_UNIT")
                            != Some(&[Value::Omitted, Value::Enum("RADIAN".into())][..])
                    {
                        return Err(StepError::UnsupportedEntity(id));
                    }
                }
                if count != 1 {
                    return Err(StepError::AmbiguousUnits);
                }
                found = true;
            }
        }
        if !found {
            return Err(StepError::AmbiguousUnits);
        }
        Ok(())
    }

    pub fn analytic_surface(&self, id: u64) -> Result<AnalyticSurface, StepError> {
        let e = self.entity(id)?;
        let c = e.components.first().ok_or(invalid(id))?;
        let count = match c.name.as_str() {
            "PLANE" => 2,
            "CYLINDRICAL_SURFACE" | "SPHERICAL_SURFACE" => 3,
            "CONICAL_SURFACE" | "TOROIDAL_SURFACE" => 4,
            _ => return Err(StepError::UnsupportedEntity(id)),
        };
        let a = e.simple(&c.name, count)?;
        name(&a[0], id)?;
        let placement = self.placement(reference(&a[1], id)?)?;
        let scale = self.length_scale_mm()?;
        let length = |index: usize| positive(number(&a[index], id)? * scale, id);
        let kind = match c.name.as_str() {
            "PLANE" => SurfaceKind::Plane,
            "CYLINDRICAL_SURFACE" => SurfaceKind::Cylinder(length(2)?),
            "SPHERICAL_SURFACE" => SurfaceKind::Sphere(length(2)?),
            "CONICAL_SURFACE" => {
                self.require_radians()?;
                let alpha = number(&a[3], id)?;
                if alpha <= 0.0 || alpha >= FRAC_PI_2 {
                    return Err(invalid(id));
                }
                SurfaceKind::Cone {
                    radius: length(2)?,
                    slope: alpha.tan(),
                }
            }
            "TOROIDAL_SURFACE" => {
                let (major, minor) = (length(2)?, length(3)?);
                if major <= minor {
                    return Err(StepError::UnsupportedEntity(id));
                }
                SurfaceKind::Torus { major, minor }
            }
            _ => return Err(StepError::UnsupportedEntity(id)),
        };
        Ok(AnalyticSurface { placement, kind })
    }

    pub fn analytic_curve(&self, id: u64) -> Result<AnalyticCurve, StepError> {
        let e = self.entity(id)?;
        let c = e.components.first().ok_or(invalid(id))?;
        let kind = match c.name.as_str() {
            "LINE" => {
                let a = e.simple("LINE", 3)?;
                name(&a[0], id)?;
                let origin = self.point(reference(&a[1], id)?)?;
                let vid = reference(&a[2], id)?;
                let v = self.entity(vid)?.simple("VECTOR", 3)?;
                name(&v[0], vid)?;
                let direction = self.direction(reference(&v[1], vid)?)?;
                let magnitude = positive(number(&v[2], vid)? * self.length_scale_mm()?, vid)?;
                CurveKind::Line {
                    origin,
                    direction,
                    magnitude,
                }
            }
            "CIRCLE" | "ELLIPSE" => {
                let circle = c.name == "CIRCLE";
                let a = e.simple(&c.name, if circle { 3 } else { 4 })?;
                name(&a[0], id)?;
                let placement = self.placement(reference(&a[1], id)?)?;
                let scale = self.length_scale_mm()?;
                let major = positive(number(&a[2], id)? * scale, id)?;
                let minor = if circle {
                    major
                } else {
                    positive(number(&a[3], id)? * scale, id)?
                };
                if major < minor {
                    return Err(invalid(id));
                }
                CurveKind::Ellipse {
                    placement,
                    major,
                    minor,
                }
            }
            _ => return Err(StepError::UnsupportedEntity(id)),
        };
        Ok(AnalyticCurve { kind })
    }

    pub fn vertex(&self, id: u64) -> Result<StepVertex, StepError> {
        let a = self.entity(id)?.simple("VERTEX_POINT", 2)?;
        name(&a[0], id)?;
        Ok(StepVertex {
            id,
            point: self.point(reference(&a[1], id)?)?,
        })
    }

    /// Admit LINE and complete clamped spline support between distinct
    /// vertices, plus direct CIRCLE edges with directed analytic sweep.
    /// A full turn requires one shared vertex identity. No arbitrary
    /// periodic branch guessing, pcurve reconstruction or endpoint snapping.
    pub fn edge(&self, id: u64) -> Result<StepEdge, StepError> {
        let a = self.entity(id)?.simple("EDGE_CURVE", 5)?;
        name(&a[0], id)?;
        let start = self.vertex(reference(&a[1], id)?)?;
        let end = self.vertex(reference(&a[2], id)?)?;
        let gap = distance(start.point, end.point);
        let cid = reference(&a[3], id)?;
        let direct_circle = self.entity(cid)?.component("CIRCLE").is_some();
        let closed = start.id == end.id;
        if !gap.is_finite() || (closed && !direct_circle) || (!closed && gap <= ENDPOINT_MM) {
            return Err(invalid(id));
        }
        let sense = boolean(&a[4], id)?;
        let (geometry_id, pcurves) = if self.entity(cid)?.component("SURFACE_CURVE").is_some() {
            self.surface_curve_refs(cid)?
        } else {
            (cid, Vec::new())
        };
        let e = self.entity(geometry_id)?;
        let (curve, params) = if e.component("LINE").is_some() {
            let line = self.analytic_curve(geometry_id)?;
            let params = [
                line.line_parameter(start.point)?,
                line.line_parameter(end.point)?,
            ];
            (EdgeGeometry::Line(line), params)
        } else if direct_circle {
            let circle = self.analytic_curve(geometry_id)?;
            let a = circle.circle_parameter(start.point, cid)?;
            let b = circle.circle_parameter(end.point, cid)?;
            let sweep = if closed {
                if sense {
                    TAU
                } else {
                    -TAU
                }
            } else if sense {
                (b - a).rem_euclid(TAU)
            } else {
                -(a - b).rem_euclid(TAU)
            };
            if !sweep.is_finite() || sweep == 0. || (!closed && sweep.abs() >= TAU) {
                return Err(invalid(id));
            }
            let params = [a, a + sweep];
            let rational = circle.rational_circle(params, closed)?;
            (
                EdgeGeometry::Circle {
                    analytic: circle,
                    rational,
                },
                params,
            )
        } else if e.component("B_SPLINE_CURVE_WITH_KNOTS").is_some() {
            let spline = self.curve(geometry_id)?;
            let mut params = spline.axis().domain();
            if !sense {
                params.reverse();
            }
            (EdgeGeometry::Spline(spline), params)
        } else {
            return Err(StepError::UnsupportedEntity(cid));
        };
        let dt = params[1] - params[0];
        if !dt.is_finite() || dt == 0.0 || (dt > 0.0) != sense {
            return Err(invalid(id));
        }
        let edge = StepEdge {
            id,
            curve_id: cid,
            vertices: [start, end],
            params,
            curve,
        };
        for (t, v) in [0.0, 1.0].into_iter().zip(edge.vertices) {
            let q = edge.jet(t, 0)?[0];
            let gap = distance(q, v.point);
            if !gap.is_finite() || gap > ENDPOINT_MM {
                return Err(Error::ConstraintViolation.into());
            }
        }
        for id in pcurves {
            let pc = self.entity(id)?.simple("PCURVE", 3)?;
            let surface = self.entity(reference(&pc[1], id)?)?;
            if surface.component("B_SPLINE_SURFACE_WITH_KNOTS").is_some() {
                self.explicit_nurbs_pcurve(id, &edge)?;
            } else {
                self.explicit_pcurve(id, &edge)?;
            }
        }
        Ok(edge)
    }

    pub fn oriented_edge(&self, id: u64) -> Result<OrientedStepEdge, StepError> {
        let a = self.entity(id)?.simple("ORIENTED_EDGE", 5)?;
        name(&a[0], id)?;
        if a[1] != Value::Derived || a[2] != Value::Derived {
            return Err(invalid(id));
        }
        Ok(OrientedStepEdge {
            id,
            edge: self.edge(reference(&a[3], id)?)?,
            forward: boolean(&a[4], id)?,
        })
    }

    /// Restricted simple combinatorial loop, not a face or a
    /// geometric non-self-intersection certificate. IDs must close
    /// exactly; distinct coincident vertices are not automatically sewn.
    pub fn edge_loop(&self, id: u64) -> Result<StepEdgeLoop, StepError> {
        let a = self.entity(id)?.simple("EDGE_LOOP", 2)?;
        name(&a[0], id)?;
        let refs = list(&a[1], id)?;
        if !(1..=MAX_LOOP_EDGES).contains(&refs.len()) {
            return Err(invalid(id));
        }
        let mut edges = Vec::with_capacity(refs.len());
        let mut edge_ids = BTreeSet::new();
        let mut starts = BTreeSet::new();
        for v in refs {
            let e = self.oriented_edge(reference(v, id)?)?;
            if !edge_ids.insert(e.edge_id()) || !starts.insert(e.vertices()[0]) {
                return Err(invalid(id));
            }
            edges.push(e);
        }
        for (a, b) in edges.iter().zip(edges.iter().cycle().skip(1)) {
            if a.vertices()[1] != b.vertices()[0] {
                return Err(Error::ConstraintViolation.into());
            }
        }
        // Short loops are admitted only when their geometry proves exactly
        // one direct circle: one same-vertex full turn or two directed
        // complementary arcs on the same native circle frame. The existing
        // three-plus-edge combinatorial profile remains unchanged.
        match edges.as_slice() {
            [e] if !matches!(e.edge.curve, EdgeGeometry::Circle { .. })
                || e.vertices()[0] != e.vertices()[1] =>
            {
                return Err(invalid(id))
            }
            [a, b] => {
                let (
                    EdgeGeometry::Circle { analytic: ca, .. },
                    EdgeGeometry::Circle { analytic: cb, .. },
                ) = (&a.edge.curve, &b.edge.curve)
                else {
                    return Err(invalid(id));
                };
                let positive =
                    |e: &OrientedStepEdge| (e.edge.params[1] > e.edge.params[0]) == e.forward;
                if ca != cb || a.vertices()[0] == a.vertices()[1] || positive(a) != positive(b) {
                    return Err(invalid(id));
                }
            }
            _ => {}
        }
        Ok(StepEdgeLoop { id, edges })
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StepVertex {
    id: u64,
    point: Point,
}
impl StepVertex {
    pub fn id(&self) -> u64 {
        self.id
    }
    pub fn point(&self) -> Point {
        self.point
    }
}

#[derive(Clone, Debug, PartialEq)]
enum EdgeGeometry {
    Line(AnalyticCurve),
    Spline(IsoCurve),
    Circle {
        analytic: AnalyticCurve,
        rational: IsoCurve,
    },
}

#[derive(Clone, Debug, PartialEq)]
pub struct StepEdge {
    id: u64,
    curve_id: u64,
    vertices: [StepVertex; 2],
    params: [f64; 2],
    curve: EdgeGeometry,
}
impl StepEdge {
    pub fn id(&self) -> u64 {
        self.id
    }
    pub fn curve_id(&self) -> u64 {
        self.curve_id
    }
    pub fn vertices(&self) -> [u64; 2] {
        self.vertices.map(|v| v.id)
    }
    pub fn parameters(&self) -> [f64; 2] {
        self.params
    }

    /// Native exact rational circular arc in the edge's direction and
    /// local clamped spline parameter [0,1], if this is a direct CIRCLE.
    /// `jet` retains analytic angle parameterization; their geometric loci
    /// agree, not their equal-fraction parameters inside each conic span.
    pub fn rational_circle(&self) -> Option<&IsoCurve> {
        match &self.curve {
            EdgeGeometry::Circle { rational, .. } => Some(rational),
            _ => None,
        }
    }

    /// Normalized topological parameter s in [0,1]. Derivatives include
    /// the signed affine map to the underlying native curve parameter.
    pub fn jet(&self, s: f64, order: usize) -> Result<[Point; 4], StepError> {
        if order > 3 || !(0.0..=1.0).contains(&s) {
            return Err(Error::InvalidInput.into());
        }
        let [a, b] = self.params;
        let dt = b - a;
        let t = if s == 0.0 {
            a
        } else if s == 1.0 {
            b
        } else {
            a + s * dt
        };
        let mut j = match &self.curve {
            EdgeGeometry::Line(line) => line.jet(t, order)?,
            EdgeGeometry::Spline(spline) => spline.jet_ordered(t, order)?,
            EdgeGeometry::Circle { analytic, .. } => analytic.jet(t.rem_euclid(TAU), order)?,
        };
        for (k, p) in j.iter_mut().enumerate().take(order + 1).skip(1) {
            *p = p.map(|x| x * dt.powi(k as i32));
        }
        if !j.iter().flatten().all(|x| x.is_finite()) {
            return Err(Error::Singular.into());
        }
        Ok(j)
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct OrientedStepEdge {
    id: u64,
    edge: StepEdge,
    forward: bool,
}
impl OrientedStepEdge {
    pub fn id(&self) -> u64 {
        self.id
    }
    pub fn edge_id(&self) -> u64 {
        self.edge.id()
    }
    pub fn vertices(&self) -> [u64; 2] {
        let mut v = self.edge.vertices();
        if !self.forward {
            v.reverse();
        }
        v
    }
    pub fn jet(&self, s: f64, order: usize) -> Result<[Point; 4], StepError> {
        if !(0.0..=1.0).contains(&s) {
            return Err(Error::InvalidInput.into());
        }
        let mut j = self
            .edge
            .jet(if self.forward { s } else { 1.0 - s }, order)?;
        if !self.forward {
            for p in j.iter_mut().take(order + 1).skip(1).step_by(2) {
                *p = p.map(|x| -x);
            }
        }
        Ok(j)
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct StepEdgeLoop {
    id: u64,
    edges: Vec<OrientedStepEdge>,
}
impl StepEdgeLoop {
    pub fn id(&self) -> u64 {
        self.id
    }
    pub fn edges(&self) -> &[OrientedStepEdge] {
        &self.edges
    }
}
