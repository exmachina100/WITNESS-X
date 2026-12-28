//! Exact analytic supports and restricted, identity-preserving line topology.
use super::{
    enum_is, list, num, positive, reference, unit_vector, Placement, StepError, StepFile, Value, R,
};
use crate::trim::{TrimDomain, TrimLocation};
use crate::Point;
use std::collections::{BTreeMap, BTreeSet};

const EDGE_GAP_MM: f64 = 0.001;

#[derive(Clone, Debug)]
enum Support {
    Plane,
    Cylinder(f64),
    Sphere(f64),
    Cone(f64, f64),
    RingTorus(f64, f64),
}

/// Native parameters: distances in mm, angles in radians.
/// This is an untrimmed analytic support, not a topological face.
#[derive(Clone, Debug)]
pub struct AnalyticSurface {
    frame: Placement,
    support: Support,
}

impl AnalyticSurface {
    pub fn point(&self, u: f64, v: f64) -> R<Point> {
        if !u.is_finite() || !v.is_finite() {
            return Err(StepError::Malformed);
        }
        let (su, cu) = u.sin_cos();
        let p = match self.support {
            Support::Plane => [u, v, 0.0],
            Support::Cylinder(r) => [r * cu, r * su, v],
            Support::Sphere(r) => {
                if v.abs() > std::f64::consts::FRAC_PI_2 {
                    return Err(StepError::Malformed);
                }
                let (sv, cv) = v.sin_cos();
                [r * cv * cu, r * cv * su, r * sv]
            }
            Support::Cone(r, angle) => {
                let (s, c) = angle.sin_cos();
                let radial = r + v * s;
                if radial <= 0.0 {
                    return Err(StepError::Malformed);
                }
                [radial * cu, radial * su, v * c]
            }
            Support::RingTorus(major, minor) => {
                let (sv, cv) = v.sin_cos();
                let radial = major + minor * cv;
                [radial * cu, radial * su, minor * sv]
            }
        };
        self.frame.transform(p)
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Vertex {
    pub id: u64,
    pub point: Point,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Edge {
    pub id: u64,
    pub start: u64,
    pub end: u64,
    pub geometry: u64,
    pub same_sense: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct OrientedEdge {
    pub id: u64,
    pub edge: u64,
    pub start: u64,
    pub end: u64,
    pub orientation: bool,
}

fn flag(v: &Value) -> R<bool> {
    if enum_is(v, "T") {
        Ok(true)
    } else if enum_is(v, "F") {
        Ok(false)
    } else {
        Err(StepError::Malformed)
    }
}

fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| a[i] - b[i])
}

fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}

fn norm(p: Point) -> f64 {
    p[0].hypot(p[1]).hypot(p[2])
}

impl StepFile {
    pub(super) fn simple(&self, id: u64, name: &str, count: usize) -> R<&[Value]> {
        let e = self.get(id)?;
        if e.components.len() != 1 {
            return Err(StepError::UnsupportedEntity(id));
        }
        let a = e.args(name).ok_or(StepError::UnsupportedEntity(id))?;
        if a.len() != count || !matches!(&a[0], Value::Text(_)) {
            return Err(StepError::Malformed);
        }
        Ok(a)
    }

    // Deliberately restricted to explicitly assigned SI radians.
    fn radians_context(&self) -> R<()> {
        let mut found = false;
        for e in self.entities.values() {
            if let Some(a) = e.args("GLOBAL_UNIT_ASSIGNED_CONTEXT") {
                if a.len() != 1 {
                    return Err(StepError::Malformed);
                }
                let mut local = false;
                for item in list(&a[0])? {
                    let id = reference(item)?;
                    let unit = self.get(id)?;
                    if unit.args("PLANE_ANGLE_UNIT").is_some() {
                        let si = unit
                            .args("SI_UNIT")
                            .ok_or(StepError::UnsupportedEntity(id))?;
                        if local
                            || si.len() != 2
                            || si[0] != Value::Omitted
                            || !enum_is(&si[1], "RADIAN")
                        {
                            return Err(StepError::AmbiguousUnits);
                        }
                        local = true;
                    }
                }
                if !local {
                    return Err(StepError::AmbiguousUnits);
                }
                found = true;
            }
        }
        if found {
            Ok(())
        } else {
            Err(StepError::AmbiguousUnits)
        }
    }

    pub fn analytic_surface(&self, id: u64) -> R<AnalyticSurface> {
        let e = self.get(id)?;
        if e.components.len() != 1 {
            return Err(StepError::UnsupportedEntity(id));
        }
        let name = e.components[0].name.as_str();
        let scale = self.length_scale_mm()?;
        let count = match name {
            "PLANE" => 2,
            "CYLINDRICAL_SURFACE" | "SPHERICAL_SURFACE" => 3,
            "CONICAL_SURFACE" | "TOROIDAL_SURFACE" => 4,
            _ => return Err(StepError::UnsupportedEntity(id)),
        };
        let a = self.simple(id, name, count)?;
        let radius = |v: &Value| positive(num(v)? * scale);
        let support = match name {
            "PLANE" => Support::Plane,
            "CYLINDRICAL_SURFACE" => Support::Cylinder(radius(&a[2])?),
            "SPHERICAL_SURFACE" => Support::Sphere(radius(&a[2])?),
            "CONICAL_SURFACE" => {
                self.radians_context()?;
                let r = num(&a[2])? * scale;
                let angle = num(&a[3])?;
                if !r.is_finite() || r < 0.0 || angle <= 0.0 || angle >= std::f64::consts::FRAC_PI_2
                {
                    return Err(StepError::Malformed);
                }
                Support::Cone(r, angle)
            }
            "TOROIDAL_SURFACE" => {
                let major = radius(&a[2])?;
                let minor = radius(&a[3])?;
                if major <= minor {
                    return Err(StepError::UnsupportedEntity(id));
                }
                Support::RingTorus(major, minor)
            }
            _ => return Err(StepError::UnsupportedEntity(id)),
        };
        Ok(AnalyticSurface {
            frame: self.placement(reference(&a[1])?)?,
            support,
        })
    }

    /// Source rational weight values in native [v][u] order, before normalization.
    pub fn raw_surface_weights(&self, id: u64) -> R<Vec<f64>> {
        let s = self.surface(id)?;
        let (u, v) = s.axes();
        let nu = u.pole_count();
        let nv = v.pole_count();
        let mut out = vec![1.; nu * nv];
        if let Some(a) = self.get(id)?.args("RATIONAL_B_SPLINE_SURFACE") {
            for (i, row) in list(&a[0])?.iter().enumerate() {
                for (j, w) in list(row)?.iter().enumerate() {
                    out[j * nu + i] = num(w)?;
                }
            }
        }
        Ok(out)
    }

    pub fn vertex(&self, id: u64) -> R<Vertex> {
        let a = self.simple(id, "VERTEX_POINT", 2)?;
        Ok(Vertex {
            id,
            point: self.point(reference(&a[1])?)?,
        })
    }

    /// Admit bounded straight lines and restricted full-domain spline edges. No healing.
    pub fn edge(&self, id: u64) -> R<Edge> {
        let a = self.simple(id, "EDGE_CURVE", 5)?;
        let start = reference(&a[1])?;
        let end = reference(&a[2])?;
        let geometry = reference(&a[3])?;
        let same_sense = flag(&a[4])?;
        if start == end {
            return Err(StepError::Malformed);
        }
        let p = self.vertex(start)?.point;
        let q = self.vertex(end)?.point;
        let support = self.edge_support_id(geometry)?;
        if self
            .get(support)?
            .args("B_SPLINE_CURVE_WITH_KNOTS")
            .is_some()
        {
            self.validate_spline_edge(
                support,
                p,
                q,
                same_sense,
                self.get(geometry)?.args("SURFACE_CURVE").is_some(),
            )?;
            return Ok(Edge {
                id,
                start,
                end,
                geometry,
                same_sense,
            });
        }
        let line = self.simple(support, "LINE", 3)?;
        let origin = self.point(reference(&line[1])?)?;
        let vector_id = reference(&line[2])?;
        let vector = self.simple(vector_id, "VECTOR", 3)?;
        positive(num(&vector[2])? * self.length_scale_mm()?)?;
        let direction = unit_vector(self.xyz(reference(&vector[1])?, "DIRECTION", 1.)?)?;
        let parameter = |x: Point| -> R<f64> {
            // Bound coordinate magnitude to avoid accepting a sub-mm test at
            // a scale where floating-point cancellation is uncontrolled.
            if x.into_iter().chain(origin).any(|v| v.abs() > 1e9) {
                return Err(StepError::Limit);
            }
            let d = sub(x, origin);
            let t = dot(d, direction);
            let residual = norm(sub(d, direction.map(|v| v * t)));
            if !t.is_finite() || !residual.is_finite() || residual > EDGE_GAP_MM {
                return Err(StepError::Malformed);
            }
            Ok(t)
        };
        let tp = parameter(p)?;
        let tq = parameter(q)?;
        if (tq - tp).abs() <= EDGE_GAP_MM || (tq > tp) != same_sense {
            return Err(StepError::Malformed);
        }
        Ok(Edge {
            id,
            start,
            end,
            geometry,
            same_sense,
        })
    }

    pub fn oriented_edge(&self, id: u64) -> R<OrientedEdge> {
        let a = self.simple(id, "ORIENTED_EDGE", 5)?;
        if a[1] != Value::Derived || a[2] != Value::Derived {
            return Err(StepError::Malformed);
        }
        let edge = self.edge(reference(&a[3])?)?;
        let orientation = flag(&a[4])?;
        let (start, end) = if orientation {
            (edge.start, edge.end)
        } else {
            (edge.end, edge.start)
        };
        Ok(OrientedEdge {
            id,
            edge: edge.id,
            start,
            end,
            orientation,
        })
    }

    /// Check oriented incidence by identity, not distance or implicit welding.
    /// Only simple cycles with at least three distinct edges are admitted.
    pub fn edge_loop(&self, id: u64) -> R<Vec<OrientedEdge>> {
        let a = self.simple(id, "EDGE_LOOP", 2)?;
        let items = list(&a[1])?;
        if !(3..=4096).contains(&items.len()) {
            return Err(StepError::Limit);
        }
        let mut edges = Vec::with_capacity(items.len());
        let mut seen_edges = BTreeSet::new();
        let mut seen_vertices = BTreeSet::new();
        for item in items {
            let edge = self.oriented_edge(reference(item)?)?;
            if !seen_edges.insert(edge.edge) || !seen_vertices.insert(edge.start) {
                return Err(StepError::Malformed);
            }
            edges.push(edge);
        }
        if edges
            .iter()
            .zip(edges.iter().cycle().skip(1))
            .any(|(a, b)| a.end != b.start)
        {
            return Err(StepError::Malformed);
        }
        Ok(edges)
    }
}

// Tighter geometric agreement is required before converting a face boundary
// into a planar UV segment. This is not a healing tolerance.
const FACE_GAP_MM: f64 = 1e-9;

#[derive(Clone, Debug)]
struct FaceEdge {
    edge: OrientedEdge,
    a: [f64; 2],
    b: [f64; 2],
}

#[derive(Clone, Debug)]
pub struct PlanarFace {
    id: u64,
    support_id: u64,
    same_sense: bool,
    support: AnalyticSurface,
    domain: TrimDomain,
    edges: BTreeMap<u64, FaceEdge>,
}

impl PlanarFace {
    pub fn id(&self) -> u64 {
        self.id
    }
    pub fn support_id(&self) -> u64 {
        self.support_id
    }
    pub fn same_sense(&self) -> bool {
        self.same_sense
    }
    pub fn domain(&self) -> &TrimDomain {
        &self.domain
    }
    pub fn normal(&self) -> Point {
        self.support
            .frame
            .z
            .map(|x| if self.same_sense { x } else { -x })
    }
    pub fn point(&self, u: f64, v: f64) -> R<Point> {
        if self.domain.classify([u, v])? == TrimLocation::Outside {
            return Err(StepError::Malformed);
        }
        self.support.point(u, v)
    }
    /// Derived exact affine planar pcurve in face-bound traversal direction.
    pub fn boundary_uv(&self, edge: u64, t: f64) -> R<[f64; 2]> {
        if !(0.0..=1.0).contains(&t) {
            return Err(StepError::Malformed);
        }
        let e = self
            .edges
            .get(&edge)
            .ok_or(StepError::MissingReference(edge))?;
        Ok(std::array::from_fn(|i| e.a[i] + t * (e.b[i] - e.a[i])))
    }
    pub fn boundary_point(&self, edge: u64, t: f64) -> R<Point> {
        let [u, v] = self.boundary_uv(edge, t)?;
        self.support.point(u, v)
    }
}

/// Combinatorial planar shell evidence, not geometric solid certification.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PlanarShellReport {
    pub closed: bool,
    pub face_count: usize,
    pub edge_count: usize,
    pub boundary_edges: usize,
}

impl StepFile {
    fn validate_spline_edge(
        &self,
        geometry: u64,
        start: Point,
        end: Point,
        sense: bool,
        matched_uv: bool,
    ) -> R<()> {
        let c = self.curve(geometry)?;
        let axis = c.axis();
        let n = axis.pole_count();
        // Positive weights and a strictly monotone projected single-span
        // control polygon give an injective regular chord coordinate.
        // Multi-span edges require separately validated wrapped UV composition.
        if n != axis.degree() + 1 && !matched_uv {
            return Err(StepError::UnsupportedEntity(geometry));
        }
        let poles = &c.surface.poles()[..n];
        if poles
            .iter()
            .flatten()
            .chain(start.iter())
            .chain(end.iter())
            .any(|x| x.abs() > 1e6)
        {
            return Err(StepError::Limit);
        }
        let a = poles[0];
        let b = poles[n - 1];
        let chord = unit_vector(sub(b, a))?;
        let (p, q) = if sense { (start, end) } else { (end, start) };
        if norm(sub(p, a)) > FACE_GAP_MM || norm(sub(q, b)) > FACE_GAP_MM {
            return Err(StepError::Malformed);
        }
        if poles
            .windows(2)
            .any(|w| dot(sub(w[1], w[0]), chord) <= FACE_GAP_MM)
        {
            return Err(StepError::Malformed);
        }
        Ok(())
    }

    /// Source parameter domain for an admitted full-domain spline edge.
    pub fn edge_curve_domain(&self, id: u64) -> R<[f64; 2]> {
        let e = self.edge(id)?;
        Ok(self
            .curve(self.edge_support_id(e.geometry)?)?
            .axis()
            .domain())
    }

    /// Evaluate on the source support, oriented from topological start to end.
    pub fn edge_point(&self, id: u64, t: f64) -> R<Point> {
        if !(0.0..=1.0).contains(&t) {
            return Err(StepError::Malformed);
        }
        let e = self.edge(id)?;
        let support = self.edge_support_id(e.geometry)?;
        if self
            .get(support)?
            .args("B_SPLINE_CURVE_WITH_KNOTS")
            .is_some()
        {
            let c = self.curve(support)?;
            let [a, b] = c.axis().domain();
            let t = if e.same_sense { t } else { 1.0 - t };
            let u = if t == 1.0 { b } else { a + t * (b - a) };
            return Ok(c.jet(u)?[0]);
        }
        let line = self.simple(e.geometry, "LINE", 3)?;
        let origin = self.point(reference(&line[1])?)?;
        let vector = self.simple(reference(&line[2])?, "VECTOR", 3)?;
        let d = unit_vector(self.xyz(reference(&vector[1])?, "DIRECTION", 1.)?)?;
        let a = dot(sub(self.vertex(e.start)?.point, origin), d);
        let b = dot(sub(self.vertex(e.end)?.point, origin), d);
        let s = a + t * (b - a);
        let q = std::array::from_fn(|i| origin[i] + s * d[i]);
        if q.iter().all(|x| x.is_finite()) {
            Ok(q)
        } else {
            Err(StepError::Malformed)
        }
    }

    pub fn oriented_edge_point(&self, id: u64, t: f64) -> R<Point> {
        if !(0.0..=1.0).contains(&t) {
            return Err(StepError::Malformed);
        }
        let e = self.oriented_edge(id)?;
        self.edge_point(e.edge, if e.orientation { t } else { 1.0 - t })
    }

    pub fn planar_face(&self, id: u64) -> R<PlanarFace> {
        let a = self.simple(id, "ADVANCED_FACE", 4)?;
        let support_id = reference(&a[2])?;
        let support = self.analytic_surface(support_id)?;
        if !matches!(support.support, Support::Plane) {
            return Err(StepError::UnsupportedEntity(id));
        }
        let same_sense = flag(&a[3])?;
        let items = list(&a[1])?;
        if items.is_empty() || items.len() > 32 {
            return Err(StepError::Limit);
        }
        let frame = &support.frame;
        let uv = |p: Point| -> R<[f64; 2]> {
            if p.into_iter().chain(frame.origin).any(|v| v.abs() > 1e6) {
                return Err(StepError::Limit);
            }
            let q = sub(p, frame.origin);
            let uv = [dot(q, frame.x), dot(q, frame.y)];
            if norm(sub(p, frame.transform([uv[0], uv[1], 0.])?)) > FACE_GAP_MM {
                return Err(StepError::Malformed);
            }
            Ok(uv)
        };
        let mut outer = None;
        let mut holes = Vec::new();
        let mut edges = BTreeMap::new();
        for item in items {
            let bound_id = reference(item)?;
            let bound = self.get(bound_id)?;
            let is_outer = bound.args("FACE_OUTER_BOUND").is_some();
            let name = if is_outer {
                "FACE_OUTER_BOUND"
            } else {
                "FACE_BOUND"
            };
            let b = self.simple(bound_id, name, 3)?;
            let mut loop_edges = self.edge_loop(reference(&b[1])?)?;
            if !flag(&b[2])? {
                loop_edges.reverse();
                for e in &mut loop_edges {
                    std::mem::swap(&mut e.start, &mut e.end);
                    e.orientation = !e.orientation;
                }
            }
            let mut polygon = Vec::new();
            for e in loop_edges {
                if edges.len() >= 256 {
                    return Err(StepError::Limit);
                }
                let support_id = self.edge(e.edge)?.geometry;
                self.simple(support_id, "LINE", 3)?;
                let start = self.vertex(e.start)?.point;
                let end = self.vertex(e.end)?.point;
                let t = if e.orientation { 0. } else { 1. };
                if norm(sub(self.edge_point(e.edge, t)?, start)) > FACE_GAP_MM
                    || norm(sub(self.edge_point(e.edge, 1. - t)?, end)) > FACE_GAP_MM
                {
                    return Err(StepError::Malformed);
                }
                let a = uv(start)?;
                let b = uv(end)?;
                polygon.push(a);
                if edges.insert(e.edge, FaceEdge { edge: e, a, b }).is_some() {
                    return Err(StepError::Malformed);
                }
            }
            // TrimDomain expects UV outer CCW and holes CW relative to the
            // support; reverse only that normalized view for reversed faces.
            if !same_sense {
                polygon.reverse();
            }
            if is_outer {
                if outer.replace(polygon).is_some() {
                    return Err(StepError::Malformed);
                }
            } else {
                holes.push(polygon);
            }
        }
        let outer = outer.ok_or(StepError::Malformed)?;
        let mut bounds = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
        for p in &outer {
            for i in 0..2 {
                bounds[i][0] = bounds[i][0].min(p[i]);
                bounds[i][1] = bounds[i][1].max(p[i]);
            }
        }
        let domain = TrimDomain::new(bounds, outer, holes)?;
        Ok(PlanarFace {
            id,
            support_id,
            same_sense,
            support,
            domain,
            edges,
        })
    }

    /// Check distinct connected faces and opposite shared-edge incidence.
    /// Does not certify vertex links, inter-face collisions or enclosed volume.
    pub fn planar_shell(&self, id: u64) -> R<PlanarShellReport> {
        let e = self.get(id)?;
        let closed = e.args("CLOSED_SHELL").is_some();
        let name = if closed { "CLOSED_SHELL" } else { "OPEN_SHELL" };
        let a = self.simple(id, name, 2)?;
        let items = list(&a[1])?;
        if items.is_empty() || items.len() > 256 {
            return Err(StepError::Limit);
        }
        let mut faces = BTreeSet::new();
        let mut incidence: BTreeMap<u64, Vec<(u64, bool)>> = BTreeMap::new();
        for item in items {
            let f = reference(item)?;
            if !faces.insert(f) {
                return Err(StepError::Malformed);
            }
            let face = self.planar_face(f)?;
            for e in face.edges.values() {
                let uses = incidence.entry(e.edge.edge).or_default();
                if uses.len() >= 2 {
                    return Err(StepError::Malformed);
                }
                uses.push((f, e.edge.orientation));
            }
        }
        let mut graph: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
        let mut boundary = 0;
        for uses in incidence.values() {
            match uses.as_slice() {
                [(_, _)] => boundary += 1,
                [(a, oa), (b, ob)] if oa != ob => {
                    graph.entry(*a).or_default().push(*b);
                    graph.entry(*b).or_default().push(*a);
                }
                _ => return Err(StepError::Malformed),
            }
        }
        if (closed && boundary != 0) || (!closed && boundary == 0) {
            return Err(StepError::Malformed);
        }
        let mut seen = BTreeSet::new();
        let mut work = vec![*faces.first().ok_or(StepError::Malformed)?];
        while let Some(f) = work.pop() {
            if seen.insert(f) {
                if let Some(adj) = graph.get(&f) {
                    work.extend(adj);
                }
            }
        }
        if seen != faces {
            return Err(StepError::Malformed);
        }
        Ok(PlanarShellReport {
            closed,
            face_count: faces.len(),
            edge_count: incidence.len(),
            boundary_edges: boundary,
        })
    }
}
