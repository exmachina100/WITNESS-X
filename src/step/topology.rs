//! Exact analytic supports and restricted, identity-preserving line topology.
use super::{
    enum_is, list, num, positive, reference, unit_vector, Placement, StepError, StepFile, Value, R,
};
use crate::Point;
use std::collections::BTreeSet;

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
    fn simple(&self, id: u64, name: &str, count: usize) -> R<&[Value]> {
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

    /// Admit only bounded portions of explicit straight lines. No healing.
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
        let line = self.simple(geometry, "LINE", 3)?;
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
