//! Strict convex polygonal planar solid admission and native mass properties.
use super::{list, reference, StepError, StepFile, Value, R};
use crate::Point;
use std::collections::{BTreeMap, BTreeSet};

const PLANE_GUARD: f64 = 1e-8;
const VERTEX_GUARD: f64 = 1e-9;
const MAX_COORD: f64 = 1e6;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SolidLocation {
    Inside,
    Boundary,
    Outside,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ConvexSolidReport {
    pub vertex_count: usize,
    pub edge_count: usize,
    pub face_count: usize,
    pub euler_characteristic: i64,
    pub volume_mm3: f64,
    pub area_mm2: f64,
    pub centroid_mm: Point,
    pub bounds_mm: [[f64; 2]; 3],
}

#[derive(Clone, Debug)]
pub struct ConvexSolid {
    id: u64,
    shell_id: u64,
    planes: Vec<(Point, Point)>,
    report: ConvexSolidReport,
}

fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| a[i] - b[i])
}
fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn norm(a: Point) -> f64 {
    a[0].hypot(a[1]).hypot(a[2])
}
fn bounded(p: Point) -> bool {
    p.into_iter().all(|x| x.is_finite() && x.abs() <= MAX_COORD)
}

impl ConvexSolid {
    pub fn id(&self) -> u64 {
        self.id
    }
    pub fn shell_id(&self) -> u64 {
        self.shell_id
    }
    pub fn report(&self) -> &ConvexSolidReport {
        &self.report
    }
    /// Fixed numerical boundary band in native mm. No topology healing.
    pub fn classify(&self, p: Point) -> R<SolidLocation> {
        if !bounded(p) {
            return Err(StepError::Malformed);
        }
        let mut boundary = false;
        for &(a, n) in &self.planes {
            let d = dot(sub(p, a), n);
            if !d.is_finite() {
                return Err(StepError::Malformed);
            }
            if d > PLANE_GUARD {
                return Ok(SolidLocation::Outside);
            }
            boundary |= d >= -PLANE_GUARD;
        }
        Ok(if boundary {
            SolidLocation::Boundary
        } else {
            SolidLocation::Inside
        })
    }
}

/// Verify that the incident face corners form one simple cycle at every
/// vertex. Opposite edge incidence alone does not exclude pinched links.
fn validate_links(links: &BTreeMap<u64, Vec<(u64, u64)>>) -> R<()> {
    for pairs in links.values() {
        let mut graph: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
        let mut edges = BTreeSet::new();
        for &(a, b) in pairs {
            if a == b || !edges.insert((a.min(b), a.max(b))) {
                return Err(StepError::Malformed);
            }
            graph.entry(a).or_default().push(b);
            graph.entry(b).or_default().push(a);
        }
        if graph.len() < 3 || graph.values().any(|v| v.len() != 2) {
            return Err(StepError::Malformed);
        }
        let mut seen = BTreeSet::new();
        let mut work = vec![*graph.first_key_value().ok_or(StepError::Malformed)?.0];
        while let Some(id) = work.pop() {
            if seen.insert(id) {
                work.extend(graph[&id].iter().copied());
            }
        }
        if seen.len() != graph.len() {
            return Err(StepError::Malformed);
        }
    }
    Ok(())
}

impl StepFile {
    /// Closed, connected, strictly convex polygonal planar shell only.
    /// Does not admit coplanar adjacent facets, cavities or curved supports.
    pub fn convex_solid(&self, id: u64) -> R<ConvexSolid> {
        let a = self.simple(id, "MANIFOLD_SOLID_BREP", 2)?;
        let shell_id = reference(&a[1])?;
        let shell = self.simple(shell_id, "CLOSED_SHELL", 2)?;
        let items = list(&shell[1])?;
        if !(4..=256).contains(&items.len()) {
            return Err(StepError::Limit);
        }
        let shell_report = self.planar_shell(shell_id)?;
        if !shell_report.closed {
            return Err(StepError::Malformed);
        }

        let mut vertices = BTreeMap::new();
        let mut links: BTreeMap<u64, Vec<(u64, u64)>> = BTreeMap::new();
        let mut facets = Vec::new();
        for item in items {
            let face_id = reference(item)?;
            let face = self.planar_face(face_id)?;
            let a = self.simple(face_id, "ADVANCED_FACE", 4)?;
            let bounds = list(&a[1])?;
            if bounds.len() != 1 {
                return Err(StepError::UnsupportedEntity(face_id));
            }
            let b = self.simple(reference(&bounds[0])?, "FACE_OUTER_BOUND", 3)?;
            let mut edges = self.edge_loop(reference(&b[1])?)?;
            if !(3..=32).contains(&edges.len()) {
                return Err(StepError::UnsupportedEntity(face_id));
            }
            match &b[2] {
                Value::Enum(x) if x == "T" => {}
                Value::Enum(x) if x == "F" => {
                    edges.reverse();
                    for edge in &mut edges {
                        std::mem::swap(&mut edge.start, &mut edge.end);
                    }
                }
                _ => return Err(StepError::Malformed),
            }
            let ids: Vec<_> = edges.iter().map(|e| e.start).collect();
            let points = ids
                .iter()
                .map(|&v| self.vertex(v).map(|v| v.point))
                .collect::<R<Vec<_>>>()?;
            if !points.iter().copied().all(bounded) {
                return Err(StepError::Limit);
            }
            let n = face.normal();
            // Every non-endpoint lies strictly on the interior side of
            // each polygon edge. This rejects reflex, collinear and
            // zero-length sides without inferring or changing topology.
            let count = ids.len();
            for i in 0..count {
                let j = (i + 1) % count;
                let d = sub(points[j], points[i]);
                let len = norm(d);
                if !len.is_finite() || len <= VERTEX_GUARD {
                    return Err(StepError::Malformed);
                }
                for (k, &p) in points.iter().enumerate() {
                    if dot(sub(p, points[0]), n).abs() > PLANE_GUARD {
                        return Err(StepError::Malformed);
                    }
                    if k != i && k != j {
                        let side = dot(cross(d, sub(p, points[i])), n) / len;
                        if !side.is_finite() || side <= PLANE_GUARD {
                            return Err(StepError::Malformed);
                        }
                    }
                }
                vertices.insert(ids[i], points[i]);
                links
                    .entry(ids[i])
                    .or_default()
                    .push((ids[j], ids[(i + count - 1) % count]));
            }
            facets.push((ids, points, n));
        }
        validate_links(&links)?;
        let vertex_count = vertices.len();
        let edge_count = shell_report.edge_count;
        let face_count = facets.len();
        let euler_characteristic = vertex_count as i64 - edge_count as i64 + face_count as i64;
        if euler_characteristic != 2 || vertex_count < 4 {
            return Err(StepError::Malformed);
        }
        let points: Vec<_> = vertices.values().copied().collect();
        for (i, &p) in points.iter().enumerate() {
            if points[..i].iter().any(|&q| norm(sub(p, q)) <= VERTEX_GUARD) {
                return Err(StepError::Malformed);
            }
        }
        let mut origin = [0.; 3];
        let mut bounds_mm = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
        for p in &points {
            for (i, x) in p.iter().copied().enumerate() {
                origin[i] += x / vertex_count as f64;
                bounds_mm[i][0] = bounds_mm[i][0].min(x);
                bounds_mm[i][1] = bounds_mm[i][1].max(x);
            }
        }

        let mut planes = Vec::new();
        let mut volume = 0.0;
        let mut area = 0.0;
        let mut moment = [0.; 3];
        for (ids, p, n) in facets {
            // Strict supporting-plane test: the polygon is a genuine
            // exposed convex hull facet, not a coplanar subdivision.
            for (&vid, &q) in &vertices {
                if !ids.contains(&vid) {
                    let d = dot(sub(q, p[0]), n);
                    if !d.is_finite() || d >= -PLANE_GUARD {
                        return Err(StepError::Malformed);
                    }
                }
            }
            if dot(sub(origin, p[0]), n) >= -PLANE_GUARD {
                return Err(StepError::Malformed);
            }
            planes.push((p[0], n));
            // Internal planar fan integration only; the source polygon
            // and all edge/face IDs remain untouched.
            let a = sub(p[0], origin);
            for pair in p[1..].windows(2) {
                let b = sub(pair[0], origin);
                let c = sub(pair[1], origin);
                let v = dot(a, cross(b, c)) / 6.0;
                let face_area = norm(cross(sub(b, a), sub(c, a))) * 0.5;
                if !v.is_finite() || v <= 0.0 || !face_area.is_finite() || face_area <= 0.0 {
                    return Err(StepError::Malformed);
                }
                volume += v;
                area += face_area;
                for i in 0..3 {
                    moment[i] += v * (a[i] + b[i] + c[i]) / 4.0;
                }
            }
        }
        if !volume.is_finite() || volume <= 0.0 || !area.is_finite() {
            return Err(StepError::Malformed);
        }
        let centroid_mm = std::array::from_fn(|i| origin[i] + moment[i] / volume);
        if !bounded(centroid_mm) {
            return Err(StepError::Malformed);
        }
        Ok(ConvexSolid {
            id,
            shell_id,
            planes,
            report: ConvexSolidReport {
                vertex_count,
                edge_count,
                face_count,
                euler_characteristic,
                volume_mm3: volume,
                area_mm2: area,
                centroid_mm,
                bounds_mm,
            },
        })
    }

    /// Geometry-only AP242 export in mm with the original global weight
    /// scale, not the normalized native evaluator's weight values.
    pub fn export_source_surface(&self, id: u64) -> R<String> {
        let s = self.surface(id)?;
        let w = self.raw_surface_weights(id)?;
        Ok(super::export_surface_weights(&s, &w))
    }
}
