//! Bounded conforming open-sheet display triangulation with multiple original
//! trim loops. Boundary identity is parametric/topological, never snapped.
use crate::{
    cross, distance,
    graph_lens::ClosedImprintGraph,
    norm,
    trim::{FreeTrimRegion, TrimLocation},
    Point,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write,
};
type Uv = [f64; 2];
const EPS: f64 = 1e-12;
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OpenTrimMeshOptions {
    pub boundary_divisions: usize,
    pub refinement_levels: usize,
    pub sampled_deviation_mm: f64,
}
impl Default for OpenTrimMeshOptions {
    fn default() -> Self {
        Self {
            boundary_divisions: 4,
            refinement_levels: 2,
            sampled_deviation_mm: 0.05,
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum OpenVertexSource {
    /// Arc start is canonical at a ring joint; each arc record includes end.
    Boundary {
        ring: usize,
        arc: usize,
        parameter: f64,
        native_edge_id: Option<u64>,
        native_vertex_id: Option<u64>,
    },
    Interior {
        ordinal: usize,
    },
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OpenDisplayVertex {
    pub uv: Uv,
    pub position_mm: Point,
    pub normal: Point,
    pub source: OpenVertexSource,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OpenArcStation {
    pub vertex: usize,
    pub parameter: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct OpenDisplayArc {
    pub ring: usize,
    pub arc: usize,
    pub native_edge_id: Option<u64>,
    pub native_endpoint_ids: Option<[u64; 2]>,
    pub stations: Vec<OpenArcStation>,
}
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct OpenTrimMeshEvidence {
    pub hole_count: usize,
    pub mesh_euler: isize,
    pub boundary_segments: usize,
    pub max_boundary_chord_sample_mm: f64,
    pub max_boundary_endpoint_uv_gap_normalized: f64,
    pub max_triangle_sample_mm: f64,
    pub normalized_polygon_area: f64,
    pub max_normalized_area_residual: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct OpenTrimDisplayMesh {
    pub original_face_id: Option<u64>,
    pub original_region_id: Option<u64>,
    pub vertices: Vec<OpenDisplayVertex>,
    pub triangles: Vec<[usize; 3]>,
    pub arcs: Vec<OpenDisplayArc>,
    pub evidence: OpenTrimMeshEvidence,
}
impl OpenTrimDisplayMesh {
    pub fn is_closed_manifold_solid(&self) -> bool {
        false
    }
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum OpenTrimMeshError {
    InvalidOptions,
    InvalidSourceMapping,
    UnsupportedPolygon,
    UnresolvedBridge,
    UnresolvedTriangulation,
    SourceEvaluation,
    OutsideSource,
    NonRegularTriangle,
    InvalidIncidence,
    ComplexityLimit,
    Tolerance { measured_mm: f64, limit_mm: f64 },
    OpenSheetRequiresClosedSolid,
}
type R<T> = Result<T, OpenTrimMeshError>;
#[derive(Clone, Copy, Default)]
struct ArcIdentity {
    edge: Option<u64>,
    vertices: Option<[u64; 2]>,
}
fn key(a: usize, b: usize) -> [usize; 2] {
    [a.min(b), a.max(b)]
}
fn orient(a: Uv, b: Uv, c: Uv) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}
fn lerp(a: Uv, b: Uv, t: f64) -> Uv {
    std::array::from_fn(|k| a[k] + (b[k] - a[k]) * t)
}
fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|k| a[k] - b[k])
}
fn dot(a: Point, b: Point) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn on_with_orientation(a: Uv, b: Uv, p: Uv, value: f64) -> bool {
    value.abs() <= EPS
        && (0..2).all(|k| p[k] >= a[k].min(b[k]) - EPS && p[k] <= a[k].max(b[k]) + EPS)
}
fn on(a: Uv, b: Uv, p: Uv) -> bool {
    on_with_orientation(a, b, p, orient(a, b, p))
}
fn intersect(a: Uv, b: Uv, c: Uv, d: Uv) -> bool {
    let p = orient(a, b, c);
    let q = orient(a, b, d);
    let r = orient(c, d, a);
    let s = orient(c, d, b);
    (p * q < 0. && r * s < 0.)
        || on_with_orientation(a, b, c, p)
        || on_with_orientation(a, b, d, q)
        || on_with_orientation(c, d, a, r)
        || on_with_orientation(c, d, b, s)
}
fn crosses(a: usize, b: usize, c: usize, d: usize, p: &[Uv]) -> bool {
    if key(a, b) == key(c, d) {
        return false;
    }
    let shared = [a, b].into_iter().find(|x| *x == c || *x == d);
    if let Some(s) = shared {
        let x = if a == s { b } else { a };
        let y = if c == s { d } else { c };
        // Shared topological endpoint may meet, not overlap along same ray.
        return on(p[s], p[x], p[y]) || on(p[s], p[y], p[x]);
    }
    intersect(p[a], p[b], p[c], p[d])
}
fn links(ring: &[usize]) -> impl Iterator<Item = (usize, usize)> + '_ {
    ring.iter()
        .copied()
        .zip(ring.iter().copied().cycle().skip(1))
}
fn polygon_area(ring: &[usize], p: &[Uv]) -> f64 {
    links(ring)
        .map(|(a, b)| p[a][0] * p[b][1] - p[a][1] * p[b][0])
        .sum::<f64>()
        * 0.5
}
fn inside(q: Uv, ring: &[usize], p: &[Uv]) -> bool {
    let mut in_ring = false;
    for (a, b) in links(ring) {
        let (a, b) = (p[a], p[b]);
        if on(a, b, q) {
            return false;
        }
        if (a[1] > q[1]) != (b[1] > q[1]) {
            let x = a[0] + (q[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1]);
            if x > q[0] {
                in_ring = !in_ring;
            }
        }
    }
    in_ring
}
fn material(q: Uv, rings: &[Vec<usize>], p: &[Uv]) -> bool {
    inside(q, &rings[0], p)
        && rings[1..]
            .iter()
            .all(|r| !inside(q, r, p) && !links(r).any(|(a, b)| on(p[a], p[b], q)))
}
fn validate_rings(rings: &[Vec<usize>], p: &[Uv]) -> R<()> {
    for (i, ring) in rings.iter().enumerate() {
        if ring.len() < 3 || polygon_area(ring, p).abs() <= EPS {
            return Err(OpenTrimMeshError::UnsupportedPolygon);
        }
        let segments: Vec<_> = links(ring).collect();
        for (j, &(a, b)) in segments.iter().enumerate() {
            if (p[a][0] - p[b][0]).hypot(p[a][1] - p[b][1]) <= EPS {
                return Err(OpenTrimMeshError::UnsupportedPolygon);
            }
            for &(c, d) in &segments[j + 1..] {
                if crosses(a, b, c, d, p) {
                    return Err(OpenTrimMeshError::UnsupportedPolygon);
                }
            }
            for other in &rings[..i] {
                if links(other).any(|(c, d)| crosses(a, b, c, d, p)) {
                    return Err(OpenTrimMeshError::UnsupportedPolygon);
                }
            }
        }
        if i > 0
            && (!inside(p[ring[0]], &rings[0], p)
                || rings[1..i]
                    .iter()
                    .any(|r| inside(p[ring[0]], r, p) || inside(p[r[0]], ring, p)))
        {
            return Err(OpenTrimMeshError::UnsupportedPolygon);
        }
    }
    Ok(())
}
fn bridge(rings: &[Vec<usize>], p: &[Uv], inside_source: impl Fn(Uv) -> R<bool>) -> R<Vec<usize>> {
    let mut poly = rings[0].clone();
    let mut holes: Vec<_> = (1..rings.len()).collect();
    let right = |r: usize| {
        rings[r]
            .iter()
            .enumerate()
            .max_by(|(_, a), (_, b)| {
                p[**a][0]
                    .total_cmp(&p[**b][0])
                    .then_with(|| p[**b][1].total_cmp(&p[**a][1]))
            })
            .map(|(i, _)| i)
            .unwrap()
    };
    holes.sort_by(|a, b| p[rings[*b][right(*b)]][0].total_cmp(&p[rings[*a][right(*a)]][0]));
    let base_edges: Vec<_> = rings.iter().flat_map(|r| links(r)).collect();
    let mut bridges = vec![];
    for h in holes {
        let ring = &rings[h];
        let start = right(h);
        let a = ring[start];
        let mut candidates = vec![];
        for (i, &b) in poly.iter().enumerate() {
            if a == b
                || base_edges
                    .iter()
                    .chain(&bridges)
                    .any(|&(c, d)| crosses(a, b, c, d, p))
            {
                continue;
            }
            let mut visible = true;
            for t in [0.2, 0.5, 0.8] {
                let q = lerp(p[a], p[b], t);
                if !material(q, rings, p) || !inside_source(q)? {
                    visible = false;
                    break;
                }
            }
            if visible {
                candidates.push((i, (p[a][0] - p[b][0]).powi(2) + (p[a][1] - p[b][1]).powi(2)));
            }
        }
        let i = candidates
            .into_iter()
            .min_by(|a, b| a.1.total_cmp(&b.1).then_with(|| a.0.cmp(&b.0)))
            .map(|(i, _)| i)
            .ok_or(OpenTrimMeshError::UnresolvedBridge)?;
        let b = poly[i];
        bridges.push((a, b));
        let mut inserted = Vec::with_capacity(ring.len() + 2);
        inserted.extend((0..ring.len()).map(|k| ring[(start + k) % ring.len()]));
        inserted.push(a);
        inserted.push(b);
        poly.splice(i + 1..i + 1, inserted);
    }
    Ok(poly)
}
fn point_triangle(p: Uv, a: Uv, b: Uv, c: Uv) -> bool {
    orient(a, b, p) >= -EPS && orient(b, c, p) >= -EPS && orient(c, a, p) >= -EPS
}
#[derive(Clone, Copy)]
enum EarBlocker {
    DirectedEdge([usize; 2]),
    Vertex(usize),
}
struct EarBlockers {
    edges: BTreeMap<[usize; 2], usize>,
    vertices: Vec<usize>,
    blockers: BTreeMap<[usize; 3], EarBlocker>,
}
impl EarBlockers {
    fn new(ring: &[usize], point_count: usize) -> Self {
        let mut edges = BTreeMap::new();
        let mut vertices = vec![0; point_count];
        for (a, b) in links(ring) {
            *edges.entry([a, b]).or_default() += 1;
            vertices[a] += 1;
        }
        Self {
            edges,
            vertices,
            blockers: BTreeMap::new(),
        }
    }
    fn still_blocks(&self, tri: [usize; 3]) -> bool {
        match self.blockers.get(&tri) {
            Some(EarBlocker::DirectedEdge(e)) => self.edges.contains_key(e),
            Some(EarBlocker::Vertex(v)) => self.vertices[*v] != 0,
            None => false,
        }
    }
    fn remove(&mut self, [a, b, c]: [usize; 3]) -> R<()> {
        for edge in [[a, b], [b, c]] {
            let count = self
                .edges
                .get_mut(&edge)
                .ok_or(OpenTrimMeshError::UnresolvedTriangulation)?;
            *count -= 1;
            if *count == 0 {
                self.edges.remove(&edge);
            }
        }
        *self.edges.entry([a, c]).or_default() += 1;
        self.vertices[b] = self.vertices[b]
            .checked_sub(1)
            .ok_or(OpenTrimMeshError::UnresolvedTriangulation)?;
        Ok(())
    }
}
fn ear_clip(mut ring: Vec<usize>, p: &[Uv]) -> R<Vec<[usize; 3]>> {
    let mut triangles = Vec::with_capacity(ring.len().saturating_sub(2));
    // For a large ring, cache only a concrete *negative* witness. A
    // directed edge or vertex that still occurs proves the same unchanged
    // ear is blocked. Otherwise repeat the original ordered predicates.
    // At most two new local triples arise after each removal.
    let mut cache = (ring.len() >= 64).then(|| EarBlockers::new(&ring, p.len()));
    while ring.len() > 3 {
        let n = ring.len();
        let ear = (0..n).find(|&i| {
            let a = ring[(i + n - 1) % n];
            let b = ring[i];
            let c = ring[(i + 1) % n];
            let tri = [a, b, c];
            let positive = orient(p[a], p[b], p[c]) > EPS;
            if a == b || b == c || a == c || !positive {
                return false;
            }
            if cache.as_ref().is_some_and(|x| x.still_blocks(tri)) {
                return false;
            }
            if let Some((x, y)) = links(&ring).find(|&(x, y)| crosses(a, c, x, y, p)) {
                if let Some(xc) = cache.as_mut() {
                    xc.blockers.insert(tri, EarBlocker::DirectedEdge([x, y]));
                }
                return false;
            }
            if let Some(&x) = ring
                .iter()
                .find(|&&x| x != a && x != b && x != c && point_triangle(p[x], p[a], p[b], p[c]))
            {
                if let Some(xc) = cache.as_mut() {
                    xc.blockers.insert(tri, EarBlocker::Vertex(x));
                }
                return false;
            }
            true
        });
        let i = ear.ok_or(OpenTrimMeshError::UnresolvedTriangulation)?;
        let tri = [ring[(i + n - 1) % n], ring[i], ring[(i + 1) % n]];
        if let Some(x) = cache.as_mut() {
            x.remove(tri)?;
        }
        triangles.push(tri);
        ring.remove(i);
    }
    let t: [usize; 3] = ring
        .try_into()
        .map_err(|_| OpenTrimMeshError::UnresolvedTriangulation)?;
    if orient(p[t[0]], p[t[1]], p[t[2]]) <= EPS {
        return Err(OpenTrimMeshError::UnresolvedTriangulation);
    }
    triangles.push(t);
    Ok(triangles)
}
struct Builder<'a> {
    region: &'a FreeTrimRegion,
    bounds: [Uv; 2],
    mesh: OpenTrimDisplayMesh,
}
impl Builder<'_> {
    fn normalize(&self, uv: Uv) -> Uv {
        std::array::from_fn(|k| {
            (uv[k] - self.bounds[k][0]) / (self.bounds[k][1] - self.bounds[k][0])
        })
    }
    fn denorm(&self, p: Uv) -> Uv {
        std::array::from_fn(|k| self.bounds[k][0] + p[k] * (self.bounds[k][1] - self.bounds[k][0]))
    }
    fn source_inside(&self, p: Uv) -> R<bool> {
        Ok(self
            .region
            .classify(self.denorm(p))
            .map_err(|_| OpenTrimMeshError::SourceEvaluation)?
            == TrimLocation::Inside)
    }
    fn vertex(&mut self, uv: Uv, source: OpenVertexSource) -> R<usize> {
        if self.mesh.vertices.len() >= 200_000 {
            return Err(OpenTrimMeshError::ComplexityLimit);
        }
        let jet = self
            .region
            .surface()
            .jet_ordered(uv[0], uv[1], 1)
            .map_err(|_| OpenTrimMeshError::SourceEvaluation)?;
        let n = cross(jet[1][0], jet[0][1]);
        let m = norm(n);
        let scale = norm(jet[1][0]) * norm(jet[0][1]);
        if !m.is_finite() || !scale.is_finite() || m <= 0. || m <= 1e-10 * scale {
            return Err(OpenTrimMeshError::SourceEvaluation);
        }
        let idx = self.mesh.vertices.len();
        self.mesh.vertices.push(OpenDisplayVertex {
            uv,
            position_mm: jet[0][0],
            normal: n.map(|x| x / m),
            source,
        });
        Ok(idx)
    }
    fn boundary_vertex(
        &mut self,
        ring: usize,
        arc: usize,
        t: f64,
        identity: ArcIdentity,
        native_vertex_id: Option<u64>,
    ) -> R<usize> {
        let uv = self.region.loops()[ring][arc]
            .jet(t)
            .map_err(|_| OpenTrimMeshError::SourceEvaluation)?[0];
        self.vertex(
            uv,
            OpenVertexSource::Boundary {
                ring,
                arc,
                parameter: t,
                native_edge_id: identity.edge,
                native_vertex_id,
            },
        )
    }
    fn initial(&mut self, ids: &[Vec<ArcIdentity>], n: usize) -> R<Vec<Vec<usize>>> {
        let mut rings = vec![];
        for (r, ring) in self.region.loops().iter().enumerate() {
            let mut points = vec![];
            let mut arcs = vec![];
            for (j, c) in ring.iter().enumerate() {
                let identity = ids[r][j];
                let [lo, hi] = c.axis().domain();
                let mut stations = vec![];
                for k in 0..n {
                    let t = lo + (hi - lo) * k as f64 / n as f64;
                    let native_vertex_id = if k == 0 {
                        identity.vertices.map(|v| v[0])
                    } else {
                        None
                    };
                    let vertex = self.boundary_vertex(r, j, t, identity, native_vertex_id)?;
                    points.push(vertex);
                    stations.push(OpenArcStation {
                        vertex,
                        parameter: t,
                    });
                }
                arcs.push(OpenDisplayArc {
                    ring: r,
                    arc: j,
                    native_edge_id: identity.edge,
                    native_endpoint_ids: identity.vertices,
                    stations,
                });
            }
            for (j, arc) in arcs.iter_mut().enumerate() {
                let next = points[((j + 1) % ring.len()) * n];
                let hi = ring[j].axis().domain()[1];
                // Exact source ring joint correspondence, no positional lookup.
                let uv = ring[j]
                    .jet(hi)
                    .map_err(|_| OpenTrimMeshError::SourceEvaluation)?[0];
                if ring[j].poles().last() != ring[(j + 1) % ring.len()].poles().first() {
                    return Err(OpenTrimMeshError::InvalidSourceMapping);
                }
                let a = self.normalize(uv);
                let b = self.normalize(self.mesh.vertices[next].uv);
                let gap = (a[0] - b[0]).hypot(a[1] - b[1]);
                if !gap.is_finite() || gap > EPS {
                    return Err(OpenTrimMeshError::InvalidSourceMapping);
                }
                self.mesh.evidence.max_boundary_endpoint_uv_gap_normalized = self
                    .mesh
                    .evidence
                    .max_boundary_endpoint_uv_gap_normalized
                    .max(gap);
                if let Some([_, end]) = arc.native_endpoint_ids {
                    if !matches!(self.mesh.vertices[next].source,OpenVertexSource::Boundary{native_vertex_id:Some(id),..} if id==end)
                    {
                        return Err(OpenTrimMeshError::InvalidSourceMapping);
                    }
                }
                arc.stations.push(OpenArcStation {
                    vertex: next,
                    parameter: hi,
                });
            }
            self.mesh.arcs.extend(arcs);
            rings.push(points);
        }
        Ok(rings)
    }
    fn improve(&mut self) -> R<()> {
        // Constrained local diagonal flips: preserve all original boundary
        // segments, improve the minimum normalized UV triangle quality of a
        // convex adjacent pair, and never cross a real trim. No new vertices.
        let p: Vec<_> = self
            .mesh
            .vertices
            .iter()
            .map(|v| self.normalize(v.uv))
            .collect();
        let quality = |t: [usize; 3]| {
            let [a, b, c] = t.map(|i| p[i]);
            let sq = |a: Uv, b: Uv| (a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2);
            orient(a, b, c) / (sq(a, b) + sq(b, c) + sq(c, a))
        };
        for _ in 0..24 {
            #[derive(Default)]
            struct Pair {
                entries: [Option<(usize, [usize; 3])>; 2],
                overflow: bool,
            }
            let mut uses = BTreeMap::<[usize; 2], Pair>::new();
            for (idx, t) in self.mesh.triangles.iter().enumerate() {
                for k in 0..3 {
                    let a = t[k];
                    let b = t[(k + 1) % 3];
                    let c = t[(k + 2) % 3];
                    let pair = uses.entry(key(a, b)).or_default();
                    if let Some(slot) = pair.entries.iter_mut().find(|v| v.is_none()) {
                        *slot = Some((idx, [a, b, c]));
                    } else {
                        pair.overflow = true;
                    }
                }
            }
            let mut changed = vec![false; self.mesh.triangles.len()];
            let mut any_changed = false;
            let mut created = BTreeSet::new();
            for adjacent in uses.values() {
                let [Some((i, [a, b, c])), Some((j, [bb, aa, d]))] = &adjacent.entries else {
                    continue;
                };
                if adjacent.overflow {
                    continue;
                }
                if a != aa
                    || b != bb
                    || c == d
                    || changed[*i]
                    || changed[*j]
                    || uses.contains_key(&key(*c, *d))
                    || created.contains(&key(*c, *d))
                {
                    continue;
                }
                let before = quality([*a, *b, *c]).min(quality([*b, *a, *d]));
                let t1 = [*c, *d, *b];
                let t2 = [*d, *c, *a];
                let after = quality(t1).min(quality(t2));
                if after <= before + 1e-10 || after <= 0. {
                    continue;
                }
                let midpoint = lerp(p[*c], p[*d], 0.5);
                if !self.source_inside(midpoint)? {
                    continue;
                }
                self.mesh.triangles[*i] = t1;
                self.mesh.triangles[*j] = t2;
                changed[*i] = true;
                changed[*j] = true;
                any_changed = true;
                created.insert(key(*c, *d));
            }
            if !any_changed {
                break;
            }
        }
        Ok(())
    }
    fn refine(&mut self) -> R<()> {
        // Boundary nodes are sampled at the final density before clipping;
        // never move a curved boundary chord after choosing its triangles.
        // Every interior edge is split once by indexed topology, including
        // both incident triangles, so no T-junctions or position welding.
        let boundary: BTreeSet<_> = self
            .mesh
            .arcs
            .iter()
            .flat_map(|arc| {
                arc.stations
                    .windows(2)
                    .map(|w| key(w[0].vertex, w[1].vertex))
            })
            .collect();
        let mut midpoints = BTreeMap::new();
        let mut next = vec![];
        let old = std::mem::take(&mut self.mesh.triangles);
        if old.len() > 100_000 {
            return Err(OpenTrimMeshError::ComplexityLimit);
        }
        for [a, b, c] in old {
            let mut mids = [None; 3];
            for (i, (x, y)) in [(a, b), (b, c), (c, a)].into_iter().enumerate() {
                let k = key(x, y);
                if boundary.contains(&k) {
                    continue;
                }
                let idx = if let Some(&idx) = midpoints.get(&k) {
                    idx
                } else {
                    let uv = lerp(self.mesh.vertices[x].uv, self.mesh.vertices[y].uv, 0.5);
                    if self
                        .region
                        .classify(uv)
                        .map_err(|_| OpenTrimMeshError::SourceEvaluation)?
                        != TrimLocation::Inside
                    {
                        return Err(OpenTrimMeshError::OutsideSource);
                    }
                    let idx = self.vertex(
                        uv,
                        OpenVertexSource::Interior {
                            ordinal: self.mesh.vertices.len(),
                        },
                    )?;
                    midpoints.insert(k, idx);
                    idx
                };
                mids[i] = Some(idx);
            }
            match mids {
                [None, None, None] => next.push([a, b, c]),
                [Some(ab), None, None] => next.extend([[a, ab, c], [ab, b, c]]),
                [None, Some(bc), None] => next.extend([[b, bc, a], [bc, c, a]]),
                [None, None, Some(ca)] => next.extend([[c, ca, b], [ca, a, b]]),
                [Some(ab), Some(bc), None] => next.extend([[b, bc, ab], [a, ab, c], [ab, bc, c]]),
                [None, Some(bc), Some(ca)] => next.extend([[c, ca, bc], [b, bc, a], [bc, ca, a]]),
                [Some(ab), None, Some(ca)] => next.extend([[a, ab, ca], [c, ca, b], [ca, ab, b]]),
                [Some(ab), Some(bc), Some(ca)] => {
                    next.extend([[a, ab, ca], [ab, b, bc], [ca, bc, c], [ab, bc, ca]])
                }
            }
        }
        self.mesh.triangles = next;
        Ok(())
    }
    fn audit(&mut self, options: OpenTrimMeshOptions) -> R<()> {
        let p: Vec<_> = self
            .mesh
            .vertices
            .iter()
            .map(|v| self.normalize(v.uv))
            .collect();
        let mut rings = vec![vec![]; self.region.loops().len()];
        let mut boundary = BTreeSet::new();
        for arc in &self.mesh.arcs {
            rings[arc.ring].extend(
                arc.stations[..arc.stations.len() - 1]
                    .iter()
                    .map(|s| s.vertex),
            );
            for w in arc.stations.windows(2) {
                if !boundary.insert(key(w[0].vertex, w[1].vertex)) {
                    return Err(OpenTrimMeshError::InvalidIncidence);
                }
                let a = self.mesh.vertices[w[0].vertex].position_mm;
                let b = self.mesh.vertices[w[1].vertex].position_mm;
                for f in [0.25, 0.5, 0.75] {
                    let t = w[0].parameter + (w[1].parameter - w[0].parameter) * f;
                    let uv = self.region.loops()[arc.ring][arc.arc]
                        .jet(t)
                        .map_err(|_| OpenTrimMeshError::SourceEvaluation)?[0];
                    let actual = self
                        .region
                        .surface()
                        .jet_ordered(uv[0], uv[1], 0)
                        .map_err(|_| OpenTrimMeshError::SourceEvaluation)?[0][0];
                    let approx = std::array::from_fn(|k| a[k] + f * (b[k] - a[k]));
                    self.mesh.evidence.max_boundary_chord_sample_mm = self
                        .mesh
                        .evidence
                        .max_boundary_chord_sample_mm
                        .max(distance(actual, approx));
                }
            }
        }
        validate_rings(&rings, &p)?;
        let target = polygon_area(&rings[0], &p).abs()
            - rings[1..]
                .iter()
                .map(|r| polygon_area(r, &p).abs())
                .sum::<f64>();
        let mut actual_area = 0.;
        let mut uses = BTreeMap::<[usize; 2], (usize, isize)>::new();
        let mut seen = vec![false; self.mesh.vertices.len()];
        for &tri in &self.mesh.triangles {
            for i in tri {
                seen[i] = true;
            }
            let [a, b, c] = tri.map(|i| p[i]);
            let area = orient(a, b, c) * 0.5;
            if area <= EPS * 1e-2 {
                return Err(OpenTrimMeshError::NonRegularTriangle);
            }
            actual_area += area;
            let v = tri.map(|i| self.mesh.vertices[i]);
            let center = std::array::from_fn(|k| (v[0].uv[k] + v[1].uv[k] + v[2].uv[k]) / 3.);
            if self
                .region
                .classify(center)
                .map_err(|_| OpenTrimMeshError::SourceEvaluation)?
                != TrimLocation::Inside
            {
                return Err(OpenTrimMeshError::OutsideSource);
            }
            let n = cross(
                sub(v[1].position_mm, v[0].position_mm),
                sub(v[2].position_mm, v[0].position_mm),
            );
            if norm(n) <= 0. || !norm(n).is_finite() || v.iter().any(|v| dot(n, v.normal) <= 0.) {
                return Err(OpenTrimMeshError::NonRegularTriangle);
            }
            for k in 0..3 {
                let a = tri[k];
                let b = tri[(k + 1) % 3];
                let item = uses.entry(key(a, b)).or_default();
                item.0 += 1;
                item.1 += if a < b { 1 } else { -1 };
            }
            for weights in [[1. / 3.; 3], [0.5, 0.5, 0.], [0., 0.5, 0.5], [0.5, 0., 0.5]] {
                let uv: Uv = std::array::from_fn(|k| (0..3).map(|i| weights[i] * v[i].uv[k]).sum());
                let approximate =
                    std::array::from_fn(|k| (0..3).map(|i| weights[i] * v[i].position_mm[k]).sum());
                let actual = self
                    .region
                    .surface()
                    .jet_ordered(uv[0], uv[1], 0)
                    .map_err(|_| OpenTrimMeshError::SourceEvaluation)?[0][0];
                self.mesh.evidence.max_triangle_sample_mm = self
                    .mesh
                    .evidence
                    .max_triangle_sample_mm
                    .max(distance(actual, approximate));
            }
        }
        if seen.iter().any(|&v| !v)
            || uses.iter().any(|(e, &(n, s))| {
                if boundary.contains(e) {
                    n != 1 || s.abs() != 1
                } else {
                    n != 2 || s != 0
                }
            })
            || boundary.iter().any(|e| !uses.contains_key(e))
        {
            return Err(OpenTrimMeshError::InvalidIncidence);
        }
        let euler = self.mesh.vertices.len() as isize - uses.len() as isize
            + self.mesh.triangles.len() as isize;
        let holes = rings.len() - 1;
        if euler != 1 - holes as isize
            || target <= 0.
            || (actual_area - target).abs() > 1e-9 * target.max(1.)
        {
            return Err(OpenTrimMeshError::InvalidIncidence);
        }
        self.mesh.evidence.hole_count = holes;
        self.mesh.evidence.mesh_euler = euler;
        self.mesh.evidence.boundary_segments = boundary.len();
        self.mesh.evidence.normalized_polygon_area = target;
        self.mesh.evidence.max_normalized_area_residual = (actual_area - target).abs();
        let measured = self
            .mesh
            .evidence
            .max_triangle_sample_mm
            .max(self.mesh.evidence.max_boundary_chord_sample_mm);
        if !measured.is_finite() || measured > options.sampled_deviation_mm {
            return Err(OpenTrimMeshError::Tolerance {
                measured_mm: measured,
                limit_mm: options.sampled_deviation_mm,
            });
        }
        Ok(())
    }
}
fn build(
    region: &FreeTrimRegion,
    ids: &[Vec<ArcIdentity>],
    face: Option<u64>,
    region_id: Option<u64>,
    options: OpenTrimMeshOptions,
) -> R<OpenTrimDisplayMesh> {
    if !(2..=32).contains(&options.boundary_divisions)
        || options.refinement_levels > 4
        || !options.sampled_deviation_mm.is_finite()
        || options.sampled_deviation_mm <= 0.
    {
        return Err(OpenTrimMeshError::InvalidOptions);
    }
    let final_divisions = options.boundary_divisions * (1usize << options.refinement_levels);
    if region.loops().len() > 9
        || region.loops().iter().map(Vec::len).sum::<usize>() * final_divisions > 2048
    {
        return Err(OpenTrimMeshError::ComplexityLimit);
    }
    let s = region.surface();
    let mut b = Builder {
        region,
        bounds: [s.axes().0.domain(), s.axes().1.domain()],
        mesh: OpenTrimDisplayMesh {
            original_face_id: face,
            original_region_id: region_id,
            vertices: vec![],
            triangles: vec![],
            arcs: vec![],
            evidence: OpenTrimMeshEvidence::default(),
        },
    };
    let mut rings = b.initial(ids, final_divisions)?;
    let p: Vec<_> = b.mesh.vertices.iter().map(|v| b.normalize(v.uv)).collect();
    validate_rings(&rings, &p)?;
    for (i, r) in rings.iter_mut().enumerate() {
        if (polygon_area(r, &p) > 0.) != (i == 0) {
            r.reverse();
        }
    }
    let poly = bridge(&rings, &p, |q| b.source_inside(q))?;
    b.mesh.triangles = ear_clip(poly, &p)?;
    b.improve()?;
    for _ in 0..options.refinement_levels {
        b.refine()?;
        b.improve()?;
    }
    b.audit(options)?;
    Ok(b.mesh)
}
/// Original native trim loop/arc/parameter correspondence without inferred IDs.
pub fn mesh_open_trim_region(
    region: &FreeTrimRegion,
    options: OpenTrimMeshOptions,
) -> R<OpenTrimDisplayMesh> {
    let ids: Vec<_> = region
        .loops()
        .iter()
        .map(|r| vec![ArcIdentity::default(); r.len()])
        .collect();
    build(region, &ids, None, None, options)
}
/// Selected original persistent imprint region. Shared edge IDs remain source
/// mappings; the four-use graph is not turned into a closed manifold.
pub fn mesh_open_imprint_region(
    graph: &ClosedImprintGraph,
    region_id: u64,
    options: OpenTrimMeshOptions,
) -> R<OpenTrimDisplayMesh> {
    let r = graph
        .regions
        .get(&region_id)
        .ok_or(OpenTrimMeshError::InvalidSourceMapping)?;
    if r.source_side >= 2
        || r.original_face_id != graph.original_face_ids[r.source_side]
        || r.id != region_id
    {
        return Err(OpenTrimMeshError::InvalidSourceMapping);
    }
    let mut ids: Vec<_> = r
        .geometry
        .loops()
        .iter()
        .map(|ring| vec![ArcIdentity::default(); ring.len()])
        .collect();
    for e in graph.edges.values() {
        for usage in e.uses.iter().filter(|u| u.region_id == region_id) {
            let curve = r
                .geometry
                .loops()
                .get(usage.ring)
                .and_then(|ring| ring.get(usage.arc))
                .ok_or(OpenTrimMeshError::InvalidSourceMapping)?;
            if ids[usage.ring][usage.arc].edge.is_some()
                || e.pcurves[r.source_side].as_ref() != Some(curve)
            {
                return Err(OpenTrimMeshError::InvalidSourceMapping);
            }
            let [a, b] = e.vertices;
            let a_uv = graph
                .vertices
                .get(&a)
                .and_then(|v| v.uv[r.source_side])
                .ok_or(OpenTrimMeshError::InvalidSourceMapping)?;
            let b_uv = graph
                .vertices
                .get(&b)
                .and_then(|v| v.uv[r.source_side])
                .ok_or(OpenTrimMeshError::InvalidSourceMapping)?;
            let endpoints = if curve.poles().first() == Some(&a_uv)
                && curve.poles().last() == Some(&b_uv)
            {
                [a, b]
            } else if curve.poles().first() == Some(&b_uv) && curve.poles().last() == Some(&a_uv) {
                [b, a]
            } else {
                return Err(OpenTrimMeshError::InvalidSourceMapping);
            };
            ids[usage.ring][usage.arc] = ArcIdentity {
                edge: Some(e.id),
                vertices: Some(endpoints),
            };
        }
    }
    if ids.iter().flatten().any(|id| id.edge.is_none()) {
        return Err(OpenTrimMeshError::InvalidSourceMapping);
    }
    build(
        &r.geometry,
        &ids,
        Some(r.original_face_id),
        Some(region_id),
        options,
    )
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OpenSheetExportFormat {
    Obj,
    StlSolid,
    ThreeMfModel,
}
// Independently check the public mesh before serializing its open OBJ.
// This is a topology/finite-coordinate check, not a source re-evaluation.
fn validate_open_export(mesh: &OpenTrimDisplayMesh) -> R<()> {
    if mesh.vertices.is_empty() || mesh.triangles.is_empty() {
        return Err(OpenTrimMeshError::InvalidIncidence);
    }
    if mesh.vertices.iter().any(|v| {
        v.position_mm
            .iter()
            .chain(&v.normal)
            .any(|x| !x.is_finite())
            || (norm(v.normal) - 1.).abs() > 1e-8
    }) {
        return Err(OpenTrimMeshError::InvalidSourceMapping);
    }
    let mut boundary = BTreeSet::new();
    let mut arc_ids = BTreeSet::new();
    for arc in &mesh.arcs {
        if arc.stations.len() < 2
            || !arc_ids.insert((arc.ring, arc.arc))
            || arc
                .stations
                .iter()
                .any(|s| s.vertex >= mesh.vertices.len() || !s.parameter.is_finite())
        {
            return Err(OpenTrimMeshError::InvalidIncidence);
        }
        for w in arc.stations.windows(2) {
            if w[0].vertex == w[1].vertex
                || w[0].parameter >= w[1].parameter
                || !boundary.insert(key(w[0].vertex, w[1].vertex))
            {
                return Err(OpenTrimMeshError::InvalidIncidence);
            }
        }
    }
    let mut uses = BTreeMap::<[usize; 2], (usize, isize)>::new();
    let mut all = BTreeSet::new();
    for &t in &mesh.triangles {
        if t.iter().any(|&i| i >= mesh.vertices.len())
            || t[0] == t[1]
            || t[1] == t[2]
            || t[0] == t[2]
        {
            return Err(OpenTrimMeshError::InvalidIncidence);
        }
        all.extend(t);
        let v = t.map(|i| mesh.vertices[i]);
        let n = cross(
            sub(v[1].position_mm, v[0].position_mm),
            sub(v[2].position_mm, v[0].position_mm),
        );
        if !norm(n).is_finite() || norm(n) <= 0. || v.iter().any(|v| dot(n, v.normal) <= 0.) {
            return Err(OpenTrimMeshError::NonRegularTriangle);
        }
        for k in 0..3 {
            let a = t[k];
            let b = t[(k + 1) % 3];
            let use_count = uses.entry(key(a, b)).or_default();
            use_count.0 += 1;
            use_count.1 += if a < b { 1 } else { -1 };
        }
    }
    if all.len() != mesh.vertices.len()
        || uses.iter().any(|(e, &(n, s))| {
            if boundary.contains(e) {
                n != 1 || s.abs() != 1
            } else {
                n != 2 || s != 0
            }
        })
        || boundary.iter().any(|e| !uses.contains_key(e))
        || boundary.len() != mesh.evidence.boundary_segments
    {
        return Err(OpenTrimMeshError::InvalidIncidence);
    }
    let euler = mesh.vertices.len() as isize - uses.len() as isize + mesh.triangles.len() as isize;
    if euler != mesh.evidence.mesh_euler || euler != 1 - mesh.evidence.hole_count as isize {
        return Err(OpenTrimMeshError::InvalidIncidence);
    }
    Ok(())
}
/// Open OBJ is allowed; explicitly refuse solid-only formats. This does not
/// feed an open mesh to the existing closed native mesh exporters.
pub fn export_open_trim_mesh(
    mesh: &OpenTrimDisplayMesh,
    format: OpenSheetExportFormat,
) -> R<Vec<u8>> {
    if format != OpenSheetExportFormat::Obj {
        return Err(OpenTrimMeshError::OpenSheetRequiresClosedSolid);
    }
    validate_open_export(mesh)?;
    let mut s = String::from("# Witness X open native trim sheet; coordinates in millimetres\n");
    if let Some(id) = mesh.original_region_id {
        writeln!(s, "# original_region_{id}").unwrap();
    }
    if let Some(id) = mesh.original_face_id {
        writeln!(s, "o original_face_{id}").unwrap();
    }
    for v in &mesh.vertices {
        let [x, y, z] = v.position_mm;
        if v.position_mm.iter().any(|x| !x.is_finite()) {
            return Err(OpenTrimMeshError::InvalidSourceMapping);
        }
        writeln!(s, "v {x:.17e} {y:.17e} {z:.17e}").unwrap();
    }
    for v in &mesh.vertices {
        let [x, y, z] = v.normal;
        writeln!(s, "vn {x:.17e} {y:.17e} {z:.17e}").unwrap();
    }
    for t in &mesh.triangles {
        if t.iter().any(|&i| i >= mesh.vertices.len()) {
            return Err(OpenTrimMeshError::InvalidIncidence);
        }
        let [a, b, c] = t.map(|i| i + 1);
        writeln!(s, "f {a}//{a} {b}//{b} {c}//{c}").unwrap();
    }
    for arc in &mesh.arcs {
        if let Some(id) = arc.native_edge_id {
            writeln!(s, "g original_edge_{id}").unwrap();
        } else {
            writeln!(s, "g original_ring_{}_arc_{}", arc.ring, arc.arc).unwrap();
        }
        s.push('l');
        for station in &arc.stations {
            if station.vertex >= mesh.vertices.len() {
                return Err(OpenTrimMeshError::InvalidIncidence);
            }
            write!(s, " {}", station.vertex + 1).unwrap();
        }
        s.push('\n');
    }
    Ok(s.into_bytes())
}

#[cfg(test)]
mod scaling_tests {
    use super::*;

    fn original_ear_clip(mut ring: Vec<usize>, p: &[Uv]) -> R<Vec<[usize; 3]>> {
        let mut triangles = Vec::with_capacity(ring.len().saturating_sub(2));
        while ring.len() > 3 {
            let n = ring.len();
            let ear = (0..n).find(|&i| {
                let a = ring[(i + n - 1) % n];
                let b = ring[i];
                let c = ring[(i + 1) % n];
                a != b
                    && b != c
                    && a != c
                    && orient(p[a], p[b], p[c]) > EPS
                    && !links(&ring).any(|(x, y)| crosses(a, c, x, y, p))
                    && !ring.iter().any(|&x| {
                        x != a && x != b && x != c && point_triangle(p[x], p[a], p[b], p[c])
                    })
            });
            let i = ear.ok_or(OpenTrimMeshError::UnresolvedTriangulation)?;
            triangles.push([ring[(i + n - 1) % n], ring[i], ring[(i + 1) % n]]);
            ring.remove(i);
        }
        let t: [usize; 3] = ring
            .try_into()
            .map_err(|_| OpenTrimMeshError::UnresolvedTriangulation)?;
        if orient(p[t[0]], p[t[1]], p[t[2]]) <= EPS {
            return Err(OpenTrimMeshError::UnresolvedTriangulation);
        }
        triangles.push(t);
        Ok(triangles)
    }
    #[test]
    fn cached_ear_blockers_preserve_original_first_ear_and_refusal() {
        for n in [16, 64, 128, 256] {
            let mut points = Vec::new();
            for i in 0..n {
                let theta = std::f64::consts::TAU * i as f64 / n as f64;
                let r = if i % 2 == 0 { 0.45 } else { 0.3 };
                points.push([0.5 + r * theta.cos(), 0.5 + r * theta.sin()]);
            }
            let ring = (0..n).collect::<Vec<_>>();
            let old = original_ear_clip(ring.clone(), &points).unwrap();
            assert_eq!(ear_clip(ring, &points).unwrap(), old);
        }
        // Actual bridge produces repeated directed endpoint uses and
        // nontrivial blockers across two circular holes.
        let mut p = Vec::new();
        let mut rings = Vec::new();
        for (center, r, n, sign) in [
            ([0.5, 0.5], 0.49, 64, 1.),
            ([0.3, 0.5], 0.08, 32, -1.),
            ([0.7, 0.5], 0.08, 32, -1.),
        ] {
            let mut ring = Vec::new();
            for i in 0..n {
                let theta = sign * std::f64::consts::TAU * i as f64 / n as f64;
                ring.push(p.len());
                p.push([center[0] + r * theta.cos(), center[1] + r * theta.sin()]);
            }
            rings.push(ring);
        }
        let bridged = bridge(&rings, &p, |_| Ok(true)).unwrap();
        assert!(bridged.len() > 64);
        let expected = original_ear_clip(bridged.clone(), &p).unwrap();
        assert_eq!(ear_clip(bridged, &p).unwrap(), expected);
        let bad = (0..80).map(|i| [i as f64 / 80., 0.]).collect::<Vec<_>>();
        let ring = (0..bad.len()).collect::<Vec<_>>();
        assert_eq!(ear_clip(ring.clone(), &bad), original_ear_clip(ring, &bad));
        assert!(ear_clip((0..bad.len()).collect(), &bad).is_err());
    }
    #[test]
    fn reused_orientation_is_identical_to_original_segment_predicate() {
        let p = [
            [0., 0.],
            [1., 0.],
            [0.5, 0.],
            [0.5, EPS],
            [0.5, -EPS],
            [0.5, 1.],
            [0.5, -1.],
            [1. + EPS * 2., 0.],
            [1., 1.],
        ];
        for &a in &p {
            for &b in &p {
                for &c in &p {
                    for &d in &p {
                        let (x, y, r, s) = (
                            orient(a, b, c),
                            orient(a, b, d),
                            orient(c, d, a),
                            orient(c, d, b),
                        );
                        let expected = (x * y < 0. && r * s < 0.)
                            || on(a, b, c)
                            || on(a, b, d)
                            || on(c, d, a)
                            || on(c, d, b);
                        assert_eq!(intersect(a, b, c, d), expected);
                    }
                }
            }
        }
    }
}
