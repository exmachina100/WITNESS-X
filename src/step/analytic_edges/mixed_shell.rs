//! Mixed planar/rational STEP shell topology, not an enclosure certificate.
use super::*;
use std::collections::{BTreeMap, VecDeque};

/// One oriented use of a source edge by an admitted original face.
#[derive(Clone, Debug, PartialEq)]
pub struct StepFaceEdgeUse {
    pub(super) face: u64,
    pub(super) bound: u64,
    pub(super) loop_index: usize,
    pub(super) edge_index: usize,
    pub(super) edge: u64,
    pub(super) vertices: [u64; 2],
    pub(super) bound_mm: f64,
}
impl StepFaceEdgeUse {
    pub fn face_id(&self) -> u64 {
        self.face
    }
    pub fn bound_id(&self) -> u64 {
        self.bound
    }
    pub fn edge_id(&self) -> u64 {
        self.edge
    }
    pub fn vertices(&self) -> [u64; 2] {
        self.vertices
    }
    pub fn position_bound_mm(&self) -> f64 {
        self.bound_mm
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum StepShellFace {
    Planar(PlanarStepFace),
    Nurbs(NurbsStepFace),
}
impl StepShellFace {
    pub fn id(&self) -> u64 {
        match self {
            Self::Planar(f) => f.id(),
            Self::Nurbs(f) => f.id(),
        }
    }
    pub fn surface_id(&self) -> u64 {
        match self {
            Self::Planar(f) => f.surface_id(),
            Self::Nurbs(f) => f.surface_id(),
        }
    }
    pub fn bound_ids(&self) -> Vec<u64> {
        match self {
            Self::Planar(f) => f.bound_ids(),
            Self::Nurbs(f) => f.bound_ids(),
        }
    }
    fn uses(&self) -> Result<Vec<StepFaceEdgeUse>, StepError> {
        match self {
            Self::Planar(f) => f.shell_uses(),
            Self::Nurbs(f) => Ok(f.shell_uses()),
        }
    }
    fn sample(
        &self,
        u: &StepFaceEdgeUse,
        t: f64,
        order: usize,
    ) -> Result<([Point; 4], Point), StepError> {
        match self {
            Self::Planar(f) => f.shell_sample(u.loop_index, u.edge_index, t, order),
            Self::Nurbs(f) => f.shell_sample(u.loop_index, u.edge_index, t, order),
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct StepShellEdge {
    id: u64,
    uses: Vec<StepFaceEdgeUse>,
}
impl StepShellEdge {
    pub fn id(&self) -> u64 {
        self.id
    }
    pub fn uses(&self) -> &[StepFaceEdgeUse] {
        &self.uses
    }
    /// Sum of the two admitted edge-to-support positional bounds.
    /// Floating-point guarded estimate, not an outward-rounded interval proof.
    pub fn position_bound_mm(&self) -> Option<f64> {
        if self.uses.len() != 2 {
            return None;
        }
        Some(self.uses[0].bound_mm + self.uses[1].bound_mm)
    }
}

/// Pointwise comparison, using common original EDGE_CURVE fraction,
/// not face traversal direction. Normal angles are diagnostics; sharp
/// edges are permitted and a small sampled angle is not a G1 certificate.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StepSeamReport {
    gaps: [f64; 4],
    angle_degrees: f64,
}
impl StepSeamReport {
    pub fn jet_gaps(&self) -> &[f64; 4] {
        &self.gaps
    }
    pub fn normal_angle_degrees(&self) -> f64 {
        self.angle_degrees
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct TopologicalStepShell {
    id: u64,
    closed: bool,
    faces: Vec<StepShellFace>,
    edges: Vec<StepShellEdge>,
    vertices: Vec<StepVertex>,
    vertex_faces: BTreeMap<u64, Vec<u64>>,
    cycles: Vec<Vec<u64>>,
    euler: isize,
    genus: usize,
}
impl TopologicalStepShell {
    pub fn id(&self) -> u64 {
        self.id
    }
    pub fn is_closed(&self) -> bool {
        self.closed
    }
    pub fn faces(&self) -> &[StepShellFace] {
        &self.faces
    }
    pub fn face(&self, id: u64) -> Option<&StepShellFace> {
        self.faces.iter().find(|f| f.id() == id)
    }
    pub fn edges(&self) -> &[StepShellEdge] {
        &self.edges
    }
    pub fn edge(&self, id: u64) -> Option<&StepShellEdge> {
        self.edges
            .binary_search_by_key(&id, StepShellEdge::id)
            .ok()
            .map(|i| &self.edges[i])
    }
    pub fn vertices(&self) -> &[StepVertex] {
        &self.vertices
    }
    pub fn vertex(&self, id: u64) -> Option<&StepVertex> {
        self.vertices
            .binary_search_by_key(&id, StepVertex::id)
            .ok()
            .map(|i| &self.vertices[i])
    }
    pub fn vertex_faces(&self, id: u64) -> Option<&[u64]> {
        self.vertex_faces.get(&id).map(Vec::as_slice)
    }
    /// Oriented boundary cycles; each begins at its smallest edge ID.
    pub fn boundary_cycles(&self) -> &[Vec<u64>] {
        &self.cycles
    }
    pub fn euler_characteristic(&self) -> isize {
        self.euler
    }
    pub fn genus(&self) -> usize {
        self.genus
    }
    /// Topology alone never verifies geometric enclosure or nonintersection.
    pub fn enclosure_verified(&self) -> bool {
        false
    }

    pub fn seam_report(
        &self,
        edge: u64,
        t: f64,
        order: usize,
    ) -> Result<StepSeamReport, StepError> {
        if !(0.0..=1.0).contains(&t) || order > 3 {
            return Err(Error::InvalidInput.into());
        }
        let e = self.edge(edge).ok_or(invalid(edge))?;
        let [a, b] = e.uses.as_slice() else {
            return Err(invalid(edge));
        };
        let (ja, na) = self
            .face(a.face)
            .ok_or(invalid(a.face))?
            .sample(a, t, order)?;
        let (jb, nb) = self
            .face(b.face)
            .ok_or(invalid(b.face))?
            .sample(b, t, order)?;
        let mut gaps = [0.0; 4];
        for k in 0..=order {
            gaps[k] = distance(ja[k], jb[k]);
            if !gaps[k].is_finite() {
                return Err(Error::Singular.into());
            }
        }
        if gaps[0] > 2.0 * ENDPOINT_MM {
            return Err(Error::ConstraintViolation.into());
        }
        let angle_degrees = crate::norm(crate::cross(na, nb))
            .atan2(dot(na, nb))
            .to_degrees();
        if !angle_degrees.is_finite() {
            return Err(Error::Singular.into());
        }
        Ok(StepSeamReport {
            gaps,
            angle_degrees,
        })
    }
}

type Graph = BTreeMap<u64, Vec<u64>>;
fn link(g: &mut Graph, a: u64, b: u64) {
    g.entry(a).or_default().push(b);
    g.entry(b).or_default().push(a);
}
fn connected(nodes: &BTreeSet<u64>, g: &Graph) -> bool {
    let Some(&start) = nodes.first() else {
        return false;
    };
    let mut seen = BTreeSet::from([start]);
    let mut work = VecDeque::from([start]);
    while let Some(a) = work.pop_front() {
        if let Some(neighbors) = g.get(&a) {
            for &b in neighbors {
                if seen.insert(b) {
                    work.push_back(b);
                }
            }
        }
    }
    seen == *nodes
}

fn boundary_cycles(free: &[(u64, [u64; 2])]) -> Result<Vec<Vec<u64>>, StepError> {
    let mut next = BTreeMap::new();
    let mut previous = BTreeSet::new();
    let mut remaining = BTreeMap::new();
    for &(e, [a, b]) in free {
        if next.insert(a, (b, e)).is_some() || !previous.insert(b) {
            return Err(Error::ConstraintViolation.into());
        }
        remaining.insert(e, a);
    }
    if next.keys().copied().collect::<BTreeSet<_>>() != previous {
        return Err(Error::ConstraintViolation.into());
    }
    let mut cycles = Vec::new();
    while let Some((&first, &start)) = remaining.first_key_value() {
        let mut cycle = Vec::new();
        let mut v = start;
        loop {
            let &(n, e) = next.get(&v).ok_or(Error::ConstraintViolation)?;
            if remaining.remove(&e).is_none() {
                return Err(Error::ConstraintViolation.into());
            }
            cycle.push(e);
            v = n;
            if v == start {
                break;
            }
        }
        if cycle.len() < 3 || cycle[0] != first {
            return Err(Error::ConstraintViolation.into());
        }
        cycles.push(cycle);
    }
    Ok(cycles)
}

impl StepFile {
    /// Validate an orientable combinatorial shell with admitted planar
    /// and projected NURBS faces. Does not imply embedded manifold or
    /// closed material volume; the existing solid API is not widened.
    pub fn topological_shell(&self, id: u64) -> Result<TopologicalStepShell, StepError> {
        let entity = self.entity(id)?;
        let closed = entity.component("CLOSED_SHELL").is_some();
        let a = entity.simple(if closed { "CLOSED_SHELL" } else { "OPEN_SHELL" }, 2)?;
        name(&a[0], id)?;
        let refs = list(&a[1], id)?;
        if !(1..=128).contains(&refs.len()) {
            return Err(StepError::Limit);
        }
        let mut faces = Vec::new();
        let mut ids = BTreeSet::new();
        let mut uses = BTreeMap::<u64, Vec<StepFaceEdgeUse>>::new();
        let mut vertices = BTreeMap::<u64, BTreeSet<u64>>::new();
        let mut face_cells = 0_isize;
        for r in refs {
            let fid = reference(r, id)?;
            if !ids.insert(fid) {
                return Err(invalid(fid));
            }
            let f = self.entity(fid)?.simple("ADVANCED_FACE", 4)?;
            let sid = reference(&f[2], fid)?;
            let face = if self
                .entity(sid)?
                .component("B_SPLINE_SURFACE_WITH_KNOTS")
                .is_some()
            {
                StepShellFace::Nurbs(self.nurbs_face(fid)?)
            } else {
                StepShellFace::Planar(self.advanced_face(fid)?)
            };
            // Each connected face with h holes contributes 1-h.
            face_cells += 2 - face.bound_ids().len() as isize;
            for u in face.uses()? {
                if !u.bound_mm.is_finite() || u.bound_mm > ENDPOINT_MM {
                    return Err(invalid(u.edge));
                }
                for v in u.vertices {
                    vertices.entry(v).or_default().insert(fid);
                }
                let entry = uses.entry(u.edge).or_default();
                if entry.len() >= 2 {
                    return Err(invalid(u.edge));
                }
                entry.push(u);
                if uses.len() > 4096 {
                    return Err(StepError::Limit);
                }
            }
            faces.push(face);
        }
        let mut face_graph = Graph::new();
        let mut fans = BTreeMap::<u64, Graph>::new();
        let mut free_counts = BTreeMap::<(u64, u64), usize>::new();
        let mut free = Vec::new();
        let mut edges = Vec::new();
        for (eid, uses) in uses {
            match uses.as_slice() {
                [a, b] if a.face != b.face && a.vertices == [b.vertices[1], b.vertices[0]] => {
                    link(&mut face_graph, a.face, b.face);
                    for v in a.vertices {
                        link(fans.entry(v).or_default(), a.face, b.face);
                    }
                }
                [a] if !closed => {
                    free.push((eid, a.vertices));
                    for v in a.vertices {
                        *free_counts.entry((v, a.face)).or_default() += 1;
                    }
                }
                _ => return Err(invalid(eid)),
            }
            edges.push(StepShellEdge { id: eid, uses });
        }
        if !connected(&ids, &face_graph) {
            return Err(invalid(id));
        }
        // At a manifold vertex the face link is a single cycle for
        // interior vertices or a single path for boundary vertices.
        let mut points = BTreeSet::new();
        let mut inventory = Vec::new();
        let mut vertex_faces = BTreeMap::new();
        for (v, fs) in vertices {
            let vertex = self.vertex(v)?;
            let key = vertex.point.map(|x| if x == 0.0 { 0 } else { x.to_bits() });
            if !points.insert(key) {
                return Err(invalid(v));
            }
            let empty = Graph::new();
            let fan = fans.get(&v).unwrap_or(&empty);
            if !connected(&fs, fan) {
                return Err(invalid(v));
            }
            let mut free_total = 0;
            for &f in &fs {
                let n = free_counts.get(&(v, f)).copied().unwrap_or(0);
                let degree = fan.get(&f).map_or(0, Vec::len);
                if degree + n != 2 {
                    return Err(invalid(v));
                }
                free_total += n;
            }
            if free_total != 0 && free_total != 2 {
                return Err(invalid(v));
            }
            inventory.push(vertex);
            vertex_faces.insert(v, fs.into_iter().collect());
        }
        let cycles = boundary_cycles(&free)?;
        if closed != cycles.is_empty() {
            return Err(invalid(id));
        }
        let euler = inventory.len() as isize - edges.len() as isize + face_cells;
        let twice_genus = 2 - cycles.len() as isize - euler;
        if twice_genus < 0 || twice_genus % 2 != 0 {
            return Err(invalid(id));
        }
        Ok(TopologicalStepShell {
            id,
            closed,
            faces,
            edges,
            vertices: inventory,
            vertex_faces,
            cycles,
            euler,
            genus: (twice_genus / 2) as usize,
        })
    }
}
