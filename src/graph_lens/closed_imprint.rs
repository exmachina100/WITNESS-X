//! Persistent paired closed-branch imprint on two immutable original
//! curved sheets. Shared edges retain four actual region uses, not a
//! manifold solid. A disposable document replays source geometry before
//! accepting externally supplied correspondence.
use super::{
    intersect_multicell_graph_ellipse, partition_two_circle_graphs, GraphEllipseSpec,
    GraphTwoCircleSpec, MultiCellEllipseError, TwoCircleGraphError,
};
use crate::{
    intersection::{
        partition_surface_pair_by_pcurves, validate_paired_pcurves, PairedPartitionError,
        PairedPcurveLoop, PcurveError, PcurveEvidence,
    },
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, UvCurve},
    Error, Point,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    sync::{
        atomic::{AtomicU64, Ordering},
        Arc,
    },
};
const MAX_HISTORY: usize = 32;
static NEXT_DOCUMENT: AtomicU64 = AtomicU64::new(1);

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ClosedImprintRecipe {
    Clear,
    MulticellEllipse {
        spec: GraphEllipseSpec,
        tolerance_mm: f64,
    },
    TwoCircles {
        spec: GraphTwoCircleSpec,
        tolerance_mm: f64,
    },
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ClosedImprintRef {
    document: u64,
    revision: u64,
}
impl ClosedImprintRef {
    pub fn revision(self) -> u64 {
        self.revision
    }
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ClosedImprintEdit {
    pub target: ClosedImprintRef,
    pub recipe: ClosedImprintRecipe,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ImprintRegionRole {
    Outside,
    Inside(usize),
}
#[derive(Clone, Debug, PartialEq)]
pub struct ImprintRegion {
    pub id: u64,
    pub source_side: usize,
    pub original_face_id: u64,
    pub role: ImprintRegionRole,
    pub geometry: FreeTrimRegion,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ImprintArcUse {
    pub region_id: u64,
    pub ring: usize,
    pub arc: usize,
    /// Hole sense is opposite the stored original UV parameter traversal.
    /// This does not reverse or alter the original paired pcurve.
    pub hole_sense: bool,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ImprintEdgeRole {
    SourceBoundary { side: usize, arc: usize },
    PairedLoop { loop_index: usize, segment: usize },
}
#[derive(Clone, Debug, PartialEq)]
pub struct ImprintVertex {
    pub id: u64,
    /// Original source UV and source world lift for each incident sheet.
    /// For a paired vertex, no averaging/snap of two source lifts.
    pub uv: [Option<[f64; 2]>; 2],
    pub lifted: [Option<Point>; 2],
}
#[derive(Clone, Debug, PartialEq)]
pub struct ImprintEdge {
    pub id: u64,
    pub vertices: [u64; 2],
    pub role: ImprintEdgeRole,
    pub pcurves: [Option<UvCurve>; 2],
    pub uses: Vec<ImprintArcUse>,
    pub evidence: Option<PcurveEvidence>,
    /// Original source knot cells AU,AV,BU,BV where applicable.
    pub cells: Option<[[f64; 2]; 4]>,
}
#[derive(Clone, Debug, PartialEq)]
pub struct ClosedImprintGraph {
    pub original_face_ids: [u64; 2],
    pub recipe: ClosedImprintRecipe,
    pub regions: BTreeMap<u64, ImprintRegion>,
    pub vertices: BTreeMap<u64, ImprintVertex>,
    pub edges: BTreeMap<u64, ImprintEdge>,
}
impl ClosedImprintGraph {
    /// Two intersecting sheets, with four uses per shared edge.
    pub fn is_closed_manifold_solid(&self) -> bool {
        false
    }
    pub fn paired_edge_count(&self) -> usize {
        self.edges
            .values()
            .filter(|e| matches!(e.role, ImprintEdgeRole::PairedLoop { .. }))
            .count()
    }
}
#[derive(Clone, Debug, PartialEq)]
pub enum ClosedImprintError {
    InvalidInput,
    IdentityExhausted,
    RevisionExhausted,
    StaleReference,
    StaleProposal,
    ReplayMismatch,
    Topology,
    Geometry(Error),
    MultiCell(MultiCellEllipseError),
    Circles(TwoCircleGraphError),
    Partition(PairedPartitionError),
    Pcurve(PcurveError),
    NoUndo,
    NoRedo,
}
type R<T> = Result<T, ClosedImprintError>;
fn next(id: &mut u64) -> R<u64> {
    let out = *id;
    *id = id
        .checked_add(1)
        .ok_or(ClosedImprintError::IdentityExhausted)?;
    Ok(out)
}
fn rectangle(s: &Surface) -> R<FreeTrimRegion> {
    let [u0, u1] = s.axes().0.domain();
    let [v0, v1] = s.axes().1.domain();
    let p = [[u0, v0], [u1, v0], [u1, v1], [u0, v1]];
    let a = Axis::new(1, vec![0., 0., 1., 1.]).map_err(ClosedImprintError::Geometry)?;
    let curves = (0..4)
        .map(|i| UvCurve::new(a.clone(), vec![p[i], p[(i + 1) % 4]], vec![1.; 2]))
        .collect::<Result<Vec<_>, _>>()
        .map_err(ClosedImprintError::Geometry)?;
    FreeTrimRegion::new(s.clone(), curves, vec![]).map_err(ClosedImprintError::Geometry)
}
fn vertex(id: u64, source: &[Surface; 2], uv: [Option<[f64; 2]>; 2]) -> R<ImprintVertex> {
    let mut lifted = [None; 2];
    for (i, p) in uv.iter().enumerate() {
        if let Some(p) = p {
            lifted[i] = Some(
                source[i]
                    .jet_ordered(p[0], p[1], 0)
                    .map_err(ClosedImprintError::Geometry)?[0][0],
            );
        }
    }
    Ok(ImprintVertex { id, uv, lifted })
}
fn base(source: &[Surface; 2], ids: [u64; 2], counter: &mut u64) -> R<ClosedImprintGraph> {
    let mut graph = ClosedImprintGraph {
        original_face_ids: ids,
        recipe: ClosedImprintRecipe::Clear,
        regions: BTreeMap::new(),
        vertices: BTreeMap::new(),
        edges: BTreeMap::new(),
    };
    for (side, s) in source.iter().enumerate() {
        let region = rectangle(s)?;
        let rid = next(counter)?;
        let mut v = [0; 4];
        for (arc, c) in region.loops()[0].iter().enumerate() {
            let mut uv = [None; 2];
            uv[side] = Some(c.poles()[0]);
            v[arc] = next(counter)?;
            graph.vertices.insert(v[arc], vertex(v[arc], source, uv)?);
        }
        for (arc, c) in region.loops()[0].iter().enumerate() {
            let mut pcurves = [None, None];
            pcurves[side] = Some(c.clone());
            let id = next(counter)?;
            graph.edges.insert(
                id,
                ImprintEdge {
                    id,
                    vertices: [v[arc], v[(arc + 1) % 4]],
                    role: ImprintEdgeRole::SourceBoundary { side, arc },
                    pcurves,
                    uses: vec![ImprintArcUse {
                        region_id: rid,
                        ring: 0,
                        arc,
                        hole_sense: false,
                    }],
                    evidence: None,
                    cells: None,
                },
            );
        }
        graph.regions.insert(
            rid,
            ImprintRegion {
                id: rid,
                source_side: side,
                original_face_id: ids[side],
                role: ImprintRegionRole::Outside,
                geometry: region,
            },
        );
    }
    Ok(graph)
}
struct Partitions {
    outside: [FreeTrimRegion; 2],
    inside: [Vec<FreeTrimRegion>; 2],
    loops: Vec<PairedPcurveLoop>,
    cells: Vec<Vec<[[f64; 2]; 4]>>,
    tolerance: f64,
}
fn partitions(source: &[Surface; 2], recipe: ClosedImprintRecipe) -> R<Partitions> {
    use ClosedImprintError::*;
    match recipe {
        ClosedImprintRecipe::Clear => Err(InvalidInput),
        ClosedImprintRecipe::MulticellEllipse { spec, tolerance_mm } => {
            let p = intersect_multicell_graph_ellipse(&source[0], &source[1], spec, tolerance_mm)
                .map_err(MultiCell)?;
            let q =
                partition_surface_pair_by_pcurves(&source[0], &source[1], &p.paired, tolerance_mm)
                    .map_err(Partition)?;
            Ok(Partitions {
                outside: [q.a.outside, q.b.outside],
                inside: [vec![q.a.inside], vec![q.b.inside]],
                loops: vec![p.paired],
                cells: vec![p.segment_cells],
                tolerance: tolerance_mm,
            })
        }
        ClosedImprintRecipe::TwoCircles { spec, tolerance_mm } => {
            let q = partition_two_circle_graphs(&source[0], &source[1], spec, tolerance_mm)
                .map_err(Circles)?;
            Ok(Partitions {
                outside: [q.a.outside, q.b.outside],
                inside: [q.a.disks.into(), q.b.disks.into()],
                loops: q.paired_loops.into(),
                cells: vec![vec![], vec![]],
                tolerance: tolerance_mm,
            })
        }
    }
}
fn build(
    source: &[Surface; 2],
    original: &ClosedImprintGraph,
    recipe: ClosedImprintRecipe,
    counter: &mut u64,
) -> R<ClosedImprintGraph> {
    use ClosedImprintError::*;
    let mut graph = original.clone();
    if recipe == ClosedImprintRecipe::Clear {
        return Ok(graph);
    }
    let part = partitions(source, recipe)?;
    graph.recipe = recipe;
    let ids = std::array::from_fn::<_, 2, _>(|side| {
        graph
            .regions
            .values()
            .find(|r| r.source_side == side)
            .map(|r| r.id)
    });
    let [Some(a), Some(b)] = ids else {
        return Err(Topology);
    };
    let outside = [a, b];
    for (side, geometry) in part.outside.into_iter().enumerate() {
        graph
            .regions
            .get_mut(&outside[side])
            .ok_or(Topology)?
            .geometry = geometry;
    }
    let mut inside = [vec![], vec![]];
    for (side, regions) in part.inside.into_iter().enumerate() {
        for (loop_index, geometry) in regions.into_iter().enumerate() {
            let id = next(counter)?;
            inside[side].push(id);
            graph.regions.insert(
                id,
                ImprintRegion {
                    id,
                    source_side: side,
                    original_face_id: graph.original_face_ids[side],
                    role: ImprintRegionRole::Inside(loop_index),
                    geometry,
                },
            );
        }
    }
    for (loop_index, lp) in part.loops.iter().enumerate() {
        let n = lp.segments.len();
        let mut vertices = Vec::with_capacity(n);
        for p in &lp.segments {
            let id = next(counter)?;
            vertices.push(id);
            graph.vertices.insert(
                id,
                vertex(id, source, [Some(p.a.poles()[0]), Some(p.b.poles()[0])])?,
            );
        }
        for (segment, p) in lp.segments.iter().enumerate() {
            let id = next(counter)?;
            let evidence =
                validate_paired_pcurves(&source[0], &source[1], &p.a, &p.b, part.tolerance)
                    .map_err(Pcurve)?;
            let mut uses = vec![];
            for side in 0..2 {
                uses.push(ImprintArcUse {
                    region_id: outside[side],
                    ring: loop_index + 1,
                    arc: segment,
                    hole_sense: true,
                });
                uses.push(ImprintArcUse {
                    region_id: inside[side][loop_index],
                    ring: 0,
                    arc: segment,
                    hole_sense: false,
                });
            }
            graph.edges.insert(
                id,
                ImprintEdge {
                    id,
                    vertices: [vertices[segment], vertices[(segment + 1) % n]],
                    role: ImprintEdgeRole::PairedLoop {
                        loop_index,
                        segment,
                    },
                    pcurves: [Some(p.a.clone()), Some(p.b.clone())],
                    uses,
                    evidence: Some(evidence),
                    cells: part.cells[loop_index].get(segment).copied(),
                },
            );
        }
    }
    audit(source, &graph)?;
    Ok(graph)
}
fn audit(source: &[Surface; 2], g: &ClosedImprintGraph) -> R<()> {
    use ClosedImprintError::*;
    let mut all = BTreeSet::new();
    for (id, r) in &g.regions {
        if *id != r.id
            || r.source_side > 1
            || r.original_face_id != g.original_face_ids[r.source_side]
            || r.geometry.surface() != &source[r.source_side]
        {
            return Err(Topology);
        }
        for (i, ring) in r.geometry.loops().iter().enumerate() {
            for j in 0..ring.len() {
                all.insert((*id, i, j));
            }
        }
    }
    let mut degree = BTreeMap::<u64, usize>::new();
    for (id, e) in &g.edges {
        if *id != e.id || e.vertices[0] == e.vertices[1] {
            return Err(Topology);
        }
        let paired = matches!(e.role, ImprintEdgeRole::PairedLoop { .. });
        if e.uses.len() != if paired { 4 } else { 1 } || paired != e.evidence.is_some() {
            return Err(Topology);
        }
        let mut sides = [0; 2];
        for u in &e.uses {
            if !all.remove(&(u.region_id, u.ring, u.arc)) {
                return Err(Topology);
            }
            let r = g.regions.get(&u.region_id).ok_or(Topology)?;
            let side = r.source_side;
            sides[side] += 1;
            let c = r
                .geometry
                .loops()
                .get(u.ring)
                .and_then(|r| r.get(u.arc))
                .ok_or(Topology)?;
            if e.pcurves[side].as_ref() != Some(c) || u.hole_sense != (u.ring != 0) {
                return Err(Topology);
            }
            for (i, v) in e.vertices.iter().enumerate() {
                let v = g.vertices.get(v).ok_or(Topology)?;
                let uv = if i == 0 {
                    c.poles().first()
                } else {
                    c.poles().last()
                };
                if v.uv[side].as_ref() != uv {
                    return Err(Topology);
                }
            }
        }
        if paired
            && (sides != [2, 2]
                || e.pcurves[0].as_ref().ok_or(Topology)?.axis().domain()
                    != e.pcurves[1].as_ref().ok_or(Topology)?.axis().domain())
        {
            return Err(Topology);
        }
        for v in e.vertices {
            *degree.entry(v).or_default() += 1;
        }
    }
    if !all.is_empty() || degree.len() != g.vertices.len() || degree.values().any(|x| *x != 2) {
        return Err(Topology);
    }
    for (id, v) in &g.vertices {
        if *id != v.id || vertex(*id, source, v.uv)? != *v {
            return Err(Topology);
        }
    }
    Ok(())
}

#[derive(Debug)]
pub struct ClosedImprintProposal {
    edit: ClosedImprintEdit,
    candidate: Arc<ClosedImprintGraph>,
    next_id: u64,
}
impl ClosedImprintProposal {
    pub fn candidate(&self) -> &ClosedImprintGraph {
        &self.candidate
    }
}
#[derive(Debug)]
pub struct ClosedImprintDocument {
    id: u64,
    revision: u64,
    source: [Surface; 2],
    original: Arc<ClosedImprintGraph>,
    current: Arc<ClosedImprintGraph>,
    next_id: u64,
    undo: Vec<Arc<ClosedImprintGraph>>,
    redo: Vec<Arc<ClosedImprintGraph>>,
}
impl ClosedImprintDocument {
    pub fn new(source: [Surface; 2], original_face_ids: [u64; 2]) -> R<Self> {
        use ClosedImprintError::*;
        if original_face_ids.contains(&0) || original_face_ids[0] == original_face_ids[1] {
            return Err(InvalidInput);
        }
        let mut next_id = 1;
        let original = Arc::new(base(&source, original_face_ids, &mut next_id)?);
        audit(&source, &original)?;
        let id = loop {
            let id = NEXT_DOCUMENT.load(Ordering::Relaxed);
            let n = id.checked_add(1).ok_or(IdentityExhausted)?;
            if NEXT_DOCUMENT
                .compare_exchange_weak(id, n, Ordering::Relaxed, Ordering::Relaxed)
                .is_ok()
            {
                break id;
            }
        };
        Ok(Self {
            id,
            revision: 0,
            source,
            original: original.clone(),
            current: original,
            next_id,
            undo: vec![],
            redo: vec![],
        })
    }
    pub fn selected(&self) -> ClosedImprintRef {
        ClosedImprintRef {
            document: self.id,
            revision: self.revision,
        }
    }
    pub fn current(&self) -> &ClosedImprintGraph {
        &self.current
    }
    pub fn original_surfaces(&self) -> &[Surface; 2] {
        &self.source
    }
    fn replay(&self, recipe: ClosedImprintRecipe) -> R<(Arc<ClosedImprintGraph>, u64)> {
        if recipe == self.current.recipe {
            return Ok((self.current.clone(), self.next_id));
        }
        let mut next_id = self.next_id;
        let g = build(&self.source, &self.original, recipe, &mut next_id)?;
        Ok((Arc::new(g), next_id))
    }
    pub fn preview(&self, edit: ClosedImprintEdit) -> R<ClosedImprintProposal> {
        if edit.target != self.selected() {
            return Err(ClosedImprintError::StaleReference);
        }
        let (candidate, next_id) = self.replay(edit.recipe)?;
        Ok(ClosedImprintProposal {
            edit,
            candidate,
            next_id,
        })
    }
    pub fn commit(
        &mut self,
        proposal: ClosedImprintProposal,
        correspondence: &ClosedImprintGraph,
    ) -> R<bool> {
        use ClosedImprintError::*;
        if proposal.edit.target != self.selected() {
            return Err(StaleProposal);
        }
        let (candidate, id) = self.replay(proposal.edit.recipe)?;
        if candidate != proposal.candidate
            || id != proposal.next_id
            || candidate.as_ref() != correspondence
        {
            return Err(ReplayMismatch);
        }
        audit(&self.source, correspondence)?;
        if candidate == self.current {
            return Ok(false);
        }
        let revision = self.revision.checked_add(1).ok_or(RevisionExhausted)?;
        self.undo.push(self.current.clone());
        if self.undo.len() > MAX_HISTORY {
            self.undo.remove(0);
        }
        self.redo.clear();
        self.current = candidate;
        self.next_id = id;
        self.revision = revision;
        Ok(true)
    }
    pub fn undo(&mut self) -> R<()> {
        use ClosedImprintError::*;
        let revision = self.revision.checked_add(1).ok_or(RevisionExhausted)?;
        let g = self.undo.pop().ok_or(NoUndo)?;
        self.redo.push(std::mem::replace(&mut self.current, g));
        self.revision = revision;
        Ok(())
    }
    pub fn redo(&mut self) -> R<()> {
        use ClosedImprintError::*;
        let revision = self.revision.checked_add(1).ok_or(RevisionExhausted)?;
        let g = self.redo.pop().ok_or(NoRedo)?;
        self.undo.push(std::mem::replace(&mut self.current, g));
        self.revision = revision;
        Ok(())
    }
}
