//! Native Boolean reconstruction after a verified split/classification stage.
//! No mesh classification, automatic intersection search, proximity sewing
//! or implied embedding certificate for abstract reconstructed topology.
//! The first proof producer is the bounded ordered graph-lens adapter.
use crate::{
    sewing::{sew_closed_native_trim_shell, NativeSewError, NativeSewFace, NativeTrimShell},
    trim::FreeTrimRegion,
    Error,
};
use std::{
    cmp::Ordering,
    collections::{BTreeMap, BTreeSet},
};

type Uv = [f64; 2];
type Bounds = [[f64; 2]; 2];
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct NativeBooleanSourceFace {
    /// First or second original native operand, never a generated face ID.
    pub operand: usize,
    pub face_id: u64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NativeBooleanSplitPart {
    pub source: NativeBooleanSourceFace,
    /// Actual original-source UV trimmed geometry and explicit paired IDs.
    pub face: NativeSewFace,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NativeBooleanOperation {
    Union,
    Intersection,
    Difference,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NativeBooleanPartLocation {
    Inside,
    Outside,
    Coincident,
    Unresolved,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativeBooleanRelationEvidence {
    pub location: NativeBooleanPartLocation,
    /// Whole-support normalized coefficient proof against other lower/upper.
    pub lower_order: Ordering,
    pub upper_order: Ordering,
    pub min_nonzero_coefficient_gap_mm: f64,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum NativeBooleanArcOrigin {
    OriginalBoundary {
        source_edge_id: u64,
        original_arc_index: usize,
        /// Exact original native line-pcurve parameter interval in traversal order.
        source_parameters: [f64; 2],
        /// Exact original corner ID where retained; new subdivision stations are None.
        source_vertices: [Option<u64>; 2],
    },
    Partition,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativeBooleanArcEvidence {
    pub source: NativeBooleanSourceFace,
    pub part_id: u64,
    pub edge_id: u64,
    pub vertices: [u64; 2],
    pub native_uv: [Uv; 2],
    pub origin: NativeBooleanArcOrigin,
}
#[derive(Clone, Debug, PartialEq)]
pub struct ClassifiedNativeBooleanPart {
    pub part: NativeBooleanSplitPart,
    pub relation: NativeBooleanRelationEvidence,
    pub arcs: Vec<NativeBooleanArcEvidence>,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct NativeBooleanCoverage {
    pub source: NativeBooleanSourceFace,
    pub part_count: usize,
    /// Exact coordinate cells, each covered by exactly one original part.
    pub cell_count: usize,
}
/// Opaque validation result; relation values cannot be fabricated by a
/// consumer and injected into the generic reconstruction entry point.
/// Future exact partition/classification producers may populate this
/// only after providing their own coverage and membership proofs.
#[derive(Clone, Debug, PartialEq)]
pub struct ClassifiedNativeBooleanParts {
    parts: Vec<ClassifiedNativeBooleanPart>,
    coverage: Vec<NativeBooleanCoverage>,
    split_operands: [NativeTrimShell; 2],
    tolerance_mm: f64,
}
impl ClassifiedNativeBooleanParts {
    pub fn parts(&self) -> &[ClassifiedNativeBooleanPart] {
        &self.parts
    }
    pub fn coverage(&self) -> &[NativeBooleanCoverage] {
        &self.coverage
    }
    /// Whole independently sewn split original operands, not Boolean output.
    pub fn split_operands(&self) -> &[NativeTrimShell; 2] {
        &self.split_operands
    }
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativeBooleanOutputFaceSource {
    pub source: NativeBooleanSourceFace,
    pub part_id: u64,
    pub relation: NativeBooleanPartLocation,
    pub reversed_from_source: bool,
}
#[derive(Clone, Debug, PartialEq)]
pub struct ReconstructedNativeBooleanShell {
    shell: NativeTrimShell,
    operation: NativeBooleanOperation,
    provenance: BTreeMap<u64, NativeBooleanOutputFaceSource>,
    edges: BTreeMap<u64, Vec<NativeBooleanArcEvidence>>,
}
impl ReconstructedNativeBooleanShell {
    pub fn shell(&self) -> &NativeTrimShell {
        &self.shell
    }
    pub fn operation(&self) -> NativeBooleanOperation {
        self.operation
    }
    pub fn face_source(&self, part_id: u64) -> Option<NativeBooleanOutputFaceSource> {
        self.provenance.get(&part_id).copied()
    }
    pub fn edge_sources(&self, edge_id: u64) -> Option<&[NativeBooleanArcEvidence]> {
        self.edges.get(&edge_id).map(Vec::as_slice)
    }
    /// Abstract oriented native manifold, not a generic embedding/volume proof.
    pub fn enclosure_verified(&self) -> bool {
        false
    }
}
#[derive(Clone, Debug, PartialEq)]
pub enum NativeBooleanReconstructionError {
    InvalidInput,
    InvalidPart(u64),
    UnknownSource(NativeBooleanSourceFace),
    Coverage(NativeBooleanSourceFace),
    Lineage {
        operand: usize,
        edge_id: u64,
    },
    VertexLineage {
        operand: usize,
        source_vertex_id: u64,
    },
    IncompatibleProjection,
    IncompatibleBoundary,
    Coincident(NativeBooleanSourceFace),
    Unresolved(NativeBooleanSourceFace),
    Geometry(Error),
    Sewing {
        operand: Option<usize>,
        error: NativeSewError,
    },
    EmptyResult,
    NonSingleComponent,
    ReferenceMismatch,
    Reference(crate::graph_lens::GraphLensBooleanError),
}
type R<T> = Result<T, NativeBooleanReconstructionError>;

fn valid_tolerance(t: f64) -> bool {
    t.is_finite() && 0. < t && t <= 0.01
}
fn exact_add(a: f64, b: f64) -> Option<f64> {
    let s = a + b;
    let bp = s - a;
    (s.is_finite()
        && (a - (s - bp)) + (b - bp) == 0.
        && [a, b, s].iter().all(|x| *x == 0. || x.abs() >= 1e-180))
    .then_some(s)
}
fn exact_mul(a: f64, b: f64) -> Option<f64> {
    let p = a * b;
    (p.is_finite()
        && a.mul_add(b, -p) == 0.
        && [a, b, p].iter().all(|x| *x == 0. || x.abs() >= 1e-180)
        && (a == 0. || b == 0. || p != 0.))
        .then_some(p)
}
fn affine_exact(lo: f64, hi: f64, t: f64) -> Option<f64> {
    exact_add(lo, exact_mul(exact_add(hi, -lo)?, t)?)
}
fn full_bounds(region: &FreeTrimRegion) -> Bounds {
    let s = region.surface();
    [s.axes().0.domain(), s.axes().1.domain()]
}
/// Exact linear 4-arc orthogonal UV ring geometry and its native traversal.
fn rect(region: &FreeTrimRegion) -> Option<(Bounds, bool)> {
    let [ring] = region.loops() else {
        return None;
    };
    if ring.len() != 4
        || ring.iter().any(|c| {
            c.axis().degree() != 1
                || c.poles().len() != 2
                || c.weights().len() != 2
                || c.weights()[0] != c.weights()[1]
        })
    {
        return None;
    }
    let starts: [Uv; 4] = std::array::from_fn(|i| ring[i].poles()[0]);
    let bounds: Bounds = std::array::from_fn(|k| {
        [
            starts.iter().map(|p| p[k]).fold(f64::INFINITY, f64::min),
            starts
                .iter()
                .map(|p| p[k])
                .fold(f64::NEG_INFINITY, f64::max),
        ]
    });
    if bounds
        .iter()
        .any(|x| !x[0].is_finite() || !x[1].is_finite() || x[0] >= x[1])
    {
        return None;
    }
    let [[u0, u1], [v0, v1]] = bounds;
    let cs = [[u0, v0], [u1, v0], [u1, v1], [u0, v1]];
    let start = cs.iter().position(|x| *x == starts[0])?;
    let ccw = starts[1] == cs[(start + 1) % 4];
    for (j, c) in ring.iter().enumerate() {
        let i = if ccw {
            (start + j) % 4
        } else {
            (start + 4 - j) % 4
        };
        let next = if ccw { (i + 1) % 4 } else { (i + 3) % 4 };
        if c.poles() != [cs[i], cs[next]] {
            return None;
        }
    }
    Some((bounds, ccw))
}
fn source_face(
    shells: [&NativeTrimShell; 2],
    source: NativeBooleanSourceFace,
) -> R<&NativeSewFace> {
    shells
        .get(source.operand)
        .and_then(|s| s.faces().iter().find(|f| f.id == source.face_id))
        .ok_or(NativeBooleanReconstructionError::UnknownSource(source))
}

fn arc_evidence(
    part: &NativeBooleanSplitPart,
    source: &NativeSewFace,
    index: usize,
) -> R<NativeBooleanArcEvidence> {
    use NativeBooleanReconstructionError::*;
    let curve = &part.face.region.loops()[0][index];
    let uv = [curve.poles()[0], curve.poles()[1]];
    let arc = part.face.arcs[index];
    let bad = || Lineage {
        operand: part.source.operand,
        edge_id: arc.edge_id,
    };
    if arc.edge_id == 0
        || arc.vertices.contains(&0)
        || arc.vertices[0] == arc.vertices[1]
        || arc.vertices[1] != part.face.arcs[(index + 1) % 4].vertices[0]
    {
        return Err(bad());
    }
    let mut origin = NativeBooleanArcOrigin::Partition;
    let bounds = full_bounds(&source.region);
    let boundary = (0..2).any(|k| uv[0][k] == uv[1][k] && bounds[k].contains(&uv[0][k]));
    if boundary {
        let mut result = None;
        for (j, c) in source.region.loops()[0].iter().enumerate() {
            let [a, b] = [c.poles()[0], c.poles()[1]];
            let varying = usize::from(a[0] == b[0]);
            let fix = 1 - varying;
            if uv.iter().any(|p| {
                p[fix] != a[fix]
                    || p[varying] < a[varying].min(b[varying])
                    || p[varying] > a[varying].max(b[varying])
            }) {
                continue;
            }
            if result.is_some() {
                return Err(bad());
            }
            let den = exact_add(b[varying], -a[varying]).ok_or_else(bad)?;
            if den == 0. {
                continue;
            }
            let [lo, hi] = c.axis().domain();
            let mut parameters = [0.; 2];
            let mut vertices = [None; 2];
            for k in 0..2 {
                let x = exact_add(uv[k][varying], -a[varying]).ok_or_else(bad)?;
                let t = x / den;
                if !t.is_finite() || !(0. ..=1.).contains(&t) || exact_mul(t, den) != Some(x) {
                    return Err(bad());
                }
                parameters[k] = affine_exact(lo, hi, t).ok_or_else(bad)?;
                vertices[k] = if t == 0. {
                    Some(source.arcs[j].vertices[0])
                } else if t == 1. {
                    Some(source.arcs[j].vertices[1])
                } else {
                    None
                };
            }
            result = Some(NativeBooleanArcOrigin::OriginalBoundary {
                source_edge_id: source.arcs[j].edge_id,
                original_arc_index: j,
                source_parameters: parameters,
                source_vertices: vertices,
            });
        }
        origin = result.ok_or_else(bad)?;
    }
    Ok(NativeBooleanArcEvidence {
        source: part.source,
        part_id: part.face.id,
        edge_id: arc.edge_id,
        vertices: arc.vertices,
        native_uv: uv,
        origin,
    })
}
fn verify_cover(
    source: NativeBooleanSourceFace,
    full: Bounds,
    parts: &[Bounds],
) -> R<NativeBooleanCoverage> {
    use NativeBooleanReconstructionError::*;
    if !(1..=64).contains(&parts.len()) {
        return Err(Coverage(source));
    }
    let mut lines = [full[0].to_vec(), full[1].to_vec()];
    for r in parts {
        for k in 0..2 {
            if r[k][0] < full[k][0] || r[k][1] > full[k][1] {
                return Err(Coverage(source));
            }
            lines[k].extend_from_slice(&r[k]);
        }
    }
    for x in &mut lines {
        x.sort_by(f64::total_cmp);
        x.dedup_by(|a, b| *a == *b);
    }
    let mut cell_count = 0;
    for u in lines[0].windows(2) {
        for v in lines[1].windows(2) {
            let n = parts
                .iter()
                .filter(|r| {
                    r[0][0] <= u[0] && u[1] <= r[0][1] && r[1][0] <= v[0] && v[1] <= r[1][1]
                })
                .count();
            if n != 1 {
                return Err(Coverage(source));
            }
            cell_count += 1;
        }
    }
    Ok(NativeBooleanCoverage {
        source,
        part_count: parts.len(),
        cell_count,
    })
}
/// Validate explicit rectangular original-support subdivisions. Exact UV
/// coverage is a coordinate-cell proof, not a surface sample test. Shared
/// part edges must retain a common original edge ID on that operand or
/// a reversed exact same-source internal UV segment. The actual split
/// operand shells are independently re-sewn before any Boolean selection.
type RectangularPartitionProof = (
    Vec<Vec<NativeBooleanArcEvidence>>,
    Vec<NativeBooleanCoverage>,
    [NativeTrimShell; 2],
);
fn validate_rectangular_partitions(
    shells: [&NativeTrimShell; 2],
    parts: &[NativeBooleanSplitPart],
    tolerance_mm: f64,
) -> R<RectangularPartitionProof> {
    use NativeBooleanReconstructionError::*;
    if !valid_tolerance(tolerance_mm) || !(1..=512).contains(&parts.len()) {
        return Err(InvalidInput);
    }
    let mut ids = BTreeSet::new();
    let mut groups = BTreeMap::<NativeBooleanSourceFace, Vec<Bounds>>::new();
    let mut all_arcs = Vec::new();
    let mut by_edge = BTreeMap::<(usize, u64), Vec<NativeBooleanArcEvidence>>::new();
    let mut vertex_forward = BTreeMap::<(usize, u64), u64>::new();
    let mut vertex_reverse = BTreeMap::<(usize, u64), u64>::new();
    for part in parts {
        let src = source_face(shells, part.source)?;
        let bad = || InvalidPart(part.face.id);
        let (full, sense) = rect(&src.region).ok_or_else(bad)?;
        let (bounds, part_sense) = rect(&part.face.region).ok_or_else(bad)?;
        if full != full_bounds(&src.region)
            || part.face.region.surface() != src.region.surface()
            || part.face.reversed != src.reversed
            || part_sense != sense
            || part.face.arcs.len() != 4
            || src.arcs.len() != 4
            || part.face.id == 0
            || !ids.insert(part.face.id)
        {
            return Err(bad());
        }
        groups.entry(part.source).or_default().push(bounds);
        let mut arcs = Vec::new();
        for i in 0..4 {
            let arc = arc_evidence(part, src, i)?;
            if let NativeBooleanArcOrigin::OriginalBoundary {
                source_vertices, ..
            } = arc.origin
            {
                for (k, old) in source_vertices.into_iter().enumerate() {
                    if let Some(old) = old {
                        let new = arc.vertices[k];
                        let operand = part.source.operand;
                        if vertex_forward
                            .insert((operand, old), new)
                            .is_some_and(|v| v != new)
                            || vertex_reverse
                                .insert((operand, new), old)
                                .is_some_and(|v| v != old)
                        {
                            return Err(VertexLineage {
                                operand,
                                source_vertex_id: old,
                            });
                        }
                    }
                }
            }
            by_edge
                .entry((part.source.operand, arc.edge_id))
                .or_default()
                .push(arc);
            arcs.push(arc);
        }
        all_arcs.push(arcs);
    }
    let mut coverage = Vec::new();
    for (operand, shell) in shells.into_iter().enumerate() {
        for face in shell.faces() {
            let src = NativeBooleanSourceFace {
                operand,
                face_id: face.id,
            };
            let group = groups.get(&src).ok_or(Coverage(src))?;
            coverage.push(verify_cover(src, full_bounds(&face.region), group)?);
        }
        if vertex_forward
            .keys()
            .filter(|(op, _)| *op == operand)
            .count()
            != shell.vertex_count()
        {
            return Err(InvalidInput);
        }
    }
    for ((operand, edge_id), arcs) in by_edge {
        let [a, b] = arcs.as_slice() else {
            return Err(Lineage { operand, edge_id });
        };
        let shared = match (a.origin, b.origin) {
            (
                NativeBooleanArcOrigin::OriginalBoundary {
                    source_edge_id: a, ..
                },
                NativeBooleanArcOrigin::OriginalBoundary {
                    source_edge_id: b, ..
                },
            ) => a == b,
            (NativeBooleanArcOrigin::Partition, NativeBooleanArcOrigin::Partition) => {
                a.source == b.source && a.native_uv == [b.native_uv[1], b.native_uv[0]]
            }
            _ => false,
        };
        if !shared {
            return Err(Lineage { operand, edge_id });
        }
    }
    let mut split = Vec::new();
    for (operand, original) in shells.into_iter().enumerate() {
        let faces: Vec<_> = parts
            .iter()
            .filter(|p| p.source.operand == operand)
            .map(|p| p.face.clone())
            .collect();
        let sewn = sew_closed_native_trim_shell(&faces, tolerance_mm).map_err(|error| Sewing {
            operand: Some(operand),
            error,
        })?;
        if sewn.euler_characteristic() != original.euler_characteristic()
            || sewn.genus() != original.genus()
        {
            return Err(InvalidInput);
        }
        split.push(sewn);
    }
    Ok((
        all_arcs,
        coverage,
        split.try_into().map_err(|_| InvalidInput)?,
    ))
}

/// Reusable selection and orientation truth table after an immutable whole-part
/// classification proof. An inside B piece is reversed for regularized A−B.
/// Coincident or unresolved faces refuse; this does not guess ownership from
/// mesh samples, automatically split or stitch, or certify generic volume.
pub fn reconstruct_native_boolean_shell(
    parts: &ClassifiedNativeBooleanParts,
    operation: NativeBooleanOperation,
    tolerance_mm: f64,
) -> R<ReconstructedNativeBooleanShell> {
    use NativeBooleanReconstructionError::*;
    if !valid_tolerance(tolerance_mm) || tolerance_mm > parts.tolerance_mm {
        return Err(InvalidInput);
    }
    let mut faces = Vec::new();
    let mut provenance = BTreeMap::new();
    let mut edges = BTreeMap::<u64, Vec<NativeBooleanArcEvidence>>::new();
    for p in &parts.parts {
        let inside = match p.relation.location {
            NativeBooleanPartLocation::Inside => true,
            NativeBooleanPartLocation::Outside => false,
            NativeBooleanPartLocation::Coincident => return Err(Coincident(p.part.source)),
            NativeBooleanPartLocation::Unresolved => return Err(Unresolved(p.part.source)),
        };
        let (keep, reverse) = match operation {
            NativeBooleanOperation::Union => (!inside, false),
            NativeBooleanOperation::Intersection => (inside, false),
            NativeBooleanOperation::Difference if p.part.source.operand == 0 => (!inside, false),
            NativeBooleanOperation::Difference => (inside, true),
        };
        if !keep {
            continue;
        }
        let mut f = p.part.face.clone();
        f.reversed ^= reverse;
        provenance.insert(
            f.id,
            NativeBooleanOutputFaceSource {
                source: p.part.source,
                part_id: f.id,
                relation: p.relation.location,
                reversed_from_source: reverse,
            },
        );
        for arc in &p.arcs {
            edges.entry(arc.edge_id).or_default().push(*arc);
        }
        faces.push(f);
    }
    if faces.is_empty() {
        return Err(EmptyResult);
    }
    let shell = sew_closed_native_trim_shell(&faces, tolerance_mm).map_err(|error| Sewing {
        operand: None,
        error,
    })?;
    Ok(ReconstructedNativeBooleanShell {
        shell,
        operation,
        provenance,
        edges,
    })
}

mod graph_adapter;
pub use graph_adapter::{
    classify_ordered_graph_lens_parts, make_ordered_graph_lens_parts,
    reconstruct_ordered_graph_lens_boolean, EmbeddedReconstructedGraphBoolean,
};
