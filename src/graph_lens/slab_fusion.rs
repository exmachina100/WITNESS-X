//! Native conformal full-wall fusion of certified graph slab cells.
//! Face geometry is retained exactly; only proved common walls are removed.
use super::{EmbeddedGraphSlab, GraphSlabCell, GraphSlabFootprint, Positive};
use crate::{
    sewing::{
        sew_closed_native_trim_shell, NativeSewArc, NativeSewError, NativeSewFace, NativeTrimShell,
    },
    Point,
};
use std::collections::{BTreeMap, BTreeSet};

const MAX_CELLS: usize = 32;
const SEW_MAX_MM: f64 = 1e-8;

#[derive(Clone, Debug, PartialEq)]
pub enum GraphSlabFusionError {
    InvalidInput,
    ProjectionAxes,
    DeclaredFootprint {
        cell_index: usize,
        declared: GraphSlabFootprint,
        actual: GraphSlabFootprint,
    },
    /// Positive overlap in both projected dimensions, regardless of height.
    ProjectedOverlap {
        cells: [usize; 2],
        intersection: GraphSlabFootprint,
    },
    /// A projected contact segment is not an entire wall of both cells.
    PartialWall {
        cells: [usize; 2],
        projection_axis: usize,
        contact: [f64; 2],
    },
    /// A full projected wall contact lacks exact coefficient identity.
    /// The sampled-control discrepancy is available for compatible degrees.
    WallMismatch {
        cells: [usize; 2],
        source_face_ids: [u64; 2],
        max_control_gap_mm: Option<f64>,
    },
    WallOrientation {
        cells: [usize; 2],
        source_face_ids: [u64; 2],
    },
    /// Only two opposite quadrants are occupied at the projected corner.
    NonmanifoldCorner {
        projected: [f64; 2],
        cells: Vec<usize>,
    },
    Disconnected,
    InvalidSource {
        cell_index: usize,
        source_face_id: u64,
    },
    EdgeMismatch {
        cell_index: usize,
        source_edge_id: u64,
        output_vertices: [u64; 2],
        max_control_gap_mm: Option<f64>,
    },
    IdentityConflict,
    NumericRange,
    Sewing(NativeSewError),
    Topology,
}
impl std::fmt::Display for GraphSlabFusionError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "conformal graph slab fusion: {self:?}")
    }
}
impl std::error::Error for GraphSlabFusionError {}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RemovedSlabWallPair {
    pub cells: [usize; 2],
    pub source_face_ids: [u64; 2],
    /// Second original wall's U coordinate traverses the first in reverse.
    pub reverse_u: bool,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct FusedSlabFaceSource {
    pub cell_index: usize,
    pub source_face_id: u64,
    pub output_face_id: u64,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct FusedSlabEdgeSource {
    pub cell_index: usize,
    pub source_edge_id: u64,
    pub output_edge_id: u64,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct FusedSlabVertexSource {
    pub cell_index: usize,
    pub source_vertex_id: u64,
    pub output_vertex_id: u64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct FusedGraphSlab {
    shell: NativeTrimShell,
    axes: [usize; 3],
    volume: [f64; 2],
    removed: Vec<RemovedSlabWallPair>,
    face_sources: Vec<FusedSlabFaceSource>,
    edge_sources: Vec<FusedSlabEdgeSource>,
    vertex_sources: Vec<FusedSlabVertexSource>,
}
impl FusedGraphSlab {
    pub fn shell(&self) -> &NativeTrimShell {
        &self.shell
    }
    /// Embedding is established by disjoint projected interiors, exact
    /// conformal full-wall contacts and the verified closed manifold seam
    /// topology. This is not an arbitrary sewn-shell embedding claim.
    pub fn enclosure_verified(&self) -> bool {
        true
    }
    pub fn projection_axes(&self) -> [usize; 3] {
        self.axes
    }
    /// Outward-rounded sum of certified disjoint cell volumes.
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume
    }
    pub fn removed_wall_pairs(&self) -> &[RemovedSlabWallPair] {
        &self.removed
    }
    pub fn face_sources(&self) -> &[FusedSlabFaceSource] {
        &self.face_sources
    }
    /// Source edge identities with at least one retained exterior use.
    pub fn edge_sources(&self) -> &[FusedSlabEdgeSource] {
        &self.edge_sources
    }
    pub fn vertex_sources(&self) -> &[FusedSlabVertexSource] {
        &self.vertex_sources
    }
}
type R<T> = Result<T, GraphSlabFusionError>;
fn invalid_source(cell_index: usize, source_face_id: u64) -> GraphSlabFusionError {
    GraphSlabFusionError::InvalidSource {
        cell_index,
        source_face_id,
    }
}
fn face(s: &EmbeddedGraphSlab, cell: usize, id: u64) -> R<&NativeSewFace> {
    s.shell()
        .faces()
        .iter()
        .find(|f| f.id == id)
        .ok_or(invalid_source(cell, id))
}
fn footprint(s: &EmbeddedGraphSlab, cell: usize) -> R<GraphSlabFootprint> {
    let [x, y, _] = s.projection_axes();
    let f = face(s, cell, s.lower_face_id())?;
    let surf = f.region.surface();
    let nu = surf.axes().0.pole_count();
    let nv = surf.axes().1.pole_count();
    let p = surf.poles();
    let ends = [[p[0][x], p[nu - 1][x]], [p[0][y], p[(nv - 1) * nu][y]]];
    let result = ends.map(|[a, b]| [a.min(b), a.max(b)]);
    if result
        .iter()
        .any(|r| !r[0].is_finite() || !r[1].is_finite() || r[0] >= r[1])
    {
        return Err(invalid_source(cell, f.id));
    }
    Ok(result)
}
fn wall(
    s: &EmbeddedGraphSlab,
    cell: usize,
    axis: usize,
    at: f64,
    along: [f64; 2],
) -> R<&NativeSewFace> {
    let axes = s.projection_axes();
    let (d, e) = (axes[axis], axes[1 - axis]);
    let mut found = None;
    for id in s.side_face_ids() {
        let f = face(s, cell, id)?;
        let p = f.region.surface().poles();
        if p.iter().any(|q| q[d] != at) {
            continue;
        }
        let bounds = p
            .iter()
            .map(|q| q[e])
            .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], x| {
                [lo.min(x), hi.max(x)]
            });
        if bounds != along {
            continue;
        }
        if found.is_some() {
            return Err(invalid_source(cell, id));
        }
        found = Some(f);
    }
    found.ok_or(invalid_source(cell, s.lower_face_id()))
}
fn matching_wall(
    a: &NativeSewFace,
    b: &NativeSewFace,
    cells: [usize; 2],
) -> R<RemovedSlabWallPair> {
    use GraphSlabFusionError::*;
    let x = a.region.surface();
    let y = b.region.surface();
    let source_face_ids = [a.id, b.id];
    if x.axes() != y.axes()
        || x.axes().1.pole_count() != 2
        || y.axes().1.pole_count() != 2
        || x.weights().iter().any(|&w| w != 1.)
        || y.weights().iter().any(|&w| w != 1.)
    {
        return Err(WallMismatch {
            cells,
            source_face_ids,
            max_control_gap_mm: None,
        });
    }
    let n = x.axes().0.pole_count();
    let gap = |reverse: bool| {
        x.poles()
            .iter()
            .enumerate()
            .map(|(i, &p)| {
                let u = i % n;
                let v = i / n;
                let j = v * n + if reverse { n - 1 - u } else { u };
                crate::distance(p, y.poles()[j])
            })
            .fold(0.0_f64, f64::max)
    };
    let equal = |reverse: bool| {
        x.poles().iter().enumerate().all(|(i, p)| {
            let u = i % n;
            let v = i / n;
            p == &y.poles()[v * n + if reverse { n - 1 - u } else { u }]
        })
    };
    let reverse_u = match (equal(false), equal(true)) {
        (true, false) => false,
        (false, true) => true,
        _ => {
            return Err(WallMismatch {
                cells,
                source_face_ids,
                max_control_gap_mm: Some(gap(false).min(gap(true))),
            })
        }
    };
    // If native U is reversed, raw normals are opposite and the face
    // senses agree. Otherwise opposite face senses are mandatory.
    if (a.reversed == b.reversed) != reverse_u {
        return Err(WallOrientation {
            cells,
            source_face_ids,
        });
    }
    Ok(RemovedSlabWallPair {
        cells,
        source_face_ids,
        reverse_u,
    })
}
fn bits(x: f64) -> u64 {
    if x == 0. {
        0.0_f64.to_bits()
    } else {
        x.to_bits()
    }
}
fn key(p: Point) -> [u64; 3] {
    p.map(bits)
}
fn check_corners(rects: &[GraphSlabFootprint]) -> R<()> {
    let mut corners: BTreeMap<[u64; 2], (u8, Vec<usize>)> = BTreeMap::new();
    for (i, r) in rects.iter().enumerate() {
        for x in 0..2 {
            for y in 0..2 {
                let k = [bits(r[0][x]), bits(r[1][y])];
                let (mask, cells) = corners.entry(k).or_default();
                // At the low x/y corner the open cell quadrant is +x/+y;
                // at the high x/y corner it is -x/-y. Opposite pairs are
                // bit patterns 1001 or 0110.
                let q = 1u8 << (x + 2 * y);
                if *mask & q != 0 {
                    return Err(GraphSlabFusionError::IdentityConflict);
                }
                *mask |= q;
                cells.push(i);
            }
        }
    }
    for (p, (mask, cells)) in corners {
        if mask == 0b1001 || mask == 0b0110 {
            return Err(GraphSlabFusionError::NonmanifoldCorner {
                projected: p.map(f64::from_bits),
                cells,
            });
        }
    }
    Ok(())
}
/// Original native boundary coefficients in original pcurve traversal.
/// The certified slab constructor uses a canonical CCW rectangular
/// native trim; verify that contract before extracting its control row.
fn edge_curve(f: &NativeSewFace, i: usize, cell: usize) -> R<Vec<Point>> {
    let s = f.region.surface();
    let (u, v) = s.axes();
    let nu = u.pole_count();
    let nv = v.pole_count();
    let [u0, u1] = u.domain();
    let [v0, v1] = v.domain();
    let c = [[u0, v0], [u1, v0], [u1, v1], [u0, v1]];
    let rings = f.region.loops();
    if rings.len() != 1
        || rings[0].len() != 4
        || f.arcs.len() != 4
        || i >= 4
        || s.weights().iter().any(|&w| w != 1.)
        || nu != u.degree() + 1
        || nv != v.degree() + 1
    {
        return Err(invalid_source(cell, f.id));
    }
    let arc = &rings[0][i];
    if arc.axis().degree() != 1
        || arc.poles() != [c[i], c[(i + 1) % 4]]
        || arc.weights().iter().any(|&w| w != 1.)
    {
        return Err(invalid_source(cell, f.id));
    }
    let p = s.poles();
    Ok(match i {
        0 => p[..nu].to_vec(),
        1 => (0..nv).map(|j| p[j * nu + nu - 1]).collect(),
        2 => p[(nv - 1) * nu..nv * nu].iter().rev().copied().collect(),
        _ => (0..nv).rev().map(|j| p[j * nu]).collect(),
    })
}
struct EdgeGeometry {
    id: u64,
    poles: Vec<Point>,
}
#[derive(Default)]
struct Identities {
    vertices: BTreeMap<[u64; 3], u64>,
    source_vertices: BTreeMap<(usize, u64), u64>,
    edges: BTreeMap<[u64; 2], EdgeGeometry>,
    source_edges: BTreeMap<(usize, u64), u64>,
}
impl Identities {
    fn vertex(&mut self, cell: usize, source: u64, p: Point) -> R<u64> {
        if p.iter().any(|x| !x.is_finite()) {
            return Err(GraphSlabFusionError::NumericRange);
        }
        let next = self.vertices.len() as u64 + 1;
        let id = *self.vertices.entry(key(p)).or_insert(next);
        if self
            .source_vertices
            .insert((cell, source), id)
            .is_some_and(|old| old != id)
        {
            return Err(GraphSlabFusionError::IdentityConflict);
        }
        Ok(id)
    }
    fn arc(
        &mut self,
        cell: usize,
        original: NativeSewArc,
        mut poles: Vec<Point>,
    ) -> R<NativeSewArc> {
        let a = self.vertex(cell, original.vertices[0], poles[0])?;
        let b = self.vertex(
            cell,
            original.vertices[1],
            *poles.last().ok_or(GraphSlabFusionError::IdentityConflict)?,
        )?;
        if a == b {
            return Err(GraphSlabFusionError::IdentityConflict);
        }
        let vertices = [a.min(b), a.max(b)];
        if a > b {
            poles.reverse();
        }
        let next = self.edges.len() as u64 + 1;
        let id = if let Some(previous) = self.edges.get(&vertices) {
            // Equality of all positive unit-weight Bernstein coefficients
            // in a common normalized native direction is the identity
            // proof. Endpoints alone can never merge different curves.
            if previous.poles != poles {
                let gap = (previous.poles.len() == poles.len()).then(|| {
                    previous
                        .poles
                        .iter()
                        .zip(&poles)
                        .map(|(&p, &q)| crate::distance(p, q))
                        .fold(0.0_f64, f64::max)
                });
                return Err(GraphSlabFusionError::EdgeMismatch {
                    cell_index: cell,
                    source_edge_id: original.edge_id,
                    output_vertices: vertices,
                    max_control_gap_mm: gap,
                });
            }
            previous.id
        } else {
            self.edges
                .insert(vertices, EdgeGeometry { id: next, poles });
            next
        };
        if self
            .source_edges
            .insert((cell, original.edge_id), id)
            .is_some_and(|old| old != id)
        {
            return Err(GraphSlabFusionError::IdentityConflict);
        }
        Ok(NativeSewArc {
            edge_id: id,
            vertices: [a, b],
        })
    }
}

/// Fuse exactly conformal full-wall contacts between certified slab
/// supports. Projected interiors must be disjoint, each contacting wall
/// must have identical native normalized Bernstein coefficients (or
/// reversal), and wall senses must oppose. Both corner occupancy and
/// final sewn shell vertex links must be manifold. Unsupported partial
/// contacts, overlapping footprints, mismatched degrees/geometries or
/// disconnected components refuse without mutation or snapping.
pub fn fuse_graph_slabs(slabs: &[EmbeddedGraphSlab], tolerance_mm: f64) -> R<FusedGraphSlab> {
    let refs: Vec<_> = slabs.iter().collect();
    fuse(&refs, tolerance_mm)
}
/// Same fusion with partial-Boolean cell metadata; independently verify
/// every declared footprint against its actual certified solid first.
pub fn fuse_graph_slab_cells(cells: &[GraphSlabCell], tolerance_mm: f64) -> R<FusedGraphSlab> {
    if !(2..=MAX_CELLS).contains(&cells.len()) {
        return Err(GraphSlabFusionError::InvalidInput);
    }
    for (i, c) in cells.iter().enumerate() {
        let actual = footprint(&c.solid, i)?;
        if actual != c.footprint {
            return Err(GraphSlabFusionError::DeclaredFootprint {
                cell_index: i,
                declared: c.footprint,
                actual,
            });
        }
    }
    let refs: Vec<_> = cells.iter().map(|c| &c.solid).collect();
    fuse(&refs, tolerance_mm)
}
fn fuse(slabs: &[&EmbeddedGraphSlab], tolerance_mm: f64) -> R<FusedGraphSlab> {
    use GraphSlabFusionError::*;
    let n = slabs.len();
    if !(2..=MAX_CELLS).contains(&n)
        || !tolerance_mm.is_finite()
        || !(0. < tolerance_mm && tolerance_mm <= 0.01)
    {
        return Err(InvalidInput);
    }
    let axes = slabs[0].projection_axes();
    if slabs.iter().any(|s| s.projection_axes() != axes) {
        return Err(ProjectionAxes);
    }
    let rects = slabs
        .iter()
        .enumerate()
        .map(|(i, s)| footprint(s, i))
        .collect::<R<Vec<_>>>()?;
    let mut removed = Vec::new();
    let mut discard = BTreeSet::new();
    let mut adjacency = vec![Vec::new(); n];
    for i in 0..n {
        for j in i + 1..n {
            let a = rects[i];
            let b = rects[j];
            let intersection: GraphSlabFootprint =
                std::array::from_fn(|k| [a[k][0].max(b[k][0]), a[k][1].min(b[k][1])]);
            if intersection.iter().any(|r| r[0] > r[1]) {
                continue;
            }
            if intersection.iter().all(|r| r[0] < r[1]) {
                return Err(ProjectedOverlap {
                    cells: [i, j],
                    intersection,
                });
            }
            // Point contacts require a connected quadrant neighborhood;
            // they are checked after discovering all full-wall neighbors.
            if intersection.iter().all(|r| r[0] == r[1]) {
                continue;
            }
            let axis = usize::from(intersection[1][0] == intersection[1][1]);
            let along = intersection[1 - axis];
            if a[1 - axis] != along || b[1 - axis] != along {
                return Err(PartialWall {
                    cells: [i, j],
                    projection_axis: axis,
                    contact: along,
                });
            }
            let at = intersection[axis][0];
            let wa = wall(slabs[i], i, axis, at, along)?;
            let wb = wall(slabs[j], j, axis, at, along)?;
            let pair = matching_wall(wa, wb, [i, j])?;
            if !discard.insert((i, wa.id)) || !discard.insert((j, wb.id)) {
                return Err(IdentityConflict);
            }
            removed.push(pair);
            adjacency[i].push(j);
            adjacency[j].push(i);
        }
    }
    check_corners(&rects)?;
    let mut work = vec![0];
    let mut seen = BTreeSet::new();
    while let Some(i) = work.pop() {
        if seen.insert(i) {
            work.extend(adjacency[i].iter().copied());
        }
    }
    if seen.len() != n {
        return Err(Disconnected);
    }
    let mut identities = Identities::default();
    let mut faces = Vec::new();
    let mut face_sources = Vec::new();
    let mut volume = Positive::exact(0.);
    for (cell, s) in slabs.iter().enumerate() {
        let [lo, hi] = s.volume_bounds_mm3();
        volume = volume.add(Positive { lo, hi });
        for f in s.shell().faces() {
            if discard.contains(&(cell, f.id)) {
                continue;
            }
            let mut arcs = Vec::with_capacity(f.arcs.len());
            for (i, &arc) in f.arcs.iter().enumerate() {
                arcs.push(identities.arc(cell, arc, edge_curve(f, i, cell)?)?);
            }
            let id = faces.len() as u64 + 1;
            faces.push(NativeSewFace {
                id,
                region: f.region.clone(),
                reversed: f.reversed,
                arcs,
            });
            face_sources.push(FusedSlabFaceSource {
                cell_index: cell,
                source_face_id: f.id,
                output_face_id: id,
            });
        }
    }
    if !volume.lo.is_finite() || !volume.hi.is_finite() || volume.lo <= 0. || volume.lo > volume.hi
    {
        return Err(NumericRange);
    }
    let shell =
        sew_closed_native_trim_shell(&faces, tolerance_mm.min(SEW_MAX_MM)).map_err(Sewing)?;
    if shell.faces().len() != 6 * n - 2 * removed.len()
        || shell.edges().len() != identities.edges.len()
        || shell.vertex_count() != identities.vertices.len()
        || shell.euler_characteristic() != 2
        || shell.genus() != 0
    {
        return Err(Topology);
    }
    let edge_sources = identities
        .source_edges
        .into_iter()
        .map(
            |((cell_index, source_edge_id), output_edge_id)| FusedSlabEdgeSource {
                cell_index,
                source_edge_id,
                output_edge_id,
            },
        )
        .collect();
    let vertex_sources = identities
        .source_vertices
        .into_iter()
        .map(
            |((cell_index, source_vertex_id), output_vertex_id)| FusedSlabVertexSource {
                cell_index,
                source_vertex_id,
                output_vertex_id,
            },
        )
        .collect();
    Ok(FusedGraphSlab {
        shell,
        axes,
        volume: [volume.lo, volume.hi],
        removed,
        face_sources,
        edge_sources,
        vertex_sources,
    })
}
