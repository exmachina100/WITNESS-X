//! Booleans of general closed native shells.
//!
//! Operands are closed shells of arbitrary admitted trimmed NURBS faces.
//! The operator finds and clips all face-face branches, gives every new
//! vertex one identity through the operands' own edges, divides each face
//! exactly, classifies pieces from oriented normals along the cuts, and sews
//! the selected pieces into closed shells on the original supports.
//!
//! Refusal is the default: tangent or overlapping faces, contacts between
//! two edges, unexplained possible contact regions and any disagreement
//! between independent classifications return a typed error and no solid.
//! Input shells must be embedded and outward oriented; orientation is
//! checked by volume, embedding is the caller's responsibility.
use crate::{
    brep_boolean::{NativeBooleanOperation, NativeBooleanSourceFace},
    cross, distance,
    enclosure::{BoundsRelation, RefinedCandidate, SurfaceBounds},
    intersection::{
        discover_multicell_surface_pair, discover_surface_pair_seeds, trace_multicell_surface_pair,
        unexplained_boxes, MulticellBranch, MulticellDiscoveryStatus, MulticellError,
        MulticellOptions, PairedPcurveSegment,
    },
    norm,
    nurbs::Surface,
    refine::restrict_surface,
    sewing::{
        sew_closed_native_region_shell, NativeHoledTrimShell, NativeSewArc, NativeSewError,
        NativeSewFace,
    },
    trim::{
        arrange_refined, clip_paired_branch, ArrangementCut, ArrangementError, ClipError,
        ClippedBranch, FreeTrimRegion, ImprintArcOrigin, Refinement, MAX_REFINEMENT,
    },
    Error, Point,
};
use std::collections::{BTreeMap, BTreeSet, VecDeque};

mod axis_sections;
mod compound;
mod contact;
mod document;
mod flush_contact;
mod measure;
pub use compound::{boolean_solids_flush, CompoundBooleanError};
pub use contact::boolean_shells_regularized;
pub use document::{SolidProposal, SolidShellDocument};
pub use measure::{measure_shell, ShellMeasure};

/// Resolution of the contact coverage check, in halvings over four axes.
const COVER_DEPTH: [usize; 2] = [12, 40];
/// Least |sin| between a face and the other body's face at a cut.
const MIN_SIDE: f64 = 1e-6;
/// Regions listed in a refusal; an overlap produces very many.
const MAX_REPORTED: usize = 64;
/// Repeated searches for branches missed by the general seed search.
const MAX_RECOVERY: usize = 8;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ShellBooleanOptions {
    /// Largest whole-edge gap admitted when sewing the result. Cut curves
    /// themselves use the tighter tolerance in `intersection`.
    pub tolerance_mm: f64,
    pub intersection: MulticellOptions,
    /// Boxes examined per face pair by the contact coverage check.
    pub coverage_budget: usize,
}
impl Default for ShellBooleanOptions {
    fn default() -> Self {
        let mut intersection = MulticellOptions::default();
        // Longer predictor steps only: every span still has to pass the
        // unchanged whole-span certificate or is subdivided until it does.
        // Fewer spans keep results usable as operands under the arc limit.
        intersection.trace.trace.max_step = 0.15;
        Self {
            tolerance_mm: 1e-6,
            intersection,
            coverage_budget: 1 << 17,
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum ShellBooleanError {
    InvalidInput,
    Geometry(Error),
    /// An operand is not outward oriented, or has no measurable volume.
    InvalidOperand {
        operand: usize,
        volume_mm3: f64,
    },
    Intersection {
        faces: [u64; 2],
        source: MulticellError,
    },
    /// Possible contact not explained by any certified branch: tangency,
    /// overlap, a missed component, or an exhausted budget.
    Unresolved {
        faces: [u64; 2],
        boxes: Vec<RefinedCandidate>,
    },
    Clip {
        faces: [u64; 2],
        source: ClipError,
    },
    /// Edges of both bodies meet at one point.
    EdgeContact {
        faces: [u64; 2],
    },
    /// The two faces of an operand edge see different crossings of it.
    EdgeMismatch {
        operand: usize,
        edge_id: u64,
    },
    Arrangement {
        operand: usize,
        face_id: u64,
        source: ArrangementError,
    },
    /// Cut stations or neighbouring pieces disagree on inside or outside.
    InconsistentClassification {
        operand: usize,
        face_id: u64,
    },
    ContainmentUnresolved,
    /// Shared edges could not be matched within the refinement limit.
    ContactUnresolved,
    /// The result would touch itself along an edge or at a point.
    NonManifoldContact {
        point_mm: Point,
    },
    Sewing(NativeSewError),
    /// Result volume contradicts the operand volumes.
    InconsistentVolume {
        volume_mm3: f64,
    },
    /// Operands of a document edit must be one connected shell.
    MultipleShells,
    StaleRevision {
        expected: u64,
        actual: u64,
    },
    NothingToUndo,
    NothingToRedo,
}
impl std::fmt::Display for ShellBooleanError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "shell boolean: {self:?}")
    }
}
impl std::error::Error for ShellBooleanError {}
impl From<Error> for ShellBooleanError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
type R<T> = Result<T, ShellBooleanError>;

/// Zero or more closed shells. Shells of negative volume are cavities.
#[derive(Clone, Debug, PartialEq)]
pub struct NativeSolid {
    shells: Vec<NativeHoledTrimShell>,
    sources: Vec<BTreeMap<u64, NativeBooleanSourceFace>>,
    source_shells: Vec<BTreeMap<u64, usize>>,
    measure: ShellMeasure,
}
impl NativeSolid {
    pub fn shells(&self) -> &[NativeHoledTrimShell] {
        &self.shells
    }
    /// Original operand face whose support an output face lies on.
    pub fn face_source(&self, shell: usize, face_id: u64) -> Option<NativeBooleanSourceFace> {
        self.sources.get(shell)?.get(&face_id).copied()
    }
    /// Source shell index within the operand returned by `face_source`.
    /// The original single-shell operations use index zero.
    pub fn face_source_shell(&self, shell: usize, face_id: u64) -> Option<usize> {
        self.source_shells.get(shell)?.get(&face_id).copied()
    }
    /// Sum over all shells, cavities counted negative.
    pub fn measure(&self) -> ShellMeasure {
        self.measure
    }
    fn new(parts: Vec<(NativeHoledTrimShell, BTreeMap<u64, NativeBooleanSourceFace>)>) -> R<Self> {
        let mut sum = ShellMeasure {
            volume_mm3: 0.,
            area_mm2: 0.,
            centroid_mm: [0.; 3],
            volume_estimated_error_mm3: 0.,
        };
        for (s, _) in &parts {
            let m = measure_shell(s)?;
            sum.volume_mm3 += m.volume_mm3;
            sum.area_mm2 += m.area_mm2;
            sum.volume_estimated_error_mm3 += m.volume_estimated_error_mm3;
            for (c, x) in sum.centroid_mm.iter_mut().zip(m.centroid_mm) {
                *c += x * m.volume_mm3;
            }
        }
        if !parts.is_empty() {
            sum.centroid_mm = sum.centroid_mm.map(|x| x / sum.volume_mm3);
        }
        let source_shells = parts
            .iter()
            .map(|(_, sources)| sources.keys().map(|&id| (id, 0)).collect())
            .collect();
        let (shells, sources) = parts.into_iter().unzip();
        Ok(Self {
            shells,
            sources,
            source_shells,
            measure: sum,
        })
    }
    fn single(shell: NativeHoledTrimShell, operand: usize) -> R<Self> {
        let sources = own_sources(&shell, operand);
        Self::new(vec![(shell, sources)])
    }
}
fn own_sources(
    shell: &NativeHoledTrimShell,
    operand: usize,
) -> BTreeMap<u64, NativeBooleanSourceFace> {
    shell
        .faces()
        .iter()
        .map(|f| {
            (
                f.id,
                NativeBooleanSourceFace {
                    operand,
                    face_id: f.id,
                },
            )
        })
        .collect()
}

/// One use of an operand edge by a face arc.
#[derive(Clone, Copy)]
struct Use {
    face: usize,
    /// Arc runs along the edge's canonical direction.
    forward: bool,
}
struct Operand<'a> {
    shell: &'a NativeHoledTrimShell,
    signs: Vec<f64>,
    edges: BTreeMap<u64, ([u64; 2], [Use; 2])>,
}
impl<'a> Operand<'a> {
    fn new(shell: &'a NativeHoledTrimShell) -> R<Self> {
        let faces = shell.faces();
        let index = |id| {
            faces
                .iter()
                .position(|f| f.id == id)
                .ok_or(ShellBooleanError::InvalidInput)
        };
        let mut edges = BTreeMap::new();
        for e in shell.edges() {
            let ends = {
                let f = &faces[index(e.uses[0].face_id)?];
                f.arcs[e.uses[0].arc_index].vertices
            };
            let mut uses = [Use {
                face: 0,
                forward: true,
            }; 2];
            for (u, x) in uses.iter_mut().zip(e.uses) {
                u.face = index(x.face_id)?;
                u.forward = faces[u.face].arcs[x.arc_index].vertices == ends;
            }
            edges.insert(e.id, (ends, uses));
        }
        Ok(Self {
            shell,
            signs: faces
                .iter()
                .map(measure::normal_sign)
                .collect::<Result<_, _>>()?,
            edges,
        })
    }
    fn face(&self, i: usize) -> &'a NativeSewFace {
        &self.shell.faces()[i]
    }
    fn arc(&self, face: usize, loop_index: usize, segment_index: usize) -> NativeSewArc {
        let f = self.face(face);
        let before: usize = f.region.loops()[..loop_index].iter().map(Vec::len).sum();
        f.arcs[before + segment_index]
    }
    /// Position on the edge, 0 to 1 in canonical direction.
    fn position(&self, face: usize, at: [usize; 2], t: f64) -> R<(u64, f64)> {
        let id = self.arc(face, at[0], at[1]).edge_id;
        let u = self.edge_use(id, face)?;
        let [lo, hi] = self.face(face).region.loops()[at[0]][at[1]].axis().domain();
        let x = (t - lo) / (hi - lo);
        Ok((id, if u.forward { x } else { 1. - x }))
    }
    fn edge_use(&self, id: u64, face: usize) -> R<Use> {
        self.edges
            .get(&id)
            .and_then(|(_, u)| u.iter().find(|u| u.face == face))
            .copied()
            .ok_or(ShellBooleanError::InvalidInput)
    }
    fn normal(&self, face: usize, uv: [f64; 2]) -> R<([Point; 3], Point)> {
        let j = self
            .face(face)
            .region
            .surface()
            .jet_ordered(uv[0], uv[1], 1)?;
        let n = cross(j[1][0], j[0][1]).map(|x| x * self.signs[face]);
        Ok(([j[0][0], j[1][0], j[0][1]], n))
    }
}

struct Piece {
    faces: [usize; 2],
    branch: ClippedBranch,
}
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum VertexKey {
    Original(usize, u64),
    /// Operand, edge, and rank among the edge's fragment boundaries.
    Split(usize, u64, usize),
    Joint(usize, usize),
}
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum EdgeKey {
    Fragment(usize, u64, usize),
    Cut(usize, usize),
}
struct Part {
    operand: usize,
    face: usize,
    region: FreeTrimRegion,
    /// Origin, native source interval and direction of every arc.
    arcs: Vec<(ImprintArcOrigin, [f64; 2], bool)>,
}
type Named = Vec<Option<(EdgeKey, [VertexKey; 2])>>;
type UvKey = [u64; 2];
fn uv_key(p: [f64; 2]) -> UvKey {
    p.map(|x| (x + 0.).to_bits())
}

fn face_pair(
    x: &Operand<'_>,
    y: &Operand<'_>,
    i: usize,
    j: usize,
    o: &ShellBooleanOptions,
) -> R<Vec<ClippedBranch>> {
    let (fa, fb) = (x.face(i), y.face(j));
    let faces = [fa.id, fb.id];
    let (sa, sb) = (fa.region.surface(), fb.region.surface());
    if SurfaceBounds::from_surface(sa)?
        .relation(&SurfaceBounds::from_surface(sb)?, o.tolerance_mm)?
        == BoundsRelation::Separated
    {
        return Ok(vec![]);
    }
    let found = discover_multicell_surface_pair(sa, sb, o.intersection)
        .map_err(|source| ShellBooleanError::Intersection { faces, source })?;
    if found.status == MulticellDiscoveryStatus::Separated {
        return Ok(vec![]);
    }
    let mut branches = found.branches;
    let mut round = 0;
    loop {
        let boxes = uncovered_strict(fa, fb, &branches, o)?;
        if boxes.is_empty() {
            break;
        }
        // The general seed search can miss a very short branch. Each place
        // it left unexplained is searched again directly; only a certified
        // branch counts, and the whole coverage check is then repeated.
        let fresh = if round < MAX_RECOVERY {
            recover(sa, sb, &boxes, o)?
        } else {
            None
        };
        match fresh {
            Some(b) => branches.push(b),
            None => {
                let mut boxes = boxes;
                boxes.truncate(MAX_REPORTED);
                return Err(ShellBooleanError::Unresolved { faces, boxes });
            }
        }
        round += 1;
    }
    let mut out = Vec::new();
    for b in &branches {
        out.extend(
            clip_paired_branch(
                &fa.region,
                &fb.region,
                &b.segments,
                o.intersection.trace.curves.tolerance_mm,
            )
            .map_err(|source| ShellBooleanError::Clip { faces, source })?,
        );
    }
    Ok(out)
}

/// Possible contact regions not next to any certified branch.
fn uncovered_strict(
    fa: &NativeSewFace,
    fb: &NativeSewFace,
    branches: &[MulticellBranch],
    o: &ShellBooleanOptions,
) -> R<Vec<RefinedCandidate>> {
    // Paired stations of every branch, dense enough to mark its boxes.
    let stations = branches
        .iter()
        .flat_map(|b| &b.segments)
        .map(|s: &PairedPcurveSegment| -> Result<Vec<[f64; 4]>, Error> {
            let [l, r] = s.a.axis().domain();
            (0..=8)
                .map(|k| {
                    let t = if k == 8 {
                        r
                    } else {
                        l + (r - l) * k as f64 / 8.
                    };
                    let (p, q) = (s.a.bezier_point(t)?, s.b.bezier_point(t)?);
                    Ok([p[0], p[1], q[0], q[1]])
                })
                .collect()
        })
        .collect::<Result<Vec<_>, _>>()?
        .concat();
    Ok(unexplained_boxes(
        fa.region.surface(),
        fb.region.surface(),
        o.intersection.screen.tolerance_mm,
        COVER_DEPTH,
        o.coverage_budget,
        |c| Ok(fa.region.excludes(c.a_uv)? || fb.region.excludes(c.b_uv)?),
        |c| {
            let r = [c.a_uv[0], c.a_uv[1], c.b_uv[0], c.b_uv[1]];
            stations.iter().any(|p| {
                (0..4).all(|k| {
                    let w = r[k][1] - r[k][0];
                    r[k][0] - w <= p[k] && p[k] <= r[k][1] + w
                })
            })
        },
    )?)
}

/// All branches of two supports that can matter to the two trimmed faces.
/// The traced supports may extend past the native ones in the same UV.
fn pair_branches(
    fa: &NativeSewFace,
    fb: &NativeSewFace,
    [sa, sb]: [&Surface; 2],
    o: &ShellBooleanOptions,
) -> R<Vec<MulticellBranch>> {
    let faces = [fa.id, fb.id];
    let found = discover_multicell_surface_pair(sa, sb, o.intersection)
        .map_err(|source| ShellBooleanError::Intersection { faces, source })?;
    if found.status == MulticellDiscoveryStatus::Separated {
        return Ok(vec![]);
    }
    let mut branches = found.branches;
    let mut round = 0;
    loop {
        let boxes = uncovered(fa, fb, &stations(&branches)?, COVER_DEPTH, o)?;
        if boxes.is_empty() {
            break;
        }
        // The general seed search can miss a very short branch. Each place
        // it left unexplained is searched again directly; only a certified
        // branch counts, and the whole coverage check is then repeated.
        let fresh = if round < MAX_RECOVERY {
            recover(sa, sb, &boxes, o)?
        } else {
            None
        };
        match fresh {
            Some(b) => branches.push(b),
            None => {
                let mut boxes = boxes;
                boxes.truncate(MAX_REPORTED);
                return Err(ShellBooleanError::Unresolved { faces, boxes });
            }
        }
        round += 1;
    }
    Ok(branches)
}

/// Paired stations of every branch, dense enough to mark its boxes.
fn stations(branches: &[MulticellBranch]) -> R<Vec<[f64; 4]>> {
    Ok(branches
        .iter()
        .flat_map(|b| &b.segments)
        .map(|s: &PairedPcurveSegment| -> Result<Vec<[f64; 4]>, Error> {
            let [l, r] = s.a.axis().domain();
            (0..=8)
                .map(|k| {
                    let t = if k == 8 {
                        r
                    } else {
                        l + (r - l) * k as f64 / 8.
                    };
                    let (p, q) = (s.a.bezier_point(t)?, s.b.bezier_point(t)?);
                    Ok([p[0], p[1], q[0], q[1]])
                })
                .collect()
        })
        .collect::<Result<Vec<_>, _>>()?
        .concat())
}

/// Possible contact regions not next to any known contact station.
fn uncovered(
    fa: &NativeSewFace,
    fb: &NativeSewFace,
    stations: &[[f64; 4]],
    depth: [usize; 2],
    o: &ShellBooleanOptions,
) -> R<Vec<RefinedCandidate>> {
    Ok(unexplained_boxes(
        fa.region.surface(),
        fb.region.surface(),
        o.intersection.screen.tolerance_mm,
        depth,
        o.coverage_budget,
        |c| Ok(fa.region.excludes(c.a_uv)? || fb.region.excludes(c.b_uv)?),
        |c| {
            let r = [c.a_uv[0], c.a_uv[1], c.b_uv[0], c.b_uv[1]];
            stations.iter().any(|p| {
                (0..4).all(|k| {
                    let w = r[k][1] - r[k][0];
                    r[k][0] - w <= p[k] && p[k] <= r[k][1] + w
                })
            })
        },
    )?)
}

/// Look for a certified branch through one of the given regions.
fn recover(
    a: &Surface,
    b: &Surface,
    boxes: &[RefinedCandidate],
    o: &ShellBooleanOptions,
) -> R<Option<MulticellBranch>> {
    let grown = |s: &Surface, uv: [[f64; 2]; 2]| {
        let d = [s.axes().0.domain(), s.axes().1.domain()];
        restrict_surface(
            s,
            std::array::from_fn(|k| {
                let w = uv[k][1] - uv[k][0];
                [(uv[k][0] - w).max(d[k][0]), (uv[k][1] + w).min(d[k][1])]
            }),
        )
    };
    let step = boxes.len().div_ceil(MAX_RECOVERY);
    for c in boxes.iter().step_by(step) {
        let (x, y) = (grown(a, c.a_uv)?, grown(b, c.b_uv)?);
        let seeds = discover_surface_pair_seeds(&x, &y, o.intersection.trace.seeds)?.seeds;
        for s in seeds.iter().take(MAX_RECOVERY) {
            let (p, q) = (s.sample.a_uv, s.sample.b_uv);
            // A short branch needs steps to match its own size.
            for scale in [1., 0.1, 0.01] {
                let mut fine = o.intersection;
                fine.trace.trace.max_step =
                    (fine.trace.trace.max_step * scale).max(fine.trace.trace.min_step);
                let seed = [p[0], p[1], q[0], q[1]];
                if let Ok(found) = trace_multicell_surface_pair(a, b, seed, fine) {
                    return Ok(Some(found));
                }
            }
        }
    }
    Ok(None)
}

/// Each crossing of an operand edge is solved once on either of its faces.
/// Edge identity and order along the edge pair the two solutions; both cut
/// ends then share one vertex inside the other body's face.
fn unify_vertices(ops: &[Operand<'_>; 2], pieces: &mut [Piece], tolerance_mm: f64) -> R<()> {
    // (operand, edge, other face) -> per own face: (position, piece, end)
    type Crossing = (f64, usize, usize);
    let mut at: BTreeMap<(usize, u64, usize), BTreeMap<usize, Vec<Crossing>>> = BTreeMap::new();
    for (i, p) in pieces.iter().enumerate() {
        for (end, e) in p.branch.ends.iter().flatten().enumerate() {
            let side = match e.contacts {
                [Some(_), None] => 0,
                [None, Some(_)] => 1,
                _ => {
                    return Err(ShellBooleanError::EdgeContact {
                        faces: [0, 1].map(|k| ops[k].face(p.faces[k]).id),
                    })
                }
            };
            let c = e.contacts[side].ok_or(ShellBooleanError::InvalidInput)?;
            let (edge, x) = ops[side].position(
                p.faces[side],
                [c.segment.loop_index, c.segment.segment_index],
                c.native_parameter,
            )?;
            at.entry((side, edge, p.faces[1 - side]))
                .or_default()
                .entry(p.faces[side])
                .or_default()
                .push((x, i, end));
        }
    }
    for ((side, edge_id, other), by_face) in at {
        let mismatch = ShellBooleanError::EdgeMismatch {
            operand: side,
            edge_id,
        };
        let mut lists: Vec<Vec<Crossing>> = by_face.into_values().collect();
        for l in &mut lists {
            l.sort_by(|a, b| a.0.total_cmp(&b.0));
        }
        let [first, second] = lists.as_slice() else {
            return Err(mismatch);
        };
        if first.len() != second.len() {
            return Err(mismatch);
        }
        for (a, b) in first.iter().zip(second) {
            let end_uv = |c: &Crossing| -> R<[f64; 2]> {
                let e = pieces[c.1].branch.ends.as_ref();
                let uv = e.ok_or(ShellBooleanError::InvalidInput)?[c.2].uv;
                Ok([uv[2 * (1 - side)], uv[2 * (1 - side) + 1]])
            };
            let (p, q) = (end_uv(a)?, end_uv(b)?);
            let lift = |uv: [f64; 2]| -> R<Point> { Ok(ops[1 - side].normal(other, uv)?.0[0]) };
            if distance(lift(p)?, lift(q)?) > 4. * tolerance_mm {
                return Err(mismatch);
            }
            let piece = &mut pieces[b.1];
            let regions = [0, 1].map(|k| &ops[k].face(piece.faces[k]).region);
            piece.branch = piece
                .branch
                .with_end_uv(regions, b.2, 1 - side, p, tolerance_mm)
                .map_err(|source| ShellBooleanError::Clip {
                    faces: [0, 1].map(|k| ops[k].face(piece.faces[k]).id),
                    source,
                })?;
        }
    }
    Ok(())
}

fn divide(ops: &[Operand<'_>; 2], pieces: &[Piece], cap_refused: &mut bool) -> R<Vec<Part>> {
    let mut level = 0;
    'level: loop {
        let mut parts = Vec::new();
        for (operand, op) in ops.iter().enumerate() {
            for (face, f) in op.shell.faces().iter().enumerate() {
                let on: Vec<usize> = (0..pieces.len())
                    .filter(|&i| pieces[i].faces[operand] == face)
                    .collect();
                if on.is_empty() {
                    let arcs = f
                        .region
                        .loops()
                        .iter()
                        .enumerate()
                        .flat_map(|(loop_index, ring)| {
                            ring.iter().enumerate().map(move |(segment_index, c)| {
                                (
                                    ImprintArcOrigin::Original(crate::trim::TrimSegment {
                                        loop_index,
                                        segment_index,
                                    }),
                                    c.axis().domain(),
                                    false,
                                )
                            })
                        })
                        .collect();
                    parts.push(Part {
                        operand,
                        face,
                        region: f.region.clone(),
                        arcs,
                    });
                    continue;
                }
                let cuts: Vec<ArrangementCut> =
                    on.iter().map(|&i| pieces[i].branch.cut(operand)).collect();
                let mode = Refinement { level, lines: true };
                let mut cap_exceeded = false;
                let made = match arrange_refined(&f.region, &cuts, mode, &mut cap_exceeded) {
                    Err(ArrangementError::InvalidFace { .. }) if level < MAX_REFINEMENT => {
                        level += 1;
                        continue 'level;
                    }
                    other => other.map_err(|source| {
                        // Only the exact terminal region constructor count
                        // can mark the strict path's cap refusal. Earlier
                        // retries and all other InvalidInput errors remain
                        // the original refusal.
                        *cap_refused = cap_exceeded;
                        ShellBooleanError::Arrangement {
                            operand,
                            face_id: f.id,
                            source,
                        }
                    })?,
                };
                for x in made.faces() {
                    let arcs = x
                        .arcs()
                        .iter()
                        .map(|a| {
                            let origin = match a.origin {
                                ImprintArcOrigin::Cut { branch, segment } => {
                                    ImprintArcOrigin::Cut {
                                        branch: on[branch],
                                        segment,
                                    }
                                }
                                original => original,
                            };
                            (origin, a.source_span, a.reversed)
                        })
                        .collect();
                    parts.push(Part {
                        operand,
                        face,
                        region: x.region().clone(),
                        arcs,
                    });
                }
            }
        }
        return Ok(parts);
    }
}

/// Edge and vertex identity of every arc of every part. Fragments of an
/// operand edge are matched between its two faces by order along the edge;
/// cut spans carry their piece and span index on both bodies.
fn name_arcs(ops: &[Operand<'_>; 2], pieces: &[Piece], parts: &[Part]) -> R<Vec<Named>> {
    struct Fragment {
        x: f64,
        part: usize,
        arc: usize,
        forward: bool,
    }
    let mut names: Vec<Named> = parts.iter().map(|p| vec![None; p.arcs.len()]).collect();
    let mut on_edge: BTreeMap<(usize, u64), BTreeMap<usize, Vec<Fragment>>> = BTreeMap::new();
    for (part, p) in parts.iter().enumerate() {
        for (arc, (origin, span, reversed)) in p.arcs.iter().enumerate() {
            let ImprintArcOrigin::Original(s) = origin else {
                continue;
            };
            let op = &ops[p.operand];
            let mid = 0.5 * (span[0] + span[1]);
            let (edge, x) = op.position(p.face, [s.loop_index, s.segment_index], mid)?;
            on_edge
                .entry((p.operand, edge))
                .or_default()
                .entry(p.face)
                .or_default()
                .push(Fragment {
                    x,
                    part,
                    arc,
                    forward: op.edge_use(edge, p.face)?.forward != *reversed,
                });
        }
    }
    let mut at_uv: BTreeMap<(usize, usize, UvKey), VertexKey> = BTreeMap::new();
    for ((operand, edge_id), by_face) in on_edge {
        let mismatch = ShellBooleanError::EdgeMismatch { operand, edge_id };
        let mut lists: Vec<Vec<Fragment>> = by_face.into_values().collect();
        if lists.len() != 2 || lists[0].len() != lists[1].len() {
            return Err(mismatch);
        }
        let ends = ops[operand].edges[&edge_id].0;
        for l in &mut lists {
            l.sort_by(|a, b| a.x.total_cmp(&b.x));
            let n = l.len();
            let vertex = |k: usize| match k {
                0 => VertexKey::Original(operand, ends[0]),
                k if k == n => VertexKey::Original(operand, ends[1]),
                k => VertexKey::Split(operand, edge_id, k),
            };
            for (k, f) in l.iter().enumerate() {
                let v = if f.forward {
                    [vertex(k), vertex(k + 1)]
                } else {
                    [vertex(k + 1), vertex(k)]
                };
                names[f.part][f.arc] = Some((EdgeKey::Fragment(operand, edge_id, k), v));
                let p = &parts[f.part];
                let c = p.region.loops().iter().flatten().nth(f.arc);
                let c = c.ok_or(ShellBooleanError::InvalidInput)?.poles();
                for (uv, v) in [(c[0], v[0]), (c[c.len() - 1], v[1])] {
                    let old = at_uv.insert((operand, p.face, uv_key(uv)), v);
                    if old.is_some_and(|x| x != v) {
                        return Err(mismatch);
                    }
                }
            }
        }
    }
    let mut joints: Vec<Vec<VertexKey>> = Vec::with_capacity(pieces.len());
    for (i, p) in pieces.iter().enumerate() {
        let n = p.branch.segments.len();
        let mut v: Vec<_> = (0..=n).map(|k| VertexKey::Joint(i, k)).collect();
        match &p.branch.ends {
            None => v[n] = v[0],
            Some(ends) => {
                for (e, k) in ends.iter().zip([0, n]) {
                    let side = usize::from(e.contacts[0].is_none());
                    let uv = e.contacts[side].ok_or(ShellBooleanError::InvalidInput)?.uv;
                    v[k] = *at_uv.get(&(side, p.faces[side], uv_key(uv))).ok_or(
                        ShellBooleanError::EdgeContact {
                            faces: [0, 1].map(|k| ops[k].face(p.faces[k]).id),
                        },
                    )?;
                }
            }
        }
        joints.push(v);
    }
    for (part, p) in parts.iter().enumerate() {
        for (arc, (origin, _, reversed)) in p.arcs.iter().enumerate() {
            if let ImprintArcOrigin::Cut { branch, segment } = *origin {
                let v = [joints[branch][segment], joints[branch][segment + 1]];
                let v = if *reversed { [v[1], v[0]] } else { v };
                names[part][arc] = Some((EdgeKey::Cut(branch, segment), v));
            }
        }
    }
    Ok(names)
}

/// Inside the other body or not. Along every cut span the direction into
/// the piece is compared with the other body's outward normal; all spans of
/// a piece must agree. Pieces without cuts take the answer of neighbours
/// across original edges, which never cross the other body.
fn classify(
    ops: &[Operand<'_>; 2],
    pieces: &[Piece],
    parts: &[Part],
    names: &[Named],
) -> R<Vec<bool>> {
    let mut inside: Vec<Option<bool>> = vec![None; parts.len()];
    let conflict = |p: &Part| ShellBooleanError::InconsistentClassification {
        operand: p.operand,
        face_id: ops[p.operand].face(p.face).id,
    };
    for (i, p) in parts.iter().enumerate() {
        for (origin, _, reversed) in &p.arcs {
            let ImprintArcOrigin::Cut { branch, segment } = *origin else {
                continue;
            };
            let piece = &pieces[branch];
            let s = &piece.branch.segments[segment];
            let [own, other] = if p.operand == 0 {
                [&s.a, &s.b]
            } else {
                [&s.b, &s.a]
            };
            let [l, r] = own.axis().domain();
            for f in [0.25, 0.5, 0.75] {
                let t = l + f * (r - l);
                let j = own.jet(t)?;
                let ([_, su, sv], _) = ops[p.operand].normal(p.face, j[0])?;
                // Arranged faces keep material on the left of each arc.
                let turn = if *reversed { -1. } else { 1. };
                let d = [-j[1][1] * turn, j[1][0] * turn];
                let into: Point = std::array::from_fn(|k| su[k] * d[0] + sv[k] * d[1]);
                let q = other.jet(t)?[0];
                let (_, n) = ops[1 - p.operand].normal(piece.faces[1 - p.operand], q)?;
                let side: f64 = into.into_iter().zip(n).map(|(a, b)| a * b).sum::<f64>()
                    / (norm(into) * norm(n));
                if !side.is_finite() || side.abs() < MIN_SIDE {
                    return Err(conflict(p));
                }
                if inside[i]
                    .replace(side < 0.)
                    .is_some_and(|x| x != (side < 0.))
                {
                    return Err(conflict(p));
                }
            }
        }
    }
    let mut users: BTreeMap<EdgeKey, Vec<usize>> = BTreeMap::new();
    for (i, n) in names.iter().enumerate() {
        for (e, _) in n.iter().flatten() {
            if matches!(e, EdgeKey::Fragment(..)) {
                users.entry(*e).or_default().push(i);
            }
        }
    }
    let mut work: VecDeque<usize> = (0..parts.len()).filter(|&i| inside[i].is_some()).collect();
    while let Some(i) = work.pop_front() {
        for (e, _) in names[i].iter().flatten() {
            for &j in users.get(e).into_iter().flatten() {
                match inside[j] {
                    None => {
                        inside[j] = inside[i];
                        work.push_back(j);
                    }
                    x if x != inside[i] => return Err(conflict(&parts[j])),
                    _ => {}
                }
            }
        }
    }
    parts
        .iter()
        .zip(inside)
        .map(|(p, x)| x.ok_or_else(|| conflict(p)))
        .collect()
}

pub(crate) fn flipped(s: &NativeHoledTrimShell, tolerance_mm: f64) -> R<NativeHoledTrimShell> {
    let mut faces = s.faces().to_vec();
    for f in &mut faces {
        f.reversed = !f.reversed;
    }
    sew_closed_native_region_shell(&faces, tolerance_mm).map_err(ShellBooleanError::Sewing)
}

/// Bodies whose surfaces are certified apart: disjoint or nested.
fn without_cuts(
    ops: &[Operand<'_>; 2],
    op: NativeBooleanOperation,
    tolerance_mm: f64,
) -> R<NativeSolid> {
    use NativeBooleanOperation::*;
    // The surfaces are apart, so every point of a body gives the same
    // answer; points too close to the other body merely fail to resolve.
    let within = |x: usize| -> R<bool> {
        for f in ops[x].shell.faces() {
            for c in f.region.loops().iter().flatten() {
                let uv = c.poles()[0];
                let q = f.region.surface().jet_ordered(uv[0], uv[1], 0)?[0][0];
                if let Some(answer) = measure::contains(ops[1 - x].shell, q, tolerance_mm)? {
                    return Ok(answer);
                }
            }
        }
        Err(ShellBooleanError::ContainmentUnresolved)
    };
    let (a_in_b, b_in_a) = (within(0)?, within(1)?);
    if a_in_b && b_in_a {
        return Err(ShellBooleanError::ContainmentUnresolved);
    }
    let keep = |x: usize| (ops[x].shell.clone(), own_sources(ops[x].shell, x));
    let list = match op {
        Union if a_in_b => vec![keep(1)],
        Union if b_in_a => vec![keep(0)],
        Union => vec![keep(0), keep(1)],
        Intersection if a_in_b => vec![keep(0)],
        Intersection if b_in_a => vec![keep(1)],
        Intersection => vec![],
        Difference if a_in_b => vec![],
        Difference if b_in_a => {
            let hole = flipped(ops[1].shell, tolerance_mm)?;
            vec![keep(0), (hole, own_sources(ops[1].shell, 1))]
        }
        Difference => vec![keep(0)],
    };
    NativeSolid::new(list)
}

/// Union, intersection or difference (first minus second) of two closed,
/// embedded, outward oriented native shells. See the module documentation
/// for what is refused. Operands are never modified.
pub fn boolean_shells(
    a: &NativeHoledTrimShell,
    b: &NativeHoledTrimShell,
    operation: NativeBooleanOperation,
    options: ShellBooleanOptions,
) -> R<NativeSolid> {
    boolean_shells_with_cap_diagnostic(a, b, operation, options, &mut false)
}
fn boolean_shells_with_cap_diagnostic(
    a: &NativeHoledTrimShell,
    b: &NativeHoledTrimShell,
    operation: NativeBooleanOperation,
    options: ShellBooleanOptions,
    cap_refused: &mut bool,
) -> R<NativeSolid> {
    *cap_refused = false;
    if !options.tolerance_mm.is_finite()
        || !(options.intersection.trace.curves.tolerance_mm..=0.01).contains(&options.tolerance_mm)
        || !(1..=1 << 24).contains(&options.coverage_budget)
    {
        return Err(ShellBooleanError::InvalidInput);
    }
    let ops = [Operand::new(a)?, Operand::new(b)?];
    let mut volumes = [0.; 2];
    for (operand, v) in volumes.iter_mut().enumerate() {
        *v = measure_shell(ops[operand].shell)?.volume_mm3;
        if !v.is_finite() || *v <= 0. {
            return Err(ShellBooleanError::InvalidOperand {
                operand,
                volume_mm3: *v,
            });
        }
    }
    let mut pieces = Vec::new();
    for i in 0..a.faces().len() {
        for j in 0..b.faces().len() {
            for branch in face_pair(&ops[0], &ops[1], i, j, &options)? {
                pieces.push(Piece {
                    faces: [i, j],
                    branch,
                });
            }
        }
    }
    if pieces.is_empty() {
        return without_cuts(&ops, operation, options.tolerance_mm);
    }
    unify_vertices(&ops, &mut pieces, options.tolerance_mm)?;
    let parts = divide(&ops, &pieces, cap_refused)?;
    let names = name_arcs(&ops, &pieces, &parts)?;
    let inside = classify(&ops, &pieces, &parts, &names)?;
    let solid = assemble(
        &ops,
        &parts,
        &names,
        &inside,
        operation,
        options.tolerance_mm,
    )?;
    let v = solid.measure.volume_mm3;
    let slack = 1e-6 * volumes[0].max(volumes[1]);
    let [va, vb] = volumes;
    let sane = match operation {
        NativeBooleanOperation::Union => v >= va.max(vb) - slack && v <= va + vb + slack,
        NativeBooleanOperation::Intersection => v > 0. && v <= va.min(vb) + slack,
        NativeBooleanOperation::Difference => v > 0. && v >= va - vb - slack && v <= va + slack,
    };
    if !sane {
        return Err(ShellBooleanError::InconsistentVolume { volume_mm3: v });
    }
    Ok(solid)
}

/// Explicit tolerance-aware flush/contact Boolean (J04). Unlike
/// `boolean_shells` (strict transverse) and `boolean_shells_regularized`
/// (the bounded exact contact lane), this opt-in solver may identify
/// original face/edge/vertex contacts within the caller's existing sewing
/// tolerance. Original supports stay immutable; shared spans must pass
/// arrangement, classification and whole paired-lift sewing. Smooth
/// noncoincident tangency and nonmanifold results remain refused.
///
/// If no contact is found, use the unchanged strict transverse solver.
/// Ambiguous/numerically unresolved contact is never silently accepted.
pub fn boolean_shells_flush(
    a: &NativeHoledTrimShell,
    b: &NativeHoledTrimShell,
    operation: NativeBooleanOperation,
    options: ShellBooleanOptions,
) -> R<NativeSolid> {
    let mut strict_cap_refused = false;
    let first = boolean_shells_flush_original(a, b, operation, options, &mut strict_cap_refused);
    let cap_retry_eligible = strict_cap_refused
        && matches!(
            &first,
            Err(ShellBooleanError::Arrangement {
                source: ArrangementError::InvalidFace {
                    source: Error::InvalidInput,
                    ..
                },
                ..
            })
        );
    let peak = |shell: &NativeHoledTrimShell| {
        shell
            .faces()
            .iter()
            .map(|f| f.arcs.len())
            .max()
            .unwrap_or(0)
    };
    let result_peak = |solid: &NativeSolid| solid.shells().iter().map(peak).max().unwrap_or(0);
    let input_peak = peak(a).max(peak(b));
    // An already certified transverse trace may be unnecessarily
    // fragmented. Reserve the existing arc budget: try the independently
    // certified exact analytic path when a single edit adds more than
    // 1/16 of that budget and uses over 1/8 on any face. Neither is an
    // admission limit, and the original result is retained if the
    // alternative cannot prove a more compact equivalent topology.
    let compact = first.as_ref().is_ok_and(|s| {
        let p = result_peak(s);
        s.shells().len() == 1
            && p > crate::trim::MAX_VERTICES / 8
            && p > input_peak.saturating_add(crate::trim::MAX_VERTICES / 16)
    });
    if !compact
        && !matches!(
            &first,
            Err(ShellBooleanError::Unresolved { .. } | ShellBooleanError::Arrangement { .. })
        )
    {
        return first;
    }
    // A structural plane/extrusion proof can resolve a scale-sensitive
    // missed branch or eliminate redundant tracing spans without moving
    // the source or relaxing millimetres.
    let ops = [Operand::new(a)?, Operand::new(b)?];
    let volumes = [measure_shell(a)?.volume_mm3, measure_shell(b)?.volume_mm3];
    let previous = match flush_contact::boolean_analytic(&ops, operation, &options) {
        Ok(Some(solid)) => {
            let exact = flush_sane(solid, volumes, operation);
            if let Ok(original) = &first {
                match exact {
                    Ok(candidate)
                        if result_peak(&candidate) < result_peak(original)
                            && compact_equivalent(original, &candidate, options.tolerance_mm) =>
                    {
                        Ok(candidate)
                    }
                    _ => first,
                }
            } else {
                exact
            }
        }
        _ => first,
    };
    // All earlier successful analytic or generic results win exactly as
    // before. Only an actual terminal strict arc-count failure and failed
    // old route can try this existing generic shared-contact arrangement.
    // It must install a certified cap divider and pass every original
    // coverage, classification, sewing and integral validation.
    if cap_retry_eligible && previous.is_err() {
        if let Ok(Some(solid)) = flush_contact::boolean_cap_retry(&ops, operation, &options) {
            if let Ok(solid) = flush_sane(solid, volumes, operation) {
                return Ok(solid);
            }
        }
    }
    previous
}

/// A conservative veto on replacing an already valid original result:
/// same connected positive shell topology and original source-face set, strictly
/// fewer sewn edges, and agreement of world-space integral measures.
/// This is not used to accept an uncertified result or change tolerances.
fn compact_equivalent(a: &NativeSolid, b: &NativeSolid, tolerance: f64) -> bool {
    let signature = |s: &NativeSolid| {
        let mut out: Vec<_> = s
            .shells
            .iter()
            .zip(&s.sources)
            .map(|(shell, source)| {
                (
                    shell.genus(),
                    source.values().copied().collect::<BTreeSet<_>>(),
                )
            })
            .collect();
        out.sort();
        out
    };
    let n = |s: &NativeSolid| s.shells.iter().map(|x| x.edges().len()).sum::<usize>();
    if a.shells.len() != 1 || b.shells.len() != 1 || n(b) >= n(a) || signature(a) != signature(b) {
        return false;
    }
    let (a, b) = (a.measure(), b.measure());
    let agrees = |x: f64, y: f64| (x - y).abs() <= 1e-8 * x.abs().max(y.abs());
    agrees(a.volume_mm3, b.volume_mm3)
        && agrees(a.area_mm2, b.area_mm2)
        && crate::distance(a.centroid_mm, b.centroid_mm) <= tolerance
}
fn boolean_shells_flush_original(
    a: &NativeHoledTrimShell,
    b: &NativeHoledTrimShell,
    operation: NativeBooleanOperation,
    options: ShellBooleanOptions,
    cap_refused: &mut bool,
) -> R<NativeSolid> {
    *cap_refused = false;
    if !options.tolerance_mm.is_finite()
        || !(options.intersection.trace.curves.tolerance_mm..=0.01).contains(&options.tolerance_mm)
        || !(1..=1 << 24).contains(&options.coverage_budget)
    {
        return Err(ShellBooleanError::InvalidInput);
    }
    let ops = [Operand::new(a)?, Operand::new(b)?];
    let mut volumes = [0.; 2];
    for (operand, v) in volumes.iter_mut().enumerate() {
        *v = measure_shell(ops[operand].shell)?.volume_mm3;
        if !v.is_finite() || *v <= 0. {
            return Err(ShellBooleanError::InvalidOperand {
                operand,
                volume_mm3: *v,
            });
        }
    }
    if let Some(solid) = flush_contact::boolean(&ops, operation, &options, false)? {
        return flush_sane(solid, volumes, operation);
    }
    match boolean_shells_with_cap_diagnostic(a, b, operation, options, cap_refused) {
        // An edge in the extension of a face or mismatched independently
        // clipped edge fragments can require the shared contact arrangement
        // even without a detected initial contact. The alternative must
        // still pass the unchanged coverage/classification/sewing gates.
        Err(
            error @ (ShellBooleanError::Clip { .. }
            | ShellBooleanError::EdgeContact { .. }
            | ShellBooleanError::EdgeMismatch { .. }),
        ) => match flush_contact::boolean(&ops, operation, &options, true) {
            Ok(Some(solid)) => flush_sane(solid, volumes, operation),
            Err(
                contact @ (ShellBooleanError::NonManifoldContact { .. }
                | ShellBooleanError::ContactUnresolved),
            ) => Err(contact),
            _ => Err(error),
        },
        Ok(solid) => flush_sane(solid, volumes, operation),
        Err(error) => Err(error),
    }
}

/// Volume consistency applies to empty results too. In particular, an
/// empty Union cannot represent two positive-volume source operands.
fn flush_sane(
    solid: NativeSolid,
    volumes: [f64; 2],
    operation: NativeBooleanOperation,
) -> R<NativeSolid> {
    let [va, vb] = volumes;
    let slack = 1e-6 * va.max(vb);
    let m = solid.measure();
    let v = m.volume_mm3;
    let empty = solid.shells.is_empty();
    let possible = match (operation, empty) {
        (NativeBooleanOperation::Union, true) => false,
        (NativeBooleanOperation::Intersection, true) => true,
        (NativeBooleanOperation::Difference, true) => va <= vb + slack,
        (NativeBooleanOperation::Union, false) => v >= va.max(vb) - slack && v <= va + vb + slack,
        (NativeBooleanOperation::Intersection, false) => v > 0. && v <= va.min(vb) + slack,
        (NativeBooleanOperation::Difference, false) => {
            v > 0. && v >= va - vb - slack && v <= va + slack
        }
    };
    if !possible
        || !v.is_finite()
        || !m.area_mm2.is_finite()
        || m.area_mm2 < 0.
        || m.centroid_mm.iter().any(|x| !x.is_finite())
    {
        return Err(ShellBooleanError::InconsistentVolume { volume_mm3: v });
    }
    Ok(solid)
}

fn assemble(
    ops: &[Operand<'_>; 2],
    parts: &[Part],
    names: &[Named],
    inside: &[bool],
    operation: NativeBooleanOperation,
    tolerance_mm: f64,
) -> R<NativeSolid> {
    use NativeBooleanOperation::*;
    let kept: Vec<usize> = (0..parts.len())
        .filter(|&i| match (operation, parts[i].operand) {
            (Union, _) | (Difference, 0) => !inside[i],
            _ => inside[i],
        })
        .collect();
    let mut vertices = BTreeMap::new();
    let mut edges = BTreeMap::new();
    let mut faces = Vec::new();
    let mut sources = BTreeMap::new();
    for (k, &i) in kept.iter().enumerate() {
        let p = &parts[i];
        let id = k as u64 + 1;
        let arcs = names[i]
            .iter()
            .map(|n| {
                let (e, v) = n.ok_or(ShellBooleanError::InvalidInput)?;
                let next = edges.len() as u64 + 1;
                let edge_id = *edges.entry(e).or_insert(next);
                let mut name = |v| {
                    let next = vertices.len() as u64 + 1;
                    *vertices.entry(v).or_insert(next)
                };
                Ok(NativeSewArc {
                    edge_id,
                    vertices: [name(v[0]), name(v[1])],
                })
            })
            .collect::<R<Vec<_>>>()?;
        let flip = operation == Difference && p.operand == 1;
        let outward = ops[p.operand].signs[p.face] * if flip { -1. } else { 1. };
        let ccw = p.region.ring_areas()?[0] > 0.;
        faces.push(NativeSewFace {
            id,
            region: p.region.clone(),
            reversed: ccw == (outward < 0.),
            arcs,
        });
        sources.insert(
            id,
            NativeBooleanSourceFace {
                operand: p.operand,
                face_id: ops[p.operand].face(p.face).id,
            },
        );
    }
    // Connected components become separate shells.
    let mut users: BTreeMap<u64, Vec<usize>> = BTreeMap::new();
    for (i, f) in faces.iter().enumerate() {
        for a in &f.arcs {
            users.entry(a.edge_id).or_default().push(i);
        }
    }
    let mut seen = BTreeSet::new();
    let mut shells = Vec::new();
    for start in 0..faces.len() {
        if seen.contains(&start) {
            continue;
        }
        let mut group = Vec::new();
        let mut work = vec![start];
        while let Some(i) = work.pop() {
            if seen.insert(i) {
                group.push(faces[i].clone());
                for a in &faces[i].arcs {
                    work.extend(&users[&a.edge_id]);
                }
            }
        }
        let shell = sew_closed_native_region_shell(&group, tolerance_mm)
            .map_err(ShellBooleanError::Sewing)?;
        let own = group.iter().map(|f| (f.id, sources[&f.id])).collect();
        shells.push((shell, own));
    }
    NativeSolid::new(shells)
}

#[cfg(test)]
mod flush_volume_guard_tests {
    use super::*;
    use NativeBooleanOperation::{Difference, Intersection, Union};
    #[test]
    fn impossible_empty_contact_results_fail_closed() {
        let empty = || NativeSolid::new(vec![]).unwrap();
        assert!(flush_sane(empty(), [1., 1.], Union).is_err());
        assert!(flush_sane(empty(), [2., 1.], Difference).is_err());
        assert!(flush_sane(empty(), [1., 2.], Difference).is_ok());
        assert!(flush_sane(empty(), [1., 1.], Intersection).is_ok());
    }
}
