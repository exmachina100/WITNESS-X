//! Native trimmed and orientably sewn **open sheet** made from the existing
//! variable rolling envelope and exact original contact pcurves. No solid,
//! embedding, arbitrary trim-loop ownership or global interference claim.
use super::{SweepOptions, VariableRollingSurface};
use crate::{
    cross,
    differential::certify_rational_surface_normal,
    distance,
    intersection::{validate_paired_pcurves, PcurveError},
    norm,
    nurbs::{Axis, Surface},
    sewing::{NativeSewArc, NativeSewEdge, NativeSewFace, NativeSewUse},
    trim::{FreeTrimRegion, UvCurve},
    Error, Point,
};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RetainedRail {
    /// The original native UV coordinate along which every contact Bezier
    /// control polygon must be strictly monotone in the same direction.
    pub monotone_axis: usize,
    /// Value of the other coordinate on a straight retained outer rail.
    /// It must lie strictly to one side of every original contact pole.
    pub coordinate: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub enum RollingSheetError {
    InvalidInput,
    SourceMismatch,
    NonmonotoneContact { side: usize },
    InvalidRail { side: usize },
    SweepTolerance,
    UncertifiedFace { face_id: u64 },
    Trim { face_id: u64, source: Error },
    SingularBoundary { face_id: u64, arc_index: usize },
    DegenerateEdge { edge_id: u64 },
    VertexGap { vertex_id: u64, gap_mm: f64 },
    Seam { edge_id: u64, source: PcurveError },
    SeamOrientation { edge_id: u64, angle_deg: f64 },
    Topology,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RollingBoundaryUse {
    pub edge_id: u64,
    pub traversal: NativeSewUse,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RollingSheetReport {
    pub max_paired_lift_bound_mm: f64,
    /// Existing conservative projected-normal coefficient guard on each
    /// entire original support (source A, source B, fitted blend).
    pub normal_lower_bounds: [f64; 3],
    pub max_sampled_oriented_normal_deg: f64,
    pub max_vertex_gap_mm: f64,
    pub seam_stations: usize,
    pub boundary_stations: usize,
}
/// Distinct from the closed NativeTrimShell type. Three original-support
/// disks with exact local edge/vertex IDs, two sewn contact paths and one
/// ordered free boundary. Face IDs 1,2 preserve source order; 3 is the sweep.
#[derive(Clone, Debug, PartialEq)]
pub struct VariableRollingSheet {
    faces: [NativeSewFace; 3],
    seams: Vec<NativeSewEdge>,
    boundary: Vec<RollingBoundaryUse>,
    vertex_count: usize,
    edge_count: usize,
    report: RollingSheetReport,
}
impl VariableRollingSheet {
    pub fn faces(&self) -> &[NativeSewFace; 3] {
        &self.faces
    }
    pub fn seams(&self) -> &[NativeSewEdge] {
        &self.seams
    }
    pub fn boundary(&self) -> &[RollingBoundaryUse] {
        &self.boundary
    }
    pub fn vertex_count(&self) -> usize {
        self.vertex_count
    }
    pub fn edge_count(&self) -> usize {
        self.edge_count
    }
    pub fn euler_characteristic(&self) -> isize {
        self.vertex_count as isize - self.edge_count as isize + 3
    }
    pub fn enclosure_verified(&self) -> bool {
        false
    }
    pub fn report(&self) -> RollingSheetReport {
        self.report
    }
}

type RingArc = (UvCurve, NativeSewArc);
fn arc(edge_id: u64, a: u64, b: u64) -> NativeSewArc {
    NativeSewArc {
        edge_id,
        vertices: [a, b],
    }
}
fn line(a: [f64; 2], b: [f64; 2], domain: [f64; 2]) -> Result<UvCurve, Error> {
    let [lo, hi] = domain;
    UvCurve::new(Axis::new(1, vec![lo, lo, hi, hi])?, vec![a, b], vec![1.; 2])
}
fn reversed_ring(mut ring: Vec<RingArc>) -> Result<Vec<RingArc>, Error> {
    ring.reverse();
    ring.into_iter()
        .map(|(c, mut a)| {
            a.vertices.reverse();
            Ok((c.reversed_bezier()?, a))
        })
        .collect()
}
fn disk_face(
    id: u64,
    surface: &Surface,
    ring: Vec<RingArc>,
    ccw: bool,
) -> Result<NativeSewFace, RollingSheetError> {
    let err = |source| RollingSheetError::Trim {
        face_id: id,
        source,
    };
    // Store CCW source UV rings and express desired topological orientation
    // with the existing reversed-face flag, never flipping the original support.
    let ring = if ccw {
        ring
    } else {
        reversed_ring(ring).map_err(err)?
    };
    let (curves, arcs) = ring.into_iter().unzip();
    Ok(NativeSewFace {
        id,
        region: FreeTrimRegion::new(surface.clone(), curves, vec![]).map_err(err)?,
        reversed: !ccw,
        arcs,
    })
}
#[derive(Clone, Copy)]
struct SheetIds {
    n: usize,
}
impl SheetIds {
    fn vertex(self, side: usize, station: usize) -> u64 {
        1 + (side * (self.n + 1) + station) as u64
    }
    fn rail_vertex(self, side: usize, end: usize) -> u64 {
        1 + (2 * (self.n + 1) + 2 * side + end) as u64
    }
    fn seam(self, side: usize, span: usize) -> u64 {
        1 + (side * self.n + span) as u64
    }
    fn cap(self, end: usize) -> u64 {
        1 + (2 * self.n + end) as u64
    }
    fn rail(self, side: usize, k: usize) -> u64 {
        1 + (2 * self.n + 2 + 3 * side + k) as u64
    }
}
fn source_disk(
    source: &Surface,
    sweep: &VariableRollingSurface,
    side: usize,
    retain: RetainedRail,
    ids: SheetIds,
) -> Result<NativeSewFace, RollingSheetError> {
    let face_id = 1 + side as u64;
    let err = |source| RollingSheetError::Trim { face_id, source };
    let axis = retain.monotone_axis;
    if axis > 1 || !retain.coordinate.is_finite() {
        return Err(RollingSheetError::InvalidRail { side });
    }
    let rail_axis = 1 - axis;
    let domains = [source.axes().0.domain(), source.axes().1.domain()];
    if !(domains[rail_axis][0]..=domains[rail_axis][1]).contains(&retain.coordinate) {
        return Err(RollingSheetError::InvalidRail { side });
    }
    let curves: Vec<_> = sweep.spans().iter().map(|s| &s.source_uv[side]).collect();
    let first = curves[0].poles()[0];
    let last = *curves[ids.n - 1]
        .poles()
        .last()
        .ok_or(RollingSheetError::InvalidInput)?;
    let direction = (last[axis] - first[axis]).signum();
    if first[axis] == last[axis]
        || curves.iter().any(|c| {
            c.axis().degree() != 3
                || c.poles().len() != 4
                || c.weights() != [1.; 4]
                || c.poles()
                    .windows(2)
                    .any(|w| direction * (w[1][axis] - w[0][axis]) <= 0.)
        })
        || curves
            .windows(2)
            .any(|w| w[0].poles().last() != w[1].poles().first())
    {
        return Err(RollingSheetError::NonmonotoneContact { side });
    }
    let min = curves
        .iter()
        .flat_map(|c| c.poles())
        .map(|p| p[rail_axis])
        .fold(f64::INFINITY, f64::min);
    let max = curves
        .iter()
        .flat_map(|c| c.poles())
        .map(|p| p[rail_axis])
        .fold(f64::NEG_INFINITY, f64::max);
    let rail_sign = if retain.coordinate > max {
        1.
    } else if retain.coordinate < min {
        -1.
    } else {
        return Err(RollingSheetError::InvalidRail { side });
    };
    let remote = |mut p: [f64; 2]| {
        p[rail_axis] = retain.coordinate;
        p
    };
    // Natural ascending contact path has strip winding determined exactly
    // by monotonicity and the strict side of the rail. Reverse A traversal
    // to oppose the blend's lower boundary; B remains ascending.
    let natural_ccw = direction * rail_sign * if axis == 0 { 1. } else { -1. } > 0.;
    let mut ring = Vec::with_capacity(ids.n + 3);
    for (j, c) in curves.into_iter().enumerate() {
        ring.push((
            c.clone(),
            arc(
                ids.seam(side, j),
                ids.vertex(side, j),
                ids.vertex(side, j + 1),
            ),
        ));
    }
    let r0 = remote(first);
    let r1 = remote(last);
    ring.extend([
        (
            line(last, r1, [0., 1.]).map_err(err)?,
            arc(
                ids.rail(side, 0),
                ids.vertex(side, ids.n),
                ids.rail_vertex(side, 1),
            ),
        ),
        (
            line(r1, r0, [0., 1.]).map_err(err)?,
            arc(
                ids.rail(side, 1),
                ids.rail_vertex(side, 1),
                ids.rail_vertex(side, 0),
            ),
        ),
        (
            line(r0, first, [0., 1.]).map_err(err)?,
            arc(
                ids.rail(side, 2),
                ids.rail_vertex(side, 0),
                ids.vertex(side, 0),
            ),
        ),
    ]);
    if side == 0 {
        disk_face(
            face_id,
            source,
            reversed_ring(ring).map_err(err)?,
            !natural_ccw,
        )
    } else {
        disk_face(face_id, source, ring, natural_ccw)
    }
}
fn blend_disk(
    sweep: &VariableRollingSurface,
    ids: SheetIds,
) -> Result<NativeSewFace, RollingSheetError> {
    let err = |source| RollingSheetError::Trim { face_id: 3, source };
    let mut lower = Vec::with_capacity(ids.n);
    let mut upper = Vec::with_capacity(ids.n);
    let mut previous = None;
    for (j, span) in sweep.spans().iter().enumerate() {
        let [lo, hi] = span.source_uv[0].axis().domain();
        if span.source_uv[1].axis().domain() != [lo, hi] || previous.is_some_and(|x| x != lo) {
            return Err(RollingSheetError::InvalidInput);
        }
        previous = Some(hi);
        lower.push((
            line([lo, 0.], [hi, 0.], [lo, hi]).map_err(err)?,
            arc(ids.seam(0, j), ids.vertex(0, j), ids.vertex(0, j + 1)),
        ));
        upper.push((
            line([lo, 1.], [hi, 1.], [lo, hi]).map_err(err)?,
            arc(ids.seam(1, j), ids.vertex(1, j), ids.vertex(1, j + 1)),
        ));
    }
    let [lo, hi] = sweep.surface().axes().0.domain();
    if sweep.spans()[0].source_uv[0].axis().domain()[0] != lo
        || previous != Some(hi)
        || sweep.surface().axes().1.domain() != [0., 1.]
    {
        return Err(RollingSheetError::InvalidInput);
    }
    lower.push((
        line([hi, 0.], [hi, 1.], [0., 1.]).map_err(err)?,
        arc(ids.cap(1), ids.vertex(0, ids.n), ids.vertex(1, ids.n)),
    ));
    lower.extend(reversed_ring(upper).map_err(err)?);
    lower.push((
        line([lo, 1.], [lo, 0.], [0., 1.]).map_err(err)?,
        arc(ids.cap(0), ids.vertex(1, 0), ids.vertex(0, 0)),
    ));
    disk_face(3, sweep.surface(), lower, true)
}

// Connected single cycle (interior vertex) or single path (boundary vertex)
// of incident edge corners. Repeated, branched or disconnected links fail.
fn valid_vertex_link(corners: &[(u64, u64)], boundary: bool) -> bool {
    let mut next = BTreeMap::new();
    let mut prev = BTreeSet::new();
    for &(a, b) in corners {
        if a == b || next.insert(a, b).is_some() || !prev.insert(b) {
            return false;
        }
    }
    let start = if boundary {
        let starts: Vec<_> = next.keys().filter(|x| !prev.contains(x)).copied().collect();
        if starts.len() != 1 {
            return false;
        }
        starts[0]
    } else {
        let Some((&s, _)) = next.first_key_value() else {
            return false;
        };
        s
    };
    let mut at = start;
    while let Some(n) = next.remove(&at) {
        at = n;
    }
    next.is_empty() && if boundary { at != start } else { at == start }
}
fn edge_point(face: &NativeSewFace, curve: &UvCurve, t: f64) -> Result<(Point, Point), Error> {
    let uv = curve.jet(t)?;
    let j = face.region.surface().jet_ordered(uv[0][0], uv[0][1], 1)?;
    let area = cross(j[1][0], j[0][1]);
    let length = norm(area);
    let scale = norm(j[1][0]) * norm(j[0][1]);
    let tangent: Point = std::array::from_fn(|i| j[1][0][i] * uv[1][0] + j[0][1][i] * uv[1][1]);
    if !length.is_finite()
        || !scale.is_finite()
        || length <= 1e-10 * scale
        || !norm(tangent).is_finite()
        || norm(tangent) <= 0.
        || !j[0][0].iter().all(|x| x.is_finite())
    {
        return Err(Error::Singular);
    }
    Ok((
        j[0][0],
        area.map(|n| n / length * if face.reversed { -1. } else { 1. }),
    ))
}
fn validate_open_disk(
    faces: [NativeSewFace; 3],
    options: SweepOptions,
) -> Result<VariableRollingSheet, RollingSheetError> {
    let mut report = RollingSheetReport {
        max_paired_lift_bound_mm: 0.,
        normal_lower_bounds: [0.; 3],
        max_sampled_oriented_normal_deg: 0.,
        max_vertex_gap_mm: 0.,
        seam_stations: 0,
        boundary_stations: 0,
    };
    let mut uses: BTreeMap<u64, Vec<NativeSewUse>> = BTreeMap::new();
    let mut links: BTreeMap<u64, Vec<(u64, u64)>> = BTreeMap::new();
    let mut vertices: BTreeMap<u64, Vec<Point>> = BTreeMap::new();
    for (face_index, f) in faces.iter().enumerate() {
        // Unlike a boundary-only rank sample, the existing conservative
        // rational projected-normal guard covers each original knot cell
        // of the entire source support, hence its retained trim subset.
        // It is deliberately stronger than necessary and cannot claim
        // injectivity or embedded geometry.
        let support = f.region.surface();
        let (u, v) = support.axes();
        let mid = |a: &Axis| {
            let [lo, hi] = a.domain();
            lo + (hi - lo) * 0.5
        };
        let err = || RollingSheetError::UncertifiedFace { face_id: f.id };
        let j = support.jet_ordered(mid(u), mid(v), 1).map_err(|_| err())?;
        report.normal_lower_bounds[face_index] =
            certify_rational_surface_normal(support, cross(j[1][0], j[0][1]))
                .map_err(|_| err())?
                .lower_bound;
        let [ring] = f.region.loops() else {
            return Err(RollingSheetError::Topology);
        };
        if ring.len() != f.arcs.len() || f.id == 0 {
            return Err(RollingSheetError::Topology);
        }
        let mut arc_ids = BTreeSet::new();
        let mut corner_ids = BTreeSet::new();
        for (i, c) in ring.iter().enumerate() {
            let a = f.arcs[i];
            let before = f.arcs[(i + ring.len() - 1) % ring.len()];
            if a.edge_id == 0
                || a.vertices.contains(&0)
                || a.vertices[0] == a.vertices[1]
                || before.vertices[1] != a.vertices[0]
                || !arc_ids.insert(a.edge_id)
                || !corner_ids.insert(a.vertices[0])
            {
                return Err(RollingSheetError::Topology);
            }
            let [lo, hi] = c.axis().domain();
            let mut ends = [[0.; 3]; 2];
            for k in 0..=20 {
                let t = if k == 20 {
                    hi
                } else {
                    lo + (hi - lo) * f64::from(k) / 20.
                };
                let (p, _) =
                    edge_point(f, c, t).map_err(|_| RollingSheetError::SingularBoundary {
                        face_id: f.id,
                        arc_index: i,
                    })?;
                report.boundary_stations += 1;
                if k == 0 {
                    ends[0] = p;
                }
                if k == 20 {
                    ends[1] = p;
                }
            }
            if distance(ends[0], ends[1]) <= options.tolerance_mm {
                return Err(RollingSheetError::DegenerateEdge { edge_id: a.edge_id });
            }
            for (p, id) in ends.into_iter().zip(a.vertices) {
                let seen = vertices.entry(id).or_default();
                for &q in seen.iter() {
                    let gap = distance(p, q);
                    if !gap.is_finite() || gap > options.tolerance_mm {
                        return Err(RollingSheetError::VertexGap {
                            vertex_id: id,
                            gap_mm: gap,
                        });
                    }
                    report.max_vertex_gap_mm = report.max_vertex_gap_mm.max(gap);
                }
                seen.push(p);
            }
            let oriented = if f.reversed {
                [a.vertices[1], a.vertices[0]]
            } else {
                a.vertices
            };
            uses.entry(a.edge_id).or_default().push(NativeSewUse {
                face_id: f.id,
                arc_index: i,
                vertices: oriented,
            });
            links.entry(a.vertices[0]).or_default().push(if f.reversed {
                (a.edge_id, before.edge_id)
            } else {
                (before.edge_id, a.edge_id)
            });
        }
    }
    let mut seams = Vec::new();
    let mut boundary = BTreeMap::new();
    let mut boundary_in = BTreeSet::new();
    let mut neighbours: BTreeMap<u64, BTreeSet<u64>> = BTreeMap::new();
    for (&id, u) in &uses {
        match u.as_slice() {
            [x] => {
                if boundary
                    .insert(
                        x.vertices[0],
                        RollingBoundaryUse {
                            edge_id: id,
                            traversal: *x,
                        },
                    )
                    .is_some()
                    || !boundary_in.insert(x.vertices[1])
                {
                    return Err(RollingSheetError::Topology);
                }
            }
            [x, y] => {
                if x.face_id == y.face_id || x.vertices != [y.vertices[1], y.vertices[0]] {
                    return Err(RollingSheetError::Topology);
                }
                let a = faces
                    .iter()
                    .find(|f| f.id == x.face_id)
                    .ok_or(RollingSheetError::Topology)?;
                let b = faces
                    .iter()
                    .find(|f| f.id == y.face_id)
                    .ok_or(RollingSheetError::Topology)?;
                let c = &a.region.loops()[0][x.arc_index];
                let stored = &b.region.loops()[0][y.arc_index];
                let aligned = if a.arcs[x.arc_index].vertices == b.arcs[y.arc_index].vertices {
                    stored.clone()
                } else {
                    stored
                        .reversed_bezier()
                        .map_err(|_| RollingSheetError::Topology)?
                };
                let evidence = validate_paired_pcurves(
                    a.region.surface(),
                    b.region.surface(),
                    c,
                    &aligned,
                    options.tolerance_mm,
                )
                .map_err(|source| RollingSheetError::Seam {
                    edge_id: id,
                    source,
                })?;
                report.max_paired_lift_bound_mm = report
                    .max_paired_lift_bound_mm
                    .max(evidence.lift_gap_bound_mm);
                let [lo, hi] = c.axis().domain();
                for k in 0..=20 {
                    let t = if k == 20 {
                        hi
                    } else {
                        lo + (hi - lo) * f64::from(k) / 20.
                    };
                    let (_, m) =
                        edge_point(a, c, t).map_err(|_| RollingSheetError::SingularBoundary {
                            face_id: a.id,
                            arc_index: x.arc_index,
                        })?;
                    let (_, n) = edge_point(b, &aligned, t).map_err(|_| {
                        RollingSheetError::SingularBoundary {
                            face_id: b.id,
                            arc_index: y.arc_index,
                        }
                    })?;
                    // Signed normals are essential: a plausible but wrong
                    // retained side gives opposed oriented normals.
                    let dot = m.into_iter().zip(n).map(|(x, y)| x * y).sum::<f64>();
                    let angle = norm(cross(m, n)).atan2(dot).to_degrees();
                    if !angle.is_finite() || angle > options.angle_deg {
                        return Err(RollingSheetError::SeamOrientation {
                            edge_id: id,
                            angle_deg: angle,
                        });
                    }
                    report.max_sampled_oriented_normal_deg =
                        report.max_sampled_oriented_normal_deg.max(angle);
                    report.seam_stations += 1;
                }
                seams.push(NativeSewEdge {
                    id,
                    uses: [*x, *y],
                    evidence,
                });
                neighbours.entry(x.face_id).or_default().insert(y.face_id);
                neighbours.entry(y.face_id).or_default().insert(x.face_id);
            }
            _ => return Err(RollingSheetError::Topology),
        }
    }
    if boundary.is_empty() || boundary.keys().copied().collect::<BTreeSet<_>>() != boundary_in {
        return Err(RollingSheetError::Topology);
    }
    for (&id, corners) in &links {
        if !valid_vertex_link(corners, boundary.contains_key(&id)) {
            return Err(RollingSheetError::Topology);
        }
    }
    let mut reached = BTreeSet::new();
    let mut pending = vec![faces[0].id];
    while let Some(id) = pending.pop() {
        if reached.insert(id) {
            pending.extend(neighbours.get(&id).into_iter().flatten().copied());
        }
    }
    if reached.len() != faces.len() {
        return Err(RollingSheetError::Topology);
    }
    let start = *boundary
        .first_key_value()
        .ok_or(RollingSheetError::Topology)?
        .0;
    let mut at = start;
    let mut ordered = Vec::new();
    while let Some(u) = boundary.remove(&at) {
        at = u.traversal.vertices[1];
        ordered.push(u);
    }
    let vertex_count = vertices.len();
    let edge_count = uses.len();
    if at != start || !boundary.is_empty() || vertex_count as isize - edge_count as isize + 3 != 1 {
        return Err(RollingSheetError::Topology);
    }
    Ok(VariableRollingSheet {
        faces,
        seams,
        boundary: ordered,
        vertex_count,
        edge_count,
        report,
    })
}

/// Create the actual retained source UV strips, a segmented trim of the
/// existing small-circle rolling envelope and a manifold open disk. All
/// paired boundaries are revalidated on original stored native pcurves.
/// Only strict one-coordinate monotone contact paths and explicit remote
/// rails are admitted. No discovery, snapping, closed solid or global
/// interference/embedding guarantee. Radius/section/G1 remain sampled
/// as in the original sweep; geometric paired lift is whole-span bounded.
pub fn sew_variable_rolling_sheet(
    a: &Surface,
    b: &Surface,
    sweep: &VariableRollingSurface,
    retain: [RetainedRail; 2],
    options: SweepOptions,
) -> Result<VariableRollingSheet, RollingSheetError> {
    if !sweep.matches_sources(a, b) {
        return Err(RollingSheetError::SourceMismatch);
    }
    if !options.tolerance_mm.is_finite()
        || !(0. < options.tolerance_mm && options.tolerance_mm <= 0.01)
        || !options.angle_deg.is_finite()
        || !(0. < options.angle_deg && options.angle_deg <= 0.1)
        || !(2..=84).contains(&sweep.spans().len())
    {
        return Err(RollingSheetError::InvalidInput);
    }
    let evidence = sweep.report();
    if evidence.max_radius_error_mm > options.tolerance_mm
        || evidence.max_section_error_mm > options.tolerance_mm
        || sweep.max_sampled_envelope_residual_mm() > options.tolerance_mm
        || evidence.max_normal_angle_deg > options.angle_deg
    {
        return Err(RollingSheetError::SweepTolerance);
    }
    let ids = SheetIds {
        n: sweep.spans().len(),
    };
    let faces = [
        source_disk(a, sweep, 0, retain[0], ids)?,
        source_disk(b, sweep, 1, retain[1], ids)?,
        blend_disk(sweep, ids)?,
    ];
    let result = validate_open_disk(faces, options)?;
    if result.seams.len() != 2 * ids.n
        || result.boundary.len() != 8
        || result.vertex_count != 2 * ids.n + 6
        || result.edge_count != 2 * ids.n + 8
    {
        return Err(RollingSheetError::Topology);
    }
    Ok(result)
}
