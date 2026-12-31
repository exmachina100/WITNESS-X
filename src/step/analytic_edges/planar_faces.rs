//! Restricted planar STEP boundary representation, with exact straight
//! edge supports and explicit affine pcurve validation. No sewing or healing.
use super::super::{real, Entity, Schema, MAX_BYTES, MAX_ENTITIES};
use super::*;
use crate::orthogonal::{OrthogonalSolid, MAX_CUTS};
use crate::trim::{TrimDomain, TrimLocation};
use std::collections::BTreeMap;
use std::fmt::Write as _;

type Uv = [f64; 2];

const PLANAR_SHELL_FACES: usize = 128;
const PLANAR_SHELL_EDGES: usize = 4096;
// A closed conforming quadrilateral shell has exactly 4F edge uses,
// two reciprocal uses per distinct edge: 4F = 2E. The original distinct
// edge budget therefore bounds F by E/2, without enlarging that budget.
const LARGE_ORTHOGONAL_FACES: usize = PLANAR_SHELL_EDGES / 2;
// Existing analytic point/unit lookups scan the entity map. The new
// profile has exactly four raw straight edges per face and one bounded
// unit context. A scan visits actual entity components, not just records
// (a legal complex entity may have up to 64 components). Bound face *
// component visits by the prior 128-face profile at the global parser
// entity ceiling; no unbounded new nested traversal.
const ORTHOGONAL_FACE_COMPONENT_WORK: usize = PLANAR_SHELL_FACES * MAX_ENTITIES;

fn large_orthogonal_budget(
    faces: usize,
    entities: usize,
    components: usize,
) -> Result<(), StepError> {
    if !(PLANAR_SHELL_FACES + 1..=LARGE_ORTHOGONAL_FACES).contains(&faces)
        || entities > MAX_ENTITIES
        || faces
            .checked_mul(components)
            .is_none_or(|work| work > ORTHOGONAL_FACE_COMPONENT_WORK)
    {
        return Err(StepError::Limit);
    }
    Ok(())
}

fn sub3(a: Point, b: Point) -> Point {
    std::array::from_fn(|k| a[k] - b[k])
}
fn uv_gap(a: Uv, b: Uv) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}
fn check_gap(g: f64) -> Result<(), StepError> {
    if !g.is_finite() || g > ENDPOINT_MM {
        return Err(Error::ConstraintViolation.into());
    }
    Ok(())
}

impl AnalyticSurface {
    /// Inverse of the original analytic plane, in native mm.
    pub fn plane_uv(&self, point: Point) -> Result<Uv, StepError> {
        if self.kind != SurfaceKind::Plane || !point.iter().all(|x| x.is_finite()) {
            return Err(Error::InvalidInput.into());
        }
        let d = sub3(point, self.placement.origin);
        let uv = [dot(d, self.placement.x), dot(d, self.placement.y)];
        check_gap(distance(self.jet(uv[0], uv[1], 0)?[0][0], point))?;
        Ok(uv)
    }
}

/// Straight planar parameter curve with the source edge and surface IDs.
/// Explicit PCURVE retains its declared line parameters; inferred
/// plane projection uses normalized [0,1]. Jets always use edge fraction.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PlanarStepEdge {
    surface_id: u64,
    edge_id: u64,
    pcurve_id: Option<u64>,
    origin: Uv,
    step: Uv,
    parameters: [f64; 2],
}
impl PlanarStepEdge {
    pub fn surface_id(&self) -> u64 {
        self.surface_id
    }
    pub fn edge_id(&self) -> u64 {
        self.edge_id
    }
    pub fn pcurve_id(&self) -> Option<u64> {
        self.pcurve_id
    }
    pub fn parameters(&self) -> [f64; 2] {
        self.parameters
    }
    pub fn jet(&self, s: f64, order: usize) -> Result<[Uv; 4], StepError> {
        if order > 3 || !(0.0..=1.0).contains(&s) {
            return Err(Error::InvalidInput.into());
        }
        let [a, b] = self.parameters;
        let t = if s == 0.0 {
            a
        } else if s == 1.0 {
            b
        } else {
            a + (b - a) * s
        };
        let mut j = [[0.0; 2]; 4];
        j[0] = std::array::from_fn(|k| self.origin[k] + t * self.step[k]);
        if order > 0 {
            j[1] = self.step.map(|x| x * (b - a));
        }
        if !j.iter().flatten().all(|x| x.is_finite()) {
            return Err(Error::Singular.into());
        }
        Ok(j)
    }
}

impl StepFile {
    pub(super) fn surface_curve_refs(&self, id: u64) -> Result<(u64, Vec<u64>), StepError> {
        let a = self.entity(id)?.simple("SURFACE_CURVE", 4)?;
        name(&a[0], id)?;
        if enumeration(&a[3], id)? != "CURVE_3D" {
            return Err(StepError::UnsupportedEntity(id));
        }
        let line = reference(&a[1], id)?;
        let geometry = self.entity(line)?;
        if geometry.component("LINE").is_some() {
            geometry.simple("LINE", 3)?;
        } else if geometry.component("B_SPLINE_CURVE_WITH_KNOTS").is_none() {
            return Err(StepError::UnsupportedEntity(line));
        }
        let mut ids = Vec::new();
        let mut surfaces = BTreeSet::new();
        let refs = list(&a[2], id)?;
        if !(1..=2).contains(&refs.len()) {
            return Err(invalid(id));
        }
        for p in refs {
            let pc = reference(p, id)?;
            let a = self.entity(pc)?.simple("PCURVE", 3)?;
            if !surfaces.insert(reference(&a[1], pc)?) {
                return Err(invalid(id));
            }
            ids.push(pc);
        }
        Ok((line, ids))
    }

    fn project_edge(&self, surface_id: u64, edge: &StepEdge) -> Result<PlanarStepEdge, StepError> {
        if !matches!(edge.curve, EdgeGeometry::Line(_)) {
            return Err(StepError::UnsupportedEntity(edge.curve_id));
        }
        let plane = self.analytic_surface(surface_id)?;
        let a = plane.plane_uv(edge.jet(0.0, 0)?[0])?;
        let b = plane.plane_uv(edge.jet(1.0, 0)?[0])?;
        let step = [b[0] - a[0], b[1] - a[1]];
        if !step.iter().all(|x| x.is_finite()) || step[0].hypot(step[1]) <= ENDPOINT_MM {
            return Err(invalid(edge.id));
        }
        Ok(PlanarStepEdge {
            surface_id,
            edge_id: edge.id,
            pcurve_id: None,
            origin: a,
            step,
            parameters: [0.0, 1.0],
        })
    }

    fn pair2(&self, id: u64, kind: &str) -> Result<Uv, StepError> {
        let a = self.entity(id)?.simple(kind, 2)?;
        name(&a[0], id)?;
        let [x, y] = list(&a[1], id)? else {
            return Err(invalid(id));
        };
        Ok([number(x, id)?, number(y, id)?])
    }

    pub(super) fn explicit_pcurve(
        &self,
        id: u64,
        edge: &StepEdge,
    ) -> Result<PlanarStepEdge, StepError> {
        let a = self.entity(id)?.simple("PCURVE", 3)?;
        name(&a[0], id)?;
        let sid = reference(&a[1], id)?;
        let projected = self.project_edge(sid, edge)?;
        let rid = reference(&a[2], id)?;
        let r = self.entity(rid)?.simple("DEFINITIONAL_REPRESENTATION", 3)?;
        name(&r[0], rid)?;
        let [line] = list(&r[1], rid)? else {
            return Err(invalid(rid));
        };
        let cid = reference(&r[2], rid)?;
        let context = self.entity(cid)?;
        if context.components.len() != 2
            || context.component("GEOMETRIC_REPRESENTATION_CONTEXT")
                != Some(&[Value::Integer(2)][..])
        {
            return Err(StepError::UnsupportedEntity(cid));
        }
        let c = context
            .component("REPRESENTATION_CONTEXT")
            .ok_or(invalid(cid))?;
        let [a, b] = c else {
            return Err(invalid(cid));
        };
        name(a, cid)?;
        name(b, cid)?;
        let lid = reference(line, rid)?;
        let l = self.entity(lid)?.simple("LINE", 3)?;
        name(&l[0], lid)?;
        let scale = self.length_scale_mm()?;
        let origin = self
            .pair2(reference(&l[1], lid)?, "CARTESIAN_POINT")?
            .map(|x| x * scale);
        let vid = reference(&l[2], lid)?;
        let v = self.entity(vid)?.simple("VECTOR", 3)?;
        name(&v[0], vid)?;
        let direction = self.pair2(reference(&v[1], vid)?, "DIRECTION")?;
        let norm = positive(direction[0].hypot(direction[1]), vid)?;
        let unit = direction.map(|x| x / norm);
        let magnitude = positive(number(&v[2], vid)? * scale, vid)?;
        let step = unit.map(|x| x * magnitude);
        let mut parameters = [0.0; 2];
        for (i, s) in [0.0, 1.0].into_iter().enumerate() {
            let q = projected.jet(s, 0)?[0];
            parameters[i] =
                ((q[0] - origin[0]) * unit[0] + (q[1] - origin[1]) * unit[1]) / magnitude;
        }
        if parameters[0] == parameters[1] || !parameters.iter().all(|x| x.is_finite()) {
            return Err(invalid(id));
        }
        let out = PlanarStepEdge {
            surface_id: sid,
            edge_id: edge.id,
            pcurve_id: Some(id),
            origin,
            step,
            parameters,
        };
        let plane = self.analytic_surface(sid)?;
        // Both curves are affine in normalized edge fraction. Matching
        // their endpoints bounds their discrepancy along the whole segment.
        for s in [0.0, 1.0] {
            let q = out.jet(s, 0)?[0];
            check_gap(uv_gap(q, projected.jet(s, 0)?[0]))?;
            check_gap(distance(
                plane.jet(q[0], q[1], 0)?[0][0],
                edge.jet(s, 0)?[0],
            ))?;
        }
        Ok(out)
    }

    pub fn planar_pcurve(&self, id: u64, edge: u64) -> Result<PlanarStepEdge, StepError> {
        self.explicit_pcurve(id, &self.edge(edge)?)
    }

    fn planar_edge_for(&self, surface: u64, edge: &StepEdge) -> Result<PlanarStepEdge, StepError> {
        if self
            .entity(edge.curve_id)?
            .component("SURFACE_CURVE")
            .is_some()
        {
            let (_, ids) = self.surface_curve_refs(edge.curve_id)?;
            for id in ids {
                let pc = self.entity(id)?.simple("PCURVE", 3)?;
                if reference(&pc[1], id)? == surface {
                    // All associations were validated by original edge admission.
                    // Only translate the pcurve of this planar support here.
                    return self.explicit_pcurve(id, edge);
                }
            }
            return Err(StepError::UnsupportedEntity(edge.curve_id));
        }
        self.project_edge(surface, edge)
    }

    pub fn planar_edge(&self, surface: u64, edge: u64) -> Result<PlanarStepEdge, StepError> {
        self.planar_edge_for(surface, &self.edge(edge)?)
    }
}

#[derive(Clone, Debug, PartialEq)]
struct FaceLoop {
    id: u64,
    outer: bool,
    edges: Vec<OrientedStepEdge>,
    uv: Vec<Uv>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct PlanarStepFace {
    id: u64,
    surface_id: u64,
    support: AnalyticSurface,
    same_sense: bool,
    loops: Vec<FaceLoop>,
    domain: TrimDomain,
    area: f64,
}
impl PlanarStepFace {
    pub fn id(&self) -> u64 {
        self.id
    }
    pub fn surface_id(&self) -> u64 {
        self.surface_id
    }
    pub fn bound_ids(&self) -> Vec<u64> {
        self.loops.iter().map(|l| l.id).collect()
    }
    pub fn domain(&self) -> &TrimDomain {
        &self.domain
    }
    pub fn area_mm2(&self) -> f64 {
        self.area
    }
    pub fn normal(&self) -> Point {
        self.support
            .placement
            .z
            .map(|x| if self.same_sense { x } else { -x })
    }
    pub fn classify(&self, uv: Uv) -> Result<TrimLocation, StepError> {
        Ok(self.domain.classify(uv)?)
    }
    pub fn jet(&self, uv: Uv, order: usize) -> Result<Jet, StepError> {
        if self.classify(uv)? == TrimLocation::Outside {
            return Err(Error::ConstraintViolation.into());
        }
        self.support.jet(uv[0], uv[1], order)
    }
}

fn signed_area(poly: &[Uv]) -> f64 {
    let o = poly[0];
    poly.iter()
        .zip(poly.iter().cycle().skip(1))
        .map(|(a, b)| (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]))
        .sum::<f64>()
        * 0.5
}

impl StepFile {
    pub fn advanced_face(&self, id: u64) -> Result<PlanarStepFace, StepError> {
        let a = self.entity(id)?.simple("ADVANCED_FACE", 4)?;
        name(&a[0], id)?;
        let sid = reference(&a[2], id)?;
        let support = self.analytic_surface(sid)?;
        if support.kind != SurfaceKind::Plane {
            return Err(StepError::UnsupportedEntity(sid));
        }
        let same_sense = boolean(&a[3], id)?;
        let refs = list(&a[1], id)?;
        if !(1..=16).contains(&refs.len()) {
            return Err(invalid(id));
        }
        let mut loops = Vec::new();
        let mut used = BTreeSet::new();
        let mut all_edges = BTreeSet::new();
        let mut all_vertices = BTreeSet::new();
        for b in refs {
            let bid = reference(b, id)?;
            if !used.insert(bid) {
                return Err(invalid(bid));
            }
            let e = self.entity(bid)?;
            let outer = e.component("FACE_OUTER_BOUND").is_some();
            let a = e.simple(
                if outer {
                    "FACE_OUTER_BOUND"
                } else {
                    "FACE_BOUND"
                },
                3,
            )?;
            name(&a[0], bid)?;
            let mut edges = self.edge_loop(reference(&a[1], bid)?)?.edges;
            if !boolean(&a[2], bid)? {
                edges.reverse();
                for e in &mut edges {
                    e.forward = !e.forward;
                }
            }
            let mut uv = Vec::new();
            for e in &edges {
                if !all_edges.insert(e.edge_id()) || !all_vertices.insert(e.vertices()[0]) {
                    return Err(invalid(bid));
                }
                let pc = self.planar_edge_for(sid, &e.edge)?;
                for (i, v) in e.vertices().into_iter().enumerate() {
                    let vertex = self.vertex(v)?;
                    let q = support.plane_uv(vertex.point)?;
                    let s = if e.forward { i as f64 } else { 1.0 - i as f64 };
                    let p = pc.jet(s, 0)?[0];
                    check_gap(uv_gap(q, p))?;
                    if i == 0 {
                        uv.push(q);
                    }
                }
            }
            if !same_sense {
                uv.reverse();
            }
            loops.push(FaceLoop {
                id: bid,
                outer,
                edges,
                uv,
            });
        }
        if loops.iter().filter(|l| l.outer).count() != 1 {
            return Err(invalid(id));
        }
        let oi = loops.iter().position(|l| l.outer).ok_or(invalid(id))?;
        loops.swap(0, oi);
        let outer = loops[0].uv.clone();
        let holes = loops[1..].iter().map(|l| l.uv.clone()).collect();
        let bounds = std::array::from_fn(|k| {
            outer
                .iter()
                .fold([f64::INFINITY, f64::NEG_INFINITY], |r, p| {
                    [r[0].min(p[k]), r[1].max(p[k])]
                })
        });
        let domain = TrimDomain::new(bounds, outer, holes)?;
        let area = loops.iter().map(|l| signed_area(&l.uv)).sum::<f64>();
        if !area.is_finite() || area <= 0.0 {
            return Err(invalid(id));
        }
        Ok(PlanarStepFace {
            id,
            surface_id: sid,
            support,
            same_sense,
            loops,
            domain,
            area,
        })
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct PlanarStepShell {
    id: u64,
    closed: bool,
    faces: Vec<PlanarStepFace>,
    edge_count: usize,
    vertex_count: usize,
}
impl PlanarStepShell {
    pub fn id(&self) -> u64 {
        self.id
    }
    pub fn is_closed(&self) -> bool {
        self.closed
    }
    pub fn faces(&self) -> &[PlanarStepFace] {
        &self.faces
    }
    pub fn edge_count(&self) -> usize {
        self.edge_count
    }
    pub fn vertex_count(&self) -> usize {
        self.vertex_count
    }
}

fn connected(nodes: &BTreeSet<usize>, links: &[(usize, usize)]) -> bool {
    let Some(&first) = nodes.first() else {
        return false;
    };
    let mut seen = BTreeSet::from([first]);
    loop {
        let old = seen.len();
        for &(a, b) in links {
            if seen.contains(&a) {
                seen.insert(b);
            }
            if seen.contains(&b) {
                seen.insert(a);
            }
        }
        if seen.len() == old {
            return seen == *nodes;
        }
    }
}

type EdgeUse = (usize, [u64; 2]);
impl StepFile {
    pub fn shell_ids(&self) -> Vec<u64> {
        self.entities
            .values()
            .filter(|e| {
                e.component("CLOSED_SHELL").is_some() || e.component("OPEN_SHELL").is_some()
            })
            .map(|e| e.id)
            .collect()
    }
    pub fn solid_ids(&self) -> Vec<u64> {
        self.entities
            .values()
            .filter(|e| {
                e.component("MANIFOLD_SOLID_BREP").is_some()
                    || e.component("BREP_WITH_VOIDS").is_some()
            })
            .map(|e| e.id)
            .collect()
    }

    /// Combinatorial manifold validation, not a general embedded shell
    /// self-intersection or enclosure proof. Solid admission is separate.
    pub fn shell(&self, id: u64) -> Result<PlanarStepShell, StepError> {
        self.shell_bounded(id, PLANAR_SHELL_FACES)
    }

    // Only the closed, exact rectangle preflight below can request the
    // derived larger budget. All existing generic calls retain 128 faces.
    fn shell_bounded(&self, id: u64, face_limit: usize) -> Result<PlanarStepShell, StepError> {
        let e = self.entity(id)?;
        let closed = e.component("CLOSED_SHELL").is_some();
        let a = e.simple(if closed { "CLOSED_SHELL" } else { "OPEN_SHELL" }, 2)?;
        name(&a[0], id)?;
        let refs = list(&a[1], id)?;
        if !(1..=face_limit).contains(&refs.len()) {
            return Err(invalid(id));
        }
        let mut ids = BTreeSet::new();
        let mut faces = Vec::new();
        let mut uses = BTreeMap::<u64, Vec<EdgeUse>>::new();
        let mut vertices = BTreeMap::<u64, BTreeSet<usize>>::new();
        for r in refs {
            let fid = reference(r, id)?;
            if !ids.insert(fid) {
                return Err(invalid(fid));
            }
            let f = self.advanced_face(fid)?;
            let index = faces.len();
            for l in &f.loops {
                for e in &l.edges {
                    let v = e.vertices();
                    let u = uses.entry(e.edge_id()).or_default();
                    if u.len() >= 2 {
                        return Err(invalid(id));
                    }
                    u.push((index, v));
                    for x in v {
                        vertices.entry(x).or_default().insert(index);
                    }
                }
            }
            if uses.len() > PLANAR_SHELL_EDGES {
                return Err(StepError::Limit);
            }
            faces.push(f);
        }
        let mut links = Vec::new();
        let mut fans = BTreeMap::<u64, Vec<(usize, usize)>>::new();
        for u in uses.values() {
            match u.as_slice() {
                [(a, x), (b, y)] if a != b && *x == [y[1], y[0]] => {
                    links.push((*a, *b));
                    for v in x {
                        fans.entry(*v).or_default().push((*a, *b));
                    }
                }
                [_] if !closed => {}
                _ => return Err(invalid(id)),
            }
        }
        if !connected(&(0..faces.len()).collect(), &links) {
            return Err(invalid(id));
        }
        for (v, fs) in &vertices {
            if !connected(fs, fans.get(v).map(Vec::as_slice).unwrap_or(&[])) {
                return Err(invalid(id));
            }
        }
        Ok(PlanarStepShell {
            id,
            closed,
            faces,
            edge_count: uses.len(),
            vertex_count: vertices.len(),
        })
    }

    // Additive closed single-shell rectangle profile. Do not route generic
    // planar/mixed shells, OPEN_SHELL or BREP_WITH_VOIDS through this path.
    // Cheap structural/grid/edge-use checks precede the original expensive
    // face parser. The actual source still undergoes every original support,
    // trim, reciprocal orientation, manifold and native cell-inventory check.
    fn large_orthogonal_shell(&self, id: u64) -> Result<PlanarStepShell, StepError> {
        let shell = self.entity(id)?.simple("CLOSED_SHELL", 2)?;
        name(&shell[0], id)?;
        let refs = list(&shell[1], id)?;
        let components = self
            .entities
            .values()
            .try_fold(0usize, |n, e| n.checked_add(e.components.len()))
            .ok_or(StepError::Limit)?;
        large_orthogonal_budget(refs.len(), self.entities.len(), components)?;

        // Only one short unit assignment and direct SI millimetres for this
        // larger, raw native-style profile. No conversion recursion or many
        // unit assignments hiding repeated expensive lookups. Other profiles
        // retain the existing unit admissibility unchanged.
        let mut context = None;
        for e in self.entities.values() {
            if let Some(a) = e.component("GLOBAL_UNIT_ASSIGNED_CONTEXT") {
                let [units] = a else {
                    return Err(invalid(e.id));
                };
                let units = list(units, e.id)?;
                if units.len() != 3
                    || context.replace(e.id).is_some()
                    || e.components.len() != 3
                    || e.component("GEOMETRIC_REPRESENTATION_CONTEXT")
                        != Some(&[Value::Integer(3)][..])
                    || e.component("REPRESENTATION_CONTEXT").is_none()
                {
                    return Err(StepError::UnsupportedEntity(e.id));
                }
                let expected = [
                    (
                        "LENGTH_UNIT",
                        [Value::Enum("MILLI".into()), Value::Enum("METRE".into())],
                    ),
                    (
                        "PLANE_ANGLE_UNIT",
                        [Value::Omitted, Value::Enum("RADIAN".into())],
                    ),
                    (
                        "SOLID_ANGLE_UNIT",
                        [Value::Omitted, Value::Enum("STERADIAN".into())],
                    ),
                ];
                let mut seen = BTreeSet::new();
                for u in units {
                    let uid = reference(u, e.id)?;
                    let unit = self.entity(uid)?;
                    let (kind, si) = expected
                        .iter()
                        .find(|(kind, _)| unit.component(kind).is_some())
                        .ok_or(StepError::UnsupportedEntity(uid))?;
                    if !seen.insert(*kind)
                        || unit.components.len() != 3
                        || unit.component(kind) != Some(&[][..])
                        || unit.component("NAMED_UNIT") != Some(&[Value::Derived][..])
                        || unit.component("SI_UNIT") != Some(&si[..])
                    {
                        return Err(StepError::UnsupportedEntity(uid));
                    }
                }
                if seen.len() != 3 {
                    return Err(StepError::AmbiguousUnits);
                }
            }
        }
        if context.is_none() || self.length_scale_mm()? != 1.0 {
            return Err(StepError::AmbiguousUnits);
        }

        let mut face_ids = BTreeSet::new();
        let mut edge_uses = BTreeMap::<u64, usize>::new();
        let mut coordinates: [BTreeSet<u64>; 3] = std::array::from_fn(|_| BTreeSet::new());
        for r in refs {
            let fid = reference(r, id)?;
            if !face_ids.insert(fid) {
                return Err(invalid(fid));
            }
            let f = self.entity(fid)?.simple("ADVANCED_FACE", 4)?;
            let bounds = list(&f[1], fid)?;
            if bounds.len() != 1 {
                return Err(StepError::UnsupportedEntity(fid));
            }
            let sid = reference(&f[2], fid)?;
            self.entity(sid)?.simple("PLANE", 2)?;
            let bid = reference(&bounds[0], fid)?;
            let b = self.entity(bid)?.simple("FACE_OUTER_BOUND", 3)?;
            let lid = reference(&b[1], bid)?;
            let l = self.entity(lid)?.simple("EDGE_LOOP", 2)?;
            let edges = list(&l[1], lid)?;
            if edges.len() != 4 {
                return Err(StepError::UnsupportedEntity(lid));
            }
            for r in edges {
                let oid = reference(r, lid)?;
                let o = self.entity(oid)?.simple("ORIENTED_EDGE", 5)?;
                let eid = reference(&o[3], oid)?;
                let uses = edge_uses.entry(eid).or_default();
                *uses += 1;
                if *uses > 2 {
                    return Err(invalid(eid));
                }
                let edge = self.entity(eid)?.simple("EDGE_CURVE", 5)?;
                let cid = reference(&edge[3], eid)?;
                // No spline, SURFACE_CURVE/pcurve, periodic or curved
                // fallback in the enlarged admission profile.
                self.entity(cid)?.simple("LINE", 3)?;
                let mut ends = [[0.0; 3]; 2];
                for (i, end) in ends.iter_mut().enumerate() {
                    let vid = reference(&edge[i + 1], eid)?;
                    let v = self.entity(vid)?.simple("VERTEX_POINT", 2)?;
                    let pid = reference(&v[1], vid)?;
                    *end = self.point_scaled(pid, 1.0)?;
                    for (k, set) in coordinates.iter_mut().enumerate() {
                        let x = if end[k] == 0.0 { 0.0 } else { end[k] };
                        set.insert(x.to_bits());
                        if set.len() > MAX_CUTS {
                            return Err(StepError::Limit);
                        }
                    }
                }
                if (0..3).filter(|&k| ends[0][k] != ends[1][k]).count() != 1 {
                    return Err(invalid(eid));
                }
            }
            if edge_uses.len() > PLANAR_SHELL_EDGES {
                return Err(StepError::Limit);
            }
        }
        if edge_uses.len() != refs.len() * 2 || edge_uses.values().any(|&uses| uses != 2) {
            return Err(invalid(id));
        }
        self.shell_bounded(id, LARGE_ORTHOGONAL_FACES)
    }

    fn single_large_entity(&self, kind: &str) -> Result<&Entity, StepError> {
        let mut found = self
            .entities
            .values()
            .filter(|e| e.component(kind).is_some());
        let first = found.next().ok_or(Error::ConstraintViolation)?;
        if found.next().is_some() {
            return Err(invalid(first.id));
        }
        Ok(first)
    }

    // The extended output is a directly rooted AP242 *single* product,
    // not an unrooted entity bag or transformed/mapped occurrence. Validate
    // the complete raw source hierarchy, including the matching context
    // and selected original solid; retain legacy unrooted small profiles.
    fn large_orthogonal_product(&self, solid: u64) -> Result<(), StepError> {
        if self.schema() != Schema::Ap242 || self.solid_ids() != [solid] {
            return Err(invalid(solid));
        }
        let rep = self.single_large_entity("ADVANCED_BREP_SHAPE_REPRESENTATION")?;
        let a = rep.simple("ADVANCED_BREP_SHAPE_REPRESENTATION", 3)?;
        name(&a[0], rep.id)?;
        let [item] = list(&a[1], rep.id)? else {
            return Err(invalid(rep.id));
        };
        if reference(item, rep.id)? != solid {
            return Err(invalid(rep.id));
        }
        let ctx = self.single_large_entity("GLOBAL_UNIT_ASSIGNED_CONTEXT")?;
        if reference(&a[2], rep.id)? != ctx.id
            || ctx.component("GEOMETRIC_REPRESENTATION_CONTEXT") != Some(&[Value::Integer(3)][..])
        {
            return Err(invalid(ctx.id));
        }
        self.require_radians()?;
        let root = self.single_large_entity("SHAPE_DEFINITION_REPRESENTATION")?;
        let link = root.simple("SHAPE_DEFINITION_REPRESENTATION", 2)?;
        if reference(&link[1], root.id)? != rep.id {
            return Err(invalid(root.id));
        }
        let ds_id = reference(&link[0], root.id)?;
        let ds = self.entity(ds_id)?.simple("PRODUCT_DEFINITION_SHAPE", 3)?;
        let pd_id = reference(&ds[2], ds_id)?;
        let pd = self.entity(pd_id)?.simple("PRODUCT_DEFINITION", 4)?;
        let pf_id = reference(&pd[2], pd_id)?;
        let pf = self
            .entity(pf_id)?
            .simple("PRODUCT_DEFINITION_FORMATION", 3)?;
        let pid = reference(&pf[2], pf_id)?;
        let product = self.entity(pid)?.simple("PRODUCT", 4)?;
        for (label, id) in [
            (&pd[0], pd_id),
            (&pf[0], pf_id),
            (&product[0], pid),
            (&product[1], pid),
        ] {
            if !matches!(label, Value::Text(s) if !s.is_empty() && s.len() <= 256) {
                return Err(invalid(id));
            }
        }
        let dc_id = reference(&pd[3], pd_id)?;
        let dc = self
            .entity(dc_id)?
            .simple("PRODUCT_DEFINITION_CONTEXT", 3)?;
        let app_id = reference(&dc[1], dc_id)?;
        self.entity(app_id)?.simple("APPLICATION_CONTEXT", 1)?;
        let [pc] = list(&product[3], pid)? else {
            return Err(invalid(pid));
        };
        let pc_id = reference(pc, pid)?;
        let pc = self.entity(pc_id)?.simple("PRODUCT_CONTEXT", 3)?;
        if reference(&pc[1], pc_id)? != app_id
            || pc[2] != Value::Text("mechanical".into())
            || dc[2] != Value::Text("design".into())
        {
            return Err(invalid(pc_id));
        }
        let protocol = self.single_large_entity("APPLICATION_PROTOCOL_DEFINITION")?;
        let ap = protocol.simple("APPLICATION_PROTOCOL_DEFINITION", 4)?;
        if reference(&ap[3], protocol.id)? != app_id
            || ap[0] != Value::Text("international standard".into())
            || ap[1] != Value::Text("ap242_managed_model_based_3d_engineering".into())
            || ap[2] != Value::Integer(2014)
        {
            return Err(invalid(protocol.id));
        }
        self.validate_dependencies(root.id)?;
        Ok(())
    }

    /// Reconstruct the admitted axis-aligned rectangular boundary
    /// profile, including through holes and explicitly oriented voids.
    pub fn solid(&self, id: u64) -> Result<OrthogonalSolid, StepError> {
        let entity = self.entity(id)?;
        let has_voids = entity.component("BREP_WITH_VOIDS").is_some();
        let a = entity.simple(
            if has_voids {
                "BREP_WITH_VOIDS"
            } else {
                "MANIFOLD_SOLID_BREP"
            },
            if has_voids { 3 } else { 2 },
        )?;
        name(&a[0], id)?;
        let outer_id = reference(&a[1], id)?;
        let mut shell_ids = BTreeSet::from([outer_id]);
        let large_closed = !has_voids
            && self
                .entity(outer_id)?
                .component("CLOSED_SHELL")
                .map(|a| {
                    a.get(1)
                        .ok_or(invalid(outer_id))
                        .and_then(|v| list(v, outer_id))
                })
                .transpose()?
                .is_some_and(|refs| refs.len() > PLANAR_SHELL_FACES);
        let outer = if large_closed {
            let shell = self.large_orthogonal_shell(outer_id)?;
            self.large_orthogonal_product(id)?;
            shell
        } else {
            self.shell(outer_id)?
        };
        let mut all_points = BTreeSet::new();
        let mut rectangles = self.shell_rectangles(&outer, &mut all_points)?;
        let outside = OrthogonalSolid::from_oriented_rectangles(&rectangles)?;
        if outside.body_count() != 1 || outside.shell_count() != 1 {
            return Err(invalid(id));
        }
        let mut void_regions = Vec::<OrthogonalSolid>::new();
        if has_voids {
            let refs = list(&a[2], id)?;
            if !(1..=16).contains(&refs.len()) {
                return Err(invalid(id));
            }
            for v in refs {
                let oid = reference(v, id)?;
                let o = self.entity(oid)?.simple("ORIENTED_CLOSED_SHELL", 4)?;
                name(&o[0], oid)?;
                if o[1] != Value::Derived || boolean(&o[3], oid)? {
                    return Err(invalid(oid));
                }
                let sid = reference(&o[2], oid)?;
                if !shell_ids.insert(sid) {
                    return Err(invalid(sid));
                }
                let shell = self.shell(sid)?;
                let mut quads = self.shell_rectangles(&shell, &mut all_points)?;
                let void = OrthogonalSolid::from_oriented_rectangles(&quads)?;
                if void.body_count() != 1
                    || void.shell_count() != 1
                    || !outside.contains_solid(&void)?
                {
                    return Err(invalid(sid));
                }
                for prior in &void_regions {
                    if prior.overlaps_volume(&void)? {
                        return Err(invalid(sid));
                    }
                }
                for q in &mut quads {
                    q.reverse();
                }
                rectangles.extend(quads);
                if rectangles.len() > 4096 {
                    return Err(StepError::Limit);
                }
                void_regions.push(void);
            }
        }
        let result = OrthogonalSolid::from_oriented_rectangles(&rectangles)?;
        if result.body_count() != 1 || result.shell_count() != 1 + void_regions.len() {
            return Err(invalid(id));
        }
        let topology = result.topology()?;
        if topology
            .shells
            .iter()
            .filter(|s| s.signed_volume_mm3 > 0.0)
            .count()
            != 1
        {
            return Err(invalid(id));
        }
        // Independently reconstruct set subtraction using native Booleans.
        let mut expected = outside;
        for void in void_regions {
            expected = expected.boolean(&void, crate::orthogonal::BooleanOp::Difference)?;
        }
        if expected.compact()? != result.compact()? {
            return Err(Error::ConstraintViolation.into());
        }
        Ok(result.compact()?)
    }

    fn shell_rectangles(
        &self,
        shell: &PlanarStepShell,
        all_points: &mut BTreeSet<[u64; 3]>,
    ) -> Result<Vec<[Point; 4]>, StepError> {
        if !shell.closed {
            return Err(invalid(shell.id));
        }
        let mut ids = BTreeMap::<u64, Point>::new();
        let mut coord_ids = BTreeMap::<[u64; 3], u64>::new();
        let mut rectangles = Vec::new();
        for f in &shell.faces {
            if f.loops.len() != 1 || f.loops[0].edges.len() != 4 {
                return Err(StepError::UnsupportedEntity(f.id));
            }
            let normal = f.normal();
            let k = (0..3)
                .find(|&k| normal[k].abs() == 1.0 && (0..3).all(|i| i == k || normal[i] == 0.0))
                .ok_or(invalid(f.id))?;
            let mut q = [[0.0; 3]; 4];
            for (i, e) in f.loops[0].edges.iter().enumerate() {
                let v = e.vertices()[0];
                let point = self
                    .vertex(v)?
                    .point
                    .map(|x| if x == 0.0 { 0.0 } else { x });
                let key = point.map(f64::to_bits);
                if coord_ids.insert(key, v).is_some_and(|old| old != v) {
                    return Err(invalid(v));
                }
                ids.insert(v, point);
                q[i] = point;
            }
            if !q.iter().all(|p| p[k] == q[0][k]) {
                return Err(invalid(f.id));
            }
            let n = crate::cross(sub3(q[1], q[0]), sub3(q[3], q[0]));
            if !n[k].is_finite() || n[k] * normal[k] <= 0.0 {
                return Err(invalid(f.id));
            }
            check_gap((n[k].abs() - f.area).abs())?;
            rectangles.push(q);
        }
        for p in ids.values() {
            if !all_points.insert(p.map(f64::to_bits)) {
                return Err(invalid(shell.id));
            }
        }
        Ok(rectangles)
    }
}

struct Writer {
    data: String,
    next: u64,
}
impl Writer {
    fn add(&mut self, record: String) -> u64 {
        self.next += 1;
        let _ = writeln!(self.data, "#{}={record};", self.next);
        self.next
    }
    fn point(&mut self, p: Point) -> u64 {
        self.add(format!(
            "CARTESIAN_POINT('',({},{},{}))",
            real(p[0]),
            real(p[1]),
            real(p[2])
        ))
    }
    fn direction(&mut self, p: Point) -> u64 {
        self.add(format!(
            "DIRECTION('',({},{},{}))",
            real(p[0]),
            real(p[1]),
            real(p[2])
        ))
    }
}

/// Deterministic, geometry/topology-level AP242 rectangular box export.
/// No product/assembly/PMI metadata or external conformance claim.
pub fn export_box(solid: &OrthogonalSolid) -> Result<String, StepError> {
    let bounds = solid.bounds().ok_or(Error::InvalidInput)?;
    let candidate = OrthogonalSolid::from_boxes(&[bounds])?;
    if solid.compact()? != candidate.compact()? {
        return Err(Error::ConstraintViolation.into());
    }
    let lo = bounds.min();
    let hi = bounds.max();
    let mut w=Writer{data:String::from("ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('Witness X box topology'),'2;1');\nFILE_NAME('box.stp','1970-01-01T00:00:00',(''),(''),'WX','WX','');\nFILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));\nENDSEC;\nDATA;\n#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n#2=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));\n#3=(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT());\n#4=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#3)) REPRESENTATION_CONTEXT('',''));\n"),next:4};
    let points: [Point; 8] = std::array::from_fn(|i| {
        std::array::from_fn(|k| if i & (1 << k) == 0 { lo[k] } else { hi[k] })
    });
    let point_ids = points.map(|p| w.point(p));
    let vertex_ids = point_ids.map(|id| w.add(format!("VERTEX_POINT('',#{id})")));
    let mut edges = BTreeMap::new();
    for i in 0..8 {
        for k in 0..3 {
            let j = i | (1 << k);
            if i == j {
                continue;
            }
            let d = w.direction(std::array::from_fn(|a| if a == k { 1.0 } else { 0.0 }));
            let v = w.add(format!("VECTOR('',#{d},{})", real(hi[k] - lo[k])));
            let l = w.add(format!("LINE('',#{},#{v})", point_ids[i]));
            let e = w.add(format!(
                "EDGE_CURVE('',#{},#{},#{l},.T.)",
                vertex_ids[i], vertex_ids[j]
            ));
            edges.insert((i, j), e);
        }
    }
    let mut faces = Vec::new();
    for (side, loop_ids) in [
        [0, 4, 6, 2],
        [1, 3, 7, 5],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 2, 3, 1],
        [4, 5, 7, 6],
    ]
    .into_iter()
    .enumerate()
    {
        let normal = w.direction(std::array::from_fn(|k| {
            if k == side / 2 {
                if side % 2 == 0 {
                    -1.0
                } else {
                    1.0
                }
            } else {
                0.0
            }
        }));
        let x = w.direction(sub3(points[loop_ids[1]], points[loop_ids[0]]));
        let placement = w.add(format!(
            "AXIS2_PLACEMENT_3D('',#{},#{normal},#{x})",
            point_ids[loop_ids[0]]
        ));
        let plane = w.add(format!("PLANE('',#{placement})"));
        let mut oriented = Vec::new();
        for (&i, &j) in loop_ids.iter().zip(loop_ids.iter().cycle().skip(1)) {
            let edge = edges[&(i.min(j), i.max(j))];
            let id = w.add(format!(
                "ORIENTED_EDGE('',*,*,#{edge},.{}.)",
                if i < j { "T" } else { "F" }
            ));
            oriented.push(format!("#{id}"));
        }
        let l = w.add(format!("EDGE_LOOP('',({}))", oriented.join(",")));
        let b = w.add(format!("FACE_OUTER_BOUND('',#{l},.T.)"));
        let f = w.add(format!("ADVANCED_FACE('',(#{b}),#{plane},.T.)"));
        faces.push(format!("#{f}"));
    }
    let s = w.add(format!("CLOSED_SHELL('',({}))", faces.join(",")));
    let id = w.add(format!("MANIFOLD_SOLID_BREP('',#{s})"));
    w.add(format!("ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{id}),#4)"));
    w.data.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    // A generated file is accepted only if the native translator
    // reconstructs exactly the intended canonical solid.
    let parsed = StepFile::parse(&w.data)?;
    if parsed.solid(id)?.compact()? != candidate.compact()? {
        return Err(Error::ConstraintViolation.into());
    }
    Ok(w.data)
}

/// Deterministic native orthogonal boundary exchange. Uses shared
/// rectangle patches and one material body, including separate void shells.
/// No general STEP topology or product metadata claim.
pub fn export_orthogonal(solid: &OrthogonalSolid) -> Result<String, StepError> {
    let candidate = solid.compact()?;
    if candidate.body_count() != 1 {
        return Err(Error::InvalidInput.into());
    }
    let topology = candidate.topology()?;
    let large_closed =
        topology.shells.len() == 1 && topology.shells[0].faces.len() > PLANAR_SHELL_FACES;
    if topology.shells.len() > 17
        || (!large_closed
            && topology
                .shells
                .iter()
                .any(|s| s.faces.len() > PLANAR_SHELL_FACES))
    {
        return Err(StepError::Limit);
    }
    if large_closed {
        let (f, e, v) = (
            topology.faces.len(),
            topology.edges.len(),
            topology.vertices.len(),
        );
        if e > PLANAR_SHELL_EDGES || f.checked_mul(2) != Some(e) || candidate.shell_count() != 1 {
            return Err(StepError::Limit);
        }
        // Exact native record count: 4 unit/context, 2 per vertex,
        // 4 per edge, 11 per face, then shell/solid/representation,
        // plus nine direct AP242 root/product records for this profile.
        let records = 16usize
            .checked_add(v.checked_mul(2).ok_or(StepError::Limit)?)
            .and_then(|n| n.checked_add(e.checked_mul(4)?))
            .and_then(|n| n.checked_add(f.checked_mul(11)?))
            .ok_or(StepError::Limit)?;
        // The four canonical complex unit/context records each have
        // three components; every other record is simple: +8 components.
        large_orthogonal_budget(f, records, records.checked_add(8).ok_or(StepError::Limit)?)?;
        // All native emitted records are <256 bytes (bounded numeric
        // representation and entity IDs); the shell list is the exception.
        // Include its bounded references and header/footer separately.
        let bytes = records
            .checked_mul(256)
            .and_then(|n| n.checked_add(f.checked_mul(8)?))
            .and_then(|n| n.checked_add(1024))
            .ok_or(StepError::Limit)?;
        if bytes > MAX_BYTES {
            return Err(StepError::Limit);
        }
    }
    let mut w=Writer{data:String::from("ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('Witness X orthogonal topology'),'2;1');\nFILE_NAME('orthogonal.stp','1970-01-01T00:00:00',(''),(''),'WX','WX','');\nFILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));\nENDSEC;\nDATA;\n#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n#2=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));\n#3=(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT());\n#4=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#3)) REPRESENTATION_CONTEXT('',''));\n"),next:4};
    let point_ids: Vec<_> = topology.vertices.iter().map(|&p| w.point(p)).collect();
    let vertex_ids: Vec<_> = point_ids
        .iter()
        .map(|id| w.add(format!("VERTEX_POINT('',#{id})")))
        .collect();
    let mut edges = BTreeMap::new();
    for e in &topology.edges {
        let [i, j] = e.vertices;
        let delta = sub3(topology.vertices[j], topology.vertices[i]);
        let magnitude = crate::norm(delta);
        if !magnitude.is_finite() || magnitude <= ENDPOINT_MM {
            return Err(Error::InvalidInput.into());
        }
        let d = w.direction(delta.map(|x| x / magnitude));
        let v = w.add(format!("VECTOR('',#{d},{})", real(magnitude)));
        let l = w.add(format!("LINE('',#{},#{v})", point_ids[i]));
        let id = w.add(format!(
            "EDGE_CURVE('',#{},#{},#{l},.T.)",
            vertex_ids[i], vertex_ids[j]
        ));
        edges.insert((i, j), id);
    }
    let mut outer = None;
    let mut voids = Vec::new();
    for shell in &topology.shells {
        let reverse = shell.signed_volume_mm3 < 0.0;
        let mut faces = Vec::new();
        for &fid in &shell.faces {
            let mut ids = topology.faces[fid];
            if reverse {
                ids.reverse();
            }
            let p = ids.map(|i| topology.vertices[i]);
            let a = sub3(p[1], p[0]);
            let b = sub3(p[3], p[0]);
            let n = crate::cross(a, b);
            let normal = w.direction(n.map(|x| x.signum() * (if x == 0.0 { 0.0 } else { 1.0 })));
            let x = w.direction(a.map(|x| if x == 0.0 { 0.0 } else { x.signum() }));
            let place = w.add(format!(
                "AXIS2_PLACEMENT_3D('',#{},#{normal},#{x})",
                point_ids[ids[0]]
            ));
            let plane = w.add(format!("PLANE('',#{place})"));
            let mut oriented = Vec::new();
            for (&i, &j) in ids.iter().zip(ids.iter().cycle().skip(1)) {
                let edge = edges[&(i.min(j), i.max(j))];
                let id = w.add(format!(
                    "ORIENTED_EDGE('',*,*,#{edge},.{}.)",
                    if i < j { "T" } else { "F" }
                ));
                oriented.push(format!("#{id}"));
            }
            let l = w.add(format!("EDGE_LOOP('',({}))", oriented.join(",")));
            let b = w.add(format!("FACE_OUTER_BOUND('',#{l},.T.)"));
            let f = w.add(format!("ADVANCED_FACE('',(#{b}),#{plane},.T.)"));
            faces.push(format!("#{f}"));
        }
        let sid = w.add(format!("CLOSED_SHELL('',({}))", faces.join(",")));
        if reverse {
            let id = w.add(format!("ORIENTED_CLOSED_SHELL('',*,#{sid},.F.)"));
            voids.push(format!("#{id}"));
        } else if outer.replace(sid).is_some() {
            return Err(Error::ConstraintViolation.into());
        }
    }
    let sid = outer.ok_or(Error::ConstraintViolation)?;
    let id = if voids.is_empty() {
        w.add(format!("MANIFOLD_SOLID_BREP('',#{sid})"))
    } else {
        w.add(format!("BREP_WITH_VOIDS('',#{sid},({}))", voids.join(",")))
    };
    let rep = w.add(format!("ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{id}),#4)"));
    if large_closed {
        // Standard directly rooted AP242 product metadata, following the
        // existing native edited-shell/product emitters. No geometry change,
        // wrapper, mapped axis, or legacy output byte drift.
        let app = w.add("APPLICATION_CONTEXT('managed model based 3d engineering')".into());
        w.add(format!("APPLICATION_PROTOCOL_DEFINITION('international standard','ap242_managed_model_based_3d_engineering',2014,#{app})"));
        let pc = w.add(format!("PRODUCT_CONTEXT('',#{app},'mechanical')"));
        let p = w.add(format!(
            "PRODUCT('WX-ORTHOGONAL','Witness X orthogonal solid','',(#{pc}))"
        ));
        let pf = w.add(format!("PRODUCT_DEFINITION_FORMATION('1','',#{p})"));
        let dc = w.add(format!(
            "PRODUCT_DEFINITION_CONTEXT('part definition',#{app},'design')"
        ));
        let pd = w.add(format!("PRODUCT_DEFINITION('design','',#{pf},#{dc})"));
        let pds = w.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{pd})"));
        w.add(format!("SHAPE_DEFINITION_REPRESENTATION(#{pds},#{rep})"));
    }
    w.data.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    let f = StepFile::parse(&w.data)?;
    if f.solid(id)? != candidate {
        return Err(Error::ConstraintViolation.into());
    }
    Ok(w.data)
}

impl PlanarStepFace {
    pub(super) fn shell_uses(&self) -> Result<Vec<super::StepFaceEdgeUse>, StepError> {
        let mut out = Vec::new();
        for (li, l) in self.loops.iter().enumerate() {
            for (ei, e) in l.edges.iter().enumerate() {
                // Independent original plane projection of the affine
                // source edge, bounded over its full segment by endpoints.
                let mut bound = 0.0_f64;
                for t in [0.0, 1.0] {
                    let q = e.edge.jet(t, 0)?[0];
                    let uv = self.support.plane_uv(q)?;
                    let p = self.support.jet(uv[0], uv[1], 0)?[0][0];
                    bound = bound.max(distance(q, p));
                }
                out.push(super::StepFaceEdgeUse {
                    face: self.id,
                    bound: l.id,
                    loop_index: li,
                    edge_index: ei,
                    edge: e.edge_id(),
                    vertices: e.vertices(),
                    bound_mm: bound,
                });
            }
        }
        Ok(out)
    }
    pub(super) fn shell_sample(
        &self,
        li: usize,
        ei: usize,
        t: f64,
        order: usize,
    ) -> Result<([Point; 4], Point), StepError> {
        let e = self
            .loops
            .get(li)
            .and_then(|l| l.edges.get(ei))
            .ok_or(Error::InvalidInput)?;
        let raw = e.edge.jet(t, order)?;
        let uv = self.support.plane_uv(raw[0])?;
        let mut j = [[0.0; 3]; 4];
        j[0] = self.support.jet(uv[0], uv[1], 0)?[0][0];
        let p = self.support.placement();
        for k in 1..=order {
            j[k] = std::array::from_fn(|i| dot(raw[k], p.x) * p.x[i] + dot(raw[k], p.y) * p.y[i]);
        }
        for (x, y) in j.iter().zip(raw).take(order + 1) {
            check_gap(distance(*x, y))?;
        }
        Ok((j, self.normal()))
    }
}
