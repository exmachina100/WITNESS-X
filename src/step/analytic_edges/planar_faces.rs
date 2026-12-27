//! Restricted planar STEP boundary representation, with exact straight
//! edge supports and explicit affine pcurve validation. No sewing or healing.
use super::super::real;
use super::*;
use crate::orthogonal::{Box3, OrthogonalSolid};
use crate::trim::{TrimDomain, TrimLocation};
use std::collections::BTreeMap;
use std::fmt::Write as _;

type Uv = [f64; 2];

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
        self.entity(line)?.simple("LINE", 3)?;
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
                let p = self.explicit_pcurve(id, edge)?;
                if p.surface_id == surface {
                    return Ok(p);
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
            .filter(|e| e.component("MANIFOLD_SOLID_BREP").is_some())
            .map(|e| e.id)
            .collect()
    }

    /// Combinatorial manifold validation, not a general embedded shell
    /// self-intersection or enclosure proof. Solid admission is separate.
    pub fn shell(&self, id: u64) -> Result<PlanarStepShell, StepError> {
        let e = self.entity(id)?;
        let closed = e.component("CLOSED_SHELL").is_some();
        let a = e.simple(if closed { "CLOSED_SHELL" } else { "OPEN_SHELL" }, 2)?;
        name(&a[0], id)?;
        let refs = list(&a[1], id)?;
        if !(1..=128).contains(&refs.len()) {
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
            if uses.len() > 4096 {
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

    /// Exact axis-aligned box profile only. Independently validate all
    /// six outward rectangular sides and eight shared corner identities.
    pub fn solid(&self, id: u64) -> Result<OrthogonalSolid, StepError> {
        let a = self.entity(id)?.simple("MANIFOLD_SOLID_BREP", 2)?;
        name(&a[0], id)?;
        let shell = self.shell(reference(&a[1], id)?)?;
        if !shell.closed
            || shell.faces.len() != 6
            || shell.edge_count != 12
            || shell.vertex_count != 8
        {
            return Err(StepError::UnsupportedEntity(id));
        }
        let mut points = BTreeMap::new();
        for f in &shell.faces {
            if f.loops.len() != 1 || f.loops[0].edges.len() != 4 {
                return Err(StepError::UnsupportedEntity(id));
            }
            for e in &f.loops[0].edges {
                for v in e.vertices() {
                    points.insert(v, self.vertex(v)?.point);
                }
            }
        }
        let min = std::array::from_fn(|k| points.values().fold(f64::INFINITY, |x, p| x.min(p[k])));
        let max =
            std::array::from_fn(|k| points.values().fold(f64::NEG_INFINITY, |x, p| x.max(p[k])));
        let box3 = Box3::new(min, max)?;
        let mut corner_ids = BTreeSet::new();
        for p in points.values() {
            let mut code = 0;
            for k in 0..3 {
                if p[k] == max[k] {
                    code |= 1 << k;
                } else if p[k] != min[k] {
                    return Err(invalid(id));
                }
            }
            if !corner_ids.insert(code) {
                return Err(invalid(id));
            }
        }
        let mut sides = BTreeSet::new();
        let mut area = 0.0;
        let mut volume = 0.0;
        for f in &shell.faces {
            let n = f.normal();
            let k = (0..3)
                .find(|&k| n[k].abs() == 1.0 && (0..3).all(|i| i == k || n[i] == 0.0))
                .ok_or(invalid(id))?;
            let upper = n[k] > 0.0;
            if !sides.insert((k, upper)) {
                return Err(invalid(id));
            }
            let side = if upper { max[k] } else { min[k] };
            let mut face_vertices = BTreeSet::new();
            for e in &f.loops[0].edges {
                let v = e.vertices()[0];
                if points[&v][k] != side || !face_vertices.insert(v) {
                    return Err(invalid(id));
                }
            }
            let expected =
                (max[(k + 1) % 3] - min[(k + 1) % 3]) * (max[(k + 2) % 3] - min[(k + 2) % 3]);
            check_gap((f.area - expected).abs())?;
            area += f.area;
            volume += f.area * n[k] * (side - min[k]) / 3.0;
        }
        let out = OrthogonalSolid::from_boxes(&[box3])?;
        check_gap((area - out.area_mm2()).abs())?;
        check_gap((volume - out.volume_mm3()).abs())?;
        out.topology()?;
        Ok(out)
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
