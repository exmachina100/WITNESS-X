//! Bounded native graph-lens STEP exchange. The canonical parser validates
//! geometry and topology, then a fresh native enclosure proof admits the solid.
use super::{compressed, invalid, name, real, reference, StepError, StepFile, StepShellFace};
use crate::{
    graph_lens::{certify_graph_lens, EmbeddedGraphLens},
    nurbs::Surface,
    sewing::{sew_closed_native_trim_shell, NativeSewArc, NativeSewFace},
    trim::{FreeTrimRegion, UvCurve},
    Error, Point,
};
use std::{collections::BTreeMap, fmt::Write};

#[derive(Clone, Debug, PartialEq)]
pub struct GraphLensStepExport {
    pub text: String,
    pub solid_id: u64,
    pub shell_id: u64,
    /// Original native identity -> generated STEP entity identity.
    pub faces: BTreeMap<u64, u64>,
    pub edges: BTreeMap<u64, u64>,
    pub vertices: BTreeMap<u64, u64>,
    /// (original native face, edge) -> explicit PCURVE record.
    pub pcurves: BTreeMap<(u64, u64), u64>,
}

struct Writer {
    text: String,
    next: u64,
}
fn refs(ids: impl IntoIterator<Item = u64>) -> String {
    ids.into_iter()
        .map(|id| format!("#{id}"))
        .collect::<Vec<_>>()
        .join(",")
}
fn sense(value: bool) -> &'static str {
    if value {
        ".T."
    } else {
        ".F."
    }
}
impl Writer {
    fn add(&mut self, record: String) -> u64 {
        self.next += 1;
        writeln!(self.text, "#{}={record};", self.next).expect("string write");
        self.next
    }
    fn point<const N: usize>(&mut self, p: [f64; N]) -> u64 {
        let values = p.into_iter().map(real).collect::<Vec<_>>().join(",");
        self.add(format!("CARTESIAN_POINT('',({values}))"))
    }
    fn surface(&mut self, s: &Surface) -> u64 {
        let (u, v) = s.axes();
        let nu = u.pole_count();
        let nv = v.pole_count();
        let ids = s.poles().iter().map(|&p| self.point(p)).collect::<Vec<_>>();
        let rows = (0..nu)
            .map(|i| format!("({})", refs((0..nv).map(|j| ids[j * nu + i]))))
            .collect::<Vec<_>>()
            .join(",");
        let (um, uk) = compressed(u);
        let (vm, vk) = compressed(v);
        self.add(format!("B_SPLINE_SURFACE_WITH_KNOTS('',{},{},({rows}),.UNSPECIFIED.,.F.,.F.,.F.,{um},{vm},{uk},{vk},.UNSPECIFIED.)",u.degree(),v.degree()))
    }
    fn curve(&mut self, degree: usize, points: Vec<u64>, knots: [f64; 2]) -> u64 {
        let ids = refs(points);
        let n = degree + 1;
        let [a, b] = knots.map(real);
        self.add(format!("B_SPLINE_CURVE_WITH_KNOTS('',{degree},({ids}),.UNSPECIFIED.,.F.,.F.,({n},{n}),({a},{b}),.UNSPECIFIED.)"))
    }
    fn pcurve(&mut self, support: u64, uv: &UvCurve) -> u64 {
        let points = uv.poles().iter().map(|&p| self.point(p)).collect();
        let spline = self.curve(1, points, uv.axis().domain());
        let rep = self.add(format!("DEFINITIONAL_REPRESENTATION('',(#{spline}),#5)"));
        self.add(format!("PCURVE('',#{support},#{rep})"))
    }
}

// Exact polynomial isocurve control row/column, in original UV traversal.
fn edge_poles(s: &Surface, c: &UvCurve) -> Result<Vec<Point>, StepError> {
    let (u, v) = s.axes();
    let nu = u.pole_count();
    let nv = v.pole_count();
    let [u0, u1] = u.domain();
    let [v0, v1] = v.domain();
    let [a, b] = c.poles() else {
        return Err(Error::InvalidInput.into());
    };
    let mut p = if a[1] == b[1] && (a[1] == v0 || a[1] == v1) {
        let j = if a[1] == v0 { 0 } else { nv - 1 };
        s.poles()[j * nu..(j + 1) * nu].to_vec()
    } else if a[0] == b[0] && (a[0] == u0 || a[0] == u1) {
        let i = if a[0] == u0 { 0 } else { nu - 1 };
        (0..nv).map(|j| s.poles()[j * nu + i]).collect()
    } else {
        return Err(Error::InvalidInput.into());
    };
    if a[0] > b[0] || a[1] > b[1] {
        p.reverse()
    }
    Ok(p)
}

impl StepFile {
    /// Reconstruct an independently certified native graph lens from a
    /// closed STEP manifold solid record. No trust in a writer-side certificate.
    pub fn graph_lens_solid(
        &self,
        id: u64,
        axes: [usize; 3],
    ) -> Result<EmbeddedGraphLens, StepError> {
        self.validate_dependencies(id)?;
        let a = self.entity(id)?.simple("MANIFOLD_SOLID_BREP", 2)?;
        name(&a[0], id)?;
        let shell = self.topological_shell(reference(&a[1], id)?)?;
        if !shell.is_closed()
            || shell.faces().len() != 2
            || shell.edges().len() != 4
            || shell.vertices().len() != 4
            || shell.genus() != 0
        {
            return Err(invalid(id));
        }
        let mut faces = Vec::new();
        for f in shell.faces() {
            let StepShellFace::Nurbs(f) = f else {
                return Err(invalid(id));
            };
            if !f.domain().holes().is_empty() {
                return Err(invalid(id));
            }
            let curves = f.domain().outer().curves().to_vec();
            let edge_ids = f.edge_ids(0)?;
            if curves.len() != 4 || edge_ids.len() != 4 {
                return Err(invalid(id));
            }
            let arcs = edge_ids
                .into_iter()
                .map(|e| {
                    let u = shell
                        .edge(e)
                        .and_then(|edge| edge.uses().iter().find(|u| u.face_id() == f.id()))
                        .ok_or(invalid(e))?;
                    Ok(NativeSewArc {
                        edge_id: e,
                        vertices: u.vertices(),
                    })
                })
                .collect::<Result<Vec<_>, StepError>>()?;
            faces.push(NativeSewFace {
                id: f.id(),
                region: FreeTrimRegion::new(f.surface().clone(), curves, vec![])?,
                reversed: false,
                arcs,
            });
        }
        let native = sew_closed_native_trim_shell(&faces, 0.001).map_err(|_| invalid(id))?;
        certify_graph_lens(&native, axes).map_err(|_| invalid(id))
    }
}

/// Export one certified native lens or one separately certified Boolean
/// component. AP242 geometry, explicit paired pcurves and product records;
/// current import profile admits degrees 2–3 only. No external CAD claim.
pub fn export_graph_lens(lens: &EmbeddedGraphLens) -> Result<GraphLensStepExport, StepError> {
    let mut w=Writer{text:String::from("ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('Witness X graph lens'),'2;1');\nFILE_NAME('graph-lens.stp','1970-01-01T00:00:00',(''),(''),'Witness X','Witness X','');\nFILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));\nENDSEC;\nDATA;\n#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n#2=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));\n#3=(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT());\n#4=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#3)) REPRESENTATION_CONTEXT('',''));\n#5=(GEOMETRIC_REPRESENTATION_CONTEXT(2) REPRESENTATION_CONTEXT('',''));\n"),next:5};
    let native = lens.shell();
    let mut supports = BTreeMap::new();
    let mut pcurves = BTreeMap::new();
    let mut vertices = BTreeMap::new();
    let mut vertex_points = BTreeMap::new();
    for f in native.faces() {
        let s = f.region.surface();
        if s.axes().0.degree() > 3 || s.axes().1.degree() > 3 {
            return Err(Error::InvalidInput.into());
        }
        let support = w.surface(s);
        supports.insert(f.id, support);
        for (arc, c) in f.arcs.iter().zip(&f.region.loops()[0]) {
            pcurves.insert((f.id, arc.edge_id), w.pcurve(support, c));
            let points = edge_poles(s, c)?;
            for (vertex, p) in arc
                .vertices
                .into_iter()
                .zip([points[0], *points.last().ok_or(Error::InvalidInput)?])
            {
                if let Some(q) = vertex_points.insert(vertex, p) {
                    if q != p {
                        return Err(Error::ConstraintViolation.into());
                    }
                } else {
                    let point = w.point(p);
                    vertices.insert(vertex, w.add(format!("VERTEX_POINT('',#{point})")));
                }
            }
        }
    }
    let mut edges = BTreeMap::new();
    let mut directions = BTreeMap::new();
    for e in native.edges() {
        let u = e.uses[0];
        let f = native
            .faces()
            .iter()
            .find(|f| f.id == u.face_id)
            .ok_or(Error::InvalidInput)?;
        let arc = f.arcs[u.arc_index];
        let points = edge_poles(f.region.surface(), &f.region.loops()[0][u.arc_index])?;
        let degree = points.len() - 1;
        let points = points.into_iter().map(|p| w.point(p)).collect();
        let curve = w.curve(degree, points, [0., 1.]);
        let pcs = refs(e.uses.iter().map(|u| pcurves[&(u.face_id, e.id)]));
        let wrapped = w.add(format!("SURFACE_CURVE('',#{curve},({pcs}),.CURVE_3D.)"));
        let [a, b] = arc.vertices.map(|v| vertices[&v]);
        let edge = w.add(format!("EDGE_CURVE('',#{a},#{b},#{wrapped},.T.)"));
        edges.insert(e.id, edge);
        directions.insert(e.id, arc.vertices);
    }
    let mut faces = BTreeMap::new();
    for f in native.faces() {
        let s = f.region.surface();
        let [u0, u1] = s.axes().0.domain();
        let [v0, v1] = s.axes().1.domain();
        let corners = [[u0, v0], [u1, v0], [u1, v1], [u0, v1]];
        let c = &f.region.loops()[0][0];
        let a = corners
            .iter()
            .position(|p| p == &c.poles()[0])
            .ok_or(Error::InvalidInput)?;
        let b = corners
            .iter()
            .position(|p| p == &c.poles()[1])
            .ok_or(Error::InvalidInput)?;
        let same = ((a + 1) % 4 == b) != f.reversed;
        let mut oriented = Vec::new();
        for arc in &f.arcs {
            let v = if f.reversed {
                [arc.vertices[1], arc.vertices[0]]
            } else {
                arc.vertices
            };
            let forward = v == directions[&arc.edge_id];
            let edge = edges[&arc.edge_id];
            oriented.push(w.add(format!("ORIENTED_EDGE('',*,*,#{edge},{})", sense(forward))));
        }
        if f.reversed {
            oriented.reverse()
        }
        let loop_id = w.add(format!("EDGE_LOOP('',({}))", refs(oriented)));
        let bound = w.add(format!("FACE_OUTER_BOUND('',#{loop_id},.T.)"));
        let support = supports[&f.id];
        faces.insert(
            f.id,
            w.add(format!(
                "ADVANCED_FACE('',(#{bound}),#{support},{})",
                sense(same)
            )),
        );
    }
    let shell_id = w.add(format!(
        "CLOSED_SHELL('',({}))",
        refs(faces.values().copied())
    ));
    let solid_id = w.add(format!(
        "MANIFOLD_SOLID_BREP('Witness X graph lens',#{shell_id})"
    ));
    let shape = w.add(format!(
        "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{solid_id}),#4)"
    ));
    let app = w.add("APPLICATION_CONTEXT('managed model based 3d engineering')".into());
    let pc = w.add(format!("PRODUCT_CONTEXT('',#{app},'mechanical')"));
    let product = w.add(format!(
        "PRODUCT('WX-GRAPH-LENS','Witness X graph lens','',(#{pc}))"
    ));
    let formation = w.add(format!("PRODUCT_DEFINITION_FORMATION('1','',#{product})"));
    let dc = w.add(format!(
        "PRODUCT_DEFINITION_CONTEXT('part definition',#{app},'design')"
    ));
    let pd = w.add(format!(
        "PRODUCT_DEFINITION('design','',#{formation},#{dc})"
    ));
    let pds = w.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{pd})"));
    let link = w.add(format!("SHAPE_DEFINITION_REPRESENTATION(#{pds},#{shape})"));
    w.text.push_str("ENDSEC;\nEND-ISO-10303-21;\n");

    let parsed = StepFile::parse(&w.text)?;
    parsed.validate_dependencies(link)?;
    let round = parsed.graph_lens_solid(solid_id, lens.projection_axes())?;
    if round.volume_bounds_mm3() != lens.volume_bounds_mm3() {
        return Err(Error::ConstraintViolation.into());
    }
    for f in native.faces() {
        let target = round
            .shell()
            .faces()
            .iter()
            .find(|q| q.id == faces[&f.id])
            .ok_or(Error::ConstraintViolation)?;
        if target.region.surface() != f.region.surface() {
            return Err(Error::ConstraintViolation.into());
        }
        for (a, c) in f.arcs.iter().zip(&f.region.loops()[0]) {
            let round_uv = parsed.nurbs_pcurve(pcurves[&(f.id, a.edge_id)], edges[&a.edge_id])?;
            let expected = if a.vertices == directions[&a.edge_id] {
                c.clone()
            } else {
                c.reversed()?
            };
            if round_uv.curve() != &expected || round_uv.position_bound_mm() > 0.001 {
                return Err(Error::ConstraintViolation.into());
            }
        }
    }
    if parsed.length_scale_mm()? != 1. {
        return Err(Error::ConstraintViolation.into());
    }
    Ok(GraphLensStepExport {
        text: w.text,
        solid_id,
        shell_id,
        faces,
        edges,
        vertices,
        pcurves,
    })
}
