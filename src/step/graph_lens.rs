//! Bounded native graph-lens STEP exchange. The canonical parser validates
//! geometry and topology, then a fresh native enclosure proof admits the solid.
use super::{compressed, invalid, name, real, reference, StepError, StepFile, StepShellFace};
use crate::{
    graph_lens::{build_graph_slab, certify_graph_lens, EmbeddedGraphLens, EmbeddedGraphSlab},
    nurbs::Surface,
    sewing::{
        sew_closed_native_trim_shell, NativeSewArc, NativeSewEdge, NativeSewFace, NativeTrimShell,
    },
    trim::{FreeTrimRegion, UvCurve},
    Error, Point,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write,
};

mod annular;
pub use annular::{
    export_graph_ellipse_slab_boolean, AnnularGraphStepExport, AnnularGraphStepImport,
    AnnularSourceStepFace,
};
mod ellipse;
pub use ellipse::{
    export_graph_ellipse_lens, GraphEllipseLensStepExport, GraphEllipseLensStepImport,
};
mod products;
pub use products::{
    export_mapped_graph_products, GraphProductPlacement, MappedGraphProduct,
    MappedGraphProductExport, MappedGraphProductIdentity, MappedGraphProductSpec,
};
mod legacy_curved;
pub use legacy_curved::LegacyCurvedGraphProductBrep;
mod fused;
pub use fused::{
    export_fused_graph_slab, FusedGraphSlabStepExport, FusedGraphSlabStepImport, SlabSourceStepId,
};

mod wedge;
pub use wedge::{
    export_crossing_difference_wedge, export_graph_wedge, CrossingDifferenceWedgeStepExport,
    GraphWedgeStepImport,
};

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
    fn rational_curve(
        &mut self,
        degree: usize,
        points: Vec<u64>,
        knots: [f64; 2],
        weights: &[f64],
    ) -> u64 {
        let ids = refs(points);
        let n = degree + 1;
        let [a, b] = knots.map(real);
        let weights = weights
            .iter()
            .copied()
            .map(real)
            .collect::<Vec<_>>()
            .join(",");
        self.add(format!("(BOUNDED_CURVE() B_SPLINE_CURVE({degree},({ids}),.UNSPECIFIED.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS(({n},{n}),({a},{b}),.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE(({weights})) REPRESENTATION_ITEM(''))"))
    }
    fn pcurve(&mut self, support: u64, uv: &UvCurve) -> u64 {
        let points = uv.poles().iter().map(|&p| self.point(p)).collect();
        let spline = if uv.weights().iter().all(|w| *w == 1.) {
            self.curve(uv.axis().degree(), points, uv.axis().domain())
        } else {
            self.rational_curve(uv.axis().degree(), points, uv.axis().domain(), uv.weights())
        };
        let rep = self.add(format!("DEFINITIONAL_REPRESENTATION('',(#{spline}),#5)"));
        self.add(format!("PCURVE('',#{support},#{rep})"))
    }
}

// Exact identity parameterization of a regular axis-aligned affine
// plane: native U and V are the two actual world coordinate components.
// The generated wedge walls have this form, so their polynomial trim
// control points lift to exact stored XYZ coefficients without fitting.
fn identity_plane(s: &Surface) -> Option<[usize; 2]> {
    if s.axes().0.degree() != 1
        || s.axes().1.degree() != 1
        || s.poles().len() != 4
        || s.weights().iter().any(|w| *w != 1.)
    {
        return None;
    }
    let [u0, u1] = s.axes().0.domain();
    let [v0, v1] = s.axes().1.domain();
    let p = s.poles();
    let u = (0..3).find(|&k| [p[0][k], p[1][k], p[2][k], p[3][k]] == [u0, u1, u0, u1])?;
    let v = (0..3).find(|&k| k != u && [p[0][k], p[1][k], p[2][k], p[3][k]] == [v0, v0, v1, v1])?;
    let fixed = 3 - u - v;
    p.iter().all(|q| q[fixed] == p[0][fixed]).then_some([u, v])
}
/// Exact native loop winding for the admitted graph rectangle or the
/// wedge's planar trim wall (first arc is its lower graph boundary).
fn native_ring_ccw(f: &NativeSewFace) -> Result<bool, StepError> {
    let s = f.region.surface();
    let c = &f.region.loops()[0][0];
    if identity_plane(s).is_some()
        && c.poles()[0][0] != c.poles().last().ok_or(Error::InvalidInput)?[0]
    {
        return Ok(c.poles()[0][0] < c.poles().last().unwrap()[0]);
    }
    let [u0, u1] = s.axes().0.domain();
    let [v0, v1] = s.axes().1.domain();
    let corners = [[u0, v0], [u1, v0], [u1, v1], [u0, v1]];
    let a = corners
        .iter()
        .position(|p| p == &c.poles()[0])
        .ok_or(Error::InvalidInput)?;
    let b = corners
        .iter()
        .position(|p| p == c.poles().last().unwrap())
        .ok_or(Error::InvalidInput)?;
    if (a + 1) % 4 != b && (b + 1) % 4 != a {
        return Err(Error::InvalidInput.into());
    }
    Ok((a + 1) % 4 == b)
}
// Exact polynomial isocurve row/column, or admitted identity-plane
// polynomial trim control points, in original UV traversal.
fn edge_poles(s: &Surface, c: &UvCurve) -> Result<Vec<Point>, StepError> {
    if let Some([u, v]) = identity_plane(s) {
        if c.axis().degree() > 3
            || c.poles().len() != c.axis().degree() + 1
            || c.weights().iter().any(|w| *w != 1.)
        {
            return Err(Error::InvalidInput.into());
        }
        return Ok(c
            .poles()
            .iter()
            .map(|q| {
                let mut p = s.poles()[0];
                p[u] = q[0];
                p[v] = q[1];
                p
            })
            .collect());
    }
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
/// current full-domain polynomial graph-lens profile admits degrees 2–6.
pub fn export_graph_lens(lens: &EmbeddedGraphLens) -> Result<GraphLensStepExport, StepError> {
    let out = write_graph_shell(lens.shell(), "lens")?;
    let parsed = StepFile::parse(&out.text)?;
    let round = parsed.graph_lens_solid(out.solid_id, lens.projection_axes())?;
    if round.volume_bounds_mm3() != lens.volume_bounds_mm3() {
        return Err(Error::ConstraintViolation.into());
    }
    for face in lens.shell().faces() {
        let target = round
            .shell()
            .faces()
            .iter()
            .find(|q| q.id == out.faces[&face.id])
            .ok_or(Error::ConstraintViolation)?;
        if target.region.surface() != face.region.surface() {
            return Err(Error::ConstraintViolation.into());
        }
    }
    Ok(out)
}

/// Native six-face polynomial slab, including the actual four ruled walls.
/// Uses the same AP242 writer and independently validates all imported faces.
pub fn export_graph_slab(slab: &EmbeddedGraphSlab) -> Result<GraphLensStepExport, StepError> {
    let out = write_graph_shell(slab.shell(), "slab")?;
    let parsed = StepFile::parse(&out.text)?;
    let round = parsed.graph_slab_solid(out.solid_id, slab.projection_axes())?;
    if round != *slab {
        return Err(Error::ConstraintViolation.into());
    }
    Ok(out)
}

fn write_graph_shell(
    native: &NativeTrimShell,
    kind: &str,
) -> Result<GraphLensStepExport, StepError> {
    write_graph_shell_profile(native, kind, edge_poles, native_ring_ccw)
}
type EdgePoles = fn(&Surface, &UvCurve) -> Result<Vec<Point>, StepError>;
type RingSense = fn(&NativeSewFace) -> Result<bool, StepError>;
fn write_graph_shell_profile(
    native: &NativeTrimShell,
    kind: &str,
    edge_fn: EdgePoles,
    sense_fn: RingSense,
) -> Result<GraphLensStepExport, StepError> {
    write_graph_parts(native.faces(), native.edges(), kind, edge_fn, sense_fn)
}
fn flat_curve(f: &NativeSewFace, i: usize) -> Result<&UvCurve, StepError> {
    f.region
        .loops()
        .iter()
        .flatten()
        .nth(i)
        .ok_or(Error::InvalidInput.into())
}
fn write_graph_parts(
    native_faces: &[NativeSewFace],
    native_edges: &[NativeSewEdge],
    kind: &str,
    edge_fn: EdgePoles,
    sense_fn: RingSense,
) -> Result<GraphLensStepExport, StepError> {
    let ellipse = kind == "ellipse-lens";
    let annular = kind == "annular-ellipse";
    let is_rational = |edge: u64| ellipse || (annular && (30..=33).contains(&edge));
    let kind_upper = kind.to_ascii_uppercase();
    let mut w=Writer{text:format!("ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('Witness X graph {kind}'),'2;1');\nFILE_NAME('graph-{kind}.stp','1970-01-01T00:00:00',(''),(''),'Witness X','Witness X','');\nFILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));\nENDSEC;\nDATA;\n#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n#2=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));\n#3=(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT());\n#4=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#6)) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#3)) REPRESENTATION_CONTEXT('',''));\n#5=PARAMETRIC_REPRESENTATION_CONTEXT('','');\n#6=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.00000001),#1,'distance_accuracy_value','');\n"),next:6};

    let mut supports = BTreeMap::new();
    let mut pcurves = BTreeMap::new();
    let mut vertices = BTreeMap::new();
    let mut vertex_points = BTreeMap::new();
    for f in native_faces {
        let s = f.region.surface();
        if s.axes().0.degree() > 6 || s.axes().1.degree() > 6 {
            return Err(Error::InvalidInput.into());
        }
        let support = w.surface(s);
        supports.insert(f.id, support);
        if (!annular && f.region.loops().len() != 1)
            || f.region.loops().iter().map(Vec::len).sum::<usize>() != f.arcs.len()
        {
            return Err(Error::InvalidInput.into());
        }
        for (arc, c) in f.arcs.iter().zip(f.region.loops().iter().flatten()) {
            if c.axis().degree() > 3
                || c.poles().len() != c.axis().degree() + 1
                || (!is_rational(arc.edge_id) && c.weights().iter().any(|w| *w != 1.))
            {
                return Err(Error::InvalidInput.into());
            }
            pcurves.insert((f.id, arc.edge_id), w.pcurve(support, c));
            if (ellipse && f.id != 1) || (annular && is_rational(arc.edge_id) && f.id != 7) {
                continue;
            }
            let points = if is_rational(arc.edge_id) {
                ellipse::edge_curve(s, c)?.poles().to_vec()
            } else {
                edge_fn(s, c)?
            };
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
    for e in native_edges {
        let u = if is_rational(e.id) {
            let canonical = if ellipse { 1 } else { 7 };
            *e.uses
                .iter()
                .find(|u| u.face_id == canonical)
                .ok_or(Error::InvalidInput)?
        } else {
            e.uses[0]
        };
        let f = native_faces
            .iter()
            .find(|f| f.id == u.face_id)
            .ok_or(Error::InvalidInput)?;
        let arc = f.arcs[u.arc_index];
        let c = flat_curve(f, u.arc_index)?;
        let curve = if is_rational(e.id) {
            let curve = ellipse::edge_curve(f.region.surface(), c)?;
            let points = curve.poles().iter().map(|&p| w.point(p)).collect();
            w.rational_curve(
                curve.axis().degree(),
                points,
                curve.axis().domain(),
                curve.weights(),
            )
        } else {
            let points = edge_fn(f.region.surface(), c)?;
            let degree = points.len() - 1;
            let points = points.into_iter().map(|p| w.point(p)).collect();
            w.curve(degree, points, [0., 1.])
        };
        let pcs = refs(e.uses.iter().map(|u| pcurves[&(u.face_id, e.id)]));
        let wrapped = w.add(format!("SURFACE_CURVE('',#{curve},({pcs}),.CURVE_3D.)"));
        let [a, b] = arc.vertices.map(|v| vertices[&v]);
        let edge = w.add(format!("EDGE_CURVE('',#{a},#{b},#{wrapped},.T.)"));
        edges.insert(e.id, edge);
        directions.insert(e.id, arc.vertices);
    }
    let mut faces = BTreeMap::new();
    for f in native_faces {
        let same = (if ellipse || (annular && f.id == 7) {
            ellipse::ring_ccw(f)?
        } else {
            sense_fn(f)?
        }) != f.reversed;
        let mut bounds = Vec::new();
        let mut offset = 0;
        for (ring, curves) in f.region.loops().iter().enumerate() {
            let mut oriented = Vec::new();
            for arc in &f.arcs[offset..offset + curves.len()] {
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
            let kind = if ring == 0 {
                "FACE_OUTER_BOUND"
            } else {
                "FACE_BOUND"
            };
            bounds.push(w.add(format!("{kind}('',#{loop_id},.T.)")));
            offset += curves.len();
        }
        let support = supports[&f.id];
        faces.insert(
            f.id,
            w.add(format!(
                "ADVANCED_FACE('',({}),#{support},{})",
                refs(bounds),
                sense(same)
            )),
        );
    }
    let shell_id = w.add(format!(
        "CLOSED_SHELL('',({}))",
        refs(faces.values().copied())
    ));
    let solid_id = w.add(format!(
        "MANIFOLD_SOLID_BREP('Witness X graph {kind}',#{shell_id})"
    ));
    let shape = w.add(format!(
        "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{solid_id}),#4)"
    ));
    let app = w.add("APPLICATION_CONTEXT('managed model based 3d engineering')".into());
    let pc = w.add(format!("PRODUCT_CONTEXT('',#{app},'mechanical')"));
    let product = w.add(format!(
        "PRODUCT('WX-GRAPH-{kind_upper}','Witness X graph {kind}','',(#{pc}))"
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
    for f in native_faces {
        let target = parsed.nurbs_face(faces[&f.id])?;
        if target.surface() != f.region.surface() {
            return Err(Error::ConstraintViolation.into());
        }
        for (a, c) in f.arcs.iter().zip(f.region.loops().iter().flatten()) {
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
    if parsed.length_scale_mm()? != 1. || parsed.uncertainty_mm()? != Some(1e-8) {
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

// Exact normalized single-span polynomial equivalence under a signed
// permutation of the parameter axes. Returns parity of the UV map.
fn equivalent(a: &Surface, b: &Surface) -> Option<bool> {
    let shape = |s: &Surface| [s.axes().0.pole_count(), s.axes().1.pole_count()];
    let [an, am] = shape(a);
    let [bn, bm] = shape(b);
    if [a, b].iter().any(|s| {
        s.axes().0.degree() + 1 != s.axes().0.pole_count()
            || s.axes().1.degree() + 1 != s.axes().1.pole_count()
            || s.weights().iter().any(|w| *w != s.weights()[0])
    }) {
        return None;
    }
    for swap in [false, true] {
        if if swap {
            [an, am] != [bm, bn]
        } else {
            [an, am] != [bn, bm]
        } {
            continue;
        }
        for ru in [false, true] {
            for rv in [false, true] {
                if (0..am).all(|j| {
                    (0..an).all(|i| {
                        let i2 = if ru { an - 1 - i } else { i };
                        let j2 = if rv { am - 1 - j } else { j };
                        let (x, y) = if swap { (j2, i2) } else { (i2, j2) };
                        a.poles()[j * an + i] == b.poles()[y * bn + x]
                    })
                }) {
                    return Some(swap ^ ru ^ rv);
                }
            }
        }
    }
    None
}
fn full_rectangle(f: &super::NurbsStepFace) -> bool {
    let s = f.surface();
    let [u0, u1] = s.axes().0.domain();
    let [v0, v1] = s.axes().1.domain();
    let corners = [[u0, v0], [u1, v0], [u1, v1], [u0, v1]];
    let curves = f.domain().outer().curves();
    f.domain().holes().is_empty()
        && curves.len() == 4
        && curves.iter().all(|c| {
            let [a, b] = c.poles() else {
                return false;
            };
            c.axis().degree() == 1
                && c.weights()[0] == c.weights()[1]
                && corners.contains(a)
                && corners.contains(b)
                && ((a[0] == b[0]) != (a[1] == b[1]))
        })
}

impl StepFile {
    /// Validate the original closed STEP shell, then independently prove
    /// the slab and match every original face, orientation and adjacency.
    /// Bounded polynomial full rectangles only, with exact shared graph
    /// projection; not general STEP solids or trimmed wall approximations.
    pub fn graph_slab_solid(
        &self,
        id: u64,
        axes: [usize; 3],
    ) -> Result<EmbeddedGraphSlab, StepError> {
        self.validate_dependencies(id)?;
        let a = self.entity(id)?.simple("MANIFOLD_SOLID_BREP", 2)?;
        name(&a[0], id)?;
        let shell = self.topological_shell(reference(&a[1], id)?)?;
        if !shell.is_closed()
            || shell.faces().len() != 6
            || shell.edges().len() != 12
            || shell.vertices().len() != 8
            || shell.genus() != 0
        {
            return Err(invalid(id));
        }
        let fs = shell
            .faces()
            .iter()
            .map(|f| match f {
                StepShellFace::Nurbs(f) if full_rectangle(f) => Ok(f),
                _ => Err(invalid(id)),
            })
            .collect::<Result<Vec<_>, _>>()?;
        let graph = fs
            .iter()
            .filter(|f| f.surface().axes().0.degree() >= 2 && f.surface().axes().1.degree() >= 2)
            .collect::<Vec<_>>();
        let [a, b] = graph.as_slice() else {
            return Err(invalid(id));
        };
        let slab = build_graph_slab(a.surface(), b.surface(), axes, 0.001)
            .or_else(|_| build_graph_slab(b.surface(), a.surface(), axes, 0.001))
            .map_err(|_| invalid(id))?;
        let mut fmap = BTreeMap::new();
        for source in slab.shell().faces() {
            let matches = fs
                .iter()
                .filter_map(|f| {
                    equivalent(source.region.surface(), f.surface()).map(|reversed| (f, reversed))
                })
                .collect::<Vec<_>>();
            let [(f, rev)] = matches.as_slice() else {
                return Err(invalid(id));
            };
            if f.same_sense() == (source.reversed ^ rev) || fmap.insert(f.id(), source.id).is_some()
            {
                return Err(invalid(id));
            }
        }
        // Each native edge has a unique unordered face pair. Verify that
        // the same STEP adjacency carries the same exact corner points.
        let mut seen = BTreeSet::new();
        for edge in shell.edges() {
            let [a, b] = edge.uses() else {
                return Err(invalid(id));
            };
            let pair = [fmap[&a.face_id()], fmap[&b.face_id()]];
            let found = slab
                .shell()
                .edges()
                .iter()
                .find(|e| e.uses.iter().all(|u| pair.contains(&u.face_id)))
                .ok_or(invalid(edge.id()))?;
            if !seen.insert(found.id) {
                return Err(invalid(edge.id()));
            }
            let u = found.uses[0];
            let face = slab
                .shell()
                .faces()
                .iter()
                .find(|f| f.id == u.face_id)
                .ok_or(invalid(edge.id()))?;
            let p = edge_poles(face.region.surface(), &face.region.loops()[0][u.arc_index])?;
            let v = a.vertices().map(|v| shell.vertex(v).map(|v| v.point()));
            let endpoints = [Some(p[0]), p.last().copied()];
            if v != endpoints && v != [endpoints[1], endpoints[0]] {
                return Err(invalid(edge.id()));
            }
            if edge.position_bound_mm().is_none_or(|b| b > 0.001) {
                return Err(invalid(edge.id()));
            }
        }
        Ok(slab)
    }
}

#[cfg(test)]
mod slab_reparameterization {
    use super::*;
    use crate::nurbs::Axis;
    #[test]
    fn wall_reverse_preserves_world_geometry_and_outward_orientation() {
        let a = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        let make = |upper| {
            let p = (0..3)
                .flat_map(|j| {
                    (0..3).map(move |i| {
                        [
                            i as f64 / 2.,
                            j as f64 / 2.,
                            if upper {
                                1. + if i == 1 && j == 1 { 1. } else { 0. }
                            } else {
                                0.
                            },
                        ]
                    })
                })
                .collect();
            Surface::new(a.clone(), a.clone(), p, vec![1.; 9]).unwrap()
        };
        let slab = build_graph_slab(&make(false), &make(true), [0, 1, 2], 0.001).unwrap();
        let mut faces = slab.shell().faces().to_vec();
        let wall = &mut faces[2];
        let s = wall.region.surface();
        let n = s.axes().0.pole_count();
        let p = s
            .poles()
            .chunks(n)
            .flat_map(|r| r.iter().rev().copied())
            .collect();
        let reversed = Surface::new(
            s.axes().0.clone(),
            s.axes().1.clone(),
            p,
            s.weights().to_vec(),
        )
        .unwrap();
        let curves = wall.region.loops()[0]
            .iter()
            .map(|c| {
                UvCurve::new(
                    c.axis().clone(),
                    c.poles().iter().map(|p| [1. - p[0], p[1]]).collect(),
                    c.weights().to_vec(),
                )
                .unwrap()
            })
            .collect();
        wall.region = FreeTrimRegion::new(reversed, curves, vec![]).unwrap();
        let shell = sew_closed_native_trim_shell(&faces, 0.001).unwrap();
        let out = write_graph_shell(&shell, "slab").unwrap();
        let parsed = StepFile::parse(&out.text).unwrap();
        assert_eq!(
            parsed.graph_slab_solid(out.solid_id, [0, 1, 2]).unwrap(),
            slab
        );
    }
}

mod edited_shell;
pub use edited_shell::{
    export_edited_shell, export_edited_shell_with_tolerance, export_edited_solid,
    EditedShellStepExport,
};
mod edited_voids;
pub use edited_voids::{
    export_edited_solid_with_voids, export_edited_solid_with_voids_with_tolerance,
    EditedSolidWithVoidsExport, EditedVoidBoundaryMap, EditedVoidStepError,
};
mod clipped;
pub use clipped::{
    export_variable_clipped_offset, VariableClippedStepExport, VariableClippedStepImport,
    VariableClippedStepProvenance,
};

mod torus;
pub(super) use torus::torus_patch_admitted;
pub use torus::{export_rational_torus, RationalTorusStepImport};

mod edited_products;
pub use edited_products::{
    export_edited_products, EditedProduct, EditedProductIdentity, EditedProductSpec,
    EditedProductsExport,
};

mod edited_assembly;
pub use edited_assembly::{
    export_edited_assembly, AssemblyOccurrence, AssemblyOccurrenceSpec, AssemblyPlacement,
    EditedAssembly,
};
pub use edited_assembly::{
    export_nested_edited_assembly, export_rigid_nested_edited_assembly, AssemblyDefinition,
    AssemblyDefinitionSpec, AssemblyTarget, NestedEditedAssembly, NestedOccurrence,
    NestedOccurrenceSpec, RigidAssemblyPlacement, WorldInstance,
};
