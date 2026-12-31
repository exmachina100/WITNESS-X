//! Source-preserving AP242 exchange for a bounded edited native closed shell.
//! The geometry is the actual original NURBS and native UV trim arcs; the
//! shared 3D edge is a certified piecewise cubic representation, not a mesh.
use super::{refs, sense, Writer};
use crate::{
    brep_boolean::NativeBooleanSourceFace,
    intersection::validate_paired_pcurves,
    nurbs::{Axis, IsoCurve, Surface},
    sewing::{sew_closed_native_region_shell, NativeHoledTrimShell, NativeSewArc, NativeSewFace},
    shell_boolean::{measure_shell, NativeSolid},
    step::{compressed, invalid, list, real, reference, Schema, StepError, StepFile, Value},
    trim::{FreeTrimRegion, UvCurve},
    Error, Point,
};
use std::collections::BTreeMap;

const EDGE_MM: f64 = 1e-6;
/// Preserve the original STEP surface-deviation target for explicit
/// 3D edge approximation and sewing, not a blanket tolerance increase.
const MAX_EDGE_MM: f64 = 0.001;
fn edge_tolerance(value: f64) -> Result<f64, StepError> {
    if value.is_finite() && value > 0. && value <= MAX_EDGE_MM {
        Ok(value)
    } else {
        Err(Error::InvalidInput.into())
    }
}
const MAX_PARTS: usize = 32;

#[derive(Clone, Debug)]
pub struct EditedShellStepExport {
    pub text: String,
    pub solid_id: u64,
    pub faces: BTreeMap<u64, u64>,
    pub edges: BTreeMap<u64, u64>,
    pub vertices: BTreeMap<u64, u64>,
    pub pcurves: BTreeMap<(u64, u64), u64>,
    /// STEP face id to original Boolean operand and face identity.
    pub source_faces: BTreeMap<u64, NativeBooleanSourceFace>,
    pub max_edge_bound_mm: f64,
}
fn fail() -> StepError {
    Error::ConstraintViolation.into()
}
fn point_gap(a: Point, b: Point) -> f64 {
    crate::distance(a, b)
}
fn axis(p: usize, a: f64, b: f64) -> Result<Axis, StepError> {
    Ok(Axis::new(p, [vec![a; p + 1], vec![b; p + 1]].concat())?)
}
fn split(c: &UvCurve, n: usize) -> Result<Vec<UvCurve>, StepError> {
    if n == 1 {
        return Ok(vec![c.clone()]);
    }
    let [a, b] = c.axis().domain();
    let (l, r) = c.split_bezier(a + (b - a) * 0.5)?;
    let mut x = split(&l, n / 2)?;
    x.extend(split(&r, n / 2)?);
    Ok(x)
}
fn certify(s: &Surface, c: &UvCurve, p: &[Point], edge_mm: f64) -> Result<f64, StepError> {
    let q = Surface::new(
        axis(3, 0., 1.)?,
        axis(1, 0., 1.)?,
        [p, p].concat(),
        vec![1.; 8],
    )?;
    let uv = UvCurve::new(axis(1, 0., 1.)?, vec![[0., 0.], [1., 0.]], vec![1.; 2])?;
    Ok(validate_paired_pcurves(s, &q, c, &uv, edge_mm)
        .map_err(|_| fail())?
        .lift_gap_bound_mm)
}
fn edge_curve(
    a: &Surface,
    ca: &UvCurve,
    b: &Surface,
    cb: &UvCurve,
    ends: [Point; 2],
    edge_mm: f64,
) -> Result<(IsoCurve, f64), StepError> {
    for n in [1, 2, 4, 8, 16, MAX_PARTS] {
        let aa = split(ca, n)?;
        let bb = split(cb, n)?;
        let mut poles = vec![];
        let mut bound = 0_f64;
        let mut good = true;
        for i in 0..n {
            let c = &aa[i];
            let [l, r] = c.axis().domain();
            let j = c.lifted_jet(a, l)?;
            let k = c.lifted_jet(a, r)?;
            let p = if i == 0 { ends[0] } else { j[0] };
            let q = if i + 1 == n { ends[1] } else { k[0] };
            let h = (r - l) / 3.;
            let c1 = std::array::from_fn(|d| p[d] + h * j[1][d]);
            let c2 = std::array::from_fn(|d| q[d] - h * k[1][d]);
            let p4 = [p, c1, c2, q];
            for (s, c) in [(a, &aa[i]), (b, &bb[i])] {
                match certify(s, c, &p4, edge_mm) {
                    Ok(e) => bound = bound.max(e),
                    Err(_) => {
                        good = false;
                        break;
                    }
                }
            }
            if !good {
                break;
            }
            if i == 0 {
                poles.push(p);
            }
            poles.extend([c1, c2, q]);
        }
        if good {
            let mut knots = vec![0.; 4];
            for i in 1..n {
                knots.extend([i as f64 / n as f64; 3]);
            }
            knots.extend([1.; 4]);
            let len = poles.len();
            return Ok((
                IsoCurve::new(Axis::new(3, knots)?, poles, vec![1.; len])?,
                bound,
            ));
        }
    }
    Err(fail())
}
// Exact new route only for a complete quadratic rational iso edge of
// a single-cell 2×1 support against a single-cell rational 2×2 support.
// The existing polynomial cubic path remains preferred and unchanged.
fn single_bezier(a: &Axis) -> bool {
    a.pole_count() == a.degree() + 1
}
fn rational_biquadratic(s: &Surface) -> bool {
    let (u, v) = s.axes();
    u.degree() == 2
        && v.degree() == 2
        && single_bezier(u)
        && single_bezier(v)
        && s.weights().iter().any(|w| *w != 1.)
}
fn exact_quadratic_iso(s: &Surface, uv: &UvCurve) -> Option<IsoCurve> {
    let (u, v) = s.axes();
    if !single_bezier(u)
        || !single_bezier(v)
        || uv.axis().degree() != 1
        || uv.poles().len() != 2
        || uv.weights() != [1., 1.]
    {
        return None;
    }
    let axes = [u, v];
    let p = uv.poles();
    for k in 0..2 {
        let varying = axes[k];
        let fixed = axes[1 - k];
        if varying.degree() != 2 || fixed.degree() != 1 || p[0][1 - k] != p[1][1 - k] {
            continue;
        }
        let d = varying.domain();
        let q = fixed.domain();
        let reverse = if [p[0][k], p[1][k]] == d {
            false
        } else if [p[1][k], p[0][k]] == d {
            true
        } else {
            continue;
        };
        let side = if p[0][1 - k] == q[0] {
            0
        } else if p[0][1 - k] == q[1] {
            1
        } else {
            continue;
        };
        let mut indices: Vec<_> = (0..3)
            .map(|i| if k == 0 { 3 * side + i } else { 2 * i + side })
            .collect();
        if reverse {
            indices.reverse();
        }
        let poles = indices.iter().map(|&i| s.poles()[i]).collect();
        let weights: Vec<_> = indices.iter().map(|&i| s.weights()[i]).collect();
        if weights.iter().all(|w| *w == weights[0]) {
            continue;
        }
        return IsoCurve::new(axis(2, 0., 1.).ok()?, poles, weights).ok();
    }
    None
}
fn exact_rational_profile(c: &IsoCurve) -> bool {
    c.axis().degree() == 2
        && c.axis().knots() == [0., 0., 0., 1., 1., 1.]
        && c.poles().len() == 3
        && c.weights().iter().any(|w| *w != 1.)
}
fn certify_rational_iso(
    s: &Surface,
    uv: &UvCurve,
    c: &IsoCurve,
    edge_mm: f64,
) -> Result<f64, StepError> {
    if !exact_rational_profile(c) {
        return Err(fail());
    }
    let q = Surface::new(
        c.axis().clone(),
        axis(1, 0., 1.)?,
        [c.poles(), c.poles()].concat(),
        [c.weights(), c.weights()].concat(),
    )?;
    let line = UvCurve::new(axis(1, 0., 1.)?, vec![[0., 0.], [1., 0.]], vec![1.; 2])?;
    // The old positive Bernstein whole-lift proof is preferred; its
    // low-degree interval alternative encloses all original operations.
    Ok(
        crate::intersection::certify_low_degree_interval_pair(s, &q, uv, &line, edge_mm)
            .ok_or_else(fail)?
            .lift_gap_bound_mm,
    )
}
fn exact_rational_edge(
    a: &Surface,
    ca: &UvCurve,
    b: &Surface,
    cb: &UvCurve,
    ends: [Point; 2],
    edge_mm: f64,
) -> Result<(IsoCurve, f64), StepError> {
    let c = if rational_biquadratic(b) {
        exact_quadratic_iso(a, ca)
    } else if rational_biquadratic(a) {
        exact_quadratic_iso(b, cb)
    } else {
        None
    }
    .ok_or_else(fail)?;
    if point_gap(c.poles()[0], ends[0]) > edge_mm || point_gap(c.poles()[2], ends[1]) > edge_mm {
        return Err(fail());
    }
    let bound =
        certify_rational_iso(a, ca, &c, edge_mm)?.max(certify_rational_iso(b, cb, &c, edge_mm)?);
    Ok((c, bound))
}
fn write_surface(w: &mut Writer, s: &Surface) -> u64 {
    let (u, v) = s.axes();
    let nu = u.pole_count();
    let nv = v.pole_count();
    let ids = s.poles().iter().map(|&p| w.point(p)).collect::<Vec<_>>();
    let rows = (0..nu)
        .map(|i| format!("({})", refs((0..nv).map(|j| ids[j * nu + i]))))
        .collect::<Vec<_>>()
        .join(",");
    let weights = (0..nu)
        .map(|i| {
            format!(
                "({})",
                (0..nv)
                    .map(|j| real(s.weights()[j * nu + i]))
                    .collect::<Vec<_>>()
                    .join(",")
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    let (um, uk) = compressed(u);
    let (vm, vk) = compressed(v);
    w.add(format!("(BOUNDED_SURFACE() B_SPLINE_SURFACE({},{},({rows}),.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS({um},{vm},{uk},{vk},.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(({weights})) REPRESENTATION_ITEM('') SURFACE())",u.degree(),v.degree()))
}
fn write_curve(w: &mut Writer, c: &IsoCurve) -> u64 {
    let ids = c.poles().iter().map(|&p| w.point(p)).collect::<Vec<_>>();
    let (m, k) = compressed(c.axis());
    if exact_rational_profile(c) {
        let weights = c
            .weights()
            .iter()
            .map(|&w| real(w))
            .collect::<Vec<_>>()
            .join(",");
        return w.add(format!("(BOUNDED_CURVE() B_SPLINE_CURVE(2,({}),.UNSPECIFIED.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS({m},{k},.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE(({weights})) REPRESENTATION_ITEM(''))",refs(ids)));
    }
    w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,{m},{k},.UNSPECIFIED.)",
        refs(ids)
    ))
}
fn flat(f: &NativeSewFace, i: usize) -> Result<&UvCurve, StepError> {
    f.region.loops().iter().flatten().nth(i).ok_or_else(fail)
}
/// Export one outward-oriented connected native Boolean solid. Multiple
/// shells (including cavities), singular and uncertifiable 3D edges refuse.
pub fn export_edited_solid(s: &NativeSolid) -> Result<EditedShellStepExport, StepError> {
    let [shell] = s.shells() else {
        return Err(fail());
    };
    let mut out = export_edited_shell(shell)?;
    for (&native, &step) in &out.faces {
        out.source_faces
            .insert(step, s.face_source(0, native).ok_or_else(fail)?);
    }
    Ok(out)
}
pub fn export_edited_shell(
    shell: &NativeHoledTrimShell,
) -> Result<EditedShellStepExport, StepError> {
    export_edited_shell_with_tolerance(shell, EDGE_MM)
}

/// Export actual original native support and trim geometry; certify the
/// constructed shared 3D edge and the read-back within the explicit
/// caller-provided mm tolerance (0 < tolerance <= 0.001). The old API
/// continues to require 1e-6 mm. Invalid/unattainable budgets refuse.
pub fn export_edited_shell_with_tolerance(
    shell: &NativeHoledTrimShell,
    edge_mm: f64,
) -> Result<EditedShellStepExport, StepError> {
    let edge_mm = edge_tolerance(edge_mm)?;
    if measure_shell(shell).map_err(|_| fail())?.volume_mm3 <= 0. {
        return Err(fail());
    }
    let native = shell.faces();
    let mut w=Writer{text:"ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('Witness X edited native shell'),'2;1');\nFILE_NAME('edited.stp','1970-01-01T00:00:00',(''),(''),'Witness X','Witness X','');\nFILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));\nENDSEC;\nDATA;\n#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n#2=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));\n#3=(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT());\n#4=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#6)) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#3)) REPRESENTATION_CONTEXT('',''));\n#5=PARAMETRIC_REPRESENTATION_CONTEXT('','');\n#6=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.000001),#1,'distance_accuracy_value','');\n".into(),next:6};
    if edge_mm != EDGE_MM {
        w.text = w.text.replace(
            "LENGTH_MEASURE(0.000001)",
            &format!("LENGTH_MEASURE({})", real(edge_mm)),
        );
    }
    let mut supports = BTreeMap::new();
    let mut pcs = BTreeMap::new();
    let mut vp = BTreeMap::new();
    for f in native {
        let s = f.region.surface();
        let sid = write_surface(&mut w, s);
        supports.insert(f.id, sid);
        for (a, c) in f.arcs.iter().zip(f.region.loops().iter().flatten()) {
            if c.poles().len() != c.axis().degree() + 1
                || pcs.insert((f.id, a.edge_id), w.pcurve(sid, c)).is_some()
            {
                return Err(fail());
            }
            for (v, p) in a
                .vertices
                .into_iter()
                .zip([c.poles()[0], *c.poles().last().ok_or_else(fail)?])
            {
                let q = s.jet_ordered(p[0], p[1], 0)?[0][0];
                match vp.get(&v) {
                    Some(p) if point_gap(*p, q) > edge_mm => return Err(fail()),
                    Some(_) => {}
                    None => {
                        vp.insert(v, q);
                    }
                }
            }
        }
    }
    let vertices = vp
        .iter()
        .map(|(&v, &p)| {
            let p = w.point(p);
            (v, w.add(format!("VERTEX_POINT('',#{p})")))
        })
        .collect::<BTreeMap<_, _>>();
    let mut edges = BTreeMap::new();
    let mut max: f64 = 0.;
    for e in shell.edges() {
        let [u, v] = e.uses;
        let a = native.iter().find(|f| f.id == u.face_id).ok_or_else(fail)?;
        let b = native.iter().find(|f| f.id == v.face_id).ok_or_else(fail)?;
        let arc = a.arcs[u.arc_index];
        let other = b.arcs[v.arc_index];
        let ca = flat(a, u.arc_index)?;
        let cb = flat(b, v.arc_index)?;
        let cb = if arc.vertices == other.vertices {
            cb.clone()
        } else {
            cb.reversed_bezier()?
        };
        let ends = arc.vertices.map(|x| vp[&x]);
        let sa = a.region.surface();
        let sb = b.region.surface();
        let (c, bound) = match edge_curve(sa, ca, sb, &cb, ends, edge_mm) {
            Err(StepError::Geometry(Error::ConstraintViolation)) => {
                exact_rational_edge(sa, ca, sb, &cb, ends, edge_mm)?
            }
            result => result?,
        };
        max = max.max(bound);
        let cid = write_curve(&mut w, &c);
        let sc = w.add(format!(
            "SURFACE_CURVE('',#{cid},(#{},#{}),.CURVE_3D.)",
            pcs[&(a.id, e.id)],
            pcs[&(b.id, e.id)]
        ));
        let [x, y] = arc.vertices.map(|id| vertices[&id]);
        let eid = w.add(format!("EDGE_CURVE('',#{x},#{y},#{sc},.T.)"));
        edges.insert(e.id, (eid, arc.vertices));
    }
    let mut faces = BTreeMap::new();
    for f in native {
        let same = (f.region.ring_areas()?[0] > 0.) != f.reversed;
        let mut bounds = vec![];
        let mut offset = 0;
        for (i, r) in f.region.loops().iter().enumerate() {
            let mut oe = vec![];
            for a in &f.arcs[offset..offset + r.len()] {
                let (e, d) = edges[&a.edge_id];
                let mut v = a.vertices;
                if f.reversed {
                    v.reverse();
                }
                oe.push(w.add(format!("ORIENTED_EDGE('',*,*,#{e},{})", sense(v == d))));
            }
            if f.reversed {
                oe.reverse();
            }
            let l = w.add(format!("EDGE_LOOP('',({}))", refs(oe)));
            let k = if i == 0 {
                "FACE_OUTER_BOUND"
            } else {
                "FACE_BOUND"
            };
            bounds.push(w.add(format!("{k}('',#{l},.T.)")));
            offset += r.len();
        }
        faces.insert(
            f.id,
            w.add(format!(
                "ADVANCED_FACE('',({}),#{},{})",
                refs(bounds),
                supports[&f.id],
                sense(same)
            )),
        );
    }
    let sh = w.add(format!(
        "CLOSED_SHELL('',({}))",
        refs(faces.values().copied())
    ));
    let solid_id = w.add(format!(
        "MANIFOLD_SOLID_BREP('Witness X edited solid',#{sh})"
    ));
    let rep = w.add(format!(
        "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{solid_id}),#4)"
    ));
    let ac = w.add("APPLICATION_CONTEXT('managed model based 3d engineering')".into());
    let pc = w.add(format!("PRODUCT_CONTEXT('',#{ac},'mechanical')"));
    let pr = w.add(format!(
        "PRODUCT('WX-EDITED','Witness X edited solid','',(#{pc}))"
    ));
    let pf = w.add(format!("PRODUCT_DEFINITION_FORMATION('1','',#{pr})"));
    let dc = w.add(format!(
        "PRODUCT_DEFINITION_CONTEXT('part definition',#{ac},'design')"
    ));
    let pd = w.add(format!("PRODUCT_DEFINITION('design','',#{pf},#{dc})"));
    let pds = w.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{pd})"));
    w.add(format!("SHAPE_DEFINITION_REPRESENTATION(#{pds},#{rep})"));
    w.text.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    let read = StepFile::parse(&w.text)?.edited_native_shell_with_tolerance(solid_id, edge_mm)?;
    if (
        read.genus(),
        read.vertex_count(),
        read.edges().len(),
        read.faces().len(),
    ) != (
        shell.genus(),
        shell.vertex_count(),
        shell.edges().len(),
        native.len(),
    ) {
        return Err(fail());
    }
    for f in native {
        let got = read
            .faces()
            .iter()
            .find(|x| x.id == faces[&f.id])
            .ok_or_else(fail)?;
        if got.region.surface() != f.region.surface() {
            return Err(fail());
        }
        let mut offset = 0;
        for (old, new) in f.region.loops().iter().zip(got.region.loops()) {
            if old.len() != new.len() {
                return Err(fail());
            }
            for (i, c) in old.iter().enumerate() {
                let j = if f.reversed { old.len() - 1 - i } else { i };
                let expected = if f.reversed {
                    c.reversed_bezier()?
                } else {
                    c.clone()
                };
                if new[j] != expected {
                    return Err(fail());
                }
                let a = f.arcs[offset + i];
                let b = got.arcs[offset + j];
                let mut v = a.vertices.map(|id| vertices[&id]);
                if f.reversed {
                    v.reverse();
                }
                if b.edge_id != edges[&a.edge_id].0 || b.vertices != v {
                    return Err(fail());
                }
            }
            offset += old.len();
        }
        if got.region.loops().len() != f.region.loops().len() {
            return Err(fail());
        }
    }
    Ok(EditedShellStepExport {
        text: w.text,
        solid_id,
        faces,
        edges: edges
            .into_iter()
            .map(|(native, (step, _))| (native, step))
            .collect(),
        vertices,
        pcurves: pcs,
        source_faces: BTreeMap::new(),
        max_edge_bound_mm: max,
    })
}
fn flag(v: &Value) -> Result<bool, StepError> {
    match v {
        Value::Enum(x) if x == "T" => Ok(true),
        Value::Enum(x) if x == "F" => Ok(false),
        _ => Err(fail()),
    }
}
impl StepFile {
    /// Read the bounded writer profile from STEP records, re-evaluate all
    /// referenced original pcurve/3D curve lifts and independently resew.
    pub fn edited_native_shell(&self, id: u64) -> Result<NativeHoledTrimShell, StepError> {
        self.edited_native_shell_with_tolerance(id, EDGE_MM)
    }

    /// Re-certify original pcurves and independently sew using an
    /// explicit caller budget in mm (0 < tolerance <= 0.001). Never
    /// silently adopt a looser tolerance from the STEP header.
    pub fn edited_native_shell_with_tolerance(
        &self,
        id: u64,
        edge_mm: f64,
    ) -> Result<NativeHoledTrimShell, StepError> {
        let edge_mm = edge_tolerance(edge_mm)?;
        if self.schema() != Schema::Ap242 || self.length_scale_mm()? != 1. {
            return Err(fail());
        }
        self.validate_dependencies(id)?;
        let solid = self.entity(id)?.simple("MANIFOLD_SOLID_BREP", 2)?;
        let sh = reference(&solid[1], id)?;
        let shell = self.entity(sh)?.simple("CLOSED_SHELL", 2)?;
        let mut faces = vec![];
        // Each new rational edge must independently have one exact
        // extracted iso source and the original adjacent biquadratic support.
        // The normal shell incidence check still requires two distinct uses.
        let mut rational_uses: BTreeMap<u64, (usize, usize, usize)> = BTreeMap::new();
        for fr in list(&shell[1], sh)? {
            let fid = reference(fr, sh)?;
            let f = self.entity(fid)?.simple("ADVANCED_FACE", 4)?;
            let sid = reference(&f[2], fid)?;
            let s = self.surface(sid)?;
            let sense = flag(&f[3])?;
            let mut rings = vec![];
            let mut arcs = vec![];
            for (i, br) in list(&f[1], fid)?.iter().enumerate() {
                let bid = reference(br, fid)?;
                let bound = self.entity(bid)?.simple(
                    if i == 0 {
                        "FACE_OUTER_BOUND"
                    } else {
                        "FACE_BOUND"
                    },
                    3,
                )?;
                if !flag(&bound[2])? {
                    return Err(fail());
                }
                let lid = reference(&bound[1], bid)?;
                let l = self.entity(lid)?.simple("EDGE_LOOP", 2)?;
                let mut ring = vec![];
                for er in list(&l[1], lid)? {
                    let oid = reference(er, lid)?;
                    let o = self.entity(oid)?.simple("ORIENTED_EDGE", 5)?;
                    if o[1] != Value::Derived || o[2] != Value::Derived {
                        return Err(fail());
                    }
                    let eid = reference(&o[3], oid)?;
                    let e = self.entity(eid)?.simple("EDGE_CURVE", 5)?;
                    if !flag(&e[4])? {
                        return Err(fail());
                    }
                    let verts = [reference(&e[1], eid)?, reference(&e[2], eid)?];
                    let points = [
                        self.vertex(verts[0])?.point(),
                        self.vertex(verts[1])?.point(),
                    ];
                    let scid = reference(&e[3], eid)?;
                    let sc = self.entity(scid)?.simple("SURFACE_CURVE", 4)?;
                    let c = self.curve(reference(&sc[1], scid)?)?;
                    let mut found = None;
                    let pcrefs = list(&sc[2], scid)?;
                    if pcrefs.len() != 2 {
                        return Err(fail());
                    }
                    for pr in pcrefs {
                        let pid = reference(pr, scid)?;
                        let pc = self.entity(pid)?.simple("PCURVE", 3)?;
                        if reference(&pc[1], pid)? != sid {
                            continue;
                        }
                        let rid = reference(&pc[2], pid)?;
                        let rep = self.entity(rid)?.simple("DEFINITIONAL_REPRESENTATION", 3)?;
                        let [item] = list(&rep[1], rid)? else {
                            return Err(fail());
                        };
                        if found
                            .replace(self.uv_spline(reference(item, rid)?)?)
                            .is_some()
                        {
                            return Err(fail());
                        }
                    }
                    let uv = found.ok_or_else(fail)?;
                    let start = uv.lifted_jet(&s, uv.axis().domain()[0])?[0];
                    let end = uv.lifted_jet(&s, uv.axis().domain()[1])?[0];
                    let forward = point_gap(start, points[0]) <= edge_mm
                        && point_gap(end, points[1]) <= edge_mm;
                    let reverse = point_gap(start, points[1]) <= edge_mm
                        && point_gap(end, points[0]) <= edge_mm;
                    if forward == reverse {
                        return Err(fail());
                    }
                    let uv = if forward { uv } else { uv.reversed_bezier()? };
                    if exact_rational_profile(&c) {
                        if point_gap(c.poles()[0], points[0]) > edge_mm
                            || point_gap(c.poles()[2], points[1]) > edge_mm
                        {
                            return Err(fail());
                        }
                        certify_rational_iso(&s, &uv, &c, edge_mm)?;
                        let uses = rational_uses.entry(eid).or_default();
                        uses.0 += 1;
                        uses.1 += usize::from(exact_quadratic_iso(&s, &uv).as_ref() == Some(&c));
                        uses.2 += usize::from(rational_biquadratic(&s));
                    } else {
                        let n = (c.poles().len() - 1) / 3;
                        if ![1, 2, 4, 8, 16, MAX_PARTS].contains(&n)
                            || c.axis().degree() != 3
                            || c.weights().iter().any(|x| *x != 1.)
                            || c.poles().len() != 3 * n + 1
                        {
                            return Err(fail());
                        }
                        let mut expected = vec![0.; 4];
                        for k in 1..n {
                            expected.extend([k as f64 / n as f64; 3]);
                        }
                        expected.extend([1.; 4]);
                        if c.axis().knots() != expected
                            || point_gap(c.poles()[0], points[0]) > edge_mm
                            || point_gap(*c.poles().last().ok_or_else(fail)?, points[1]) > edge_mm
                        {
                            return Err(fail());
                        }
                        for (k, uv) in split(&uv, n)?.iter().enumerate() {
                            certify(&s, uv, &c.poles()[3 * k..=3 * k + 3], edge_mm)?;
                        }
                    }
                    let (uv, vs) = if flag(&o[4])? {
                        (uv, verts)
                    } else {
                        (uv.reversed_bezier()?, [verts[1], verts[0]])
                    };
                    ring.push(uv);
                    arcs.push(NativeSewArc {
                        edge_id: eid,
                        vertices: vs,
                    });
                }
                rings.push(ring);
            }
            if rings.is_empty() {
                return Err(invalid(fid));
            }
            let region = FreeTrimRegion::new(s, rings.remove(0), rings)?;
            if (region.ring_areas()?[0] > 0.) != sense {
                return Err(fail());
            }
            faces.push(NativeSewFace {
                id: fid,
                region,
                reversed: false,
                arcs,
            });
        }
        if rational_uses.values().any(|&count| count != (2, 1, 1)) {
            return Err(fail());
        }
        let result = sew_closed_native_region_shell(&faces, edge_mm).map_err(|_| fail())?;
        if measure_shell(&result).map_err(|_| fail())?.volume_mm3 <= 0. {
            return Err(fail());
        }
        Ok(result)
    }
}

#[cfg(test)]
mod world_scale_edited_shell_diagnostics {
    use super::*;
    use crate::solid_fillet::OrthogonalBoxSolid;
    #[test]
    fn true_world_rounded_box_exports_at_original_default() {
        let part = OrthogonalBoxSolid::new([0.; 3], [400., 300., 80.])
            .unwrap()
            .fillet_all_edges(10.)
            .unwrap();
        let shell = part.shell();
        let mut failed = 0;
        let (mut old_max, mut old_sample, mut exact_max) = (0_f64, 0_f64, 0_f64);
        for e in shell.edges() {
            let [u, v] = e.uses;
            let a = shell.faces().iter().find(|f| f.id == u.face_id).unwrap();
            let b = shell.faces().iter().find(|f| f.id == v.face_id).unwrap();
            let ca = flat(a, u.arc_index).unwrap();
            let cb = flat(b, v.arc_index).unwrap();
            let cb = if a.arcs[u.arc_index].vertices == b.arcs[v.arc_index].vertices {
                cb.clone()
            } else {
                cb.reversed_bezier().unwrap()
            };
            let sa = a.region.surface();
            let sb = b.region.surface();
            let ends = [ca.axis().domain()[0], ca.axis().domain()[1]]
                .map(|t| ca.lifted_jet(sa, t).unwrap()[0]);
            if edge_curve(sa, ca, sb, &cb, ends, EDGE_MM).is_err() {
                failed += 1;
                let (_, bound) = exact_rational_edge(sa, ca, sb, &cb, ends, EDGE_MM).unwrap();
                exact_max = exact_max.max(bound);
                let aa = split(ca, MAX_PARTS).unwrap();
                let bb = split(&cb, MAX_PARTS).unwrap();
                println!(
                    "RAW_STEP_CUBIC_REFUSAL edge {} supports {}/{} degrees {:?}/{:?}",
                    e.id,
                    a.id,
                    b.id,
                    (
                        sa.axes().0.degree(),
                        sa.axes().1.degree(),
                        ca.axis().degree()
                    ),
                    (
                        sb.axes().0.degree(),
                        sb.axes().1.degree(),
                        cb.axis().degree()
                    )
                );
                for (i, c) in aa.iter().enumerate() {
                    let [l, r] = c.axis().domain();
                    let j = c.lifted_jet(sa, l).unwrap();
                    let k = c.lifted_jet(sa, r).unwrap();
                    let p = if i == 0 { ends[0] } else { j[0] };
                    let q = if i + 1 == MAX_PARTS { ends[1] } else { k[0] };
                    let h = (r - l) / 3.;
                    let p4 = [
                        p,
                        std::array::from_fn(|d| p[d] + h * j[1][d]),
                        std::array::from_fn(|d| q[d] - h * k[1][d]),
                        q,
                    ];
                    let sheet = Surface::new(
                        axis(3, 0., 1.).unwrap(),
                        axis(1, 0., 1.).unwrap(),
                        [p4, p4].concat(),
                        vec![1.; 8],
                    )
                    .unwrap();
                    let uv = UvCurve::new(
                        axis(1, 0., 1.).unwrap(),
                        vec![[0., 0.], [1., 0.]],
                        vec![1.; 2],
                    )
                    .unwrap();
                    for (s, c) in [(sa, &aa[i]), (sb, &bb[i])] {
                        match validate_paired_pcurves(s, &sheet, c, &uv, EDGE_MM) {
                            Ok(_) => (),
                            Err(crate::intersection::PcurveError::Tolerance {
                                lift_gap_bound_mm,
                                max_sample_gap_mm,
                                ..
                            }) => {
                                old_max = old_max.max(lift_gap_bound_mm);
                                old_sample = old_sample.max(max_sample_gap_mm);
                            }
                            Err(e) => panic!("unexpected original certificate refusal {e:?}"),
                        }
                    }
                }
            }
        }
        if let Ok(path) = std::env::var("WX_C49_CUBIC_BASELINE") {
            let source =
                crate::solid_fillet::CylinderRimSolid::new([-0.5, 1.7], 2., 2.2, 3.7, -0.71)
                    .unwrap();
            let rounded = source.fillet_top(0.24).unwrap();
            std::fs::write(path, export_edited_shell(rounded.shell()).unwrap().text).unwrap();
        }
        assert_eq!(failed, 16);
        assert!(old_sample > EDGE_MM && exact_max <= EDGE_MM);
        println!("RAW_STEP_CUBIC_REFUSALS {failed}");
        println!("RAW_STEP_CERTIFICATES old_max {old_max:e} old_real_sample {old_sample:e} exact_whole_max {exact_max:e}");
        let out = export_edited_shell(shell).unwrap();
        let file = StepFile::parse(&out.text).unwrap();
        let mut rational = Vec::new();
        for (native_id, id) in &out.edges {
            let e = file.entity(*id).unwrap().simple("EDGE_CURVE", 5).unwrap();
            let sid = reference(&e[3], *id).unwrap();
            let s = file
                .entity(sid)
                .unwrap()
                .simple("SURFACE_CURVE", 4)
                .unwrap();
            let cid = reference(&s[1], sid).unwrap();
            let curve = file.curve(cid).unwrap();
            if exact_rational_profile(&curve) {
                rational.push((*native_id, cid, curve));
            }
        }
        assert_eq!(rational.len(), failed);
        assert!(!rational.is_empty());
        let (native_id, cid, c) = &rational[0];
        let token = |w: &[f64]| {
            format!(
                "RATIONAL_B_SPLINE_CURVE(({}))",
                w.iter().map(|&w| real(w)).collect::<Vec<_>>().join(",")
            )
        };
        let mut altered = c.weights().to_vec();
        altered[1] *= 1. + 1e-9;
        let perturbed =
            IsoCurve::new(c.axis().clone(), c.poles().to_vec(), altered.clone()).unwrap();
        let native = shell.edges().iter().find(|e| e.id == *native_id).unwrap();
        let [u, v] = native.uses;
        let a = shell.faces().iter().find(|f| f.id == u.face_id).unwrap();
        let b = shell.faces().iter().find(|f| f.id == v.face_id).unwrap();
        let ca = flat(a, u.arc_index).unwrap();
        let cb = flat(b, v.arc_index).unwrap();
        let cb = if a.arcs[u.arc_index].vertices == b.arcs[v.arc_index].vertices {
            cb.clone()
        } else {
            cb.reversed_bezier().unwrap()
        };
        // Even a modified source that meets both metric tolerances must
        // refuse: exact extracted iso identity is a separate invariant.
        assert!(certify_rational_iso(a.region.surface(), ca, &perturbed, EDGE_MM).is_ok());
        assert!(certify_rational_iso(b.region.surface(), &cb, &perturbed, EDGE_MM).is_ok());
        let old = token(c.weights());
        let new = token(&altered);
        let prefix = format!("#{cid}=");
        let mut text = String::new();
        let mut replaced = 0;
        for line in out.text.lines() {
            if line.starts_with(&prefix) {
                assert!(line.contains(&old));
                text.push_str(&line.replace(&old, &new));
                replaced += 1;
            } else {
                text.push_str(line);
            }
            text.push('\n');
        }
        assert_eq!(replaced, 1);
        assert!(StepFile::parse(&text)
            .unwrap()
            .edited_native_shell(out.solid_id)
            .is_err());
    }
}
