//! Exact native C28 embedded rational ring-torus STEP solid profile.
use super::*;
use crate::{
    graph_lens::{
        revolve_native_closed_rational_meridian, NativeRationalRevolve, NativeRationalRevolveSpec,
    },
    nurbs::{Axis, IsoCurve},
    refine::Direction,
};
const Q: [[f64; 2]; 9] = [
    [1., 0.],
    [1., 1.],
    [0., 1.],
    [-1., 1.],
    [-1., 0.],
    [-1., -1.],
    [0., -1.],
    [1., -1.],
    [1., 0.],
];
const W: [f64; 9] = [0.5, 0.5, 1., 0.5, 0.5, 0.5, 1., 0.5, 0.5];
const AXES: [[usize; 3]; 6] = [
    [0, 1, 2],
    [0, 2, 1],
    [1, 0, 2],
    [1, 2, 0],
    [2, 0, 1],
    [2, 1, 0],
];
fn add(a: f64, b: f64) -> Option<f64> {
    let x = a + b;
    let v = x - a;
    (x.is_finite() && (a - (x - v)) + (b - v) == 0.).then_some(x)
}
fn sub(a: f64, b: f64) -> Option<f64> {
    add(a, -b)
}
fn mul(a: f64, b: f64) -> Option<f64> {
    let x = a * b;
    (x.is_finite() && a.mul_add(b, -x) == 0.).then_some(x)
}
fn angular(s: &Surface) -> Option<usize> {
    let (u, v) = s.axes();
    if u.degree() != 2 || v.degree() != 2 || u.pole_count() != 3 || v.pole_count() != 3 {
        return None;
    }
    let [a, b] = v.domain();
    (0..4).find(|&i| a == i as f64 && b == (i + 1) as f64)
}
fn patch_spec(
    s: &Surface,
    axes: [usize; 3],
    m: usize,
    ms: i8,
    asign: i8,
    a: usize,
) -> Option<NativeRationalRevolveSpec> {
    let p = s.poles();
    let z = axes[2];
    let x = axes[0];
    let y = axes[1];
    let first = Q[2 * a];
    let last = Q[2 * a + 2];
    let center_x = if first[0] == 0. {
        p[0][x]
    } else if last[0] == 0. {
        p[6][x]
    } else {
        return None;
    };
    let center_y = if first[1] == 0. {
        p[0][y]
    } else if last[1] == 0. {
        p[6][y]
    } else {
        return None;
    };
    let mut rho = [0.; 3];
    for i in 0..3 {
        rho[i] = if first[0] != 0. {
            mul(sub(p[i][x], center_x)?, first[0])?
        } else {
            mul(sub(p[i][y], center_y)?, first[1] * f64::from(asign))?
        };
    }
    let r = sub(rho[0], rho[2])?.abs();
    if r <= 0. || sub(p[0][z], p[2][z])?.abs() != r {
        return None;
    }
    let major = sub(rho[0], mul(r, Q[2 * m][0])?)?;
    let axial = sub(p[0][z], mul(r, Q[2 * m][1] * f64::from(ms))?)?;
    if major <= r {
        return None;
    }
    for j in 0..3 {
        for i in 0..3 {
            let mr = Q[2 * m + i];
            let ar = Q[2 * a + j];
            let rr = add(major, mul(r, mr[0])?)?;
            let mut point = [0.; 3];
            point[x] = add(center_x, mul(rr, ar[0])?)?;
            point[y] = add(center_y, mul(rr, ar[1] * f64::from(asign))?)?;
            point[z] = add(axial, mul(r, mr[1] * f64::from(ms))?)?;
            if p[j * 3 + i] != point || s.weights()[j * 3 + i] != mul(W[2 * m + i], W[2 * a + j])? {
                return None;
            }
        }
    }
    Some(NativeRationalRevolveSpec {
        axes,
        axis_center_mm: [center_x, center_y],
        axial_center_mm: axial,
        major_radius_mm: major,
        minor_radius_mm: r,
        meridian_sign: ms,
        angular_sign: asign,
        position_tolerance_mm: 1e-6,
        first_jet_tolerance_mm_per_native_parameter: 1e-8,
        second_jet_tolerance_mm_per_native_parameter_squared: 1e-8,
        normal_tolerance_deg: 1e-7,
        shape_tolerance_per_mm: 1e-7,
    })
}
/// A single full rectangle with exact coordinate-permuted toroidal quarter
/// coefficients, positive ring radius and exact rational weights is an
/// embedded chart. This does not by itself certify whole solid closure.
pub(in crate::step) fn torus_patch_admitted(s: &Surface) -> bool {
    let Some(a) = angular(s) else {
        return false;
    };
    AXES.iter().any(|&axes| {
        (0..4).any(|m| {
            [-1, 1].into_iter().any(|ms| {
                [-1, 1]
                    .into_iter()
                    .any(|asign| patch_spec(s, axes, m, ms, asign, a).is_some())
            })
        })
    })
}
#[derive(Clone, Debug, PartialEq)]
pub struct RationalTorusStepImport {
    pub solid_id: u64,
    pub shell_id: u64,
    pub original_meridian: IsoCurve,
    pub spec: NativeRationalRevolveSpec,
    pub torus: NativeRationalRevolve,
    pub faces: BTreeMap<u64, u64>,
    pub edges: BTreeMap<u64, u64>,
    pub vertices: BTreeMap<u64, u64>,
    /// Analytic ring torus volume, not generic shell volume certification.
    pub analytic_volume_mm3: f64,
}
fn insert(map: &mut BTreeMap<u64, u64>, a: u64, b: u64) -> Result<(), StepError> {
    if let Some(x) = map.insert(a, b) {
        if x != b {
            return Err(Error::ConstraintViolation.into());
        }
    }
    Ok(())
}
type TopologyMaps = (BTreeMap<u64, u64>, BTreeMap<u64, u64>, BTreeMap<u64, u64>);
fn match_topology(
    native: &NativeRationalRevolve,
    shell: &super::super::TopologicalStepShell,
) -> Result<TopologyMaps, StepError> {
    let mut faces = BTreeMap::new();
    let mut edges = BTreeMap::new();
    let mut vertices = BTreeMap::new();
    for f in native.shell.faces() {
        let s = f.region.surface();
        let mut found = shell
            .faces()
            .iter()
            .filter_map(|g| {
                if let StepShellFace::Nurbs(g) = g {
                    Some(g)
                } else {
                    None
                }
            })
            .filter(|g| g.surface() == s);
        let g = found.next().ok_or(Error::ConstraintViolation)?;
        if found.next().is_some() || g.same_sense() == f.reversed || !g.domain().holes().is_empty()
        {
            return Err(Error::ConstraintViolation.into());
        }
        insert(&mut faces, f.id, g.id())?;
        let uv = g.domain().outer().curves();
        let eids = g.edge_ids(0)?;
        if uv.len() != 4 || eids.len() != 4 {
            return Err(Error::ConstraintViolation.into());
        }
        for (a, c) in f.arcs.iter().zip(&f.region.loops()[0]) {
            let mut matches = uv.iter().enumerate().filter(|(_, p)| {
                p.axis().degree() == 1
                    && p.weights() == c.weights()
                    && (p.poles() == c.poles()
                        || p.poles()
                            .iter()
                            .rev()
                            .copied()
                            .eq(c.poles().iter().copied()))
            });
            let (k, p) = matches.next().ok_or(Error::ConstraintViolation)?;
            if matches.next().is_some() {
                return Err(Error::ConstraintViolation.into());
            }
            let id = eids[k];
            insert(&mut edges, a.edge_id, id)?;
            let actual = shell
                .edge(id)
                .ok_or(Error::ConstraintViolation)?
                .uses()
                .iter()
                .find(|u| u.face_id() == g.id())
                .ok_or(Error::ConstraintViolation)?;
            let [x, y] = actual.vertices();
            let oriented = if p.poles() == c.poles() {
                [x, y]
            } else {
                [y, x]
            };
            insert(&mut vertices, a.vertices[0], oriented[0])?;
            insert(&mut vertices, a.vertices[1], oriented[1])?;
        }
    }
    for (m, count) in [(&faces, 16), (&edges, 32), (&vertices, 16)] {
        if m.len() != count || m.values().collect::<BTreeSet<_>>().len() != count {
            return Err(Error::ConstraintViolation.into());
        }
    }
    Ok((faces, edges, vertices))
}
impl StepFile {
    /// Reconstruct the original four-span native meridian from the actual
    /// STEP rational rotation charts. Rebuild all 16 faces and paired
    /// periodic edges through C28; exact geometry, orientation and one-to-one
    /// incidence must agree, not merely local graph topology.
    pub fn rational_torus_solid(&self, id: u64) -> Result<RationalTorusStepImport, StepError> {
        if self.length_scale_mm()? != 1. {
            return Err(StepError::AmbiguousUnits);
        }
        self.validate_dependencies(id)?;
        let item = self.entity(id)?.simple("MANIFOLD_SOLID_BREP", 2)?;
        name(&item[0], id)?;
        let shell_id = reference(&item[1], id)?;
        let shell = self.topological_shell(shell_id)?;
        if !shell.is_closed()
            || shell.faces().len() != 16
            || shell.edges().len() != 32
            || shell.vertices().len() != 16
            || shell.genus() != 1
            || shell.euler_characteristic() != 0
        {
            return Err(invalid(id));
        }
        let mut spans = Vec::new();
        let mut first = Vec::new();
        for f in shell.faces() {
            let StepShellFace::Nurbs(f) = f else {
                return Err(invalid(id));
            };
            let s = f.surface();
            if !torus_patch_admitted(s) {
                return Err(invalid(f.id()));
            }
            if angular(s) == Some(0) {
                first.push(s);
                spans.push(s.axes().0.domain());
            }
        }
        if first.len() != 4 {
            return Err(invalid(id));
        }
        first.sort_by(|a, b| a.axes().0.domain()[0].total_cmp(&b.axes().0.domain()[0]));
        spans.sort_by(|a, b| a[0].total_cmp(&b[0]));
        if spans.windows(2).any(|a| a[0][1] != a[1][0]) {
            return Err(invalid(id));
        }
        let knots = [
            vec![spans[0][0]; 3],
            vec![spans[0][1]; 2],
            vec![spans[1][1]; 2],
            vec![spans[2][1]; 2],
            vec![spans[3][1]; 3],
        ]
        .concat();
        let mut meridian = Vec::new();
        for s in &first {
            if meridian.last().is_some_and(|p| p != &s.poles()[0]) {
                return Err(invalid(id));
            }
            meridian.extend_from_slice(if meridian.is_empty() {
                &s.poles()[..3]
            } else {
                &s.poles()[1..3]
            });
        }
        let c = IsoCurve::new(Axis::new(2, knots)?, meridian, W.to_vec())?;
        for axes in AXES {
            for ms in [-1, 1] {
                for asign in [-1, 1] {
                    let Some(spec) = patch_spec(first[0], axes, 0, ms, asign, 0) else {
                        continue;
                    };
                    let Ok(q) = revolve_native_closed_rational_meridian(&c, spec) else {
                        continue;
                    };
                    let Ok((faces, edges, vertices)) = match_topology(&q, &shell) else {
                        continue;
                    };
                    if !q.certificate.embedded_periodic_surface {
                        return Err(invalid(id));
                    }
                    let volume = 2.
                        * std::f64::consts::PI.powi(2)
                        * spec.major_radius_mm
                        * spec.minor_radius_mm.powi(2);
                    if !volume.is_finite() || volume <= 0. {
                        return Err(invalid(id));
                    }
                    return Ok(RationalTorusStepImport {
                        solid_id: id,
                        shell_id,
                        original_meridian: c,
                        spec,
                        torus: q,
                        faces,
                        edges,
                        vertices,
                        analytic_volume_mm3: volume,
                    });
                }
            }
        }
        Err(invalid(id))
    }
}
fn rational_surface(w: &mut Writer, s: &Surface) -> u64 {
    let (u, v) = s.axes();
    let nu = u.pole_count();
    let ids: Vec<_> = s.poles().iter().map(|&p| w.point(p)).collect();
    let net = (0..nu)
        .map(|i| format!("({})", refs((0..v.pole_count()).map(|j| ids[j * nu + i]))))
        .collect::<Vec<_>>()
        .join(",");
    let weights = (0..nu)
        .map(|i| {
            format!(
                "({})",
                (0..v.pole_count())
                    .map(|j| real(s.weights()[j * nu + i]))
                    .collect::<Vec<_>>()
                    .join(",")
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    let (um, uk) = compressed(u);
    let (vm, vk) = compressed(v);
    w.add(format!("(BOUNDED_SURFACE() B_SPLINE_SURFACE({},{},({net}),.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS({um},{vm},{uk},{vk},.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(({weights})) REPRESENTATION_ITEM('') SURFACE())",u.degree(),v.degree()))
}
fn edge_curve(f: &NativeSewFace, index: usize) -> Result<IsoCurve, StepError> {
    let s = f.region.surface();
    let c = &f.region.loops()[0][index];
    let [a, b] = c.poles() else {
        return Err(Error::InvalidInput.into());
    };
    let d = usize::from(a[0] == b[0]);
    let curve = s.iso_curve(if d == 0 { Direction::U } else { Direction::V }, a[1 - d])?;
    if a[d] < b[d] {
        Ok(curve)
    } else {
        Ok(IsoCurve::new(
            curve.axis().clone(),
            curve.poles().iter().rev().copied().collect(),
            curve.weights().iter().rev().copied().collect(),
        )?)
    }
}
/// Canonical AP242 product solid for the full actual C28 ring torus. Closed
/// periodic native topology and original torus-specific embedding proof
/// are mandatory; arbitrary shell enclosure is not inferred.
pub fn export_rational_torus(
    q: &NativeRationalRevolve,
    spec: NativeRationalRevolveSpec,
) -> Result<GraphLensStepExport, StepError> {
    let native = revolve_native_closed_rational_meridian(&q.original_meridian, spec)
        .map_err(|_| Error::ConstraintViolation)?;
    if native.shell != q.shell || !native.certificate.embedded_periodic_surface {
        return Err(Error::ConstraintViolation.into());
    }
    let mut w=Writer{text:"ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('Witness X ring torus'),'2;1');\nFILE_NAME('torus.stp','1970-01-01T00:00:00',(''),(''),'Witness X','Witness X','');\nFILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));\nENDSEC;\nDATA;\n#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n#2=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));\n#3=(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT());\n#4=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#6)) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#3)) REPRESENTATION_CONTEXT('',''));\n#5=PARAMETRIC_REPRESENTATION_CONTEXT('','');\n#6=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.00000001),#1,'distance_accuracy_value','');\n".into(),next:6};
    let mut supports = BTreeMap::new();
    let mut pcurves = BTreeMap::new();
    let mut vertices = BTreeMap::new();
    let mut positions = BTreeMap::new();
    for f in native.shell.faces() {
        let support = rational_surface(&mut w, f.region.surface());
        supports.insert(f.id, support);
        for (i, (arc, c)) in f.arcs.iter().zip(&f.region.loops()[0]).enumerate() {
            pcurves.insert((f.id, arc.edge_id), w.pcurve(support, c));
            let ec = edge_curve(f, i)?;
            for (id, p) in arc.vertices.into_iter().zip([
                ec.poles()[0],
                *ec.poles().last().ok_or(Error::InvalidInput)?,
            ]) {
                if let Some(x) = positions.insert(id, p) {
                    if x != p {
                        return Err(Error::ConstraintViolation.into());
                    }
                } else {
                    let x = w.point(p);
                    vertices.insert(id, w.add(format!("VERTEX_POINT('',#{x})")));
                }
            }
        }
    }
    let mut edges = BTreeMap::new();
    let mut dirs = BTreeMap::new();
    for e in native.shell.edges() {
        let u = e.uses[0];
        let f = native
            .shell
            .faces()
            .iter()
            .find(|f| f.id == u.face_id)
            .ok_or(Error::ConstraintViolation)?;
        let c = edge_curve(f, u.arc_index)?;
        let points = c.poles().iter().map(|&p| w.point(p)).collect();
        let xyz = w.rational_curve(c.axis().degree(), points, c.axis().domain(), c.weights());
        let pcs = refs(e.uses.iter().map(|u| pcurves[&(u.face_id, e.id)]));
        let sc = w.add(format!("SURFACE_CURVE('',#{xyz},({pcs}),.CURVE_3D.)"));
        let vs = f.arcs[u.arc_index].vertices;
        let [x, y] = vs.map(|x| vertices[&x]);
        edges.insert(e.id, w.add(format!("EDGE_CURVE('',#{x},#{y},#{sc},.T.)")));
        dirs.insert(e.id, vs);
    }
    let mut faces = BTreeMap::new();
    for f in native.shell.faces() {
        let mut oriented = Vec::new();
        for a in &f.arcs {
            let forward = a.vertices == dirs[&a.edge_id];
            oriented.push(w.add(format!(
                "ORIENTED_EDGE('',*,*,#{},{})",
                edges[&a.edge_id],
                sense(forward != f.reversed)
            )));
        }
        if f.reversed {
            oriented.reverse();
        }
        let ring = w.add(format!("EDGE_LOOP('',({}))", refs(oriented)));
        let bound = w.add(format!("FACE_OUTER_BOUND('',#{ring},.T.)"));
        faces.insert(
            f.id,
            w.add(format!(
                "ADVANCED_FACE('',(#{bound}),#{},{})",
                supports[&f.id],
                sense(!f.reversed)
            )),
        );
    }
    let shell_id = w.add(format!(
        "CLOSED_SHELL('',({}))",
        refs(faces.values().copied())
    ));
    let solid_id = w.add(format!(
        "MANIFOLD_SOLID_BREP('Witness X ring torus',#{shell_id})"
    ));
    let rep = w.add(format!(
        "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{solid_id}),#4)"
    ));
    let app = w.add("APPLICATION_CONTEXT('managed model based 3d engineering')".into());
    let pc = w.add(format!("PRODUCT_CONTEXT('',#{app},'mechanical')"));
    let p = w.add(format!(
        "PRODUCT('WX-TORUS','Witness X ring torus','',(#{pc}))"
    ));
    let f = w.add(format!("PRODUCT_DEFINITION_FORMATION('1','',#{p})"));
    let dc = w.add(format!(
        "PRODUCT_DEFINITION_CONTEXT('part definition',#{app},'design')"
    ));
    let pd = w.add(format!("PRODUCT_DEFINITION('design','',#{f},#{dc})"));
    let ds = w.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{pd})"));
    let link = w.add(format!("SHAPE_DEFINITION_REPRESENTATION(#{ds},#{rep})"));
    w.text.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    let parsed = StepFile::parse(&w.text)?;
    parsed.validate_dependencies(link)?;
    let imported = parsed.rational_torus_solid(solid_id)?;
    if imported.torus.shell != native.shell
        || imported.original_meridian != q.original_meridian
        || imported.faces != faces
        || imported.edges != edges
        || imported.vertices != vertices
    {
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
