//! Exact original fixed-frame native sweep open sheets in explicit STEP products.
//! No claim of arbitrary rational faces, general STEP assemblies or solid closure.
use super::{
    compressed, invalid, list, name, real, reference, Schema, StepError, StepFile, StepShellFace,
    TopologicalStepShell, Value,
};
use crate::{
    graph_lens::{
        sweep_native_rational_section, NativeRationalSweep, NativeRationalSweepSpec,
        SweepOrientation,
    },
    nurbs::{IsoCurve, Surface},
    Error,
};
use std::{collections::BTreeSet, fmt::Write};

/// Recover an exact bounded fixed-frame certificate from original imported
/// control rows and columns, without trusting metadata or sampling proxies.
fn recovered(s: &Surface) -> Option<NativeRationalSweep> {
    let (u, v) = s.axes();
    let (nu, nv) = (u.pole_count(), v.pole_count());
    if nu != u.degree() + 1
        || nv != v.degree() + 1
        || u.degree() > 6
        || !(2..=6).contains(&v.degree())
    {
        return None;
    }
    let section = IsoCurve::new(
        u.clone(),
        s.poles()[..nu].to_vec(),
        s.weights()[..nu].to_vec(),
    )
    .ok()?;
    let rail = IsoCurve::new(
        v.clone(),
        (0..nv).map(|j| s.poles()[j * nu]).collect(),
        (0..nv).map(|j| s.weights()[j * nu]).collect(),
    )
    .ok()?;
    for gauge in 0..3 {
        if section
            .poles()
            .iter()
            .any(|p| p[gauge] != section.poles()[0][gauge])
        {
            continue;
        }
        for sign in [-1, 1] {
            for a in [-1, 0, 1] {
                for b in [-1, 0, 1] {
                    if a == 0 && b == 0 {
                        continue;
                    }
                    let axes: Vec<_> = (0..3).filter(|&k| k != gauge).collect();
                    let mut projection = [0; 3];
                    projection[axes[0]] = a;
                    projection[axes[1]] = b;
                    let spec = NativeRationalSweepSpec {
                        orientation: SweepOrientation::FixedFrameTranslation,
                        rail_gauge_axis: gauge,
                        rail_gauge_sign: sign,
                        section_projection: projection,
                        position_tolerance_mm: 1e-8,
                        first_jet_tolerance_mm_per_native_parameter: 1e-8,
                        second_jet_tolerance_mm_per_native_parameter_squared: 1e-8,
                    };
                    if let Ok(q) = sweep_native_rational_section(&section, &rail, spec) {
                        if q.region.surface() == s {
                            return Some(q);
                        }
                    }
                }
            }
        }
    }
    None
}
pub(super) fn fixed_sweep_full_support(s: &Surface) -> bool {
    recovered(s).is_some()
}

#[derive(Clone, Debug, PartialEq)]
pub struct SweepSheetProduct {
    pub identifier: String,
    pub product_id: u64,
    pub representation_id: u64,
    pub shell: TopologicalStepShell,
    pub sweep: NativeRationalSweep,
}
pub struct SweepSheetProductSpec<'a> {
    pub identifier: &'a str,
    pub sweep: &'a NativeRationalSweep,
}
#[derive(Clone, Debug, PartialEq)]
pub struct SweepSheetStepExport {
    pub text: String,
    pub product_ids: Vec<u64>,
}
fn text(v: &Value, id: u64) -> Result<String, StepError> {
    match v {
        Value::Text(s) if safe_id(s) => Ok(s.clone()),
        _ => Err(invalid(id)),
    }
}
fn safe_id(s: &str) -> bool {
    !s.is_empty()
        && s.len() <= 64
        && s.bytes()
            .all(|b| b.is_ascii_alphanumeric() || b == b'-' || b == b'_')
}
impl StepFile {
    /// Product-linked exact fixed-frame B-spline sheets. All geometry uses
    /// the canonical Part21 parser, shared topology and pcurve checks.
    pub fn rational_sweep_sheet_products(&self) -> Result<Vec<SweepSheetProduct>, StepError> {
        if !matches!(self.schema(), Schema::Ap242 | Schema::Ap214) {
            return Err(StepError::UnsupportedSchema);
        }
        if self.length_scale_mm()? != 1. || self.uncertainty_mm()? != Some(1e-8) {
            return Err(StepError::AmbiguousUnits);
        }
        let links: Vec<_> = self
            .entities
            .values()
            .filter(|e| e.component("SHAPE_DEFINITION_REPRESENTATION").is_some())
            .map(|e| e.id)
            .collect();
        if !(1..=8).contains(&links.len()) {
            return Err(Error::InvalidInput.into());
        }
        let mut products = Vec::new();
        let mut scopes = BTreeSet::new();
        let mut identifiers = BTreeSet::new();
        let mut shells = BTreeSet::new();
        let mut surfaces = BTreeSet::new();
        let mut all = BTreeSet::new();
        for link in links {
            self.validate_dependencies(link)?;
            let mut scope = BTreeSet::new();
            self.collect_dependencies(link, &mut BTreeSet::new(), &mut scope)?;
            all.extend(scope);
            let a = self
                .entity(link)?
                .simple("SHAPE_DEFINITION_REPRESENTATION", 2)?;
            let ds = reference(&a[0], link)?;
            let rep = reference(&a[1], link)?;
            if !scopes.insert(rep) {
                return Err(invalid(rep));
            }
            let a = self.entity(ds)?.simple("PRODUCT_DEFINITION_SHAPE", 3)?;
            let pd = reference(&a[2], ds)?;
            let a = self.entity(pd)?.simple("PRODUCT_DEFINITION", 4)?;
            let f = reference(&a[2], pd)?;
            let a = self.entity(f)?.simple("PRODUCT_DEFINITION_FORMATION", 3)?;
            let product_id = reference(&a[2], f)?;
            let a = self.entity(product_id)?.simple("PRODUCT", 4)?;
            let identifier = text(&a[0], product_id)?;
            if !identifiers.insert(identifier.clone()) {
                return Err(invalid(product_id));
            }
            let a = self
                .entity(rep)?
                .simple("MANIFOLD_SURFACE_SHAPE_REPRESENTATION", 3)?;
            name(&a[0], rep)?;
            let [item] = list(&a[1], rep)? else {
                return Err(invalid(rep));
            };
            let context = reference(&a[2], rep)?;
            if self
                .entity(context)?
                .component("GLOBAL_UNIT_ASSIGNED_CONTEXT")
                .is_none()
            {
                return Err(invalid(context));
            }
            let sbsm = reference(item, rep)?;
            let a = self.entity(sbsm)?.simple("SHELL_BASED_SURFACE_MODEL", 2)?;
            let [shell] = list(&a[1], sbsm)? else {
                return Err(invalid(sbsm));
            };
            let shell_id = reference(shell, sbsm)?;
            if !shells.insert(shell_id) {
                return Err(invalid(shell_id));
            }
            let shell = self.topological_shell(shell_id)?;
            if shell.is_closed()
                || shell.faces().len() != 1
                || shell.edges().len() != 4
                || shell.vertices().len() != 4
                || shell.boundary_cycles().len() != 1
                || shell.euler_characteristic() != 1
            {
                return Err(invalid(shell_id));
            }
            let StepShellFace::Nurbs(face) = &shell.faces()[0] else {
                return Err(invalid(shell_id));
            };
            if !face.same_sense() || !surfaces.insert(face.surface_id()) {
                return Err(invalid(face.id()));
            }
            let sweep = recovered(face.surface()).ok_or(invalid(face.id()))?;
            let original = &sweep.region.loops()[0];
            let imported = face.domain().outer().curves();
            if !face.domain().holes().is_empty()
                || imported.len() != 4
                || imported.iter().zip(original).any(|(a, b)| {
                    a.axis().degree() != 1 || a.poles() != b.poles() || a.weights() != b.weights()
                })
            {
                return Err(invalid(face.id()));
            }
            products.push(SweepSheetProduct {
                identifier,
                product_id,
                representation_id: rep,
                shell,
                sweep,
            });
        }
        // No hidden unlinked geometry or unparsed alternate product roots.
        if all.len() != self.entities.len() {
            return Err(Error::ConstraintViolation.into());
        }
        Ok(products)
    }
}
struct Writer {
    text: String,
    next: u64,
}
fn refs(xs: impl IntoIterator<Item = u64>) -> String {
    xs.into_iter()
        .map(|x| format!("#{x}"))
        .collect::<Vec<_>>()
        .join(",")
}
impl Writer {
    fn add(&mut self, s: String) -> u64 {
        self.next += 1;
        writeln!(self.text, "#{}={s};", self.next).expect("string write");
        self.next
    }
    fn point<const N: usize>(&mut self, p: [f64; N]) -> u64 {
        let v = p.map(real).join(",");
        self.add(format!("CARTESIAN_POINT('',({v}))"))
    }
    fn curve(&mut self, c: &IsoCurve) -> u64 {
        let points = refs(c.poles().iter().map(|&p| self.point(p)));
        let (m, k) = compressed(c.axis());
        let w = c
            .weights()
            .iter()
            .copied()
            .map(real)
            .collect::<Vec<_>>()
            .join(",");
        let d = c.axis().degree();
        self.add(format!("(BOUNDED_CURVE() B_SPLINE_CURVE({d},({points}),.UNSPECIFIED.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS({m},{k},.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE(({w})) REPRESENTATION_ITEM(''))"))
    }
    fn surface(&mut self, s: &Surface) -> u64 {
        let (u, v) = s.axes();
        let nu = u.pole_count();
        let ids: Vec<_> = s.poles().iter().map(|&p| self.point(p)).collect();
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
        self.add(format!("(BOUNDED_SURFACE() B_SPLINE_SURFACE({},{},({net}),.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS({um},{vm},{uk},{vk},.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(({weights})) REPRESENTATION_ITEM('') SURFACE())",u.degree(),v.degree()))
    }
    fn pcurve(&mut self, s: u64, a: [f64; 2], b: [f64; 2], t: [f64; 2]) -> u64 {
        let x = self.point(a);
        let y = self.point(b);
        let [lo, hi] = t.map(real);
        let c=self.add(format!("B_SPLINE_CURVE_WITH_KNOTS('',1,(#{x},#{y}),.UNSPECIFIED.,.F.,.F.,(2,2),({lo},{hi}),.UNSPECIFIED.)"));
        let rep = self.add(format!("DEFINITIONAL_REPRESENTATION('',(#{c}),#5)"));
        self.add(format!("PCURVE('',#{s},#{rep})"))
    }
    fn sheet(&mut self, q: &NativeRationalSweep) -> Result<u64, StepError> {
        let g = q.region.surface();
        let pure = recovered(g).ok_or(Error::ConstraintViolation)?;
        if q.region.loops() != pure.region.loops()
            || q.certificate.injective_fixed_frame != pure.certificate.injective_fixed_frame
            || q.source_section != pure.source_section
            || q.boundaries.start_section != pure.boundaries.start_section
            || q.boundaries.end_section != pure.boundaries.end_section
            || q.boundaries.rail_at_section_start != pure.boundaries.rail_at_section_start
            || q.boundaries.rail_at_section_end != pure.boundaries.rail_at_section_end
        {
            return Err(Error::ConstraintViolation.into());
        }
        let s = self.surface(g);
        let (u, v) = g.axes();
        let [u0, u1] = u.domain();
        let [v0, v1] = v.domain();
        let uv = [[u0, v0], [u1, v0], [u1, v1], [u0, v1]];
        let nu = u.pole_count();
        let nv = v.pole_count();
        let points = [
            g.poles()[0],
            g.poles()[nu - 1],
            g.poles()[nu * nv - 1],
            g.poles()[(nv - 1) * nu],
        ];
        let mut vertex = Vec::new();
        for p in points {
            let id = self.point(p);
            vertex.push(self.add(format!("VERTEX_POINT('',#{id})")));
        }
        let mut edges = Vec::new();
        for (a, b, c, forward) in [
            (0, 1, &pure.boundaries.start_section, true),
            (1, 2, &pure.boundaries.rail_at_section_end, true),
            (3, 2, &pure.boundaries.end_section, false),
            (0, 3, &pure.boundaries.rail_at_section_start, false),
        ] {
            let pc = self.pcurve(s, uv[a], uv[b], c.axis().domain());
            let xyz = self.curve(c);
            let sc = self.add(format!("SURFACE_CURVE('',#{xyz},(#{pc}),.CURVE_3D.)"));
            let ec = self.add(format!(
                "EDGE_CURVE('',#{},#{},#{sc},.T.)",
                vertex[a], vertex[b]
            ));
            let f = if forward { ".T." } else { ".F." };
            edges.push(self.add(format!("ORIENTED_EDGE('',*,*,#{ec},{f})")));
        }
        let ring = self.add(format!("EDGE_LOOP('',({}))", refs(edges)));
        let bound = self.add(format!("FACE_OUTER_BOUND('',#{ring},.T.)"));
        let face = self.add(format!("ADVANCED_FACE('',(#{bound}),#{s},.T.)"));
        let shell = self.add(format!("OPEN_SHELL('',(#{face}))"));
        Ok(self.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))")))
    }
}
/// Independently re-admit exact emitted original native open B-rep sheets.
pub fn export_rational_sweep_sheet_products(
    specs: &[SweepSheetProductSpec<'_>],
    schema: Schema,
) -> Result<SweepSheetStepExport, StepError> {
    if !(1..=8).contains(&specs.len()) || specs.iter().any(|s| !safe_id(s.identifier)) {
        return Err(Error::InvalidInput.into());
    }
    let schema_name = match schema {
        Schema::Ap242 => "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        Schema::Ap214 => "AUTOMOTIVE_DESIGN",
        Schema::Ap203 => return Err(StepError::UnsupportedSchema),
    };
    let mut w=Writer{text:format!("ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('Witness X rational sweep sheets'),'2;1');\nFILE_NAME('sweep-sheets.stp','1970-01-01T00:00:00',(''),(''),'Witness X','Witness X','');\nFILE_SCHEMA(('{schema_name}'));\nENDSEC;\nDATA;\n#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n#2=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));\n#3=(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT());\n#4=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#6)) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#3)) REPRESENTATION_CONTEXT('',''));\n#5=PARAMETRIC_REPRESENTATION_CONTEXT('','');\n#6=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.00000001),#1,'distance_accuracy_value','');\n"),next:6};
    let app = w.add("APPLICATION_CONTEXT('mechanical design')".into());
    let pc = w.add(format!("PRODUCT_CONTEXT('',#{app},'mechanical')"));
    let dc = w.add(format!(
        "PRODUCT_DEFINITION_CONTEXT('part definition',#{app},'design')"
    ));
    let mut product_ids = Vec::new();
    for spec in specs {
        let item = w.sheet(spec.sweep)?;
        let rep = w.add(format!(
            "MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#{item}),#4)"
        ));
        let p = w.add(format!(
            "PRODUCT('{}','{}','',(#{pc}))",
            spec.identifier, spec.identifier
        ));
        product_ids.push(p);
        let f = w.add(format!("PRODUCT_DEFINITION_FORMATION('1','',#{p})"));
        let d = w.add(format!("PRODUCT_DEFINITION('design','',#{f},#{dc})"));
        let ds = w.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{d})"));
        w.add(format!("SHAPE_DEFINITION_REPRESENTATION(#{ds},#{rep})"));
    }
    w.text.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    let parsed = StepFile::parse(&w.text)?;
    let actual = parsed.rational_sweep_sheet_products()?;
    if actual.len() != specs.len()
        || actual
            .iter()
            .zip(specs)
            .zip(&product_ids)
            .any(|((a, s), id)| {
                a.product_id != *id
                    || a.identifier != s.identifier
                    || a.sweep.region.surface() != s.sweep.region.surface()
            })
    {
        return Err(Error::ConstraintViolation.into());
    }
    Ok(SweepSheetStepExport {
        text: w.text,
        product_ids,
    })
}
