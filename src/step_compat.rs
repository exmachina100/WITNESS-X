//! Legacy API facade for explicitly strict STEP geometry admission.
//! Parsing and record storage are shared with the canonical `step::StepFile`.
//! Do not silently fall back to this profile or infer general B-rep conformance.
use crate::nurbs::{Axis, Surface};
pub use crate::step::{Component, Entity, Schema, Value};
use crate::{Error, Point};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

mod curved;
mod export;
pub use curved::{CurvedAdjacency, CurvedNurbsFace, TrimAudit, TrimIssue, TrimTrace};
mod pcurve;
mod shell;
pub use shell::CurvedShellReport;
mod solid;
mod topology;
pub use pcurve::{ImportedPcurve, ImportedSurfaceCurve, NurbsFace};
pub use solid::{ConvexSolid, ConvexSolidReport, SolidLocation};
pub use topology::{AnalyticSurface, Edge, OrientedEdge, PlanarFace, PlanarShellReport, Vertex};

const MAX_BYTES: usize = 8 * 1024 * 1024;
const MAX_DEPTH: usize = 32;

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum StepError {
    Malformed,
    Limit,
    DuplicateId(u64),
    MissingReference(u64),
    CyclicReference(u64),
    UnsupportedSchema,
    UnsupportedEntity(u64),
    AmbiguousUnits,
    InvalidGeometry(Error),
}
impl From<Error> for StepError {
    fn from(e: Error) -> Self {
        Self::InvalidGeometry(e)
    }
}
#[derive(Clone, Debug)]
pub struct StepFile {
    schema: Schema,
    entities: Arc<BTreeMap<u64, Entity>>,
}
type R<T> = Result<T, StepError>;

impl From<crate::step::StepError> for StepError {
    fn from(e: crate::step::StepError) -> Self {
        use crate::step::StepError as C;
        match e {
            C::Syntax(_) | C::InvalidEntity(_) => Self::Malformed,
            C::Limit => Self::Limit,
            C::DuplicateId(id) => Self::DuplicateId(id),
            C::MissingReference(id) => Self::MissingReference(id),
            C::CyclicReference(id) => Self::CyclicReference(id),
            C::UnsupportedSchema => Self::UnsupportedSchema,
            C::UnsupportedEntity(id) => Self::UnsupportedEntity(id),
            C::AmbiguousUnits => Self::AmbiguousUnits,
            C::Geometry(err) => Self::InvalidGeometry(err),
        }
    }
}

impl StepError {
    pub(crate) fn canonical(self, id: u64) -> crate::step::StepError {
        use crate::step::StepError as C;
        match self {
            Self::Malformed => C::InvalidEntity(id),
            Self::Limit => C::Limit,
            Self::DuplicateId(id) => C::DuplicateId(id),
            Self::MissingReference(id) => C::MissingReference(id),
            Self::CyclicReference(id) => C::CyclicReference(id),
            Self::UnsupportedSchema => C::UnsupportedSchema,
            Self::UnsupportedEntity(id) => C::UnsupportedEntity(id),
            Self::AmbiguousUnits => C::AmbiguousUnits,
            Self::InvalidGeometry(err) => C::Geometry(err),
        }
    }
}

fn refs(values: &[Value], visit: &mut impl FnMut(u64) -> R<()>) -> R<()> {
    for value in values {
        match value {
            Value::Ref(id) => visit(*id)?,
            Value::List(v) | Value::Typed(_, v) => refs(v, visit)?,
            _ => {}
        }
    }
    Ok(())
}
fn list(v: &Value) -> R<&[Value]> {
    match v {
        Value::List(a) => Ok(a),
        _ => Err(StepError::Malformed),
    }
}
fn reference(v: &Value) -> R<u64> {
    match v {
        Value::Ref(id) => Ok(*id),
        _ => Err(StepError::Malformed),
    }
}
fn num(v: &Value) -> R<f64> {
    match v {
        Value::Real(x) => Ok(*x),
        Value::Integer(x) if x.unsigned_abs() <= (1_u64 << 53) => Ok(*x as f64),
        _ => Err(StepError::Malformed),
    }
}
fn int(v: &Value) -> R<usize> {
    match v {
        Value::Integer(x) => usize::try_from(*x).map_err(|_| StepError::Malformed),
        _ => Err(StepError::Malformed),
    }
}
fn arg(a: &[Value], i: usize) -> R<&Value> {
    a.get(i).ok_or(StepError::Malformed)
}
fn enum_is(v: &Value, name: &str) -> bool {
    matches!(v, Value::Enum(n) if n == name)
}
fn measure(v: &Value) -> R<f64> {
    match v {
        Value::Typed(n, a) if n == "LENGTH_MEASURE" && a.len() == 1 => num(&a[0]),
        _ => Err(StepError::Malformed),
    }
}
fn positive(x: f64) -> R<f64> {
    if x.is_finite() && x > 0.0 {
        Ok(x)
    } else {
        Err(StepError::Malformed)
    }
}
impl StepFile {
    /// Compatibility entry point: parse once through the canonical bounded parser,
    /// then select the original strict geometry admission profile.
    pub fn parse(input: &str) -> R<Self> {
        if input.len() > MAX_BYTES {
            return Err(StepError::Limit);
        }
        Ok(crate::step::StepFile::parse(input)?.strict_profile()?)
    }
    pub(crate) fn from_shared(schema: Schema, entities: Arc<BTreeMap<u64, Entity>>) -> Self {
        Self { schema, entities }
    }
    pub fn schema(&self) -> Schema {
        self.schema
    }
    pub fn entity(&self, id: u64) -> Option<&Entity> {
        self.entities.get(&id)
    }
    fn get(&self, id: u64) -> R<&Entity> {
        self.entity(id).ok_or(StepError::MissingReference(id))
    }
    pub fn validate_dependencies(&self, id: u64) -> R<()> {
        fn visit(
            d: &StepFile,
            id: u64,
            active: &mut BTreeSet<u64>,
            done: &mut BTreeSet<u64>,
            depth: usize,
        ) -> R<()> {
            if depth > MAX_DEPTH {
                return Err(StepError::Limit);
            }
            if done.contains(&id) {
                return Ok(());
            }
            if !active.insert(id) {
                return Err(StepError::CyclicReference(id));
            }
            for c in &d.get(id)?.components {
                refs(&c.args, &mut |r| visit(d, r, active, done, depth + 1))?;
            }
            active.remove(&id);
            done.insert(id);
            Ok(())
        }
        visit(self, id, &mut BTreeSet::new(), &mut BTreeSet::new(), 0)
    }
    pub fn untranslated_entity_ids(&self) -> Vec<u64> {
        self.entities
            .iter()
            .filter_map(|(&id, e)| {
                let admitted = if e.args("CARTESIAN_POINT").is_some() {
                    self.point(id).is_ok()
                } else if e.args("AXIS2_PLACEMENT_3D").is_some() {
                    self.placement(id).is_ok()
                } else if e.args("B_SPLINE_SURFACE_WITH_KNOTS").is_some() {
                    self.surface(id).is_ok()
                } else if e.args("B_SPLINE_CURVE_WITH_KNOTS").is_some() {
                    self.curve(id).is_ok()
                } else if e.args("VERTEX_POINT").is_some() {
                    self.vertex(id).is_ok()
                } else if e.args("EDGE_CURVE").is_some() {
                    self.edge(id).is_ok()
                } else if e.args("ORIENTED_EDGE").is_some() {
                    self.oriented_edge(id).is_ok()
                } else if e.args("EDGE_LOOP").is_some() {
                    self.edge_loop(id).is_ok()
                } else if e.components.iter().any(|c| {
                    matches!(
                        c.name.as_str(),
                        "PLANE"
                            | "CYLINDRICAL_SURFACE"
                            | "SPHERICAL_SURFACE"
                            | "CONICAL_SURFACE"
                            | "TOROIDAL_SURFACE"
                    )
                }) {
                    self.analytic_surface(id).is_ok()
                } else {
                    false
                };
                (!admitted).then_some(id)
            })
            .collect()
    }
    fn unit(&self, id: u64, active: &mut BTreeSet<u64>) -> R<f64> {
        if active.len() >= MAX_DEPTH {
            return Err(StepError::Limit);
        }
        if !active.insert(id) {
            return Err(StepError::CyclicReference(id));
        }
        let e = self.get(id)?;
        if e.args("LENGTH_UNIT").is_none() {
            return Err(StepError::UnsupportedEntity(id));
        }
        let scale = if let Some(a) = e.args("SI_UNIT") {
            if a.len() != 2 || !enum_is(&a[1], "METRE") {
                return Err(StepError::UnsupportedEntity(id));
            }
            let prefix = match &a[0] {
                Value::Omitted => 1.0,
                Value::Enum(n) => match n.as_str() {
                    "KILO" => 1e3,
                    "HECTO" => 1e2,
                    "DECA" => 1e1,
                    "DECI" => 1e-1,
                    "CENTI" => 1e-2,
                    "MILLI" => 1e-3,
                    "MICRO" => 1e-6,
                    "NANO" => 1e-9,
                    _ => return Err(StepError::UnsupportedEntity(id)),
                },
                _ => return Err(StepError::Malformed),
            };
            1000.0 * prefix
        } else if let Some(a) = e.args("CONVERSION_BASED_UNIT") {
            let m = self
                .get(reference(arg(a, 1)?)?)?
                .args("LENGTH_MEASURE_WITH_UNIT")
                .ok_or(StepError::Malformed)?;
            if m.len() != 2 {
                return Err(StepError::Malformed);
            }
            positive(measure(&m[0])?)? * self.unit(reference(&m[1])?, active)?
        } else {
            return Err(StepError::UnsupportedEntity(id));
        };
        active.remove(&id);
        positive(scale)
    }
    pub fn length_scale_mm(&self) -> R<f64> {
        let mut scale = None;
        for e in self.entities.values() {
            if let Some(a) = e.args("GLOBAL_UNIT_ASSIGNED_CONTEXT") {
                if a.len() != 1 {
                    return Err(StepError::Malformed);
                }
                let mut local = None;
                for v in list(&a[0])? {
                    let id = reference(v)?;
                    if self.get(id)?.args("LENGTH_UNIT").is_some() {
                        if local.is_some() {
                            return Err(StepError::AmbiguousUnits);
                        }
                        local = Some(self.unit(id, &mut BTreeSet::new())?);
                    }
                }
                let local = local.ok_or(StepError::AmbiguousUnits)?;
                if scale.is_some_and(|s| s != local) {
                    return Err(StepError::AmbiguousUnits);
                }
                scale = Some(local);
            }
        }
        scale.ok_or(StepError::AmbiguousUnits)
    }
    pub fn uncertainty_mm(&self) -> R<Option<f64>> {
        let mut result = None;
        for e in self.entities.values() {
            if let Some(a) = e.args("GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT") {
                if a.len() != 1 {
                    return Err(StepError::Malformed);
                }
                for v in list(&a[0])? {
                    let id = reference(v)?;
                    let m = self
                        .get(id)?
                        .args("UNCERTAINTY_MEASURE_WITH_UNIT")
                        .ok_or(StepError::UnsupportedEntity(id))?;
                    let mm = positive(
                        measure(arg(m, 0)?)?
                            * self.unit(reference(arg(m, 1)?)?, &mut BTreeSet::new())?,
                    )?;
                    if result.is_some_and(|x| x != mm) {
                        return Err(StepError::AmbiguousUnits);
                    }
                    result = Some(mm);
                }
            }
        }
        Ok(result)
    }
    fn xyz(&self, id: u64, name: &str, scale: f64) -> R<Point> {
        let e = self.get(id)?;
        if e.components.len() != 1 {
            return Err(StepError::UnsupportedEntity(id));
        }
        let a = e.args(name).ok_or(StepError::UnsupportedEntity(id))?;
        if a.len() != 2 {
            return Err(StepError::Malformed);
        }
        let p = list(&a[1])?;
        if p.len() != 3 {
            return Err(StepError::Malformed);
        }
        let q = [
            num(&p[0])? * scale,
            num(&p[1])? * scale,
            num(&p[2])? * scale,
        ];
        if q.iter().all(|x| x.is_finite()) {
            Ok(q)
        } else {
            Err(StepError::Malformed)
        }
    }
    pub fn point(&self, id: u64) -> R<Point> {
        self.xyz(id, "CARTESIAN_POINT", self.length_scale_mm()?)
    }
    pub fn placement(&self, id: u64) -> R<Placement> {
        let e = self.get(id)?;
        if e.components.len() != 1 {
            return Err(StepError::UnsupportedEntity(id));
        }
        let a = e
            .args("AXIS2_PLACEMENT_3D")
            .ok_or(StepError::UnsupportedEntity(id))?;
        if a.len() != 4 {
            return Err(StepError::Malformed);
        }
        let origin = self.point(reference(&a[1])?)?;
        let z = match &a[2] {
            Value::Omitted => [0., 0., 1.],
            v => unit_vector(self.xyz(reference(v)?, "DIRECTION", 1.)?)?,
        };
        let ref_x = match &a[3] {
            Value::Omitted if z[0].abs() > 0.9 => [0., 1., 0.],
            Value::Omitted => [1., 0., 0.],
            v => unit_vector(self.xyz(reference(v)?, "DIRECTION", 1.)?)?,
        };
        let y = unit_vector(cross(z, ref_x))?;
        let x = unit_vector(cross(y, z))?;
        Ok(Placement { origin, x, y, z })
    }
    pub fn surface_ids(&self) -> Vec<u64> {
        self.entities
            .iter()
            .filter_map(|(&id, e)| {
                e.args("B_SPLINE_SURFACE_WITH_KNOTS")
                    .is_some()
                    .then_some(id)
            })
            .collect()
    }
    pub fn curve(&self, id: u64) -> R<StepCurve> {
        let e = self.get(id)?;
        let k = e
            .args("B_SPLINE_CURVE_WITH_KNOTS")
            .ok_or(StepError::UnsupportedEntity(id))?;
        let (b, k) = if e.components.len() == 1 && k.len() == 9 {
            (&k[1..6], &k[6..])
        } else {
            validate_components(
                e,
                &[
                    "BOUNDED_CURVE",
                    "B_SPLINE_CURVE",
                    "B_SPLINE_CURVE_WITH_KNOTS",
                    "CURVE",
                    "GEOMETRIC_REPRESENTATION_ITEM",
                    "RATIONAL_B_SPLINE_CURVE",
                    "REPRESENTATION_ITEM",
                ],
                id,
            )?;
            (e.args("B_SPLINE_CURVE").ok_or(StepError::Malformed)?, k)
        };
        if b.len() != 5 || k.len() != 3 || !enum_is(&b[3], "F") || !enum_is(&b[4], "F") {
            return Err(StepError::UnsupportedEntity(id));
        }
        let axis = axis(&b[0], &k[0], &k[1])?;
        let scale = self.length_scale_mm()?;
        let poles = list(&b[1])?
            .iter()
            .map(|v| self.xyz(reference(v)?, "CARTESIAN_POINT", scale))
            .collect::<R<Vec<_>>>()?;
        if poles.len() != axis.pole_count() {
            return Err(StepError::Malformed);
        }
        let weights = if let Some(a) = e.args("RATIONAL_B_SPLINE_CURVE") {
            if a.len() != 1 {
                return Err(StepError::Malformed);
            }
            list(&a[0])?.iter().map(num).collect::<R<Vec<_>>>()?
        } else {
            vec![1.; poles.len()]
        };
        if weights.len() != poles.len() {
            return Err(StepError::Malformed);
        }
        // Lift into a tensor-product strip with a constant second parameter;
        // use the existing rational derivative evaluator, not a curve fit.
        let dummy = Axis::new(1, vec![0., 0., 1., 1.])?;
        let mut pp = poles.clone();
        pp.extend(poles);
        let mut ww = weights.clone();
        ww.extend(weights);
        Ok(StepCurve {
            surface: Surface::new(axis, dummy, pp, ww)?,
        })
    }
    pub fn surface(&self, id: u64) -> R<Surface> {
        let e = self.get(id)?;
        let k = e
            .args("B_SPLINE_SURFACE_WITH_KNOTS")
            .ok_or(StepError::UnsupportedEntity(id))?;
        let (b, k) = if e.components.len() == 1 && k.len() == 13 {
            (&k[1..8], &k[8..])
        } else {
            validate_components(
                e,
                &[
                    "BOUNDED_SURFACE",
                    "B_SPLINE_SURFACE",
                    "B_SPLINE_SURFACE_WITH_KNOTS",
                    "GEOMETRIC_REPRESENTATION_ITEM",
                    "RATIONAL_B_SPLINE_SURFACE",
                    "REPRESENTATION_ITEM",
                    "SURFACE",
                ],
                id,
            )?;
            (e.args("B_SPLINE_SURFACE").ok_or(StepError::Malformed)?, k)
        };
        if b.len() != 7 || k.len() != 5 || !b[4..7].iter().all(|x| enum_is(x, "F")) {
            return Err(StepError::UnsupportedEntity(id));
        }
        let u = axis(&b[0], &k[0], &k[2])?;
        let v = axis(&b[1], &k[1], &k[3])?;
        let nu = u.pole_count();
        let nv = v.pole_count();
        let rows = list(&b[2])?;
        if rows.len() != nu {
            return Err(StepError::Malformed);
        }
        let mut poles = vec![[0.; 3]; nu * nv];
        let mut weights = vec![1.; nu * nv];
        let scale = self.length_scale_mm()?;
        for (i, row) in rows.iter().enumerate() {
            let row = list(row)?;
            if row.len() != nv {
                return Err(StepError::Malformed);
            }
            for (j, p) in row.iter().enumerate() {
                poles[j * nu + i] = self.xyz(reference(p)?, "CARTESIAN_POINT", scale)?;
            }
        }
        if let Some(a) = e.args("RATIONAL_B_SPLINE_SURFACE") {
            if a.len() != 1 {
                return Err(StepError::Malformed);
            }
            let rows = list(&a[0])?;
            if rows.len() != nu {
                return Err(StepError::Malformed);
            }
            for (i, row) in rows.iter().enumerate() {
                let row = list(row)?;
                if row.len() != nv {
                    return Err(StepError::Malformed);
                }
                for (j, w) in row.iter().enumerate() {
                    weights[j * nu + i] = num(w)?;
                }
            }
        }
        Ok(Surface::new(u, v, poles, weights)?)
    }
}
fn validate_components(e: &Entity, allowed: &[&str], id: u64) -> R<()> {
    if e.components
        .iter()
        .any(|c| !allowed.contains(&c.name.as_str()))
    {
        return Err(StepError::UnsupportedEntity(id));
    }
    Ok(())
}
fn axis(degree: &Value, mult: &Value, knots: &Value) -> R<Axis> {
    let degree = int(degree)?;
    let m = list(mult)?;
    let k = list(knots)?;
    if m.len() != k.len() || m.len() > 269 || !(1..=12).contains(&degree) {
        return Err(StepError::Malformed);
    }
    let mut expanded = Vec::new();
    let mut previous = None;
    for (m, k) in m.iter().zip(k) {
        let n = int(m)?;
        let t = num(k)?;
        if n == 0 || n > degree + 1 || expanded.len() + n > 269 || previous.is_some_and(|p| p >= t)
        {
            return Err(StepError::Malformed);
        }
        previous = Some(t);
        expanded.extend(std::iter::repeat_n(t, n));
    }
    Ok(Axis::new(degree, expanded)?)
}
fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn unit_vector(p: Point) -> R<Point> {
    let n = p[0].hypot(p[1]).hypot(p[2]);
    if !n.is_finite() || n < 1e-12 {
        return Err(StepError::Malformed);
    }
    Ok(p.map(|x| x / n))
}
#[derive(Clone, Debug)]
pub struct Placement {
    origin: Point,
    x: Point,
    y: Point,
    z: Point,
}
impl Placement {
    pub fn transform(&self, p: Point) -> R<Point> {
        let q = std::array::from_fn(|i| {
            self.origin[i] + self.x[i] * p[0] + self.y[i] * p[1] + self.z[i] * p[2]
        });
        if q.iter().all(|x| x.is_finite()) {
            Ok(q)
        } else {
            Err(StepError::Malformed)
        }
    }
}
#[derive(Clone, Debug)]
pub struct StepCurve {
    surface: Surface,
}
impl StepCurve {
    pub fn axis(&self) -> &Axis {
        self.surface.axes().0
    }
    pub fn jet(&self, t: f64) -> R<[Point; 4]> {
        let j = self.surface.jet(t, 0.)?;
        Ok(std::array::from_fn(|i| j[i][0]))
    }
}
fn real(v: f64) -> String {
    format!("{v:.17e}").to_ascii_uppercase()
}
fn aggregate(items: impl IntoIterator<Item = String>) -> String {
    format!("({})", items.into_iter().collect::<Vec<_>>().join(","))
}
fn knots(a: &Axis) -> (String, String) {
    let mut vals: Vec<f64> = Vec::new();
    let mut mult: Vec<usize> = Vec::new();
    for &k in a.knots() {
        if vals.last() == Some(&k) {
            if let Some(n) = mult.last_mut() {
                *n += 1;
            }
        } else {
            vals.push(k);
            mult.push(1);
        }
    }
    (
        aggregate(mult.iter().map(ToString::to_string)),
        aggregate(vals.into_iter().map(real)),
    )
}
/// Deterministic geometry-only exchange; not an AP242 product or solid.
pub fn export_surface(s: &Surface) -> String {
    export_surface_weights(s, s.weights())
}

fn export_surface_weights(s: &Surface, source_weights: &[f64]) -> String {
    use std::fmt::Write as _;
    let (u, v) = s.axes();
    let nu = u.pole_count();
    let nv = v.pole_count();
    let mut out=String::from("ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('Witness X geometry only'),'2;1');\nFILE_NAME('surface.stp','',(''),(''),'WX','WX','');\nFILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));\nENDSEC;\nDATA;\n#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n#2=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1)) REPRESENTATION_CONTEXT('',''));\n");
    for (i, p) in s.poles().iter().enumerate() {
        let _ = writeln!(
            out,
            "#{}=CARTESIAN_POINT('',{});",
            i + 3,
            aggregate(p.iter().copied().map(real))
        );
    }
    let points =
        aggregate((0..nu).map(|i| aggregate((0..nv).map(|j| format!("#{}", 3 + j * nu + i)))));
    let weights =
        aggregate((0..nu).map(|i| aggregate((0..nv).map(|j| real(source_weights[j * nu + i])))));
    let (um, uk) = knots(u);
    let (vm, vk) = knots(v);
    let _=writeln!(out,"#{}=(BOUNDED_SURFACE() B_SPLINE_SURFACE({},{},{},.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS({um},{vm},{uk},{vk},.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE({weights}) REPRESENTATION_ITEM('') SURFACE());",3+nu*nv,u.degree(),v.degree(),points);
    out.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    out
}
