//! Bounded original native whole-material AP242 BREP_WITH_VOIDS.
//! Existing strict edited positive shell writer/readback owns all actual
//! surface, trim, rational edge and sewing proof. This module composes
//! only those verified closed-shell geometry dependencies; no standalone
//! material product is emitted for a void. The signed native forest
//! validator proves strict nonintersecting nesting before and after.
use super::{
    edited_shell::{edge_tolerance, export_edited_shell_with_tolerance},
    products::write_entity,
    refs, Writer,
};
use crate::{
    brep_boolean::NativeBooleanSourceFace,
    sewing::NativeHoledTrimShell,
    shell_boolean::{
        flipped, measure_shell, CompoundBooleanError, NativeSolid, ShellBooleanError,
        ShellBooleanOptions,
    },
    step::{list, real, reference, Schema, StepError, StepFile, Value},
    Error,
};
use std::collections::{BTreeMap, BTreeSet};

const STRICT_MM: f64 = 1e-6;
const MAX_VOIDS: usize = 16;

#[derive(Clone, Debug, PartialEq)]
pub enum EditedVoidStepError {
    Step(StepError),
    SignedTopology(CompoundBooleanError),
    BoundaryInventory,
    OrientationRecord { entity: u64 },
    BoundaryMismatch { source_shell: usize },
}
impl std::fmt::Display for EditedVoidStepError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "edited native solid with voids STEP: {self:?}")
    }
}
impl std::error::Error for EditedVoidStepError {}
impl From<StepError> for EditedVoidStepError {
    fn from(e: StepError) -> Self {
        Self::Step(e)
    }
}
impl From<Error> for EditedVoidStepError {
    fn from(e: Error) -> Self {
        Self::Step(e.into())
    }
}
impl From<CompoundBooleanError> for EditedVoidStepError {
    fn from(e: CompoundBooleanError) -> Self {
        Self::SignedTopology(e)
    }
}
impl From<ShellBooleanError> for EditedVoidStepError {
    fn from(e: ShellBooleanError) -> Self {
        Self::SignedTopology(e.into())
    }
}
type Result<T> = std::result::Result<T, EditedVoidStepError>;

#[derive(Clone, Debug)]
pub struct EditedVoidBoundaryMap {
    /// Boundary index in the actual original native material solid.
    pub source_shell_index: usize,
    pub closed_shell_id: u64,
    /// The inward material use of a positively serialized source shell.
    pub orientation_id: Option<u64>,
    pub faces: BTreeMap<u64, u64>,
    pub edges: BTreeMap<u64, u64>,
    pub vertices: BTreeMap<u64, u64>,
    pub pcurves: BTreeMap<(u64, u64), u64>,
}
#[derive(Clone, Debug)]
pub struct EditedSolidWithVoidsExport {
    pub text: String,
    pub solid_id: u64,
    /// Outer first, then original inward boundaries in original index order.
    pub boundaries: Vec<EditedVoidBoundaryMap>,
    pub max_edge_bound_mm: f64,
    /// STEP face ID to immediate original Boolean operand and face.
    pub source_faces: BTreeMap<u64, NativeBooleanSourceFace>,
    /// STEP face ID to immediate original Boolean operand shell index.
    pub source_shells: BTreeMap<u64, usize>,
}
fn options(tol: f64) -> Result<ShellBooleanOptions> {
    Ok(ShellBooleanOptions {
        tolerance_mm: edge_tolerance(tol)?,
        ..ShellBooleanOptions::default()
    })
}
fn ordered_indices(s: &NativeSolid) -> Result<Vec<usize>> {
    if !(2..=MAX_VOIDS + 1).contains(&s.shells().len()) {
        return Err(EditedVoidStepError::BoundaryInventory);
    }
    let mut outer = None;
    let mut inward = Vec::new();
    for (i, shell) in s.shells().iter().enumerate() {
        let m = measure_shell(shell)?;
        if !m.volume_mm3.is_finite()
            || !m.volume_estimated_error_mm3.is_finite()
            || m.volume_mm3.abs() <= m.volume_estimated_error_mm3
        {
            return Err(EditedVoidStepError::BoundaryInventory);
        }
        if m.volume_mm3 > 0. {
            if outer.replace(i).is_some() {
                return Err(EditedVoidStepError::BoundaryInventory);
            }
        } else {
            inward.push(i);
        }
    }
    let outer = outer.ok_or(EditedVoidStepError::BoundaryInventory)?;
    if inward.is_empty() {
        return Err(EditedVoidStepError::BoundaryInventory);
    }
    Ok(std::iter::once(outer).chain(inward).collect())
}
struct PositiveBoundary {
    original_index: usize,
    inward: bool,
    positive: NativeHoledTrimShell,
}
struct PreparedBoundary {
    map: EditedVoidBoundaryMap,
    offset: u64,
    /// Strictly re-read standalone positive geometry, reversed only
    /// in memory when used as an inward material boundary.
    expected: NativeHoledTrimShell,
}
fn writer(tol: f64) -> Writer {
    let mut w=Writer{text:"ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('Witness X native edited material with voids'),'2;1');\nFILE_NAME('edited-voids.stp','1970-01-01T00:00:00',(''),(''),'Witness X','Witness X','');\nFILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));\nENDSEC;\nDATA;\n#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n#2=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));\n#3=(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT());\n#4=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#6)) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#3)) REPRESENTATION_CONTEXT('',''));\n#5=PARAMETRIC_REPRESENTATION_CONTEXT('','');\n#6=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.000001),#1,'distance_accuracy_value','');\n".into(),next:6};
    // Use the same geometry context convention as the existing writer
    // (the independently copied pcurve contexts remain source-owned).
    if tol != STRICT_MM {
        w.text = w.text.replace(
            "LENGTH_MEASURE(0.000001)",
            &format!("LENGTH_MEASURE({})", real(tol)),
        );
    }
    w
}
/// Copy only validated CLOSED_SHELL geometry dependency closures. The
/// old positive-shell writer is unchanged, and none of its standalone
/// MANIFOLD_SOLID_BREP/product records are copied into a void.
fn compose_positive_boundaries(
    input: &[PositiveBoundary],
    tol: f64,
) -> Result<(String, u64, Vec<PreparedBoundary>, f64)> {
    let mut w = writer(tol);
    let mut prepared = Vec::new();
    let mut voids = Vec::new();
    let mut outer = None;
    let mut max = 0_f64;
    for b in input {
        let export = export_edited_shell_with_tolerance(&b.positive, tol)?;
        let source = StepFile::parse(&export.text)?;
        let solid = source
            .entity(export.solid_id)?
            .simple("MANIFOLD_SOLID_BREP", 2)?;
        let sid = reference(&solid[1], export.solid_id)?;
        let mut closure = BTreeSet::new();
        source.collect_dependencies(sid, &mut BTreeSet::new(), &mut closure)?;
        let offset = w.next;
        for id in closure {
            let e = source.entity(id)?;
            if e.component("MANIFOLD_SOLID_BREP").is_some()
                || e.component("BREP_WITH_VOIDS").is_some()
                || e.component("PRODUCT").is_some()
            {
                return Err(EditedVoidStepError::BoundaryInventory);
            }
            write_entity(&mut w, e, offset);
        }
        w.next = offset
            .checked_add(*source.entities.keys().next_back().ok_or(StepError::Limit)?)
            .ok_or(StepError::Limit)?;
        let closed_shell_id = sid + offset;
        let orientation_id = if b.inward {
            let oid = w.add(format!(
                "ORIENTED_CLOSED_SHELL('',*,#{closed_shell_id},.F.)"
            ));
            voids.push(oid);
            Some(oid)
        } else {
            if outer.replace(closed_shell_id).is_some() {
                return Err(EditedVoidStepError::BoundaryInventory);
            }
            None
        };
        let map = |m: BTreeMap<u64, u64>| m.into_iter().map(|(k, v)| (k, v + offset)).collect();
        let expected = source.edited_native_shell_with_tolerance(export.solid_id, tol)?;
        let expected = if b.inward {
            flipped(&expected, tol)?
        } else {
            expected
        };
        prepared.push(PreparedBoundary {
            map: EditedVoidBoundaryMap {
                source_shell_index: b.original_index,
                closed_shell_id,
                orientation_id,
                faces: map(export.faces),
                edges: map(export.edges),
                vertices: map(export.vertices),
                pcurves: export
                    .pcurves
                    .into_iter()
                    .map(|(k, v)| (k, v + offset))
                    .collect(),
            },
            offset,
            expected,
        });
        max = max.max(export.max_edge_bound_mm);
    }
    let outer = outer.ok_or(EditedVoidStepError::BoundaryInventory)?;
    if !(1..=MAX_VOIDS).contains(&voids.len()) {
        return Err(EditedVoidStepError::BoundaryInventory);
    }
    let solid_id = w.add(format!(
        "BREP_WITH_VOIDS('Witness X edited material',#{outer},({}))",
        refs(voids)
    ));
    let rep = w.add(format!(
        "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{solid_id}),#4)"
    ));
    let ac = w.add("APPLICATION_CONTEXT('managed model based 3d engineering')".into());
    let pc = w.add(format!("PRODUCT_CONTEXT('',#{ac},'mechanical')"));
    let pr = w.add(format!(
        "PRODUCT('WX-EDITED-VOIDS','Witness X edited material','',(#{pc}))"
    ));
    let pf = w.add(format!("PRODUCT_DEFINITION_FORMATION('1','',#{pr})"));
    let dc = w.add(format!(
        "PRODUCT_DEFINITION_CONTEXT('part definition',#{ac},'design')"
    ));
    let pd = w.add(format!("PRODUCT_DEFINITION('design','',#{pf},#{dc})"));
    let pds = w.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{pd})"));
    w.add(format!("SHAPE_DEFINITION_REPRESENTATION(#{pds},#{rep})"));
    w.text.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    Ok((w.text, solid_id, prepared, max))
}
fn reindexed_equal(
    expected: &NativeHoledTrimShell,
    actual: &NativeHoledTrimShell,
    offset: u64,
) -> bool {
    if (
        expected.genus(),
        expected.euler_characteristic(),
        expected.vertex_count(),
        expected.edges().len(),
        expected.faces().len(),
    ) != (
        actual.genus(),
        actual.euler_characteristic(),
        actual.vertex_count(),
        actual.edges().len(),
        actual.faces().len(),
    ) {
        return false;
    }
    expected.faces().iter().all(|a| {
        actual
            .faces()
            .iter()
            .find(|b| b.id == a.id + offset)
            .is_some_and(|b| {
                a.region == b.region
                    && a.reversed == b.reversed
                    && a.arcs.len() == b.arcs.len()
                    && a.arcs.iter().zip(&b.arcs).all(|(x, y)| {
                        x.edge_id + offset == y.edge_id
                            && x.vertices.map(|v| v + offset) == y.vertices
                    })
            })
    })
}
/// Export exactly one native material body with strictly nested inward
/// closed cavities. The old single-shell API and standalone inward shell
/// refusal remain unchanged.
pub fn export_edited_solid_with_voids(s: &NativeSolid) -> Result<EditedSolidWithVoidsExport> {
    export_edited_solid_with_voids_with_tolerance(s, STRICT_MM)
}
pub fn export_edited_solid_with_voids_with_tolerance(
    s: &NativeSolid,
    tol: f64,
) -> Result<EditedSolidWithVoidsExport> {
    let o = options(tol)?;
    let order = ordered_indices(s)?;
    NativeSolid::from_signed_shells(s.shells().to_vec(), o)?;
    let boundaries = order
        .iter()
        .enumerate()
        .map(|(i, &index)| {
            let inward = i != 0;
            let positive = if inward {
                flipped(&s.shells()[index], tol)?
            } else {
                s.shells()[index].clone()
            };
            Ok(PositiveBoundary {
                original_index: index,
                inward,
                positive,
            })
        })
        .collect::<Result<Vec<_>>>()?;
    let (text, solid_id, prepared, max_edge_bound_mm) =
        compose_positive_boundaries(&boundaries, tol)?;
    let read =
        StepFile::parse(&text)?.edited_native_solid_with_voids_with_tolerance(solid_id, tol)?;
    if read.shells().len() != prepared.len() {
        return Err(EditedVoidStepError::BoundaryInventory);
    }
    let mut source_faces = BTreeMap::new();
    let mut source_shells = BTreeMap::new();
    for (p, q) in prepared.iter().zip(read.shells()) {
        if !reindexed_equal(&p.expected, q, p.offset) {
            return Err(EditedVoidStepError::BoundaryMismatch {
                source_shell: p.map.source_shell_index,
            });
        }
        for (&native, &step) in &p.map.faces {
            let face = s.face_source(p.map.source_shell_index, native).ok_or(
                EditedVoidStepError::BoundaryMismatch {
                    source_shell: p.map.source_shell_index,
                },
            )?;
            let shell = s
                .face_source_shell(p.map.source_shell_index, native)
                .ok_or(EditedVoidStepError::BoundaryMismatch {
                    source_shell: p.map.source_shell_index,
                })?;
            source_faces.insert(step, face);
            source_shells.insert(step, shell);
        }
    }
    Ok(EditedSolidWithVoidsExport {
        text,
        solid_id,
        boundaries: prepared.into_iter().map(|p| p.map).collect(),
        max_edge_bound_mm,
        source_faces,
        source_shells,
    })
}

impl StepFile {
    pub fn edited_native_solid_with_voids(&self, id: u64) -> Result<NativeSolid> {
        self.edited_native_solid_with_voids_with_tolerance(id, STRICT_MM)
    }
    pub fn edited_native_solid_with_voids_with_tolerance(
        &self,
        id: u64,
        tol: f64,
    ) -> Result<NativeSolid> {
        let o = options(tol)?;
        if self.schema() != Schema::Ap242 || self.length_scale_mm()? != 1. {
            return Err(StepError::Geometry(Error::ConstraintViolation).into());
        }
        self.validate_dependencies(id)?;
        let solid = self.entity(id)?.simple("BREP_WITH_VOIDS", 3)?;
        let outer = reference(&solid[1], id)?;
        let voids = list(&solid[2], id)?;
        if !(1..=MAX_VOIDS).contains(&voids.len()) {
            return Err(EditedVoidStepError::BoundaryInventory);
        }
        let mut ids = BTreeSet::from([outer]);
        let mut wrappers = BTreeSet::new();
        let mut shells = vec![self.read_edited_closed_shell(outer, tol)?];
        for v in voids {
            let oid = reference(v, id)?;
            if !wrappers.insert(oid) {
                return Err(EditedVoidStepError::BoundaryInventory);
            }
            let o = self.entity(oid)?.simple("ORIENTED_CLOSED_SHELL", 4)?;
            if o[1] != Value::Derived || o[3] != Value::Enum("F".into()) {
                return Err(EditedVoidStepError::OrientationRecord { entity: oid });
            }
            let sid = reference(&o[2], oid)?;
            if !ids.insert(sid) {
                return Err(EditedVoidStepError::BoundaryInventory);
            }
            let positive = self.read_edited_closed_shell(sid, tol)?;
            shells.push(flipped(&positive, tol)?);
        }
        Ok(NativeSolid::from_signed_shells(shells, o)?)
    }
}

#[cfg(test)]
#[path = "edited_voids_malformed.rs"]
mod malformed;
