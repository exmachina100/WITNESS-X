//! Bounded ISO 10303-21 geometry-level STEP foundation.
//! No general product, B-rep, pcurve, assembly or AP conformance claim.
use crate::nurbs::{Axis, IsoCurve, Surface};
use crate::{cross, norm, Error, Point};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::sync::Arc;

mod analytic_edges;
mod graph_lens;
mod sweep_sheet;
pub use graph_lens::LegacyCurvedGraphProductBrep;
pub use graph_lens::{
    export_crossing_difference_wedge, export_graph_wedge, CrossingDifferenceWedgeStepExport,
    GraphWedgeStepImport,
};
pub use graph_lens::{
    export_edited_assembly, AssemblyOccurrence, AssemblyOccurrenceSpec, AssemblyPlacement,
    EditedAssembly,
};
pub use graph_lens::{
    export_edited_products, EditedProduct, EditedProductIdentity, EditedProductSpec,
    EditedProductsExport,
};
pub use graph_lens::{
    export_edited_shell, export_edited_shell_with_tolerance, export_edited_solid,
    EditedShellStepExport,
};
pub use graph_lens::{
    export_edited_solid_with_voids, export_edited_solid_with_voids_with_tolerance,
    EditedSolidWithVoidsExport, EditedVoidBoundaryMap, EditedVoidStepError,
};
pub use graph_lens::{
    export_fused_graph_slab, export_graph_lens, export_graph_slab, FusedGraphSlabStepExport,
    FusedGraphSlabStepImport, GraphLensStepExport, SlabSourceStepId,
};
pub use graph_lens::{
    export_graph_ellipse_lens, GraphEllipseLensStepExport, GraphEllipseLensStepImport,
};
pub use graph_lens::{
    export_graph_ellipse_slab_boolean, AnnularGraphStepExport, AnnularGraphStepImport,
    AnnularSourceStepFace,
};
pub use graph_lens::{
    export_mapped_graph_products, GraphProductPlacement, MappedGraphProduct,
    MappedGraphProductExport, MappedGraphProductIdentity, MappedGraphProductSpec,
};
pub use graph_lens::{
    export_nested_edited_assembly, export_rigid_nested_edited_assembly, AssemblyDefinition,
    AssemblyDefinitionSpec, AssemblyTarget, NestedEditedAssembly, NestedOccurrence,
    NestedOccurrenceSpec, RigidAssemblyPlacement, WorldInstance,
};
pub use graph_lens::{export_rational_torus, RationalTorusStepImport};
pub use graph_lens::{
    export_variable_clipped_offset, VariableClippedStepExport, VariableClippedStepImport,
    VariableClippedStepProvenance,
};
pub use sweep_sheet::{
    export_rational_sweep_sheet_products, SweepSheetProduct, SweepSheetProductSpec,
    SweepSheetStepExport,
};
mod legacy_product;
pub use legacy_product::{LegacyFormationSource, LegacyProductBrep, LegacyProductIdentity};
mod occurrence_presentation;
pub use occurrence_presentation::{
    export_styled_rigid_nested_edited_assembly, OccurrenceOverrideSpec, OccurrenceOverrideTarget,
    PartDefinitionStyleSpec, StepAssemblyInstance, StepAssemblyPresentation, StepColorSource,
    StepOccurrenceKey, StepOccurrenceStyleEncoding, StepOccurrenceStyleOverride, StepResolvedColor,
    StyledRigidAssemblyExport, StyledRigidAssemblySpec,
};
mod presentation;
pub use presentation::{
    export_styled_edited_shell, FaceColorSpec, LayerSpec, StepColor, StepColorRgb,
    StepLayerAssignment, StepPredefinedColor, StepPresentationMetadata, StepPresentationTargetKind,
    StepStyledItem, StepSurfaceSide, StyledEditedShellStepExport, StyledShellSpec,
};
mod external_analytic;
pub use external_analytic::{
    export_external_analytic_solid, ExternalAnalyticFace, ExternalAnalyticFaceSupport,
    ExternalAnalyticReport, ExternalAnalyticSolid, ExternalAnalyticSolidKind,
    ExternalSolidLocation,
};
mod external_editable_bridge;
pub use external_editable_bridge::{
    ExternalEdgeProvenance, ExternalEditableBridgeError, ExternalEditableProvenance,
    ExternalEditableSolid, ExternalFaceProvenance, ExternalVertexProvenance,
};
mod semantic_pmi;
pub use semantic_pmi::{
    export_ap242_with_semantic_pmi, BilateralToleranceSpec, DimensionSpec, DimensionTargetSpec,
    GeometricToleranceSpec, SemanticPmiExport, SemanticPmiExportSpec, ShapeAspectSpec,
    StepBilateralTolerance, StepDimensionKind, StepGeometricTolerance, StepGeometricToleranceKind,
    StepPmiMeasureKind, StepPmiTarget, StepPmiTargetKind, StepSemanticDimension, StepSemanticPmi,
    StepShapeAspect,
};
mod selection;
mod unified;
pub use analytic_edges::{
    export_box, export_orthogonal, AnalyticCurve, AnalyticSurface, CircularPlanarArcSource,
    CircularPlanarStepFace, MultiCircularPlanarStepFace, NurbsStepFace, NurbsStepPcurve,
    OrientedStepEdge, PlanarStepEdge, PlanarStepFace, PlanarStepShell, StepEdge, StepEdgeLoop,
    StepFaceEdgeUse, StepSeamReport, StepShellEdge, StepShellFace, StepVertex,
    TopologicalStepShell,
};
pub use selection::StepSelection;
pub use unified::*;

const MAX_BYTES: usize = 16 * 1024 * 1024;
const MAX_ENTITIES: usize = 100_000;
const MAX_VALUES: usize = 1_000_000;
const MAX_DEPTH: usize = 32;

#[derive(Clone, Debug, PartialEq)]
pub enum Value {
    Integer(i64),
    Real(f64),
    Text(String),
    Enum(String),
    Ref(u64),
    Omitted,
    Derived,
    List(Vec<Value>),
    Typed(String, Vec<Value>),
}

#[derive(Clone, Debug, PartialEq)]
pub struct Component {
    pub name: String,
    pub args: Vec<Value>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Entity {
    pub id: u64,
    pub components: Vec<Component>,
}

impl Entity {
    pub fn component(&self, name: &str) -> Option<&[Value]> {
        self.components
            .iter()
            .find(|c| c.name == name)
            .map(|c| c.args.as_slice())
    }

    pub(crate) fn args(&self, name: &str) -> Option<&[Value]> {
        self.component(name)
    }

    fn simple(&self, name: &str, count: usize) -> Result<&[Value], StepError> {
        let a = self
            .component(name)
            .ok_or(StepError::UnsupportedEntity(self.id))?;
        if self.components.len() != 1 || a.len() != count {
            return Err(StepError::InvalidEntity(self.id));
        }
        Ok(a)
    }

    fn references(&self) -> Vec<u64> {
        fn collect(value: &Value, out: &mut Vec<u64>) {
            match value {
                Value::Ref(id) => out.push(*id),
                Value::List(v) | Value::Typed(_, v) => {
                    for x in v {
                        collect(x, out);
                    }
                }
                _ => {}
            }
        }
        let mut out = Vec::new();
        for c in &self.components {
            for v in &c.args {
                collect(v, &mut out);
            }
        }
        out
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Schema {
    Ap242,
    Ap203,
    Ap214,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StepError {
    Syntax(usize),
    Limit,
    DuplicateId(u64),
    MissingReference(u64),
    CyclicReference(u64),
    UnsupportedSchema,
    UnsupportedEntity(u64),
    InvalidEntity(u64),
    AmbiguousUnits,
    Geometry(Error),
}

impl From<Error> for StepError {
    fn from(error: Error) -> Self {
        Self::Geometry(error)
    }
}

struct Parser<'a> {
    bytes: &'a [u8],
    pos: usize,
    values: usize,
    max_args: usize,
    schema_text: bool,
}

impl Parser<'_> {
    fn syntax(&self) -> StepError {
        StepError::Syntax(self.pos)
    }

    fn skip(&mut self) -> Result<(), StepError> {
        loop {
            while self
                .bytes
                .get(self.pos)
                .is_some_and(u8::is_ascii_whitespace)
            {
                self.pos += 1;
            }
            if self.bytes[self.pos..].starts_with(b"/*") {
                self.pos += 2;
                let n = self.bytes[self.pos..]
                    .windows(2)
                    .position(|x| x == b"*/")
                    .ok_or_else(|| self.syntax())?;
                self.pos += n + 2;
            } else {
                return Ok(());
            }
        }
    }

    fn peek(&mut self) -> Result<Option<u8>, StepError> {
        self.skip()?;
        Ok(self.bytes.get(self.pos).copied())
    }

    fn expect(&mut self, byte: u8) -> Result<(), StepError> {
        if self.peek()? != Some(byte) {
            return Err(self.syntax());
        }
        self.pos += 1;
        Ok(())
    }

    fn string_at(&self, a: usize, b: usize) -> Result<String, StepError> {
        Ok(std::str::from_utf8(&self.bytes[a..b])
            .map_err(|_| self.syntax())?
            .to_owned())
    }

    fn word(&mut self) -> Result<String, StepError> {
        self.skip()?;
        let start = self.pos;
        if !self.bytes.get(self.pos).is_some_and(u8::is_ascii_uppercase) {
            return Err(self.syntax());
        }
        while self.bytes.get(self.pos).is_some_and(|b| {
            b.is_ascii_uppercase() || b.is_ascii_digit() || *b == b'_' || *b == b'-'
        }) {
            self.pos += 1;
        }
        self.string_at(start, self.pos)
    }

    fn keyword(&mut self, expected: &str) -> Result<(), StepError> {
        if self.word()? != expected {
            return Err(self.syntax());
        }
        self.expect(b';')
    }

    fn id(&mut self) -> Result<u64, StepError> {
        self.expect(b'#')?;
        let start = self.pos;
        while self.bytes.get(self.pos).is_some_and(u8::is_ascii_digit) {
            self.pos += 1;
        }
        let id = self
            .string_at(start, self.pos)?
            .parse::<u64>()
            .map_err(|_| self.syntax())?;
        if id == 0 {
            return Err(self.syntax());
        }
        Ok(id)
    }

    fn text(&mut self) -> Result<Value, StepError> {
        self.expect(b'\'')?;
        let mut out = String::new();
        loop {
            let b = *self.bytes.get(self.pos).ok_or_else(|| self.syntax())?;
            self.pos += 1;
            if b == b'\'' {
                if self.bytes.get(self.pos) == Some(&b'\'') {
                    out.push('\'');
                    self.pos += 1;
                } else {
                    return Ok(Value::Text(out));
                }
            } else {
                // Preserve ASCII escape sequences literally; no Unicode
                // code-page interpretation or metadata translation is claimed.
                // OCCT wraps its FILE_SCHEMA OID across a physical line.
                // Header schema text alone may contain CR/LF; do not relax
                // DATA string validation or the ordinary header fields.
                if self.schema_text && matches!(b, b'\r' | b'\n') {
                    out.push(' ');
                } else {
                    if !(32..=126).contains(&b) {
                        return Err(self.syntax());
                    }
                    out.push(char::from(b));
                }
            }
        }
    }

    fn digits(&mut self) -> usize {
        let start = self.pos;
        while self.bytes.get(self.pos).is_some_and(u8::is_ascii_digit) {
            self.pos += 1;
        }
        self.pos - start
    }

    fn number(&mut self) -> Result<Value, StepError> {
        let start = self.pos;
        if matches!(self.bytes.get(self.pos), Some(b'+' | b'-')) {
            self.pos += 1;
        }
        let mut digits = self.digits();
        let mut real = false;
        if self.bytes.get(self.pos) == Some(&b'.') {
            self.pos += 1;
            digits += self.digits();
            real = true;
        }
        if digits == 0 {
            return Err(self.syntax());
        }
        if matches!(self.bytes.get(self.pos), Some(b'E' | b'e')) {
            self.pos += 1;
            real = true;
            if matches!(self.bytes.get(self.pos), Some(b'+' | b'-')) {
                self.pos += 1;
            }
            if self.digits() == 0 {
                return Err(self.syntax());
            }
        }
        let token = self.string_at(start, self.pos)?;
        if real {
            let x = token.parse::<f64>().map_err(|_| self.syntax())?;
            if !x.is_finite()
                || (x == 0.0
                    && token
                        .split(['E', 'e'])
                        .next()
                        .is_some_and(|s| s.bytes().any(|b| matches!(b, b'1'..=b'9'))))
            {
                return Err(self.syntax());
            }
            Ok(Value::Real(x))
        } else {
            Ok(Value::Integer(token.parse().map_err(|_| self.syntax())?))
        }
    }

    fn args(&mut self, depth: usize) -> Result<Vec<Value>, StepError> {
        if depth > MAX_DEPTH {
            return Err(StepError::Limit);
        }
        self.expect(b'(')?;
        let mut out = Vec::new();
        if self.peek()? == Some(b')') {
            self.pos += 1;
            return Ok(out);
        }
        loop {
            out.push(self.value(depth + 1)?);
            self.max_args = self.max_args.max(out.len());
            match self.peek()? {
                Some(b',') => self.pos += 1,
                Some(b')') => {
                    self.pos += 1;
                    return Ok(out);
                }
                _ => return Err(self.syntax()),
            }
        }
    }

    fn value(&mut self, depth: usize) -> Result<Value, StepError> {
        self.values += 1;
        if depth > MAX_DEPTH || self.values > MAX_VALUES {
            return Err(StepError::Limit);
        }
        match self.peek()? {
            Some(b'(') => Ok(Value::List(self.args(depth)?)),
            Some(b'\'') => self.text(),
            Some(b'#') => Ok(Value::Ref(self.id()?)),
            Some(b'$') => {
                self.pos += 1;
                Ok(Value::Omitted)
            }
            Some(b'*') => {
                self.pos += 1;
                Ok(Value::Derived)
            }
            Some(b'.')
                if self
                    .bytes
                    .get(self.pos + 1)
                    .is_some_and(u8::is_ascii_uppercase) =>
            {
                self.pos += 1;
                let name = self.word()?;
                self.expect(b'.')?;
                Ok(Value::Enum(name))
            }
            Some(b'0'..=b'9' | b'+' | b'-' | b'.') => self.number(),
            Some(b'A'..=b'Z') => {
                let name = self.word()?;
                Ok(Value::Typed(name, self.args(depth)?))
            }
            _ => Err(self.syntax()),
        }
    }

    fn component(&mut self) -> Result<Component, StepError> {
        let name = self.word()?;
        let args = self.args(0)?;
        Ok(Component { name, args })
    }

    fn entity(&mut self) -> Result<Entity, StepError> {
        let id = self.id()?;
        self.expect(b'=')?;
        let mut components = Vec::new();
        if self.peek()? == Some(b'(') {
            self.pos += 1;
            while self.peek()? != Some(b')') {
                if components.len() >= 64 {
                    return Err(StepError::Limit);
                }
                let c = self.component()?;
                if components.iter().any(|x: &Component| x.name == c.name) {
                    return Err(StepError::InvalidEntity(id));
                }
                components.push(c);
            }
            self.expect(b')')?;
            if components.len() < 2 {
                return Err(StepError::InvalidEntity(id));
            }
        } else {
            components.push(self.component()?);
        }
        self.expect(b';')?;
        Ok(Entity { id, components })
    }
}

#[derive(Debug)]
pub struct StepFile {
    schema: Schema,
    schema_name: String,
    entities: Arc<BTreeMap<u64, Entity>>,
    source_bytes: usize,
    max_args: usize,
    strict_header: bool,
}

fn schema_of(args: &[Value]) -> Result<(Schema, String), StepError> {
    let [Value::List(names)] = args else {
        return Err(StepError::UnsupportedSchema);
    };
    let [Value::Text(name)] = names.as_slice() else {
        return Err(StepError::UnsupportedSchema);
    };
    let base = name
        .split_ascii_whitespace()
        .next()
        .ok_or(StepError::UnsupportedSchema)?;
    let schema = match base {
        // OCCT 7.8 emits the dotted identifier with its ISO OID.
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF"
        | "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF." => Ok(Schema::Ap242),
        "CONFIG_CONTROL_DESIGN"
        | "AP203_CONFIGURATION_CONTROLLED_3D_DESIGN_OF_MECHANICAL_PARTS_AND_ASSEMBLIES_MIM_LF" => {
            Ok(Schema::Ap203)
        }
        "AUTOMOTIVE_DESIGN" => Ok(Schema::Ap214),
        _ => Err(StepError::UnsupportedSchema),
    }?;
    Ok((schema, name.clone()))
}

impl StepFile {
    /// Parse a bounded ASCII, single DATA section Part 21 file.
    /// Unknown records are preserved, not interpreted as native geometry.
    /// References must exist; cyclic dependency traversal is a separate
    /// explicit operation because unrelated STEP graphs can contain cycles.
    pub fn parse(text: &str) -> Result<Self, StepError> {
        if text.len() > MAX_BYTES {
            return Err(StepError::Limit);
        }
        if !text.is_ascii() {
            return Err(StepError::Syntax(0));
        }
        let mut p = Parser {
            bytes: text.as_bytes(),
            pos: 0,
            values: 0,
            max_args: 0,
            schema_text: false,
        };
        p.keyword("ISO-10303-21")?;
        p.keyword("HEADER")?;
        let mut header = BTreeSet::new();
        let mut header_order = Vec::new();
        let mut schema = None;
        loop {
            let name = p.word()?;
            if name == "ENDSEC" {
                p.expect(b';')?;
                break;
            }
            if !header.insert(name.clone()) {
                return Err(p.syntax());
            }
            header_order.push(name.clone());
            p.schema_text = name == "FILE_SCHEMA";
            let args = p.args(0)?;
            p.schema_text = false;
            p.expect(b';')?;
            match name.as_str() {
                "FILE_SCHEMA" => schema = Some(schema_of(&args)?),
                "FILE_DESCRIPTION" if args.len() == 2 => {}
                "FILE_NAME" if args.len() == 7 => {}
                _ => return Err(p.syntax()),
            }
        }
        if !header.contains("FILE_DESCRIPTION") || !header.contains("FILE_NAME") {
            return Err(p.syntax());
        }
        let (schema, schema_name) = schema.ok_or(StepError::UnsupportedSchema)?;
        p.keyword("DATA")?;
        let mut entities = BTreeMap::new();
        while p.peek()? == Some(b'#') {
            if entities.len() >= MAX_ENTITIES {
                return Err(StepError::Limit);
            }
            let entity = p.entity()?;
            let id = entity.id;
            if entities.insert(id, entity).is_some() {
                return Err(StepError::DuplicateId(id));
            }
        }
        p.keyword("ENDSEC")?;
        p.keyword("END-ISO-10303-21")?;
        if p.peek()?.is_some() {
            return Err(p.syntax());
        }
        let out = Self {
            schema,
            schema_name,
            entities: Arc::new(entities),
            source_bytes: text.len(),
            max_args: p.max_args,
            strict_header: header_order == ["FILE_DESCRIPTION", "FILE_NAME", "FILE_SCHEMA"],
        };
        for entity in out.entities.values() {
            for id in entity.references() {
                out.entity(id)?;
            }
        }
        Ok(out)
    }

    pub fn schema(&self) -> Schema {
        self.schema
    }
    pub fn entity(&self, id: u64) -> Result<&Entity, StepError> {
        self.entities
            .get(&id)
            .ok_or(StepError::MissingReference(id))
    }

    /// Bounded dependency validation for a selected geometry root.
    pub fn validate_dependencies(&self, id: u64) -> Result<(), StepError> {
        self.collect_dependencies(id, &mut BTreeSet::new(), &mut BTreeSet::new())
    }

    fn collect_dependencies(
        &self,
        id: u64,
        active: &mut BTreeSet<u64>,
        done: &mut BTreeSet<u64>,
    ) -> Result<(), StepError> {
        if done.contains(&id) {
            return Ok(());
        }
        if active.contains(&id) {
            return Err(StepError::CyclicReference(id));
        }
        if active.len() >= 64 {
            return Err(StepError::Limit);
        }
        active.insert(id);
        for r in self.entity(id)?.references() {
            self.collect_dependencies(r, active, done)?;
        }
        active.remove(&id);
        done.insert(id);
        Ok(())
    }

    /// Inventory of records outside the implemented geometry/context profile.
    /// Presence of a known component is not proof of valid geometry.
    pub fn untranslated_entity_ids(&self) -> Vec<u64> {
        const KNOWN: &[&str] = &[
            "CARTESIAN_POINT",
            "PLANE",
            "CYLINDRICAL_SURFACE",
            "CONICAL_SURFACE",
            "SPHERICAL_SURFACE",
            "TOROIDAL_SURFACE",
            "VECTOR",
            "LINE",
            "CIRCLE",
            "ELLIPSE",
            "VERTEX_POINT",
            "EDGE_CURVE",
            "ORIENTED_EDGE",
            "EDGE_LOOP",
            "PCURVE",
            "SURFACE_CURVE",
            "DEFINITIONAL_REPRESENTATION",
            "FACE_BOUND",
            "FACE_OUTER_BOUND",
            "ADVANCED_FACE",
            "OPEN_SHELL",
            "CLOSED_SHELL",
            "MANIFOLD_SOLID_BREP",
            "BREP_WITH_VOIDS",
            "ORIENTED_CLOSED_SHELL",
            "DIRECTION",
            "AXIS2_PLACEMENT_3D",
            "BOUNDED_CURVE",
            "CURVE",
            "B_SPLINE_CURVE",
            "B_SPLINE_CURVE_WITH_KNOTS",
            "RATIONAL_B_SPLINE_CURVE",
            "BOUNDED_SURFACE",
            "SURFACE",
            "B_SPLINE_SURFACE",
            "B_SPLINE_SURFACE_WITH_KNOTS",
            "RATIONAL_B_SPLINE_SURFACE",
            "REPRESENTATION_ITEM",
            "GEOMETRIC_REPRESENTATION_ITEM",
            "LENGTH_UNIT",
            "NAMED_UNIT",
            "SI_UNIT",
            "CONVERSION_BASED_UNIT",
            "LENGTH_MEASURE_WITH_UNIT",
            "MEASURE_WITH_UNIT",
            "DIMENSIONAL_EXPONENTS",
            "GLOBAL_UNIT_ASSIGNED_CONTEXT",
            "GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT",
            "UNCERTAINTY_MEASURE_WITH_UNIT",
            "GEOMETRIC_REPRESENTATION_CONTEXT",
            "PARAMETRIC_REPRESENTATION_CONTEXT",
            "REPRESENTATION_CONTEXT",
            "PLANE_ANGLE_UNIT",
            "SOLID_ANGLE_UNIT",
        ];
        self.entities
            .values()
            .filter(|e| {
                e.components.iter().any(|c| {
                    !KNOWN.contains(&c.name.as_str())
                        && !presentation::PRESENTATION_KNOWN.contains(&c.name.as_str())
                        && !external_analytic::EXTERNAL_ANALYTIC_KNOWN.contains(&c.name.as_str())
                        && !semantic_pmi::SEMANTIC_PMI_KNOWN.contains(&c.name.as_str())
                })
            })
            .map(|e| e.id)
            .collect()
    }

    pub fn surface_ids(&self) -> Vec<u64> {
        self.entities
            .values()
            .filter(|e| e.component("B_SPLINE_SURFACE_WITH_KNOTS").is_some())
            .map(|e| e.id)
            .collect()
    }
}

fn invalid(id: u64) -> StepError {
    StepError::InvalidEntity(id)
}
fn list(v: &Value, id: u64) -> Result<&[Value], StepError> {
    if let Value::List(a) = v {
        Ok(a)
    } else {
        Err(invalid(id))
    }
}
fn reference(v: &Value, id: u64) -> Result<u64, StepError> {
    if let Value::Ref(x) = v {
        Ok(*x)
    } else {
        Err(invalid(id))
    }
}
fn integer(v: &Value, id: u64) -> Result<usize, StepError> {
    if let Value::Integer(x) = v {
        usize::try_from(*x).map_err(|_| invalid(id))
    } else {
        Err(invalid(id))
    }
}
fn number(v: &Value, id: u64) -> Result<f64, StepError> {
    match v {
        Value::Real(x) => Ok(*x),
        Value::Integer(x) if x.unsigned_abs() <= (1_u64 << 53) => Ok(*x as f64),
        _ => Err(invalid(id)),
    }
}
fn enumeration(v: &Value, id: u64) -> Result<&str, StepError> {
    if let Value::Enum(x) = v {
        Ok(x)
    } else {
        Err(invalid(id))
    }
}
fn name(v: &Value, id: u64) -> Result<(), StepError> {
    if matches!(v, Value::Text(_)) {
        Ok(())
    } else {
        Err(invalid(id))
    }
}
fn length_measure(v: &Value, id: u64) -> Result<f64, StepError> {
    if let Value::Typed(t, a) = v {
        if (t == "LENGTH_MEASURE" || t == "POSITIVE_LENGTH_MEASURE") && a.len() == 1 {
            return number(&a[0], id);
        }
    }
    Err(invalid(id))
}
fn xyz(v: &Value, id: u64) -> Result<Point, StepError> {
    let [x, y, z] = list(v, id)? else {
        return Err(invalid(id));
    };
    Ok([number(x, id)?, number(y, id)?, number(z, id)?])
}

impl StepFile {
    fn unit_scale(&self, id: u64, active: &mut BTreeSet<u64>) -> Result<f64, StepError> {
        self.unit_scale_profile(id, active, false)
    }

    // Only the explicit external analytic profile may read OCCT's
    // simple LENGTH_MEASURE_WITH_UNIT with an untyped numeric value.
    fn unit_scale_profile(
        &self,
        id: u64,
        active: &mut BTreeSet<u64>,
        external: bool,
    ) -> Result<f64, StepError> {
        if active.contains(&id) {
            return Err(StepError::CyclicReference(id));
        }
        if active.len() >= 32 {
            return Err(StepError::Limit);
        }
        active.insert(id);
        let e = self.entity(id)?;
        if e.components.len() != 3 || e.component("LENGTH_UNIT") != Some(&[][..]) {
            return Err(invalid(id));
        }
        let named = e.component("NAMED_UNIT").ok_or(invalid(id))?;
        let [dimensions] = named else {
            return Err(invalid(id));
        };
        let scale = if let Some(a) = e.component("SI_UNIT") {
            if e.component("CONVERSION_BASED_UNIT").is_some() || *dimensions != Value::Derived {
                return Err(invalid(id));
            }
            let [prefix, unit] = a else {
                return Err(invalid(id));
            };
            if enumeration(unit, id)? != "METRE" {
                return Err(invalid(id));
            }
            match prefix {
                Value::Omitted => 1000.0,
                Value::Enum(p) => match p.as_str() {
                    "MILLI" => 1.0,
                    "CENTI" => 10.0,
                    "DECI" => 100.0,
                    "MICRO" => 0.001,
                    "NANO" => 1e-6,
                    "KILO" => 1e6,
                    _ => return Err(StepError::UnsupportedEntity(id)),
                },
                _ => return Err(invalid(id)),
            }
        } else if let Some(a) = e.component("CONVERSION_BASED_UNIT") {
            let [label, measure] = a else {
                return Err(invalid(id));
            };
            name(label, id)?;
            let did = reference(dimensions, id)?;
            let exponents = self.entity(did)?.simple("DIMENSIONAL_EXPONENTS", 7)?;
            for (i, v) in exponents.iter().enumerate() {
                if number(v, did)? != if i == 0 { 1.0 } else { 0.0 } {
                    return Err(invalid(did));
                }
            }
            let mid = reference(measure, id)?;
            let entity = self.entity(mid)?;
            let m = if entity.components.len() == 2
                && entity.component("LENGTH_MEASURE_WITH_UNIT") == Some(&[][..])
            {
                entity
                    .component("MEASURE_WITH_UNIT")
                    .filter(|a| a.len() == 2)
                    .ok_or(invalid(mid))?
            } else {
                entity.simple("LENGTH_MEASURE_WITH_UNIT", 2)?
            };
            let x = if external
                && entity.components.len() == 1
                && matches!(m[0], Value::Real(_) | Value::Integer(_))
            {
                number(&m[0], mid)?
            } else {
                length_measure(&m[0], mid)?
            };
            x * self.unit_scale_profile(reference(&m[1], mid)?, active, external)?
        } else {
            return Err(StepError::UnsupportedEntity(id));
        };
        active.remove(&id);
        if !scale.is_finite() || scale <= 0.0 {
            return Err(invalid(id));
        }
        Ok(scale)
    }

    /// Require exactly one length unit per global assignment context
    /// and identical scale across all contexts. No inferred default unit.
    pub fn length_scale_mm(&self) -> Result<f64, StepError> {
        self.length_scale_mm_profile(false)
    }
    fn length_scale_mm_profile(&self, external: bool) -> Result<f64, StepError> {
        let mut scale = None;
        for e in self.entities.values() {
            if let Some(a) = e.component("GLOBAL_UNIT_ASSIGNED_CONTEXT") {
                let [units] = a else {
                    return Err(invalid(e.id));
                };
                let mut local = None;
                for v in list(units, e.id)? {
                    let id = reference(v, e.id)?;
                    if self.entity(id)?.component("LENGTH_UNIT").is_some() {
                        let x = self.unit_scale_profile(id, &mut BTreeSet::new(), external)?;
                        if local.replace(x).is_some() {
                            return Err(StepError::AmbiguousUnits);
                        }
                    }
                }
                let x = local.ok_or(StepError::AmbiguousUnits)?;
                if scale.is_some_and(|s| s != x) {
                    return Err(StepError::AmbiguousUnits);
                }
                scale = Some(x);
            }
        }
        scale.ok_or(StepError::AmbiguousUnits)
    }

    /// Declared maximum assigned uncertainty, in mm. Diagnostic only;
    /// does not authorize healing or relaxation of kernel tolerances.
    pub fn uncertainty_mm(&self) -> Result<Option<f64>, StepError> {
        let mut maximum = None::<f64>;
        for e in self.entities.values() {
            if let Some(a) = e.component("GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT") {
                let [measures] = a else {
                    return Err(invalid(e.id));
                };
                for v in list(measures, e.id)? {
                    let id = reference(v, e.id)?;
                    let a = self
                        .entity(id)?
                        .simple("UNCERTAINTY_MEASURE_WITH_UNIT", 4)?;
                    let x = length_measure(&a[0], id)?
                        * self.unit_scale(reference(&a[1], id)?, &mut BTreeSet::new())?;
                    if !x.is_finite() || x < 0.0 {
                        return Err(invalid(id));
                    }
                    name(&a[2], id)?;
                    name(&a[3], id)?;
                    maximum = Some(maximum.map_or(x, |m| m.max(x)));
                }
            }
        }
        Ok(maximum)
    }

    fn point_scaled(&self, id: u64, scale: f64) -> Result<Point, StepError> {
        let a = self.entity(id)?.simple("CARTESIAN_POINT", 2)?;
        name(&a[0], id)?;
        let raw = xyz(&a[1], id)?;
        let p = raw.map(|x| x * scale);
        if !p
            .iter()
            .zip(raw)
            .all(|(&x, y)| x.is_finite() && (x != 0.0 || y == 0.0))
        {
            return Err(invalid(id));
        }
        Ok(p)
    }

    pub fn point(&self, id: u64) -> Result<Point, StepError> {
        self.point_scaled(id, self.length_scale_mm()?)
    }

    fn direction(&self, id: u64) -> Result<Point, StepError> {
        let a = self.entity(id)?.simple("DIRECTION", 2)?;
        name(&a[0], id)?;
        normalized(xyz(&a[1], id)?)
    }

    pub fn placement(&self, id: u64) -> Result<Placement, StepError> {
        self.placement_profile(id, None)
    }
    // A caller-supplied, already validated external unit scale does not
    // relax the canonical placement or point parser.
    fn placement_profile(&self, id: u64, scale: Option<f64>) -> Result<Placement, StepError> {
        let a = self.entity(id)?.simple("AXIS2_PLACEMENT_3D", 4)?;
        name(&a[0], id)?;
        let origin_id = reference(&a[1], id)?;
        let origin = match scale {
            Some(scale) => self.point_scaled(origin_id, scale)?,
            None => self.point(origin_id)?,
        };
        let z = if a[2] == Value::Omitted {
            [0.0, 0.0, 1.0]
        } else {
            self.direction(reference(&a[2], id)?)?
        };
        let x0 = if a[3] == Value::Omitted {
            if z[0].abs() == 1.0 {
                [0.0, 1.0, 0.0]
            } else {
                [1.0, 0.0, 0.0]
            }
        } else {
            self.direction(reference(&a[3], id)?)?
        };
        let y0 = cross(z, x0);
        if norm(y0) <= 1e-12 {
            return Err(invalid(id));
        }
        let y = normalized(y0)?;
        let x = normalized(cross(y, z))?;
        Ok(Placement { origin, x, y, z })
    }
}

fn normalized(p: Point) -> Result<Point, StepError> {
    let n = norm(p);
    if !n.is_finite() || n <= 0.0 {
        return Err(StepError::Geometry(Error::Singular));
    }
    Ok(p.map(|x| x / n))
}

/// Right-handed orthonormal placement. Origin and local positions in mm.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Placement {
    pub origin: Point,
    pub x: Point,
    pub y: Point,
    pub z: Point,
}
impl Placement {
    pub fn transform(&self, p: Point) -> Result<Point, StepError> {
        let q: Point = std::array::from_fn(|k| {
            self.origin[k] + p[0] * self.x[k] + p[1] * self.y[k] + p[2] * self.z[k]
        });
        if !q.iter().all(|x| x.is_finite()) {
            return Err(StepError::Geometry(Error::Singular));
        }
        Ok(q)
    }
}

fn knots(degree: &Value, mults: &Value, values: &Value, id: u64) -> Result<Axis, StepError> {
    let degree = integer(degree, id)?;
    if !(1..=12).contains(&degree) {
        return Err(invalid(id));
    }
    let m = list(mults, id)?;
    let v = list(values, id)?;
    if m.len() != v.len() || m.len() < 2 {
        return Err(invalid(id));
    }
    let mut out = Vec::new();
    let mut previous = f64::NEG_INFINITY;
    for (m, v) in m.iter().zip(v) {
        let n = integer(m, id)?;
        let x = number(v, id)?;
        if x <= previous || n == 0 || n > degree + 1 || out.len() + n > 269 {
            return Err(invalid(id));
        }
        out.extend(std::iter::repeat_n(x, n));
        previous = x;
    }
    Ok(Axis::new(degree, out)?)
}

fn flags(form: &Value, closed: &[Value], intersect: &Value, id: u64) -> Result<(), StepError> {
    enumeration(form, id)?;
    for v in closed {
        if !matches!(enumeration(v, id)?, "F" | "U") {
            return Err(StepError::UnsupportedEntity(id));
        }
    }
    if !matches!(enumeration(intersect, id)?, "F" | "U") {
        return Err(StepError::UnsupportedEntity(id));
    }
    Ok(())
}

type SplineComponents<'a> = (&'a [Value], &'a [Value], &'a [Value]);

/// Require precisely the external-mapping components of the admitted
/// rational spline profile. No silently ignored additional subtypes.
fn complex<'a>(
    e: &'a Entity,
    base: &str,
    knot: &str,
    rational: &str,
    empty: &[&str],
    base_len: usize,
    knot_len: usize,
) -> Result<SplineComponents<'a>, StepError> {
    if e.components.len() != empty.len() + 4 {
        return Err(StepError::UnsupportedEntity(e.id));
    }
    for n in empty {
        if e.component(n) != Some(&[][..]) {
            return Err(invalid(e.id));
        }
    }
    let rep = e.component("REPRESENTATION_ITEM").ok_or(invalid(e.id))?;
    let [label] = rep else {
        return Err(invalid(e.id));
    };
    name(label, e.id)?;
    let b = e.component(base).ok_or(invalid(e.id))?;
    let k = e.component(knot).ok_or(invalid(e.id))?;
    let w = e.component(rational).ok_or(invalid(e.id))?;
    if b.len() != base_len || k.len() != knot_len || w.len() != 1 {
        return Err(invalid(e.id));
    }
    Ok((b, k, w))
}

impl StepFile {
    /// Exact nonperiodic clamped 3D B-spline curve, in native mm.
    pub fn curve(&self, id: u64) -> Result<IsoCurve, StepError> {
        let e = self.entity(id)?;
        let (b, k, w) = if e.components.len() == 1 {
            let a = e.simple("B_SPLINE_CURVE_WITH_KNOTS", 9)?;
            name(&a[0], id)?;
            (&a[1..6], &a[6..9], None)
        } else {
            let (b, k, w) = complex(
                e,
                "B_SPLINE_CURVE",
                "B_SPLINE_CURVE_WITH_KNOTS",
                "RATIONAL_B_SPLINE_CURVE",
                &["BOUNDED_CURVE", "CURVE", "GEOMETRIC_REPRESENTATION_ITEM"],
                5,
                3,
            )?;
            (b, k, Some(list(&w[0], id)?))
        };
        flags(&b[2], &b[3..4], &b[4], id)?;
        enumeration(&k[2], id)?;
        let axis = knots(&b[0], &k[0], &k[1], id)?;
        let refs = list(&b[1], id)?;
        if refs.len() != axis.pole_count() {
            return Err(invalid(id));
        }
        let scale = self.length_scale_mm()?;
        let poles = refs
            .iter()
            .map(|v| self.point_scaled(reference(v, id)?, scale))
            .collect::<Result<Vec<_>, _>>()?;
        let weights = if let Some(w) = w {
            if w.len() != refs.len() {
                return Err(invalid(id));
            }
            w.iter()
                .map(|v| number(v, id))
                .collect::<Result<Vec<_>, _>>()?
        } else {
            vec![1.0; refs.len()]
        };
        Ok(IsoCurve::new(axis, poles, weights)?)
    }

    /// Exact nonperiodic clamped rational tensor-product support.
    /// STEP control arrays are [u][v]; native flat arrays are [v][u].
    pub fn surface(&self, id: u64) -> Result<Surface, StepError> {
        let e = self.entity(id)?;
        let (b, k, w) = if e.components.len() == 1 {
            let a = e.simple("B_SPLINE_SURFACE_WITH_KNOTS", 13)?;
            name(&a[0], id)?;
            (&a[1..8], &a[8..13], None)
        } else {
            let (b, k, w) = complex(
                e,
                "B_SPLINE_SURFACE",
                "B_SPLINE_SURFACE_WITH_KNOTS",
                "RATIONAL_B_SPLINE_SURFACE",
                &[
                    "BOUNDED_SURFACE",
                    "SURFACE",
                    "GEOMETRIC_REPRESENTATION_ITEM",
                ],
                7,
                5,
            )?;
            (b, k, Some(list(&w[0], id)?))
        };
        flags(&b[3], &b[4..6], &b[6], id)?;
        enumeration(&k[4], id)?;
        let u = knots(&b[0], &k[0], &k[2], id)?;
        let v = knots(&b[1], &k[1], &k[3], id)?;
        let nu = u.pole_count();
        let nv = v.pole_count();
        let rows = list(&b[2], id)?;
        if rows.len() != nu || w.is_some_and(|w| w.len() != nu) {
            return Err(invalid(id));
        }
        let scale = self.length_scale_mm()?;
        let mut poles = vec![[0.0; 3]; nu * nv];
        let mut weights = vec![1.0; nu * nv];
        for (i, row) in rows.iter().enumerate() {
            let row = list(row, id)?;
            let wr = w.map(|w| list(&w[i], id)).transpose()?;
            if row.len() != nv || wr.is_some_and(|w| w.len() != nv) {
                return Err(invalid(id));
            }
            for (j, r) in row.iter().enumerate() {
                poles[j * nu + i] = self.point_scaled(reference(r, id)?, scale)?;
                if let Some(w) = wr {
                    weights[j * nu + i] = number(&w[j], id)?;
                }
            }
        }
        Ok(Surface::new(u, v, poles, weights)?)
    }
}

fn real(x: f64) -> String {
    format!("{x:.17E}")
}

fn compressed(axis: &Axis) -> (String, String) {
    let mut values = Vec::new();
    let mut counts = Vec::<usize>::new();
    for &k in axis.knots() {
        if values.last() == Some(&k) {
            if let Some(n) = counts.last_mut() {
                *n += 1;
            }
        } else {
            values.push(k);
            counts.push(1);
        }
    }
    (
        format!(
            "({})",
            counts
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(",")
        ),
        format!(
            "({})",
            values.into_iter().map(real).collect::<Vec<_>>().join(",")
        ),
    )
}

/// Deterministic geometry-level AP242 Part 21 document containing one
/// selected surface and explicit mm context. Not a full product model or
/// an advanced-face/solid exporter; no external CAD compatibility claim.
pub fn export_surface(surface: &Surface) -> String {
    let mut out=String::from("ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('Witness X geometry-level surface'),'2;1');\nFILE_NAME('witness-x.stp','1970-01-01T00:00:00',(''),(''),'Witness X','Witness X','');\nFILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));\nENDSEC;\nDATA;\n#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n#2=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));\n#3=(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT());\n#4=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#3)) REPRESENTATION_CONTEXT('',''));\n");
    let (u, v) = surface.axes();
    let nu = u.pole_count();
    let nv = v.pole_count();
    for (i, p) in surface.poles().iter().enumerate() {
        let _ = writeln!(
            out,
            "#{}=CARTESIAN_POINT('',({},{},{}));",
            i + 5,
            real(p[0]),
            real(p[1]),
            real(p[2])
        );
    }
    let net = (0..nu)
        .map(|i| {
            format!(
                "({})",
                (0..nv)
                    .map(|j| format!("#{}", 5 + j * nu + i))
                    .collect::<Vec<_>>()
                    .join(",")
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    let weights = (0..nu)
        .map(|i| {
            format!(
                "({})",
                (0..nv)
                    .map(|j| real(surface.weights()[j * nu + i]))
                    .collect::<Vec<_>>()
                    .join(",")
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    let (um, uk) = compressed(u);
    let (vm, vk) = compressed(v);
    let id = 5 + nu * nv;
    if surface.weights().iter().all(|&w| w == 1.0) {
        let _=writeln!(out,"#{id}=B_SPLINE_SURFACE_WITH_KNOTS('',{},{},({net}),.UNSPECIFIED.,.U.,.U.,.U.,{um},{vm},{uk},{vk},.UNSPECIFIED.);",u.degree(),v.degree());
    } else {
        let _=writeln!(out,"#{id}=(BOUNDED_SURFACE() B_SPLINE_SURFACE({},{},({net}),.UNSPECIFIED.,.U.,.U.,.U.) B_SPLINE_SURFACE_WITH_KNOTS({um},{vm},{uk},{vk},.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(({weights})) REPRESENTATION_ITEM('') SURFACE());",u.degree(),v.degree());
    }
    let _ = writeln!(out, "#{}=GEOMETRIC_SET('',(#{id}));", id + 1);
    let _ = writeln!(
        out,
        "#{}=GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION('',(#{}),#4);",
        id + 2,
        id + 1
    );
    out.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    out
}
