//! Bounded AP203/AP214 product-linked native manifold import.
//! Direct design/product/shape relationships only; no assembly or AP conformance.
use super::*;
use crate::orthogonal::OrthogonalSolid;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LegacyFormationSource {
    Made,
    Bought,
    NotKnown,
}

/// Actual native orthogonal manifold and immutable source record identities.
/// Geometry is independently admitted by the existing native solid kernel,
/// not inferred from product descriptions or shape names.
#[derive(Clone, Debug)]
pub struct LegacyProductBrep {
    pub schema: Schema,
    pub link_id: u64,
    pub product_id: u64,
    pub formation_id: u64,
    pub product_definition_id: u64,
    pub product_definition_shape_id: u64,
    pub representation_id: u64,
    pub context_id: u64,
    pub length_unit_id: u64,
    pub solid_id: u64,
    pub protocol_id: u64,
    pub application_context_id: u64,
    pub product_identifier: String,
    pub product_name: String,
    pub revision: String,
    pub formation_source: Option<LegacyFormationSource>,
    pub length_scale_mm: f64,
    pub uncertainty_mm: Option<f64>,
    pub solid: OrthogonalSolid,
    pub face_ids: Vec<u64>,
    pub edge_ids: Vec<u64>,
    pub vertex_ids: Vec<u64>,
}

/// Original scoped direct legacy representation and topology identity.
#[derive(Clone, Debug, PartialEq)]
pub struct LegacyProductIdentity {
    pub schema: Schema,
    pub link_id: u64,
    pub product_id: u64,
    pub formation_id: u64,
    pub product_definition_id: u64,
    pub product_definition_shape_id: u64,
    pub representation_id: u64,
    pub context_id: u64,
    pub length_unit_id: u64,
    pub solid_id: u64,
    pub protocol_id: u64,
    pub application_context_id: u64,
    pub product_identifier: String,
    pub product_name: String,
    pub revision: String,
    pub formation_source: Option<LegacyFormationSource>,
    pub length_scale_mm: f64,
    pub uncertainty_mm: Option<f64>,
    pub shell_id: u64,
    pub placement_ids: Vec<u64>,
    pub face_ids: Vec<u64>,
    pub edge_ids: Vec<u64>,
    pub vertex_ids: Vec<u64>,
}

fn text(v: &Value, id: u64) -> Result<String, StepError> {
    match v {
        Value::Text(s) => Ok(s.clone()),
        _ => Err(invalid(id)),
    }
}
fn optional_text(v: &Value, id: u64) -> Result<(), StepError> {
    if *v == Value::Omitted {
        Ok(())
    } else {
        name(v, id)
    }
}

impl StepFile {
    /// Resolve the selected SHAPE_DEFINITION_REPRESENTATION through the
    /// AP203 mechanical/design context or AP214 product context to the
    /// original product, revision, application protocol, and one actual
    /// advanced B-rep. The representation must name its own 3D global
    /// unit context; no default or unrelated unit context is substituted.
    /// A direct one-body orthogonal MANIFOLD_SOLID_BREP is supported,
    /// including optional standalone axis placement representation items.
    /// Mapped or transformed representations, multiple solids, assemblies,
    /// mixed units, and void-bearing solids are outside this profile.
    pub fn legacy_product_brep(&self, link_id: u64) -> Result<LegacyProductBrep, StepError> {
        let (p, shell) = self.resolve_legacy_product(link_id)?;
        let solid = self.solid(p.solid_id)?;
        if !shell.is_closed() || solid.body_count() != 1 || solid.shell_count() != 1 {
            return Err(invalid(p.solid_id));
        }
        Ok(LegacyProductBrep {
            schema: p.schema,
            link_id: p.link_id,
            product_id: p.product_id,
            formation_id: p.formation_id,
            product_definition_id: p.product_definition_id,
            product_definition_shape_id: p.product_definition_shape_id,
            representation_id: p.representation_id,
            context_id: p.context_id,
            length_unit_id: p.length_unit_id,
            solid_id: p.solid_id,
            protocol_id: p.protocol_id,
            application_context_id: p.application_context_id,
            product_identifier: p.product_identifier,
            product_name: p.product_name,
            revision: p.revision,
            formation_source: p.formation_source,
            length_scale_mm: p.length_scale_mm,
            uncertainty_mm: p.uncertainty_mm,
            solid,
            face_ids: p.face_ids,
            edge_ids: p.edge_ids,
            vertex_ids: p.vertex_ids,
        })
    }

    /// Shared original product-chain scope. This is not a solid proof:
    /// different callers must independently certify their native profile.
    pub(super) fn resolve_legacy_product(
        &self,
        link_id: u64,
    ) -> Result<(LegacyProductIdentity, TopologicalStepShell), StepError> {
        if !matches!(self.schema(), Schema::Ap203 | Schema::Ap214)
            || (self.schema() == Schema::Ap203
                && self.schema_name.split_ascii_whitespace().next()
                    != Some("CONFIG_CONTROL_DESIGN"))
        {
            return Err(StepError::UnsupportedSchema);
        }
        self.validate_dependencies(link_id)?;
        let link = self
            .entity(link_id)?
            .simple("SHAPE_DEFINITION_REPRESENTATION", 2)?;
        let shape_id = reference(&link[0], link_id)?;
        let rep_id = reference(&link[1], link_id)?;
        let shape = self
            .entity(shape_id)?
            .simple("PRODUCT_DEFINITION_SHAPE", 3)?;
        name(&shape[0], shape_id)?;
        optional_text(&shape[1], shape_id)?;
        let pd_id = reference(&shape[2], shape_id)?;
        let pd = self.entity(pd_id)?.simple("PRODUCT_DEFINITION", 4)?;
        name(&pd[0], pd_id)?;
        optional_text(&pd[1], pd_id)?;
        let formation_id = reference(&pd[2], pd_id)?;
        let pd_context_id = reference(&pd[3], pd_id)?;
        let pd_context = self.entity(pd_context_id)?;
        let pd_context =
            if self.schema() == Schema::Ap203 && pd_context.component("DESIGN_CONTEXT").is_some() {
                pd_context.simple("DESIGN_CONTEXT", 3)?
            } else {
                pd_context.simple("PRODUCT_DEFINITION_CONTEXT", 3)?
            };
        name(&pd_context[0], pd_context_id)?;
        let app_id = reference(&pd_context[1], pd_context_id)?;
        name(&pd_context[2], pd_context_id)?;

        let formation = self.entity(formation_id)?;
        let (formation, formation_source) = if formation
            .component("PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE")
            .is_some()
        {
            let values =
                formation.simple("PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE", 4)?;
            let source = match enumeration(&values[3], formation_id)? {
                "MADE" => LegacyFormationSource::Made,
                "BOUGHT" => LegacyFormationSource::Bought,
                "NOT_KNOWN" => LegacyFormationSource::NotKnown,
                _ => return Err(invalid(formation_id)),
            };
            (values, Some(source))
        } else {
            (formation.simple("PRODUCT_DEFINITION_FORMATION", 3)?, None)
        };
        let revision = text(&formation[0], formation_id)?;
        optional_text(&formation[1], formation_id)?;
        let product_id = reference(&formation[2], formation_id)?;
        let product = self.entity(product_id)?.simple("PRODUCT", 4)?;
        let product_identifier = text(&product[0], product_id)?;
        let product_name = text(&product[1], product_id)?;
        optional_text(&product[2], product_id)?;
        let [product_context] = list(&product[3], product_id)? else {
            return Err(invalid(product_id));
        };
        let pc_id = reference(product_context, product_id)?;
        let pc = self.entity(pc_id)?;
        let pc = if self.schema() == Schema::Ap203 && pc.component("MECHANICAL_CONTEXT").is_some() {
            pc.simple("MECHANICAL_CONTEXT", 3)?
        } else {
            pc.simple("PRODUCT_CONTEXT", 3)?
        };
        name(&pc[0], pc_id)?;
        if reference(&pc[1], pc_id)? != app_id {
            return Err(invalid(pc_id));
        }
        name(&pc[2], pc_id)?;
        name(
            &self.entity(app_id)?.simple("APPLICATION_CONTEXT", 1)?[0],
            app_id,
        )?;

        // Reverse protocol lookup is intentional: the owning context is
        // referenced by APPLICATION_PROTOCOL_DEFINITION, not vice versa.
        let mut protocol_id = None;
        for record in self.entities.values() {
            if let Some(args) = record.component("APPLICATION_PROTOCOL_DEFINITION") {
                let [status, protocol, year, app] = args else {
                    return Err(invalid(record.id));
                };
                if reference(app, record.id)? != app_id {
                    continue;
                }
                if record.components.len() != 1 {
                    return Err(invalid(record.id));
                }
                name(status, record.id)?;
                let p = text(protocol, record.id)?;
                let y = integer(year, record.id)?;
                let valid = match self.schema() {
                    Schema::Ap203 => p == "config_control_design" && y == 1994,
                    Schema::Ap214 => p == "automotive_design" && [2000, 2003].contains(&y),
                    Schema::Ap242 => false,
                };
                if !valid || protocol_id.replace(record.id).is_some() {
                    return Err(invalid(record.id));
                }
            }
        }
        let protocol_id = protocol_id.ok_or(invalid(app_id))?;
        self.validate_dependencies(protocol_id)?;

        let rep = self
            .entity(rep_id)?
            .simple("ADVANCED_BREP_SHAPE_REPRESENTATION", 3)?;
        name(&rep[0], rep_id)?;
        let context_id = reference(&rep[2], rep_id)?;
        let context = self.entity(context_id)?;
        if context.component("GEOMETRIC_REPRESENTATION_CONTEXT") != Some(&[Value::Integer(3)])
            || context
                .component("REPRESENTATION_CONTEXT")
                .is_none_or(|a| a.len() != 2 || a.iter().any(|x| name(x, context_id).is_err()))
        {
            return Err(invalid(context_id));
        }
        let [units] = context
            .component("GLOBAL_UNIT_ASSIGNED_CONTEXT")
            .ok_or(invalid(context_id))?
        else {
            return Err(invalid(context_id));
        };
        let mut length_unit_id = None;
        for unit in list(units, context_id)? {
            let id = reference(unit, context_id)?;
            if self.entity(id)?.component("LENGTH_UNIT").is_some()
                && length_unit_id.replace(id).is_some()
            {
                return Err(StepError::AmbiguousUnits);
            }
        }
        let length_unit_id = length_unit_id.ok_or(StepError::AmbiguousUnits)?;
        let length_scale_mm = self.unit_scale(length_unit_id, &mut BTreeSet::new())?;
        if self.length_scale_mm()? != length_scale_mm {
            return Err(StepError::AmbiguousUnits);
        }
        // The native reader remains file-wide single scale. Only the
        // selected context contributes the reported source uncertainty.
        let mut uncertainty_mm = None::<f64>;
        if let Some(args) = context.component("GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT") {
            let [records] = args else {
                return Err(invalid(context_id));
            };
            for r in list(records, context_id)? {
                let id = reference(r, context_id)?;
                let a = self
                    .entity(id)?
                    .simple("UNCERTAINTY_MEASURE_WITH_UNIT", 4)?;
                let x = length_measure(&a[0], id)?
                    * self.unit_scale(reference(&a[1], id)?, &mut BTreeSet::new())?;
                name(&a[2], id)?;
                name(&a[3], id)?;
                if !x.is_finite() || x < 0. {
                    return Err(invalid(id));
                }
                uncertainty_mm = Some(uncertainty_mm.map_or(x, |v| v.max(x)));
            }
        }
        // The uncertainty record is diagnostic only, never used to relax
        // kernel admission. Retain actual original topology IDs.
        let mut solid_id = None;
        let mut placement_ids = Vec::new();
        let mut seen = BTreeSet::new();
        for item in list(&rep[1], rep_id)? {
            let id = reference(item, rep_id)?;
            if !seen.insert(id) {
                return Err(invalid(rep_id));
            }
            let entity = self.entity(id)?;
            if entity.component("MANIFOLD_SOLID_BREP").is_some() {
                if solid_id.replace(id).is_some() {
                    return Err(invalid(rep_id));
                }
            } else if entity.component("AXIS2_PLACEMENT_3D").is_some() {
                self.placement(id)?;
                placement_ids.push(id);
            } else {
                return Err(StepError::UnsupportedEntity(id));
            }
        }
        let solid_id = solid_id.ok_or(invalid(rep_id))?;
        let args = self.entity(solid_id)?.simple("MANIFOLD_SOLID_BREP", 2)?;
        let shell_id = reference(&args[1], solid_id)?;
        let shell = self.topological_shell(shell_id)?;
        if !shell.is_closed() {
            return Err(invalid(solid_id));
        }
        let identity = LegacyProductIdentity {
            schema: self.schema(),
            link_id,
            product_id,
            formation_id,
            product_definition_id: pd_id,
            product_definition_shape_id: shape_id,
            representation_id: rep_id,
            context_id,
            length_unit_id,
            solid_id,
            protocol_id,
            application_context_id: app_id,
            product_identifier,
            product_name,
            revision,
            formation_source,
            length_scale_mm,
            uncertainty_mm,
            shell_id,
            placement_ids,
            face_ids: shell.faces().iter().map(StepShellFace::id).collect(),
            edge_ids: shell.edges().iter().map(StepShellEdge::id).collect(),
            vertex_ids: shell.vertices().iter().map(|v| v.id()).collect(),
        };
        Ok((identity, shell))
    }
}
