//! AP242 independent edited-solid products. Each root owns its complete
//! geometry and metadata; there is no inferred assembly or fused volume.
use super::{export_edited_shell, products::write_entity, Writer};
use crate::{
    sewing::NativeHoledTrimShell,
    step::{invalid, list, reference, Entity, Schema, StepError, StepFile, Value},
    Error,
};
use std::collections::{BTreeMap, BTreeSet};

pub struct EditedProductSpec<'a> {
    pub identifier: &'a str,
    pub name: &'a str,
    pub revision: &'a str,
    pub shell: &'a NativeHoledTrimShell,
}
#[derive(Clone, Debug)]
pub struct EditedProductIdentity {
    pub solid_id: u64,
    pub faces: BTreeMap<u64, u64>,
    pub edges: BTreeMap<u64, u64>,
    pub vertices: BTreeMap<u64, u64>,
    pub pcurves: BTreeMap<(u64, u64), u64>,
}
#[derive(Clone, Debug)]
pub struct EditedProductsExport {
    pub text: String,
    pub products: Vec<EditedProductIdentity>,
}
#[derive(Clone, Debug)]
pub struct EditedProduct {
    pub identifier: String,
    pub name: String,
    pub revision: String,
    pub solid_id: u64,
    pub shell: NativeHoledTrimShell,
}

fn fail() -> StepError {
    Error::ConstraintViolation.into()
}
fn valid_label(s: &str) -> bool {
    !s.is_empty() && s.len() <= 256 && s.is_ascii() && !s.chars().any(char::is_control)
}
fn label(v: &Value, id: u64) -> Result<String, StepError> {
    match v {
        Value::Text(s) if valid_label(s) => Ok(s.clone()),
        _ => Err(invalid(id)),
    }
}
fn entity_of<'a>(file: &'a StepFile, kind: &str) -> Result<&'a Entity, StepError> {
    let mut entities = file
        .entities
        .values()
        .filter(|e| e.component(kind).is_some());
    let first = entities.next().ok_or_else(fail)?;
    if entities.next().is_some() {
        return Err(fail());
    }
    Ok(first)
}
/// Independently reconstruct all product roots in the bounded direct AP242
/// profile. Reject duplicate identifiers, shared/cross-linked entity scopes,
/// orphan records, foreign representation types and unsupported placements.
impl StepFile {
    pub fn edited_native_products(&self) -> Result<Vec<EditedProduct>, StepError> {
        if self.schema() != Schema::Ap242 || self.length_scale_mm()? != 1. {
            return Err(fail());
        }
        let roots: Vec<_> = self
            .entities
            .values()
            .filter(|e| e.component("SHAPE_DEFINITION_REPRESENTATION").is_some())
            .collect();
        if !(2..=8).contains(&roots.len()) {
            return Err(fail());
        }
        let mut used = BTreeSet::new();
        let mut names = BTreeSet::new();
        let mut out = Vec::new();
        for root in roots {
            let mut scope = BTreeSet::new();
            self.collect_dependencies(root.id, &mut BTreeSet::new(), &mut scope)?;
            if scope.iter().any(|id| used.contains(id)) {
                return Err(invalid(root.id));
            }
            used.extend(scope);
            let link = root.simple("SHAPE_DEFINITION_REPRESENTATION", 2)?;
            let shape_id = reference(&link[0], root.id)?;
            let shape = self
                .entity(shape_id)?
                .simple("PRODUCT_DEFINITION_SHAPE", 3)?;
            let definition_id = reference(&shape[2], shape_id)?;
            let def = self
                .entity(definition_id)?
                .simple("PRODUCT_DEFINITION", 4)?;
            let formation_id = reference(&def[2], definition_id)?;
            let formation = self
                .entity(formation_id)?
                .simple("PRODUCT_DEFINITION_FORMATION", 3)?;
            let revision = label(&formation[0], formation_id)?;
            let product_id = reference(&formation[2], formation_id)?;
            let product = self.entity(product_id)?.simple("PRODUCT", 4)?;
            let identifier = label(&product[0], product_id)?;
            let name = label(&product[1], product_id)?;
            if !names.insert(identifier.clone()) {
                return Err(invalid(product_id));
            }
            let context_id = reference(&def[3], definition_id)?;
            let definition_context = self
                .entity(context_id)?
                .simple("PRODUCT_DEFINITION_CONTEXT", 3)?;
            let app_id = reference(&definition_context[1], context_id)?;
            self.entity(app_id)?.simple("APPLICATION_CONTEXT", 1)?;
            let [pc] = list(&product[3], product_id)? else {
                return Err(fail());
            };
            let pc_id = reference(pc, product_id)?;
            let pc = self.entity(pc_id)?.simple("PRODUCT_CONTEXT", 3)?;
            if reference(&pc[1], pc_id)? != app_id {
                return Err(invalid(pc_id));
            }
            let rep_id = reference(&link[1], root.id)?;
            let rep = self
                .entity(rep_id)?
                .simple("ADVANCED_BREP_SHAPE_REPRESENTATION", 3)?;
            let [solid] = list(&rep[1], rep_id)? else {
                return Err(fail());
            };
            let solid_id = reference(solid, rep_id)?;
            let ctx = self.entity(reference(&rep[2], rep_id)?)?;
            if ctx.component("GEOMETRIC_REPRESENTATION_CONTEXT") != Some(&[Value::Integer(3)]) {
                return Err(invalid(ctx.id));
            }
            let shell = self.edited_native_shell(solid_id)?;
            out.push(EditedProduct {
                identifier,
                name,
                revision,
                solid_id,
                shell,
            });
        }
        if used.len() != self.entities.len() {
            return Err(fail());
        }
        Ok(out)
    }
}

/// Export 2–8 distinct independent native edited solids in a single AP242
/// file, preserving original rational supports and pcurves. Body-scoped
/// identities prevent collisions between native IDs reused across bodies.
pub fn export_edited_products(
    input: &[EditedProductSpec<'_>],
) -> Result<EditedProductsExport, StepError> {
    if !(2..=8).contains(&input.len()) {
        return Err(Error::InvalidInput.into());
    }
    let mut labels = BTreeSet::new();
    if input.iter().any(|p| {
        ![p.identifier, p.name, p.revision]
            .into_iter()
            .all(valid_label)
            || !labels.insert(p.identifier)
    }) {
        return Err(Error::InvalidInput.into());
    }
    let mut w = Writer {
        text: "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('Witness X independent edited products'),'2;1');\nFILE_NAME('edited-products.stp','1970-01-01T00:00:00',(''),(''),'Witness X','Witness X','');\nFILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));\nENDSEC;\nDATA;\n".into(),
        next: 0,
    };
    let mut products = Vec::new();
    for p in input {
        let exported = export_edited_shell(p.shell)?;
        let source = StepFile::parse(&exported.text)?;
        let product = entity_of(&source, "PRODUCT")?.id;
        let formation = entity_of(&source, "PRODUCT_DEFINITION_FORMATION")?.id;
        let offset = w.next;
        for e in source.entities.values() {
            let mut e = e.clone();
            if e.id == product {
                e.components[0].args[0] = Value::Text(p.identifier.into());
                e.components[0].args[1] = Value::Text(p.name.into());
            } else if e.id == formation {
                e.components[0].args[0] = Value::Text(p.revision.into());
            }
            write_entity(&mut w, &e, offset);
        }
        let map = |a: BTreeMap<u64, u64>| a.into_iter().map(|(k, v)| (k, v + offset)).collect();
        products.push(EditedProductIdentity {
            solid_id: exported.solid_id + offset,
            faces: map(exported.faces),
            edges: map(exported.edges),
            vertices: map(exported.vertices),
            pcurves: exported
                .pcurves
                .into_iter()
                .map(|(k, v)| (k, v + offset))
                .collect(),
        });
        w.next = offset
            + source
                .entities
                .keys()
                .next_back()
                .copied()
                .ok_or_else(fail)?;
    }
    w.text.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    let read = StepFile::parse(&w.text)?.edited_native_products()?;
    if read.len() != input.len() {
        return Err(fail());
    }
    for ((p, q), ids) in input.iter().zip(&read).zip(&products) {
        if p.identifier != q.identifier
            || p.name != q.name
            || p.revision != q.revision
            || ids.solid_id != q.solid_id
            || p.shell.genus() != q.shell.genus()
            || p.shell.faces().len() != q.shell.faces().len()
            || p.shell.vertex_count() != q.shell.vertex_count()
            || p.shell.edges().len() != q.shell.edges().len()
        {
            return Err(fail());
        }
        for f in p.shell.faces() {
            let r = q
                .shell
                .faces()
                .iter()
                .find(|r| r.id == ids.faces[&f.id])
                .ok_or_else(fail)?;
            if r.region.surface() != f.region.surface()
                || r.region.loops().len() != f.region.loops().len()
            {
                return Err(fail());
            }
            let mut offset = 0;
            for (a, b) in f.region.loops().iter().zip(r.region.loops()) {
                if a.len() != b.len() {
                    return Err(fail());
                }
                for (i, c) in a.iter().enumerate() {
                    let j = if f.reversed { a.len() - 1 - i } else { i };
                    let expected = if f.reversed {
                        c.reversed_bezier()?
                    } else {
                        c.clone()
                    };
                    let old = f.arcs[offset + i];
                    let new = r.arcs[offset + j];
                    let mut vertices = old.vertices.map(|id| ids.vertices[&id]);
                    if f.reversed {
                        vertices.reverse();
                    }
                    if b[j] != expected
                        || new.vertices != vertices
                        || new.edge_id != ids.edges[&old.edge_id]
                    {
                        return Err(fail());
                    }
                }
                offset += a.len();
            }
        }
    }
    Ok(EditedProductsExport {
        text: w.text,
        products,
    })
}
