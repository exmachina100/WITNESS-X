//! Bounded direct AP242 assembly with reusable edited solid definitions.
use super::{
    export_edited_products, products::write_entity, refs, EditedProduct, EditedProductSpec, Writer,
};
use crate::{
    step::{invalid, list, real, reference, xyz, Schema, StepError, StepFile, Value},
    Error, Point,
};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

fn fail() -> StepError {
    Error::ConstraintViolation.into()
}
fn valid(s: &str) -> bool {
    !s.is_empty() && s.len() <= 256 && s.is_ascii() && !s.chars().any(char::is_control)
}
fn label(v: &Value, id: u64) -> Result<String, StepError> {
    match v {
        Value::Text(s) if valid(s) => Ok(s.clone()),
        _ => Err(invalid(id)),
    }
}
fn quote(s: &str) -> String {
    format!("'{}'", s.replace('\'', "''"))
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AssemblyPlacement {
    pub translation_mm: Point,
    pub quarter_turns: u8,
}
impl AssemblyPlacement {
    fn axis(self) -> Result<Point, StepError> {
        if self.translation_mm.iter().any(|x| !x.is_finite()) {
            return Err(fail());
        }
        match self.quarter_turns {
            0 => Ok([1., 0., 0.]),
            1 => Ok([0., 1., 0.]),
            2 => Ok([-1., 0., 0.]),
            3 => Ok([0., -1., 0.]),
            _ => Err(fail()),
        }
    }
    pub fn world_point(self, p: Point) -> Result<Point, StepError> {
        let x = self.axis()?;
        let r = [x[0] * p[0] - x[1] * p[1], x[1] * p[0] + x[0] * p[1], p[2]];
        let q = std::array::from_fn(|i| r[i] + self.translation_mm[i]);
        if q.iter().any(|x| !x.is_finite()) {
            return Err(fail());
        }
        Ok(q)
    }
}
const IDENTITY: AssemblyPlacement = AssemblyPlacement {
    translation_mm: [0.; 3],
    quarter_turns: 0,
};

pub struct AssemblyOccurrenceSpec<'a> {
    pub identifier: &'a str,
    pub part: usize,
    pub placement: AssemblyPlacement,
}
#[derive(Clone, Debug, PartialEq)]
pub struct AssemblyOccurrence {
    pub identifier: String,
    pub part: usize,
    pub placement: AssemblyPlacement,
}
#[derive(Clone, Debug)]
pub struct EditedAssembly {
    pub identifier: String,
    pub name: String,
    pub revision: String,
    pub parts: Vec<EditedProduct>,
    pub occurrences: Vec<AssemblyOccurrence>,
}
struct Definition {
    root: u64,
    pd: u64,
    rep: u64,
    identifier: String,
    name: String,
    revision: String,
}
fn definition(file: &StepFile, root: u64) -> Result<Definition, StepError> {
    let link = file
        .entity(root)?
        .simple("SHAPE_DEFINITION_REPRESENTATION", 2)?;
    let ds = reference(&link[0], root)?;
    let shape = file.entity(ds)?.simple("PRODUCT_DEFINITION_SHAPE", 3)?;
    let pd = reference(&shape[2], ds)?;
    let def = file.entity(pd)?.simple("PRODUCT_DEFINITION", 4)?;
    let pf = reference(&def[2], pd)?;
    let formation = file.entity(pf)?.simple("PRODUCT_DEFINITION_FORMATION", 3)?;
    let product_id = reference(&formation[2], pf)?;
    let product = file.entity(product_id)?.simple("PRODUCT", 4)?;
    Ok(Definition {
        root,
        pd,
        rep: reference(&link[1], root)?,
        identifier: label(&product[0], product_id)?,
        name: label(&product[1], product_id)?,
        revision: label(&formation[0], pf)?,
    })
}
fn definitions(file: &StepFile) -> Result<Vec<Definition>, StepError> {
    file.entities
        .values()
        .filter(|e| e.component("SHAPE_DEFINITION_REPRESENTATION").is_some())
        .map(|e| definition(file, e.id))
        .collect()
}
fn write_axis(w: &mut Writer, p: AssemblyPlacement) -> Result<u64, StepError> {
    let x = p.axis()?;
    let point = w.point(p.translation_mm);
    let z = w.add("DIRECTION('',(0.,0.,1.))".into());
    let x = w.add(format!(
        "DIRECTION('',({},{},{}))",
        real(x[0]),
        real(x[1]),
        real(x[2])
    ));
    Ok(w.add(format!("AXIS2_PLACEMENT_3D('',#{point},#{z},#{x})")))
}
fn read_axis(file: &StepFile, id: u64) -> Result<AssemblyPlacement, StepError> {
    let a = file.entity(id)?.simple("AXIS2_PLACEMENT_3D", 4)?;
    let point = file.point(reference(&a[1], id)?)?;
    let direction = |v: &Value| -> Result<Point, StepError> {
        let r = reference(v, id)?;
        xyz(&file.entity(r)?.simple("DIRECTION", 2)?[1], r)
    };
    if direction(&a[2])? != [0., 0., 1.] {
        return Err(fail());
    }
    let x = direction(&a[3])?;
    for k in 0..4 {
        let p = AssemblyPlacement {
            translation_mm: point,
            quarter_turns: k,
        };
        if p.axis()? == x {
            return Ok(p);
        }
    }
    Err(fail())
}
fn usage_definition(w: &mut Writer, id: &str, name: &str, revision: &str, rep: u64) -> u64 {
    let ac = w.add("APPLICATION_CONTEXT('managed model based 3d engineering')".into());
    let pc = w.add(format!("PRODUCT_CONTEXT('',#{ac},'mechanical')"));
    let p = w.add(format!("PRODUCT({},{},'',(#{pc}))", quote(id), quote(name)));
    let pf = w.add(format!(
        "PRODUCT_DEFINITION_FORMATION({},'',#{p})",
        quote(revision)
    ));
    let dc = w.add(format!(
        "PRODUCT_DEFINITION_CONTEXT('part definition',#{ac},'design')"
    ));
    let pd = w.add(format!("PRODUCT_DEFINITION('design','',#{pf},#{dc})"));
    let ds = w.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{pd})"));
    w.add(format!("SHAPE_DEFINITION_REPRESENTATION(#{ds},#{rep})"));
    pd
}
/// One explicit assembly root, 2–8 distinct native edited part definitions,
/// and 2–32 occurrence placements. Parts are authored once, then instanced.
pub fn export_edited_assembly(
    identifier: &str,
    name: &str,
    revision: &str,
    parts: &[EditedProductSpec<'_>],
    occurrences: &[AssemblyOccurrenceSpec<'_>],
) -> Result<String, StepError> {
    if ![identifier, name, revision].into_iter().all(valid)
        || parts.iter().any(|p| p.identifier == identifier)
        || !(2..=32).contains(&occurrences.len())
    {
        return Err(fail());
    }
    let mut identifiers = BTreeSet::new();
    let mut referenced = BTreeSet::new();
    for o in occurrences {
        if !valid(o.identifier) || !identifiers.insert(o.identifier) || o.part >= parts.len() {
            return Err(fail());
        }
        o.placement.axis()?;
        referenced.insert(o.part);
    }
    if referenced.len() != parts.len() {
        return Err(fail());
    }
    let exported = export_edited_products(parts)?;
    let source = StepFile::parse(&exported.text)?;
    let defs = definitions(&source)?;
    let mut w=Writer{
        text:"ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('Witness X edited solid assembly'),'2;1');\nFILE_NAME('edited-assembly.stp','1970-01-01T00:00:00',(''),(''),'Witness X','Witness X','');\nFILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));\nENDSEC;\nDATA;\n".into(),
        next:*source.entities.keys().next_back().ok_or_else(fail)?,
    };
    let origin = write_axis(&mut w, IDENTITY)?;
    let part_reps = defs.iter().map(|d| d.rep).collect::<BTreeSet<_>>();
    for e in source.entities.values() {
        let mut e = e.clone();
        if part_reps.contains(&e.id) {
            let Value::List(items) = &mut e.components[0].args[1] else {
                return Err(fail());
            };
            items.insert(0, Value::Ref(origin));
        }
        write_entity(&mut w, &e, 0);
    }
    let ctx = reference(
        &source
            .entity(defs[0].rep)?
            .simple("ADVANCED_BREP_SHAPE_REPRESENTATION", 3)?[2],
        defs[0].rep,
    )?;
    let mut targets = vec![origin];
    for o in occurrences {
        targets.push(write_axis(&mut w, o.placement)?);
    }
    let parent_rep = w.add(format!(
        "SHAPE_REPRESENTATION('',({}),#{ctx})",
        refs(targets.iter().copied())
    ));
    let parent_pd = usage_definition(&mut w, identifier, name, revision, parent_rep);
    for (o, target) in occurrences.iter().zip(&targets[1..]) {
        let child = &defs[o.part];
        let transform = w.add(format!(
            "ITEM_DEFINED_TRANSFORMATION('','',#{origin},#{target})"
        ));
        let relation=w.add(format!("(REPRESENTATION_RELATIONSHIP('','',#{},#{parent_rep}) REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#{transform}) SHAPE_REPRESENTATION_RELATIONSHIP())",child.rep));
        let usage = w.add(format!(
            "NEXT_ASSEMBLY_USAGE_OCCURRENCE({}, {},'',#{parent_pd},#{},$)",
            quote(o.identifier),
            quote(o.identifier),
            child.pd
        ));
        let pds = w.add(format!("PRODUCT_DEFINITION_SHAPE('Placement','',#{usage})"));
        w.add(format!(
            "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{relation},#{pds})"
        ));
    }
    w.text.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    let read = StepFile::parse(&w.text)?.edited_native_assembly()?;
    if read.identifier != identifier
        || read.name != name
        || read.revision != revision
        || read.parts.len() != parts.len()
        || read.occurrences.len() != occurrences.len()
    {
        return Err(fail());
    }
    for (a, b) in occurrences.iter().zip(&read.occurrences) {
        if a.identifier != b.identifier || a.part != b.part || a.placement != b.placement {
            return Err(fail());
        }
    }
    // The independent product exporter already checked exact source geometry
    // and arc maps. Assembly changes only representation placement records.
    for (a, b) in parts.iter().zip(&read.parts) {
        if a.identifier != b.identifier || a.name != b.name || a.revision != b.revision {
            return Err(fail());
        }
    }
    Ok(w.text)
}
impl StepFile {
    /// Reconstruct explicit assembly occurrences from actual AP242 links.
    /// Restricts representations to direct placed single-shell definitions.
    pub fn edited_native_assembly(&self) -> Result<EditedAssembly, StepError> {
        if self.schema() != Schema::Ap242 || self.length_scale_mm()? != 1. {
            return Err(fail());
        }
        let mut defs = definitions(self)?;
        let roots = defs
            .iter()
            .enumerate()
            .filter(|(_, d)| {
                self.entity(d.rep)
                    .is_ok_and(|e| e.component("SHAPE_REPRESENTATION").is_some())
            })
            .map(|(i, _)| i)
            .collect::<Vec<_>>();
        let [i] = roots.as_slice() else {
            return Err(fail());
        };
        let root = defs.remove(*i);
        if !(2..=8).contains(&defs.len()) {
            return Err(fail());
        }
        let rep = self.entity(root.rep)?.simple("SHAPE_REPRESENTATION", 3)?;
        let targets = list(&rep[1], root.rep)?
            .iter()
            .map(|v| reference(v, root.rep))
            .collect::<Result<Vec<_>, _>>()?;
        let (&origin, targets) = targets.split_first().ok_or_else(fail)?;
        if read_axis(self, origin)? != IDENTITY
            || !(2..=32).contains(&targets.len())
            || targets.iter().collect::<BTreeSet<_>>().len() != targets.len()
            || targets.contains(&origin)
        {
            return Err(fail());
        }
        let mut all = BTreeSet::new();
        self.collect_dependencies(root.root, &mut BTreeSet::new(), &mut all)?;
        let mut part_entities = BTreeMap::new();
        let mut part_keys = BTreeMap::new();
        for (i, d) in defs.iter().enumerate() {
            let rep = self
                .entity(d.rep)?
                .simple("ADVANCED_BREP_SHAPE_REPRESENTATION", 3)?;
            let [axis, solid] = list(&rep[1], d.rep)? else {
                return Err(fail());
            };
            if reference(axis, d.rep)? != origin {
                return Err(fail());
            }
            self.collect_dependencies(d.root, &mut BTreeSet::new(), &mut all)?;
            // Remove only the explicitly verified identity placement from
            // this representation before invoking canonical product reader.
            let mut scope = BTreeSet::new();
            self.collect_dependencies(d.root, &mut BTreeSet::new(), &mut scope)?;
            let mut axis_scope = BTreeSet::new();
            self.collect_dependencies(origin, &mut BTreeSet::new(), &mut axis_scope)?;
            for id in scope.difference(&axis_scope) {
                let mut e = self.entity(*id)?.clone();
                if *id == d.rep {
                    e.components[0].args[1] = Value::List(vec![solid.clone()]);
                }
                if part_entities.insert(*id, e).is_some() {
                    return Err(fail());
                }
            }
            if part_keys.insert(d.pd, (i, d.rep)).is_some() {
                return Err(fail());
            }
        }
        let part_file = StepFile {
            schema: self.schema,
            schema_name: self.schema_name.clone(),
            entities: Arc::new(part_entities),
            source_bytes: self.source_bytes,
            max_args: self.max_args,
            strict_header: self.strict_header,
        };
        let parts = part_file.edited_native_products()?;
        if parts.iter().any(|p| p.identifier == root.identifier) {
            return Err(fail());
        }
        let mut occurrences = Vec::new();
        let mut names = BTreeSet::new();
        let mut used_targets = BTreeSet::new();
        let mut used_parts = BTreeSet::new();
        for e in self.entities.values().filter(|e| {
            e.component("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION")
                .is_some()
        }) {
            let a = e.simple("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION", 2)?;
            let rel_id = reference(&a[0], e.id)?;
            let shape_id = reference(&a[1], e.id)?;
            let pds = self
                .entity(shape_id)?
                .simple("PRODUCT_DEFINITION_SHAPE", 3)?;
            let usage_id = reference(&pds[2], shape_id)?;
            let usage = self
                .entity(usage_id)?
                .simple("NEXT_ASSEMBLY_USAGE_OCCURRENCE", 6)?;
            let id = label(&usage[0], usage_id)?;
            if !names.insert(id.clone())
                || reference(&usage[3], usage_id)? != root.pd
                || usage[5] != Value::Omitted
            {
                return Err(fail());
            }
            let &(part, child_rep) = part_keys
                .get(&reference(&usage[4], usage_id)?)
                .ok_or_else(fail)?;
            let rel = self.entity(rel_id)?;
            let [_, _, a, b] = rel
                .component("REPRESENTATION_RELATIONSHIP")
                .ok_or_else(fail)?
            else {
                return Err(fail());
            };
            if rel.components.len() != 3
                || rel.component("SHAPE_REPRESENTATION_RELATIONSHIP") != Some(&[])
                || reference(a, rel_id)? != child_rep
                || reference(b, rel_id)? != root.rep
            {
                return Err(fail());
            }
            let [tr] = rel
                .component("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")
                .ok_or_else(fail)?
            else {
                return Err(fail());
            };
            let tr_id = reference(tr, rel_id)?;
            let transform = self
                .entity(tr_id)?
                .simple("ITEM_DEFINED_TRANSFORMATION", 4)?;
            let target = reference(&transform[3], tr_id)?;
            if reference(&transform[2], tr_id)? != origin
                || !targets.contains(&target)
                || !used_targets.insert(target)
            {
                return Err(fail());
            }
            let placement = read_axis(self, target)?;
            self.collect_dependencies(e.id, &mut BTreeSet::new(), &mut all)?;
            used_parts.insert(part);
            occurrences.push(AssemblyOccurrence {
                identifier: id,
                part,
                placement,
            });
        }
        if used_targets.len() != targets.len()
            || used_parts.len() != parts.len()
            || all.len() != self.entities.len()
        {
            return Err(fail());
        }
        Ok(EditedAssembly {
            identifier: root.identifier,
            name: root.name,
            revision: root.revision,
            parts,
            occurrences,
        })
    }
}

mod nested;
pub use nested::{
    export_nested_edited_assembly, export_rigid_nested_edited_assembly, AssemblyDefinition,
    AssemblyDefinitionSpec, AssemblyTarget, NestedEditedAssembly, NestedOccurrence,
    NestedOccurrenceSpec, RigidAssemblyPlacement, WorldInstance,
};
