//! Explicit multi-level AP242 occurrence DAG using the canonical part reader.
use super::*;
mod rigid;
pub use rigid::RigidAssemblyPlacement;
trait PlacementProfile: Copy + PartialEq {
    fn identity() -> Self;
    fn validate(self) -> Result<(), StepError>;
    fn compose(self, child: Self) -> Result<Self, StepError>;
    fn write(self, w: &mut Writer) -> Result<u64, StepError>;
    fn read(file: &StepFile, id: u64) -> Result<Self, StepError>;
}
impl PlacementProfile for AssemblyPlacement {
    fn identity() -> Self {
        IDENTITY
    }
    fn validate(self) -> Result<(), StepError> {
        self.axis().map(|_| ())
    }
    fn compose(self, child: Self) -> Result<Self, StepError> {
        self.compose(child)
    }
    fn write(self, w: &mut Writer) -> Result<u64, StepError> {
        write_axis(w, self)
    }
    fn read(file: &StepFile, id: u64) -> Result<Self, StepError> {
        read_axis(file, id)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AssemblyTarget {
    Part(usize),
    Assembly(usize),
}
pub struct AssemblyDefinitionSpec<'a> {
    pub identifier: &'a str,
    pub name: &'a str,
    pub revision: &'a str,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AssemblyDefinition {
    pub identifier: String,
    pub name: String,
    pub revision: String,
}
pub struct NestedOccurrenceSpec<'a, P = AssemblyPlacement> {
    pub identifier: &'a str,
    pub parent: usize,
    pub target: AssemblyTarget,
    pub placement: P,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NestedOccurrence<P = AssemblyPlacement> {
    pub identifier: String,
    pub parent: usize,
    pub target: AssemblyTarget,
    pub placement: P,
}
#[derive(Clone, Debug, PartialEq)]
pub struct WorldInstance<P = AssemblyPlacement> {
    pub part: usize,
    pub path: Vec<String>,
    pub placement: P,
}
#[derive(Clone, Debug)]
pub struct NestedEditedAssembly<P = AssemblyPlacement> {
    pub root: usize,
    pub parts: Vec<EditedProduct>,
    pub assemblies: Vec<AssemblyDefinition>,
    pub occurrences: Vec<NestedOccurrence<P>>,
}
impl AssemblyPlacement {
    /// Compose exact orientation permutations and finite mm translations.
    /// The child placement maps child to parent; self maps parent to world.
    pub fn compose(self, child: Self) -> Result<Self, StepError> {
        child.axis()?;
        Ok(Self {
            translation_mm: self.world_point(child.translation_mm)?,
            quarter_turns: (self.quarter_turns + child.quarter_turns) % 4,
        })
    }
}
struct Expansion<'a, P> {
    occurrences: &'a [NestedOccurrence<P>],
    active: BTreeSet<usize>,
    reached: BTreeSet<usize>,
    leaves: Vec<WorldInstance<P>>,
    visits: usize,
}
impl<P: PlacementProfile> Expansion<'_, P> {
    fn walk(&mut self, node: usize, placement: P, path: &mut Vec<String>) -> Result<(), StepError> {
        self.visits += 1;
        if self.visits > 512 || !self.active.insert(node) {
            return Err(fail());
        }
        self.reached.insert(node);
        for o in self.occurrences.iter().filter(|o| o.parent == node) {
            path.push(o.identifier.clone());
            let composed = placement.compose(o.placement)?;
            match o.target {
                AssemblyTarget::Part(part) => {
                    if self.leaves.len() >= 128 {
                        return Err(fail());
                    }
                    self.leaves.push(WorldInstance {
                        part,
                        path: path.clone(),
                        placement: composed,
                    });
                }
                AssemblyTarget::Assembly(child) => self.walk(child, composed, path)?,
            }
            path.pop();
        }
        self.active.remove(&node);
        Ok(())
    }
}
fn expand<P: PlacementProfile>(
    parts: usize,
    assemblies: usize,
    occurrences: &[NestedOccurrence<P>],
) -> Result<(usize, Vec<WorldInstance<P>>), StepError> {
    if !(2..=8).contains(&parts)
        || !(2..=8).contains(&assemblies)
        || !(2..=64).contains(&occurrences.len())
    {
        return Err(fail());
    }
    let mut incoming = vec![0; assemblies];
    let mut outgoing = vec![0; assemblies];
    let mut used_parts = BTreeSet::new();
    let mut names = BTreeSet::new();
    for o in occurrences {
        if !valid(&o.identifier) || !names.insert(&o.identifier) || o.parent >= assemblies {
            return Err(fail());
        }
        o.placement.validate()?;
        outgoing[o.parent] += 1;
        match o.target {
            AssemblyTarget::Part(p) if p < parts => {
                used_parts.insert(p);
            }
            AssemblyTarget::Assembly(a) if a < assemblies => incoming[a] += 1,
            _ => return Err(fail()),
        }
    }
    if outgoing.contains(&0) || used_parts.len() != parts {
        return Err(fail());
    }
    let roots = incoming
        .iter()
        .enumerate()
        .filter(|(_, n)| **n == 0)
        .map(|(i, _)| i)
        .collect::<Vec<_>>();
    let [root] = roots.as_slice() else {
        return Err(fail());
    };
    let mut walk = Expansion {
        occurrences,
        active: BTreeSet::new(),
        reached: BTreeSet::new(),
        leaves: Vec::new(),
        visits: 0,
    };
    walk.walk(*root, P::identity(), &mut Vec::new())?;
    if walk.reached.len() != assemblies {
        return Err(fail());
    }
    Ok((*root, walk.leaves))
}
impl NestedEditedAssembly {
    /// Expand the graph into stable occurrence paths and composed placements
    /// without duplicating local solid definitions or mutating geometry.
    pub fn world_instances(&self) -> Result<Vec<WorldInstance>, StepError> {
        let (root, leaves) = expand(self.parts.len(), self.assemblies.len(), &self.occurrences)?;
        if root != self.root {
            return Err(fail());
        }
        Ok(leaves)
    }
}
impl NestedEditedAssembly<RigidAssemblyPlacement> {
    pub fn rigid_world_instances(
        &self,
    ) -> Result<Vec<WorldInstance<RigidAssemblyPlacement>>, StepError> {
        let (root, leaves) = expand(self.parts.len(), self.assemblies.len(), &self.occurrences)?;
        if root != self.root {
            return Err(fail());
        }
        Ok(leaves)
    }
}
/// Write real nested assembly product/representation definitions and NAUO
/// occurrences. Part and subassembly definitions are each written once.
pub fn export_nested_edited_assembly(
    parts: &[EditedProductSpec<'_>],
    assemblies: &[AssemblyDefinitionSpec<'_>],
    occurrences: &[NestedOccurrenceSpec<'_>],
) -> Result<String, StepError> {
    export_profile(parts, assemblies, occurrences)
}
/// Export an actual nested AP242 assembly with arbitrary proper rigid placements.
pub fn export_rigid_nested_edited_assembly(
    parts: &[EditedProductSpec<'_>],
    assemblies: &[AssemblyDefinitionSpec<'_>],
    occurrences: &[NestedOccurrenceSpec<'_, RigidAssemblyPlacement>],
) -> Result<String, StepError> {
    export_profile(parts, assemblies, occurrences)
}
fn export_profile<P: PlacementProfile>(
    parts: &[EditedProductSpec<'_>],
    assemblies: &[AssemblyDefinitionSpec<'_>],
    occurrences: &[NestedOccurrenceSpec<'_, P>],
) -> Result<String, StepError> {
    let mut names = BTreeSet::new();
    for p in parts {
        if ![p.identifier, p.name, p.revision].into_iter().all(valid) || !names.insert(p.identifier)
        {
            return Err(fail());
        }
    }
    for a in assemblies {
        if ![a.identifier, a.name, a.revision].into_iter().all(valid) || !names.insert(a.identifier)
        {
            return Err(fail());
        }
    }
    let occurrences = occurrences
        .iter()
        .map(|o| NestedOccurrence {
            identifier: o.identifier.into(),
            parent: o.parent,
            target: o.target,
            placement: o.placement,
        })
        .collect::<Vec<_>>();
    let (root, _) = expand(parts.len(), assemblies.len(), &occurrences)?;
    let exported = export_edited_products(parts)?;
    let source = StepFile::parse(&exported.text)?;
    let defs = definitions(&source)?;
    let mut w=Writer{
        text:"ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('Witness X nested edited solid assembly'),'2;1');\nFILE_NAME('nested-assembly.stp','1970-01-01T00:00:00',(''),(''),'Witness X','Witness X','');\nFILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));\nENDSEC;\nDATA;\n".into(),
        next:*source.entities.keys().next_back().ok_or_else(fail)?,
    };
    let origin = P::identity().write(&mut w)?;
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
    let targets = occurrences
        .iter()
        .map(|o| o.placement.write(&mut w))
        .collect::<Result<Vec<_>, _>>()?;
    let mut reps = Vec::new();
    let mut pds = Vec::new();
    for (i, a) in assemblies.iter().enumerate() {
        let ids = std::iter::once(origin).chain(
            occurrences
                .iter()
                .zip(&targets)
                .filter_map(|(o, &t)| (o.parent == i).then_some(t)),
        );
        let rep = w.add(format!("SHAPE_REPRESENTATION('',({}),#{ctx})", refs(ids)));
        reps.push(rep);
        pds.push(usage_definition(
            &mut w,
            a.identifier,
            a.name,
            a.revision,
            rep,
        ));
    }
    for (o, target) in occurrences.iter().zip(targets) {
        let (child_rep, child_pd) = match o.target {
            AssemblyTarget::Part(i) => (defs[i].rep, defs[i].pd),
            AssemblyTarget::Assembly(i) => (reps[i], pds[i]),
        };
        let parent_rep = reps[o.parent];
        let parent_pd = pds[o.parent];
        let transform = w.add(format!(
            "ITEM_DEFINED_TRANSFORMATION('','',#{origin},#{target})"
        ));
        let rel=w.add(format!("(REPRESENTATION_RELATIONSHIP('','',#{child_rep},#{parent_rep}) REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#{transform}) SHAPE_REPRESENTATION_RELATIONSHIP())"));
        let usage = w.add(format!(
            "NEXT_ASSEMBLY_USAGE_OCCURRENCE({},{},'',#{parent_pd},#{child_pd},$)",
            quote(&o.identifier),
            quote(&o.identifier)
        ));
        let shape = w.add(format!("PRODUCT_DEFINITION_SHAPE('Placement','',#{usage})"));
        w.add(format!(
            "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{rel},#{shape})"
        ));
    }
    w.text.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    let read = StepFile::parse(&w.text)?.read_nested_profile::<P>()?;
    if read.root != root
        || read.occurrences != occurrences
        || read.parts.len() != parts.len()
        || read.assemblies.len() != assemblies.len()
    {
        return Err(fail());
    }
    for (a, b) in parts.iter().zip(&read.parts) {
        if a.identifier != b.identifier || a.name != b.name || a.revision != b.revision {
            return Err(fail());
        }
    }
    for (a, b) in assemblies.iter().zip(&read.assemblies) {
        if a.identifier != b.identifier || a.name != b.name || a.revision != b.revision {
            return Err(fail());
        }
    }
    Ok(w.text)
}
impl StepFile {
    /// Decode and validate a bounded occurrence DAG from actual product and
    /// representation relationships. Reuse canonical edited-products geometry.
    pub fn nested_edited_assembly(&self) -> Result<NestedEditedAssembly, StepError> {
        self.read_nested_profile()
    }
    pub fn rigid_nested_edited_assembly(
        &self,
    ) -> Result<NestedEditedAssembly<RigidAssemblyPlacement>, StepError> {
        self.read_nested_profile()
    }
    fn read_nested_profile<P: PlacementProfile>(
        &self,
    ) -> Result<NestedEditedAssembly<P>, StepError> {
        if self.schema() != Schema::Ap242 || self.length_scale_mm()? != 1. {
            return Err(fail());
        }
        let defs = definitions(self)?;
        let mut assemblies = Vec::new();
        let mut parts_defs = Vec::new();
        for d in defs {
            let e = self.entity(d.rep)?;
            if e.component("SHAPE_REPRESENTATION").is_some() {
                assemblies.push(d);
            } else if e.component("ADVANCED_BREP_SHAPE_REPRESENTATION").is_some() {
                parts_defs.push(d);
            } else {
                return Err(fail());
            }
        }
        if !(2..=8).contains(&assemblies.len()) || !(2..=8).contains(&parts_defs.len()) {
            return Err(fail());
        }
        let r = self
            .entity(assemblies[0].rep)?
            .simple("SHAPE_REPRESENTATION", 3)?;
        let origin = reference(
            list(&r[1], assemblies[0].rep)?.first().ok_or_else(fail)?,
            assemblies[0].rep,
        )?;
        if P::read(self, origin)? != P::identity() {
            return Err(fail());
        }
        let mut all = BTreeSet::new();
        let mut node_keys = BTreeMap::new();
        let mut target_owner = BTreeMap::new();
        let mut names = BTreeSet::new();
        for (i, a) in assemblies.iter().enumerate() {
            let rep = self.entity(a.rep)?.simple("SHAPE_REPRESENTATION", 3)?;
            let (first, rest) = list(&rep[1], a.rep)?.split_first().ok_or_else(fail)?;
            if reference(first, a.rep)? != origin
                || rest.is_empty()
                || !names.insert(a.identifier.clone())
            {
                return Err(fail());
            }
            for t in rest {
                let t = reference(t, a.rep)?;
                if t == origin || target_owner.insert(t, i).is_some() {
                    return Err(fail());
                }
            }
            if node_keys
                .insert(a.pd, (AssemblyTarget::Assembly(i), a.rep))
                .is_some()
            {
                return Err(fail());
            }
            self.collect_dependencies(a.root, &mut BTreeSet::new(), &mut all)?;
        }
        let mut part_entities = BTreeMap::new();
        let mut axis_scope = BTreeSet::new();
        self.collect_dependencies(origin, &mut BTreeSet::new(), &mut axis_scope)?;
        for (i, d) in parts_defs.iter().enumerate() {
            let rep = self
                .entity(d.rep)?
                .simple("ADVANCED_BREP_SHAPE_REPRESENTATION", 3)?;
            let [axis, solid] = list(&rep[1], d.rep)? else {
                return Err(fail());
            };
            if reference(axis, d.rep)? != origin || !names.insert(d.identifier.clone()) {
                return Err(fail());
            }
            self.collect_dependencies(d.root, &mut BTreeSet::new(), &mut all)?;
            let mut scope = BTreeSet::new();
            self.collect_dependencies(d.root, &mut BTreeSet::new(), &mut scope)?;
            for id in scope.difference(&axis_scope) {
                let mut e = self.entity(*id)?.clone();
                if *id == d.rep {
                    e.components[0].args[1] = Value::List(vec![solid.clone()]);
                }
                if part_entities.insert(*id, e).is_some() {
                    return Err(fail());
                }
            }
            if node_keys
                .insert(d.pd, (AssemblyTarget::Part(i), d.rep))
                .is_some()
            {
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
        let mut occurrences = Vec::new();
        let mut used_targets = BTreeSet::new();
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
            let identifier = label(&usage[0], usage_id)?;
            let &(AssemblyTarget::Assembly(parent), parent_rep) = node_keys
                .get(&reference(&usage[3], usage_id)?)
                .ok_or_else(fail)?
            else {
                return Err(fail());
            };
            let &(target, child_rep) = node_keys
                .get(&reference(&usage[4], usage_id)?)
                .ok_or_else(fail)?;
            if usage[5] != Value::Omitted {
                return Err(fail());
            }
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
                || reference(b, rel_id)? != parent_rep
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
            let target_axis = reference(&transform[3], tr_id)?;
            if reference(&transform[2], tr_id)? != origin
                || target_owner.get(&target_axis) != Some(&parent)
                || !used_targets.insert(target_axis)
            {
                return Err(fail());
            }
            let placement = P::read(self, target_axis)?;
            self.collect_dependencies(e.id, &mut BTreeSet::new(), &mut all)?;
            occurrences.push(NestedOccurrence {
                identifier,
                parent,
                target,
                placement,
            });
        }
        if used_targets.len() != target_owner.len() || all.len() != self.entities.len() {
            return Err(fail());
        }
        let (root, _) = expand(parts.len(), assemblies.len(), &occurrences)?;
        let assemblies = assemblies
            .into_iter()
            .map(|d| AssemblyDefinition {
                identifier: d.identifier,
                name: d.name,
                revision: d.revision,
            })
            .collect();
        Ok(NestedEditedAssembly {
            root,
            parts,
            assemblies,
            occurrences,
        })
    }
}
