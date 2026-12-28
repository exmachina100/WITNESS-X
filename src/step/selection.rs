//! Deterministic source-geometry selection for admitted STEP faces and shells.
use super::*;
use std::fmt::{self, Write};

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct StepSelection {
    pub text: String,
    pub roots: Vec<u64>,
    pub included_ids: Vec<u64>,
    pub omitted_ids: Vec<u64>,
}

// Enforce the Part 21 size ceiling while expanding compact numeric records.
#[derive(Default)]
struct Output(String);

impl fmt::Write for Output {
    fn write_str(&mut self, value: &str) -> fmt::Result {
        if value.len() > MAX_BYTES - self.0.len() {
            return Err(fmt::Error);
        }
        self.0.push_str(value);
        Ok(())
    }
}

impl Output {
    fn quoted(&mut self, value: &str) -> fmt::Result {
        self.write_char('\'')?;
        for (index, part) in value.split('\'').enumerate() {
            if index > 0 {
                self.write_str("''")?;
            }
            self.write_str(part)?;
        }
        self.write_char('\'')
    }

    fn arguments(&mut self, args: &[Value]) -> fmt::Result {
        self.write_char('(')?;
        for (index, value) in args.iter().enumerate() {
            if index > 0 {
                self.write_char(',')?;
            }
            match value {
                Value::Integer(n) => write!(self, "{n}")?,
                Value::Real(x) => write!(self, "{x:.17E}")?,
                Value::Text(text) => self.quoted(text)?,
                Value::Enum(symbol) => write!(self, ".{symbol}.")?,
                Value::Ref(id) => write!(self, "#{id}")?,
                Value::Omitted => self.write_char('$')?,
                Value::Derived => self.write_char('*')?,
                Value::List(items) => self.arguments(items)?,
                Value::Typed(kind, items) => {
                    self.write_str(kind)?;
                    self.arguments(items)?;
                }
            }
        }
        self.write_char(')')
    }

    fn document(&mut self, schema: &str, records: &[&Entity]) -> fmt::Result {
        self.write_str(concat!(
            "ISO-10303-21;\nHEADER;\n",
            "FILE_DESCRIPTION(('Selected STEP geometry'),'2;1');\n",
            "FILE_NAME('selection.stp','1970-01-01T00:00:00',(''),(''),'WX','WX','');\n",
            "FILE_SCHEMA(("
        ))?;
        self.quoted(schema)?;
        self.write_str("));\nENDSEC;\nDATA;\n")?;
        for entity in records {
            write!(self, "#{}=", entity.id)?;
            let complex = entity.components.len() > 1;
            if complex {
                self.write_char('(')?;
            }
            for (index, component) in entity.components.iter().enumerate() {
                if index > 0 {
                    self.write_char(' ')?;
                }
                self.write_str(&component.name)?;
                self.arguments(&component.args)?;
            }
            if complex {
                self.write_char(')')?;
            }
            self.write_str(";\n")?;
        }
        self.write_str("ENDSEC;\nEND-ISO-10303-21;\n")
    }
}

impl StepFile {
    fn admit_selection_root(&self, id: u64) -> Result<(), StepError> {
        let entity = self.entity(id)?;
        if let Some(args) = entity.component("ADVANCED_FACE") {
            let support = reference(args.get(2).ok_or(invalid(id))?, id)?;
            if self
                .entity(support)?
                .component("B_SPLINE_SURFACE_WITH_KNOTS")
                .is_some()
            {
                self.nurbs_face(id)?;
            } else {
                self.advanced_face(id)?;
            }
        } else if entity.component("OPEN_SHELL").is_some()
            || entity.component("CLOSED_SHELL").is_some()
        {
            self.topological_shell(id)?;
        } else {
            return Err(StepError::UnsupportedEntity(id));
        }
        Ok(())
    }

    /// Export original admitted faces or topological shells and their forward
    /// dependencies. File-wide unit and uncertainty contexts travel with them.
    /// Source identifiers are retained. Reverse links such as product and
    /// style assignments are reported as omissions. No solid is inferred.
    pub fn export_selection(&self, roots: &[u64]) -> Result<StepSelection, StepError> {
        if !(1..=128).contains(&roots.len()) {
            return Err(StepError::Limit);
        }
        let mut selected = BTreeSet::new();
        for &id in roots {
            if !selected.insert(id) {
                return Err(invalid(id));
            }
        }
        let scale = self.length_scale_mm()?;
        let uncertainty = self.uncertainty_mm()?;
        let mut required = BTreeSet::new();
        for &id in &selected {
            self.collect_dependencies(id, &mut BTreeSet::new(), &mut required)?;
            self.admit_selection_root(id)?;
        }
        for entity in self.entities.values() {
            if entity.component("GLOBAL_UNIT_ASSIGNED_CONTEXT").is_some()
                || entity
                    .component("GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT")
                    .is_some()
            {
                self.collect_dependencies(entity.id, &mut BTreeSet::new(), &mut required)?;
            }
        }
        for id in self.untranslated_entity_ids() {
            if required.contains(&id) {
                return Err(StepError::UnsupportedEntity(id));
            }
        }
        let mut records = Vec::with_capacity(required.len());
        let mut omitted_ids = Vec::new();
        for (&id, entity) in self.entities.iter() {
            if required.contains(&id) {
                records.push(entity);
            } else {
                omitted_ids.push(id);
            }
        }
        let mut output = Output::default();
        output
            .document(&self.schema_name, &records)
            .map_err(|_| StepError::Limit)?;
        let copy = StepFile::parse(&output.0)?;
        if copy.schema_name != self.schema_name
            || copy.length_scale_mm()? != scale
            || copy.uncertainty_mm()? != uncertainty
            || !copy.entities.values().eq(records)
        {
            return Err(Error::ConstraintViolation.into());
        }
        Ok(StepSelection {
            text: output.0,
            roots: selected.into_iter().collect(),
            included_ids: required.into_iter().collect(),
            omitted_ids,
        })
    }
}
