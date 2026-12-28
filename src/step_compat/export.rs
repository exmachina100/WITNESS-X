//! Canonical isolated source B-rep exchange. Not a complete product export.
use super::{real, refs, StepError, StepFile, Value, MAX_BYTES, R};
use std::collections::BTreeSet;
use std::fmt::Write as _;

fn values(out: &mut String, a: &[Value]) -> R<()> {
    out.push('(');
    for (i, v) in a.iter().enumerate() {
        if i != 0 {
            out.push(',');
        }
        match v {
            Value::Integer(n) => write!(out, "{n}").map_err(|_| StepError::Malformed)?,
            Value::Real(n) => out.push_str(&real(*n)),
            Value::Text(s) => {
                out.push('\'');
                for c in s.chars() {
                    if c == '\'' {
                        out.push('\'');
                    }
                    out.push(c);
                }
                out.push('\'');
            }
            Value::Enum(n) => write!(out, ".{n}.").map_err(|_| StepError::Malformed)?,
            Value::Ref(id) => write!(out, "#{id}").map_err(|_| StepError::Malformed)?,
            Value::List(a) => values(out, a)?,
            Value::Typed(name, a) => {
                out.push_str(name);
                values(out, a)?;
            }
            Value::Omitted => out.push('$'),
            Value::Derived => out.push('*'),
        }
        if out.len() > MAX_BYTES {
            return Err(StepError::Limit);
        }
    }
    out.push(')');
    Ok(())
}

impl StepFile {
    /// Re-emit a validated source solid and its explicit dependency closure.
    /// Original record IDs, units and scalar values are retained. Unrelated
    /// product structure, colours, PMI and geometry are outside this API.
    pub fn export_convex_solid(&self, id: u64) -> R<String> {
        let original = self.convex_solid(id)?;
        let out = self.export_closure(id)?;
        let reimported = StepFile::parse(&out)?;
        let round = reimported.convex_solid(id)?;
        if original.report() != round.report() || original.shell_id() != round.shell_id() {
            return Err(StepError::Malformed);
        }
        Ok(out)
    }

    /// Isolated original curved face, pcurves, support and all required
    /// source dependencies. Exact native re-admission before returning.
    pub fn export_curved_face(&self, id: u64) -> R<String> {
        let original = self.curved_nurbs_face(id)?;
        let out = self.export_closure(id)?;
        let round = StepFile::parse(&out)?.curved_nurbs_face(id)?;
        if original != round {
            return Err(StepError::Malformed);
        }
        Ok(out)
    }

    fn export_closure(&self, id: u64) -> R<String> {
        self.uncertainty_mm()?;
        let mut work = vec![id];
        for (&id, e) in self.entities.iter() {
            if e.args("GLOBAL_UNIT_ASSIGNED_CONTEXT").is_some()
                || e.args("GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT").is_some()
            {
                work.push(id);
            }
        }
        for &root in &work {
            self.validate_dependencies(root)?;
        }
        let mut selected = BTreeSet::new();
        while let Some(id) = work.pop() {
            if selected.insert(id) {
                for c in &self.get(id)?.components {
                    refs(&c.args, &mut |r| {
                        work.push(r);
                        Ok(())
                    })?;
                }
            }
        }
        let mut out = String::from("ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('Witness X isolated B-rep'),'2;1');\nFILE_NAME('geometry.stp','',(''),(''),'WX','WX','');\nFILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));\nENDSEC;\nDATA;\n");
        for id in selected {
            let e = self.get(id)?;
            write!(out, "#{id}=").map_err(|_| StepError::Malformed)?;
            let complex = e.components.len() != 1;
            if complex {
                out.push('(');
            }
            for (i, c) in e.components.iter().enumerate() {
                if i != 0 {
                    out.push(' ');
                }
                out.push_str(&c.name);
                values(&mut out, &c.args)?;
            }
            if complex {
                out.push(')');
            }
            out.push_str(";\n");
            if out.len() > MAX_BYTES {
                return Err(StepError::Limit);
            }
        }
        out.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
        Ok(out)
    }
}
