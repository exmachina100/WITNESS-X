//! Bounded ISO 10303-242 (AP242) semantic PMI import and deterministic export.
//! Supports `SHAPE_ASPECT` + `GEOMETRIC_ITEM_SPECIFIC_USAGE` attached to exact
//! `ADVANCED_FACE` / `EDGE_CURVE` entities, `DIMENSIONAL_SIZE` /
//! `DIMENSIONAL_LOCATION` with `DIMENSIONAL_CHARACTERISTIC_REPRESENTATION` /
//! `SHAPE_DIMENSION_REPRESENTATION` (length in mm, plane angle in radians),
//! bilateral `PLUS_MINUS_TOLERANCE` + `TOLERANCE_VALUE`, and datum-free form
//! geometric tolerances (`FLATNESS_TOLERANCE`, `CYLINDRICITY_TOLERANCE`,
//! `ROUNDNESS_TOLERANCE`). Explicitly refuses AP203/AP214 PMI, dangling or
//! ambiguous targets, annotation tessellation, and unsupported GD&T subtypes.

use super::{
    enumeration, invalid, list, name, number, real, reference, Entity, Schema, StepError, StepFile,
    Value,
};
use crate::Error;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

pub(super) const SEMANTIC_PMI_KNOWN: &[&str] = &[
    "SHAPE_ASPECT",
    "GEOMETRIC_ITEM_SPECIFIC_USAGE",
    "DIMENSIONAL_SIZE",
    "DIMENSIONAL_LOCATION",
    "DIMENSIONAL_CHARACTERISTIC_REPRESENTATION",
    "SHAPE_DIMENSION_REPRESENTATION",
    "MEASURE_REPRESENTATION_ITEM",
    "PLANE_ANGLE_MEASURE_WITH_UNIT",
    "PLUS_MINUS_TOLERANCE",
    "TOLERANCE_VALUE",
    "FLATNESS_TOLERANCE",
    "CYLINDRICITY_TOLERANCE",
    "ROUNDNESS_TOLERANCE",
];

const UNSUPPORTED_PMI_ENTITIES: &[&str] = &[
    "TESSELLATED_ANNOTATION_OCCURRENCE",
    "ANNOTATION_CURVE_OCCURRENCE",
    "ANNOTATION_FILL_AREA_OCCURRENCE",
    "ANNOTATION_TEXT_OCCURRENCE",
    "DRAUGHTING_CALLOUT",
    "POSITION_TOLERANCE",
    "PROFILE_OF_A_SURFACE_TOLERANCE",
    "PROFILE_OF_A_LINE_TOLERANCE",
    "PERPENDICULARITY_TOLERANCE",
    "PARALLELISM_TOLERANCE",
    "ANGULARITY_TOLERANCE",
    "CONCENTRICITY_TOLERANCE",
    "COAXIALITY_TOLERANCE",
    "SYMMETRY_TOLERANCE",
    "CIRCULAR_RUNOUT_TOLERANCE",
    "TOTAL_RUNOUT_TOLERANCE",
    "STRAIGHTNESS_TOLERANCE",
    "GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE",
    "GEOMETRIC_TOLERANCE_WITH_MODIFIERS",
];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StepPmiTargetKind {
    AdvancedFace,
    EdgeCurve,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct StepPmiTarget {
    pub entity_id: u64,
    pub kind: StepPmiTargetKind,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct StepShapeAspect {
    pub entity_id: u64,
    pub name: String,
    pub description: String,
    pub product_definition_shape_id: u64,
    pub representation_id: u64,
    pub targets: Vec<StepPmiTarget>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StepPmiMeasureKind {
    LengthMm,
    PlaneAngleRad,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StepBilateralTolerance {
    pub plus_minus_id: u64,
    pub tolerance_value_id: u64,
    pub kind: StepPmiMeasureKind,
    pub lower: f64,
    pub upper: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StepDimensionKind {
    Size {
        shape_aspect_id: u64,
    },
    Location {
        relating_shape_aspect_id: u64,
        related_shape_aspect_id: u64,
    },
}

#[derive(Clone, Debug, PartialEq)]
pub struct StepSemanticDimension {
    pub entity_id: u64,
    pub name: String,
    pub kind: StepDimensionKind,
    pub characteristic_rep_id: u64,
    pub dimension_rep_id: u64,
    pub measure_kind: StepPmiMeasureKind,
    pub nominal_value: f64,
    pub tolerance: Option<StepBilateralTolerance>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StepGeometricToleranceKind {
    Flatness,
    Cylindricity,
    Roundness,
}

#[derive(Clone, Debug, PartialEq)]
pub struct StepGeometricTolerance {
    pub entity_id: u64,
    pub name: String,
    pub description: String,
    pub kind: StepGeometricToleranceKind,
    pub magnitude_mm: f64,
    pub shape_aspect_id: u64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct StepSemanticPmi {
    pub schema: Schema,
    pub length_scale_mm: f64,
    pub shape_aspects: Vec<StepShapeAspect>,
    pub dimensions: Vec<StepSemanticDimension>,
    pub geometric_tolerances: Vec<StepGeometricTolerance>,
}

impl StepSemanticPmi {
    pub fn shape_aspect(&self, id: u64) -> Option<&StepShapeAspect> {
        self.shape_aspects.iter().find(|sa| sa.entity_id == id)
    }

    pub fn targets_for_aspect(&self, id: u64) -> Option<&[StepPmiTarget]> {
        self.shape_aspect(id).map(|sa| sa.targets.as_slice())
    }
}

pub struct ShapeAspectSpec<'a> {
    pub name: &'a str,
    pub description: &'a str,
    pub target_ids: &'a [u64],
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BilateralToleranceSpec {
    pub kind: StepPmiMeasureKind,
    pub lower: f64,
    pub upper: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DimensionTargetSpec {
    Size(usize),
    Location { relating: usize, related: usize },
}

pub struct DimensionSpec<'a> {
    pub name: &'a str,
    pub aspect_indices: DimensionTargetSpec,
    pub measure_kind: StepPmiMeasureKind,
    pub nominal_value: f64,
    pub tolerance: Option<BilateralToleranceSpec>,
}

pub struct GeometricToleranceSpec<'a> {
    pub name: &'a str,
    pub description: &'a str,
    pub kind: StepGeometricToleranceKind,
    pub magnitude_mm: f64,
    pub aspect_index: usize,
}

pub struct SemanticPmiExportSpec<'a> {
    pub representation_id: u64,
    pub product_identifier: &'a str,
    pub product_name: &'a str,
    pub shape_aspects: &'a [ShapeAspectSpec<'a>],
    pub dimensions: &'a [DimensionSpec<'a>],
    pub geometric_tolerances: &'a [GeometricToleranceSpec<'a>],
}

#[derive(Clone, Debug)]
pub struct SemanticPmiExport {
    pub text: String,
    pub shape_aspect_ids: Vec<u64>,
    pub dimension_ids: Vec<u64>,
    pub geometric_tolerance_ids: Vec<u64>,
}

fn text_value(v: &Value, id: u64) -> Result<String, StepError> {
    match v {
        Value::Text(s) => Ok(s.clone()),
        _ => Err(invalid(id)),
    }
}

fn optional_text_value(v: &Value, id: u64) -> Result<String, StepError> {
    match v {
        Value::Omitted => Ok(String::new()),
        Value::Text(s) => Ok(s.clone()),
        _ => Err(invalid(id)),
    }
}

fn valid_text(s: &str, allow_empty: bool) -> bool {
    (allow_empty || !s.is_empty())
        && s.len() <= 256
        && s.is_ascii()
        && !s.chars().any(char::is_control)
}

fn quote(s: &str) -> String {
    format!("'{}'", s.replace('\'', "''"))
}

fn classify_pmi_target(entity: &Entity) -> Result<StepPmiTargetKind, StepError> {
    if entity.component("ADVANCED_FACE").is_some() {
        Ok(StepPmiTargetKind::AdvancedFace)
    } else if entity.component("EDGE_CURVE").is_some() {
        Ok(StepPmiTargetKind::EdgeCurve)
    } else {
        Err(StepError::UnsupportedEntity(entity.id))
    }
}

impl StepFile {
    fn check_radian_unit(&self, unit_id: u64) -> Result<(), StepError> {
        let unit = self.entity(unit_id)?;
        if unit.components.len() != 3
            || unit.component("PLANE_ANGLE_UNIT") != Some(&[][..])
            || unit.component("NAMED_UNIT") != Some(&[Value::Derived][..])
            || unit.component("SI_UNIT")
                != Some(&[Value::Omitted, Value::Enum("RADIAN".into())][..])
        {
            return Err(StepError::UnsupportedEntity(unit_id));
        }
        Ok(())
    }

    fn parse_measure_with_unit(
        &self,
        id: u64,
        require_rep_item: bool,
    ) -> Result<(StepPmiMeasureKind, f64), StepError> {
        let e = self.entity(id)?;
        let (measure_args, is_length, is_angle) = if e.components.len() == 1 {
            if require_rep_item {
                return Err(invalid(id));
            }
            if e.component("LENGTH_MEASURE_WITH_UNIT").is_some() {
                (e.simple("LENGTH_MEASURE_WITH_UNIT", 2)?, true, false)
            } else if e.component("PLANE_ANGLE_MEASURE_WITH_UNIT").is_some() {
                (e.simple("PLANE_ANGLE_MEASURE_WITH_UNIT", 2)?, false, true)
            } else {
                return Err(StepError::UnsupportedEntity(id));
            }
        } else {
            let is_len = e.component("LENGTH_MEASURE_WITH_UNIT") == Some(&[][..]);
            let is_ang = e.component("PLANE_ANGLE_MEASURE_WITH_UNIT") == Some(&[][..]);
            if is_len == is_ang {
                return Err(StepError::UnsupportedEntity(id));
            }
            let expected_len = if require_rep_item { 4 } else { 2 };
            if e.components.len() != expected_len {
                return Err(StepError::UnsupportedEntity(id));
            }
            if require_rep_item {
                if e.component("MEASURE_REPRESENTATION_ITEM") != Some(&[][..]) {
                    return Err(invalid(id));
                }
                let rep = e.component("REPRESENTATION_ITEM").ok_or(invalid(id))?;
                let [label] = rep else {
                    return Err(invalid(id));
                };
                name(label, id)?;
            }
            let mwu = e.component("MEASURE_WITH_UNIT").ok_or(invalid(id))?;
            if mwu.len() != 2 {
                return Err(invalid(id));
            }
            (mwu, is_len, is_ang)
        };

        let unit_id = reference(&measure_args[1], id)?;
        if is_length {
            let raw = match &measure_args[0] {
                Value::Typed(t, a)
                    if (t == "LENGTH_MEASURE" || t == "POSITIVE_LENGTH_MEASURE")
                        && a.len() == 1 =>
                {
                    number(&a[0], id)?
                }
                _ => return Err(invalid(id)),
            };
            let scale = self.unit_scale(unit_id, &mut BTreeSet::new())?;
            let val = raw * scale;
            if !val.is_finite() {
                return Err(invalid(id));
            }
            Ok((StepPmiMeasureKind::LengthMm, val))
        } else if is_angle {
            let raw = match &measure_args[0] {
                Value::Typed(t, a)
                    if (t == "PLANE_ANGLE_MEASURE" || t == "POSITIVE_PLANE_ANGLE_MEASURE")
                        && a.len() == 1 =>
                {
                    number(&a[0], id)?
                }
                _ => return Err(invalid(id)),
            };
            self.check_radian_unit(unit_id)?;
            if !raw.is_finite() {
                return Err(invalid(id));
            }
            Ok((StepPmiMeasureKind::PlaneAngleRad, raw))
        } else {
            Err(StepError::UnsupportedEntity(id))
        }
    }

    /// Collect all `ADVANCED_FACE` and `EDGE_CURVE` IDs reachable from a
    /// `ADVANCED_BREP_SHAPE_REPRESENTATION` to verify semantic PMI targets
    /// actually belong to that representation's B-rep topology.
    fn representation_topology_members(&self, rep_id: u64) -> Result<BTreeSet<u64>, StepError> {
        let mut reachable = BTreeSet::new();
        self.collect_dependencies(rep_id, &mut BTreeSet::new(), &mut reachable)?;
        let mut members = BTreeSet::new();
        for id in reachable {
            let e = self.entity(id)?;
            if e.component("ADVANCED_FACE").is_some() || e.component("EDGE_CURVE").is_some() {
                members.insert(id);
            }
        }
        Ok(members)
    }

    /// Read and strictly validate bounded AP242 semantic PMI: `SHAPE_ASPECT` +
    /// `GEOMETRIC_ITEM_SPECIFIC_USAGE`, `DIMENSIONAL_SIZE` /
    /// `DIMENSIONAL_LOCATION` with `DIMENSIONAL_CHARACTERISTIC_REPRESENTATION`,
    /// `PLUS_MINUS_TOLERANCE` + `TOLERANCE_VALUE`, and datum-free form
    /// geometric tolerances (`FLATNESS_TOLERANCE`, `CYLINDRICITY_TOLERANCE`,
    /// `ROUNDNESS_TOLERANCE`).
    pub fn semantic_pmi(&self) -> Result<StepSemanticPmi, StepError> {
        // 1. Explicitly refuse unsupported GD&T subtypes or tessellated annotations.
        for e in self.entities.values() {
            for c in &e.components {
                if UNSUPPORTED_PMI_ENTITIES.contains(&c.name.as_str()) {
                    return Err(StepError::UnsupportedEntity(e.id));
                }
            }
        }

        let has_pmi = self.entities.values().any(|e| {
            e.components
                .iter()
                .any(|c| SEMANTIC_PMI_KNOWN.contains(&c.name.as_str()))
        });
        if self.schema != Schema::Ap242 {
            if has_pmi {
                return Err(StepError::UnsupportedSchema);
            }
            return Ok(StepSemanticPmi {
                schema: self.schema,
                length_scale_mm: self.length_scale_mm()?,
                shape_aspects: Vec::new(),
                dimensions: Vec::new(),
                geometric_tolerances: Vec::new(),
            });
        }

        let length_scale_mm = self.length_scale_mm()?;

        // 2. Collect GEOMETRIC_ITEM_SPECIFIC_USAGE links grouped by SHAPE_ASPECT ID.
        let mut rep_members_cache: BTreeMap<u64, BTreeSet<u64>> = BTreeMap::new();
        let mut aspect_links: BTreeMap<u64, (u64, Vec<StepPmiTarget>)> = BTreeMap::new();
        for e in self.entities.values() {
            if e.component("GEOMETRIC_ITEM_SPECIFIC_USAGE").is_none() {
                continue;
            }
            self.validate_dependencies(e.id)?;
            let args = e.simple("GEOMETRIC_ITEM_SPECIFIC_USAGE", 5)?;
            name(&args[0], e.id)?;
            optional_text_value(&args[1], e.id)?;
            let sa_id = reference(&args[2], e.id)?;
            let rep_id = reference(&args[3], e.id)?;
            let item_id = reference(&args[4], e.id)?;

            self.entity(sa_id)?.simple("SHAPE_ASPECT", 4)?;
            self.entity(rep_id)?
                .simple("ADVANCED_BREP_SHAPE_REPRESENTATION", 3)?;
            let target_kind = classify_pmi_target(self.entity(item_id)?)?;

            if let std::collections::btree_map::Entry::Vacant(slot) =
                rep_members_cache.entry(rep_id)
            {
                slot.insert(self.representation_topology_members(rep_id)?);
            }
            if !rep_members_cache[&rep_id].contains(&item_id) {
                return Err(invalid(e.id));
            }
            let entry = aspect_links
                .entry(sa_id)
                .or_insert_with(|| (rep_id, Vec::new()));
            if entry.0 != rep_id || entry.1.iter().any(|t| t.entity_id == item_id) {
                return Err(invalid(e.id));
            }
            entry.1.push(StepPmiTarget {
                entity_id: item_id,
                kind: target_kind,
            });
        }

        // 3. Parse all SHAPE_ASPECT entities; reject any dangling aspect with zero links.
        let mut shape_aspects = Vec::new();
        let mut valid_aspects = BTreeSet::new();
        for e in self.entities.values() {
            if e.component("SHAPE_ASPECT").is_none() {
                continue;
            }
            self.validate_dependencies(e.id)?;
            let args = e.simple("SHAPE_ASPECT", 4)?;
            let sa_name = text_value(&args[0], e.id)?;
            let description = optional_text_value(&args[1], e.id)?;
            if !valid_text(&sa_name, false) || !valid_text(&description, true) {
                return Err(invalid(e.id));
            }
            let pds_id = reference(&args[2], e.id)?;
            self.entity(pds_id)?.simple("PRODUCT_DEFINITION_SHAPE", 3)?;
            if enumeration(&args[3], e.id)? != "T" {
                return Err(invalid(e.id));
            }
            let (representation_id, targets) = aspect_links.remove(&e.id).ok_or(invalid(e.id))?;
            if targets.is_empty() {
                return Err(invalid(e.id));
            }
            valid_aspects.insert(e.id);
            shape_aspects.push(StepShapeAspect {
                entity_id: e.id,
                name: sa_name,
                description,
                product_definition_shape_id: pds_id,
                representation_id,
                targets,
            });
        }

        // 4. Parse DIMENSIONAL_CHARACTERISTIC_REPRESENTATION -> SHAPE_DIMENSION_REPRESENTATION.
        let mut dim_rep_map: BTreeMap<u64, (u64, u64, StepPmiMeasureKind, f64)> = BTreeMap::new();
        for e in self.entities.values() {
            if e.component("DIMENSIONAL_CHARACTERISTIC_REPRESENTATION")
                .is_none()
            {
                continue;
            }
            self.validate_dependencies(e.id)?;
            let args = e.simple("DIMENSIONAL_CHARACTERISTIC_REPRESENTATION", 2)?;
            let dim_id = reference(&args[0], e.id)?;
            let sdr_id = reference(&args[1], e.id)?;
            let sdr = self
                .entity(sdr_id)?
                .simple("SHAPE_DIMENSION_REPRESENTATION", 3)?;
            name(&sdr[0], sdr_id)?;
            let [item_val] = list(&sdr[1], sdr_id)? else {
                return Err(invalid(sdr_id));
            };
            let ctx_id = reference(&sdr[2], sdr_id)?;
            if self
                .entity(ctx_id)?
                .component("GEOMETRIC_REPRESENTATION_CONTEXT")
                != Some(&[Value::Integer(3)])
            {
                return Err(invalid(ctx_id));
            }
            let (measure_kind, nominal) =
                self.parse_measure_with_unit(reference(item_val, sdr_id)?, true)?;
            if !nominal.is_finite() || nominal <= 0.0 {
                return Err(invalid(sdr_id));
            }
            if dim_rep_map
                .insert(dim_id, (e.id, sdr_id, measure_kind, nominal))
                .is_some()
            {
                return Err(invalid(e.id));
            }
        }

        // 5. Parse PLUS_MINUS_TOLERANCE -> TOLERANCE_VALUE.
        let mut tol_map: BTreeMap<u64, StepBilateralTolerance> = BTreeMap::new();
        for e in self.entities.values() {
            if e.component("PLUS_MINUS_TOLERANCE").is_none() {
                continue;
            }
            self.validate_dependencies(e.id)?;
            let args = e.simple("PLUS_MINUS_TOLERANCE", 2)?;
            let tv_id = reference(&args[0], e.id)?;
            let dim_id = reference(&args[1], e.id)?;
            let tv = self.entity(tv_id)?.simple("TOLERANCE_VALUE", 2)?;
            let (lo_kind, lower) =
                self.parse_measure_with_unit(reference(&tv[0], tv_id)?, false)?;
            let (hi_kind, upper) =
                self.parse_measure_with_unit(reference(&tv[1], tv_id)?, false)?;
            if lo_kind != hi_kind || lower > upper {
                return Err(invalid(tv_id));
            }
            if tol_map
                .insert(
                    dim_id,
                    StepBilateralTolerance {
                        plus_minus_id: e.id,
                        tolerance_value_id: tv_id,
                        kind: lo_kind,
                        lower,
                        upper,
                    },
                )
                .is_some()
            {
                return Err(invalid(e.id));
            }
        }

        // 6. Parse all DIMENSIONAL_SIZE and DIMENSIONAL_LOCATION records.
        let mut dimensions = Vec::new();
        for e in self.entities.values() {
            let (dim_name, kind) = if e.component("DIMENSIONAL_SIZE").is_some() {
                self.validate_dependencies(e.id)?;
                let args = e.simple("DIMENSIONAL_SIZE", 2)?;
                let sa_id = reference(&args[0], e.id)?;
                let label = text_value(&args[1], e.id)?;
                if !valid_aspects.contains(&sa_id) || !valid_text(&label, false) {
                    return Err(invalid(e.id));
                }
                (
                    label,
                    StepDimensionKind::Size {
                        shape_aspect_id: sa_id,
                    },
                )
            } else if e.component("DIMENSIONAL_LOCATION").is_some() {
                self.validate_dependencies(e.id)?;
                let args = e.simple("DIMENSIONAL_LOCATION", 4)?;
                let label = text_value(&args[0], e.id)?;
                optional_text_value(&args[1], e.id)?;
                let sa1 = reference(&args[2], e.id)?;
                let sa2 = reference(&args[3], e.id)?;
                if !valid_aspects.contains(&sa1)
                    || !valid_aspects.contains(&sa2)
                    || sa1 == sa2
                    || !valid_text(&label, false)
                {
                    return Err(invalid(e.id));
                }
                (
                    label,
                    StepDimensionKind::Location {
                        relating_shape_aspect_id: sa1,
                        related_shape_aspect_id: sa2,
                    },
                )
            } else {
                continue;
            };
            let (characteristic_rep_id, dimension_rep_id, measure_kind, nominal_value) =
                dim_rep_map.remove(&e.id).ok_or(invalid(e.id))?;
            let tolerance = tol_map.remove(&e.id);
            if let Some(t) = tolerance {
                if t.kind != measure_kind {
                    return Err(invalid(t.plus_minus_id));
                }
            }
            dimensions.push(StepSemanticDimension {
                entity_id: e.id,
                name: dim_name,
                kind,
                characteristic_rep_id,
                dimension_rep_id,
                measure_kind,
                nominal_value,
                tolerance,
            });
        }
        // Reject orphan characteristic representations or orphan tolerances.
        if let Some((_, (dcr_id, _, _, _))) = dim_rep_map.into_iter().next() {
            return Err(invalid(dcr_id));
        }
        if let Some((_, tol)) = tol_map.into_iter().next() {
            return Err(invalid(tol.plus_minus_id));
        }

        // 7. Parse supported datum-free form geometric tolerances.
        let mut geometric_tolerances = Vec::new();
        for e in self.entities.values() {
            let gt_kind = if e.component("FLATNESS_TOLERANCE").is_some() {
                StepGeometricToleranceKind::Flatness
            } else if e.component("CYLINDRICITY_TOLERANCE").is_some() {
                StepGeometricToleranceKind::Cylindricity
            } else if e.component("ROUNDNESS_TOLERANCE").is_some() {
                StepGeometricToleranceKind::Roundness
            } else {
                continue;
            };
            self.validate_dependencies(e.id)?;
            let comp_name = match gt_kind {
                StepGeometricToleranceKind::Flatness => "FLATNESS_TOLERANCE",
                StepGeometricToleranceKind::Cylindricity => "CYLINDRICITY_TOLERANCE",
                StepGeometricToleranceKind::Roundness => "ROUNDNESS_TOLERANCE",
            };
            let args = e.simple(comp_name, 4)?;
            let gt_name = text_value(&args[0], e.id)?;
            let description = optional_text_value(&args[1], e.id)?;
            if !valid_text(&gt_name, false) || !valid_text(&description, true) {
                return Err(invalid(e.id));
            }
            let (m_kind, magnitude_mm) =
                self.parse_measure_with_unit(reference(&args[2], e.id)?, false)?;
            if m_kind != StepPmiMeasureKind::LengthMm
                || !magnitude_mm.is_finite()
                || magnitude_mm <= 0.0
            {
                return Err(invalid(e.id));
            }
            let sa_id = reference(&args[3], e.id)?;
            if !valid_aspects.contains(&sa_id) {
                return Err(invalid(e.id));
            }
            geometric_tolerances.push(StepGeometricTolerance {
                entity_id: e.id,
                name: gt_name,
                description,
                kind: gt_kind,
                magnitude_mm,
                shape_aspect_id: sa_id,
            });
        }

        Ok(StepSemanticPmi {
            schema: self.schema,
            length_scale_mm,
            shape_aspects,
            dimensions,
            geometric_tolerances,
        })
    }
}

/// Deterministically append bounded AP242 semantic PMI to an existing valid
/// AP242 STEP document without modifying any existing geometry/topology entity
/// IDs, then immediately self-verify via `StepFile::semantic_pmi`.
pub fn export_ap242_with_semantic_pmi(
    base_step: &str,
    spec: &SemanticPmiExportSpec<'_>,
) -> Result<SemanticPmiExport, StepError> {
    if spec.shape_aspects.is_empty()
        || (spec.dimensions.is_empty() && spec.geometric_tolerances.is_empty())
        || !valid_text(spec.product_identifier, false)
        || !valid_text(spec.product_name, false)
    {
        return Err(Error::InvalidInput.into());
    }
    let parsed_base = StepFile::parse(base_step)?;
    if parsed_base.schema() != Schema::Ap242 {
        return Err(StepError::UnsupportedSchema);
    }
    let rep_args = parsed_base
        .entity(spec.representation_id)?
        .simple("ADVANCED_BREP_SHAPE_REPRESENTATION", 3)?;
    let ctx3d_id = reference(&rep_args[2], spec.representation_id)?;
    let members = parsed_base.representation_topology_members(spec.representation_id)?;

    // Locate mm length unit and radian angle unit from ctx3d_id.
    let ctx = parsed_base.entity(ctx3d_id)?;
    let [units_val] = ctx
        .component("GLOBAL_UNIT_ASSIGNED_CONTEXT")
        .ok_or(StepError::AmbiguousUnits)?
    else {
        return Err(invalid(ctx3d_id));
    };
    let mut len_unit_id = None;
    let mut ang_unit_id = None;
    for u in list(units_val, ctx3d_id)? {
        let uid = reference(u, ctx3d_id)?;
        let ue = parsed_base.entity(uid)?;
        if ue.component("LENGTH_UNIT").is_some() {
            len_unit_id = Some(uid);
        } else if ue.component("PLANE_ANGLE_UNIT").is_some() {
            ang_unit_id = Some(uid);
        }
    }
    let len_unit_id = len_unit_id.ok_or(StepError::AmbiguousUnits)?;
    let ang_unit_id = ang_unit_id.ok_or(StepError::AmbiguousUnits)?;
    if parsed_base.unit_scale(len_unit_id, &mut BTreeSet::new())? != 1.0 {
        return Err(StepError::AmbiguousUnits);
    }
    parsed_base.check_radian_unit(ang_unit_id)?;

    // Validate specs before writing.
    for sa in spec.shape_aspects {
        if !valid_text(sa.name, false)
            || !valid_text(sa.description, true)
            || sa.target_ids.is_empty()
        {
            return Err(Error::InvalidInput.into());
        }
        let mut uniq = BTreeSet::new();
        for &tid in sa.target_ids {
            if !uniq.insert(tid) || !members.contains(&tid) {
                return Err(Error::InvalidInput.into());
            }
            classify_pmi_target(parsed_base.entity(tid)?)?;
        }
    }

    const FOOTER: &str = "ENDSEC;\nEND-ISO-10303-21;\n";
    let prefix = base_step
        .strip_suffix(FOOTER)
        .ok_or(Error::ConstraintViolation)?;
    let mut text = String::from(prefix);
    let mut next = parsed_base
        .entities
        .keys()
        .next_back()
        .copied()
        .ok_or(Error::ConstraintViolation)?;

    let mut add = |body: String| -> u64 {
        next += 1;
        let id = next;
        let _ = writeln!(text, "#{id}={body};");
        id
    };

    // Reuse existing PRODUCT_DEFINITION_SHAPE linked to spec.representation_id, or emit one.
    let mut pds_id = None;
    for e in parsed_base.entities.values() {
        if let Some(a) = e.component("SHAPE_DEFINITION_REPRESENTATION") {
            if a.len() == 2 && reference(&a[1], e.id).ok() == Some(spec.representation_id) {
                pds_id = Some(reference(&a[0], e.id)?);
                break;
            }
        }
    }
    let pds_id = match pds_id {
        Some(id) => id,
        None => {
            let ac = add("APPLICATION_CONTEXT('managed model based 3d engineering')".into());
            let pc = add(format!("PRODUCT_CONTEXT('',#{ac},'mechanical')"));
            let pr = add(format!(
                "PRODUCT({},{},'',(#{pc}))",
                quote(spec.product_identifier),
                quote(spec.product_name)
            ));
            let pf = add(format!("PRODUCT_DEFINITION_FORMATION('1','',#{pr})"));
            let dc = add(format!(
                "PRODUCT_DEFINITION_CONTEXT('part definition',#{ac},'design')"
            ));
            let pd = add(format!("PRODUCT_DEFINITION('design','',#{pf},#{dc})"));
            let pds = add(format!("PRODUCT_DEFINITION_SHAPE('','',#{pd})"));
            add(format!(
                "SHAPE_DEFINITION_REPRESENTATION(#{pds},#{})",
                spec.representation_id
            ));
            pds
        }
    };

    let mut shape_aspect_ids = Vec::with_capacity(spec.shape_aspects.len());
    for sa in spec.shape_aspects {
        let sa_id = add(format!(
            "SHAPE_ASPECT({},{},#{pds_id},.T.)",
            quote(sa.name),
            quote(sa.description)
        ));
        for &tid in sa.target_ids {
            add(format!(
                "GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#{sa_id},#{},#{tid})",
                spec.representation_id
            ));
        }
        shape_aspect_ids.push(sa_id);
    }

    let mut dimension_ids = Vec::with_capacity(spec.dimensions.len());
    for d in spec.dimensions {
        if !valid_text(d.name, false) || !d.nominal_value.is_finite() || d.nominal_value <= 0.0 {
            return Err(Error::InvalidInput.into());
        }
        let dim_id = match d.aspect_indices {
            DimensionTargetSpec::Size(idx) => {
                let &sa_id = shape_aspect_ids.get(idx).ok_or(Error::InvalidInput)?;
                add(format!("DIMENSIONAL_SIZE(#{sa_id},{})", quote(d.name)))
            }
            DimensionTargetSpec::Location { relating, related } => {
                if relating == related {
                    return Err(Error::InvalidInput.into());
                }
                let &sa1 = shape_aspect_ids.get(relating).ok_or(Error::InvalidInput)?;
                let &sa2 = shape_aspect_ids.get(related).ok_or(Error::InvalidInput)?;
                add(format!(
                    "DIMENSIONAL_LOCATION({},'',#{sa1},#{sa2})",
                    quote(d.name)
                ))
            }
        };
        let nom_id = match d.measure_kind {
            StepPmiMeasureKind::LengthMm => add(format!(
                "(LENGTH_MEASURE_WITH_UNIT() MEASURE_WITH_UNIT(LENGTH_MEASURE({}),#{len_unit_id}) MEASURE_REPRESENTATION_ITEM() REPRESENTATION_ITEM('nominal value'))",
                real(d.nominal_value)
            )),
            StepPmiMeasureKind::PlaneAngleRad => add(format!(
                "(MEASURE_REPRESENTATION_ITEM() MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE({}),#{ang_unit_id}) PLANE_ANGLE_MEASURE_WITH_UNIT() REPRESENTATION_ITEM('nominal value'))",
                real(d.nominal_value)
            )),
        };
        let sdr_id = add(format!(
            "SHAPE_DIMENSION_REPRESENTATION({},(#{nom_id}),#{ctx3d_id})",
            quote(d.name)
        ));
        add(format!(
            "DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#{dim_id},#{sdr_id})"
        ));
        if let Some(tol) = d.tolerance {
            if tol.kind != d.measure_kind
                || !tol.lower.is_finite()
                || !tol.upper.is_finite()
                || tol.lower > tol.upper
            {
                return Err(Error::InvalidInput.into());
            }
            let (lo_id, hi_id) = match tol.kind {
                StepPmiMeasureKind::LengthMm => (
                    add(format!(
                        "(LENGTH_MEASURE_WITH_UNIT() MEASURE_WITH_UNIT(LENGTH_MEASURE({}),#{len_unit_id}))",
                        real(tol.lower)
                    )),
                    add(format!(
                        "(LENGTH_MEASURE_WITH_UNIT() MEASURE_WITH_UNIT(LENGTH_MEASURE({}),#{len_unit_id}))",
                        real(tol.upper)
                    )),
                ),
                StepPmiMeasureKind::PlaneAngleRad => (
                    add(format!(
                        "(MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE({}),#{ang_unit_id}) PLANE_ANGLE_MEASURE_WITH_UNIT())",
                        real(tol.lower)
                    )),
                    add(format!(
                        "(MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE({}),#{ang_unit_id}) PLANE_ANGLE_MEASURE_WITH_UNIT())",
                        real(tol.upper)
                    )),
                ),
            };
            let tv_id = add(format!("TOLERANCE_VALUE(#{lo_id},#{hi_id})"));
            add(format!("PLUS_MINUS_TOLERANCE(#{tv_id},#{dim_id})"));
        }
        dimension_ids.push(dim_id);
    }

    let mut geometric_tolerance_ids = Vec::with_capacity(spec.geometric_tolerances.len());
    for gt in spec.geometric_tolerances {
        if !valid_text(gt.name, false)
            || !valid_text(gt.description, true)
            || !gt.magnitude_mm.is_finite()
            || gt.magnitude_mm <= 0.0
        {
            return Err(Error::InvalidInput.into());
        }
        let &sa_id = shape_aspect_ids
            .get(gt.aspect_index)
            .ok_or(Error::InvalidInput)?;
        let mag_id = add(format!(
            "(LENGTH_MEASURE_WITH_UNIT() MEASURE_WITH_UNIT(LENGTH_MEASURE({}),#{len_unit_id}))",
            real(gt.magnitude_mm)
        ));
        let kw = match gt.kind {
            StepGeometricToleranceKind::Flatness => "FLATNESS_TOLERANCE",
            StepGeometricToleranceKind::Cylindricity => "CYLINDRICITY_TOLERANCE",
            StepGeometricToleranceKind::Roundness => "ROUNDNESS_TOLERANCE",
        };
        let gt_id = add(format!(
            "{kw}({},{},#{mag_id},#{sa_id})",
            quote(gt.name),
            quote(gt.description)
        ));
        geometric_tolerance_ids.push(gt_id);
    }

    text.push_str(FOOTER);

    // Self-verify round-trip semantic PMI before returning.
    let verified = StepFile::parse(&text)?;
    let read = verified.semantic_pmi()?;
    if read.shape_aspects.len() != shape_aspect_ids.len()
        || read.dimensions.len() != dimension_ids.len()
        || read.geometric_tolerances.len() != geometric_tolerance_ids.len()
    {
        return Err(Error::ConstraintViolation.into());
    }

    Ok(SemanticPmiExport {
        text,
        shape_aspect_ids,
        dimension_ids,
        geometric_tolerance_ids,
    })
}
