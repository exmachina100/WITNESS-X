//! Bounded ISO 10303-46 / AP242 / AP214 color and layer presentation metadata.
//! Supports surface fill colors (`COLOUR_RGB`, `DRAUGHTING_PRE_DEFINED_COLOUR`),
//! `STYLED_ITEM` / `OVER_RIDING_STYLED_ITEM` inside
//! `MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION`, and
//! `PRESENTATION_LAYER_ASSIGNMENT`. No curve/text/transparency/PMI claim.

use super::{
    enumeration, export_edited_shell, invalid, list, name, number, real, reference,
    EditedShellStepExport, Entity, Schema, StepError, StepFile, Value,
};
use crate::sewing::NativeHoledTrimShell;
use crate::Error;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

pub(super) const PRESENTATION_KNOWN: &[&str] = &[
    "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION",
    "STYLED_ITEM",
    "OVER_RIDING_STYLED_ITEM",
    "CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM",
    "PRESENTATION_STYLE_BY_CONTEXT",
    "SPECIFIED_HIGHER_USAGE_OCCURRENCE",
    "PRESENTATION_STYLE_ASSIGNMENT",
    "SURFACE_STYLE_USAGE",
    "SURFACE_SIDE_STYLE",
    "SURFACE_STYLE_FILL_AREA",
    "FILL_AREA_STYLE",
    "FILL_AREA_STYLE_COLOUR",
    "COLOUR_RGB",
    "DRAUGHTING_PRE_DEFINED_COLOUR",
    "PRESENTATION_LAYER_ASSIGNMENT",
];

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StepColorRgb {
    pub red: f64,
    pub green: f64,
    pub blue: f64,
}

impl StepColorRgb {
    pub fn new(red: f64, green: f64, blue: f64) -> Result<Self, StepError> {
        if ![red, green, blue]
            .iter()
            .all(|c| c.is_finite() && (0.0..=1.0).contains(c))
        {
            return Err(Error::InvalidInput.into());
        }
        Ok(Self { red, green, blue })
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StepPredefinedColor {
    Black,
    Red,
    Green,
    Blue,
    Yellow,
    Magenta,
    Cyan,
    White,
}

impl StepPredefinedColor {
    fn from_step_name(value: &str) -> Option<Self> {
        match value {
            "black" => Some(Self::Black),
            "red" => Some(Self::Red),
            "green" => Some(Self::Green),
            "blue" => Some(Self::Blue),
            "yellow" => Some(Self::Yellow),
            "magenta" => Some(Self::Magenta),
            "cyan" => Some(Self::Cyan),
            "white" => Some(Self::White),
            _ => None,
        }
    }

    pub fn rgb(self) -> StepColorRgb {
        match self {
            Self::Black => StepColorRgb {
                red: 0.0,
                green: 0.0,
                blue: 0.0,
            },
            Self::Red => StepColorRgb {
                red: 1.0,
                green: 0.0,
                blue: 0.0,
            },
            Self::Green => StepColorRgb {
                red: 0.0,
                green: 1.0,
                blue: 0.0,
            },
            Self::Blue => StepColorRgb {
                red: 0.0,
                green: 0.0,
                blue: 1.0,
            },
            Self::Yellow => StepColorRgb {
                red: 1.0,
                green: 1.0,
                blue: 0.0,
            },
            Self::Magenta => StepColorRgb {
                red: 1.0,
                green: 0.0,
                blue: 1.0,
            },
            Self::Cyan => StepColorRgb {
                red: 0.0,
                green: 1.0,
                blue: 1.0,
            },
            Self::White => StepColorRgb {
                red: 1.0,
                green: 1.0,
                blue: 1.0,
            },
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum StepColor {
    Rgb { name: String, rgb: StepColorRgb },
    Predefined(StepPredefinedColor),
}

impl StepColor {
    pub fn rgb(&self) -> StepColorRgb {
        match self {
            Self::Rgb { rgb, .. } => *rgb,
            Self::Predefined(c) => c.rgb(),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum StepSurfaceSide {
    Positive,
    Negative,
    Both,
}

impl StepSurfaceSide {
    fn from_step_enum(value: &str) -> Option<Self> {
        match value {
            "POSITIVE" => Some(Self::Positive),
            "NEGATIVE" => Some(Self::Negative),
            "BOTH" => Some(Self::Both),
            _ => None,
        }
    }

    fn as_step_enum(self) -> &'static str {
        match self {
            Self::Positive => ".POSITIVE.",
            Self::Negative => ".NEGATIVE.",
            Self::Both => ".BOTH.",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StepPresentationTargetKind {
    ManifoldSolidBrep,
    BrepWithVoids,
    ClosedShell,
    OpenShell,
    AdvancedFace,
    BsplineSurface,
}

#[derive(Clone, Debug, PartialEq)]
pub struct StepStyledItem {
    pub entity_id: u64,
    pub name: String,
    pub target_id: u64,
    pub target_kind: StepPresentationTargetKind,
    pub side: StepSurfaceSide,
    pub color: StepColor,
    pub overridden_style_id: Option<u64>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct StepLayerAssignment {
    pub entity_id: u64,
    pub name: String,
    pub description: String,
    pub target_ids: Vec<u64>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct StepPresentationMetadata {
    pub schema: Schema,
    pub presentation_representation_ids: Vec<u64>,
    pub styled_items: Vec<StepStyledItem>,
    pub layers: Vec<StepLayerAssignment>,
}

impl StepPresentationMetadata {
    /// Resolve the effective RGB color for a target entity (e.g., an
    /// `ADVANCED_FACE`), optionally falling back to a parent entity (e.g., its
    /// owning `MANIFOLD_SOLID_BREP`). Face/target overrides take precedence
    /// over base styles; `.BOTH.` and `.POSITIVE.` take precedence over
    /// `.NEGATIVE.`.
    pub fn effective_color_for_target(
        &self,
        target_id: u64,
        fallback_parent_id: Option<u64>,
    ) -> Option<StepColorRgb> {
        let pick = |id: u64| {
            let mut best: Option<(u8, StepColorRgb)> = None;
            for item in &self.styled_items {
                if item.target_id != id {
                    continue;
                }
                let override_rank = if item.overridden_style_id.is_some() {
                    4
                } else {
                    0
                };
                let side_rank = match item.side {
                    StepSurfaceSide::Both => 3,
                    StepSurfaceSide::Positive => 2,
                    StepSurfaceSide::Negative => 1,
                };
                let rank = override_rank + side_rank;
                if best.is_none_or(|(b, _)| rank > b) {
                    best = Some((rank, item.color.rgb()));
                }
            }
            best.map(|(_, rgb)| rgb)
        };
        pick(target_id).or_else(|| fallback_parent_id.and_then(pick))
    }

    /// Return all assigned layer names containing `target_id` in entity order.
    pub fn layers_for_target(&self, target_id: u64) -> Vec<&str> {
        self.layers
            .iter()
            .filter(|layer| layer.target_ids.contains(&target_id))
            .map(|layer| layer.name.as_str())
            .collect()
    }
}

pub struct FaceColorSpec<'a> {
    pub native_face_id: u64,
    pub color_name: &'a str,
    pub rgb: StepColorRgb,
    pub side: StepSurfaceSide,
}

pub struct LayerSpec<'a> {
    pub name: &'a str,
    pub description: &'a str,
    pub include_solid: bool,
    pub native_face_ids: &'a [u64],
}

pub struct StyledShellSpec<'a> {
    pub solid_color_name: Option<&'a str>,
    pub solid_color: Option<StepColorRgb>,
    pub solid_side: StepSurfaceSide,
    pub face_colors: &'a [FaceColorSpec<'a>],
    pub layers: &'a [LayerSpec<'a>],
}

#[derive(Clone, Debug)]
pub struct StyledEditedShellStepExport {
    pub base: EditedShellStepExport,
    pub text: String,
    pub presentation_representation_id: Option<u64>,
    pub solid_styled_item_id: Option<u64>,
    pub face_styled_item_ids: BTreeMap<u64, u64>,
    pub layer_ids: BTreeMap<String, u64>,
}

pub(super) fn text_value(v: &Value, id: u64) -> Result<String, StepError> {
    match v {
        Value::Text(s) => Ok(s.clone()),
        _ => Err(invalid(id)),
    }
}

pub(super) fn valid_text(s: &str, allow_empty: bool) -> bool {
    (allow_empty || !s.is_empty())
        && s.len() <= 256
        && s.is_ascii()
        && !s.chars().any(char::is_control)
}

pub(super) fn quote(s: &str) -> String {
    format!("'{}'", s.replace('\'', "''"))
}

pub(super) fn classify_target(entity: &Entity) -> Result<StepPresentationTargetKind, StepError> {
    if entity.component("MANIFOLD_SOLID_BREP").is_some() {
        Ok(StepPresentationTargetKind::ManifoldSolidBrep)
    } else if entity.component("BREP_WITH_VOIDS").is_some() {
        Ok(StepPresentationTargetKind::BrepWithVoids)
    } else if entity.component("CLOSED_SHELL").is_some() {
        Ok(StepPresentationTargetKind::ClosedShell)
    } else if entity.component("OPEN_SHELL").is_some() {
        Ok(StepPresentationTargetKind::OpenShell)
    } else if entity.component("ADVANCED_FACE").is_some() {
        Ok(StepPresentationTargetKind::AdvancedFace)
    } else if entity.component("B_SPLINE_SURFACE_WITH_KNOTS").is_some() {
        Ok(StepPresentationTargetKind::BsplineSurface)
    } else {
        Err(StepError::UnsupportedEntity(entity.id))
    }
}

impl StepFile {
    pub(super) fn is_ap203_ed1(&self) -> bool {
        self.schema == Schema::Ap203
            && self.schema_name.split_ascii_whitespace().next() == Some("CONFIG_CONTROL_DESIGN")
    }

    fn parse_color(&self, id: u64) -> Result<StepColor, StepError> {
        let entity = self.entity(id)?;
        if entity.component("COLOUR_RGB").is_some() {
            let args = entity.simple("COLOUR_RGB", 4)?;
            let label = text_value(&args[0], id)?;
            let r = number(&args[1], id)?;
            let g = number(&args[2], id)?;
            let b = number(&args[3], id)?;
            let rgb = StepColorRgb::new(r, g, b).map_err(|_| invalid(id))?;
            Ok(StepColor::Rgb { name: label, rgb })
        } else if entity.component("DRAUGHTING_PRE_DEFINED_COLOUR").is_some() {
            let args = entity.simple("DRAUGHTING_PRE_DEFINED_COLOUR", 1)?;
            let label = text_value(&args[0], id)?;
            let color = StepPredefinedColor::from_step_name(&label).ok_or(invalid(id))?;
            Ok(StepColor::Predefined(color))
        } else {
            Err(StepError::UnsupportedEntity(id))
        }
    }

    pub(super) fn parse_surface_style_usage(
        &self,
        id: u64,
    ) -> Result<(StepSurfaceSide, StepColor), StepError> {
        let usage = self.entity(id)?.simple("SURFACE_STYLE_USAGE", 2)?;
        let side =
            StepSurfaceSide::from_step_enum(enumeration(&usage[0], id)?).ok_or(invalid(id))?;
        let side_style_id = reference(&usage[1], id)?;
        let side_style = self
            .entity(side_style_id)?
            .simple("SURFACE_SIDE_STYLE", 2)?;
        name(&side_style[0], side_style_id)?;
        let style_refs = list(&side_style[1], side_style_id)?;
        if style_refs.len() != 1 {
            return Err(if style_refs.is_empty() {
                invalid(side_style_id)
            } else {
                StepError::UnsupportedEntity(side_style_id)
            });
        }
        let fill_wrapper_id = reference(&style_refs[0], side_style_id)?;
        let fill_wrapper = self
            .entity(fill_wrapper_id)?
            .simple("SURFACE_STYLE_FILL_AREA", 1)?;
        let fill_area_id = reference(&fill_wrapper[0], fill_wrapper_id)?;
        let fill_area = self.entity(fill_area_id)?.simple("FILL_AREA_STYLE", 2)?;
        name(&fill_area[0], fill_area_id)?;
        let fill_styles = list(&fill_area[1], fill_area_id)?;
        if fill_styles.len() != 1 {
            return Err(if fill_styles.is_empty() {
                invalid(fill_area_id)
            } else {
                StepError::UnsupportedEntity(fill_area_id)
            });
        }
        let fill_colour_id = reference(&fill_styles[0], fill_area_id)?;
        let fill_colour = self
            .entity(fill_colour_id)?
            .simple("FILL_AREA_STYLE_COLOUR", 2)?;
        name(&fill_colour[0], fill_colour_id)?;
        let colour_id = reference(&fill_colour[1], fill_colour_id)?;
        let color = self.parse_color(colour_id)?;
        Ok((side, color))
    }

    pub(super) fn parse_styled_item(&self, id: u64) -> Result<Vec<StepStyledItem>, StepError> {
        let entity = self.entity(id)?;
        let (args, overridden_style_id) = if entity.component("STYLED_ITEM").is_some() {
            (entity.simple("STYLED_ITEM", 3)?, None)
        } else if entity.component("OVER_RIDING_STYLED_ITEM").is_some() {
            let a = entity.simple("OVER_RIDING_STYLED_ITEM", 4)?;
            let base_id = reference(&a[3], id)?;
            if base_id == id || self.entity(base_id)?.component("STYLED_ITEM").is_none() {
                return Err(invalid(id));
            }
            (a, Some(base_id))
        } else {
            return Err(StepError::UnsupportedEntity(id));
        };
        let label = text_value(&args[0], id)?;
        let style_refs = list(&args[1], id)?;
        if style_refs.is_empty() {
            return Err(invalid(id));
        }
        let target_id = reference(&args[2], id)?;
        let target_kind = classify_target(self.entity(target_id)?)?;

        let mut results = Vec::new();
        for style_ref in style_refs {
            let style_id = reference(style_ref, id)?;
            let style_entity = self.entity(style_id)?;
            if style_entity
                .component("PRESENTATION_STYLE_ASSIGNMENT")
                .is_some()
            {
                let psa = style_entity.simple("PRESENTATION_STYLE_ASSIGNMENT", 1)?;
                let assigned = list(&psa[0], style_id)?;
                if assigned.is_empty() {
                    return Err(invalid(style_id));
                }
                for item in assigned {
                    let ssu_id = reference(item, style_id)?;
                    let (side, color) = self.parse_surface_style_usage(ssu_id)?;
                    results.push(StepStyledItem {
                        entity_id: id,
                        name: label.clone(),
                        target_id,
                        target_kind,
                        side,
                        color,
                        overridden_style_id,
                    });
                }
            } else if self.schema == Schema::Ap242
                && style_entity.component("SURFACE_STYLE_USAGE").is_some()
            {
                let (side, color) = self.parse_surface_style_usage(style_id)?;
                results.push(StepStyledItem {
                    entity_id: id,
                    name: label.clone(),
                    target_id,
                    target_kind,
                    side,
                    color,
                    overridden_style_id,
                });
            } else {
                return Err(StepError::UnsupportedEntity(style_id));
            }
        }
        Ok(results)
    }

    /// Read and validate AP242/AP214 color presentation and layer metadata.
    /// Explicitly rejects AP203 edition 1 (`CONFIG_CONTROL_DESIGN`) files that
    /// carry presentation records, out-of-range RGB values, unsupported style
    /// subtypes, conflicting duplicate styles, orphan `STYLED_ITEM` records,
    /// non-geometric targets, and invalid or duplicate layer assignments.
    pub fn presentation_metadata(&self) -> Result<StepPresentationMetadata, StepError> {
        let has_presentation = self.entities.values().any(|e| {
            e.components
                .iter()
                .any(|c| PRESENTATION_KNOWN.contains(&c.name.as_str()))
        });
        if self.is_ap203_ed1() {
            if has_presentation {
                return Err(StepError::UnsupportedSchema);
            }
            return Ok(StepPresentationMetadata {
                schema: self.schema,
                presentation_representation_ids: Vec::new(),
                styled_items: Vec::new(),
                layers: Vec::new(),
            });
        }

        let mut presentation_representation_ids = Vec::new();
        let mut referenced_styled_ids = BTreeSet::new();
        let mut styled_items = Vec::new();
        let mut seen_target_sides = BTreeSet::new();

        for entity in self.entities.values() {
            if entity
                .component("MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION")
                .is_none()
            {
                continue;
            }
            self.validate_dependencies(entity.id)?;
            let args =
                entity.simple("MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION", 3)?;
            name(&args[0], entity.id)?;
            let ctx_id = reference(&args[2], entity.id)?;
            if self
                .entity(ctx_id)?
                .component("GEOMETRIC_REPRESENTATION_CONTEXT")
                != Some(&[Value::Integer(3)])
            {
                return Err(invalid(ctx_id));
            }
            let items = list(&args[1], entity.id)?;
            if items.is_empty() {
                return Err(invalid(entity.id));
            }
            let mut local_seen = BTreeSet::new();
            for item_val in items {
                let item_id = reference(item_val, entity.id)?;
                if !local_seen.insert(item_id) {
                    return Err(invalid(entity.id));
                }
                referenced_styled_ids.insert(item_id);
                for parsed in self.parse_styled_item(item_id)? {
                    let key = (
                        parsed.target_id,
                        parsed.side,
                        parsed.overridden_style_id.is_some(),
                    );
                    if !seen_target_sides.insert(key) {
                        return Err(invalid(parsed.entity_id));
                    }
                    styled_items.push(parsed);
                }
            }
            presentation_representation_ids.push(entity.id);
        }

        // Reject orphan STYLED_ITEM / OVER_RIDING_STYLED_ITEM records outside
        // any MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION.
        for entity in self.entities.values() {
            if (entity.component("STYLED_ITEM").is_some()
                || entity.component("OVER_RIDING_STYLED_ITEM").is_some())
                && !referenced_styled_ids.contains(&entity.id)
            {
                return Err(invalid(entity.id));
            }
        }

        let mut layers = Vec::new();
        let mut seen_layer_names = BTreeSet::new();
        for entity in self.entities.values() {
            if entity.component("PRESENTATION_LAYER_ASSIGNMENT").is_none() {
                continue;
            }
            self.validate_dependencies(entity.id)?;
            let args = entity.simple("PRESENTATION_LAYER_ASSIGNMENT", 3)?;
            let layer_name = text_value(&args[0], entity.id)?;
            let description = text_value(&args[1], entity.id)?;
            if !valid_text(&layer_name, false)
                || !valid_text(&description, true)
                || !seen_layer_names.insert(layer_name.clone())
            {
                return Err(invalid(entity.id));
            }
            let item_refs = list(&args[2], entity.id)?;
            if item_refs.is_empty() {
                return Err(invalid(entity.id));
            }
            let mut target_ids = Vec::with_capacity(item_refs.len());
            let mut unique_targets = BTreeSet::new();
            for item_val in item_refs {
                let target_id = reference(item_val, entity.id)?;
                if !unique_targets.insert(target_id) {
                    return Err(invalid(entity.id));
                }
                classify_target(self.entity(target_id)?)?;
                target_ids.push(target_id);
            }
            layers.push(StepLayerAssignment {
                entity_id: entity.id,
                name: layer_name,
                description,
                target_ids,
            });
        }

        Ok(StepPresentationMetadata {
            schema: self.schema,
            presentation_representation_ids,
            styled_items,
            layers,
        })
    }
}

fn validate_color_rgb(rgb: StepColorRgb) -> Result<(), StepError> {
    StepColorRgb::new(rgb.red, rgb.green, rgb.blue).map(|_| ())
}

pub(super) fn emit_surface_style_usage(
    out: &mut String,
    next: &mut u64,
    color_name: &str,
    rgb: StepColorRgb,
    side: StepSurfaceSide,
) -> u64 {
    let mut add = |body: String| -> u64 {
        *next += 1;
        let id = *next;
        let _ = writeln!(out, "#{id}={body};");
        id
    };
    let cid = add(format!(
        "COLOUR_RGB({},{},{},{})",
        quote(color_name),
        real(rgb.red),
        real(rgb.green),
        real(rgb.blue)
    ));
    let fasc = add(format!("FILL_AREA_STYLE_COLOUR('',#{cid})"));
    let fas = add(format!("FILL_AREA_STYLE('',(#{fasc}))"));
    let ssfa = add(format!("SURFACE_STYLE_FILL_AREA(#{fas})"));
    let sss = add(format!("SURFACE_SIDE_STYLE('',(#{ssfa}))"));
    add(format!(
        "SURFACE_STYLE_USAGE({},#{sss})",
        side.as_step_enum()
    ))
}
pub(super) fn emit_style_assignment(
    out: &mut String,
    next: &mut u64,
    color_name: &str,
    rgb: StepColorRgb,
    side: StepSurfaceSide,
) -> u64 {
    let ssu = emit_surface_style_usage(out, next, color_name, rgb, side);
    *next += 1;
    let id = *next;
    let _ = writeln!(out, "#{id}=PRESENTATION_STYLE_ASSIGNMENT((#{ssu}));");
    id
}

pub(super) fn emit_styled_item(
    out: &mut String,
    next: &mut u64,
    color_name: &str,
    rgb: StepColorRgb,
    side: StepSurfaceSide,
    target_id: u64,
) -> u64 {
    let psa = emit_style_assignment(out, next, color_name, rgb, side);
    *next += 1;
    let id = *next;
    let _ = writeln!(out, "#{id}=STYLED_ITEM('',(#{psa}),#{target_id});");
    id
}

/// Export an edited closed native shell to AP242 with deterministic
/// `MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION` color styles and
/// `PRESENTATION_LAYER_ASSIGNMENT` layers, then independently verify both
/// native geometry and presentation metadata round-trip.
pub fn export_styled_edited_shell(
    shell: &NativeHoledTrimShell,
    spec: &StyledShellSpec<'_>,
) -> Result<StyledEditedShellStepExport, StepError> {
    if spec.solid_color.is_none() && spec.face_colors.is_empty() && spec.layers.is_empty() {
        return Err(Error::InvalidInput.into());
    }
    if let Some(rgb) = spec.solid_color {
        validate_color_rgb(rgb)?;
        if let Some(name_str) = spec.solid_color_name {
            if !valid_text(name_str, true) {
                return Err(Error::InvalidInput.into());
            }
        }
    }
    let valid_faces: BTreeSet<u64> = shell.faces().iter().map(|f| f.id).collect();
    let mut seen_faces = BTreeSet::new();
    for fc in spec.face_colors {
        validate_color_rgb(fc.rgb)?;
        if !valid_text(fc.color_name, true)
            || !valid_faces.contains(&fc.native_face_id)
            // The public export map identifies one styled item per face.
            // Distinct side styles for the same face cannot be reported
            // faithfully by that map; explicitly refuse rather than overwrite.
            || !seen_faces.insert(fc.native_face_id)
        {
            return Err(Error::InvalidInput.into());
        }
    }
    let mut seen_layers = BTreeSet::new();
    for layer in spec.layers {
        if !valid_text(layer.name, false)
            || !valid_text(layer.description, true)
            || !seen_layers.insert(layer.name)
            || (!layer.include_solid && layer.native_face_ids.is_empty())
        {
            return Err(Error::InvalidInput.into());
        }
        let mut unique_faces = BTreeSet::new();
        for &fid in layer.native_face_ids {
            if !valid_faces.contains(&fid) || !unique_faces.insert(fid) {
                return Err(Error::InvalidInput.into());
            }
        }
    }

    let base = export_edited_shell(shell)?;
    let parsed_base = StepFile::parse(&base.text)?;
    let mut next = parsed_base
        .entities
        .keys()
        .next_back()
        .copied()
        .ok_or(Error::ConstraintViolation)?;
    const FOOTER: &str = "ENDSEC;\nEND-ISO-10303-21;\n";
    let prefix = base
        .text
        .strip_suffix(FOOTER)
        .ok_or(Error::ConstraintViolation)?;
    let mut text = String::from(prefix);

    let mut styled_ids = Vec::new();
    let solid_styled_item_id = if let Some(rgb) = spec.solid_color {
        let si = emit_styled_item(
            &mut text,
            &mut next,
            spec.solid_color_name.unwrap_or(""),
            rgb,
            spec.solid_side,
            base.solid_id,
        );
        styled_ids.push(si);
        Some(si)
    } else {
        None
    };

    let mut face_styled_item_ids = BTreeMap::new();
    for fc in spec.face_colors {
        let step_face_id = *base
            .faces
            .get(&fc.native_face_id)
            .ok_or(Error::ConstraintViolation)?;
        let si = emit_styled_item(
            &mut text,
            &mut next,
            fc.color_name,
            fc.rgb,
            fc.side,
            step_face_id,
        );
        styled_ids.push(si);
        face_styled_item_ids.insert(fc.native_face_id, si);
    }

    let presentation_representation_id = if !styled_ids.is_empty() {
        next += 1;
        let rep_id = next;
        let items = styled_ids
            .iter()
            .map(|id| format!("#{id}"))
            .collect::<Vec<_>>()
            .join(",");
        // Context #4 is the canonical 3D GEOMETRIC_REPRESENTATION_CONTEXT emitted by export_edited_shell.
        let _ = writeln!(
            text,
            "#{rep_id}=MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',({items}),#4);"
        );
        Some(rep_id)
    } else {
        None
    };

    let mut layer_ids = BTreeMap::new();
    for layer in spec.layers {
        let mut targets = Vec::new();
        if layer.include_solid {
            targets.push(base.solid_id);
        }
        for &fid in layer.native_face_ids {
            let step_face_id = *base.faces.get(&fid).ok_or(Error::ConstraintViolation)?;
            targets.push(step_face_id);
        }
        next += 1;
        let lid = next;
        let items = targets
            .iter()
            .map(|id| format!("#{id}"))
            .collect::<Vec<_>>()
            .join(",");
        let _ = writeln!(
            text,
            "#{lid}=PRESENTATION_LAYER_ASSIGNMENT({},{},({items}));",
            quote(layer.name),
            quote(layer.description)
        );
        layer_ids.insert(layer.name.to_owned(), lid);
    }

    text.push_str(FOOTER);

    // Self-verify round-trip geometry and presentation metadata before returning.
    let verified = StepFile::parse(&text)?;
    let read_shell = verified.edited_native_shell(base.solid_id)?;
    if read_shell.faces().len() != shell.faces().len()
        || read_shell.edges().len() != shell.edges().len()
        || read_shell.vertex_count() != shell.vertex_count()
        || read_shell.genus() != shell.genus()
    {
        return Err(Error::ConstraintViolation.into());
    }
    let meta = verified.presentation_metadata()?;
    if meta.styled_items.len() != styled_ids.len() || meta.layers.len() != spec.layers.len() {
        return Err(Error::ConstraintViolation.into());
    }

    Ok(StyledEditedShellStepExport {
        base,
        text,
        presentation_representation_id,
        solid_styled_item_id,
        face_styled_item_ids,
        layer_ids,
    })
}
