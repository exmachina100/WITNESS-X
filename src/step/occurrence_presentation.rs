//! Bounded ISO 10303-242 / AP214 per-occurrence surface color and presentation
//! overrides (`CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM`) for linked assembly
//! part instances. Resolves canonical explicit `NEXT_ASSEMBLY_USAGE_OCCURRENCE`
//! entity-ID paths, composed rigid placements, inherited definition styles, and
//! instance-specific overrides with zero bleed between repeated instances.

use super::presentation::{
    classify_target, emit_style_assignment, emit_styled_item, quote, text_value, valid_text,
    FaceColorSpec, StepColor, StepColorRgb, StepLayerAssignment, StepPresentationTargetKind,
    StepStyledItem, StepSurfaceSide, PRESENTATION_KNOWN,
};
use super::{
    export_rigid_nested_edited_assembly, invalid, list, name, reference, AssemblyDefinitionSpec,
    EditedProductSpec, NestedOccurrenceSpec, Placement, RigidAssemblyPlacement, Schema, StepError,
    StepFile, Value,
};
use crate::{Error, Point};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

const MAX_OCCURRENCE_DEPTH: usize = 32;
const MAX_WORLD_INSTANCES: usize = 256;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct StepOccurrenceKey {
    /// Canonical root-to-leaf `NEXT_ASSEMBLY_USAGE_OCCURRENCE` entity IDs.
    pub nauo_ids: Vec<u64>,
    /// Corresponding `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION` entity IDs.
    pub cdsr_ids: Vec<u64>,
    /// Explicit NAUO identifier strings along the path.
    pub occurrence_identifiers: Vec<String>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct StepAssemblyInstance {
    pub key: StepOccurrenceKey,
    pub part_product_definition_id: u64,
    pub part_identifier: String,
    pub part_representation_id: u64,
    pub solid_id: u64,
    pub face_ids: Vec<u64>,
    pub world_placement: Placement,
}

#[derive(Clone, Debug, PartialEq)]
pub struct StepOccurrenceStyleOverride {
    pub entity_id: u64,
    pub name: String,
    /// Canonical root-to-leaf `NEXT_ASSEMBLY_USAGE_OCCURRENCE` entity IDs.
    pub nauo_path: Vec<u64>,
    pub target_id: u64,
    pub target_kind: StepPresentationTargetKind,
    pub side: StepSurfaceSide,
    pub color: StepColor,
    pub overridden_style_id: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StepColorSource {
    OccurrenceFaceOverride { styled_item_id: u64 },
    OccurrenceSolidOverride { styled_item_id: u64 },
    DefinitionFaceStyle { styled_item_id: u64 },
    DefinitionSolidStyle { styled_item_id: u64 },
}

#[derive(Clone, Debug, PartialEq)]
pub struct StepResolvedColor {
    pub rgb: StepColorRgb,
    pub color: StepColor,
    pub side: StepSurfaceSide,
    pub source: StepColorSource,
}

#[derive(Clone, Debug, PartialEq)]
pub struct StepAssemblyPresentation {
    pub schema: Schema,
    pub root_product_definition_id: u64,
    pub instances: Vec<StepAssemblyInstance>,
    pub definition_styles: Vec<StepStyledItem>,
    pub occurrence_overrides: Vec<StepOccurrenceStyleOverride>,
    pub layers: Vec<StepLayerAssignment>,
}

fn side_rank(side: StepSurfaceSide) -> u8 {
    match side {
        StepSurfaceSide::Both => 3,
        StepSurfaceSide::Positive => 2,
        StepSurfaceSide::Negative => 1,
    }
}

impl StepAssemblyPresentation {
    pub fn instance_by_nauo_path(&self, nauo_path: &[u64]) -> Option<&StepAssemblyInstance> {
        self.instances
            .iter()
            .find(|inst| inst.key.nauo_ids.as_slice() == nauo_path)
    }

    pub fn instance_by_identifiers(&self, path: &[&str]) -> Option<&StepAssemblyInstance> {
        self.instances.iter().find(|inst| {
            inst.key.occurrence_identifiers.len() == path.len()
                && inst
                    .key
                    .occurrence_identifiers
                    .iter()
                    .zip(path)
                    .all(|(a, b)| a == b)
        })
    }

    fn best_occurrence_override(
        &self,
        nauo_path: &[u64],
        target_id: u64,
        is_face: bool,
    ) -> Option<StepResolvedColor> {
        let mut best: Option<(u8, &StepOccurrenceStyleOverride)> = None;
        for ov in &self.occurrence_overrides {
            if ov.target_id != target_id || ov.nauo_path.as_slice() != nauo_path {
                continue;
            }
            let rank = side_rank(ov.side);
            if best.is_none_or(|(b, _)| rank > b) {
                best = Some((rank, ov));
            }
        }
        best.map(|(_, ov)| StepResolvedColor {
            rgb: ov.color.rgb(),
            color: ov.color.clone(),
            side: ov.side,
            source: if is_face {
                StepColorSource::OccurrenceFaceOverride {
                    styled_item_id: ov.entity_id,
                }
            } else {
                StepColorSource::OccurrenceSolidOverride {
                    styled_item_id: ov.entity_id,
                }
            },
        })
    }

    fn best_definition_style(&self, target_id: u64, is_face: bool) -> Option<StepResolvedColor> {
        let mut best: Option<(u8, &StepStyledItem)> = None;
        for item in &self.definition_styles {
            if item.target_id != target_id {
                continue;
            }
            let ov_bonus = if item.overridden_style_id.is_some() {
                4
            } else {
                0
            };
            let rank = ov_bonus + side_rank(item.side);
            if best.is_none_or(|(b, _)| rank > b) {
                best = Some((rank, item));
            }
        }
        best.map(|(_, item)| StepResolvedColor {
            rgb: item.color.rgb(),
            color: item.color.clone(),
            side: item.side,
            source: if is_face {
                StepColorSource::DefinitionFaceStyle {
                    styled_item_id: item.entity_id,
                }
            } else {
                StepColorSource::DefinitionSolidStyle {
                    styled_item_id: item.entity_id,
                }
            },
        })
    }

    /// Resolve effective solid color for an explicit canonical NAUO path:
    /// `OccurrenceSolidOverride` > `DefinitionSolidStyle`.
    pub fn resolve_solid_color(
        &self,
        nauo_path: &[u64],
    ) -> Result<Option<StepResolvedColor>, StepError> {
        let inst = self
            .instance_by_nauo_path(nauo_path)
            .ok_or(Error::InvalidInput)?;
        Ok(self
            .best_occurrence_override(nauo_path, inst.solid_id, false)
            .or_else(|| self.best_definition_style(inst.solid_id, false)))
    }

    /// Resolve effective face color for an explicit canonical NAUO path and
    /// `ADVANCED_FACE` ID owned by that instance's part:
    /// `OccurrenceFaceOverride` > `OccurrenceSolidOverride` >
    /// `DefinitionFaceStyle` > `DefinitionSolidStyle`.
    pub fn resolve_face_color(
        &self,
        nauo_path: &[u64],
        face_id: u64,
    ) -> Result<Option<StepResolvedColor>, StepError> {
        let inst = self
            .instance_by_nauo_path(nauo_path)
            .ok_or(Error::InvalidInput)?;
        if !inst.face_ids.contains(&face_id) {
            return Err(Error::InvalidInput.into());
        }
        Ok(self
            .best_occurrence_override(nauo_path, face_id, true)
            .or_else(|| self.best_occurrence_override(nauo_path, inst.solid_id, false))
            .or_else(|| self.best_definition_style(face_id, true))
            .or_else(|| self.best_definition_style(inst.solid_id, false)))
    }
}

pub struct PartDefinitionStyleSpec<'a> {
    pub part_index: usize,
    pub solid_color_name: &'a str,
    pub solid_color: StepColorRgb,
    pub solid_side: StepSurfaceSide,
    pub face_colors: &'a [FaceColorSpec<'a>],
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OccurrenceOverrideTarget {
    Solid,
    NativeFace(u64),
}

pub struct OccurrenceOverrideSpec<'a> {
    pub occurrence_path: &'a [&'a str],
    pub target: OccurrenceOverrideTarget,
    pub color_name: &'a str,
    pub rgb: StepColorRgb,
    pub side: StepSurfaceSide,
}

pub struct StyledRigidAssemblySpec<'a> {
    pub part_styles: &'a [PartDefinitionStyleSpec<'a>],
    pub occurrence_overrides: &'a [OccurrenceOverrideSpec<'a>],
}

#[derive(Clone, Debug)]
pub struct StyledRigidAssemblyExport {
    pub text: String,
    pub presentation_representation_id: u64,
    pub definition_styled_item_ids: Vec<u64>,
    pub occurrence_override_ids: Vec<u64>,
}

const IDENTITY_PLACEMENT: Placement = Placement {
    origin: [0.0, 0.0, 0.0],
    x: [1.0, 0.0, 0.0],
    y: [0.0, 1.0, 0.0],
    z: [0.0, 0.0, 1.0],
};

fn dot(a: Point, b: Point) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn rotate_vec(p: &Placement, v: Point) -> Point {
    std::array::from_fn(|k| v[0] * p.x[k] + v[1] * p.y[k] + v[2] * p.z[k])
}

fn compose_placement(parent: &Placement, child: &Placement) -> Result<Placement, StepError> {
    let origin = parent.transform(child.origin)?;
    let x = rotate_vec(parent, child.x);
    let y = rotate_vec(parent, child.y);
    let z = rotate_vec(parent, child.z);
    if !x.iter().chain(&y).chain(&z).all(|v| v.is_finite()) {
        return Err(Error::Singular.into());
    }
    Ok(Placement { origin, x, y, z })
}

fn relative_placement(
    origin_ax: &Placement,
    target_ax: &Placement,
) -> Result<Placement, StepError> {
    // Computes T_target * T_origin^{-1} mapping local coordinates in origin_ax to target_ax.
    let inv_rot = |v: Point| -> Point {
        [
            dot(v, origin_ax.x),
            dot(v, origin_ax.y),
            dot(v, origin_ax.z),
        ]
    };
    let inv_o = inv_rot([
        -origin_ax.origin[0],
        -origin_ax.origin[1],
        -origin_ax.origin[2],
    ]);
    let inv = Placement {
        origin: inv_o,
        x: [origin_ax.x[0], origin_ax.y[0], origin_ax.z[0]],
        y: [origin_ax.x[1], origin_ax.y[1], origin_ax.z[1]],
        z: [origin_ax.x[2], origin_ax.y[2], origin_ax.z[2]],
    };
    compose_placement(target_ax, &inv)
}

#[derive(Clone, Debug)]
struct PartDefInfo {
    pd_id: u64,
    identifier: String,
    rep_id: u64,
    solid_id: u64,
    face_ids: Vec<u64>,
}

#[derive(Clone, Debug)]
struct OccEdge {
    nauo_id: u64,
    cdsr_id: u64,
    identifier: String,
    parent_pd: u64,
    child_pd: u64,
    local_placement: Placement,
}

impl StepFile {
    fn collect_shell_face_ids(&self, solid_id: u64) -> Result<Vec<u64>, StepError> {
        let solid = self.entity(solid_id)?.simple("MANIFOLD_SOLID_BREP", 2)?;
        let shell_id = reference(&solid[1], solid_id)?;
        let shell_ent = self.entity(shell_id)?;
        let args = if shell_ent.component("CLOSED_SHELL").is_some() {
            shell_ent.simple("CLOSED_SHELL", 2)?
        } else if shell_ent.component("OPEN_SHELL").is_some() {
            shell_ent.simple("OPEN_SHELL", 2)?
        } else {
            return Err(StepError::UnsupportedEntity(shell_id));
        };
        let mut faces = Vec::new();
        let mut seen = BTreeSet::new();
        for v in list(&args[1], shell_id)? {
            let fid = reference(v, shell_id)?;
            if !seen.insert(fid) {
                return Err(invalid(shell_id));
            }
            self.entity(fid)?.simple("ADVANCED_FACE", 4)?;
            faces.push(fid);
        }
        Ok(faces)
    }

    fn parse_occurrence_override(
        &self,
        id: u64,
        step_to_nauo: &BTreeMap<u64, u64>,
        nauo_map: &BTreeMap<u64, OccEdge>,
        root_pd: u64,
        parts_by_pd: &BTreeMap<u64, PartDefInfo>,
    ) -> Result<Vec<StepOccurrenceStyleOverride>, StepError> {
        let entity = self.entity(id)?;
        let args = entity.simple("CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM", 5)?;
        let label = text_value(&args[0], id)?;
        let style_refs = list(&args[1], id)?;
        if style_refs.is_empty() {
            return Err(invalid(id));
        }
        let target_id = reference(&args[2], id)?;
        let target_kind = classify_target(self.entity(target_id)?)?;
        let overridden_style_id = reference(&args[3], id)?;
        if overridden_style_id == id {
            return Err(invalid(id));
        }
        let ov_ent = self.entity(overridden_style_id)?;
        if ov_ent.component("STYLED_ITEM").is_none()
            && ov_ent.component("OVER_RIDING_STYLED_ITEM").is_none()
        {
            return Err(invalid(id));
        }

        // Resolve style_context references (CDSR, SRR, or NAUO) to canonical root-to-leaf NAUO path.
        let ctx_refs = list(&args[4], id)?;
        if ctx_refs.is_empty() || ctx_refs.len() > MAX_OCCURRENCE_DEPTH {
            return Err(invalid(id));
        }
        let mut raw_nauos = Vec::with_capacity(ctx_refs.len());
        let mut seen_steps = BTreeSet::new();
        for v in ctx_refs {
            let step_id = reference(v, id)?;
            let &nauo_id = step_to_nauo.get(&step_id).ok_or(invalid(id))?;
            if !seen_steps.insert(nauo_id) {
                return Err(invalid(id));
            }
            raw_nauos.push(nauo_id);
        }
        // Check root-to-leaf order or leaf-to-root order; reject broken or non-root paths.
        let is_contiguous = |seq: &[u64]| -> bool {
            if seq.is_empty() || nauo_map[&seq[0]].parent_pd != root_pd {
                return false;
            }
            for pair in seq.windows(2) {
                if nauo_map[&pair[0]].child_pd != nauo_map[&pair[1]].parent_pd {
                    return false;
                }
            }
            true
        };
        let nauo_path = if is_contiguous(&raw_nauos) {
            raw_nauos
        } else {
            let mut rev = raw_nauos;
            rev.reverse();
            if is_contiguous(&rev) {
                rev
            } else {
                return Err(invalid(id));
            }
        };
        let leaf_pd = nauo_map[nauo_path.last().ok_or(invalid(id))?].child_pd;
        let part = parts_by_pd.get(&leaf_pd).ok_or(invalid(id))?;
        let owns_target = target_id == part.solid_id || part.face_ids.contains(&target_id);
        if !owns_target {
            return Err(invalid(id));
        }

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
                    results.push(StepOccurrenceStyleOverride {
                        entity_id: id,
                        name: label.clone(),
                        nauo_path: nauo_path.clone(),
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
                results.push(StepOccurrenceStyleOverride {
                    entity_id: id,
                    name: label.clone(),
                    nauo_path: nauo_path.clone(),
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

    /// Read canonical assembly occurrence DAG, composed rigid placements,
    /// definition-level surface styles, and per-occurrence surface color
    /// overrides (`CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM`) under AP242/AP214.
    pub fn assembly_occurrence_presentation(&self) -> Result<StepAssemblyPresentation, StepError> {
        let has_presentation = self.entities.values().any(|e| {
            e.components
                .iter()
                .any(|c| PRESENTATION_KNOWN.contains(&c.name.as_str()))
        });
        if self.is_ap203_ed1() && has_presentation {
            return Err(StepError::UnsupportedSchema);
        }

        // 1. Resolve all SHAPE_DEFINITION_REPRESENTATION definitions (parts & assemblies).
        let mut pd_to_rep: BTreeMap<u64, u64> = BTreeMap::new();
        let mut parts_by_pd: BTreeMap<u64, PartDefInfo> = BTreeMap::new();
        let mut assembly_pds: BTreeSet<u64> = BTreeSet::new();

        for e in self.entities.values() {
            if e.component("SHAPE_DEFINITION_REPRESENTATION").is_none() {
                continue;
            }
            self.validate_dependencies(e.id)?;
            let link = e.simple("SHAPE_DEFINITION_REPRESENTATION", 2)?;
            let pds_id = reference(&link[0], e.id)?;
            let rep_id = reference(&link[1], e.id)?;
            let pds = self.entity(pds_id)?.simple("PRODUCT_DEFINITION_SHAPE", 3)?;
            let pd_id = reference(&pds[2], pds_id)?;
            let pd = self.entity(pd_id)?.simple("PRODUCT_DEFINITION", 4)?;
            let pf_id = reference(&pd[2], pd_id)?;
            let pf_ent = self.entity(pf_id)?;
            let pf = if pf_ent
                .component("PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE")
                .is_some()
            {
                pf_ent.simple("PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE", 4)?
            } else {
                pf_ent.simple("PRODUCT_DEFINITION_FORMATION", 3)?
            };
            let prod_id = reference(&pf[2], pf_id)?;
            let prod = self.entity(prod_id)?.simple("PRODUCT", 4)?;
            let identifier = text_value(&prod[0], prod_id)?;
            if pd_to_rep.insert(pd_id, rep_id).is_some() {
                return Err(invalid(e.id));
            }
            let rep_ent = self.entity(rep_id)?;
            if rep_ent
                .component("ADVANCED_BREP_SHAPE_REPRESENTATION")
                .is_some()
            {
                let rep = rep_ent.simple("ADVANCED_BREP_SHAPE_REPRESENTATION", 3)?;
                let mut solid_id = None;
                for item in list(&rep[1], rep_id)? {
                    let iid = reference(item, rep_id)?;
                    if self.entity(iid)?.component("MANIFOLD_SOLID_BREP").is_some()
                        && solid_id.replace(iid).is_some()
                    {
                        return Err(invalid(rep_id));
                    }
                }
                let solid_id = solid_id.ok_or(invalid(rep_id))?;
                let face_ids = self.collect_shell_face_ids(solid_id)?;
                parts_by_pd.insert(
                    pd_id,
                    PartDefInfo {
                        pd_id,
                        identifier,
                        rep_id,
                        solid_id,
                        face_ids,
                    },
                );
            } else if rep_ent.component("SHAPE_REPRESENTATION").is_some() {
                assembly_pds.insert(pd_id);
            } else {
                return Err(StepError::UnsupportedEntity(rep_id));
            }
        }
        if assembly_pds.is_empty() || parts_by_pd.is_empty() {
            return Err(Error::InvalidInput.into());
        }

        // 2. Extract all CONTEXT_DEPENDENT_SHAPE_REPRESENTATION assembly occurrence links.
        let mut nauo_map: BTreeMap<u64, OccEdge> = BTreeMap::new();
        let mut step_to_nauo: BTreeMap<u64, u64> = BTreeMap::new();
        let mut incoming: BTreeMap<u64, usize> = assembly_pds.iter().map(|&pd| (pd, 0)).collect();
        let mut outgoing: BTreeMap<u64, Vec<u64>> = BTreeMap::new();

        for e in self.entities.values() {
            if e.component("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION")
                .is_none()
            {
                continue;
            }
            self.validate_dependencies(e.id)?;
            let cdsr = e.simple("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION", 2)?;
            let srr_id = reference(&cdsr[0], e.id)?;
            let pds_id = reference(&cdsr[1], e.id)?;
            let pds = self.entity(pds_id)?.simple("PRODUCT_DEFINITION_SHAPE", 3)?;
            let nauo_id = reference(&pds[2], pds_id)?;
            let nauo = self
                .entity(nauo_id)?
                .simple("NEXT_ASSEMBLY_USAGE_OCCURRENCE", 6)?;
            let identifier = text_value(&nauo[0], nauo_id)?;
            if !valid_text(&identifier, false) {
                return Err(invalid(nauo_id));
            }
            let parent_pd = reference(&nauo[3], nauo_id)?;
            let child_pd = reference(&nauo[4], nauo_id)?;
            let &parent_rep = pd_to_rep.get(&parent_pd).ok_or(invalid(nauo_id))?;
            let &child_rep = pd_to_rep.get(&child_pd).ok_or(invalid(nauo_id))?;

            let rel = self.entity(srr_id)?;
            let [_, _, rep1, rep2] = rel
                .component("REPRESENTATION_RELATIONSHIP")
                .ok_or(invalid(srr_id))?
            else {
                return Err(invalid(srr_id));
            };
            if rel.components.len() != 3
                || rel.component("SHAPE_REPRESENTATION_RELATIONSHIP") != Some(&[])
                || reference(rep1, srr_id)? != child_rep
                || reference(rep2, srr_id)? != parent_rep
            {
                return Err(invalid(srr_id));
            }
            let [tr_ref] = rel
                .component("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")
                .ok_or(invalid(srr_id))?
            else {
                return Err(invalid(srr_id));
            };
            let tr_id = reference(tr_ref, srr_id)?;
            let idt = self
                .entity(tr_id)?
                .simple("ITEM_DEFINED_TRANSFORMATION", 4)?;
            let orig_ax = self.placement(reference(&idt[2], tr_id)?)?;
            let targ_ax = self.placement(reference(&idt[3], tr_id)?)?;
            let local_placement = relative_placement(&orig_ax, &targ_ax)?;

            if nauo_map
                .insert(
                    nauo_id,
                    OccEdge {
                        nauo_id,
                        cdsr_id: e.id,
                        identifier,
                        parent_pd,
                        child_pd,
                        local_placement,
                    },
                )
                .is_some()
            {
                return Err(invalid(nauo_id));
            }
            step_to_nauo.insert(e.id, nauo_id);
            step_to_nauo.insert(srr_id, nauo_id);
            step_to_nauo.insert(nauo_id, nauo_id);
            if let Some(cnt) = incoming.get_mut(&child_pd) {
                *cnt += 1;
            }
            outgoing.entry(parent_pd).or_default().push(nauo_id);
        }

        // 3. Identify unique root assembly and detect cycles explicitly.
        let roots: Vec<u64> = incoming
            .iter()
            .filter_map(|(&pd, &c)| (c == 0).then_some(pd))
            .collect();
        if roots.is_empty() {
            // Every assembly PD has an incoming edge -> guaranteed cycle!
            let first = *assembly_pds.first().ok_or(Error::InvalidInput)?;
            return Err(StepError::CyclicReference(first));
        }
        if roots.len() != 1 {
            return Err(Error::InvalidInput.into());
        }
        let root_pd = roots[0];

        let mut instances = Vec::new();
        let mut active = BTreeSet::new();
        #[allow(clippy::too_many_arguments)]
        fn walk_dag(
            node_pd: u64,
            world: Placement,
            nauo_ids: &mut Vec<u64>,
            cdsr_ids: &mut Vec<u64>,
            occ_names: &mut Vec<String>,
            active: &mut BTreeSet<u64>,
            outgoing: &BTreeMap<u64, Vec<u64>>,
            nauo_map: &BTreeMap<u64, OccEdge>,
            parts_by_pd: &BTreeMap<u64, PartDefInfo>,
            out: &mut Vec<StepAssemblyInstance>,
        ) -> Result<(), StepError> {
            if nauo_ids.len() > MAX_OCCURRENCE_DEPTH {
                return Err(StepError::Limit);
            }
            if !active.insert(node_pd) {
                return Err(StepError::CyclicReference(node_pd));
            }
            if let Some(edges) = outgoing.get(&node_pd) {
                for &eid in edges {
                    let edge = &nauo_map[&eid];
                    let next_world = compose_placement(&world, &edge.local_placement)?;
                    nauo_ids.push(edge.nauo_id);
                    cdsr_ids.push(edge.cdsr_id);
                    occ_names.push(edge.identifier.clone());
                    if let Some(part) = parts_by_pd.get(&edge.child_pd) {
                        if out.len() >= MAX_WORLD_INSTANCES {
                            return Err(StepError::Limit);
                        }
                        out.push(StepAssemblyInstance {
                            key: StepOccurrenceKey {
                                nauo_ids: nauo_ids.clone(),
                                cdsr_ids: cdsr_ids.clone(),
                                occurrence_identifiers: occ_names.clone(),
                            },
                            part_product_definition_id: part.pd_id,
                            part_identifier: part.identifier.clone(),
                            part_representation_id: part.rep_id,
                            solid_id: part.solid_id,
                            face_ids: part.face_ids.clone(),
                            world_placement: next_world,
                        });
                    } else {
                        walk_dag(
                            edge.child_pd,
                            next_world,
                            nauo_ids,
                            cdsr_ids,
                            occ_names,
                            active,
                            outgoing,
                            nauo_map,
                            parts_by_pd,
                            out,
                        )?;
                    }
                    nauo_ids.pop();
                    cdsr_ids.pop();
                    occ_names.pop();
                }
            }
            active.remove(&node_pd);
            Ok(())
        }
        walk_dag(
            root_pd,
            IDENTITY_PLACEMENT,
            &mut Vec::new(),
            &mut Vec::new(),
            &mut Vec::new(),
            &mut active,
            &outgoing,
            &nauo_map,
            &parts_by_pd,
            &mut instances,
        )?;
        if instances.is_empty() {
            return Err(Error::InvalidInput.into());
        }

        // 4. Parse MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION items
        //    (both definition STYLED_ITEM/OVER_RIDING_STYLED_ITEM and
        //    occurrence CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM).
        let mut referenced_styled = BTreeSet::new();
        let mut definition_styles = Vec::new();
        let mut occurrence_overrides = Vec::new();
        let mut seen_def_keys = BTreeSet::new();
        let mut seen_occ_keys = BTreeSet::new();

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
                referenced_styled.insert(item_id);
                let item_ent = self.entity(item_id)?;
                if item_ent
                    .component("CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM")
                    .is_some()
                {
                    for ov in self.parse_occurrence_override(
                        item_id,
                        &step_to_nauo,
                        &nauo_map,
                        root_pd,
                        &parts_by_pd,
                    )? {
                        let key = (ov.nauo_path.clone(), ov.target_id, ov.side);
                        if !seen_occ_keys.insert(key) {
                            return Err(invalid(ov.entity_id));
                        }
                        occurrence_overrides.push(ov);
                    }
                } else {
                    for st in self.parse_styled_item(item_id)? {
                        let key = (st.target_id, st.side, st.overridden_style_id.is_some());
                        if !seen_def_keys.insert(key) {
                            return Err(invalid(st.entity_id));
                        }
                        definition_styles.push(st);
                    }
                }
            }
        }

        // Reject any orphan styled item or occurrence override.
        for entity in self.entities.values() {
            if (entity.component("STYLED_ITEM").is_some()
                || entity.component("OVER_RIDING_STYLED_ITEM").is_some()
                || entity
                    .component("CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM")
                    .is_some())
                && !referenced_styled.contains(&entity.id)
            {
                return Err(invalid(entity.id));
            }
        }

        // 5. Parse any PRESENTATION_LAYER_ASSIGNMENT records.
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

        Ok(StepAssemblyPresentation {
            schema: self.schema,
            root_product_definition_id: root_pd,
            instances,
            definition_styles,
            occurrence_overrides,
            layers,
        })
    }
}

/// Export a nested rigid AP242 edited assembly with deterministic definition
/// surface colors and per-occurrence `CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM`
/// overrides, then immediately self-verify round-trip presentation and exact
/// native geometry.
pub fn export_styled_rigid_nested_edited_assembly(
    parts: &[EditedProductSpec<'_>],
    assemblies: &[AssemblyDefinitionSpec<'_>],
    occurrences: &[NestedOccurrenceSpec<'_, RigidAssemblyPlacement>],
    style: &StyledRigidAssemblySpec<'_>,
) -> Result<StyledRigidAssemblyExport, StepError> {
    if style.part_styles.is_empty() {
        return Err(Error::InvalidInput.into());
    }
    let base_text = export_rigid_nested_edited_assembly(parts, assemblies, occurrences)?;
    let parsed_base = StepFile::parse(&base_text)?;
    let base_pres = parsed_base.assembly_occurrence_presentation()?;

    // Map part_index -> (solid_id, native_face_id -> step_face_id).
    let mut part_solid_by_idx: BTreeMap<usize, u64> = BTreeMap::new();
    let mut part_faces_by_idx: BTreeMap<usize, BTreeMap<u64, u64>> = BTreeMap::new();
    for (idx, spec) in parts.iter().enumerate() {
        let inst = base_pres
            .instances
            .iter()
            .find(|i| i.part_identifier == spec.identifier)
            .ok_or(Error::ConstraintViolation)?;
        if inst.face_ids.len() != spec.shell.faces().len() {
            return Err(Error::ConstraintViolation.into());
        }
        // export_edited_shell writes CLOSED_SHELL faces in ascending BTreeMap<native_face_id, step_face_id> order.
        let mut native_ids: Vec<u64> = spec.shell.faces().iter().map(|f| f.id).collect();
        native_ids.sort_unstable();
        let face_map: BTreeMap<u64, u64> = native_ids
            .into_iter()
            .zip(inst.face_ids.iter().copied())
            .collect();
        part_solid_by_idx.insert(idx, inst.solid_id);
        part_faces_by_idx.insert(idx, face_map);
    }

    // Find the canonical 3D GEOMETRIC_REPRESENTATION_CONTEXT in the base file.
    let ctx3d_id = parsed_base
        .entities
        .values()
        .find(|e| e.component("GEOMETRIC_REPRESENTATION_CONTEXT") == Some(&[Value::Integer(3)]))
        .map(|e| e.id)
        .ok_or(Error::ConstraintViolation)?;

    let mut next = parsed_base
        .entities
        .keys()
        .next_back()
        .copied()
        .ok_or(Error::ConstraintViolation)?;
    const FOOTER: &str = "ENDSEC;\nEND-ISO-10303-21;\n";
    let prefix = base_text
        .strip_suffix(FOOTER)
        .ok_or(Error::ConstraintViolation)?;
    let mut text = String::from(prefix);

    let mut definition_styled_item_ids = Vec::new();
    let mut solid_def_style_id: BTreeMap<u64, u64> = BTreeMap::new();
    let mut face_def_style_id: BTreeMap<u64, u64> = BTreeMap::new();

    for ps in style.part_styles {
        if ps.part_index >= parts.len() || !valid_text(ps.solid_color_name, true) {
            return Err(Error::InvalidInput.into());
        }
        StepColorRgb::new(
            ps.solid_color.red,
            ps.solid_color.green,
            ps.solid_color.blue,
        )?;
        let solid_id = part_solid_by_idx[&ps.part_index];
        if solid_def_style_id.contains_key(&solid_id) {
            return Err(Error::InvalidInput.into());
        }
        let si = emit_styled_item(
            &mut text,
            &mut next,
            ps.solid_color_name,
            ps.solid_color,
            ps.solid_side,
            solid_id,
        );
        definition_styled_item_ids.push(si);
        solid_def_style_id.insert(solid_id, si);

        let face_map = &part_faces_by_idx[&ps.part_index];
        for fc in ps.face_colors {
            if !valid_text(fc.color_name, true) {
                return Err(Error::InvalidInput.into());
            }
            StepColorRgb::new(fc.rgb.red, fc.rgb.green, fc.rgb.blue)?;
            let &step_fid = face_map
                .get(&fc.native_face_id)
                .ok_or(Error::InvalidInput)?;
            let fsi = emit_styled_item(
                &mut text,
                &mut next,
                fc.color_name,
                fc.rgb,
                fc.side,
                step_fid,
            );
            definition_styled_item_ids.push(fsi);
            face_def_style_id.insert(step_fid, fsi);
        }
    }

    let mut occurrence_override_ids = Vec::new();
    for ov in style.occurrence_overrides {
        if !valid_text(ov.color_name, true) {
            return Err(Error::InvalidInput.into());
        }
        StepColorRgb::new(ov.rgb.red, ov.rgb.green, ov.rgb.blue)?;
        let inst = base_pres
            .instance_by_identifiers(ov.occurrence_path)
            .ok_or(Error::InvalidInput)?;
        let part_idx = parts
            .iter()
            .position(|p| p.identifier == inst.part_identifier)
            .ok_or(Error::ConstraintViolation)?;
        let (target_id, base_style_id) = match ov.target {
            OccurrenceOverrideTarget::Solid => {
                let &base_si = solid_def_style_id
                    .get(&inst.solid_id)
                    .ok_or(Error::InvalidInput)?;
                (inst.solid_id, base_si)
            }
            OccurrenceOverrideTarget::NativeFace(native_fid) => {
                let &step_fid = part_faces_by_idx[&part_idx]
                    .get(&native_fid)
                    .ok_or(Error::InvalidInput)?;
                let base_si = face_def_style_id
                    .get(&step_fid)
                    .or_else(|| solid_def_style_id.get(&inst.solid_id))
                    .copied()
                    .ok_or(Error::InvalidInput)?;
                (step_fid, base_si)
            }
        };
        let psa = emit_style_assignment(&mut text, &mut next, ov.color_name, ov.rgb, ov.side);
        let cdsr_list = inst
            .key
            .cdsr_ids
            .iter()
            .map(|id| format!("#{id}"))
            .collect::<Vec<_>>()
            .join(",");
        next += 1;
        let ov_id = next;
        let _ = writeln!(
            text,
            "#{ov_id}=CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM({},(#{psa}),#{target_id},#{base_style_id},({cdsr_list}));",
            quote(ov.color_name)
        );
        occurrence_override_ids.push(ov_id);
    }

    let all_styled = definition_styled_item_ids
        .iter()
        .chain(&occurrence_override_ids)
        .map(|id| format!("#{id}"))
        .collect::<Vec<_>>()
        .join(",");
    next += 1;
    let presentation_representation_id = next;
    let _ = writeln!(
        text,
        "#{presentation_representation_id}=MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',({all_styled}),#{ctx3d_id});"
    );
    text.push_str(FOOTER);

    // Self-verify round-trip assembly occurrence presentation before returning.
    let verified = StepFile::parse(&text)?;
    let read = verified.assembly_occurrence_presentation()?;
    if read.instances.len() != base_pres.instances.len()
        || read.definition_styles.len() != definition_styled_item_ids.len()
        || read.occurrence_overrides.len() != occurrence_override_ids.len()
    {
        return Err(Error::ConstraintViolation.into());
    }

    Ok(StyledRigidAssemblyExport {
        text,
        presentation_representation_id,
        definition_styled_item_ids,
        occurrence_override_ids,
    })
}
