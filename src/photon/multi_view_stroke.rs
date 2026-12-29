//! PHOTON-007 multi-view extension. One joint native constrained fit;
//! every view must independently pass its actual candidate ray audit.
use super::{
    camera_stroke::{
        audit_stroke, prepare_stroke, required_improvement, screen_rms, weighted_target,
    },
    coupled::{preview_coupled_panels, CoupledEdit, CoupledOptions, CoupledPreview},
    CameraPanelHit, CameraStrokeControls, CameraStrokeError, CameraStrokeRequest,
};
use crate::{network::Seam, nurbs::Surface, Error};
use std::collections::BTreeSet;
const MAX_VIEWS: usize = 4;
const MAX_TOTAL_SAMPLES: usize = 256;

#[derive(Clone, Debug, PartialEq)]
pub struct CameraStrokeView {
    pub view_id: String,
    pub stroke: CameraStrokeRequest,
    /// Explicit relative importance of this view in the joint objective.
    /// Counts of pixels within a view do not implicitly set its weight.
    pub view_weight: f64,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MultiViewAuditPhase {
    Original,
    Candidate,
}
#[derive(Clone, Debug, PartialEq)]
pub struct MultiViewOpticalAudit {
    pub view_id: String,
    pub normalized_view_weight: f64,
    pub screen_rms_before: f64,
    pub screen_rms_after: f64,
    pub required_rms_reduction: f64,
    pub max_material_drift_px: f64,
    pub material_drift_limit_px: f64,
    pub optical_accepted: bool,
}
#[derive(Clone, Debug, PartialEq)]
pub enum MultiViewStrokeError {
    InvalidRequest,
    DuplicateViewId(String),
    ViewRefused {
        view_id: String,
        phase: MultiViewAuditPhase,
        cause: CameraStrokeError,
    },
    JointSolve(Error),
    /// Candidate is never returned when even a single view fails its own
    /// optical requirement; numeric before/after diagnostics are reported.
    ConflictingViews {
        audits: Vec<MultiViewOpticalAudit>,
    },
    StaleProposal,
    ReplayMismatch,
}
impl std::fmt::Display for MultiViewStrokeError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "PHOTON multi-view stroke: {self:?}")
    }
}
impl std::error::Error for MultiViewStrokeError {}
type R<T> = Result<T, MultiViewStrokeError>;
#[derive(Clone, Debug, PartialEq)]
pub struct MultiViewStrokeReport {
    pub audit: MultiViewOpticalAudit,
    pub original_hits: Vec<CameraPanelHit>,
    pub candidate_hits: Vec<CameraPanelHit>,
}
#[derive(Clone, Debug, PartialEq)]
pub struct MultiViewStrokePreview {
    /// One jointly solved candidate, not a sequence of per-view edits.
    pub coupled: CoupledPreview,
    pub views: Vec<MultiViewStrokeReport>,
    pub weighted_screen_rms_before: f64,
    pub weighted_screen_rms_after: f64,
}
fn view_failure(
    view: &CameraStrokeView,
    phase: MultiViewAuditPhase,
    cause: CameraStrokeError,
) -> MultiViewStrokeError {
    MultiViewStrokeError::ViewRefused {
        view_id: view.view_id.clone(),
        phase,
        cause,
    }
}
/// Positive normalized weights, refusing underflow instead of silently
/// dropping a view or sample with a large dynamic-range ratio.
fn normalize(weights: &[f64]) -> R<Vec<f64>> {
    if weights.is_empty() || weights.iter().any(|w| !w.is_finite() || *w <= 0.) {
        return Err(MultiViewStrokeError::InvalidRequest);
    }
    let max = weights.iter().copied().fold(0., f64::max);
    let scaled = weights.iter().map(|w| w / max).collect::<Vec<_>>();
    let sum = scaled.iter().sum::<f64>();
    let normalized = scaled.iter().map(|w| w / sum).collect::<Vec<_>>();
    if normalized.iter().any(|w| !w.is_finite() || *w <= 0.) {
        return Err(MultiViewStrokeError::InvalidRequest);
    }
    Ok(normalized)
}
/// Intersect each calibrated camera stroke on the same original native
/// panel network, then solve one union of finite light-bar targets with
/// the original coupled seam/exterior/hardpoint constraints. After the
/// solve, independently re-raycast every view and enforce its own
/// requested RMS reduction, unique visibility and material pixel drift.
/// There is intentionally no sacrifice mode: weighting affects the
/// joint objective but can never bypass per-view acceptance.
pub fn preview_multi_view_stroke(
    surfaces: &[Surface],
    seams: &[Seam],
    views: &[CameraStrokeView],
    controls: &[CameraStrokeControls],
    options: CoupledOptions,
) -> R<MultiViewStrokePreview> {
    if !(2..=MAX_VIEWS).contains(&views.len())
        || views.iter().map(|v| v.stroke.samples.len()).sum::<usize>() > MAX_TOTAL_SAMPLES
    {
        return Err(MultiViewStrokeError::InvalidRequest);
    }
    let mut ids = BTreeSet::new();
    for v in views {
        if v.view_id.is_empty() || v.view_id.len() > 128 {
            return Err(MultiViewStrokeError::InvalidRequest);
        }
        if !ids.insert(&v.view_id) {
            return Err(MultiViewStrokeError::DuplicateViewId(v.view_id.clone()));
        }
    }
    let weights = normalize(&views.iter().map(|v| v.view_weight).collect::<Vec<_>>())?;
    let mut edits = controls
        .iter()
        .map(|c| CoupledEdit {
            variables: c.variables.clone(),
            targets: vec![],
            hardpoints: c.hardpoints.clone(),
        })
        .collect::<Vec<_>>();
    let mut prepared = Vec::with_capacity(views.len());
    let mut panels = BTreeSet::new();
    for (view, &view_weight) in views.iter().zip(&weights) {
        let original = prepare_stroke(surfaces, &view.stroke, controls)
            .map_err(|cause| view_failure(view, MultiViewAuditPhase::Original, cause))?;
        let before = screen_rms(surfaces, &view.stroke, &original)
            .map_err(|cause| view_failure(view, MultiViewAuditPhase::Original, cause))?;
        let sample_weights = normalize(
            &view
                .stroke
                .samples
                .iter()
                .map(|s| s.weight)
                .collect::<Vec<_>>(),
        )?;
        for (i, (hit, sample_weight)) in original.iter().zip(sample_weights).enumerate() {
            panels.insert(hit.panel);
            let weight = sample_weight * view_weight;
            if weight <= 0. || !weight.is_finite() {
                return Err(MultiViewStrokeError::InvalidRequest);
            }
            let target = weighted_target(&view.stroke, i, hit, weight)
                .map_err(|cause| view_failure(view, MultiViewAuditPhase::Original, cause))?;
            edits[hit.panel].targets.push(target);
        }
        prepared.push((original, before));
    }
    if panels.len() < 2 {
        return Err(MultiViewStrokeError::InvalidRequest);
    }
    // Exactly one coupled optimizer call across all views and native panels.
    let coupled = preview_coupled_panels(surfaces, seams, &edits, options)
        .map_err(MultiViewStrokeError::JointSolve)?;
    let mut reports = Vec::with_capacity(views.len());
    for ((view, view_weight), (original_hits, before)) in views.iter().zip(weights).zip(prepared) {
        let result = audit_stroke(&coupled.surfaces, &view.stroke, &original_hits)
            .map_err(|cause| view_failure(view, MultiViewAuditPhase::Candidate, cause))?;
        let after = result.screen_rms_after;
        let min_reduction = view.stroke.min_screen_rms_reduction;
        let audit = MultiViewOpticalAudit {
            view_id: view.view_id.clone(),
            normalized_view_weight: view_weight,
            screen_rms_before: before,
            screen_rms_after: after,
            required_rms_reduction: min_reduction,
            max_material_drift_px: result.max_material_drift_px,
            material_drift_limit_px: view.stroke.max_material_drift_px,
            optical_accepted: required_improvement(before, after, min_reduction),
        };
        reports.push(MultiViewStrokeReport {
            audit,
            original_hits,
            candidate_hits: result.candidate_hits,
        });
    }
    if reports.iter().any(|r| !r.audit.optical_accepted) {
        return Err(MultiViewStrokeError::ConflictingViews {
            audits: reports.into_iter().map(|r| r.audit).collect(),
        });
    }
    let weighted_screen_rms_before = reports
        .iter()
        .map(|v| v.audit.normalized_view_weight * v.audit.screen_rms_before.powi(2))
        .sum::<f64>()
        .sqrt();
    let weighted_screen_rms_after = reports
        .iter()
        .map(|v| v.audit.normalized_view_weight * v.audit.screen_rms_after.powi(2))
        .sum::<f64>()
        .sqrt();
    if !weighted_screen_rms_before.is_finite() || !weighted_screen_rms_after.is_finite() {
        return Err(MultiViewStrokeError::InvalidRequest);
    }
    Ok(MultiViewStrokePreview {
        coupled,
        views: reports,
        weighted_screen_rms_before,
        weighted_screen_rms_after,
    })
}
