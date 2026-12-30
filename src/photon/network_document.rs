//! Revision-safe atomic optical edits for a connected panel graph.
use super::coupled::{
    preview_coupled_panels, validate_graph, CoupledEdit, CoupledOptions, CoupledPreview,
};
use super::{
    check_sampled_regularity, preview_camera_stroke, preview_multi_view_stroke,
    CameraStrokeControls, CameraStrokeError, CameraStrokePreview, CameraStrokeRequest,
    CameraStrokeView, MultiViewStrokeError, MultiViewStrokePreview, HISTORY_LIMIT,
    NEXT_PHOTON_DOCUMENT,
};
use crate::{network::Seam, nurbs::Surface, Error};
use std::collections::VecDeque;
use std::sync::atomic::Ordering;

#[derive(Debug)]
pub struct PhotonNetworkProposal {
    id: u64,
    revision: u64,
    preview: CoupledPreview,
}
impl PhotonNetworkProposal {
    pub fn preview(&self) -> &CoupledPreview {
        &self.preview
    }
}

/// Immutable calibrated stroke proposal tied to one original revision.
/// All inputs and actual geometry are replayed before mutation.
#[derive(Debug)]
pub struct PhotonCameraStrokeProposal {
    id: u64,
    revision: u64,
    request: CameraStrokeRequest,
    controls: Vec<CameraStrokeControls>,
    options: CoupledOptions,
    preview: CameraStrokePreview,
}
impl PhotonCameraStrokeProposal {
    pub fn preview(&self) -> &CameraStrokePreview {
        &self.preview
    }
}

/// One immutable proposal for all calibrated views on one network revision.
#[derive(Debug)]
pub struct PhotonMultiViewStrokeProposal {
    id: u64,
    revision: u64,
    views: Vec<CameraStrokeView>,
    controls: Vec<CameraStrokeControls>,
    options: CoupledOptions,
    preview: MultiViewStrokePreview,
}
impl PhotonMultiViewStrokeProposal {
    pub fn preview(&self) -> &MultiViewStrokePreview {
        &self.preview
    }
}
#[derive(Debug)]
pub struct PhotonNetworkDocument {
    id: u64,
    revision: u64,
    surfaces: Vec<Surface>,
    seams: Vec<Seam>,
    undo: VecDeque<Vec<Surface>>,
    redo: VecDeque<Vec<Surface>>,
}

fn record(history: &mut VecDeque<Vec<Surface>>, surfaces: Vec<Surface>) {
    if history.len() == HISTORY_LIMIT {
        history.pop_front();
    }
    history.push_back(surfaces);
}

impl PhotonNetworkDocument {
    pub fn new(surfaces: Vec<Surface>, seams: Vec<Seam>) -> Result<Self, Error> {
        validate_graph(&surfaces, &seams)?;
        for s in &surfaces {
            check_sampled_regularity(s)?;
        }
        let mut id = NEXT_PHOTON_DOCUMENT.load(Ordering::Relaxed);
        loop {
            let next = id.checked_add(1).ok_or(Error::RevisionExhausted)?;
            match NEXT_PHOTON_DOCUMENT.compare_exchange_weak(
                id,
                next,
                Ordering::Relaxed,
                Ordering::Relaxed,
            ) {
                Ok(_) => break,
                Err(actual) => id = actual,
            }
        }
        Ok(Self {
            id,
            revision: 0,
            surfaces,
            seams,
            undo: VecDeque::new(),
            redo: VecDeque::new(),
        })
    }
    pub fn surfaces(&self) -> &[Surface] {
        &self.surfaces
    }
    pub fn revision(&self) -> u64 {
        self.revision
    }
    pub fn preview(
        &self,
        edits: &[CoupledEdit],
        options: CoupledOptions,
    ) -> Result<PhotonNetworkProposal, Error> {
        Ok(PhotonNetworkProposal {
            id: self.id,
            revision: self.revision,
            preview: preview_coupled_panels(&self.surfaces, &self.seams, edits, options)?,
        })
    }
    pub fn preview_camera_stroke(
        &self,
        request: &CameraStrokeRequest,
        controls: &[CameraStrokeControls],
        options: CoupledOptions,
    ) -> Result<PhotonCameraStrokeProposal, CameraStrokeError> {
        Ok(PhotonCameraStrokeProposal {
            id: self.id,
            revision: self.revision,
            request: request.clone(),
            controls: controls.to_vec(),
            options,
            preview: preview_camera_stroke(
                &self.surfaces,
                &self.seams,
                request,
                controls,
                options,
            )?,
        })
    }
    pub fn commit_camera_stroke(
        &mut self,
        proposal: PhotonCameraStrokeProposal,
    ) -> Result<(), CameraStrokeError> {
        if proposal.id != self.id || proposal.revision != self.revision {
            return Err(Error::StaleProposal.into());
        }
        let replay = preview_camera_stroke(
            &self.surfaces,
            &self.seams,
            &proposal.request,
            &proposal.controls,
            proposal.options,
        )?;
        if replay != proposal.preview {
            return Err(CameraStrokeError::ReplayMismatch);
        }
        self.commit(PhotonNetworkProposal {
            id: self.id,
            revision: self.revision,
            preview: replay.coupled,
        })?;
        Ok(())
    }
    pub fn preview_multi_view_stroke(
        &self,
        views: &[CameraStrokeView],
        controls: &[CameraStrokeControls],
        options: CoupledOptions,
    ) -> Result<PhotonMultiViewStrokeProposal, MultiViewStrokeError> {
        Ok(PhotonMultiViewStrokeProposal {
            id: self.id,
            revision: self.revision,
            views: views.to_vec(),
            controls: controls.to_vec(),
            options,
            preview: preview_multi_view_stroke(
                &self.surfaces,
                &self.seams,
                views,
                controls,
                options,
            )?,
        })
    }
    pub fn commit_multi_view_stroke(
        &mut self,
        proposal: PhotonMultiViewStrokeProposal,
    ) -> Result<(), MultiViewStrokeError> {
        if proposal.id != self.id || proposal.revision != self.revision {
            return Err(MultiViewStrokeError::StaleProposal);
        }
        let replay = preview_multi_view_stroke(
            &self.surfaces,
            &self.seams,
            &proposal.views,
            &proposal.controls,
            proposal.options,
        )?;
        if replay != proposal.preview {
            return Err(MultiViewStrokeError::ReplayMismatch);
        }
        self.commit(PhotonNetworkProposal {
            id: self.id,
            revision: self.revision,
            preview: replay.coupled,
        })
        .map_err(MultiViewStrokeError::JointSolve)
    }
    pub fn commit(&mut self, proposal: PhotonNetworkProposal) -> Result<(), Error> {
        if proposal.id != self.id || proposal.revision != self.revision {
            return Err(Error::StaleProposal);
        }
        if proposal.preview.surfaces == self.surfaces
            || proposal.preview.after_rms >= proposal.preview.before_rms
        {
            return Err(Error::ConstraintViolation);
        }
        self.apply_verified_surfaces(proposal.preview.surfaces)
    }
    fn apply_verified_surfaces(&mut self, surfaces: Vec<Surface>) -> Result<(), Error> {
        if surfaces == self.surfaces {
            return Err(Error::ConstraintViolation);
        }
        validate_graph(&surfaces, &self.seams)?;
        for s in &surfaces {
            check_sampled_regularity(s)?;
        }
        let revision = self
            .revision
            .checked_add(1)
            .ok_or(Error::RevisionExhausted)?;
        let old = std::mem::replace(&mut self.surfaces, surfaces);
        record(&mut self.undo, old);
        self.redo.clear();
        self.revision = revision;
        Ok(())
    }
    pub fn undo(&mut self) -> Result<(), Error> {
        let revision = self
            .revision
            .checked_add(1)
            .ok_or(Error::RevisionExhausted)?;
        let next = self.undo.pop_back().ok_or(Error::InvalidInput)?;
        let old = std::mem::replace(&mut self.surfaces, next);
        record(&mut self.redo, old);
        self.revision = revision;
        Ok(())
    }
    pub fn redo(&mut self) -> Result<(), Error> {
        let revision = self
            .revision
            .checked_add(1)
            .ok_or(Error::RevisionExhausted)?;
        let next = self.redo.pop_back().ok_or(Error::InvalidInput)?;
        let old = std::mem::replace(&mut self.surfaces, next);
        record(&mut self.undo, old);
        self.revision = revision;
        Ok(())
    }
}

/// Immutable original trim definitions plus one actual revision-safe network
/// document. Visible native regions are always reconstructed from the
/// current committed surfaces and the exact original UV ring identities.
#[derive(Debug)]
pub struct PhotonTrimmedNetworkDocument {
    inner: PhotonNetworkDocument,
    original_panels: Vec<super::NativeTrimmedPhotonPanel>,
}
#[derive(Debug)]
pub struct PhotonTrimmedStrokeProposal {
    id: u64,
    revision: u64,
    request: super::CameraStrokeRequest,
    controls: Vec<super::CameraStrokeControls>,
    options: CoupledOptions,
    preview: super::TrimmedStrokePreview,
}
impl PhotonTrimmedStrokeProposal {
    pub fn preview(&self) -> &super::TrimmedStrokePreview {
        &self.preview
    }
}
impl PhotonTrimmedNetworkDocument {
    pub fn new(
        panels: Vec<super::NativeTrimmedPhotonPanel>,
        seams: Vec<Seam>,
    ) -> Result<Self, super::TrimmedStrokeError> {
        super::trimmed_stroke::validate_trimmed_panels(&panels)?;
        let inner = PhotonNetworkDocument::new(
            panels.iter().map(|p| p.region.surface().clone()).collect(),
            seams,
        )?;
        Ok(Self {
            inner,
            original_panels: panels,
        })
    }
    pub fn revision(&self) -> u64 {
        self.inner.revision()
    }
    pub fn panels(
        &self,
    ) -> Result<Vec<super::NativeTrimmedPhotonPanel>, super::TrimmedStrokeError> {
        super::trimmed_stroke::rebuild_trimmed_panels(&self.original_panels, &self.inner.surfaces)
    }
    pub fn preview(
        &self,
        request: &super::CameraStrokeRequest,
        controls: &[super::CameraStrokeControls],
        options: CoupledOptions,
    ) -> Result<PhotonTrimmedStrokeProposal, super::TrimmedStrokeError> {
        let preview = super::preview_trimmed_camera_stroke(
            &self.panels()?,
            &self.inner.seams,
            request,
            controls,
            options,
        )?;
        Ok(PhotonTrimmedStrokeProposal {
            id: self.inner.id,
            revision: self.inner.revision,
            request: request.clone(),
            controls: controls.to_vec(),
            options,
            preview,
        })
    }
    pub fn commit(
        &mut self,
        p: PhotonTrimmedStrokeProposal,
    ) -> Result<(), super::TrimmedStrokeError> {
        if p.id != self.inner.id || p.revision != self.inner.revision {
            return Err(super::TrimmedStrokeError::StaleProposal);
        }
        let replay = super::preview_trimmed_camera_stroke(
            &self.panels()?,
            &self.inner.seams,
            &p.request,
            &p.controls,
            p.options,
        )?;
        if replay != p.preview {
            return Err(super::TrimmedStrokeError::ReplayMismatch);
        }
        self.inner.commit(PhotonNetworkProposal {
            id: self.inner.id,
            revision: self.inner.revision,
            preview: replay.coupled,
        })?;
        Ok(())
    }
    pub fn undo(&mut self) -> Result<(), super::TrimmedStrokeError> {
        self.inner.undo()?;
        Ok(())
    }
    pub fn redo(&mut self) -> Result<(), super::TrimmedStrokeError> {
        self.inner.redo()?;
        Ok(())
    }
}

/// Separate protected-conic document. The original locked-region API is
/// unchanged. Cumulative stored net differences are re-proved against
/// immutable source templates on every read/commit/undo/redo.
#[derive(Debug)]
pub struct PhotonProtectedTrimNetworkDocument {
    inner: PhotonNetworkDocument,
    original_panels: Vec<super::NativeTrimmedPhotonPanel>,
    source_id: String,
}
#[derive(Debug)]
pub struct PhotonProtectedTrimProposal {
    id: u64,
    revision: u64,
    request: super::CameraStrokeRequest,
    options: super::ProtectedTrimModeOptions,
    preview: super::ProtectedTrimModePreview,
}
impl PhotonProtectedTrimProposal {
    pub fn preview(&self) -> &super::ProtectedTrimModePreview {
        &self.preview
    }
}
impl PhotonProtectedTrimNetworkDocument {
    pub fn new(
        panels: Vec<super::NativeTrimmedPhotonPanel>,
        seams: Vec<Seam>,
        source_id: String,
    ) -> Result<Self, super::ProtectedTrimModeError> {
        super::protected_trim_mode::validate_mode_source(&panels, &source_id)?;
        let inner = PhotonNetworkDocument::new(
            panels.iter().map(|p| p.region.surface().clone()).collect(),
            seams,
        )?;
        Ok(Self {
            inner,
            original_panels: panels,
            source_id,
        })
    }
    pub fn revision(&self) -> u64 {
        self.inner.revision()
    }
    pub fn panels(
        &self,
    ) -> Result<Vec<super::NativeTrimmedPhotonPanel>, super::ProtectedTrimModeError> {
        super::protected_trim_mode::rebuild_protected_trim_panels(
            &self.original_panels,
            &self.inner.surfaces,
            &self.source_id,
        )
    }
    pub fn preview(
        &self,
        request: &super::CameraStrokeRequest,
        options: &super::ProtectedTrimModeOptions,
    ) -> Result<PhotonProtectedTrimProposal, super::ProtectedTrimModeError> {
        if options.source_id != self.source_id {
            return Err(super::ProtectedTrimModeError::InvalidRequest);
        }
        let preview = super::preview_protected_trim_mode(
            &self.panels()?,
            &self.inner.seams,
            request,
            options,
        )?;
        let surfaces = preview
            .candidate_panels
            .iter()
            .map(|p| p.region.surface().clone())
            .collect::<Vec<_>>();
        super::protected_trim_mode::rebuild_protected_trim_panels(
            &self.original_panels,
            &surfaces,
            &self.source_id,
        )?;
        Ok(PhotonProtectedTrimProposal {
            id: self.inner.id,
            revision: self.inner.revision,
            request: request.clone(),
            options: options.clone(),
            preview,
        })
    }
    pub fn commit(
        &mut self,
        p: PhotonProtectedTrimProposal,
    ) -> Result<(), super::ProtectedTrimModeError> {
        if p.id != self.inner.id || p.revision != self.inner.revision {
            return Err(super::ProtectedTrimModeError::StaleProposal);
        }
        let replay = self.preview(&p.request, &p.options)?;
        if replay.preview != p.preview {
            return Err(super::ProtectedTrimModeError::ReplayMismatch);
        }
        let surfaces = replay
            .preview
            .candidate_panels
            .into_iter()
            .map(|p| p.region.surface().clone())
            .collect::<Vec<_>>();
        self.inner.apply_verified_surfaces(surfaces)?;
        Ok(())
    }
    pub fn undo(&mut self) -> Result<(), super::ProtectedTrimModeError> {
        self.inner.undo()?;
        Ok(())
    }
    pub fn redo(&mut self) -> Result<(), super::ProtectedTrimModeError> {
        self.inner.redo()?;
        Ok(())
    }
}

/// Separate protected-conic document. The original locked-region API is
/// unchanged. Cumulative stored net differences are re-proved against
/// immutable source templates on every read/commit/undo/redo.
#[derive(Debug)]
pub struct PhotonProtectedTrimMultiModeDocument {
    inner: PhotonNetworkDocument,
    original_panels: Vec<super::NativeTrimmedPhotonPanel>,
    source_id: String,
}
#[derive(Debug)]
pub struct PhotonProtectedTrimMultiModeProposal {
    id: u64,
    revision: u64,
    request: Vec<super::CameraStrokeView>,
    options: super::ProtectedTrimModeOptions,
    preview: super::ProtectedTrimMultiModePreview,
}
impl PhotonProtectedTrimMultiModeProposal {
    pub fn preview(&self) -> &super::ProtectedTrimMultiModePreview {
        &self.preview
    }
}
impl PhotonProtectedTrimMultiModeDocument {
    pub fn new(
        panels: Vec<super::NativeTrimmedPhotonPanel>,
        seams: Vec<Seam>,
        source_id: String,
    ) -> Result<Self, super::ProtectedTrimModeError> {
        super::protected_trim_mode::validate_multi_source(&panels, &source_id)?;
        let inner = PhotonNetworkDocument::new(
            panels.iter().map(|p| p.region.surface().clone()).collect(),
            seams,
        )?;
        Ok(Self {
            inner,
            original_panels: panels,
            source_id,
        })
    }
    pub fn revision(&self) -> u64 {
        self.inner.revision()
    }
    pub fn panels(
        &self,
    ) -> Result<Vec<super::NativeTrimmedPhotonPanel>, super::ProtectedTrimModeError> {
        super::protected_trim_mode::rebuild_multi_panels(
            &self.original_panels,
            &self.inner.surfaces,
            &self.source_id,
        )
    }
    pub fn preview(
        &self,
        request: &[super::CameraStrokeView],
        options: &super::ProtectedTrimModeOptions,
    ) -> Result<PhotonProtectedTrimMultiModeProposal, super::ProtectedTrimModeError> {
        if options.source_id != self.source_id {
            return Err(super::ProtectedTrimModeError::InvalidRequest);
        }
        let preview = super::preview_protected_trim_multi_mode(
            &self.panels()?,
            &self.inner.seams,
            request,
            options,
        )?;
        let surfaces = preview
            .candidate_panels
            .iter()
            .map(|p| p.region.surface().clone())
            .collect::<Vec<_>>();
        super::protected_trim_mode::rebuild_multi_panels(
            &self.original_panels,
            &surfaces,
            &self.source_id,
        )?;
        Ok(PhotonProtectedTrimMultiModeProposal {
            id: self.inner.id,
            revision: self.inner.revision,
            request: request.to_vec(),
            options: options.clone(),
            preview,
        })
    }
    pub fn commit(
        &mut self,
        p: PhotonProtectedTrimMultiModeProposal,
    ) -> Result<(), super::ProtectedTrimModeError> {
        if p.id != self.inner.id || p.revision != self.inner.revision {
            return Err(super::ProtectedTrimModeError::StaleProposal);
        }
        let replay = self.preview(&p.request, &p.options)?;
        if replay.preview != p.preview {
            return Err(super::ProtectedTrimModeError::ReplayMismatch);
        }
        let surfaces = replay
            .preview
            .candidate_panels
            .into_iter()
            .map(|p| p.region.surface().clone())
            .collect::<Vec<_>>();
        self.inner.apply_verified_surfaces(surfaces)?;
        Ok(())
    }
    pub fn undo(&mut self) -> Result<(), super::ProtectedTrimModeError> {
        self.inner.undo()?;
        Ok(())
    }
    pub fn redo(&mut self) -> Result<(), super::ProtectedTrimModeError> {
        self.inner.redo()?;
        Ok(())
    }
}

/// Separate protected-conic document. The original locked-region API is
/// unchanged. Cumulative stored net differences are re-proved against
/// immutable source templates on every read/commit/undo/redo.
#[derive(Debug)]
pub struct PhotonProtectedDoubleTrimModeDocument {
    inner: PhotonNetworkDocument,
    original_panels: Vec<super::NativeTrimmedPhotonPanel>,
    source_id: String,
}
#[derive(Debug)]
pub struct PhotonProtectedDoubleTrimModeProposal {
    id: u64,
    revision: u64,
    request: Vec<super::CameraStrokeView>,
    options: super::ProtectedTrimModeOptions,
    preview: super::ProtectedDoubleTrimModePreview,
}
impl PhotonProtectedDoubleTrimModeProposal {
    pub fn preview(&self) -> &super::ProtectedDoubleTrimModePreview {
        &self.preview
    }
}
impl PhotonProtectedDoubleTrimModeDocument {
    pub fn new(
        panels: Vec<super::NativeTrimmedPhotonPanel>,
        seams: Vec<Seam>,
        source_id: String,
    ) -> Result<Self, super::ProtectedTrimModeError> {
        super::protected_trim_mode::validate_double_source(&panels, &source_id)?;
        let inner = PhotonNetworkDocument::new(
            panels.iter().map(|p| p.region.surface().clone()).collect(),
            seams,
        )?;
        Ok(Self {
            inner,
            original_panels: panels,
            source_id,
        })
    }
    pub fn revision(&self) -> u64 {
        self.inner.revision()
    }
    pub fn panels(
        &self,
    ) -> Result<Vec<super::NativeTrimmedPhotonPanel>, super::ProtectedTrimModeError> {
        super::protected_trim_mode::rebuild_double_panels(
            &self.original_panels,
            &self.inner.surfaces,
            &self.source_id,
        )
    }
    pub fn preview(
        &self,
        request: &[super::CameraStrokeView],
        options: &super::ProtectedTrimModeOptions,
    ) -> Result<PhotonProtectedDoubleTrimModeProposal, super::ProtectedTrimModeError> {
        if options.source_id != self.source_id {
            return Err(super::ProtectedTrimModeError::InvalidRequest);
        }
        let preview = super::preview_protected_double_trim_mode(
            &self.panels()?,
            &self.inner.seams,
            request,
            options,
        )?;
        let surfaces = preview
            .candidate_panels
            .iter()
            .map(|p| p.region.surface().clone())
            .collect::<Vec<_>>();
        super::protected_trim_mode::rebuild_double_panels(
            &self.original_panels,
            &surfaces,
            &self.source_id,
        )?;
        Ok(PhotonProtectedDoubleTrimModeProposal {
            id: self.inner.id,
            revision: self.inner.revision,
            request: request.to_vec(),
            options: options.clone(),
            preview,
        })
    }
    pub fn commit(
        &mut self,
        p: PhotonProtectedDoubleTrimModeProposal,
    ) -> Result<(), super::ProtectedTrimModeError> {
        if p.id != self.inner.id || p.revision != self.inner.revision {
            return Err(super::ProtectedTrimModeError::StaleProposal);
        }
        let replay = self.preview(&p.request, &p.options)?;
        if replay.preview != p.preview {
            return Err(super::ProtectedTrimModeError::ReplayMismatch);
        }
        let surfaces = replay
            .preview
            .candidate_panels
            .into_iter()
            .map(|p| p.region.surface().clone())
            .collect::<Vec<_>>();
        self.inner.apply_verified_surfaces(surfaces)?;
        Ok(())
    }
    pub fn undo(&mut self) -> Result<(), super::ProtectedTrimModeError> {
        self.inner.undo()?;
        Ok(())
    }
    pub fn redo(&mut self) -> Result<(), super::ProtectedTrimModeError> {
        self.inner.redo()?;
        Ok(())
    }
}

/// Separate protected-conic document. The original locked-region API is
/// unchanged. Cumulative stored net differences are re-proved against
/// immutable source templates on every read/commit/undo/redo.
#[derive(Debug)]
pub struct PhotonProtectedCrossPanelModeDocument {
    inner: PhotonNetworkDocument,
    original_panels: Vec<super::NativeTrimmedPhotonPanel>,
    source_ids: [String; 2],
}
#[derive(Debug)]
pub struct PhotonProtectedCrossPanelModeProposal {
    id: u64,
    revision: u64,
    request: Vec<super::CameraStrokeView>,
    options: [super::ProtectedTrimModeOptions; 2],
    preview: super::ProtectedCrossPanelModePreview,
}
impl PhotonProtectedCrossPanelModeProposal {
    pub fn preview(&self) -> &super::ProtectedCrossPanelModePreview {
        &self.preview
    }
}
impl PhotonProtectedCrossPanelModeDocument {
    pub fn new(
        panels: Vec<super::NativeTrimmedPhotonPanel>,
        seams: Vec<Seam>,
        source_ids: [String; 2],
    ) -> Result<Self, super::ProtectedTrimModeError> {
        super::protected_trim_mode::validate_cross_sources(&panels, &source_ids)?;
        let inner = PhotonNetworkDocument::new(
            panels.iter().map(|p| p.region.surface().clone()).collect(),
            seams,
        )?;
        Ok(Self {
            inner,
            original_panels: panels,
            source_ids,
        })
    }
    pub fn revision(&self) -> u64 {
        self.inner.revision()
    }
    pub fn panels(
        &self,
    ) -> Result<Vec<super::NativeTrimmedPhotonPanel>, super::ProtectedTrimModeError> {
        super::protected_trim_mode::rebuild_cross_panels(
            &self.original_panels,
            &self.inner.surfaces,
            &self.source_ids,
        )
    }
    pub fn preview(
        &self,
        request: &[super::CameraStrokeView],
        options: &[super::ProtectedTrimModeOptions; 2],
    ) -> Result<PhotonProtectedCrossPanelModeProposal, super::ProtectedTrimModeError> {
        if (*options).clone().map(|o| o.source_id) != self.source_ids {
            return Err(super::ProtectedTrimModeError::InvalidRequest);
        }
        let preview = super::preview_protected_cross_panel_modes(
            &self.panels()?,
            &self.inner.seams,
            request,
            options,
        )?;
        let surfaces = preview
            .candidate_panels
            .iter()
            .map(|p| p.region.surface().clone())
            .collect::<Vec<_>>();
        super::protected_trim_mode::rebuild_cross_panels(
            &self.original_panels,
            &surfaces,
            &self.source_ids,
        )?;
        Ok(PhotonProtectedCrossPanelModeProposal {
            id: self.inner.id,
            revision: self.inner.revision,
            request: request.to_vec(),
            options: options.clone(),
            preview,
        })
    }
    pub fn commit(
        &mut self,
        p: PhotonProtectedCrossPanelModeProposal,
    ) -> Result<(), super::ProtectedTrimModeError> {
        if p.id != self.inner.id || p.revision != self.inner.revision {
            return Err(super::ProtectedTrimModeError::StaleProposal);
        }
        let replay = self.preview(&p.request, &p.options)?;
        if replay.preview != p.preview {
            return Err(super::ProtectedTrimModeError::ReplayMismatch);
        }
        let surfaces = replay
            .preview
            .candidate_panels
            .into_iter()
            .map(|p| p.region.surface().clone())
            .collect::<Vec<_>>();
        self.inner.apply_verified_surfaces(surfaces)?;
        Ok(())
    }
    pub fn undo(&mut self) -> Result<(), super::ProtectedTrimModeError> {
        self.inner.undo()?;
        Ok(())
    }
    pub fn redo(&mut self) -> Result<(), super::ProtectedTrimModeError> {
        self.inner.redo()?;
        Ok(())
    }
}

/// Separate protected-conic document. The original locked-region API is
/// unchanged. Cumulative stored net differences are re-proved against
/// immutable source templates on every read/commit/undo/redo.
#[derive(Debug)]
pub struct PhotonProtectedMovingSeamModeDocument {
    inner: PhotonNetworkDocument,
    original_panels: Vec<super::NativeTrimmedPhotonPanel>,
    source_ids: [String; 2],
}
#[derive(Debug)]
pub struct PhotonProtectedMovingSeamModeProposal {
    id: u64,
    revision: u64,
    request: Vec<super::CameraStrokeView>,
    options: [super::ProtectedTrimModeOptions; 2],
    max_seam_amplitude_mm: f64,
    preview: super::ProtectedMovingSeamModePreview,
}
impl PhotonProtectedMovingSeamModeProposal {
    pub fn preview(&self) -> &super::ProtectedMovingSeamModePreview {
        &self.preview
    }
}
impl PhotonProtectedMovingSeamModeDocument {
    pub fn new(
        panels: Vec<super::NativeTrimmedPhotonPanel>,
        seams: Vec<Seam>,
        source_ids: [String; 2],
    ) -> Result<Self, super::ProtectedTrimModeError> {
        super::protected_trim_mode::validate_moving_sources(&panels, &source_ids)?;
        let inner = PhotonNetworkDocument::new(
            panels.iter().map(|p| p.region.surface().clone()).collect(),
            seams,
        )?;
        Ok(Self {
            inner,
            original_panels: panels,
            source_ids,
        })
    }
    pub fn revision(&self) -> u64 {
        self.inner.revision()
    }
    pub fn panels(
        &self,
    ) -> Result<Vec<super::NativeTrimmedPhotonPanel>, super::ProtectedTrimModeError> {
        super::protected_trim_mode::rebuild_moving_panels(
            &self.original_panels,
            &self.inner.surfaces,
            &self.source_ids,
        )
    }
    pub fn preview(
        &self,
        request: &[super::CameraStrokeView],
        options: &[super::ProtectedTrimModeOptions; 2],
        max_seam_amplitude_mm: f64,
    ) -> Result<PhotonProtectedMovingSeamModeProposal, super::ProtectedTrimModeError> {
        if (*options).clone().map(|o| o.source_id) != self.source_ids {
            return Err(super::ProtectedTrimModeError::InvalidRequest);
        }
        let preview = super::preview_protected_moving_seam_modes(
            &self.panels()?,
            &self.inner.seams,
            request,
            options,
            max_seam_amplitude_mm,
        )?;
        let surfaces = preview
            .candidate_panels
            .iter()
            .map(|p| p.region.surface().clone())
            .collect::<Vec<_>>();
        super::protected_trim_mode::rebuild_moving_panels(
            &self.original_panels,
            &surfaces,
            &self.source_ids,
        )?;
        Ok(PhotonProtectedMovingSeamModeProposal {
            id: self.inner.id,
            revision: self.inner.revision,
            request: request.to_vec(),
            options: options.clone(),
            max_seam_amplitude_mm,
            preview,
        })
    }
    pub fn commit(
        &mut self,
        p: PhotonProtectedMovingSeamModeProposal,
    ) -> Result<(), super::ProtectedTrimModeError> {
        if p.id != self.inner.id || p.revision != self.inner.revision {
            return Err(super::ProtectedTrimModeError::StaleProposal);
        }
        let replay = self.preview(&p.request, &p.options, p.max_seam_amplitude_mm)?;
        if replay.preview != p.preview {
            return Err(super::ProtectedTrimModeError::ReplayMismatch);
        }
        let surfaces = replay
            .preview
            .candidate_panels
            .into_iter()
            .map(|p| p.region.surface().clone())
            .collect::<Vec<_>>();
        self.inner.apply_verified_surfaces(surfaces)?;
        Ok(())
    }
    pub fn undo(&mut self) -> Result<(), super::ProtectedTrimModeError> {
        self.inner.undo()?;
        Ok(())
    }
    pub fn redo(&mut self) -> Result<(), super::ProtectedTrimModeError> {
        self.inner.redo()?;
        Ok(())
    }
}

/// Separate protected-conic document. The original locked-region API is
/// unchanged. Cumulative stored net differences are re-proved against
/// immutable source templates on every read/commit/undo/redo.
#[derive(Debug)]
pub struct PhotonProtectedG2MovingSeamModeDocument {
    inner: PhotonNetworkDocument,
    original_panels: Vec<super::NativeTrimmedPhotonPanel>,
    source_ids: [String; 2],
}
#[derive(Debug)]
pub struct PhotonProtectedG2MovingSeamModeProposal {
    id: u64,
    revision: u64,
    request: Vec<super::CameraStrokeView>,
    options: [super::ProtectedTrimModeOptions; 2],
    max_seam_amplitude_mm: f64,
    preview: super::ProtectedG2MovingSeamModePreview,
}
impl PhotonProtectedG2MovingSeamModeProposal {
    pub fn preview(&self) -> &super::ProtectedG2MovingSeamModePreview {
        &self.preview
    }
}
impl PhotonProtectedG2MovingSeamModeDocument {
    pub fn new(
        panels: Vec<super::NativeTrimmedPhotonPanel>,
        seams: Vec<Seam>,
        source_ids: [String; 2],
    ) -> Result<Self, super::ProtectedTrimModeError> {
        super::protected_trim_mode::validate_g2_moving_sources(&panels, &source_ids)?;
        let inner = PhotonNetworkDocument::new(
            panels.iter().map(|p| p.region.surface().clone()).collect(),
            seams,
        )?;
        Ok(Self {
            inner,
            original_panels: panels,
            source_ids,
        })
    }
    pub fn revision(&self) -> u64 {
        self.inner.revision()
    }
    pub fn panels(
        &self,
    ) -> Result<Vec<super::NativeTrimmedPhotonPanel>, super::ProtectedTrimModeError> {
        super::protected_trim_mode::rebuild_g2_moving_panels(
            &self.original_panels,
            &self.inner.surfaces,
            &self.source_ids,
        )
    }
    pub fn preview(
        &self,
        request: &[super::CameraStrokeView],
        options: &[super::ProtectedTrimModeOptions; 2],
        max_seam_amplitude_mm: f64,
    ) -> Result<PhotonProtectedG2MovingSeamModeProposal, super::ProtectedTrimModeError> {
        if (*options).clone().map(|o| o.source_id) != self.source_ids {
            return Err(super::ProtectedTrimModeError::InvalidRequest);
        }
        let preview = super::preview_protected_g2_moving_seam_modes(
            &self.panels()?,
            &self.inner.seams,
            request,
            options,
            max_seam_amplitude_mm,
        )?;
        let surfaces = preview
            .candidate_panels
            .iter()
            .map(|p| p.region.surface().clone())
            .collect::<Vec<_>>();
        super::protected_trim_mode::rebuild_g2_moving_panels(
            &self.original_panels,
            &surfaces,
            &self.source_ids,
        )?;
        Ok(PhotonProtectedG2MovingSeamModeProposal {
            id: self.inner.id,
            revision: self.inner.revision,
            request: request.to_vec(),
            options: options.clone(),
            max_seam_amplitude_mm,
            preview,
        })
    }
    pub fn commit(
        &mut self,
        p: PhotonProtectedG2MovingSeamModeProposal,
    ) -> Result<(), super::ProtectedTrimModeError> {
        if p.id != self.inner.id || p.revision != self.inner.revision {
            return Err(super::ProtectedTrimModeError::StaleProposal);
        }
        let replay = self.preview(&p.request, &p.options, p.max_seam_amplitude_mm)?;
        if replay.preview != p.preview {
            return Err(super::ProtectedTrimModeError::ReplayMismatch);
        }
        let surfaces = replay
            .preview
            .candidate_panels
            .into_iter()
            .map(|p| p.region.surface().clone())
            .collect::<Vec<_>>();
        self.inner.apply_verified_surfaces(surfaces)?;
        Ok(())
    }
    pub fn undo(&mut self) -> Result<(), super::ProtectedTrimModeError> {
        self.inner.undo()?;
        Ok(())
    }
    pub fn redo(&mut self) -> Result<(), super::ProtectedTrimModeError> {
        self.inner.redo()?;
        Ok(())
    }
}

/// Separate protected-conic document. The original locked-region API is
/// unchanged. Cumulative stored net differences are re-proved against
/// immutable source templates on every read/commit/undo/redo.
#[derive(Debug)]
pub struct PhotonProtectedThreePanelNetworkDocument {
    inner: PhotonNetworkDocument,
    original_panels: Vec<super::NativeTrimmedPhotonPanel>,
    source_ids: [String; 3],
}
#[derive(Debug)]
pub struct PhotonProtectedThreePanelNetworkProposal {
    id: u64,
    revision: u64,
    request: Vec<super::CameraStrokeView>,
    options: super::ProtectedThreePanelNetworkOptions,
    preview: super::ProtectedThreePanelNetworkPreview,
}
impl PhotonProtectedThreePanelNetworkProposal {
    pub fn preview(&self) -> &super::ProtectedThreePanelNetworkPreview {
        &self.preview
    }
}
impl PhotonProtectedThreePanelNetworkDocument {
    pub fn new(
        panels: Vec<super::NativeTrimmedPhotonPanel>,
        seams: Vec<Seam>,
        source_ids: [String; 3],
    ) -> Result<Self, super::ProtectedTrimModeError> {
        super::protected_trim_mode::validate_three_sources(&panels, &source_ids)?;
        let inner = PhotonNetworkDocument::new(
            panels.iter().map(|p| p.region.surface().clone()).collect(),
            seams,
        )?;
        Ok(Self {
            inner,
            original_panels: panels,
            source_ids,
        })
    }
    pub fn revision(&self) -> u64 {
        self.inner.revision()
    }
    pub fn panels(
        &self,
    ) -> Result<Vec<super::NativeTrimmedPhotonPanel>, super::ProtectedTrimModeError> {
        super::protected_trim_mode::rebuild_three_panels(
            &self.original_panels,
            &self.inner.surfaces,
            &self.source_ids,
        )
    }
    pub fn preview(
        &self,
        request: &[super::CameraStrokeView],
        options: &super::ProtectedThreePanelNetworkOptions,
    ) -> Result<PhotonProtectedThreePanelNetworkProposal, super::ProtectedTrimModeError> {
        if options.source_ids != self.source_ids {
            return Err(super::ProtectedTrimModeError::InvalidRequest);
        }
        let preview = super::preview_protected_three_panel_network(
            &self.panels()?,
            &self.inner.seams,
            request,
            options,
        )?;
        let surfaces = preview
            .candidate_panels
            .iter()
            .map(|p| p.region.surface().clone())
            .collect::<Vec<_>>();
        super::protected_trim_mode::rebuild_three_panels(
            &self.original_panels,
            &surfaces,
            &self.source_ids,
        )?;
        Ok(PhotonProtectedThreePanelNetworkProposal {
            id: self.inner.id,
            revision: self.inner.revision,
            request: request.to_vec(),
            options: options.clone(),
            preview,
        })
    }
    pub fn commit(
        &mut self,
        p: PhotonProtectedThreePanelNetworkProposal,
    ) -> Result<(), super::ProtectedTrimModeError> {
        if p.id != self.inner.id || p.revision != self.inner.revision {
            return Err(super::ProtectedTrimModeError::StaleProposal);
        }
        let replay = self.preview(&p.request, &p.options)?;
        if replay.preview != p.preview {
            return Err(super::ProtectedTrimModeError::ReplayMismatch);
        }
        let surfaces = replay
            .preview
            .candidate_panels
            .into_iter()
            .map(|p| p.region.surface().clone())
            .collect::<Vec<_>>();
        self.inner.apply_verified_surfaces(surfaces)?;
        Ok(())
    }
    pub fn undo(&mut self) -> Result<(), super::ProtectedTrimModeError> {
        self.inner.undo()?;
        Ok(())
    }
    pub fn redo(&mut self) -> Result<(), super::ProtectedTrimModeError> {
        self.inner.redo()?;
        Ok(())
    }
}

/// Separate protected-conic document. The original locked-region API is
/// unchanged. Cumulative stored net differences are re-proved against
/// immutable source templates on every read/commit/undo/redo.
#[derive(Debug)]
pub struct PhotonProtectedOrientedNetworkDocument {
    inner: PhotonNetworkDocument,
    original_panels: Vec<super::NativeTrimmedPhotonPanel>,
    source_ids: [String; 3],
    frame: super::ExactOpticalChartFrame,
}
#[derive(Debug)]
pub struct PhotonProtectedOrientedNetworkProposal {
    id: u64,
    revision: u64,
    request: Vec<super::CameraStrokeView>,
    options: super::ProtectedThreePanelNetworkOptions,
    preview: super::ProtectedOrientedNetworkPreview,
}
impl PhotonProtectedOrientedNetworkProposal {
    pub fn preview(&self) -> &super::ProtectedOrientedNetworkPreview {
        &self.preview
    }
}
impl PhotonProtectedOrientedNetworkDocument {
    pub fn new(
        panels: Vec<super::NativeTrimmedPhotonPanel>,
        seams: Vec<Seam>,
        source_ids: [String; 3],
        frame: super::ExactOpticalChartFrame,
    ) -> Result<Self, super::ProtectedTrimModeError> {
        super::protected_trim_mode::validate_oriented_sources(&panels, &source_ids, &frame)?;
        let inner = PhotonNetworkDocument::new(
            panels.iter().map(|p| p.region.surface().clone()).collect(),
            seams,
        )?;
        Ok(Self {
            inner,
            original_panels: panels,
            source_ids,
            frame,
        })
    }
    pub fn revision(&self) -> u64 {
        self.inner.revision()
    }
    pub fn panels(
        &self,
    ) -> Result<Vec<super::NativeTrimmedPhotonPanel>, super::ProtectedTrimModeError> {
        super::protected_trim_mode::rebuild_oriented_panels(
            &self.original_panels,
            &self.inner.surfaces,
            &self.source_ids,
            &self.frame,
        )
    }
    pub fn preview(
        &self,
        request: &[super::CameraStrokeView],
        options: &super::ProtectedThreePanelNetworkOptions,
    ) -> Result<PhotonProtectedOrientedNetworkProposal, super::ProtectedTrimModeError> {
        if options.source_ids != self.source_ids {
            return Err(super::ProtectedTrimModeError::InvalidRequest);
        }
        let preview = super::preview_protected_oriented_three_panel_network(
            &self.panels()?,
            &self.inner.seams,
            request,
            options,
            &self.frame,
        )?;
        let surfaces = preview
            .network
            .candidate_panels
            .iter()
            .map(|p| p.region.surface().clone())
            .collect::<Vec<_>>();
        super::protected_trim_mode::rebuild_oriented_panels(
            &self.original_panels,
            &surfaces,
            &self.source_ids,
            &self.frame,
        )?;
        Ok(PhotonProtectedOrientedNetworkProposal {
            id: self.inner.id,
            revision: self.inner.revision,
            request: request.to_vec(),
            options: options.clone(),
            preview,
        })
    }
    pub fn commit(
        &mut self,
        p: PhotonProtectedOrientedNetworkProposal,
    ) -> Result<(), super::ProtectedTrimModeError> {
        if p.id != self.inner.id || p.revision != self.inner.revision {
            return Err(super::ProtectedTrimModeError::StaleProposal);
        }
        let replay = self.preview(&p.request, &p.options)?;
        if replay.preview != p.preview {
            return Err(super::ProtectedTrimModeError::ReplayMismatch);
        }
        let surfaces = replay
            .preview
            .network
            .candidate_panels
            .into_iter()
            .map(|p| p.region.surface().clone())
            .collect::<Vec<_>>();
        self.inner.apply_verified_surfaces(surfaces)?;
        Ok(())
    }
    pub fn undo(&mut self) -> Result<(), super::ProtectedTrimModeError> {
        self.inner.undo()?;
        Ok(())
    }
    pub fn redo(&mut self) -> Result<(), super::ProtectedTrimModeError> {
        self.inner.redo()?;
        Ok(())
    }
}

/// Separate protected-conic document. The original locked-region API is
/// unchanged. Cumulative stored net differences are re-proved against
/// immutable source templates on every read/commit/undo/redo.
#[derive(Debug)]
pub struct PhotonProtectedG3MovingSeamModeDocument {
    inner: PhotonNetworkDocument,
    original_panels: Vec<super::NativeTrimmedPhotonPanel>,
    source_ids: [String; 2],
}
#[derive(Debug)]
pub struct PhotonProtectedG3MovingSeamModeProposal {
    id: u64,
    revision: u64,
    request: Vec<super::CameraStrokeView>,
    options: [super::ProtectedTrimModeOptions; 2],
    max_seam_amplitude_mm: f64,
    preview: super::ProtectedG3MovingSeamModePreview,
}
impl PhotonProtectedG3MovingSeamModeProposal {
    pub fn preview(&self) -> &super::ProtectedG3MovingSeamModePreview {
        &self.preview
    }
}
impl PhotonProtectedG3MovingSeamModeDocument {
    pub fn new(
        panels: Vec<super::NativeTrimmedPhotonPanel>,
        seams: Vec<Seam>,
        source_ids: [String; 2],
    ) -> Result<Self, super::ProtectedTrimModeError> {
        super::protected_trim_mode::validate_g3_moving_sources(&panels, &source_ids)?;
        let inner = PhotonNetworkDocument::new(
            panels.iter().map(|p| p.region.surface().clone()).collect(),
            seams,
        )?;
        Ok(Self {
            inner,
            original_panels: panels,
            source_ids,
        })
    }
    pub fn revision(&self) -> u64 {
        self.inner.revision()
    }
    pub fn panels(
        &self,
    ) -> Result<Vec<super::NativeTrimmedPhotonPanel>, super::ProtectedTrimModeError> {
        super::protected_trim_mode::rebuild_g3_moving_panels(
            &self.original_panels,
            &self.inner.surfaces,
            &self.source_ids,
        )
    }
    pub fn preview(
        &self,
        request: &[super::CameraStrokeView],
        options: &[super::ProtectedTrimModeOptions; 2],
        max_seam_amplitude_mm: f64,
    ) -> Result<PhotonProtectedG3MovingSeamModeProposal, super::ProtectedTrimModeError> {
        if (*options).clone().map(|o| o.source_id) != self.source_ids {
            return Err(super::ProtectedTrimModeError::InvalidRequest);
        }
        let preview = super::preview_protected_g3_moving_seam_modes(
            &self.panels()?,
            &self.inner.seams,
            request,
            options,
            max_seam_amplitude_mm,
        )?;
        let surfaces = preview
            .candidate_panels
            .iter()
            .map(|p| p.region.surface().clone())
            .collect::<Vec<_>>();
        super::protected_trim_mode::rebuild_g3_moving_panels(
            &self.original_panels,
            &surfaces,
            &self.source_ids,
        )?;
        Ok(PhotonProtectedG3MovingSeamModeProposal {
            id: self.inner.id,
            revision: self.inner.revision,
            request: request.to_vec(),
            options: options.clone(),
            max_seam_amplitude_mm,
            preview,
        })
    }
    pub fn commit(
        &mut self,
        p: PhotonProtectedG3MovingSeamModeProposal,
    ) -> Result<(), super::ProtectedTrimModeError> {
        if p.id != self.inner.id || p.revision != self.inner.revision {
            return Err(super::ProtectedTrimModeError::StaleProposal);
        }
        let replay = self.preview(&p.request, &p.options, p.max_seam_amplitude_mm)?;
        if replay.preview != p.preview {
            return Err(super::ProtectedTrimModeError::ReplayMismatch);
        }
        let surfaces = replay
            .preview
            .candidate_panels
            .into_iter()
            .map(|p| p.region.surface().clone())
            .collect::<Vec<_>>();
        self.inner.apply_verified_surfaces(surfaces)?;
        Ok(())
    }
    pub fn undo(&mut self) -> Result<(), super::ProtectedTrimModeError> {
        self.inner.undo()?;
        Ok(())
    }
    pub fn redo(&mut self) -> Result<(), super::ProtectedTrimModeError> {
        self.inner.redo()?;
        Ok(())
    }
}
