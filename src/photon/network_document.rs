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
        validate_graph(&proposal.preview.surfaces, &self.seams)?;
        for s in &proposal.preview.surfaces {
            check_sampled_regularity(s)?;
        }
        let revision = self
            .revision
            .checked_add(1)
            .ok_or(Error::RevisionExhausted)?;
        let old = std::mem::replace(&mut self.surfaces, proposal.preview.surfaces);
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
