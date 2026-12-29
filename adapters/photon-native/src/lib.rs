//! Disposable, revision-bound PHOTON desktop consumer. No production app or
//! fallback kernel, and no caller-provided geometry accepted at commit.
use serde::{Deserialize, Serialize};
use std::{
    collections::BTreeSet,
    sync::atomic::{AtomicU64, Ordering},
};
use witness_x::{
    network::{Edge, EdgeRef, Seam},
    nurbs::{Axis, Surface},
    photon::*,
    trim::{FreeTrimRegion, UvCurve},
};
pub const MAX_REQUEST_BYTES: usize = 2 * 1024 * 1024;
static NEXT_SESSION: AtomicU64 = AtomicU64::new(1);
type R<T> = Result<T, Failure>;
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Failure {
    pub code: &'static str,
    pub detail: String,
}
fn fail(code: &'static str, detail: impl std::fmt::Debug) -> Failure {
    Failure {
        code,
        detail: format!("{detail:?}"),
    }
}
fn kernel(e: ProtectedTrimModeError) -> Failure {
    let code = match &e {
        ProtectedTrimModeError::StaleProposal => "stale_proposal",
        ProtectedTrimModeError::ReplayMismatch => "replay_mismatch",
        ProtectedTrimModeError::ConflictingViews { .. } => "conflicting_views",
        ProtectedTrimModeError::ConflictingSourceViews { .. } => "conflicting_source_views",
        ProtectedTrimModeError::VisibilityChanged { .. } => "visibility_changed",
        _ => "native_refusal",
    };
    fail(code, e)
}
fn id_valid(s: &str) -> bool {
    !s.is_empty() && s.len() <= 128 && !s.chars().any(char::is_control)
}
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct AxisData {
    pub degree: usize,
    pub knots: Vec<f64>,
}
impl AxisData {
    fn native(&self) -> R<Axis> {
        if self.knots.len() > 269 {
            return Err(fail("limit", "knots"));
        }
        Axis::new(self.degree, self.knots.clone()).map_err(|e| fail("invalid_axis", e))
    }
    fn export(a: &Axis) -> Self {
        Self {
            degree: a.degree(),
            knots: a.knots().to_vec(),
        }
    }
}
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct CurveData {
    pub axis: AxisData,
    pub poles: Vec<[f64; 2]>,
    pub weights: Vec<f64>,
}
impl CurveData {
    fn native(&self) -> R<UvCurve> {
        if self.poles.len() > 256 || self.weights.len() > 256 {
            return Err(fail("limit", "trim poles"));
        }
        UvCurve::new(
            self.axis.native()?,
            self.poles.clone(),
            self.weights.clone(),
        )
        .map_err(|e| fail("invalid_trim_curve", e))
    }
    fn export(c: &UvCurve) -> Self {
        Self {
            axis: AxisData::export(c.axis()),
            poles: c.poles().to_vec(),
            weights: c.weights().to_vec(),
        }
    }
}
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct PanelData {
    pub source_id: String,
    pub u: AxisData,
    pub v: AxisData,
    pub poles_mm: Vec<[f64; 3]>,
    pub weights: Vec<f64>,
    pub outer: Vec<CurveData>,
    pub holes: Vec<Vec<CurveData>>,
}
impl PanelData {
    fn native(&self) -> R<NativeTrimmedPhotonPanel> {
        if !id_valid(&self.source_id)
            || self.poles_mm.len() > 1024
            || self.weights.len() > 1024
            || self.outer.len() > 32
            || self.holes.len() > 16
            || self.holes.iter().any(|r| r.len() > 32)
        {
            return Err(fail("limit", "panel"));
        }
        // Native constructors normalize a common homogeneous scale. To preserve
        // exact source coefficients across the adapter boundary, require the
        // canonical scale already, rather than silently normalize inputs.
        if self.weights.iter().copied().fold(0., f64::max) != 1.
            || self
                .outer
                .iter()
                .chain(self.holes.iter().flatten())
                .any(|c| c.weights.iter().copied().fold(0., f64::max) != 1.)
        {
            return Err(fail("noncanonical_weights", &self.source_id));
        }
        let surface = Surface::new(
            self.u.native()?,
            self.v.native()?,
            self.poles_mm.clone(),
            self.weights.clone(),
        )
        .map_err(|e| fail("invalid_surface", e))?;
        let ring = |r: &[CurveData]| r.iter().map(CurveData::native).collect::<R<Vec<_>>>();
        let region = FreeTrimRegion::new(
            surface,
            ring(&self.outer)?,
            self.holes.iter().map(|r| ring(r)).collect::<R<_>>()?,
        )
        .map_err(|e| fail("invalid_region", e))?;
        Ok(NativeTrimmedPhotonPanel {
            source_id: self.source_id.clone(),
            region,
        })
    }
    pub fn export(p: &NativeTrimmedPhotonPanel) -> Self {
        let s = p.region.surface();
        let r = p.region.loops();
        let ring = |cs: &[UvCurve]| cs.iter().map(CurveData::export).collect();
        Self {
            source_id: p.source_id.clone(),
            u: AxisData::export(s.axes().0),
            v: AxisData::export(s.axes().1),
            poles_mm: s.poles().to_vec(),
            weights: s.weights().to_vec(),
            outer: ring(&r[0]),
            holes: r[1..].iter().map(|x| ring(x)).collect(),
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum EdgeData {
    UMin,
    UMax,
    VMin,
    VMax,
}
impl From<EdgeData> for Edge {
    fn from(e: EdgeData) -> Self {
        match e {
            EdgeData::UMin => Self::UMin,
            EdgeData::UMax => Self::UMax,
            EdgeData::VMin => Self::VMin,
            EdgeData::VMax => Self::VMax,
        }
    }
}
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Pick {
    pub source_id: String,
    pub edge: EdgeData,
}
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SeamData {
    pub a: Pick,
    pub b: Pick,
    pub reverse: bool,
    pub order: usize,
    pub widths_mm: [f64; 2],
}
impl SeamData {
    fn native(&self, panels: &[NativeTrimmedPhotonPanel]) -> R<Seam> {
        let resolve = |r: &Pick| {
            Ok(EdgeRef {
                patch: panels
                    .iter()
                    .position(|p| p.source_id == r.source_id)
                    .ok_or_else(|| fail("unknown_source", &r.source_id))?,
                edge: r.edge.into(),
            })
        };
        Ok(Seam {
            a: resolve(&self.a)?,
            b: resolve(&self.b)?,
            reverse: self.reverse,
            order: self.order,
            widths: self.widths_mm,
        })
    }
}
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Profile {
    G2MovingSeam {
        editable_source_ids: [String; 2],
    },
    G3MovingSeam {
        editable_source_ids: [String; 2],
    },
    G2ThreePanel {
        editable_source_ids: [String; 3],
    },
    G2OrientedThreePanel {
        editable_source_ids: [String; 3],
        origin_mm: [f64; 3],
        axes: [i8; 3],
    },
}
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Open {
    pub profile: Profile,
    pub panels: Vec<PanelData>,
    pub seams: Vec<SeamData>,
}
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Calibration {
    pub origin_mm: [f64; 3],
    pub right: [f64; 3],
    pub up: [f64; 3],
    pub forward: [f64; 3],
    pub focal_px: [f64; 2],
    pub principal_px: [f64; 2],
    pub viewport_px: [usize; 2],
    pub depth_range_mm: [f64; 2],
}
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Sample {
    pub pixel: [f64; 2],
    pub desired_bar_fraction: f64,
    pub weight: f64,
}
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct View {
    pub view_id: String,
    pub view_weight: f64,
    pub camera: Calibration,
    pub bar_endpoints_mm: [[f64; 3]; 2],
    pub gap_scale_mm: f64,
    pub samples: Vec<Sample>,
    pub max_material_drift_px: f64,
    pub min_screen_rms_reduction: f64,
}
impl View {
    fn native(&self) -> R<CameraStrokeView> {
        if !id_valid(&self.view_id) || self.samples.len() > 512 {
            return Err(fail("limit", "view"));
        }
        let c = &self.camera;
        let camera = PinholeCamera::new(PinholeCalibration {
            origin_mm: c.origin_mm,
            right: c.right,
            up: c.up,
            forward: c.forward,
            focal_px: c.focal_px,
            principal_px: c.principal_px,
            viewport_px: c.viewport_px,
            depth_range_mm: c.depth_range_mm,
        })
        .map_err(|e| fail("invalid_camera", e))?;
        let bar = LightBar::new(self.bar_endpoints_mm[0], self.bar_endpoints_mm[1])
            .map_err(|e| fail("invalid_bar", e))?;
        Ok(CameraStrokeView {
            view_id: self.view_id.clone(),
            view_weight: self.view_weight,
            stroke: CameraStrokeRequest {
                camera,
                bar,
                gap_scale_mm: self.gap_scale_mm,
                samples: self
                    .samples
                    .iter()
                    .map(|s| CameraStrokeSample {
                        pixel: s.pixel,
                        desired_bar_fraction: s.desired_bar_fraction,
                        weight: s.weight,
                    })
                    .collect(),
                max_material_drift_px: self.max_material_drift_px,
                min_screen_rms_reduction: self.min_screen_rms_reduction,
            },
        })
    }
}
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SourceControl {
    pub source_id: String,
    pub max_amplitude_mm: f64,
    pub hardpoints: Vec<[f64; 2]>,
}
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Controls {
    TwoPanel {
        sources: [SourceControl; 2],
        max_seam_amplitude_mm: f64,
    },
    ThreePanel {
        source_ids: [String; 3],
        max_amplitudes_mm: [f64; 3],
        hardpoints: [Vec<[f64; 2]>; 3],
    },
}
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Edit {
    pub views: Vec<View>,
    pub controls: Controls,
}
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Revision {
    pub session_id: u64,
    pub revision: u64,
}
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Token {
    pub base: Revision,
    pub serial: u64,
}
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Snapshot {
    pub revision: Revision,
    pub profile: Profile,
    pub panels: Vec<PanelData>,
    pub seams: Vec<SeamData>,
}
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct ViewProof {
    pub view_id: String,
    pub before: f64,
    pub after: f64,
    pub max_material_drift_px: f64,
    pub source_hits: Vec<String>,
    pub original_uv: Vec<[f64; 2]>,
    pub candidate_uv: Vec<[f64; 2]>,
    pub independently_measured_rms_before: f64,
    pub independently_measured_rms_after: f64,
    pub independently_measured_max_ray_error_mm: f64,
    pub independently_measured_max_projection_error_px: f64,
    pub independently_measured_material_drift_px: f64,
}
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct SourceViewProof {
    pub source_id: String,
    pub view_id: String,
    pub before: f64,
    pub after: f64,
}
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct SeamProof {
    pub source_a: String,
    pub source_b: String,
    pub order: usize,
    pub exact_rows: usize,
    pub center_displacement_mm: f64,
    pub normal_gap_deg: f64,
    pub shape_gap_per_mm: f64,
    pub curvature_gradient_gap_per_mm2: Option<f64>,
}
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Preview {
    pub token: Token,
    pub candidate_panels: Vec<PanelData>,
    pub views: Vec<ViewProof>,
    pub source_views: Vec<SourceViewProof>,
    pub moved_seams: Vec<SeamProof>,
    pub rank: usize,
    pub accepted_steps: usize,
}
enum Document {
    G2(PhotonProtectedG2MovingSeamModeDocument),
    G3(PhotonProtectedG3MovingSeamModeDocument),
    Three(PhotonProtectedThreePanelNetworkDocument),
    Oriented(PhotonProtectedOrientedNetworkDocument),
}
enum Proposal {
    G2(PhotonProtectedG2MovingSeamModeProposal),
    G3(PhotonProtectedG3MovingSeamModeProposal),
    Three(PhotonProtectedThreePanelNetworkProposal),
    Oriented(PhotonProtectedOrientedNetworkProposal),
}
macro_rules! dispatch {
    ($d:expr,$name:ident) => {
        match $d {
            Document::G2(d) => d.$name(),
            Document::G3(d) => d.$name(),
            Document::Three(d) => d.$name(),
            Document::Oriented(d) => d.$name(),
        }
    };
}
pub struct Session {
    id: u64,
    serial: u64,
    document: Document,
    profile: Profile,
    seams: Vec<SeamData>,
    pending: Option<(Token, Proposal)>,
}
impl Session {
    pub fn open(open: Open) -> R<Self> {
        if open.panels.len() > 8 || open.seams.len() > 16 || open.panels.is_empty() {
            return Err(fail("limit", "document"));
        }
        let panels = open
            .panels
            .iter()
            .map(PanelData::native)
            .collect::<R<Vec<_>>>()?;
        let ids = panels.iter().map(|p| &p.source_id).collect::<BTreeSet<_>>();
        if ids.len() != panels.len() {
            return Err(fail("duplicate_source", "document"));
        }
        let seams = open
            .seams
            .iter()
            .map(|s| s.native(&panels))
            .collect::<R<Vec<_>>>()?;
        let d = match &open.profile {
            Profile::G2MovingSeam {
                editable_source_ids,
            } => Document::G2(
                PhotonProtectedG2MovingSeamModeDocument::new(
                    panels,
                    seams,
                    editable_source_ids.clone(),
                )
                .map_err(kernel)?,
            ),
            Profile::G3MovingSeam {
                editable_source_ids,
            } => Document::G3(
                PhotonProtectedG3MovingSeamModeDocument::new(
                    panels,
                    seams,
                    editable_source_ids.clone(),
                )
                .map_err(kernel)?,
            ),
            Profile::G2ThreePanel {
                editable_source_ids,
            } => Document::Three(
                PhotonProtectedThreePanelNetworkDocument::new(
                    panels,
                    seams,
                    editable_source_ids.clone(),
                )
                .map_err(kernel)?,
            ),
            Profile::G2OrientedThreePanel {
                editable_source_ids,
                origin_mm,
                axes,
            } => Document::Oriented(
                PhotonProtectedOrientedNetworkDocument::new(
                    panels,
                    seams,
                    editable_source_ids.clone(),
                    ExactOpticalChartFrame::new(*origin_mm, *axes).map_err(kernel)?,
                )
                .map_err(kernel)?,
            ),
        };
        let mut id = NEXT_SESSION.load(Ordering::Relaxed);
        loop {
            let next = id
                .checked_add(1)
                .ok_or_else(|| fail("exhausted", "session"))?;
            match NEXT_SESSION.compare_exchange_weak(id, next, Ordering::Relaxed, Ordering::Relaxed)
            {
                Ok(_) => break,
                Err(v) => id = v,
            }
        }
        Ok(Self {
            id,
            serial: 0,
            document: d,
            profile: open.profile,
            seams: open.seams,
            pending: None,
        })
    }
    pub fn revision(&self) -> Revision {
        Revision {
            session_id: self.id,
            revision: dispatch!(&self.document, revision),
        }
    }
    fn require(&self, base: &Revision) -> R<()> {
        if &self.revision() != base {
            Err(fail("stale_revision", base))
        } else {
            Ok(())
        }
    }
    pub fn snapshot(&self) -> R<Snapshot> {
        Ok(Snapshot {
            revision: self.revision(),
            profile: self.profile.clone(),
            panels: dispatch!(&self.document, panels)
                .map_err(kernel)?
                .iter()
                .map(PanelData::export)
                .collect(),
            seams: self.seams.clone(),
        })
    }
    pub fn preview(&mut self, base: &Revision, edit: Edit) -> R<Preview> {
        self.require(base)?;
        if edit.views.is_empty()
            || edit.views.len() > 8
            || edit
                .views
                .iter()
                .map(|v| &v.view_id)
                .collect::<BTreeSet<_>>()
                .len()
                != edit.views.len()
        {
            return Err(fail("invalid_views", "count or duplicate ID"));
        }
        let views = edit.views.iter().map(View::native).collect::<R<Vec<_>>>()?;
        let originals = dispatch!(&self.document, panels).map_err(kernel)?;
        let proposal = match (&self.document, &edit.controls) {
            (
                Document::G2(d),
                Controls::TwoPanel {
                    sources,
                    max_seam_amplitude_mm,
                },
            ) => Proposal::G2(
                d.preview(&views, &pair_options(sources)?, *max_seam_amplitude_mm)
                    .map_err(kernel)?,
            ),
            (
                Document::G3(d),
                Controls::TwoPanel {
                    sources,
                    max_seam_amplitude_mm,
                },
            ) => Proposal::G3(
                d.preview(&views, &pair_options(sources)?, *max_seam_amplitude_mm)
                    .map_err(kernel)?,
            ),
            (
                Document::Three(d),
                Controls::ThreePanel {
                    source_ids,
                    max_amplitudes_mm,
                    hardpoints,
                },
            ) => Proposal::Three(
                d.preview(
                    &views,
                    &three_options(source_ids, max_amplitudes_mm, hardpoints)?,
                )
                .map_err(kernel)?,
            ),
            (
                Document::Oriented(d),
                Controls::ThreePanel {
                    source_ids,
                    max_amplitudes_mm,
                    hardpoints,
                },
            ) => Proposal::Oriented(
                d.preview(
                    &views,
                    &three_options(source_ids, max_amplitudes_mm, hardpoints)?,
                )
                .map_err(kernel)?,
            ),
            _ => return Err(fail("profile_mismatch", "controls")),
        };
        let serial = self
            .serial
            .checked_add(1)
            .ok_or_else(|| fail("exhausted", "proposal"))?;
        let token = Token {
            base: base.clone(),
            serial,
        };
        let preview = report(&proposal, &originals, &views, &self.seams, token.clone())?;
        self.serial = serial;
        self.pending = Some((token, proposal));
        Ok(preview)
    }
    pub fn discard(&mut self, token: &Token) -> R<Snapshot> {
        self.require(&token.base)?;
        if self.pending.as_ref().map(|p| &p.0) != Some(token) {
            return Err(fail("invalid_proposal", "unknown or replaced token"));
        }
        self.pending = None;
        self.snapshot()
    }
    pub fn commit(&mut self, token: &Token) -> R<Snapshot> {
        self.require(&token.base)?;
        if self.pending.as_ref().map(|p| &p.0) != Some(token) {
            return Err(fail("invalid_proposal", "unknown or replaced token"));
        }
        let (_, p) = self
            .pending
            .take()
            .ok_or_else(|| fail("invalid_proposal", "missing"))?;
        // Native document replays full original camera/source/control request and
        // compares original proof and actual candidate before changing state.
        match (&mut self.document, p) {
            (Document::G2(d), Proposal::G2(p)) => d.commit(p),
            (Document::G3(d), Proposal::G3(p)) => d.commit(p),
            (Document::Three(d), Proposal::Three(p)) => d.commit(p),
            (Document::Oriented(d), Proposal::Oriented(p)) => d.commit(p),
            _ => return Err(fail("profile_mismatch", "proposal")),
        }
        .map_err(kernel)?;
        self.snapshot()
    }
    pub fn undo(&mut self, base: &Revision) -> R<Snapshot> {
        self.require(base)?;
        dispatch!(&mut self.document, undo).map_err(kernel)?;
        self.pending = None;
        self.snapshot()
    }
    pub fn redo(&mut self, base: &Revision) -> R<Snapshot> {
        self.require(base)?;
        dispatch!(&mut self.document, redo).map_err(kernel)?;
        self.pending = None;
        self.snapshot()
    }
}
fn pair_options(s: &[SourceControl; 2]) -> R<[ProtectedTrimModeOptions; 2]> {
    if s.iter().any(|s| s.hardpoints.len() > 64) {
        return Err(fail("limit", "hardpoints"));
    }
    Ok(s.clone().map(|s| ProtectedTrimModeOptions {
        source_id: s.source_id,
        max_amplitude_mm: s.max_amplitude_mm,
        hardpoints: s.hardpoints,
    }))
}
fn three_options(
    ids: &[String; 3],
    max: &[f64; 3],
    h: &[Vec<[f64; 2]>; 3],
) -> R<ProtectedThreePanelNetworkOptions> {
    if h.iter().any(|v| v.len() > 64) {
        return Err(fail("limit", "hardpoints"));
    }
    Ok(ProtectedThreePanelNetworkOptions {
        source_ids: ids.clone(),
        max_amplitudes_mm: *max,
        hardpoints: h.clone(),
    })
}
fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y).powi(2))
        .sum::<f64>()
        .sqrt()
}
fn measure_views(
    originals: &[NativeTrimmedPhotonPanel],
    panels: &[NativeTrimmedPhotonPanel],
    reports: &[ProtectedTrimMultiModeView],
    views: &[CameraStrokeView],
) -> R<Vec<ViewProof>> {
    if reports.len() != views.len() {
        return Err(fail("audit", "view count"));
    }
    reports
        .iter()
        .zip(views)
        .map(|(v, input)| {
            let mut ray: f64 = 0.;
            let mut px: f64 = 0.;
            let mut drift: f64 = 0.;
            let mut total = [0.; 2];
            let mut weight_sum = 0.;
            let max_weight = input
                .stroke
                .samples
                .iter()
                .map(|s| s.weight)
                .fold(0., f64::max);
            if !v.audit.optical_accepted
                || v.audit.view_id != input.view_id
                || v.original_hits.len() != input.stroke.samples.len()
                || v.candidate_hits.len() != input.stroke.samples.len()
            {
                return Err(fail("audit", "view mapping"));
            }
            for ((after, before), sample) in v
                .candidate_hits
                .iter()
                .zip(&v.original_hits)
                .zip(&input.stroke.samples)
            {
                let a = &after.selected;
                let b = &before.selected;
                if a.source_id != b.source_id {
                    return Err(fail("audit", "source mismatch"));
                }
                let native = panels
                    .iter()
                    .find(|p| p.source_id == a.source_id)
                    .ok_or_else(|| fail("audit", "unknown source"))?;
                let original = originals
                    .iter()
                    .find(|p| p.source_id == b.source_id)
                    .ok_or_else(|| fail("audit", "unknown original"))?;
                let weight = sample.weight / max_weight;
                for (k, (panel, uv)) in [(original, b.hit.native_uv), (native, a.hit.native_uv)]
                    .into_iter()
                    .enumerate()
                {
                    let optical = evaluate_light_bar(
                        panel.region.surface(),
                        uv,
                        input.stroke.camera.calibration().origin_mm,
                        &input.stroke.bar,
                    )
                    .map_err(|e| fail("audit", e))?;
                    let residual = (optical.bar_fraction - sample.desired_bar_fraction).powi(2)
                        + (optical.gap_mm / input.stroke.gap_scale_mm).powi(2);
                    total[k] += weight * residual;
                }
                weight_sum += weight;
                let original_material = native
                    .region
                    .surface()
                    .jet_ordered(b.hit.native_uv[0], b.hit.native_uv[1], 0)
                    .map_err(|e| fail("audit", e))?[0][0];
                let material_projection = input
                    .stroke
                    .camera
                    .project(original_material)
                    .map_err(|e| fail("audit", e))?
                    .pixel;
                drift = drift.max(
                    (material_projection[0] - sample.pixel[0])
                        .hypot(material_projection[1] - sample.pixel[1]),
                );
                let q = native
                    .region
                    .jet(a.hit.native_uv)
                    .map_err(|e| fail("audit", e))?[0][0];
                let r = input
                    .stroke
                    .camera
                    .ray(sample.pixel)
                    .map_err(|e| fail("audit", e))?;
                let on_ray = std::array::from_fn(|k| {
                    r.origin_mm[k] + r.direction[k] * a.hit.ray_distance_mm
                });
                ray = ray
                    .max(distance(q, on_ray))
                    .max(distance(q, a.hit.point_mm));
                let projected = input
                    .stroke
                    .camera
                    .project(q)
                    .map_err(|e| fail("audit", e))?
                    .pixel;
                px = px.max((projected[0] - sample.pixel[0]).hypot(projected[1] - sample.pixel[1]));
            }
            if !ray.is_finite()
                || !px.is_finite()
                || !drift.is_finite()
                || ray > 1e-6
                || px > 1e-6
                || drift > input.stroke.max_material_drift_px
                || (drift - v.audit.max_material_drift_px).abs() > 1e-8
            {
                return Err(fail(
                    "audit",
                    (ray, px, drift, v.audit.max_material_drift_px),
                ));
            }
            let rms = total.map(|x| (x / weight_sum).sqrt());
            if rms
                .iter()
                .zip([v.audit.screen_rms_before, v.audit.screen_rms_after])
                .any(|(actual, reported)| {
                    !actual.is_finite() || (actual - reported).abs() > 1e-8 * (1. + reported.abs())
                })
            {
                return Err(fail(
                    "audit",
                    (
                        "independent optical mismatch",
                        rms,
                        v.audit.screen_rms_before,
                        v.audit.screen_rms_after,
                    ),
                ));
            }
            Ok(ViewProof {
                view_id: v.audit.view_id.clone(),
                before: v.audit.screen_rms_before,
                after: v.audit.screen_rms_after,
                max_material_drift_px: v.audit.max_material_drift_px,
                source_hits: v
                    .original_hits
                    .iter()
                    .map(|h| h.selected.source_id.clone())
                    .collect(),
                original_uv: v
                    .original_hits
                    .iter()
                    .map(|h| h.selected.hit.native_uv)
                    .collect(),
                candidate_uv: v
                    .candidate_hits
                    .iter()
                    .map(|h| h.selected.hit.native_uv)
                    .collect(),
                independently_measured_rms_before: rms[0],
                independently_measured_rms_after: rms[1],
                independently_measured_max_ray_error_mm: ray,
                independently_measured_max_projection_error_px: px,
                independently_measured_material_drift_px: drift,
            })
        })
        .collect()
}
fn source_proofs(a: &[ProtectedCrossSourceViewAudit]) -> R<Vec<SourceViewProof>> {
    a.iter()
        .map(|a| {
            if !a.optical_accepted {
                Err(fail("audit", "source rejected"))
            } else {
                Ok(SourceViewProof {
                    source_id: a.source_id.clone(),
                    view_id: a.view_id.clone(),
                    before: a.screen_rms_before,
                    after: a.screen_rms_after,
                })
            }
        })
        .collect()
}
fn report(
    p: &Proposal,
    originals: &[NativeTrimmedPhotonPanel],
    views: &[CameraStrokeView],
    seams: &[SeamData],
    token: Token,
) -> R<Preview> {
    let seam_pair = |i: usize, rows, displacement, normal, shape, gradient| -> R<SeamProof> {
        let s = seams.get(i).ok_or_else(|| fail("audit", "seam mapping"))?;
        Ok(SeamProof {
            source_a: s.a.source_id.clone(),
            source_b: s.b.source_id.clone(),
            order: s.order,
            exact_rows: rows,
            center_displacement_mm: displacement,
            normal_gap_deg: normal,
            shape_gap_per_mm: shape,
            curvature_gradient_gap_per_mm2: gradient,
        })
    };
    let network = |v: &ProtectedThreePanelNetworkPreview| -> R<Preview> {
        Ok(Preview {
            token: token.clone(),
            candidate_panels: v.candidate_panels.iter().map(PanelData::export).collect(),
            views: measure_views(originals, &v.candidate_panels, &v.views, views)?,
            source_views: source_proofs(&v.source_view_audits)?,
            moved_seams: v
                .seam_proofs
                .iter()
                .map(|s| {
                    seam_pair(
                        s.seam_index,
                        s.exact_canonical_second_jet_rows,
                        s.center_displacement_mm,
                        s.max_normal_gap_deg,
                        s.max_shape_operator_gap,
                        None,
                    )
                })
                .collect::<R<_>>()?,
            rank: v.normal_matrix_rank,
            accepted_steps: v.accepted_steps,
        })
    };
    match p {
        Proposal::G2(p) => {
            let v = p.preview();
            Ok(Preview {
                token: token.clone(),
                candidate_panels: v.candidate_panels.iter().map(PanelData::export).collect(),
                views: measure_views(originals, &v.candidate_panels, &v.views, views)?,
                source_views: source_proofs(&v.source_view_audits)?,
                moved_seams: v
                    .shared_seam_indices
                    .iter()
                    .map(|&i| {
                        seam_pair(
                            i,
                            v.exact_canonical_second_jet_rows,
                            v.seam_center_displacement_mm,
                            v.seam_max_normal_gap_deg,
                            v.seam_max_shape_operator_gap,
                            None,
                        )
                    })
                    .collect::<R<_>>()?,
                rank: v.normal_matrix_rank,
                accepted_steps: v.accepted_steps,
            })
        }
        Proposal::G3(p) => {
            let v = p.preview();
            Ok(Preview {
                token: token.clone(),
                candidate_panels: v.candidate_panels.iter().map(PanelData::export).collect(),
                views: measure_views(originals, &v.candidate_panels, &v.views, views)?,
                source_views: source_proofs(&v.source_view_audits)?,
                moved_seams: v
                    .shared_seam_indices
                    .iter()
                    .map(|&i| {
                        seam_pair(
                            i,
                            v.exact_canonical_third_jet_rows,
                            v.seam_center_displacement_mm,
                            v.seam_max_normal_gap_deg,
                            v.seam_max_shape_operator_gap,
                            Some(v.seam_max_curvature_gradient_gap),
                        )
                    })
                    .collect::<R<_>>()?,
                rank: v.normal_matrix_rank,
                accepted_steps: v.accepted_steps,
            })
        }
        Proposal::Three(p) => network(p.preview()),
        Proposal::Oriented(p) => network(&p.preview().network),
    }
}
#[derive(Debug, Deserialize)]
#[serde(tag = "command", rename_all = "snake_case", deny_unknown_fields)]
pub enum Command {
    Open { document: Open },
    Snapshot,
    Preview { base: Revision, edit: Edit },
    Commit { token: Token },
    Discard { token: Token },
    Undo { base: Revision },
    Redo { base: Revision },
}
#[derive(Default)]
pub struct Consumer {
    session: Option<Session>,
}
impl Consumer {
    pub fn execute(&mut self, c: Command) -> R<serde_json::Value> {
        use Command::*;
        if let Open { document } = c {
            // New session only replaces old after successful native admission.
            let s = Session::open(document)?;
            let snapshot = s.snapshot()?;
            self.session = Some(s);
            return serde_json::to_value(snapshot).map_err(|e| fail("encode", e));
        }
        let s = self
            .session
            .as_mut()
            .ok_or_else(|| fail("no_session", "open first"))?;
        let result = match c {
            Snapshot => serde_json::to_value(s.snapshot()?),
            Preview { base, edit } => serde_json::to_value(s.preview(&base, edit)?),
            Commit { token } => serde_json::to_value(s.commit(&token)?),
            Discard { token } => serde_json::to_value(s.discard(&token)?),
            Undo { base } => serde_json::to_value(s.undo(&base)?),
            Redo { base } => serde_json::to_value(s.redo(&base)?),
            Open { .. } => unreachable!(),
        };
        result.map_err(|e| fail("encode", e))
    }
    pub fn execute_json(&mut self, input: &[u8]) -> R<serde_json::Value> {
        if input.len() > MAX_REQUEST_BYTES {
            return Err(fail("limit", "request bytes"));
        }
        let command: Command =
            serde_json::from_slice(input).map_err(|e| fail("invalid_json", e))?;
        self.execute(command)
    }
}
