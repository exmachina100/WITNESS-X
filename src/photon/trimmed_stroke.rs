//! PHOTON-009: native rational UV trim-aware graph visibility and
//! conservative boundary-preserving coupled camera stroke.
use super::{
    camera_stroke::{
        camera_support_hits, camera_support_hits_with_coordinate_projections, required_improvement,
        screen_rms, select_frontmost, validate_stroke_inputs, weighted_target, CameraSupportHit,
    },
    coupled::{preview_coupled_panels, CoupledEdit, CoupledOptions, CoupledPreview},
    CameraPanelHit, CameraStrokeControls, CameraStrokeError, CameraStrokeRequest, PinholeCamera,
};
use crate::{
    network::Seam,
    nurbs::Surface,
    trim::{FreeTrimRegion, TrimLocation, UvCurve},
    Error,
};
use std::collections::BTreeSet;

#[derive(Clone, Debug, PartialEq)]
pub struct NativeTrimmedPhotonPanel {
    pub source_id: String,
    pub region: FreeTrimRegion,
}
#[derive(Clone, Debug, PartialEq)]
pub struct TrimmedSupportHit {
    pub source_id: String,
    pub hit: CameraPanelHit,
    /// Conservative normalized native UV clearance square half-width.
    pub trim_guard: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct TrimmedCameraHit {
    pub selected: TrimmedSupportHit,
    /// Real nearer original support hits classified Outside the retained
    /// native region (hole or outside outer ring), not fake geometry.
    pub skipped_foreground: Vec<TrimmedSupportHit>,
}
#[derive(Clone, Debug, PartialEq)]
pub enum TrimmedStrokeError {
    InvalidPanels,
    DuplicateSourceId(String),
    UnsupportedTrim {
        source_id: String,
    },
    Camera(CameraStrokeError),
    Native(Error),
    Boundary {
        sample: usize,
        source_id: String,
        native_uv: [f64; 2],
        guard: f64,
    },
    UnresolvedTrim {
        sample: usize,
        source_id: String,
        native_uv: [f64; 2],
    },
    ProtectedTrim {
        source_id: String,
    },
    BoundaryVariable {
        source_id: String,
        pole_index: usize,
    },
    TrimChanged {
        source_id: String,
    },
    VisibilityChanged {
        sample: usize,
        before: String,
        after: String,
    },
    StaleProposal,
    ReplayMismatch,
}
impl From<CameraStrokeError> for TrimmedStrokeError {
    fn from(e: CameraStrokeError) -> Self {
        Self::Camera(e)
    }
}
impl From<Error> for TrimmedStrokeError {
    fn from(e: Error) -> Self {
        Self::Native(e)
    }
}
impl std::fmt::Display for TrimmedStrokeError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "PHOTON trimmed stroke: {self:?}")
    }
}
impl std::error::Error for TrimmedStrokeError {}
type R<T> = Result<T, TrimmedStrokeError>;
#[derive(Clone, Copy)]
struct I {
    lo: f64,
    hi: f64,
}
impl I {
    fn exact(v: f64) -> Self {
        Self { lo: v, hi: v }
    }
    fn sub(self, b: Self) -> Self {
        Self {
            lo: (self.lo - b.hi).next_down(),
            hi: (self.hi - b.lo).next_up(),
        }
    }
    fn add(self, b: Self) -> Self {
        Self {
            lo: (self.lo + b.lo).next_down(),
            hi: (self.hi + b.hi).next_up(),
        }
    }
    fn scale(self, positive: f64) -> Self {
        Self {
            lo: (self.lo * positive).next_down(),
            hi: (self.hi * positive).next_up(),
        }
    }
    fn divide(self, b: Self) -> Option<Self> {
        if !b.lo.is_finite() || b.lo <= 0. || !b.hi.is_finite() {
            return None;
        }
        let q = [
            self.lo / b.lo,
            self.lo / b.hi,
            self.hi / b.lo,
            self.hi / b.hi,
        ];
        let lo = q.iter().copied().fold(f64::INFINITY, f64::min).next_down();
        let hi = q
            .iter()
            .copied()
            .fold(f64::NEG_INFINITY, f64::max)
            .next_up();
        (lo.is_finite() && hi.is_finite()).then_some(Self { lo, hi })
    }
}
type Box2 = [I; 2];
type H = [I; 3];
fn normalized(q: f64, d: [f64; 2]) -> Option<I> {
    I::exact(q)
        .sub(I::exact(d[0]))
        .divide(I::exact(d[1]).sub(I::exact(d[0])))
}
fn controls(arc: &UvCurve, bounds: [[f64; 2]; 2]) -> Option<Vec<H>> {
    arc.poles()
        .iter()
        .zip(arc.weights())
        .map(|(p, &w)| {
            Some([
                normalized(p[0], bounds[0])?.scale(w),
                normalized(p[1], bounds[1])?.scale(w),
                I::exact(w),
            ])
        })
        .collect()
}
fn control_box(points: &[H]) -> Option<Box2> {
    let mut b = [I {
        lo: f64::INFINITY,
        hi: f64::NEG_INFINITY,
    }; 2];
    for p in points {
        for k in 0..2 {
            let uv = p[k].divide(p[2])?;
            b[k].lo = b[k].lo.min(uv.lo);
            b[k].hi = b[k].hi.max(uv.hi);
        }
    }
    Some(b)
}
fn split(mut p: Vec<H>) -> (Vec<H>, Vec<H>) {
    let n = p.len();
    let mut l = vec![p[0]];
    let mut r = vec![p[n - 1]];
    for k in 1..n {
        for i in 0..n - k {
            p[i] = std::array::from_fn(|j| p[i][j].scale(0.5).add(p[i + 1][j].scale(0.5)));
        }
        l.push(p[0]);
        r.push(p[n - k - 1]);
    }
    r.reverse();
    (l, r)
}
/// Positive rational Bezier convex hulls, recursively subdivided in
/// outward homogeneous intervals. No original trim approximation:
/// the proof only excludes all actual trim points from the normalized
/// UV guard square before original FreeTrimRegion classification.
fn trim_clear(region: &FreeTrimRegion, uv: [f64; 2], guard: f64) -> Option<bool> {
    let bounds = [
        region.surface().axes().0.domain(),
        region.surface().axes().1.domain(),
    ];
    let mut query = [I::exact(0.); 2];
    for k in 0..2 {
        let p = normalized(uv[k], bounds[k])?;
        query[k] = I {
            lo: (p.lo - guard).next_down(),
            hi: (p.hi + guard).next_up(),
        };
    }
    let mut budget = 16384_usize;
    for arc in region.loops().iter().flatten() {
        let mut stack = vec![(controls(arc, bounds)?, 0usize)];
        while let Some((p, depth)) = stack.pop() {
            budget = budget.checked_sub(1)?;
            let b = control_box(&p)?;
            if (0..2).any(|k| b[k].hi < query[k].lo || b[k].lo > query[k].hi) {
                continue;
            }
            if (0..2).all(|k| b[k].lo >= query[k].lo && b[k].hi <= query[k].hi) {
                return Some(false);
            }
            if depth >= 36 {
                return None;
            }
            let (l, r) = split(p);
            stack.push((r, depth + 1));
            stack.push((l, depth + 1));
        }
    }
    Some(true)
}
pub(super) fn validate_trimmed_panels(panels: &[NativeTrimmedPhotonPanel]) -> R<()> {
    if panels.is_empty() || panels.len() > 8 {
        return Err(TrimmedStrokeError::InvalidPanels);
    }
    let mut ids = BTreeSet::new();
    for p in panels {
        if p.source_id.is_empty() || p.source_id.len() > 128 {
            return Err(TrimmedStrokeError::InvalidPanels);
        }
        if !ids.insert(&p.source_id) {
            return Err(TrimmedStrokeError::DuplicateSourceId(p.source_id.clone()));
        }
        let rings = p.region.loops();
        if rings.len() > 9
            || rings.iter().map(Vec::len).sum::<usize>() > 64
            || rings.iter().flatten().any(|a| {
                !(1..=8).contains(&a.axis().degree())
                    || a.poles().len() != a.axis().degree() + 1
                    || a.weights().iter().any(|w| !(1e-6..=1.).contains(w))
            })
        {
            return Err(TrimmedStrokeError::UnsupportedTrim {
                source_id: p.source_id.clone(),
            });
        }
    }
    Ok(())
}
/// Ray-intersect the original native graph supports using the existing
/// chart proof, then classify in original native rational UV regions.
/// Only Inside hits can occlude. Outside hits are retained for provenance;
/// boundary/near/tangent/unresolved classification refuses even if a
/// farther valid hit exists. No omitted geometry visibility claim.
pub fn map_trimmed_camera_stroke(
    camera: &PinholeCamera,
    panels: &[NativeTrimmedPhotonPanel],
    pixels: &[[f64; 2]],
) -> R<Vec<TrimmedCameraHit>> {
    validate_trimmed_panels(panels)?;
    let surfaces = panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    let supports = camera_support_hits(camera, &surfaces, pixels)?;
    classify_trimmed_support_hits(panels, supports)
}
/// Explicit independently ordered world projection for every original
/// support. Unknown/wrong/duplicate/missing charts refuse the scene.
pub fn map_trimmed_camera_stroke_with_coordinate_projections(
    camera: &PinholeCamera,
    panels: &[NativeTrimmedPhotonPanel],
    projections: &[(&str, super::SecondaryCoordinateProjection)],
    pixels: &[[f64; 2]],
) -> R<Vec<TrimmedCameraHit>> {
    validate_trimmed_panels(panels)?;
    if panels.len() != projections.len() {
        return Err(TrimmedStrokeError::InvalidPanels);
    }
    let mut mapping = std::collections::BTreeMap::new();
    for &(id, p) in projections {
        if mapping.insert(id, p).is_some() {
            return Err(TrimmedStrokeError::InvalidPanels);
        }
    }
    let ordered = panels
        .iter()
        .map(|p| {
            mapping
                .get(p.source_id.as_str())
                .copied()
                .ok_or(TrimmedStrokeError::InvalidPanels)
        })
        .collect::<R<Vec<_>>>()?;
    let views = panels
        .iter()
        .zip(&ordered)
        .enumerate()
        .map(|(i, (p, &projection))| {
            super::light_path::projection_panel(p, projection).ok_or(TrimmedStrokeError::Camera(
                CameraStrokeError::UnsupportedPanel { panel: i },
            ))
        })
        .collect::<R<Vec<_>>>()?;
    let originals = panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    let local = views
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    let supports = camera_support_hits_with_coordinate_projections(
        camera, &originals, &local, &ordered, pixels,
    )?;
    classify_trimmed_support_hits(panels, supports)
}
fn classify_trimmed_support_hits(
    panels: &[NativeTrimmedPhotonPanel],
    supports: Vec<Vec<CameraSupportHit>>,
) -> R<Vec<TrimmedCameraHit>> {
    let mut results = Vec::new();
    for (sample, supports) in supports.into_iter().enumerate() {
        let mut inside = Vec::new();
        let mut rejected = Vec::new();
        for s in supports {
            let p = &panels[s.hit.panel];
            let uv = s.hit.native_uv;
            let unresolved = || TrimmedStrokeError::UnresolvedTrim {
                sample,
                source_id: p.source_id.clone(),
                native_uv: uv,
            };
            let guard = s.trim_guard.ok_or_else(unresolved)?;
            let clear = trim_clear(&p.region, uv, guard).ok_or_else(unresolved)?;
            if !clear {
                return Err(TrimmedStrokeError::Boundary {
                    sample,
                    source_id: p.source_id.clone(),
                    native_uv: uv,
                    guard,
                });
            }
            let original = TrimmedSupportHit {
                source_id: p.source_id.clone(),
                hit: s.hit,
                trim_guard: guard,
            };
            match p.region.classify(uv).map_err(|_| unresolved())? {
                TrimLocation::Inside => inside.push((s, original)),
                TrimLocation::Outside => rejected.push(original),
                TrimLocation::Boundary => {
                    return Err(TrimmedStrokeError::Boundary {
                        sample,
                        source_id: p.source_id.clone(),
                        native_uv: uv,
                        guard,
                    })
                }
            }
        }
        let kept = inside.iter().map(|(s, _)| *s).collect::<Vec<_>>();
        let hit = select_frontmost(sample, &kept)?;
        let mut selected = inside
            .into_iter()
            .next()
            .ok_or(CameraStrokeError::Miss { sample })?
            .1;
        selected.hit = hit;
        let skipped_foreground = rejected
            .into_iter()
            .filter(|r| r.hit.ray_distance_mm < hit.ray_distance_mm)
            .collect();
        results.push(TrimmedCameraHit {
            selected,
            skipped_foreground,
        });
    }
    Ok(results)
}
fn full_rectangle(region: &FreeTrimRegion) -> bool {
    let [ring] = region.loops() else {
        return false;
    };
    if ring.len() != 4
        || ring
            .iter()
            .any(|a| a.axis().degree() != 1 || a.poles().len() != 2)
    {
        return false;
    }
    let (u, v) = region.surface().axes();
    let [u0, u1] = u.domain();
    let [v0, v1] = v.domain();
    let corners = [[u0, v0], [u1, v0], [u1, v1], [u0, v1]];
    let mut seen = [false; 4];
    for a in ring {
        let p = a.poles();
        let Some(i) = corners.iter().position(|x| *x == p[0]) else {
            return false;
        };
        let Some(j) = corners.iter().position(|x| *x == p[1]) else {
            return false;
        };
        if seen[i] || !((i + 1) % 4 == j || (j + 1) % 4 == i) {
            return false;
        }
        seen[i] = true;
    }
    seen.into_iter().all(|b| b)
}
fn boundary_pole(surface: &Surface, k: usize) -> bool {
    let (u, v) = surface.axes();
    let nu = u.pole_count();
    let nv = v.pole_count();
    k >= surface.poles().len()
        || k.is_multiple_of(nu)
        || k % nu == nu - 1
        || k / nu == 0
        || k / nu == nv - 1
}
pub(super) fn rebuild_trimmed_panels(
    panels: &[NativeTrimmedPhotonPanel],
    surfaces: &[Surface],
) -> R<Vec<NativeTrimmedPhotonPanel>> {
    if panels.len() != surfaces.len() {
        return Err(TrimmedStrokeError::InvalidPanels);
    }
    panels
        .iter()
        .zip(surfaces)
        .map(|(p, s)| {
            let old = p.region.surface();
            let fail = || TrimmedStrokeError::TrimChanged {
                source_id: p.source_id.clone(),
            };
            if old.axes() != s.axes()
                || old.weights() != s.weights()
                || (!full_rectangle(&p.region) && old != s)
                || old
                    .poles()
                    .iter()
                    .zip(s.poles())
                    .enumerate()
                    .any(|(k, (a, b))| a[..2] != b[..2] || (boundary_pole(old, k) && a != b))
            {
                return Err(fail());
            }
            let rings = p.region.loops();
            let region = FreeTrimRegion::new(s.clone(), rings[0].clone(), rings[1..].to_vec())
                .map_err(|_| fail())?;
            if region.loops() != p.region.loops() {
                return Err(fail());
            }
            Ok(NativeTrimmedPhotonPanel {
                source_id: p.source_id.clone(),
                region,
            })
        })
        .collect()
}
#[derive(Clone, Debug, PartialEq)]
pub struct TrimmedStrokePreview {
    pub candidate_panels: Vec<NativeTrimmedPhotonPanel>,
    pub original_hits: Vec<TrimmedCameraHit>,
    pub candidate_hits: Vec<TrimmedCameraHit>,
    pub coupled: CoupledPreview,
    pub screen_rms_before: f64,
    pub screen_rms_after: f64,
    pub max_material_drift_px: f64,
}
/// First conservative trimmed inverse: nonrectangle or hole-bearing
/// supports are immutable, and all complete rectangular boundary poles
/// are fixed even at connected seams. This preserves every original
/// physical trim boundary and exact UV ring, while real interior native
/// poles can participate in the existing coupled constrained edit.
pub fn preview_trimmed_camera_stroke(
    panels: &[NativeTrimmedPhotonPanel],
    seams: &[Seam],
    req: &CameraStrokeRequest,
    controls: &[CameraStrokeControls],
    options: CoupledOptions,
) -> R<TrimmedStrokePreview> {
    validate_trimmed_panels(panels)?;
    let surfaces = panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    validate_stroke_inputs(&surfaces, req, controls)?;
    for (p, c) in panels.iter().zip(controls) {
        if !c.variables.is_empty() && !full_rectangle(&p.region) {
            return Err(TrimmedStrokeError::ProtectedTrim {
                source_id: p.source_id.clone(),
            });
        }
        for v in &c.variables {
            if boundary_pole(p.region.surface(), v.pole_index) {
                return Err(TrimmedStrokeError::BoundaryVariable {
                    source_id: p.source_id.clone(),
                    pole_index: v.pole_index,
                });
            }
        }
    }
    let pixels = req.samples.iter().map(|s| s.pixel).collect::<Vec<_>>();
    let original_hits = map_trimmed_camera_stroke(&req.camera, panels, &pixels)?;
    if original_hits
        .iter()
        .map(|h| h.selected.hit.panel)
        .collect::<BTreeSet<_>>()
        .len()
        < 2
    {
        return Err(CameraStrokeError::InvalidStroke.into());
    }
    let original = original_hits
        .iter()
        .map(|h| h.selected.hit)
        .collect::<Vec<_>>();
    let mut edits = controls
        .iter()
        .map(|c| CoupledEdit {
            variables: c.variables.clone(),
            targets: vec![],
            hardpoints: c.hardpoints.clone(),
        })
        .collect::<Vec<_>>();
    for (i, h) in original.iter().enumerate() {
        edits[h.panel]
            .targets
            .push(weighted_target(req, i, h, req.samples[i].weight)?);
    }
    let before = screen_rms(&surfaces, req, &original)?;
    let coupled = preview_coupled_panels(&surfaces, seams, &edits, options)?;
    let candidate_panels = rebuild_trimmed_panels(panels, &coupled.surfaces)?;
    let candidate_hits = map_trimmed_camera_stroke(&req.camera, &candidate_panels, &pixels)?;
    let mut max_drift = 0.0_f64;
    for (i, (a, b)) in original_hits.iter().zip(&candidate_hits).enumerate() {
        if a.selected.source_id != b.selected.source_id
            || a.skipped_foreground
                .iter()
                .map(|h| &h.source_id)
                .ne(b.skipped_foreground.iter().map(|h| &h.source_id))
        {
            return Err(TrimmedStrokeError::VisibilityChanged {
                sample: i,
                before: a.selected.source_id.clone(),
                after: b.selected.source_id.clone(),
            });
        }
        let h = a.selected.hit;
        let point = coupled.surfaces[h.panel].jet_ordered(h.native_uv[0], h.native_uv[1], 0)?[0][0];
        let uv = req.camera.project(point)?.pixel;
        let pixel = req.samples[i].pixel;
        let drift = (uv[0] - pixel[0]).hypot(uv[1] - pixel[1]);
        if !drift.is_finite() || drift > req.max_material_drift_px {
            return Err(CameraStrokeError::Drift {
                sample: i,
                gap_px: drift,
                limit_px: req.max_material_drift_px,
            }
            .into());
        }
        max_drift = max_drift.max(drift);
    }
    let hits = candidate_hits
        .iter()
        .map(|h| h.selected.hit)
        .collect::<Vec<_>>();
    let after = screen_rms(&coupled.surfaces, req, &hits)?;
    if !required_improvement(before, after, req.min_screen_rms_reduction) {
        return Err(CameraStrokeError::InsufficientImprovement {
            before,
            after,
            required_reduction: req.min_screen_rms_reduction,
        }
        .into());
    }
    Ok(TrimmedStrokePreview {
        candidate_panels,
        original_hits,
        candidate_hits,
        coupled,
        screen_rms_before: before,
        screen_rms_after: after,
        max_material_drift_px: max_drift,
    })
}
