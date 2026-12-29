//! Dedicated immutable closed original curve/trimmed neighbor sheet
//! construction through the replay-verified disposable native consumer.
use super::*;
use crate::{
    along, preview_closed_trim_ring, ClosedTrimArcInput, ClosedTrimPreviewRequest,
    ClosedTrimPreviewResult,
};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Native3dxClosedTrimCommand {
    pub source_id: String,
    pub neighbor_face_id: String,
    pub hole_ring: usize,
    pub correspondence: Vec<ClosedTrimArcInput>,
    pub frame: PlaneData,
    pub center_uv: [f64; 2],
    pub inner_scale: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct Native3dxClosedTrimCommit {
    id: u64,
    request: ClosedTrimPreviewRequest,
    result: ClosedTrimPreviewResult,
    patches: Vec<NativeCommittedPatch>,
    links: Vec<SourceSegmentLink>,
    cap: FreeTrimRegion,
}
impl Native3dxClosedTrimCommit {
    pub fn id(&self) -> u64 {
        self.id
    }
    pub fn request(&self) -> &ClosedTrimPreviewRequest {
        &self.request
    }
    pub fn result(&self) -> &ClosedTrimPreviewResult {
        &self.result
    }
    pub fn patches(&self) -> &[NativeCommittedPatch] {
        &self.patches
    }
    pub fn links(&self) -> &[SourceSegmentLink] {
        &self.links
    }
    pub fn cap(&self) -> &FreeTrimRegion {
        &self.cap
    }
}
impl Native3dxSession {
    pub(super) fn resolve_closed_trim(
        &self,
        c: &Native3dxClosedTrimCommand,
    ) -> Result<ClosedTrimPreviewRequest, SessionError> {
        let SessionSource::Boundary(b) = self.registry.source(&c.source_id)? else {
            return Err(SessionError::WrongSourceKind(c.source_id.clone()));
        };
        let Some(NeighborData::Trimmed {
            face_id,
            surface,
            rings,
            ring,
            ..
        }) = &b.neighbor
        else {
            return Err(SessionError::InvalidCommand(
                "closed trim requires registered original trimmed neighbor".into(),
            ));
        };
        if face_id != &c.neighbor_face_id || *ring != c.hole_ring || c.hole_ring == 0 {
            return Err(SessionError::InvalidCommand(
                "closed trim selected original face/ring mismatch".into(),
            ));
        }
        Ok(ClosedTrimPreviewRequest {
            schema_version: SCHEMA_VERSION,
            base_revision: self.revision_token(),
            source_id: b.source_id.clone(),
            curve: b.curve.clone(),
            neighbor_face_id: face_id.clone(),
            neighbor_surface: surface.clone(),
            neighbor_rings: rings.clone(),
            hole_ring: *ring,
            correspondence: c.correspondence.clone(),
            frame: c.frame,
            center_uv: c.center_uv,
            inner_scale: c.inner_scale,
        })
    }
}
pub(super) fn solve_closed_trim(
    req: &ClosedTrimPreviewRequest,
) -> Result<ClosedTrimPreviewResult, SessionError> {
    preview_closed_trim_ring(req).map_err(kernel_error)
}
pub(super) fn native_closed_trim(
    id: u64,
    req: &ClosedTrimPreviewRequest,
    r: &ClosedTrimPreviewResult,
) -> Result<Native3dxClosedTrimCommit, SessionError> {
    if r.schema_version != req.schema_version
        || r.base_revision != req.base_revision
        || r.source_id != req.source_id
        || r.neighbor_face_id != req.neighbor_face_id
        || r.hole_ring != req.hole_ring
        || r.continuity != Continuity::G2
        || r.cap_patch + 1 != r.patches.len()
        || r.cap_patch < req.correspondence.len()
        || r.boundary.len() != r.cap_patch
        || r.cap_links.len() != r.cap_patch
    {
        return Err(invalid_result(
            "closed trim original correspondence or patch count",
        ));
    }
    let patches = r
        .patches
        .iter()
        .enumerate()
        .map(|(i, p)| {
            Ok(NativeCommittedPatch {
                id: NativePatchId {
                    fill_id: id,
                    patch_index: i,
                },
                surface: p.surface.native().map_err(kernel_error)?,
                trim_arcs: p
                    .trim_arcs
                    .iter()
                    .map(TrimArcData::native)
                    .collect::<Result<Vec<_>, _>>()
                    .map_err(kernel_error)?,
            })
        })
        .collect::<Result<Vec<_>, SessionError>>()?;
    if patches[..r.cap_patch]
        .iter()
        .any(|p| !p.trim_arcs().is_empty())
        || patches[r.cap_patch].trim_arcs().is_empty()
    {
        return Err(invalid_result(
            "closed trim missing native cap or ring supports",
        ));
    }
    let cap = FreeTrimRegion::new(
        patches[r.cap_patch].surface().clone(),
        patches[r.cap_patch].trim_arcs().to_vec(),
        vec![],
    )
    .map_err(|e| kernel_error(Failure::kernel(e)))?;
    let neighbor = req.neighbor_surface.native().map_err(kernel_error)?;
    let original_arcs = req
        .neighbor_rings
        .get(req.hole_ring)
        .ok_or_else(|| invalid_result("original hole ring identity"))?
        .iter()
        .map(TrimArcData::native)
        .collect::<Result<Vec<_>, _>>()
        .map_err(kernel_error)?;
    for mapping in &req.correspondence {
        checked_coverage(
            r.boundary
                .iter()
                .filter(|b| {
                    b.source_arc == mapping.source_arc
                        && b.reverse == mapping.reverse
                        && b.closed_span[0] >= mapping.closed_span[0]
                        && b.closed_span[1] <= mapping.closed_span[1]
                })
                .map(|b| b.closed_span)
                .collect(),
            mapping.closed_span,
        )?;
    }
    let source = req.curve.native().map_err(kernel_error)?;
    checked_coverage(
        r.boundary.iter().map(|b| b.closed_span).collect(),
        source.axis().domain(),
    )?;
    let mut links = vec![];
    let mut ring_ids = BTreeSet::new();
    for b in &r.boundary {
        let Some(p) = patches
            .get(b.ring_patch)
            .filter(|_| b.ring_patch < r.cap_patch)
        else {
            return Err(invalid_result("closed trim boundary patch index"));
        };
        if !ring_ids.insert(b.ring_patch)
            || b.source_ring != req.hole_ring
            || b.continuity != Continuity::G2
            || !b.max_gap_mm.is_finite()
            || b.max_gap_mm > 1e-8
            || b.max_normal_angle_deg > 0.1
            || b.max_shape_operator_gap > 1e-7
            || !req.correspondence.iter().any(|c| {
                c.closed_span[0] <= b.closed_span[0]
                    && b.closed_span[1] <= c.closed_span[1]
                    && c.source_arc == b.source_arc
                    && c.reverse == b.reverse
            })
        {
            return Err(invalid_result(
                "closed trim source identity or strict original seam",
            ));
        }
        if !valid_target_span(b.closed_span, along(p.surface(), b.ring_side)) {
            return Err(invalid_result(
                "closed trim native original parameter range",
            ));
        }
        let arc = original_arcs
            .get(b.source_arc)
            .ok_or_else(|| invalid_result("original trim arc identity"))?;
        if !valid_target_span(b.source_span, arc.axis().domain()) {
            return Err(invalid_result("original trim arc interval"));
        }
        for k in 0..=32 {
            let f = k as f64 / 32.;
            let x = t(b.closed_span, f);
            let [u, v] = uv(p.surface(), b.ring_side, x);
            let jet = p
                .surface()
                .jet_ordered(u, v, 2)
                .map_err(|e| kernel_error(Failure::kernel(e)))?;
            let dst = jet[0][0];
            let src = source
                .jet_ordered(x, 0)
                .map_err(|e| kernel_error(Failure::kernel(e)))?[0];
            let uv = arc
                .jet(t(b.source_span, if b.reverse { 1. - f } else { f }))
                .map_err(|e| kernel_error(Failure::kernel(e)))?[0];
            let source_jet = neighbor
                .jet_ordered(uv[0], uv[1], 2)
                .map_err(|e| kernel_error(Failure::kernel(e)))?;
            let q = witness_x::differential::compare_ordered(
                &jet,
                &source_jet,
                if b.reverse {
                    witness_x::differential::NormalAlignment::Same
                } else {
                    witness_x::differential::NormalAlignment::Opposite
                },
                2,
            )
            .map_err(|e| kernel_error(Failure::kernel(e)))?;
            if q.position_gap_mm > 1e-8
                || q.normal_angle_deg.is_none_or(|x| x > 0.1)
                || q.shape_operator_gap.is_none_or(|x| x > 1e-7)
            {
                return Err(invalid_result(
                    "closed trim original actual retained face G2 residual",
                ));
            }
            if distance(dst, src) > 1e-8 {
                return Err(invalid_result("closed trim original source geometry"));
            }
        }
        links.push(SourceSegmentLink {
            source_id: req.source_id.clone(),
            source_span: b.closed_span,
            requested_continuity: b.continuity,
            neighbor_face_id: Some(req.neighbor_face_id.clone()),
            target: NativeLinkTarget::Grid {
                patch: p.id(),
                side: b.ring_side,
                native_span: b.closed_span,
            },
        });
    }
    let mut joined = BTreeSet::new();
    let mut cap_arcs = BTreeSet::new();
    for link in &r.cap_links {
        let Some(p) = patches
            .get(link.ring_patch)
            .filter(|_| link.ring_patch < r.cap_patch)
        else {
            return Err(invalid_result("closed trim cap link ring patch"));
        };
        let Some(c) = cap.loops()[0].get(link.cap_arc) else {
            return Err(invalid_result("closed trim cap link arc"));
        };
        if link.cap_patch != r.cap_patch
            || !joined.insert(link.ring_patch)
            || !cap_arcs.insert(link.cap_arc)
            || !valid_target_span(link.ring_span, along(p.surface(), link.ring_side))
            || !valid_target_span(link.cap_span, c.axis().domain())
        {
            return Err(invalid_result("closed trim cap native connectivity"));
        }
        for k in 0..=32 {
            let f = k as f64 / 32.;
            let [u, v] = uv(p.surface(), link.ring_side, t(link.ring_span, f));
            let dst = p
                .surface()
                .jet_ordered(u, v, 0)
                .map_err(|e| kernel_error(Failure::kernel(e)))?[0][0];
            let src = c
                .lifted_jet(
                    cap.surface(),
                    t(link.cap_span, if link.reverse { 1. - f } else { f }),
                )
                .map_err(|e| kernel_error(Failure::kernel(e)))?[0];
            if distance(dst, src) > 1e-8 {
                return Err(invalid_result("closed trim cap native geometric link"));
            }
        }
    }
    if joined.len() != r.cap_patch || cap_arcs.len() != cap.loops()[0].len() {
        return Err(invalid_result("closed trim incomplete native sheet links"));
    }
    Ok(Native3dxClosedTrimCommit {
        id,
        request: req.clone(),
        result: r.clone(),
        patches,
        links,
        cap,
    })
}
