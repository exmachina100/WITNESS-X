//! Dedicated strict typed/native and WASM preview for one closed curve
//! against a complete original trimmed hole. No generic edge coercion or
//! document/session mutation. All output references are preview-local.
use super::*;
use witness_x::boundary::{fill_closed_trim_ring_g2, ClosedTrimArc, ClosedTrimRingError};

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ClosedTrimArcInput {
    /// Increasing interval of the original native closed spatial curve.
    pub closed_span: [f64; 2],
    /// Full original pcurve, within the selected original hole ring.
    pub source_arc: usize,
    pub reverse: bool,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ClosedTrimPreviewRequest {
    pub schema_version: u32,
    pub base_revision: String,
    pub source_id: String,
    pub curve: CurveData,
    pub neighbor_face_id: String,
    pub neighbor_surface: SurfaceData,
    /// Original face outer ring followed by original holes; index zero
    /// is never the selected hole.
    pub neighbor_rings: Vec<Vec<TrimArcData>>,
    pub hole_ring: usize,
    pub correspondence: Vec<ClosedTrimArcInput>,
    pub frame: PlaneData,
    pub center_uv: [f64; 2],
    pub inner_scale: f64,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ClosedTrimSegmentEvidence {
    pub ring_patch: usize,
    pub ring_side: GridSide,
    /// Increasing closed native source interval, also the output ring U interval.
    pub closed_span: [f64; 2],
    pub source_ring: usize,
    pub source_arc: usize,
    /// Increasing interval on the original source pcurve, NOT a proxy strip.
    pub source_span: [f64; 2],
    /// Closed traversal reverses source_span if true.
    pub reverse: bool,
    pub continuity: Continuity,
    pub max_gap_mm: f64,
    pub max_normal_angle_deg: f64,
    pub max_shape_operator_gap: f64,
    pub stations: usize,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ClosedTrimCapLink {
    pub ring_patch: usize,
    pub ring_side: GridSide,
    pub ring_span: [f64; 2],
    pub cap_patch: usize,
    pub cap_arc: usize,
    pub cap_span: [f64; 2],
    pub reverse: bool,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ClosedTrimPreviewResult {
    pub schema_version: u32,
    pub base_revision: String,
    pub source_id: String,
    pub neighbor_face_id: String,
    pub hole_ring: usize,
    /// All ring patches followed by the original exact trimmed cap.
    pub patches: Vec<PatchData>,
    pub boundary: Vec<ClosedTrimSegmentEvidence>,
    pub cap_links: Vec<ClosedTrimCapLink>,
    pub cap_patch: usize,
    pub continuity: Continuity,
    pub max_projected_gap_mm: f64,
    pub max_original_curve_gap_mm: f64,
    pub max_spoke_jet_coefficient_gap: f64,
    pub max_spoke_gap_mm: f64,
    pub max_spoke_normal_angle_deg: f64,
    pub max_spoke_shape_operator_gap: f64,
    pub max_cap_gap_mm: f64,
    pub max_cap_normal_angle_deg: f64,
    pub max_cap_shape_operator_gap: f64,
    /// Per-spoke and per-cap-link stations, including both endpoints.
    pub internal_stations_per_join: usize,
}
impl ClosedTrimPreviewResult {
    /// Only a stale-token check. Source identities and permission remain the
    /// app owner's responsibility; this endpoint supplies no commit path.
    pub fn require_revision(&self, current: &str) -> Result<(), Failure> {
        if self.base_revision == current {
            Ok(())
        } else {
            Err(Failure::new(
                FailureCode::StaleRevision,
                "preview revision differs from current document",
            ))
        }
    }
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "status", rename_all = "snake_case", deny_unknown_fields)]
pub enum ClosedTrimPreviewResponse {
    Success {
        result: Box<ClosedTrimPreviewResult>,
    },
    Refused {
        error: Failure,
    },
}

fn kernel_error(req: &ClosedTrimPreviewRequest, e: ClosedTrimRingError) -> Failure {
    let mut f = match e {
        ClosedTrimRingError::Unsupported(reason) => Failure::unsupported(reason),
        ClosedTrimRingError::Correspondence { patch, gap_mm } if gap_mm.is_finite() => {
            let mut f = Failure::tolerance(&req.source_id, gap_mm, 1e-8, "mm");
            f.message =
                format!("closed/native original trim correspondence mismatch at patch {patch}");
            f
        }
        ClosedTrimRingError::Residual {
            patch,
            kind,
            gap_mm,
            normal_angle_deg,
            shape_operator_gap,
        } => {
            let source = if kind == "original trim" {
                &req.neighbor_face_id
            } else {
                &req.source_id
            };
            let residuals = [
                (gap_mm, 1e-8, "mm"),
                (normal_angle_deg, 0.1, "degree"),
                (shape_operator_gap, 1e-7, "1/mm"),
            ];
            if let Some((observed, target, unit)) = residuals
                .into_iter()
                .find(|(x, t, _)| x.is_finite() && x > t)
            {
                let mut f = Failure::tolerance(source, observed, target, unit);
                f.message = format!("{kind} residual exceeds the hard gate at patch {patch}");
                f
            } else {
                Failure::kernel(e)
            }
        }
        _ => Failure::kernel(e),
    };
    if f.source_id.is_none() {
        f.source_id = Some(req.source_id.clone());
    }
    f
}

/// Preview-only typed entrypoint; identical native operation behind the JSON
/// transport. No lower-order result, approximation, remapped source IDs or
/// partial patch result on refusal.
pub fn preview_closed_trim_ring(
    req: &ClosedTrimPreviewRequest,
) -> Result<ClosedTrimPreviewResult, Failure> {
    let id_ok = |s: &str| !s.is_empty() && s.len() <= 256;
    let vectors_ok =
        |a: &AxisData, n: usize, w: usize| a.knots.len() <= 270 && n <= 256 && w <= 256;
    if req.schema_version != SCHEMA_VERSION
        || !id_ok(&req.base_revision)
        || !id_ok(&req.source_id)
        || !id_ok(&req.neighbor_face_id)
        || req.source_id == req.neighbor_face_id
        || !vectors_ok(
            &req.curve.axis,
            req.curve.poles_mm.len(),
            req.curve.weights.len(),
        )
        || req.neighbor_surface.u.knots.len() > 270
        || req.neighbor_surface.v.knots.len() > 270
        || req.neighbor_surface.poles_mm.len() > 256
        || req.neighbor_surface.weights.len() > 256
        || req.neighbor_rings.is_empty()
        || req.neighbor_rings.len() > 17
        || req.hole_ring == 0
        || req.hole_ring >= req.neighbor_rings.len()
        || req
            .neighbor_rings
            .iter()
            .any(|r| r.is_empty() || r.len() > 64)
        || req.neighbor_rings.iter().map(Vec::len).sum::<usize>() > 256
        || req.correspondence.is_empty()
        || req.correspondence.len() > 64
        || req
            .neighbor_rings
            .iter()
            .flatten()
            .any(|a| !vectors_ok(&a.axis, a.poles_uv.len(), a.weights.len()))
        || !req.inner_scale.is_finite()
        || !(0. ..1.).contains(&req.inner_scale)
        || req.inner_scale == 0.
        || req.center_uv.iter().any(|x| !x.is_finite())
    {
        return Err(Failure::invalid("closed trim schema, identity, revision, geometry budget, hole or scale outside admitted bounds"));
    }
    let curve = req.curve.native()?;
    let surface = req.neighbor_surface.native()?;
    let mut rings = req
        .neighbor_rings
        .iter()
        .map(|r| {
            r.iter()
                .map(TrimArcData::native)
                .collect::<Result<Vec<_>, _>>()
        })
        .collect::<Result<Vec<_>, _>>()?;
    let outer = rings.remove(0);
    let neighbor = FreeTrimRegion::new(surface, outer, rings)
        .map_err(|e| Failure::invalid(format!("original trimmed neighbor: {e:?}")))?;
    let maps: Vec<_> = req
        .correspondence
        .iter()
        .map(|m| ClosedTrimArc {
            closed_span: m.closed_span,
            source_arc: m.source_arc,
            reverse: m.reverse,
        })
        .collect();
    let solved = fill_closed_trim_ring_g2(
        &curve,
        &neighbor,
        req.hole_ring,
        &maps,
        req.frame.into(),
        req.center_uv,
        req.inner_scale,
    )
    .map_err(|e| kernel_error(req, e))?;
    let cap_patch = solved.closure.ring.len();
    let cap = &solved.closure.center;
    let a = req.frame.u_direction;
    let b = req.frame.v_direction;
    let normal = [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ];
    let cert = certify_rational_surface_normal(cap.surface(), normal).map_err(Failure::kernel)?;
    let mut patches: Vec<_> = solved
        .closure
        .ring
        .iter()
        .map(|r| native_patch(&r.patch))
        .collect();
    patches.push(PatchData {
        surface: SurfaceData::from_native(cap.surface()),
        trim_arcs: cap
            .domain()
            .curves()
            .iter()
            .map(TrimArcData::from_native)
            .collect(),
        projected_normal_lower_bound: cert.lower_bound,
    });
    let mut boundary = Vec::new();
    let mut cap_links = Vec::new();
    let mut max_cap_gap_mm = 0.0_f64;
    let stations = solved
        .boundary
        .first()
        .ok_or(Failure::kernel("empty native closed trim"))?
        .stations;
    if stations < 2 || solved.boundary.len() != cap_patch {
        return Err(Failure::kernel("incomplete native closed trim reports"));
    }
    for (i, (r, e)) in solved.closure.ring.iter().zip(&solved.boundary).enumerate() {
        let arc = cap
            .domain()
            .curves()
            .get(r.center_trim_arc)
            .ok_or(Failure::kernel("missing native cap trim"))?;
        let cap_span = arc.axis().domain();
        if r.source_range != e.closed_span || e.stations != stations || cap_span != r.source_range {
            return Err(Failure::kernel("native closed trim mapping inconsistency"));
        }
        boundary.push(ClosedTrimSegmentEvidence {
            ring_patch: i,
            ring_side: GridSide::VMin,
            closed_span: e.closed_span,
            source_ring: req.hole_ring,
            source_arc: e.source_arc,
            source_span: e.source_span,
            reverse: e.reverse,
            continuity: Continuity::G2,
            max_gap_mm: e.max_gap_mm,
            max_normal_angle_deg: e.max_normal_angle_deg,
            max_shape_operator_gap: e.max_shape_operator_gap,
            stations: e.stations,
        });
        cap_links.push(ClosedTrimCapLink {
            ring_patch: i,
            ring_side: GridSide::VMax,
            ring_span: r.source_range,
            cap_patch,
            cap_arc: r.center_trim_arc,
            cap_span,
            reverse: r.center_trim_reversed,
        });
        // Kernel already independently verifies position/normal/curvature on
        // the actual cap. Measure its specific gap (not the aggregate of
        // cap + spokes) for this transport, using the actual native mapping.
        for k in 0..stations {
            let f = k as f64 / (stations - 1) as f64;
            let t = interp(r.source_range, f);
            let ct = interp(cap_span, if r.center_trim_reversed { 1. - f } else { f });
            let uv = arc.jet(ct).map_err(Failure::kernel)?[0];
            let x = r
                .patch
                .surface
                .jet_ordered(t, 1., 0)
                .map_err(Failure::kernel)?[0][0];
            let y = cap
                .surface()
                .jet_ordered(uv[0], uv[1], 0)
                .map_err(Failure::kernel)?[0][0];
            let gap = (x[0] - y[0]).hypot(x[1] - y[1]).hypot(x[2] - y[2]);
            if !gap.is_finite() {
                return Err(Failure::kernel("nonfinite cap gap"));
            }
            if gap > 1e-8 {
                return Err(Failure::tolerance(&req.source_id, gap, 1e-8, "mm"));
            }
            max_cap_gap_mm = max_cap_gap_mm.max(gap);
        }
    }
    Ok(ClosedTrimPreviewResult {
        schema_version: SCHEMA_VERSION,
        base_revision: req.base_revision.clone(),
        source_id: req.source_id.clone(),
        neighbor_face_id: req.neighbor_face_id.clone(),
        hole_ring: req.hole_ring,
        patches,
        boundary,
        cap_links,
        cap_patch,
        continuity: Continuity::G2,
        max_projected_gap_mm: solved.max_projected_gap_mm,
        max_original_curve_gap_mm: solved.max_original_curve_gap_mm,
        max_spoke_jet_coefficient_gap: solved.max_spoke_jet_coefficient_gap,
        max_spoke_gap_mm: solved.max_spoke_gap_mm,
        max_spoke_normal_angle_deg: solved.max_spoke_normal_angle_deg,
        max_spoke_shape_operator_gap: solved.max_spoke_shape_operator_gap,
        max_cap_gap_mm,
        max_cap_normal_angle_deg: solved.closure.max_center_normal_angle_deg,
        max_cap_shape_operator_gap: solved.closure.max_center_shape_operator_gap,
        internal_stations_per_join: stations,
    })
}

pub fn preview_closed_trim_ring_json(input: &str) -> String {
    let r = if input.len() > MAX_JSON_BYTES {
        Err(Failure::invalid("JSON preview request too large"))
    } else {
        serde_json::from_str::<ClosedTrimPreviewRequest>(input)
            .map_err(|e| Failure::invalid(format!("JSON schema: {e}")))
            .and_then(|r| preview_closed_trim_ring(&r))
    };
    let response = match r {
        Ok(result) => ClosedTrimPreviewResponse::Success {
            result: Box::new(result),
        },
        Err(error) => ClosedTrimPreviewResponse::Refused { error },
    };
    serde_json::to_string(&response).unwrap_or_else(|_|String::from(r#"{"status":"refused","error":{"code":"kernel_refusal","message":"response serialization failed","source_id":null,"observed":null,"target":null,"unit":null}}"#))
}
#[cfg(target_arch = "wasm32")]
#[wasm_bindgen::prelude::wasm_bindgen(js_name=previewClosedTrimRingJson)]
pub fn preview_closed_trim_ring_wasm(input: &str) -> String {
    preview_closed_trim_ring_json(input)
}
