//! Dedicated pure native/WASM multi-loop Coons graph preview. The result is
//! an actual FreeTrimRegion, not a flat proxy or a one-loop FillResult.
use super::*;
use witness_x::boundary::{fill_spatial_holes, SpatialHolesError};
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SpatialHoleCurveInput {
    pub source_id: String,
    pub curve: CurveData,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SpatialHoleLoopInput {
    pub loop_id: String,
    pub curves: Vec<SpatialHoleCurveInput>,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SpatialHolesPreviewRequest {
    pub schema_version: u32,
    pub base_revision: String,
    /// Exact original outer edges bottom/top/left/right in increasing native U/V.
    pub outer: [SpatialHoleCurveInput; 4],
    pub holes: Vec<SpatialHoleLoopInput>,
    pub frame: PlaneData,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SpatialHoleProjectionData {
    pub frame: PlaneData,
    pub projected_bounds: [[f64; 2]; 2],
    pub native_bounds: [[f64; 2]; 2],
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SpatialHoleSourceMap {
    pub source_id: String,
    /// None identifies the four original outer edges.
    pub loop_id: Option<String>,
    pub source_curve: usize,
    pub source_span: [f64; 2],
    pub reverse: bool,
    pub ring: usize,
    pub arc: usize,
    pub native_span: [f64; 2],
    pub lift_gap_bound_mm: f64,
    pub max_sample_gap_mm: f64,
    pub denominator_lower_bound: f64,
    pub floating_margin_mm: f64,
    pub stations: usize,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SpatialHolesPreviewResult {
    pub schema_version: u32,
    pub base_revision: String,
    pub surface: SurfaceData,
    /// Actual FreeTrimRegion: outer ring then disjoint original holes.
    pub rings: Vec<Vec<TrimArcData>>,
    pub projection: SpatialHoleProjectionData,
    pub source_maps: Vec<SpatialHoleSourceMap>,
    pub projected_normal_lower_bound: f64,
    pub max_support_projection_gap_mm: f64,
    pub max_lift_gap_bound_mm: f64,
    pub max_sample_gap_mm: f64,
}
impl SpatialHolesPreviewResult {
    /// Pure stale-token check. No document/session commit path is provided.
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
pub enum SpatialHolesPreviewResponse {
    Success {
        result: Box<SpatialHolesPreviewResult>,
    },
    Refused {
        error: Failure,
    },
}
fn source(
    req: &SpatialHolesPreviewRequest,
    ring: usize,
    index: usize,
) -> Option<(&SpatialHoleCurveInput, Option<&str>)> {
    if ring == 0 {
        req.outer.get(index).map(|c| (c, None))
    } else {
        req.holes
            .get(ring - 1)
            .and_then(|h| h.curves.get(index).map(|c| (c, Some(h.loop_id.as_str()))))
    }
}
fn kernel_error(req: &SpatialHolesPreviewRequest, e: SpatialHolesError) -> Failure {
    match e {
        SpatialHolesError::Unsupported(reason) => Failure::unsupported(reason),
        SpatialHolesError::BoundaryMismatch {
            ring,
            source_curve,
            source_span,
            lift_gap_bound_mm,
            max_sample_gap_mm,
            target_mm,
        } => {
            let exceeds = [lift_gap_bound_mm, max_sample_gap_mm]
                .into_iter()
                .filter(|x| x.is_finite() && *x > target_mm)
                .reduce(f64::max);
            let mut f=Failure::new(if exceeds.is_some(){FailureCode::ToleranceExceeded}else{FailureCode::KernelRefusal},format!("original source curve lift proof rejected ring {ring}, span {source_span:?}; bound {lift_gap_bound_mm:e}, independent sample {max_sample_gap_mm:e} mm"));
            f.source_id = source(req, ring, source_curve).map(|(c, _)| c.source_id.clone());
            f.observed =
                exceeds.or_else(|| max_sample_gap_mm.is_finite().then_some(max_sample_gap_mm));
            f.target = if exceeds.is_some() {
                Some(target_mm)
            } else {
                lift_gap_bound_mm.is_finite().then_some(lift_gap_bound_mm)
            };
            f.unit = Some("mm".into());
            f
        }
        SpatialHolesError::Projection { pole, gap_mm } => {
            let mut f = Failure::new(
                if gap_mm.is_finite() {
                    FailureCode::ToleranceExceeded
                } else {
                    FailureCode::KernelRefusal
                },
                format!("outer Coons support projection is not affine at pole {pole}"),
            );
            f.observed = gap_mm.is_finite().then_some(gap_mm);
            f.target = Some(1e-10);
            f.unit = Some("mm".into());
            f
        }
        SpatialHolesError::InvalidTopology { cause } => Failure::new(
            FailureCode::KernelRefusal,
            format!("original native trim topology refused: {cause:?}"),
        ),
        _ => Failure::kernel(e),
    }
}
/// Pure preview: no planar approximation, partial result or generic FillRequest coercion.
pub fn preview_spatial_holes(
    req: &SpatialHolesPreviewRequest,
) -> Result<SpatialHolesPreviewResult, Failure> {
    let id_ok = |s: &str| !s.is_empty() && s.len() <= 256;
    if req.schema_version != SCHEMA_VERSION
        || !id_ok(&req.base_revision)
        || req.holes.is_empty()
        || req.holes.len() > 16
        || req
            .holes
            .iter()
            .any(|h| h.curves.is_empty() || h.curves.len() > 64)
        || req.holes.iter().map(|h| h.curves.len()).sum::<usize>() > 64
        || req
            .frame
            .origin_mm
            .iter()
            .chain(&req.frame.u_direction)
            .chain(&req.frame.v_direction)
            .any(|x| !x.is_finite())
    {
        return Err(Failure::invalid(
            "spatial holes schema, revision, frame or source budget outside admitted bounds",
        ));
    }
    let mut ids = BTreeSet::new();
    for h in &req.holes {
        if !id_ok(&h.loop_id) || !ids.insert(h.loop_id.as_str()) {
            return Err(Failure::invalid(
                "missing or duplicate original hole loop identity",
            ));
        }
    }
    for c in req
        .outer
        .iter()
        .chain(req.holes.iter().flat_map(|h| &h.curves))
    {
        if !id_ok(&c.source_id)
            || !ids.insert(c.source_id.as_str())
            || c.curve.axis.knots.len() > 270
            || c.curve.poles_mm.len() > 256
            || c.curve.weights.len() > 256
        {
            return Err(Failure::invalid(
                "missing or duplicate curve identity, or native curve budget exceeded",
            ));
        }
    }
    let outer = req
        .outer
        .iter()
        .map(|c| c.curve.native())
        .collect::<Result<Vec<_>, _>>()?;
    let holes = req
        .holes
        .iter()
        .map(|h| {
            h.curves
                .iter()
                .map(|c| c.curve.native())
                .collect::<Result<Vec<_>, _>>()
        })
        .collect::<Result<Vec<_>, _>>()?;
    let solved = fill_spatial_holes(
        [&outer[0], &outer[1], &outer[2], &outer[3]],
        &holes,
        req.frame.into(),
    )
    .map_err(|e| kernel_error(req, e))?;
    let rings = solved
        .region
        .loops()
        .iter()
        .map(|r| r.iter().map(TrimArcData::from_native).collect())
        .collect::<Vec<Vec<_>>>();
    if rings.len() != req.holes.len() + 1
        || rings.iter().map(Vec::len).sum::<usize>() != solved.source_arcs.len()
    {
        return Err(Failure::kernel("incomplete native multi-loop result"));
    }
    let mut maps = Vec::new();
    for a in &solved.source_arcs {
        let (original, loop_id) = source(req, a.ring, a.source_curve)
            .ok_or(Failure::kernel("missing original source identity mapping"))?;
        let pc = solved
            .region
            .loops()
            .get(a.ring)
            .and_then(|r| r.get(a.arc))
            .ok_or(Failure::kernel("missing actual native trim arc"))?;
        let span = pc.axis().domain();
        if span != a.source_span {
            return Err(Failure::kernel("native original span mismatch"));
        }
        maps.push(SpatialHoleSourceMap {
            source_id: original.source_id.clone(),
            loop_id: loop_id.map(str::to_owned),
            source_curve: a.source_curve,
            source_span: a.source_span,
            reverse: a.reverse,
            ring: a.ring,
            arc: a.arc,
            native_span: span,
            lift_gap_bound_mm: a.lift_gap_bound_mm,
            max_sample_gap_mm: a.max_sample_gap_mm,
            denominator_lower_bound: a.denominator_lower_bound,
            floating_margin_mm: a.floating_margin_mm,
            stations: a.stations,
        });
    }
    Ok(SpatialHolesPreviewResult {
        schema_version: SCHEMA_VERSION,
        base_revision: req.base_revision.clone(),
        surface: SurfaceData::from_native(solved.region.surface()),
        rings,
        projection: SpatialHoleProjectionData {
            frame: req.frame,
            projected_bounds: solved.projection.projected_bounds,
            native_bounds: solved.projection.native_bounds,
        },
        source_maps: maps,
        projected_normal_lower_bound: solved.projected_normal_lower_bound,
        max_support_projection_gap_mm: solved.max_support_projection_gap_mm,
        max_lift_gap_bound_mm: solved.max_lift_gap_bound_mm,
        max_sample_gap_mm: solved.max_sample_gap_mm,
    })
}
pub fn preview_spatial_holes_json(input: &str) -> String {
    let r = if input.len() > MAX_JSON_BYTES {
        Err(Failure::invalid("JSON preview request too large"))
    } else {
        serde_json::from_str::<SpatialHolesPreviewRequest>(input)
            .map_err(|e| Failure::invalid(format!("JSON schema: {e}")))
            .and_then(|r| preview_spatial_holes(&r))
    };
    let response = match r {
        Ok(result) => SpatialHolesPreviewResponse::Success {
            result: Box::new(result),
        },
        Err(error) => SpatialHolesPreviewResponse::Refused { error },
    };
    serde_json::to_string(&response).unwrap_or_else(|_|String::from(r#"{"status":"refused","error":{"code":"kernel_refusal","message":"response serialization failed","source_id":null,"observed":null,"target":null,"unit":null}}"#))
}
#[cfg(target_arch = "wasm32")]
#[wasm_bindgen::prelude::wasm_bindgen(js_name=previewSpatialHolesJson)]
pub fn preview_spatial_holes_wasm(input: &str) -> String {
    preview_spatial_holes_json(input)
}
