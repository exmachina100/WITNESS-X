//! Dedicated preview-only native/WASM ranked quad alternatives.
//! No mutation, no generic fill success, no implicit continuity downgrade.
use super::*;
use witness_x::boundary::{
    rank_quad_layouts, QuadAlternativeError, QuadAlternativeOptions, QuadEdgeSegment,
    VerifiedQuadAlternative,
};
const MAX_RESPONSE_CONTROL_POINTS: usize = 100_000;

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RankedQuadBoundaryInput {
    pub source_id: String,
    pub curve: CurveData,
    #[serde(default)]
    pub continuity: Continuity,
}
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct RankedQuadPreviewOptions {
    pub normal_direction: Point,
    pub distance_tolerance_mm: f64,
    pub max_patches: usize,
    pub min_sampled_normalized_jacobian: f64,
    pub shared_continuity: Continuity,
}
impl Default for RankedQuadPreviewOptions {
    fn default() -> Self {
        let o = QuadAlternativeOptions::default();
        Self {
            normal_direction: [0., 0., 1.],
            distance_tolerance_mm: o.distance_tolerance_mm,
            max_patches: o.max_patches,
            min_sampled_normalized_jacobian: o.min_sampled_normalized_jacobian,
            shared_continuity: Continuity::G0,
        }
    }
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RankedQuadPreviewRequest {
    pub schema_version: u32,
    pub base_revision: String,
    pub boundaries: Vec<RankedQuadBoundaryInput>,
    #[serde(default)]
    pub options: RankedQuadPreviewOptions,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RankedQuadRegionEvidence {
    /// Indices of original boundary starts, not invented persistent vertex IDs.
    pub vertices: Vec<usize>,
    pub vertex_source_ids: Vec<String>,
    pub first_patch: usize,
    pub patch_count: usize,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RankedQuadSourceEvidence {
    pub source_id: String,
    pub source_curve_index: usize,
    pub requested_continuity: Continuity,
    pub achieved_continuity: Continuity,
    pub segments: Vec<BoundarySegment>,
    pub max_sampled_gap_mm: f64,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RankedQuadDiagonalEvidence {
    /// Canonical original boundary-start indices, increasing.
    pub vertices: [usize; 2],
    pub vertex_source_ids: [String; 2],
    pub sides: [Vec<BoundarySegment>; 2],
    pub achieved_continuity: Continuity,
    pub max_sampled_gap_mm: f64,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RankedQuadSpokeEvidence {
    /// Complete native patch sides, both parameterized midpoint-to-center.
    pub sides: [OutputLocation; 2],
    pub achieved_continuity: Continuity,
    pub max_sampled_gap_mm: f64,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RankedQuadCandidate {
    /// Zero-based rank, valid only within this preview result.
    pub rank: usize,
    pub patches: Vec<PatchData>,
    pub regions: Vec<RankedQuadRegionEvidence>,
    pub boundaries: Vec<RankedQuadSourceEvidence>,
    pub diagonals: Vec<RankedQuadDiagonalEvidence>,
    pub spokes: Vec<RankedQuadSpokeEvidence>,
    pub max_sampled_gap_mm: f64,
    pub min_sampled_normalized_jacobian: f64,
    pub min_native_projected_normal_bound: f64,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RankedQuadPreviewResult {
    pub schema_version: u32,
    pub base_revision: String,
    pub original_source_ids: Vec<String>,
    pub options: RankedQuadPreviewOptions,
    pub ranked: Vec<RankedQuadCandidate>,
    pub attempted_layouts: usize,
    pub refused_layouts: usize,
    pub construction_failures: usize,
    pub warnings: Vec<String>,
}
impl RankedQuadPreviewResult {
    /// Stale-token check only; caller must independently resolve persistent
    /// identities and permissions. This endpoint provides no commit path.
    pub fn require_revision(&self, current: &str) -> Result<(), Failure> {
        if self.base_revision == current {
            Ok(())
        } else {
            Err(Failure::new(
                FailureCode::StaleRevision,
                "ranked quad preview revision differs from current document",
            ))
        }
    }
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "status", rename_all = "snake_case")]
pub enum RankedQuadPreviewResponse {
    Ranked {
        result: Box<RankedQuadPreviewResult>,
    },
    Refused {
        error: Failure,
    },
}
fn side(e: Edge) -> GridSide {
    match e {
        Edge::UMin => GridSide::UMin,
        Edge::UMax => GridSide::UMax,
        Edge::VMin => GridSide::VMin,
        Edge::VMax => GridSide::VMax,
    }
}
fn segment(s: &QuadEdgeSegment, p: &[BoundaryPatch]) -> Result<BoundarySegment, Failure> {
    let patch = p
        .get(s.patch)
        .ok_or_else(|| Failure::kernel("ranked quad patch reference"))?;
    let grid_side = side(s.side);
    let dom = along(&patch.surface, grid_side);
    if !s.source_span.iter().all(|x| x.is_finite())
        || s.source_span[0] >= s.source_span[1]
        || s.patch_span[0] == s.patch_span[1]
        || s.patch_span
            .iter()
            .any(|x| !x.is_finite() || *x < dom[0] || *x > dom[1])
    {
        return Err(Failure::kernel("ranked quad native segment interval"));
    }
    Ok(BoundarySegment {
        source_span: s.source_span,
        output: OutputLocation::Grid {
            patch: s.patch,
            side: grid_side,
            native_span: s.patch_span,
        },
    })
}
fn segments(
    s: &[QuadEdgeSegment],
    p: &[BoundaryPatch],
    domain: [f64; 2],
) -> Result<Vec<BoundarySegment>, Failure> {
    let mut end = domain[0];
    let mut out = vec![];
    for s in s {
        if s.source_span[0] != end {
            return Err(Failure::kernel("ranked quad source interval coverage"));
        }
        let m = segment(s, p)?;
        end = m.source_span[1];
        out.push(m);
    }
    if out.is_empty() || end != domain[1] {
        return Err(Failure::kernel("ranked quad incomplete source interval"));
    }
    Ok(out)
}
fn gap(x: f64, target: f64) -> Result<f64, Failure> {
    if x.is_finite() && x >= 0. && x <= target {
        Ok(x)
    } else {
        Err(Failure::kernel(
            "ranked quad gap outside native constraints",
        ))
    }
}
fn candidate(
    c: VerifiedQuadAlternative,
    rank: usize,
    req: &RankedQuadPreviewRequest,
    curves: &[IsoCurve],
) -> Result<RankedQuadCandidate, Failure> {
    let o = req.options;
    if c.patches.is_empty()
        || c.patches.len() > o.max_patches
        || !c.min_sampled_normalized_jacobian.is_finite()
        || c.min_sampled_normalized_jacobian < o.min_sampled_normalized_jacobian
        || c.min_sampled_normalized_jacobian <= 0.
        || !c.min_native_projected_normal_bound.is_finite()
        || c.min_native_projected_normal_bound <= 0.
    {
        return Err(Failure::kernel(
            "ranked quad candidate quality outside constraints",
        ));
    }
    gap(c.max_sampled_gap_mm, o.distance_tolerance_mm)?;
    let source_id = |i: usize| {
        req.boundaries
            .get(i)
            .map(|b| b.source_id.clone())
            .ok_or_else(|| Failure::kernel("ranked quad original source index"))
    };
    let mut used = BTreeSet::new();
    let mut regions = vec![];
    for r in &c.regions {
        let end = r
            .first_patch
            .checked_add(r.patch_count)
            .ok_or_else(|| Failure::kernel("ranked quad region patch range"))?;
        if end > c.patches.len()
            || r.patch_count == 0
            || !(3..=16).contains(&r.vertices.len())
            || (r.first_patch..end).any(|i| !used.insert(i))
        {
            return Err(Failure::kernel("ranked quad region mapping"));
        }
        regions.push(RankedQuadRegionEvidence {
            vertices: r.vertices.clone(),
            vertex_source_ids: r
                .vertices
                .iter()
                .map(|i| source_id(*i))
                .collect::<Result<_, _>>()?,
            first_patch: r.first_patch,
            patch_count: r.patch_count,
        });
    }
    if used.len() != c.patches.len() {
        return Err(Failure::kernel("ranked quad unreferenced patch"));
    }
    let mut seen = BTreeSet::new();
    let mut boundaries = vec![];
    for s in &c.sources {
        if !seen.insert(s.original_curve) {
            return Err(Failure::kernel("ranked quad duplicate source mapping"));
        }
        let source = curves
            .get(s.original_curve)
            .ok_or_else(|| Failure::kernel("ranked quad original source index"))?;
        boundaries.push(RankedQuadSourceEvidence {
            source_id: source_id(s.original_curve)?,
            source_curve_index: s.original_curve,
            requested_continuity: Continuity::G0,
            achieved_continuity: Continuity::G0,
            segments: segments(&s.segments, &c.patches, source.axis().domain())?,
            max_sampled_gap_mm: gap(s.max_sampled_gap_mm, o.distance_tolerance_mm)?,
        });
    }
    if boundaries.len() != curves.len() {
        return Err(Failure::kernel("ranked quad missing original source"));
    }
    boundaries.sort_by_key(|b| b.source_curve_index);
    let mut diagonals = vec![];
    for d in &c.diagonals {
        if d.vertices[0] >= d.vertices[1] {
            return Err(Failure::kernel("ranked quad diagonal orientation"));
        }
        diagonals.push(RankedQuadDiagonalEvidence {
            vertices: d.vertices,
            vertex_source_ids: [source_id(d.vertices[0])?, source_id(d.vertices[1])?],
            sides: [
                segments(&d.sides[0], &c.patches, [0., 1.])?,
                segments(&d.sides[1], &c.patches, [0., 1.])?,
            ],
            achieved_continuity: Continuity::G0,
            max_sampled_gap_mm: gap(d.max_sampled_gap_mm, o.distance_tolerance_mm)?,
        });
    }
    let mut spokes = vec![];
    for s in &c.spokes {
        let output = |i: usize| -> Result<OutputLocation, Failure> {
            let patch = c
                .patches
                .get(s.patches[i])
                .ok_or_else(|| Failure::kernel("ranked quad spoke patch reference"))?;
            let side = side(s.sides[i]);
            Ok(OutputLocation::Grid {
                patch: s.patches[i],
                side,
                native_span: along(&patch.surface, side),
            })
        };
        spokes.push(RankedQuadSpokeEvidence {
            sides: [output(0)?, output(1)?],
            achieved_continuity: Continuity::G0,
            max_sampled_gap_mm: gap(s.max_sampled_gap_mm, o.distance_tolerance_mm)?,
        });
    }
    if c.patches.iter().any(|p| {
        !p.projected_normal_lower_bound.is_finite() || p.projected_normal_lower_bound <= 0.
    }) {
        return Err(Failure::kernel("ranked quad native projected normal bound"));
    }
    Ok(RankedQuadCandidate {
        rank,
        patches: c.patches.iter().map(native_patch).collect(),
        regions,
        boundaries,
        diagonals,
        spokes,
        max_sampled_gap_mm: c.max_sampled_gap_mm,
        min_sampled_normalized_jacobian: c.min_sampled_normalized_jacobian,
        min_native_projected_normal_bound: c.min_native_projected_normal_bound,
    })
}
fn native_failure(error: QuadAlternativeError, o: RankedQuadPreviewOptions) -> Failure {
    match error{
        QuadAlternativeError::InvalidOptions=>Failure::invalid("ranked quad constraints outside admitted limits"),
        QuadAlternativeError::UnsupportedContinuity{requested_order}=>Failure::unsupported(format!("ranked quad layout G{requested_order} not admitted; no downgrade")),
        QuadAlternativeError::SourceComplexity{total_poles}=>Failure::invalid(format!("ranked quad source complexity: {total_poles} control poles; degree at most 6 and 256 total poles required")),
        QuadAlternativeError::NoFeasibleLayout{attempted}=>Failure::new(FailureCode::KernelRefusal,
            format!("No feasible ranked quad candidate among {attempted} constructed layouts for max {} patches, min sampled normalized Jacobian {}, and distance {} mm.",o.max_patches,o.min_sampled_normalized_jacobian,o.distance_tolerance_mm)),
        e=>Failure::kernel(e),
    }
}
/// Actual native ranked alternatives, never a document edit or a strict
/// FillResult. Inputs remain immutable; all output references are local.
pub fn preview_ranked_quads(
    req: &RankedQuadPreviewRequest,
) -> Result<RankedQuadPreviewResult, Failure> {
    let o = req.options;
    if req.schema_version != SCHEMA_VERSION
        || req.base_revision.is_empty()
        || req.base_revision.len() > 256
        || !(3..=16).contains(&req.boundaries.len())
        || !o.normal_direction.iter().all(|x| x.is_finite())
    {
        return Err(Failure::invalid(
            "ranked quad schema, revision, edge count or normal",
        ));
    }
    let mut ids = BTreeSet::new();
    for b in &req.boundaries {
        if b.source_id.is_empty() || b.source_id.len() > 256 || !ids.insert(&b.source_id) {
            return Err(Failure::invalid(
                "ranked quad missing or duplicate original source ID",
            ));
        }
        if b.continuity != Continuity::G0 {
            let mut f =
                Failure::unsupported("ranked quad selected edge supports only G0; no downgrade");
            f.source_id = Some(b.source_id.clone());
            return Err(f);
        }
    }
    let curves = req
        .boundaries
        .iter()
        .map(|b| b.curve.native())
        .collect::<Result<Vec<_>, _>>()?;
    let native = rank_quad_layouts(
        &curves,
        o.normal_direction,
        QuadAlternativeOptions {
            distance_tolerance_mm: o.distance_tolerance_mm,
            max_patches: o.max_patches,
            continuity_order: o.shared_continuity.order(),
            min_sampled_normalized_jacobian: o.min_sampled_normalized_jacobian,
        },
    )
    .map_err(|e| native_failure(e, o))?;
    let controls = native
        .ranked
        .iter()
        .flat_map(|c| &c.patches)
        .fold(0_usize, |n, p| n.saturating_add(p.surface.poles().len()));
    if controls > MAX_RESPONSE_CONTROL_POINTS {
        return Err(Failure::invalid(
            "ranked quad preview response control-point budget exceeded",
        ));
    }
    let ranked = native
        .ranked
        .into_iter()
        .enumerate()
        .map(|(i, c)| candidate(c, i, req, &curves))
        .collect::<Result<Vec<_>, _>>()?;
    if ranked.is_empty() {
        return Err(Failure::kernel("ranked quad no geometry"));
    }
    Ok(RankedQuadPreviewResult{schema_version:SCHEMA_VERSION,base_revision:req.base_revision.clone(),
        original_source_ids:req.boundaries.iter().map(|b|b.source_id.clone()).collect(),options:o,ranked,
        attempted_layouts:native.attempted_layouts,refused_layouts:native.refused_layouts,
        construction_failures:native.construction_failures,
        warnings:vec!["Preview-only ranked native G0 layouts. Patch count and native projected-normal certificates are actual; boundary/diagonal/spoke gap and normalized Jacobian metrics are sampled evidence, not global continuity or an optimality proof.".into()]})
}
pub fn preview_ranked_quads_json(input: &str) -> String {
    let result = if input.len() > MAX_JSON_BYTES {
        Err(Failure::invalid("JSON preview request too large"))
    } else {
        serde_json::from_str::<RankedQuadPreviewRequest>(input)
            .map_err(|e| Failure::invalid(format!("JSON schema: {e}")))
            .and_then(|r| preview_ranked_quads(&r))
    };
    let response = match result {
        Ok(result) => RankedQuadPreviewResponse::Ranked {
            result: Box::new(result),
        },
        Err(error) => RankedQuadPreviewResponse::Refused { error },
    };
    serde_json::to_string(&response).unwrap_or_else(|_|r#"{"status":"refused","error":{"code":"kernel_refusal","message":"response serialization failed","source_id":null,"observed":null,"target":null,"unit":null}}"#.into())
}
#[cfg(target_arch = "wasm32")]
#[wasm_bindgen::prelude::wasm_bindgen(js_name=previewRankedQuadsJson)]
pub fn preview_ranked_quads_wasm(input: &str) -> String {
    preview_ranked_quads_json(input)
}
