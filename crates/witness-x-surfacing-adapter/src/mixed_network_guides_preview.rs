//! Actual disposable app transport for simultaneous original mapped and
//! automatically routed native network guides, without sequential edits.
use super::*;
use witness_x::{
    boundary::{
        fit_mixed_routed_network_guides, fit_mixed_routed_network_guides_with_shape,
        NetworkChartGuide, NetworkGuideFitError, NetworkShapeControls, ProjectedGuideSpanReport,
        RoutedOriginalNetworkGuide,
    },
    network::{EdgeRef, Seam},
};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NetworkGuideSupportInput {
    pub source_id: String,
    pub surface: SurfaceData,
    pub normal_direction: Point,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NetworkGuideEdgeInput {
    pub patch_id: String,
    pub side: GridSide,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NetworkGuideSeamInput {
    pub a: NetworkGuideEdgeInput,
    pub b: NetworkGuideEdgeInput,
    pub reverse: bool,
    pub continuity: Continuity,
    pub widths: [f64; 2],
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum NetworkGuidePlacementInput {
    Mapped {
        patch_id: String,
        direction: GuideDirection,
        fixed: f64,
        span: [f64; 2],
        reverse: bool,
    },
    Routed {
        closed: bool,
    },
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NetworkGuideSourceInput {
    pub source_id: String,
    pub curve: CurveData,
    pub placement: NetworkGuidePlacementInput,
}
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NetworkGuideShapeInput {
    pub flatness: f64,
    pub tension: f64,
    pub fairness: f64,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NetworkGuideFlowData {
    pub mode: BoundaryFlow,
    pub exterior_paths: usize,
    pub cross_seam_paths: usize,
    pub objective_rows: usize,
    pub before_mm2: f64,
    pub after_mm2: f64,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NetworkGuideShapeData {
    pub controls: NetworkGuideShapeInput,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub flow: Option<NetworkGuideFlowData>,
    pub objective_history: Vec<f64>,
    pub flatness_before: f64,
    pub flatness_after: f64,
    pub tension_before: f64,
    pub tension_after: f64,
    pub fairness_before: f64,
    pub fairness_after: f64,
    pub bending_before: f64,
    pub bending_after: f64,
    pub curvature_variation_before: f64,
    pub curvature_variation_after: f64,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct NetworkGuidePreviewOptions {
    pub quality: Quality,
    pub protected_continuity: [Continuity; 4],
    pub distance_tolerance_mm: f64,
    pub angle_tolerance_deg: f64,
    pub shape: Option<NetworkGuideShapeInput>,
    pub boundary_flow: BoundaryFlow,
}
impl Default for NetworkGuidePreviewOptions {
    fn default() -> Self {
        Self {
            quality: Quality::Auto,
            protected_continuity: [Continuity::G0; 4],
            distance_tolerance_mm: 0.01,
            angle_tolerance_deg: 0.1,
            shape: None,
            boundary_flow: BoundaryFlow::Natural,
        }
    }
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MixedNetworkGuidePreviewRequest {
    pub schema_version: u32,
    pub base_revision: String,
    pub supports: Vec<NetworkGuideSupportInput>,
    pub seams: Vec<NetworkGuideSeamInput>,
    pub guides: Vec<NetworkGuideSourceInput>,
    #[serde(default)]
    pub options: NetworkGuidePreviewOptions,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NetworkGuidePathData {
    pub patch_id: String,
    pub source_domain: [f64; 2],
    pub uv_degree: usize,
    pub uv_poles: Vec<[f64; 2]>,
    pub uv_weights: Vec<f64>,
    pub min_composed_denominator: f64,
    pub max_distance_bound_mm: f64,
    pub max_sample_distance_mm: f64,
    pub max_sample_tangent_angle_deg: f64,
    pub stations: usize,
}
fn path(patch_id: String, p: &ProjectedGuideSpanReport) -> NetworkGuidePathData {
    NetworkGuidePathData {
        patch_id,
        source_domain: p.source_domain,
        uv_degree: p.uv_degree,
        uv_poles: p.uv_poles.clone(),
        uv_weights: p.uv_weights.clone(),
        min_composed_denominator: p.min_composed_denominator,
        max_distance_bound_mm: p.max_distance_bound_mm,
        max_sample_distance_mm: p.max_sample_distance_mm,
        max_sample_tangent_angle_deg: p.max_sample_tangent_angle_deg,
        stations: p.stations,
    }
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NetworkGuideOriginalData {
    pub source_id: String,
    pub placement: NetworkGuidePlacementInput,
    pub paths: Vec<NetworkGuidePathData>,
    pub mapping_bound_mm: Option<f64>,
    pub original_source_domain: [f64; 2],
    pub original_stations: usize,
    pub original_gap_mm: f64,
    pub original_angle_deg: f64,
    pub crossings: Vec<NetworkGuideCrossingData>,
    pub periodic: Option<[f64; 2]>,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NetworkGuideCrossingData {
    pub parameter: f64,
    pub from: NetworkGuideEdgeInput,
    pub to: NetworkGuideEdgeInput,
    pub at_original_knot: bool,
    pub periodic_closure: bool,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NetworkGuideSeamResult {
    pub a: NetworkGuideEdgeInput,
    pub b: NetworkGuideEdgeInput,
    pub order: usize,
    pub max_gap_mm: f64,
    pub max_normal_angle_deg: Option<f64>,
    pub max_shape_operator_gap: Option<f64>,
    pub stations: usize,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct MixedNetworkGuidePreviewResult {
    pub schema_version: u32,
    pub base_revision: String,
    pub patch_ids: Vec<String>,
    pub patches: Vec<PatchData>,
    pub guides: Vec<NetworkGuideOriginalData>,
    pub seams: Vec<NetworkGuideSeamResult>,
    pub max_outer_gap_mm: f64,
    pub max_outer_jet_gap: f64,
    pub max_chart_pole_gap_mm: f64,
    pub rank: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub shape: Option<NetworkGuideShapeData>,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "status", rename_all = "snake_case")]
pub enum MixedNetworkGuidePreviewResponse {
    Success {
        result: Box<MixedNetworkGuidePreviewResult>,
    },
    Refused {
        error: Failure,
    },
}

fn refuse(e: NetworkGuideFitError) -> Failure {
    if let NetworkGuideFitError::Guide(GuideFitError::Tolerance {
        distance_bound_mm,
        tangent_angle_deg,
        distance_target_mm,
        angle_target_deg,
        ..
    }) = &e
    {
        if distance_bound_mm > distance_target_mm {
            return Failure::tolerance(
                "network-guide",
                *distance_bound_mm,
                *distance_target_mm,
                "mm",
            );
        }
        return Failure::tolerance(
            "network-guide",
            *tangent_angle_deg,
            *angle_target_deg,
            "degree",
        );
    }
    if matches!(
        &e,
        NetworkGuideFitError::Guide(GuideFitError::Unsupported { .. })
    ) {
        return Failure::unsupported(format!("{e:?}"));
    }
    Failure::kernel(e)
}
pub fn preview_mixed_network_guides(
    req: &MixedNetworkGuidePreviewRequest,
) -> Result<MixedNetworkGuidePreviewResult, Failure> {
    if req.schema_version != SCHEMA_VERSION
        || req.base_revision.is_empty()
        || req.base_revision.len() > 256
        || !(2..=8).contains(&req.supports.len())
        || req.guides.is_empty()
        || req.guides.len() > 32
        || req.seams.len() > 16
    {
        return Err(Failure::invalid(
            "mixed guide network request budget or revision",
        ));
    }
    let mut ids = BTreeSet::new();
    for id in req
        .supports
        .iter()
        .map(|s| &s.source_id)
        .chain(req.guides.iter().map(|g| &g.source_id))
    {
        if id.is_empty() || id.len() > 256 || !ids.insert(id) {
            return Err(Failure::invalid("duplicate or invalid source ID"));
        }
    }
    let index = |id: &str| {
        req.supports
            .iter()
            .position(|s| s.source_id == id)
            .ok_or_else(|| Failure::invalid("unknown native support ID"))
    };
    let edge = |r: &NetworkGuideEdgeInput| {
        Ok::<_, Failure>(EdgeRef {
            patch: index(&r.patch_id)?,
            edge: r.side.into(),
        })
    };
    let e_data = |r: EdgeRef| NetworkGuideEdgeInput {
        patch_id: req.supports[r.patch].source_id.clone(),
        side: match r.edge {
            Edge::UMin => GridSide::UMin,
            Edge::UMax => GridSide::UMax,
            Edge::VMin => GridSide::VMin,
            Edge::VMax => GridSide::VMax,
        },
    };
    let seeds = req
        .supports
        .iter()
        .map(|s| s.surface.native())
        .collect::<Result<Vec<_>, _>>()?;
    let normals = req
        .supports
        .iter()
        .map(|s| s.normal_direction)
        .collect::<Vec<_>>();
    let seams = req
        .seams
        .iter()
        .map(|s| {
            Ok(Seam {
                a: edge(&s.a)?,
                b: edge(&s.b)?,
                reverse: s.reverse,
                order: s.continuity.order(),
                widths: s.widths,
            })
        })
        .collect::<Result<Vec<_>, Failure>>()?;
    let curves = req
        .guides
        .iter()
        .map(|s| s.curve.native())
        .collect::<Result<Vec<_>, _>>()?;
    let mut mapped = vec![];
    let mut routed = vec![];
    let mut mids = vec![];
    let mut rids = vec![];
    for (i, g) in req.guides.iter().enumerate() {
        match &g.placement {
            NetworkGuidePlacementInput::Mapped {
                patch_id,
                direction,
                fixed,
                span,
                reverse,
            } => {
                mids.push(i);
                mapped.push(NetworkChartGuide {
                    patch: index(patch_id)?,
                    guide: ChartGuide::Mapped(SurfaceGuide {
                        curve: &curves[i],
                        direction: (*direction).into(),
                        fixed: *fixed,
                        span: *span,
                        reverse: *reverse,
                    }),
                });
            }
            NetworkGuidePlacementInput::Routed { closed } => {
                rids.push(i);
                routed.push(RoutedOriginalNetworkGuide {
                    source: &curves[i],
                    closed: *closed,
                });
            }
        }
    }
    if mapped.is_empty() || routed.is_empty() {
        return Err(Failure::invalid(
            "mixed route requires explicit mapped and automatic original guides",
        ));
    }
    let o = &req.options;
    let opts = GuideOptions {
        quality: match o.quality {
            Quality::Auto => GuideQuality::Auto,
            Quality::High => GuideQuality::High,
            Quality::Max => GuideQuality::Max,
        },
        protected_continuity: o.protected_continuity.map(Continuity::order),
        boundary_flow: match o.boundary_flow {
            BoundaryFlow::Natural => NativeBoundaryFlow::Natural,
            BoundaryFlow::Normal => NativeBoundaryFlow::Normal,
            BoundaryFlow::Next => NativeBoundaryFlow::Next,
            BoundaryFlow::Adjacent => NativeBoundaryFlow::Adjacent,
        },
        satisfy_tolerances: true,
        tolerances: GuideTolerances {
            distance_mm: o.distance_tolerance_mm,
            angle_deg: o.angle_tolerance_deg,
        },
        ..GuideOptions::default()
    };
    // A non-Natural flow is a real objective even if no additional shape
    // weights were supplied. Neutral added shape weights avoid implicit
    // changes to flatness, tension or fairness.
    let shape = o.shape.or_else(|| {
        (o.boundary_flow != BoundaryFlow::Natural).then_some(NetworkGuideShapeInput {
            flatness: 0.,
            tension: 0.,
            fairness: 0.,
        })
    });
    let solved = if let Some(c) = shape {
        fit_mixed_routed_network_guides_with_shape(
            &seeds,
            &seams,
            &mapped,
            &routed,
            &normals,
            opts,
            NetworkShapeControls {
                flatness: c.flatness,
                tension: c.tension,
                fairness: c.fairness,
            },
        )
    } else {
        fit_mixed_routed_network_guides(&seeds, &seams, &mapped, &routed, &normals, opts)
    }
    .map_err(refuse)?;
    let mut reports = vec![];
    for (i, &idx) in mids.iter().enumerate() {
        let rr = solved
            .fit
            .guides
            .iter()
            .filter(|p| p.guide_index == i)
            .collect::<Vec<_>>();
        if rr.is_empty() {
            return Err(Failure::kernel("missing mapped original guide paths"));
        }
        let paths: Vec<_> = rr
            .iter()
            .map(|r| path(req.supports[r.patch].source_id.clone(), &r.path))
            .collect();
        reports.push((
            idx,
            NetworkGuideOriginalData {
                source_id: req.guides[idx].source_id.clone(),
                placement: req.guides[idx].placement.clone(),
                mapping_bound_mm: rr
                    .iter()
                    .filter_map(|p| p.mapping_bound_mm)
                    .reduce(f64::max),
                original_source_domain: curves[idx].axis().domain(),
                original_stations: paths.iter().map(|p| p.stations).sum(),
                original_gap_mm: paths
                    .iter()
                    .map(|p| p.max_sample_distance_mm)
                    .fold(0., f64::max),
                original_angle_deg: paths
                    .iter()
                    .map(|p| p.max_sample_tangent_angle_deg)
                    .fold(0., f64::max),
                paths,
                crossings: vec![],
                periodic: None,
            },
        ));
    }
    for r in &solved.originals {
        let idx = *rids
            .get(r.original_index)
            .ok_or_else(|| Failure::kernel("missing routed original identity"))?;
        reports.push((
            idx,
            NetworkGuideOriginalData {
                source_id: req.guides[idx].source_id.clone(),
                placement: req.guides[idx].placement.clone(),
                paths: r
                    .segments
                    .iter()
                    .map(|p| {
                        path(
                            req.supports[p.segment.patch].source_id.clone(),
                            &p.segment.path,
                        )
                    })
                    .collect(),
                mapping_bound_mm: None,
                original_source_domain: r.original_source_domain,
                original_stations: r.original_stations,
                original_gap_mm: r.max_original_sample_gap_mm,
                original_angle_deg: r.max_original_sample_tangent_angle_deg,
                crossings: r
                    .crossings
                    .iter()
                    .map(|c| NetworkGuideCrossingData {
                        parameter: c.crossing.source_parameter,
                        from: e_data(c.crossing.from),
                        to: e_data(c.crossing.to),
                        at_original_knot: c.at_original_knot,
                        periodic_closure: c.periodic_closure,
                    })
                    .collect(),
                periodic: r.output_periodic.map(|(a, b)| [a, b]),
            },
        ));
    }
    reports.sort_by_key(|(i, _)| *i);
    if reports.len() != req.guides.len() {
        return Err(Failure::kernel("incomplete original guide correspondence"));
    }
    Ok(MixedNetworkGuidePreviewResult {
        schema_version: SCHEMA_VERSION,
        base_revision: req.base_revision.clone(),
        patch_ids: req.supports.iter().map(|s| s.source_id.clone()).collect(),
        patches: solved.fit.patches.iter().map(native_patch).collect(),
        guides: reports.into_iter().map(|(_, r)| r).collect(),
        seams: solved
            .fit
            .seams
            .iter()
            .map(|s| NetworkGuideSeamResult {
                a: e_data(s.a),
                b: e_data(s.b),
                order: s.requested_order,
                max_gap_mm: s.max_gap_mm,
                max_normal_angle_deg: s.max_normal_angle_deg,
                max_shape_operator_gap: s.max_shape_operator_gap,
                stations: s.stations,
            })
            .collect(),
        max_outer_gap_mm: solved.fit.max_outer_gap_mm,
        max_outer_jet_gap: solved.fit.max_outer_jet_gap,
        max_chart_pole_gap_mm: solved.fit.max_projected_chart_pole_gap_mm,
        rank: solved.fit.rank,
        shape: solved.fit.shape.map(|s| NetworkGuideShapeData {
            controls: NetworkGuideShapeInput {
                flatness: s.controls.flatness,
                tension: s.controls.tension,
                fairness: s.controls.fairness,
            },
            flow: s.flow.map(|f| NetworkGuideFlowData {
                mode: match f.mode {
                    NativeBoundaryFlow::Natural => BoundaryFlow::Natural,
                    NativeBoundaryFlow::Normal => BoundaryFlow::Normal,
                    NativeBoundaryFlow::Next => BoundaryFlow::Next,
                    NativeBoundaryFlow::Adjacent => BoundaryFlow::Adjacent,
                },
                exterior_paths: f.exterior_paths,
                cross_seam_paths: f.cross_seam_paths,
                objective_rows: f.objective_rows,
                before_mm2: f.before_mm2,
                after_mm2: f.after_mm2,
            }),
            objective_history: s.objective_history,
            flatness_before: s.flatness_before,
            flatness_after: s.flatness_after,
            tension_before: s.tension_before,
            tension_after: s.tension_after,
            fairness_before: s.fairness_before,
            fairness_after: s.fairness_after,
            bending_before: s.bending_before,
            bending_after: s.bending_after,
            curvature_variation_before: s.curvature_variation_before,
            curvature_variation_after: s.curvature_variation_after,
        }),
    })
}
pub fn preview_mixed_network_guides_json(input: &str) -> String {
    let result = if input.len() > MAX_JSON_BYTES {
        Err(Failure::invalid("mixed network guide request too large"))
    } else {
        serde_json::from_str(input)
            .map_err(|e| Failure::invalid(format!("JSON schema: {e}")))
            .and_then(|req| preview_mixed_network_guides(&req))
    };
    let response = match result {
        Ok(r) => MixedNetworkGuidePreviewResponse::Success {
            result: Box::new(r),
        },
        Err(error) => MixedNetworkGuidePreviewResponse::Refused { error },
    };
    serde_json::to_string(&response).unwrap_or_else(|_|String::from(r#"{"status":"refused","error":{"code":"kernel_refusal","message":"response serialization failed","source_id":null,"observed":null,"target":null,"unit":null}}"#))
}
#[cfg(target_arch = "wasm32")]
#[wasm_bindgen::prelude::wasm_bindgen(js_name=previewMixedNetworkGuidesJson)]
pub fn preview_mixed_network_guides_wasm(input: &str) -> String {
    preview_mixed_network_guides_json(input)
}
