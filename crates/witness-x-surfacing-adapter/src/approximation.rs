//! Explicit preview-only lower-order proposal for incompatible grid corners.
//! Never substitutes geometry in the strict fill or consumer commit path.
use super::*;
use witness_x::Jet;

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CornerLowerBound {
    pub source_ids: [String; 2],
    pub source_endpoints: [usize; 2],
    pub source_angle_deg: f64,
    /// Any regular single patch must miss at least one plane by this angle.
    pub unavoidable_angle_deg: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CornerCurvatureLowerBound {
    pub source_ids: [String; 2],
    pub source_endpoints: [usize; 2],
    pub source_angle_deg: f64,
    pub source_shape_operator_gap: f64,
    /// Worst endpoint residual of any common oriented world shape tensor.
    pub unavoidable_shape_operator_gap: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ApproximateEdgeResidual {
    pub source_id: String,
    pub requested: Continuity,
    /// Order guaranteed by the actual strict solve, not inferred from samples.
    pub achieved: Continuity,
    pub max_gap_mm: f64,
    pub max_normal_angle_deg: f64,
    pub max_endpoint_normal_angle_deg: f64,
    pub max_shape_operator_gap: f64,
    /// Absent only in older serialized approximation responses.
    #[serde(default)]
    pub max_endpoint_shape_operator_gap: Option<f64>,
    pub sampled_stations: usize,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CornerApproximationProposal {
    pub strict_refusal: Failure,
    pub incompatible_corners: Vec<CornerLowerBound>,
    #[serde(default)]
    pub incompatible_curvature_corners: Vec<CornerCurvatureLowerBound>,
    pub actual_edge_residuals: Vec<ApproximateEdgeResidual>,
    /// The separately named actual lower-order geometry, never a strict result
    /// for the original request. Use an explicit revised command to commit.
    pub lower_order_result: FillResult,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "status", rename_all = "snake_case")]
pub enum CornerApproximationResponse {
    Approximation {
        proposal: Box<CornerApproximationProposal>,
    },
    Refused {
        error: Failure,
    },
}

fn cross(x: Point, y: Point) -> Point {
    [
        x[1] * y[2] - x[2] * y[1],
        x[2] * y[0] - x[0] * y[2],
        x[0] * y[1] - x[1] * y[0],
    ]
}

fn alignment(a: &Jet, b: &Jet) -> NormalAlignment {
    let dot = cross(a[1][0], a[0][1])
        .into_iter()
        .zip(cross(b[1][0], b[0][1]))
        .map(|(x, y)| x * y)
        .sum::<f64>();
    if dot < 0. {
        NormalAlignment::Opposite
    } else {
        NormalAlignment::Same
    }
}

fn gap(a: Point, b: Point) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2])
}

struct GridNeighbor {
    face: Surface,
    side: GridSide,
    span: [f64; 2],
    reverse: bool,
}
impl GridNeighbor {
    fn new(b: &BoundaryInput) -> Result<Option<Self>, Failure> {
        match &b.neighbor {
            Some(NeighborData::Grid {
                surface,
                edge,
                native_span,
                reverse,
                ..
            }) => {
                let face = surface.native()?;
                let mut bounds = [face.axes().0.domain(), face.axes().1.domain()];
                let axis = usize::from(matches!(edge, GridSide::UMin | GridSide::UMax));
                bounds[axis] = *native_span;
                let face = witness_x::refine::restrict_surface(&face, bounds).map_err(Failure::kernel)?;
                Ok(Some(Self { face, side: *edge, span: *native_span, reverse: *reverse }))
            }
            None if b.continuity == Continuity::G0 => Ok(None),
            _ => Err(Failure::unsupported(
                "approximation requires original grid neighbors for selected continuity; unselected G0 edges may have no neighbor",
            )),
        }
    }
    fn jet(&self, f: f64, order: usize) -> Result<Jet, Failure> {
        let t = interp(self.span, if self.reverse { 1. - f } else { f });
        let [u, v] = uv(&self.face, self.side, t);
        self.face.jet_ordered(u, v, order).map_err(Failure::kernel)
    }
}

/// Explicitly request an approximation, only for a CoonsFour single patch
/// with a demonstrated incompatible shared corner between requested G1/G2
/// grid edges. All selected source geometry is retained. The revised strict
/// G0 fill (angular conflict), or G1 solve on only the implicated G2
/// edges (curvature conflict with common tangent plane) must pass unchanged
/// hard native checks, including endpoints; no G1-to-G0 fallback. Returns no geometry for
/// other failures or a request which already strictly succeeds.
pub fn propose_corner_approximation(
    req: &FillRequest,
) -> Result<CornerApproximationProposal, Failure> {
    let strict_refusal = match fill_surface(req) {
        Ok(_) => {
            return Err(Failure::unsupported(
                "original request already satisfies the strict fill",
            ))
        }
        Err(f) => f,
    };
    if req.method != FillMethod::CoonsFour
        || req.boundaries.len() != 4
        || strict_refusal.code != FailureCode::ToleranceExceeded
        || !matches!(strict_refusal.unit.as_deref(), Some("degree" | "1/mm"))
    {
        return Err(strict_refusal);
    }
    let neighbors = req
        .boundaries
        .iter()
        .map(GridNeighbor::new)
        .collect::<Result<Vec<_>, _>>()?;
    let curves = req
        .boundaries
        .iter()
        .map(|b| b.curve.native())
        .collect::<Result<Vec<_>, _>>()?;
    let mut corners = vec![];
    let mut curvature_corners = vec![];
    let mut curvature_edges = BTreeSet::new();
    let angular = strict_refusal.unit.as_deref() == Some("degree");
    for i in 0..4 {
        for j in i + 1..4 {
            if req.boundaries[i].continuity.order() == 0
                || req.boundaries[j].continuity.order() == 0
            {
                continue;
            }
            for e in 0..2 {
                for f in 0..2 {
                    let p = curves[i]
                        .jet_ordered(curves[i].axis().domain()[e], 0)
                        .map_err(Failure::kernel)?[0];
                    let q = curves[j]
                        .jet_ordered(curves[j].axis().domain()[f], 0)
                        .map_err(Failure::kernel)?[0];
                    if gap(p, q) > 1e-8 {
                        continue;
                    }
                    let order = if angular { 1 } else { 2 };
                    if !angular
                        && (req.boundaries[i].continuity != Continuity::G2
                            || req.boundaries[j].continuity != Continuity::G2)
                    {
                        continue;
                    }
                    let a = neighbors[i]
                        .as_ref()
                        .ok_or_else(|| Failure::kernel("missing selected approximation neighbor"))?
                        .jet(e as f64, order)?;
                    let b = neighbors[j]
                        .as_ref()
                        .ok_or_else(|| Failure::kernel("missing selected approximation neighbor"))?
                        .jet(f as f64, order)?;
                    if gap(a[0][0], p) > 1e-8 || gap(b[0][0], q) > 1e-8 {
                        return Err(strict_refusal);
                    }
                    let q = compare_ordered(&a, &b, alignment(&a, &b), order)
                        .map_err(Failure::kernel)?;
                    let angle = q
                        .normal_angle_deg
                        .ok_or_else(|| Failure::kernel("missing source tangent measurement"))?;
                    let target = if req.options.satisfy_tolerances {
                        req.options.angle_tolerance_deg
                    } else {
                        0.1
                    };
                    if angular && angle * 0.5 > target {
                        corners.push(CornerLowerBound {
                            source_ids: [
                                req.boundaries[i].source_id.clone(),
                                req.boundaries[j].source_id.clone(),
                            ],
                            source_endpoints: [e, f],
                            source_angle_deg: angle,
                            unavoidable_angle_deg: angle * 0.5,
                        });
                    }
                    if !angular && angle <= 1e-8 {
                        let shape = q.shape_operator_gap.ok_or_else(|| {
                            Failure::kernel("missing source curvature measurement")
                        })?;
                        if shape * 0.5 > 1e-7 {
                            curvature_edges.insert(i);
                            curvature_edges.insert(j);
                            curvature_corners.push(CornerCurvatureLowerBound {
                                source_ids: [
                                    req.boundaries[i].source_id.clone(),
                                    req.boundaries[j].source_id.clone(),
                                ],
                                source_endpoints: [e, f],
                                source_angle_deg: angle,
                                source_shape_operator_gap: shape,
                                unavoidable_shape_operator_gap: shape * 0.5,
                            });
                        }
                    }
                }
            }
        }
    }
    if (angular && corners.is_empty()) || (!angular && curvature_corners.is_empty()) {
        return Err(strict_refusal);
    }
    let mut revised = req.clone();
    if angular {
        for edge in &mut revised.boundaries {
            edge.continuity = Continuity::G0;
        }
    } else {
        // Preserve all unrelated selected orders and all source geometry.
        // Only implicated G2 edges may be explicitly proposed as G1; never
        // try G0 if the strict G1 solve is unavailable.
        for i in curvature_edges {
            revised.boundaries[i].continuity = Continuity::G1;
        }
    }
    let mut result = match fill_surface(&revised) {
        Ok(result) => result,
        Err(e) => {
            let mut refusal = strict_refusal.clone();
            refusal.message=format!("{} Explicit lower-order {} proposal could not be constructed under unchanged strict constraints: {}",refusal.message,if angular{"G0"}else{"G1"},e.message);
            return Err(refusal);
        }
    };
    if result.patches.len() != 1 || !result.patches[0].trim_arcs.is_empty() {
        return Err(Failure::kernel(
            "approximation requires one untrimmed actual support",
        ));
    }
    let patch = result.patches[0].surface.native()?;
    let mut residuals = vec![];
    let mut budget = audit::AuditBudget::default();
    for (i, report) in result.boundaries.iter().enumerate() {
        if report.source_id != req.boundaries[i].source_id || report.segments.len() != 1 {
            return Err(Failure::kernel("approximation source correspondence"));
        }
        // The strict lower-order result retains and validates all original
        // boundary curves. No differential residual is invented for an
        // unselected G0 edge without a neighboring support.
        let Some(neighbor) = &neighbors[i] else {
            continue;
        };
        let OutputLocation::Grid {
            patch: 0,
            side,
            native_span,
        } = report.segments[0].output
        else {
            return Err(Failure::kernel("approximation grid correspondence"));
        };
        if report.segments[0].source_span != curves[i].axis().domain() {
            return Err(Failure::kernel(
                "approximation requires complete source correspondence",
            ));
        }
        let mut r = ApproximateEdgeResidual {
            source_id: report.source_id.clone(),
            requested: req.boundaries[i].continuity,
            achieved: report.requested_continuity,
            max_gap_mm: report.max_gap_mm,
            max_normal_angle_deg: 0.,
            max_endpoint_normal_angle_deg: 0.,
            max_shape_operator_gap: 0.,
            max_endpoint_shape_operator_gap: Some(0.),
            sampled_stations: 0,
        };
        let source_map = audit::SpanMap {
            axis: curves[i].axis(),
            span: curves[i].axis().domain(),
        };
        let candidate_map = audit::SpanMap {
            axis: audit::grid_axis(&patch, side),
            span: native_span,
        };
        let mut neighbor_span = neighbor.span;
        if neighbor.reverse {
            neighbor_span.reverse();
        }
        let neighbor_map = audit::SpanMap {
            axis: audit::grid_axis(&neighbor.face, neighbor.side),
            span: neighbor_span,
        };
        let quality = if req.options.quality == Quality::Max {
            Quality::Max
        } else {
            Quality::High
        };
        let stations = audit::stations(&[source_map, candidate_map, neighbor_map], quality)?;
        audit::run(
            stations,
            &mut budget,
            patch.poles().len() + neighbor.face.poles().len(),
            |station| {
                let [u, v] = uv(&patch, side, candidate_map.parameter_for_jet(station, 2));
                let [x, y] = uv(
                    &neighbor.face,
                    neighbor.side,
                    neighbor_map.parameter_for_jet(station, 2),
                );
                let a = patch.jet_ordered(u, v, 2).map_err(Failure::kernel)?;
                let b = neighbor
                    .face
                    .jet_ordered(x, y, 2)
                    .map_err(Failure::kernel)?;
                let q = compare_ordered(&a, &b, alignment(&a, &b), 2).map_err(Failure::kernel)?;
                r.max_gap_mm = r.max_gap_mm.max(q.position_gap_mm);
                let angle = q
                    .normal_angle_deg
                    .ok_or_else(|| Failure::kernel("missing approximation angle"))?;
                let shape = q
                    .shape_operator_gap
                    .ok_or_else(|| Failure::kernel("missing approximation curvature"))?;
                r.max_normal_angle_deg = r.max_normal_angle_deg.max(angle);
                if station.fraction == 0. || station.fraction == 1. {
                    r.max_endpoint_normal_angle_deg = r.max_endpoint_normal_angle_deg.max(angle);
                    r.max_endpoint_shape_operator_gap =
                        Some(r.max_endpoint_shape_operator_gap.unwrap_or(0.).max(shape));
                }
                r.max_shape_operator_gap = r.max_shape_operator_gap.max(shape);
                r.sampled_stations += 1;
                Ok(
                    (q.position_gap_mm / req.options.distance_tolerance_mm.min(1e-8))
                        .max(angle / req.options.angle_tolerance_deg)
                        .max(shape / 1e-7),
                )
            },
        )?;
        if r.max_gap_mm > req.options.distance_tolerance_mm.min(1e-8) {
            return Err(Failure::tolerance(
                &r.source_id,
                r.max_gap_mm,
                req.options.distance_tolerance_mm.min(1e-8),
                "mm",
            ));
        }
        let target = if req.options.satisfy_tolerances {
            req.options.angle_tolerance_deg
        } else {
            0.1
        };
        if r.achieved.order() > 0 && r.max_normal_angle_deg > target {
            return Err(Failure::tolerance(
                &r.source_id,
                r.max_normal_angle_deg,
                target,
                "degree",
            ));
        }
        if r.achieved.order() > 1 && r.max_shape_operator_gap > 1e-7 {
            return Err(Failure::tolerance(
                &r.source_id,
                r.max_shape_operator_gap,
                1e-7,
                "1/mm",
            ));
        }
        residuals.push(r);
    }
    result.warnings.push(format!("Explicit lower-order approximation proposal only; original strict request remains refused. The separately requested {} geometry passed unchanged native gates; endpoint-inclusive sampled residuals do not claim the original continuity.",if angular{"G0"}else{"G1"}));
    Ok(CornerApproximationProposal {
        strict_refusal,
        incompatible_corners: corners,
        incompatible_curvature_corners: curvature_corners,
        actual_edge_residuals: residuals,
        lower_order_result: result,
    })
}

pub fn propose_corner_approximation_json(input: &str) -> String {
    let result = if input.len() > MAX_JSON_BYTES {
        Err(Failure::invalid("JSON preview request too large"))
    } else {
        serde_json::from_str::<FillRequest>(input)
            .map_err(|e| Failure::invalid(format!("JSON schema: {e}")))
            .and_then(|r| propose_corner_approximation(&r))
    };
    let response = match result {
        Ok(p) => CornerApproximationResponse::Approximation {
            proposal: Box::new(p),
        },
        Err(error) => CornerApproximationResponse::Refused { error },
    };
    serde_json::to_string(&response).unwrap_or_else(|_|r#"{"status":"refused","error":{"code":"kernel_refusal","message":"response serialization failed","source_id":null,"observed":null,"target":null,"unit":null}}"#.into())
}

#[cfg(target_arch = "wasm32")]
#[wasm_bindgen::prelude::wasm_bindgen(js_name=proposeCornerApproximationJson)]
pub fn propose_corner_approximation_wasm(input: &str) -> String {
    propose_corner_approximation_json(input)
}
