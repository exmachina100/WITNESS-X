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
pub struct ApproximateEdgeResidual {
    pub source_id: String,
    pub requested: Continuity,
    /// Order guaranteed by the actual strict solve, not inferred from samples.
    pub achieved: Continuity,
    pub max_gap_mm: f64,
    pub max_normal_angle_deg: f64,
    pub max_endpoint_normal_angle_deg: f64,
    pub max_shape_operator_gap: f64,
    pub sampled_stations: usize,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CornerApproximationProposal {
    pub strict_refusal: Failure,
    pub incompatible_corners: Vec<CornerLowerBound>,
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
    fn new(b: &BoundaryInput) -> Result<Self, Failure> {
        match &b.neighbor {
            Some(NeighborData::Grid {
                surface,
                edge,
                native_span,
                reverse,
                ..
            }) => Ok(Self {
                face: surface.native()?,
                side: *edge,
                span: *native_span,
                reverse: *reverse,
            }),
            _ => Err(Failure::unsupported(
                "approximation requires original grid neighbors on all four boundaries",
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
/// G0 fill must pass unchanged hard positional and regularity checks, and
/// measurements include both original endpoints. Returns no geometry for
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
        || strict_refusal.unit.as_deref() != Some("degree")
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
                    let a = neighbors[i].jet(e as f64, 1)?;
                    let b = neighbors[j].jet(f as f64, 1)?;
                    if gap(a[0][0], p) > 1e-8 || gap(b[0][0], q) > 1e-8 {
                        return Err(strict_refusal);
                    }
                    let angle = compare_ordered(&a, &b, alignment(&a, &b), 1)
                        .map_err(Failure::kernel)?
                        .normal_angle_deg
                        .ok_or_else(|| Failure::kernel("missing source tangent measurement"))?;
                    let target = if req.options.satisfy_tolerances {
                        req.options.angle_tolerance_deg
                    } else {
                        0.1
                    };
                    if angle * 0.5 > target {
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
                }
            }
        }
    }
    if corners.is_empty() {
        return Err(strict_refusal);
    }
    let mut revised = req.clone();
    for edge in &mut revised.boundaries {
        edge.continuity = Continuity::G0;
    }
    let mut result = fill_surface(&revised)?;
    if result.patches.len() != 1 || !result.patches[0].trim_arcs.is_empty() {
        return Err(Failure::kernel(
            "approximation requires one untrimmed actual support",
        ));
    }
    let patch = result.patches[0].surface.native()?;
    let mut residuals = vec![];
    let stations = req.options.quality.stations().max(65);
    for (i, report) in result.boundaries.iter().enumerate() {
        if report.source_id != req.boundaries[i].source_id || report.segments.len() != 1 {
            return Err(Failure::kernel("approximation source correspondence"));
        }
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
            achieved: Continuity::G0,
            max_gap_mm: report.max_gap_mm,
            max_normal_angle_deg: 0.,
            max_endpoint_normal_angle_deg: 0.,
            max_shape_operator_gap: 0.,
            sampled_stations: stations,
        };
        for k in 0..stations {
            let f = k as f64 / (stations - 1) as f64;
            let [u, v] = uv(&patch, side, interp(native_span, f));
            let a = patch.jet_ordered(u, v, 2).map_err(Failure::kernel)?;
            let b = neighbors[i].jet(f, 2)?;
            let q = compare_ordered(&a, &b, alignment(&a, &b), 2).map_err(Failure::kernel)?;
            r.max_gap_mm = r.max_gap_mm.max(q.position_gap_mm);
            let angle = q
                .normal_angle_deg
                .ok_or_else(|| Failure::kernel("missing approximation angle"))?;
            let shape = q
                .shape_operator_gap
                .ok_or_else(|| Failure::kernel("missing approximation curvature"))?;
            r.max_normal_angle_deg = r.max_normal_angle_deg.max(angle);
            if k == 0 || k == stations - 1 {
                r.max_endpoint_normal_angle_deg = r.max_endpoint_normal_angle_deg.max(angle);
            }
            r.max_shape_operator_gap = r.max_shape_operator_gap.max(shape);
        }
        if r.max_gap_mm > req.options.distance_tolerance_mm.min(1e-8) {
            return Err(Failure::tolerance(
                &r.source_id,
                r.max_gap_mm,
                req.options.distance_tolerance_mm.min(1e-8),
                "mm",
            ));
        }
        residuals.push(r);
    }
    result.warnings.push("Explicit lower-order approximation proposal only; original strict request remains refused. G0 geometry is valid under native gates; sampled G1/G2 residuals are not continuity guarantees.".into());
    Ok(CornerApproximationProposal {
        strict_refusal,
        incompatible_corners: corners,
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
