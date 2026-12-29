//! Disposable typed native boundary preview and browser-WASM transport.
//! Geometry is always constructed by the native WITNESS X kernel.
#![forbid(unsafe_code)]
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;
use witness_x::{
    boundary::{
        bridge_two_curves, bridge_two_curves_for_trim, bridge_two_curves_for_trim_denominators,
        close_boundary_loop, coons_aligned_boundary_loop, coons_patch,
        fill_concave_spatial_boundary_curves, fill_curved_projected_n_sided,
        fill_g2_concave_spatial_boundary_curves, fill_n_sided, fill_planar_boundary_curves,
        fill_smooth_concave_spatial_boundary_curves, fill_spatial_boundary_curves,
        fit_chart_surface_guides, fit_surface_guides, infer_edge_match_map,
        match_corner_fan_mixed_neighbors, match_corner_fan_neighbors, match_mixed_neighbors,
        match_ruled_bridge_neighbors, trim_edge_jet_strip, trim_edge_strip,
        BoundaryFlow as NativeBoundaryFlow, BoundaryPatch, ChartGuide, ChartGuidePlacement,
        ConcaveSmoothError, ConcaveSpatialFillError, EdgeMapInferenceError, EdgeMatch,
        FanEdgeMatch, FanMatchError, FanTrimEdgeMatch, FanTrimMatchError, GuideFitError,
        GuideOptions, GuideQuality, GuideTolerances, InferredEdgeMap, PlaneFrame, ProjectedChart,
        QuadLayoutKind, SpatialFillError, SpatialRegionEdge, SurfaceGuide, TrimEdgeMatch,
        TrimMatchError, TrimStripIssue,
    },
    differential::{certify_rational_surface_normal, compare_ordered, NormalAlignment},
    network::Edge,
    nurbs::{Axis, IsoCurve, Surface},
    refine::Direction,
    spline_network::TransverseMap,
    trim::{FreeTrimRegion, UvCurve},
    Point,
};

pub const SCHEMA_VERSION: u32 = 1;
const MAX_JSON_BYTES: usize = 2_000_000;

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AxisData {
    pub degree: usize,
    pub knots: Vec<f64>,
}
impl AxisData {
    fn native(&self) -> Result<Axis, Failure> {
        Axis::new(self.degree, self.knots.clone())
            .map_err(|e| Failure::invalid(format!("axis: {e:?}")))
    }
    fn from_native(a: &Axis) -> Self {
        Self {
            degree: a.degree(),
            knots: a.knots().to_vec(),
        }
    }
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CurveData {
    pub axis: AxisData,
    pub poles_mm: Vec<Point>,
    pub weights: Vec<f64>,
}
impl CurveData {
    fn native(&self) -> Result<IsoCurve, Failure> {
        IsoCurve::new(
            self.axis.native()?,
            self.poles_mm.clone(),
            self.weights.clone(),
        )
        .map_err(|e| Failure::invalid(format!("curve: {e:?}")))
    }
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SurfaceData {
    pub u: AxisData,
    pub v: AxisData,
    /// Flattened [v][u], U varying fastest, in mm.
    pub poles_mm: Vec<Point>,
    pub weights: Vec<f64>,
}
impl SurfaceData {
    pub fn native(&self) -> Result<Surface, Failure> {
        Surface::new(
            self.u.native()?,
            self.v.native()?,
            self.poles_mm.clone(),
            self.weights.clone(),
        )
        .map_err(|e| Failure::invalid(format!("surface: {e:?}")))
    }
    fn from_native(s: &Surface) -> Self {
        Self {
            u: AxisData::from_native(s.axes().0),
            v: AxisData::from_native(s.axes().1),
            poles_mm: s.poles().to_vec(),
            weights: s.weights().to_vec(),
        }
    }
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TrimArcData {
    pub axis: AxisData,
    pub poles_uv: Vec<[f64; 2]>,
    pub weights: Vec<f64>,
}
impl TrimArcData {
    fn native(&self) -> Result<UvCurve, Failure> {
        UvCurve::new(
            self.axis.native()?,
            self.poles_uv.clone(),
            self.weights.clone(),
        )
        .map_err(|e| Failure::invalid(format!("trim arc: {e:?}")))
    }
    fn from_native(a: &UvCurve) -> Self {
        Self {
            axis: AxisData::from_native(a.axis()),
            poles_uv: a.poles().to_vec(),
            weights: a.weights().to_vec(),
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GridSide {
    UMin,
    UMax,
    VMin,
    VMax,
}
impl From<GridSide> for Edge {
    fn from(v: GridSide) -> Self {
        match v {
            GridSide::UMin => Self::UMin,
            GridSide::UMax => Self::UMax,
            GridSide::VMin => Self::VMin,
            GridSide::VMax => Self::VMax,
        }
    }
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum Continuity {
    #[default]
    G0,
    G1,
    G2,
}
impl Continuity {
    fn order(self) -> usize {
        match self {
            Self::G0 => 0,
            Self::G1 => 1,
            Self::G2 => 2,
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct NeighborMap {
    pub widths: [f64; 2],
    pub scale: f64,
    pub acceleration: f64,
    pub shear: [f64; 2],
    /// Infer a compatible locked-corner map, or positive free-rail bridge
    /// handle from admitted original grid/trimmed neighbor geometry.
    pub infer_corner_map: bool,
}
impl Default for NeighborMap {
    fn default() -> Self {
        Self {
            widths: [1.; 2],
            scale: 1.,
            acceleration: 0.,
            shear: [0.; 2],
            infer_corner_map: false,
        }
    }
}
impl NeighborMap {
    fn transverse(self) -> TransverseMap {
        TransverseMap {
            scale: self.scale,
            acceleration: self.acceleration,
            jerk: 0.,
        }
    }
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum NeighborData {
    Grid {
        face_id: String,
        surface: SurfaceData,
        edge: GridSide,
        native_span: [f64; 2],
        reverse: bool,
        #[serde(default)]
        mapping: NeighborMap,
    },
    Trimmed {
        face_id: String,
        surface: SurfaceData,
        rings: Vec<Vec<TrimArcData>>,
        ring: usize,
        arc: usize,
        native_span: [f64; 2],
        reverse: bool,
        #[serde(default)]
        mapping: NeighborMap,
        uv_offset: [f64; 2],
    },
}
impl NeighborData {
    fn face_id(&self) -> &str {
        match self {
            Self::Grid { face_id, .. } | Self::Trimmed { face_id, .. } => face_id,
        }
    }
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BoundaryInput {
    pub source_id: String,
    pub curve: CurveData,
    #[serde(default)]
    pub continuity: Continuity,
    #[serde(default)]
    pub neighbor: Option<NeighborData>,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum FillMethod {
    RuledTwo,
    CoonsFour,
    ClosedLoop,
    PlanarLoop,
    SpatialLoop,
    ConcaveSpatialLoop,
}
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PlaneData {
    pub origin_mm: Point,
    pub u_direction: Point,
    pub v_direction: Point,
}
impl From<PlaneData> for PlaneFrame {
    fn from(p: PlaneData) -> Self {
        Self {
            origin_mm: p.origin_mm,
            u_direction: p.u_direction,
            v_direction: p.v_direction,
        }
    }
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Quality {
    #[default]
    Auto,
    High,
    Max,
}
impl Quality {
    fn stations(self) -> usize {
        match self {
            Self::Auto => 33,
            Self::High => 65,
            Self::Max => 129,
        }
    }
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BoundaryFlow {
    #[default]
    Natural,
    Normal,
    Next,
    Adjacent,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GuideDirection {
    U,
    V,
}
impl From<GuideDirection> for Direction {
    fn from(d: GuideDirection) -> Self {
        match d {
            GuideDirection::U => Self::U,
            GuideDirection::V => Self::V,
        }
    }
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GuideInput {
    pub source_id: String,
    pub curve: CurveData,
    pub direction: GuideDirection,
    pub fixed: f64,
    pub span: [f64; 2],
    pub reverse: bool,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ProjectedGuideInput {
    pub source_id: String,
    pub curve: CurveData,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct FillOptions {
    pub normal_direction: Point,
    pub plane: Option<PlaneData>,
    pub spatial_center_uv: Option<[f64; 2]>,
    pub spatial_inner_scale: Option<f64>,
    pub reverse_second: bool,
    pub quad_sided: bool,
    /// Higher quality increases independent validation stations only.
    pub quality: Quality,
    pub distance_tolerance_mm: f64,
    pub angle_tolerance_deg: f64,
    pub satisfy_tolerances: bool,
    pub flatness: Option<f64>,
    pub tension: Option<f64>,
    pub boundary_flow: BoundaryFlow,
    pub guides: Vec<GuideInput>,
    pub projected_guides: Vec<ProjectedGuideInput>,
    /// Optional order for each internal spoke of a selected-neighbor corner fan.
    pub spoke_continuity: Vec<Continuity>,
    pub concave_diagonal_continuity: Continuity,
}
impl Default for FillOptions {
    fn default() -> Self {
        Self {
            normal_direction: [0., 0., 1.],
            plane: None,
            spatial_center_uv: None,
            spatial_inner_scale: None,
            reverse_second: false,
            quad_sided: false,
            quality: Quality::Auto,
            distance_tolerance_mm: 0.01,
            angle_tolerance_deg: 0.1,
            satisfy_tolerances: true,
            flatness: None,
            tension: None,
            boundary_flow: BoundaryFlow::Natural,
            guides: vec![],
            projected_guides: vec![],
            spoke_continuity: vec![],
            concave_diagonal_continuity: Continuity::G0,
        }
    }
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FillRequest {
    pub schema_version: u32,
    /// App-owned revision token; opaque string to avoid JavaScript u64 loss.
    pub base_revision: String,
    pub method: FillMethod,
    pub boundaries: Vec<BoundaryInput>,
    #[serde(default)]
    pub options: FillOptions,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PatchData {
    pub surface: SurfaceData,
    /// Ordered trim arcs: empty means full rectangular support.
    pub trim_arcs: Vec<TrimArcData>,
    pub projected_normal_lower_bound: f64,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "location", rename_all = "snake_case")]
pub enum OutputLocation {
    Grid {
        patch: usize,
        side: GridSide,
        native_span: [f64; 2],
    },
    Trim {
        patch: usize,
        arc: usize,
        native_span: [f64; 2],
    },
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BoundarySegment {
    /// Increasing original native curve interval; output span may be reversed.
    pub source_span: [f64; 2],
    pub output: OutputLocation,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BoundaryReport {
    pub source_id: String,
    pub requested_continuity: Continuity,
    pub segments: Vec<BoundarySegment>,
    pub max_gap_mm: f64,
    /// Continuous original-edge deviation bound for canonical uniform reversal.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub native_uniform_reverse_bound_mm: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub free_bridge_map: Option<FreeBridgeMapEvidence>,
    pub sampled_stations: usize,
    /// Independent original-neighbor sampled stations, including native knots.
    #[serde(default)]
    pub neighbor_sampled_stations: usize,
    pub neighbor_face_id: Option<String>,
    pub max_neighbor_gap_mm: Option<f64>,
    pub max_neighbor_normal_angle_deg: Option<f64>,
    pub max_neighbor_shape_operator_gap: Option<f64>,
    #[serde(default)]
    pub inferred_neighbor_maps: Vec<InferredMapEvidence>,
    #[serde(default)]
    pub used_auxiliary_jet_strip: bool,
    /// Original trim correspondence and actual native evidence per fan half.
    /// Present only for selected trimmed ClosedLoop neighbors.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub fan_trim_halves: Vec<FanTrimHalfEvidence>,
    /// Original support-knot events are separate from sampling quality.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub support_knot_events: Vec<SupportKnotEvidence>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub support_knot_events_complete: Option<bool>,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct FanTrimHalfEvidence {
    pub patch: usize,
    pub side: GridSide,
    pub ring: usize,
    pub arc: usize,
    /// Increasing interval in the original selected native trim arc.
    pub neighbor_span: [f64; 2],
    /// Candidate edge traversal relative to original native span.
    pub reverse: bool,
    pub requested_order: usize,
    pub max_gap_mm: f64,
    pub max_normal_angle_deg: Option<f64>,
    pub max_shape_operator_gap: Option<f64>,
    pub stations: usize,
    pub used_auxiliary_jet_strip: bool,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct InferredMapEvidence {
    pub patch: usize,
    pub side: GridSide,
    pub scale: f64,
    pub acceleration: f64,
    pub shear: [f64; 2],
    pub locked_endpoints: [bool; 2],
    pub max_endpoint_position_gap_mm: f64,
    pub max_endpoint_normal_angle_deg: f64,
    pub max_first_derivative_residual: f64,
    pub max_second_derivative_residual: Option<f64>,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct FillResult {
    pub schema_version: u32,
    pub base_revision: String,
    pub patches: Vec<PatchData>,
    pub boundaries: Vec<BoundaryReport>,
    pub warnings: Vec<String>,
    pub guides: Vec<GuideEvidence>,
    #[serde(default)]
    pub projected_guides: Vec<ProjectedGuideEvidence>,
    pub spatial_join: Option<SpatialJoinEvidence>,
    #[serde(default)]
    pub concave_spatial_join: Option<ConcaveSpatialEvidence>,
    #[serde(default)]
    pub fan_joins: Vec<FanJoinEvidence>,
    #[serde(default)]
    pub bridge_regularity: Option<BridgeRegularityEvidence>,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct GuideEvidence {
    pub source_id: String,
    pub direction: GuideDirection,
    pub fixed: f64,
    pub span: [f64; 2],
    pub reverse: bool,
    pub max_distance_bound_mm: f64,
    pub max_sample_distance_mm: f64,
    pub max_sample_tangent_angle_deg: f64,
    pub stations: usize,
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum ProjectedChartEvidence {
    #[default]
    Affine,
    TriangularQuadraticShear {
        coefficient: f64,
    },
    TransposedQuadraticShear {
        coefficient: f64,
    },
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ProjectedGuideEvidence {
    #[serde(default)]
    pub chart: ProjectedChartEvidence,
    pub source_id: String,
    pub guide_index: usize,
    pub uv_degree: usize,
    pub uv_knots: Vec<f64>,
    /// Native weighted UV control net (possibly multi-span).
    pub uv_poles: Vec<[f64; 2]>,
    pub uv_weights: Vec<f64>,
    pub min_composed_denominator: f64,
    pub source_domain: [f64; 2],
    pub max_distance_bound_mm: f64,
    pub max_sample_distance_mm: f64,
    pub max_sample_tangent_angle_deg: f64,
    pub stations: usize,
    pub closed: bool,
    pub spans: Vec<ProjectedGuideSpanEvidence>,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ProjectedGuideSpanEvidence {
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
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SpatialJoinEvidence {
    pub ring_to_center_trim: Vec<(usize, usize, bool)>,
    pub center_patch: usize,
    pub max_internal_gap_mm: f64,
    pub max_center_normal_angle_deg: f64,
    pub max_center_shape_operator_gap: f64,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ConcaveSpatialEvidence {
    pub arc_vertices_mm: Vec<Point>,
    pub regions: Vec<ConcaveSpatialRegionEvidence>,
    pub diagonals: Vec<ConcaveSpatialDiagonalEvidence>,
    pub max_boundary_gap_mm: f64,
    pub max_diagonal_gap_mm: f64,
    #[serde(default)]
    pub minimum_hull_margin_normalized: Option<f64>,
    #[serde(default)]
    pub diagonal_g1: Vec<ConcaveDiagonalG1Evidence>,
    #[serde(default)]
    pub max_projected_gap_mm: Option<f64>,
}
fn default_g1_order() -> usize {
    1
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ConcaveDiagonalG1Evidence {
    #[serde(default = "default_g1_order")]
    pub order: usize,
    #[serde(default)]
    pub max_input_shape_operator_gap: Option<f64>,
    #[serde(default)]
    pub max_output_shape_operator_gap: Option<f64>,
    pub vertices: [usize; 2],
    pub sides: [[usize; 2]; 2],
    pub max_input_angle_deg: f64,
    pub max_output_angle_deg: f64,
    pub max_gap_mm: f64,
    pub stations: usize,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ConcaveSpatialRegionEvidence {
    pub vertices: [usize; 3],
    pub join: SpatialJoinEvidence,
    /// Every local ring source edge maps to its actual global output segments.
    pub local_edges: [Vec<BoundarySegment>; 3],
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ConcaveSpatialDiagonalEvidence {
    pub vertices: [usize; 2],
    pub sides: [[usize; 2]; 2],
    pub max_gap_mm: f64,
    pub stations: usize,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct FanJoinEvidence {
    pub spoke_index: usize,
    pub sides: [(usize, GridSide); 2],
    pub requested_order: usize,
    pub max_gap_mm: f64,
    pub max_normal_angle_deg: Option<f64>,
    pub max_shape_operator_gap: Option<f64>,
    pub stations: usize,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BridgeRegularityEvidence {
    pub projected_normal_lower_bound: f64,
    pub spatial_normal_lower_bound: f64,
    pub zero_projected_normal_on_v_edges: [bool; 2],
    pub projected_pairs: usize,
    pub spatial_pairs: usize,
    pub spatial_subcells: usize,
}
impl FillResult {
    /// The application must also validate persistent source identities and permission before commit.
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
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum FailureCode {
    InvalidInput,
    Unsupported,
    KernelRefusal,
    ToleranceExceeded,
    StaleRevision,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Failure {
    pub code: FailureCode,
    pub message: String,
    pub source_id: Option<String>,
    pub observed: Option<f64>,
    pub target: Option<f64>,
    pub unit: Option<String>,
}
impl Failure {
    fn new(code: FailureCode, msg: impl Into<String>) -> Self {
        Self {
            code,
            message: msg.into(),
            source_id: None,
            observed: None,
            target: None,
            unit: None,
        }
    }
    fn invalid(msg: impl Into<String>) -> Self {
        Self::new(FailureCode::InvalidInput, msg)
    }
    fn unsupported(msg: impl Into<String>) -> Self {
        Self::new(FailureCode::Unsupported, msg)
    }
    fn kernel(e: impl std::fmt::Debug) -> Self {
        Self::new(
            FailureCode::KernelRefusal,
            format!("native kernel rejected candidate: {e:?}"),
        )
    }
    fn tolerance(source: &str, observed: f64, target: f64, unit: &str) -> Self {
        Self {
            code: FailureCode::ToleranceExceeded,
            message: "independent sampled residual exceeds tolerance".into(),
            source_id: Some(source.into()),
            observed: Some(observed),
            target: Some(target),
            unit: Some(unit.into()),
        }
    }
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "status", rename_all = "snake_case")]
pub enum FillResponse {
    Success { result: Box<FillResult> },
    Refused { error: Failure },
}

fn reverse(c: &IsoCurve) -> Result<IsoCurve, Failure> {
    let [a, b] = c.axis().domain();
    let axis = Axis::new(
        c.axis().degree(),
        c.axis().knots().iter().rev().map(|x| a + (b - x)).collect(),
    )
    .map_err(Failure::kernel)?;
    IsoCurve::new(
        axis,
        c.poles().iter().rev().copied().collect(),
        c.weights().iter().rev().copied().collect(),
    )
    .map_err(Failure::kernel)
}
fn along(s: &Surface, side: GridSide) -> [f64; 2] {
    match side {
        GridSide::UMin | GridSide::UMax => s.axes().1.domain(),
        _ => s.axes().0.domain(),
    }
}
fn grid(
    patch: usize,
    side: GridSide,
    s: &Surface,
    source_span: [f64; 2],
    reverse: bool,
) -> BoundarySegment {
    let mut native_span = along(s, side);
    if reverse {
        native_span.reverse();
    }
    BoundarySegment {
        source_span,
        output: OutputLocation::Grid {
            patch,
            side,
            native_span,
        },
    }
}
fn interp(span: [f64; 2], f: f64) -> f64 {
    if f == 0. {
        span[0]
    } else if f == 1. {
        span[1]
    } else {
        span[0] + (span[1] - span[0]) * f
    }
}
fn uv(s: &Surface, side: GridSide, t: f64) -> [f64; 2] {
    let [a, b] = s.axes().0.domain();
    let [c, d] = s.axes().1.domain();
    match side {
        GridSide::UMin => [a, t],
        GridSide::UMax => [b, t],
        GridSide::VMin => [t, c],
        GridSide::VMax => [t, d],
    }
}
fn native_patch(p: &BoundaryPatch) -> PatchData {
    PatchData {
        surface: SurfaceData::from_native(&p.surface),
        trim_arcs: vec![],
        projected_normal_lower_bound: p.projected_normal_lower_bound,
    }
}

fn infer_failure(source: &str, error: EdgeMapInferenceError) -> Failure {
    match &error {
        EdgeMapInferenceError::BoundaryMismatch {
            position_gap_mm, ..
        } if *position_gap_mm > 1e-8 => Failure::tolerance(source, *position_gap_mm, 1e-8, "mm"),
        EdgeMapInferenceError::FirstDerivativeMismatch {
            residual,
            normal_angle_deg,
            ..
        } => {
            if *normal_angle_deg > 0.1 {
                Failure::tolerance(source, *normal_angle_deg, 0.1, "degree")
            } else {
                Failure::tolerance(source, *residual, 1e-8, "dimensionless first derivative")
            }
        }
        EdgeMapInferenceError::SecondDerivativeMismatch { residual, .. } => {
            Failure::tolerance(source, *residual, 1e-8, "1/mm")
        }
        _ => Failure::kernel(error),
    }
}
fn inferred_evidence(out: &InferredEdgeMap, patch: usize, side: GridSide) -> InferredMapEvidence {
    let mut result = InferredMapEvidence {
        patch,
        side,
        scale: out.map.scale,
        acceleration: out.map.acceleration,
        shear: out.shear,
        locked_endpoints: out.endpoints.map(|e| e.is_some()),
        max_endpoint_position_gap_mm: 0.,
        max_endpoint_normal_angle_deg: 0.,
        max_first_derivative_residual: 0.,
        max_second_derivative_residual: None,
    };
    for e in out.endpoints.iter().flatten() {
        result.max_endpoint_position_gap_mm =
            result.max_endpoint_position_gap_mm.max(e.position_gap_mm);
        result.max_endpoint_normal_angle_deg =
            result.max_endpoint_normal_angle_deg.max(e.normal_angle_deg);
        result.max_first_derivative_residual = result
            .max_first_derivative_residual
            .max(e.first_derivative_residual);
        if let Some(x) = e.second_derivative_residual {
            result.max_second_derivative_residual =
                Some(result.max_second_derivative_residual.unwrap_or(0.).max(x));
        }
    }
    result
}

/// Pure preview. Inputs remain immutable, no document mutation or shadow state.
pub fn fill_surface(req: &FillRequest) -> Result<FillResult, Failure> {
    let o = &req.options;
    if req.schema_version != SCHEMA_VERSION
        || req.base_revision.is_empty()
        || req.base_revision.len() > 256
        || req.boundaries.is_empty()
        || req.boundaries.len() > 64
        || !o.normal_direction.iter().all(|x| x.is_finite())
        || !o.distance_tolerance_mm.is_finite()
        || o.distance_tolerance_mm <= 0.
        || o.distance_tolerance_mm > 0.01
        || !o.angle_tolerance_deg.is_finite()
        || o.angle_tolerance_deg <= 0.
        || o.angle_tolerance_deg > 0.1
    {
        return Err(Failure::invalid(
            "schema, revision, edge count, normal or tolerance outside admitted bounds",
        ));
    }
    let guided = !o.guides.is_empty()
        || !o.projected_guides.is_empty()
        || o.flatness.is_some()
        || o.tension.is_some()
        || o.boundary_flow != BoundaryFlow::Natural;
    let single = matches!(req.method, FillMethod::RuledTwo | FillMethod::CoonsFour);
    if guided && !single {
        return Err(Failure::unsupported(
            "guide/shape controls require a single admitted rectangular support",
        ));
    }
    if o.concave_diagonal_continuity != Continuity::G0
        && req.method != FillMethod::ConcaveSpatialLoop
    {
        return Err(Failure::invalid(
            "concave diagonal order only applies to concave spatial loop",
        ));
    }
    if o.reverse_second && req.method != FillMethod::RuledTwo
        || o.quad_sided && !(req.method == FillMethod::ClosedLoop || single)
        || o.plane.is_some()
            && !matches!(
                req.method,
                FillMethod::PlanarLoop | FillMethod::SpatialLoop | FillMethod::ConcaveSpatialLoop
            )
        || o.spatial_center_uv.is_some() && req.method != FillMethod::SpatialLoop
        || o.spatial_inner_scale.is_some()
            && !matches!(
                req.method,
                FillMethod::SpatialLoop | FillMethod::ConcaveSpatialLoop
            )
    {
        return Err(Failure::invalid(
            "option is not applicable to selected fill method",
        ));
    }
    let mut ids = BTreeSet::new();
    for b in &req.boundaries {
        if b.source_id.is_empty()
            || b.source_id.len() > 256
            || !ids.insert(&b.source_id)
            || b.continuity != Continuity::G0 && b.neighbor.is_none()
            || b.neighbor
                .as_ref()
                .is_some_and(|n| n.face_id().is_empty() || n.face_id().len() > 256)
        {
            return Err(Failure::invalid(
                "missing or duplicate identity, or missing required neighbor",
            ));
        }
    }
    for g in &o.guides {
        if g.source_id.is_empty() || g.source_id.len() > 256 || !ids.insert(&g.source_id) {
            return Err(Failure::invalid("missing or duplicate guide ID"));
        }
    }
    for g in &o.projected_guides {
        if g.source_id.is_empty() || g.source_id.len() > 256 || !ids.insert(&g.source_id) {
            return Err(Failure::invalid("missing or duplicate projected guide ID"));
        }
    }
    let curves = req
        .boundaries
        .iter()
        .map(|b| b.curve.native())
        .collect::<Result<Vec<_>, _>>()?;
    let mut reports: Vec<_> = req
        .boundaries
        .iter()
        .map(|b| BoundaryReport {
            source_id: b.source_id.clone(),
            requested_continuity: b.continuity,
            segments: vec![],
            max_gap_mm: 0.,
            native_uniform_reverse_bound_mm: None,
            free_bridge_map: None,
            sampled_stations: 0,
            neighbor_sampled_stations: 0,
            neighbor_face_id: b.neighbor.as_ref().map(|n| n.face_id().to_owned()),
            max_neighbor_gap_mm: None,
            max_neighbor_normal_angle_deg: None,
            max_neighbor_shape_operator_gap: None,
            inferred_neighbor_maps: vec![],
            used_auxiliary_jet_strip: false,
            fan_trim_halves: vec![],
            support_knot_events: vec![],
            support_knot_events_complete: None,
        })
        .collect();
    let has_neighbors = req.boundaries.iter().any(|b| b.neighbor.is_some());
    if has_neighbors
        && !matches!(
            req.method,
            FillMethod::RuledTwo | FillMethod::CoonsFour | FillMethod::ClosedLoop
        )
    {
        return Err(Failure::unsupported(
            "neighbor matching on selected output profile not implemented",
        ));
    }
    if !o.spoke_continuity.is_empty() && req.method != FillMethod::ClosedLoop {
        return Err(Failure::unsupported(
            "spoke continuity requires an explicit closed-loop corner fan",
        ));
    }
    if (has_neighbors || !o.spoke_continuity.is_empty())
        && req.method == FillMethod::ClosedLoop
        && o.quad_sided
    {
        return Err(Failure::unsupported(
            "mixed-neighbor fan does not yet support reduced quad alternative",
        ));
    }
    let mut warnings=vec!["Disposable preview only. App transaction, source identity revalidation and undo are external.".into(),"Quality adjusts independent validation density; guided fitting also adjusts minimum solver degree. Not industrial certification.".into()];
    let mut guide_evidence = Vec::new();
    let mut projected_guide_evidence = Vec::new();
    let mut spatial_join = None;
    let mut concave_spatial_join = None;
    let mut fan_joins = Vec::new();
    let mut bridge_regularity = None;
    let patches = match req.method {
        FillMethod::RuledTwo | FillMethod::CoonsFour => {
            let (mut p, sides, rev) = if req.method == FillMethod::RuledTwo {
                if curves.len() != 2 {
                    return Err(Failure::invalid("ruled_two requires two opposite curves"));
                }
                (
                    if req.boundaries.iter().all(|b| {
                        matches!(b.continuity, Continuity::G1 | Continuity::G2)
                            && matches!(&b.neighbor, Some(NeighborData::Trimmed { mapping, .. }) if mapping.infer_corner_map)
                    }) && o.guides.is_empty() && o.projected_guides.is_empty()
                        && matches!(o.boundary_flow, BoundaryFlow::Natural | BoundaryFlow::Normal)
                    {
                        let (patch, changed) = bridge_two_curves_for_trim_denominators(
                            &curves[0], &curves[1], o.reverse_second, o.normal_direction,
                        ).map_err(Failure::kernel)?;
                        if changed {
                            warnings.push("Stationary transverse rational denominators retain both distinct original trim weight profiles; existing strict seam constraints remain mandatory.".into());
                        }
                        patch
                    } else if curves.iter().any(|c| c.axis().degree() > 6)
                        && req
                            .boundaries
                            .iter()
                            .any(|b| matches!(&b.neighbor, Some(NeighborData::Trimmed { .. })))
                    {
                        bridge_two_curves_for_trim(
                            &curves[0],
                            &curves[1],
                            o.reverse_second,
                            o.normal_direction,
                        )
                        .map_err(Failure::kernel)?
                    } else {
                        bridge_two_curves(
                            &curves[0],
                            &curves[1],
                            o.reverse_second,
                            o.normal_direction,
                        )
                        .map_err(Failure::kernel)?
                    },
                    vec![GridSide::VMin, GridSide::VMax],
                    vec![false, o.reverse_second],
                )
            } else {
                if curves.len() != 4 {
                    return Err(Failure::invalid("coons_four requires 4 ordered curves"));
                }
                let p = if o.quad_sided {
                    warnings.push("Explicit untrimmed quad uses exact opposite native degree elevation and normalized knot union; original source correspondence audited.".into());
                    coons_aligned_boundary_loop(&curves, o.normal_direction)
                        .map_err(Failure::kernel)?
                } else {
                    let (top, top_bound) =
                        uniform_reverse::reverse_for_uniform_coons(&curves[2], curves[0].axis())?;
                    let (left, left_bound) =
                        uniform_reverse::reverse_for_uniform_coons(&curves[3], curves[1].axis())?;
                    reports[2].native_uniform_reverse_bound_mm = top_bound;
                    reports[3].native_uniform_reverse_bound_mm = left_bound;
                    coons_patch(&curves[0], &top, &left, &curves[1], o.normal_direction)
                        .map_err(Failure::kernel)?
                };
                (
                    p,
                    vec![
                        GridSide::VMin,
                        GridSide::UMax,
                        GridSide::VMax,
                        GridSide::UMin,
                    ],
                    vec![false, false, true, true],
                )
            };
            let free_bridge_controls = req.method == FillMethod::RuledTwo
                && req.boundaries.iter().all(|b| match &b.neighbor {
                    Some(NeighborData::Grid { mapping, .. }) => {
                        b.continuity == Continuity::G1 && mapping.infer_corner_map
                    }
                    Some(NeighborData::Trimmed { mapping, .. }) => {
                        matches!(b.continuity, Continuity::G1 | Continuity::G2)
                            && mapping.infer_corner_map
                    }
                    None => false,
                })
                && o.guides.is_empty()
                && o.projected_guides.is_empty()
                && matches!(
                    o.boundary_flow,
                    BoundaryFlow::Natural | BoundaryFlow::Normal
                );
            if has_neighbors {
                let mut native_surfaces = Vec::with_capacity(req.boundaries.len());
                let mut trimmed_regions = Vec::with_capacity(req.boundaries.len());
                for b in &req.boundaries {
                    match &b.neighbor {
                        Some(NeighborData::Grid { surface, .. }) => {
                            native_surfaces.push(Some(surface.native()?));
                            trimmed_regions.push(None);
                        }
                        Some(NeighborData::Trimmed { surface, rings, .. }) => {
                            let mut loops = rings
                                .iter()
                                .map(|a| {
                                    a.iter()
                                        .map(TrimArcData::native)
                                        .collect::<Result<Vec<_>, _>>()
                                })
                                .collect::<Result<Vec<_>, _>>()?;
                            if loops.is_empty() {
                                return Err(Failure::invalid(
                                    "trimmed neighbor requires outer ring",
                                ));
                            }
                            let outer = loops.remove(0);
                            trimmed_regions.push(Some(
                                FreeTrimRegion::new(surface.native()?, outer, loops)
                                    .map_err(Failure::kernel)?,
                            ));
                            native_surfaces.push(None);
                        }
                        None => {
                            native_surfaces.push(None);
                            trimmed_regions.push(None);
                        }
                    }
                }
                let mut native_matches = vec![];
                let mut native_indices = vec![];
                let mut trim_matches = vec![];
                let mut trim_indices = vec![];
                for (i, b) in req.boundaries.iter().enumerate() {
                    match &b.neighbor {
                        Some(NeighborData::Grid {
                            edge,
                            native_span,
                            reverse,
                            mapping,
                            ..
                        }) => {
                            let mut m = EdgeMatch::new(
                                sides[i].into(),
                                native_surfaces[i]
                                    .as_ref()
                                    .ok_or_else(|| Failure::kernel("missing grid support"))?,
                                (*edge).into(),
                                *native_span,
                                *reverse ^ rev[i],
                                b.continuity.order(),
                            );
                            m.widths = mapping.widths;
                            m.map = mapping.transverse();
                            m.shear = mapping.shear;
                            if mapping.infer_corner_map && b.continuity != Continuity::G0 {
                                if req.method == FillMethod::RuledTwo {
                                    reports[i].free_bridge_map = Some(free_bridge_map::infer(
                                        &p.surface,
                                        &mut m,
                                        &b.source_id,
                                        free_bridge_controls.then_some(o),
                                    )?);
                                } else {
                                    let inferred =
                                        infer_edge_match_map(&p.surface, m, [true, true])
                                            .map_err(|e| infer_failure(&b.source_id, e))?;
                                    m.map = inferred.map;
                                    m.shear = inferred.shear;
                                    reports[i]
                                        .inferred_neighbor_maps
                                        .push(inferred_evidence(&inferred, 0, sides[i]));
                                }
                            }
                            native_matches.push(m);
                            native_indices.push(i);
                        }
                        Some(NeighborData::Trimmed {
                            ring,
                            arc,
                            native_span,
                            reverse,
                            uv_offset,
                            mapping,
                            ..
                        }) => {
                            let mut m = TrimEdgeMatch::new(
                                sides[i].into(),
                                trimmed_regions[i]
                                    .as_ref()
                                    .ok_or_else(|| Failure::kernel("missing trim support"))?,
                                *ring,
                                *arc,
                                *native_span,
                                *reverse ^ rev[i],
                                b.continuity.order(),
                                *uv_offset,
                            );
                            m.widths = mapping.widths;
                            m.map = mapping.transverse();
                            m.shear = mapping.shear;
                            if mapping.infer_corner_map && b.continuity != Continuity::G0 {
                                if req.method == FillMethod::RuledTwo {
                                    reports[i].free_bridge_map =
                                        Some(free_bridge_map::infer_trimmed(
                                            &p.surface,
                                            &mut m,
                                            &b.source_id,
                                            free_bridge_controls.then_some(o),
                                        )?);
                                } else {
                                    // This is the actual-equivalent admitted rational
                                    // strip, not a sampled proxy or an approximated trim.
                                    let strip = match trim_edge_strip(
                                        m.neighbor,
                                        m.ring,
                                        m.arc,
                                        m.span,
                                        m.uv_offset,
                                    ) {
                                        Ok(strip) => strip,
                                        Err(TrimMatchError::Unsupported(
                                            TrimStripIssue::OutsideSingleKnotCell,
                                        )) => trim_edge_jet_strip(
                                            m.neighbor,
                                            m.ring,
                                            m.arc,
                                            m.span,
                                            m.uv_offset,
                                            m.order,
                                        )
                                        .map_err(|e| {
                                            Failure::unsupported(format!(
                                                "trim map auxiliary jet strip: {e:?}"
                                            ))
                                        })?,
                                        Err(e) => {
                                            return Err(Failure::unsupported(format!(
                                                "trim map requires admitted strip: {e:?}"
                                            )))
                                        }
                                    };
                                    let mut equivalent = EdgeMatch::new(
                                        m.candidate_edge,
                                        &strip,
                                        Edge::VMin,
                                        m.span,
                                        m.reverse,
                                        m.order,
                                    );
                                    equivalent.widths = m.widths;
                                    let inferred =
                                        infer_edge_match_map(&p.surface, equivalent, [true, true])
                                            .map_err(|e| infer_failure(&b.source_id, e))?;
                                    m.map = inferred.map;
                                    m.shear = inferred.shear;
                                    reports[i]
                                        .inferred_neighbor_maps
                                        .push(inferred_evidence(&inferred, 0, sides[i]));
                                }
                            }
                            trim_matches.push(m);
                            trim_indices.push(i);
                        }
                        None => {}
                    }
                }
                let match_neighbors = if req.method == FillMethod::RuledTwo {
                    match_ruled_bridge_neighbors
                } else {
                    match_mixed_neighbors
                };
                let matched=match_neighbors(&p.surface,&native_matches,&trim_matches,o.normal_direction).map_err(|e|{
                    let source=|ring,arc| {
                        let mut ids=trim_indices.iter().copied().filter(|&i|matches!(&req.boundaries[i].neighbor,Some(NeighborData::Trimmed{ring:r,arc:a,..}) if *r==ring&&*a==arc));
                        let first=ids.next();
                        if ids.next().is_some() { "trim-edge" } else {first.map(|i|reports[i].source_id.as_str()).unwrap_or("trim-edge")}
                    };
                    match &e {
                        TrimMatchError::CornerConflict{first,second,source_normal_angle_deg,unavoidable_angle_deg}=>{
                            let source_for=|edge|sides.iter().position(|s|Edge::from(*s)==edge).map(|i|reports[i].source_id.as_str()).unwrap_or("corner");
                            let left=source_for(*first);let right=source_for(*second);
                            let mut f=Failure::tolerance(left,*unavoidable_angle_deg,0.1,"degree");
                            f.message=format!("Incompatible corner {left}/{right}: immutable source tangent planes differ by {source_normal_angle_deg:.6} degrees; every regular single patch has at least {unavoidable_angle_deg:.6} degrees worst-case endpoint residual. Choose G0 or split the corner; no G1/G2 downgrade was performed.");
                            return f;
                        }
                        TrimMatchError::CornerCurvatureConflict{first,second,source_shape_operator_gap,unavoidable_shape_operator_gap}=>{
                            let source_for=|edge|sides.iter().position(|s|Edge::from(*s)==edge).map(|i|reports[i].source_id.as_str()).unwrap_or("corner");
                            let left=source_for(*first); let right=source_for(*second); let mut f=Failure::tolerance(left,*unavoidable_shape_operator_gap,1e-7,"1/mm");
                            f.message=format!("Incompatible G2 corner {left}/{right}: source shape-operator gap {source_shape_operator_gap:.6e} 1/mm, unavoidable endpoint residual {unavoidable_shape_operator_gap:.6e} 1/mm.");
                            return f;
                        }
                        TrimMatchError::BoundaryGap{ring,arc,gap_mm}=>return Failure::tolerance(source(*ring,*arc),*gap_mm,1e-8,"mm"),
                        TrimMatchError::Residual{ring,arc,gap_mm,normal_angle_deg,shape_operator_gap}=>{
                            let id=source(*ring,*arc);
                            if *gap_mm>1e-8{return Failure::tolerance(id,*gap_mm,1e-8,"mm");}
                            if let Some(angle)=normal_angle_deg.filter(|a|*a>0.1){return Failure::tolerance(id,angle,0.1,"degree");}
                            if let Some(curvature)=shape_operator_gap.filter(|a|*a>1e-7){return Failure::tolerance(id,curvature,1e-7,"1/mm");}
                        }
                        TrimMatchError::Unsupported(_)=>return Failure::unsupported(format!("{e:?}")),
                        _=>{}
                    }
                    Failure::kernel(e)
                })?;
                if let Some(c) = matched.bridge_regularity {
                    bridge_regularity = Some(BridgeRegularityEvidence {
                        projected_normal_lower_bound: c.projected_normal_lower_bound,
                        spatial_normal_lower_bound: c.spatial_normal_lower_bound,
                        zero_projected_normal_on_v_edges: c.zero_projected_normal_on_v_edges,
                        projected_pairs: c.projected_pairs,
                        spatial_pairs: c.spatial_pairs,
                        spatial_subcells: c.spatial_subcells,
                    });
                    warnings.push("Bridge has certified spatial regularity with boundary-degenerate reference projection; no global arbitrary injectivity claim.".into());
                }
                p = matched.patch;
                for (i, r) in native_indices.into_iter().zip(matched.native_edges) {
                    reports[i].max_neighbor_gap_mm = Some(r.max_gap_mm);
                    reports[i].max_neighbor_normal_angle_deg = r.max_normal_angle_deg;
                    reports[i].max_neighbor_shape_operator_gap = r.max_shape_operator_gap;
                }
                for (i, r) in trim_indices.into_iter().zip(matched.edges) {
                    reports[i].max_neighbor_gap_mm = Some(r.max_gap_mm);
                    reports[i].max_neighbor_normal_angle_deg = r.max_normal_angle_deg;
                    reports[i].max_neighbor_shape_operator_gap = r.max_shape_operator_gap;
                    reports[i].used_auxiliary_jet_strip = r.used_auxiliary_jet_strip;
                }
            }
            if guided && free_bridge_controls {
                warnings.push("Free-rail bridge shape controls determine the positive native source-tangent handle scales; original requested G1/G2 continuity and spatial regularity remain hard constraints.".into());
            }
            if guided && !free_bridge_controls {
                if bridge_regularity.is_some() {
                    return Err(Failure::unsupported("selected bridge has zero projected endpoint normal; requested guide/flow combination has no admitted boundary-degenerate native solver"));
                }
                let native_guides = o
                    .guides
                    .iter()
                    .map(|g| g.curve.native())
                    .collect::<Result<Vec<_>, _>>()?;
                let guides = o
                    .guides
                    .iter()
                    .zip(&native_guides)
                    .map(|(g, c)| SurfaceGuide {
                        curve: c,
                        direction: g.direction.into(),
                        fixed: g.fixed,
                        span: g.span,
                        reverse: g.reverse,
                    })
                    .collect::<Vec<_>>();
                let mut protected = [0; 4];
                for (i, b) in req.boundaries.iter().enumerate() {
                    if b.neighbor.is_some() {
                        let j = match sides[i] {
                            GridSide::UMin => 0,
                            GridSide::UMax => 1,
                            GridSide::VMin => 2,
                            GridSide::VMax => 3,
                        };
                        protected[j] = b.continuity.order();
                    }
                }
                let options = GuideOptions {
                    flatness: o.flatness.unwrap_or(0.95),
                    tension: o.tension.unwrap_or(0.5),
                    quad_sided: o.quad_sided,
                    boundary_flow: match o.boundary_flow {
                        BoundaryFlow::Natural => NativeBoundaryFlow::Natural,
                        BoundaryFlow::Normal => NativeBoundaryFlow::Normal,
                        BoundaryFlow::Next => NativeBoundaryFlow::Next,
                        BoundaryFlow::Adjacent => NativeBoundaryFlow::Adjacent,
                    },
                    quality: match o.quality {
                        Quality::Auto => GuideQuality::Auto,
                        Quality::High => GuideQuality::High,
                        Quality::Max => GuideQuality::Max,
                    },
                    satisfy_tolerances: o.satisfy_tolerances,
                    tolerances: GuideTolerances {
                        distance_mm: o.distance_tolerance_mm,
                        angle_deg: o.angle_tolerance_deg,
                    },
                    protected_continuity: protected,
                };
                let guide_failure = |e| match &e {
                    GuideFitError::Tolerance {
                        guide,
                        distance_bound_mm,
                        tangent_angle_deg,
                        distance_target_mm,
                        angle_target_deg,
                    } => {
                        let id = o
                            .guides
                            .get(*guide)
                            .map(|g| g.source_id.as_str())
                            .or_else(|| {
                                o.projected_guides
                                    .get(guide.saturating_sub(o.guides.len()))
                                    .map(|g| g.source_id.as_str())
                            })
                            .unwrap_or("guide");
                        if distance_bound_mm > distance_target_mm {
                            Failure::tolerance(id, *distance_bound_mm, *distance_target_mm, "mm")
                        } else {
                            Failure::tolerance(id, *tangent_angle_deg, *angle_target_deg, "degree")
                        }
                    }
                    GuideFitError::Unsupported { .. } => Failure::unsupported(format!("{e:?}")),
                    GuideFitError::Conflict {
                        guide_a,
                        max_gap_mm,
                        target_mm,
                        ..
                    } => Failure::tolerance(
                        o.guides
                            .get(*guide_a)
                            .map(|g| g.source_id.as_str())
                            .or_else(|| {
                                o.projected_guides
                                    .get(guide_a.saturating_sub(o.guides.len()))
                                    .map(|g| g.source_id.as_str())
                            })
                            .unwrap_or("guide"),
                        *max_gap_mm,
                        *target_mm,
                        "mm",
                    ),
                    _ => Failure::kernel(e),
                };
                if o.projected_guides.is_empty() {
                    let fit = fit_surface_guides(&p.surface, &guides, o.normal_direction, options)
                        .map_err(guide_failure)?;
                    p = fit.patch;
                    for (g, r) in o.guides.iter().zip(fit.guides) {
                        guide_evidence.push(GuideEvidence {
                            source_id: g.source_id.clone(),
                            direction: g.direction,
                            fixed: r.fixed,
                            span: r.span,
                            reverse: r.reverse,
                            max_distance_bound_mm: r.max_distance_bound_mm,
                            max_sample_distance_mm: r.max_sample_distance_mm,
                            max_sample_tangent_angle_deg: r.max_sample_tangent_angle_deg,
                            stations: r.stations,
                        });
                    }
                } else {
                    let native = o
                        .projected_guides
                        .iter()
                        .map(|g| g.curve.native())
                        .collect::<Result<Vec<_>, _>>()?;
                    let refs = guides
                        .iter()
                        .copied()
                        .map(ChartGuide::Mapped)
                        .chain(native.iter().map(ChartGuide::Projected))
                        .collect::<Vec<_>>();
                    let fit =
                        fit_chart_surface_guides(&p.surface, &refs, o.normal_direction, options)
                            .map_err(guide_failure)?;
                    let chart = match fit.chart {
                        ProjectedChart::Affine => ProjectedChartEvidence::Affine,
                        ProjectedChart::TriangularQuadraticShear { coefficient } => {
                            ProjectedChartEvidence::TriangularQuadraticShear { coefficient }
                        }
                        ProjectedChart::TransposedQuadraticShear { coefficient } => {
                            ProjectedChartEvidence::TransposedQuadraticShear { coefficient }
                        }
                    };
                    p = fit.patch;
                    for r in fit.guides {
                        if let ChartGuidePlacement::Mapped {
                            fixed,
                            span,
                            reverse,
                            ..
                        } = r.placement
                        {
                            let g = o
                                .guides
                                .get(r.guide_index)
                                .ok_or_else(|| Failure::kernel("invalid mapped guide identity"))?;
                            guide_evidence.push(GuideEvidence {
                                source_id: g.source_id.clone(),
                                direction: g.direction,
                                fixed,
                                span,
                                reverse,
                                max_distance_bound_mm: r.max_distance_bound_mm,
                                max_sample_distance_mm: r.max_sample_distance_mm,
                                max_sample_tangent_angle_deg: r.max_sample_tangent_angle_deg,
                                stations: r.stations,
                            });
                            continue;
                        }
                        let local_index = r
                            .guide_index
                            .checked_sub(o.guides.len())
                            .ok_or_else(|| Failure::kernel("invalid projected guide placement"))?;
                        let g = o
                            .projected_guides
                            .get(local_index)
                            .ok_or_else(|| Failure::kernel("invalid projected guide identity"))?;
                        projected_guide_evidence.push(ProjectedGuideEvidence {
                            chart,
                            source_id: g.source_id.clone(),
                            guide_index: local_index,
                            uv_degree: r.uv_degree,
                            uv_knots: r.uv_knots,
                            uv_poles: r.uv_poles,
                            uv_weights: r.uv_weights,
                            min_composed_denominator: r.min_composed_denominator,
                            source_domain: r.source_domain,
                            max_distance_bound_mm: r.max_distance_bound_mm,
                            max_sample_distance_mm: r.max_sample_distance_mm,
                            max_sample_tangent_angle_deg: r.max_sample_tangent_angle_deg,
                            stations: r.stations,
                            closed: r.closed,
                            spans: r
                                .spans
                                .into_iter()
                                .map(|s| ProjectedGuideSpanEvidence {
                                    source_domain: s.source_domain,
                                    uv_degree: s.uv_degree,
                                    uv_poles: s.uv_poles,
                                    uv_weights: s.uv_weights,
                                    min_composed_denominator: s.min_composed_denominator,
                                    max_distance_bound_mm: s.max_distance_bound_mm,
                                    max_sample_distance_mm: s.max_sample_distance_mm,
                                    max_sample_tangent_angle_deg: s.max_sample_tangent_angle_deg,
                                    stations: s.stations,
                                })
                                .collect(),
                        });
                    }
                }
                // Protected native perimeter derivatives are retained by the guide solver.
                warnings.push("Guide fitting retains seed edge derivatives through each requested continuity order; final neighbors independently resampled.".into());
            }
            for i in 0..curves.len() {
                reports[i].segments.push(grid(
                    0,
                    sides[i],
                    &p.surface,
                    curves[i].axis().domain(),
                    rev[i],
                ));
            }
            vec![native_patch(&p)]
        }
        FillMethod::ClosedLoop if has_neighbors || !o.spoke_continuity.is_empty() => {
            let n = curves.len();
            let fill = if has_neighbors {
                fill_curved_projected_n_sided(&curves, o.normal_direction)
            } else {
                fill_n_sided(&curves, o.normal_direction)
            }
            .map_err(Failure::kernel)?;
            let mut native_surfaces = Vec::with_capacity(req.boundaries.len());
            let mut trimmed_regions = Vec::with_capacity(req.boundaries.len());
            for b in &req.boundaries {
                match &b.neighbor {
                    Some(NeighborData::Grid { surface, .. }) => {
                        native_surfaces.push(Some(surface.native()?));
                        trimmed_regions.push(None);
                    }
                    Some(NeighborData::Trimmed { surface, rings, .. }) => {
                        let mut loops = rings
                            .iter()
                            .map(|a| {
                                a.iter()
                                    .map(TrimArcData::native)
                                    .collect::<Result<Vec<_>, _>>()
                            })
                            .collect::<Result<Vec<_>, _>>()?;
                        if loops.is_empty() {
                            return Err(Failure::invalid("trimmed neighbor requires outer ring"));
                        }
                        let outer = loops.remove(0);
                        trimmed_regions.push(Some(
                            FreeTrimRegion::new(surface.native()?, outer, loops)
                                .map_err(Failure::kernel)?,
                        ));
                        native_surfaces.push(None);
                    }
                    None => {
                        native_surfaces.push(None);
                        trimmed_regions.push(None);
                    }
                }
            }
            let mut matches = Vec::new();
            let mut trim_matches = Vec::new();
            for (i, b) in req.boundaries.iter().enumerate() {
                if let Some(NeighborData::Grid {
                    edge,
                    native_span,
                    reverse,
                    mapping,
                    ..
                }) = &b.neighbor
                {
                    if !mapping.infer_corner_map && mapping.shear != [0.; 2] {
                        return Err(Failure::unsupported(
                            "N-sided half-span shear requires explicit local map",
                        ));
                    }
                    let mut m = FanEdgeMatch::from_single_neighbor(
                        i,
                        native_surfaces[i]
                            .as_ref()
                            .ok_or_else(|| Failure::kernel("missing fan neighbor"))?,
                        (*edge).into(),
                        *native_span,
                        *reverse,
                        b.continuity.order(),
                    )
                    .map_err(Failure::kernel)?;
                    for (h, half) in m.halves.iter_mut().enumerate() {
                        half.widths = mapping.widths;
                        half.map = mapping.transverse();
                        if mapping.infer_corner_map && b.continuity != Continuity::G0 {
                            let patch = (i + h) % n;
                            let side = if h == 0 {
                                GridSide::VMin
                            } else {
                                GridSide::UMin
                            };
                            let inferred = infer_edge_match_map(
                                &fill.patches[patch].surface,
                                *half,
                                [true, false],
                            )
                            .map_err(|e| infer_failure(&b.source_id, e))?;
                            half.map = inferred.map;
                            half.shear = inferred.shear;
                            reports[i]
                                .inferred_neighbor_maps
                                .push(inferred_evidence(&inferred, patch, side));
                        }
                    }
                    matches.push(m);
                } else if let Some(NeighborData::Trimmed {
                    ring,
                    arc,
                    native_span,
                    reverse,
                    uv_offset,
                    mapping,
                    ..
                }) = &b.neighbor
                {
                    let mut m = FanTrimEdgeMatch::from_single_neighbor(
                        i,
                        trimmed_regions[i]
                            .as_ref()
                            .ok_or_else(|| Failure::kernel("missing fan trim"))?,
                        *ring,
                        *arc,
                        *native_span,
                        *reverse,
                        b.continuity.order(),
                        *uv_offset,
                    )
                    .map_err(Failure::kernel)?;
                    for (h, half) in m.halves.iter_mut().enumerate() {
                        half.widths = mapping.widths;
                        half.map = mapping.transverse();
                        half.shear = mapping.shear;
                        if mapping.infer_corner_map && half.order > 0 {
                            let strip = match trim_edge_strip(
                                half.neighbor,
                                half.ring,
                                half.arc,
                                half.span,
                                half.uv_offset,
                            ) {
                                Ok(x) => x,
                                Err(TrimMatchError::Unsupported(
                                    TrimStripIssue::OutsideSingleKnotCell,
                                )) => trim_edge_jet_strip(
                                    half.neighbor,
                                    half.ring,
                                    half.arc,
                                    half.span,
                                    half.uv_offset,
                                    half.order,
                                )
                                .map_err(Failure::kernel)?,
                                Err(e) => {
                                    return Err(Failure::unsupported(format!(
                                        "fan trim map: {e:?}"
                                    )))
                                }
                            };
                            let patch = (i + h) % n;
                            let side = if h == 0 {
                                GridSide::VMin
                            } else {
                                GridSide::UMin
                            };
                            let mut equivalent = EdgeMatch::new(
                                half.candidate_edge,
                                &strip,
                                Edge::VMin,
                                half.span,
                                half.reverse,
                                half.order,
                            );
                            equivalent.widths = half.widths;
                            let inferred = infer_edge_match_map(
                                &fill.patches[patch].surface,
                                equivalent,
                                [true, false],
                            )
                            .map_err(|e| infer_failure(&b.source_id, e))?;
                            half.map = inferred.map;
                            half.shear = inferred.shear;
                            reports[i]
                                .inferred_neighbor_maps
                                .push(inferred_evidence(&inferred, patch, side));
                        }
                    }
                    trim_matches.push(m);
                }
            }
            let spoke_orders = if o.spoke_continuity.is_empty() {
                vec![1; n]
            } else {
                o.spoke_continuity.iter().map(|c| c.order()).collect()
            };
            let fan_failure = |e: FanMatchError| match &e {
                FanMatchError::BoundaryGap {
                    boundary, gap_mm, ..
                } => Failure::tolerance(
                    reports
                        .get(*boundary)
                        .map(|r| r.source_id.as_str())
                        .unwrap_or("fan-edge"),
                    *gap_mm,
                    1e-8,
                    "mm",
                ),
                FanMatchError::Residual {
                    boundary,
                    gap_mm,
                    normal_angle_deg,
                    shape_operator_gap,
                    ..
                } => {
                    let id = boundary
                        .and_then(|i| reports.get(i))
                        .map(|r| r.source_id.as_str())
                        .unwrap_or("fan-spoke");
                    if *gap_mm > 1e-8 {
                        Failure::tolerance(id, *gap_mm, 1e-8, "mm")
                    } else if let Some(a) = normal_angle_deg.filter(|&a| a > 0.1) {
                        Failure::tolerance(id, a, 0.1, "degree")
                    } else if let Some(c) = shape_operator_gap.filter(|&c| c > 1e-7) {
                        Failure::tolerance(id, c, 1e-7, "1/mm")
                    } else {
                        Failure::kernel(e)
                    }
                }
                FanMatchError::CornerConflict {
                    boundary_a,
                    boundary_b,
                    source_gap,
                    unavoidable_gap,
                    curvature,
                } => {
                    let left = reports[*boundary_a].source_id.as_str();
                    let right = reports[*boundary_b].source_id.as_str();
                    let (target, unit) = if *curvature {
                        (1e-7, "1/mm")
                    } else {
                        (0.1, "degree")
                    };
                    let mut fail = Failure::tolerance(left, *unavoidable_gap, target, unit);
                    fail.message=format!("Incompatible fan corner {left}/{right}: source gap {source_gap:.6e} {unit}; unavoidable endpoint residual {unavoidable_gap:.6e} {unit}.");
                    fail
                }
                FanMatchError::Unsupported { .. } => Failure::unsupported(format!("{e:?}")),
                _ => Failure::kernel(e),
            };
            let (patches, spokes) = if trim_matches.is_empty() {
                let fit =
                    match_corner_fan_neighbors(&fill, &matches, &spoke_orders, o.normal_direction)
                        .map_err(fan_failure)?;
                (fit.patches, fit.spokes)
            } else {
                let fit = match_corner_fan_mixed_neighbors(
                    &fill,
                    &matches,
                    &trim_matches,
                    &spoke_orders,
                    o.normal_direction,
                )
                .map_err(|e| match e {
                    FanTrimMatchError::Fan(cause) => fan_failure(cause),
                    FanTrimMatchError::Unsupported { .. } => Failure::unsupported(format!("{e:?}")),
                    FanTrimMatchError::MidpointConflict {
                        boundary,
                        gap_mm,
                        normal_angle_deg,
                        shape_operator_gap,
                    } => {
                        let id = &reports[boundary].source_id;
                        if gap_mm > 1e-8 {
                            Failure::tolerance(id, gap_mm, 1e-8, "mm")
                        } else if let Some(a) = normal_angle_deg.filter(|a| *a > 0.1) {
                            Failure::tolerance(id, a, 0.1, "degree")
                        } else if let Some(c) = shape_operator_gap.filter(|c| *c > 1e-7) {
                            Failure::tolerance(id, c, 1e-7, "1/mm")
                        } else {
                            Failure::kernel(e)
                        }
                    }
                    _ => Failure::kernel(e),
                })?;
                for r in fit.trimmed_edges {
                    reports[r.boundary_index].used_auxiliary_jet_strip =
                        r.halves.iter().any(|h| h.used_auxiliary_jet_strip);
                    for (i, h) in r.halves.iter().enumerate() {
                        let side = match h.candidate_edge {
                            Edge::VMin => GridSide::VMin,
                            Edge::UMin => GridSide::UMin,
                            _ => return Err(Failure::kernel("invalid native fan trim half side")),
                        };
                        reports[r.boundary_index]
                            .fan_trim_halves
                            .push(FanTrimHalfEvidence {
                                patch: (r.boundary_index + i) % n,
                                side,
                                ring: h.ring,
                                arc: h.arc,
                                neighbor_span: h.neighbor_span,
                                reverse: h.reverse,
                                requested_order: h.requested_order,
                                max_gap_mm: h.max_gap_mm,
                                max_normal_angle_deg: h.max_normal_angle_deg,
                                max_shape_operator_gap: h.max_shape_operator_gap,
                                stations: h.stations,
                                used_auxiliary_jet_strip: h.used_auxiliary_jet_strip,
                            });
                    }
                }
                (fit.patches, fit.spokes)
            };

            for i in 0..n {
                let span = curves[i].axis().domain();
                let mid = fill.split_parameters[i];
                reports[i].segments.push(grid(
                    i,
                    GridSide::VMin,
                    &patches[i].surface,
                    [span[0], mid],
                    false,
                ));
                let j = (i + 1) % n;
                reports[i].segments.push(grid(
                    j,
                    GridSide::UMin,
                    &patches[j].surface,
                    [mid, span[1]],
                    true,
                ));
            }
            for s in &spokes {
                if o.satisfy_tolerances && s.max_gap_mm > o.distance_tolerance_mm {
                    return Err(Failure::tolerance(
                        "fan-spoke",
                        s.max_gap_mm,
                        o.distance_tolerance_mm,
                        "mm",
                    ));
                }
                if o.satisfy_tolerances
                    && s.max_normal_angle_deg
                        .is_some_and(|x| x > o.angle_tolerance_deg)
                {
                    return Err(Failure::tolerance(
                        "fan-spoke",
                        s.max_normal_angle_deg.unwrap(),
                        o.angle_tolerance_deg,
                        "degree",
                    ));
                }
                fan_joins.push(FanJoinEvidence {
                    spoke_index: s.spoke_index,
                    sides: [
                        (s.spoke_index, GridSide::UMax),
                        ((s.spoke_index + 1) % n, GridSide::VMax),
                    ],
                    requested_order: s.requested_order,
                    max_gap_mm: s.max_gap_mm,
                    max_normal_angle_deg: s.max_normal_angle_deg,
                    max_shape_operator_gap: s.max_shape_operator_gap,
                    stations: s.stations,
                });
            }
            warnings.push("One joint corner-fan solve; original boundary segments and each requested spoke checked independently.".into());
            patches.iter().map(native_patch).collect()
        }
        FillMethod::ClosedLoop => {
            let count = curves.len();
            let closure =
                close_boundary_loop(&curves, o.normal_direction).map_err(Failure::kernel)?;
            let layout = if o.quad_sided {
                closure
                    .alternatives
                    .first()
                    .ok_or_else(|| Failure::unsupported("no admitted reduced-quad alternative"))?
            } else {
                &closure.base
            };
            for region in &layout.regions {
                let n = region.vertices.len();
                for j in 0..n {
                    let i = region.vertices[j];
                    if region.vertices[(j + 1) % n] != (i + 1) % count {
                        continue;
                    }
                    let span = curves[i].axis().domain();
                    if layout.kind == QuadLayoutKind::DiagonalQuads {
                        let side = [
                            GridSide::VMin,
                            GridSide::UMax,
                            GridSide::VMax,
                            GridSide::UMin,
                        ][j];
                        let patch = region.first_patch;
                        reports[i].segments.push(grid(
                            patch,
                            side,
                            &layout.patches[patch].surface,
                            span,
                            j >= 2,
                        ));
                    } else {
                        let mid = interp(span, 0.5);
                        let a = region.first_patch + j;
                        let b = region.first_patch + (j + 1) % n;
                        reports[i].segments.push(grid(
                            a,
                            GridSide::VMin,
                            &layout.patches[a].surface,
                            [span[0], mid],
                            false,
                        ));
                        reports[i].segments.push(grid(
                            b,
                            GridSide::UMin,
                            &layout.patches[b].surface,
                            [mid, span[1]],
                            true,
                        ));
                    }
                }
            }
            warnings
                .push("Base/quad closure has G0 internal joins; no general fairness claim.".into());
            layout.patches.iter().map(native_patch).collect()
        }
        FillMethod::SpatialLoop => {
            let plane = o
                .plane
                .ok_or_else(|| Failure::invalid("spatial_loop requires plane frame"))?;
            let center_uv = o
                .spatial_center_uv
                .ok_or_else(|| Failure::invalid("spatial_loop requires projected center"))?;
            let inner_scale = o
                .spatial_inner_scale
                .ok_or_else(|| Failure::invalid("spatial_loop requires inner scale"))?;
            let closure =
                fill_spatial_boundary_curves(&curves, plane.into(), center_uv, inner_scale)
                    .map_err(|e| match &e {
                        SpatialFillError::OpenLoop {
                            source_curve,
                            gap_mm,
                        }
                        | SpatialFillError::BoundaryResidual {
                            source_curve,
                            gap_mm,
                            ..
                        } => Failure::tolerance(
                            reports
                                .get(*source_curve)
                                .map(|r| r.source_id.as_str())
                                .unwrap_or("edge"),
                            *gap_mm,
                            if matches!(e, SpatialFillError::OpenLoop { .. }) {
                                0.0
                            } else {
                                1e-8
                            },
                            "mm",
                        ),
                        SpatialFillError::ProjectionNotRadial { .. }
                        | SpatialFillError::RegularityUnresolved { .. } => {
                            Failure::unsupported(format!("{e:?}"))
                        }
                        _ => Failure::kernel(e),
                    })?;
            let center_patch = closure.ring.len();
            let mut out = Vec::new();
            let mut joins = Vec::new();
            for (i, r) in closure.ring.iter().enumerate() {
                reports[r.source_curve_index].segments.push(grid(
                    i,
                    GridSide::VMin,
                    &r.patch.surface,
                    r.source_range,
                    false,
                ));
                out.push(native_patch(&r.patch));
                joins.push((i, r.center_trim_arc, r.center_trim_reversed));
            }
            let center = closure.center.surface();
            let guard = certify_rational_surface_normal(center, o.normal_direction)
                .map_err(Failure::kernel)?;
            out.push(PatchData {
                surface: SurfaceData::from_native(center),
                trim_arcs: closure
                    .center
                    .domain()
                    .curves()
                    .iter()
                    .map(TrimArcData::from_native)
                    .collect(),
                projected_normal_lower_bound: guard.lower_bound,
            });
            if o.satisfy_tolerances && closure.max_center_normal_angle_deg > o.angle_tolerance_deg {
                return Err(Failure::tolerance(
                    "spatial-cap",
                    closure.max_center_normal_angle_deg,
                    o.angle_tolerance_deg,
                    "degree",
                ));
            }
            if o.satisfy_tolerances && closure.max_internal_gap_mm > o.distance_tolerance_mm {
                return Err(Failure::tolerance(
                    "spatial-cap",
                    closure.max_internal_gap_mm,
                    o.distance_tolerance_mm,
                    "mm",
                ));
            }
            spatial_join = Some(SpatialJoinEvidence {
                ring_to_center_trim: joins,
                center_patch,
                max_internal_gap_mm: closure.max_internal_gap_mm,
                max_center_normal_angle_deg: closure.max_center_normal_angle_deg,
                max_center_shape_operator_gap: closure.max_center_shape_operator_gap,
            });
            warnings.push("Spatial closure certifies radial projection and ring-to-cap continuity; general ring seam fairness is not claimed.".into());
            out
        }
        FillMethod::ConcaveSpatialLoop => {
            let plane = o
                .plane
                .ok_or_else(|| Failure::invalid("concave_spatial_loop requires plane frame"))?;
            let scale = o.spatial_inner_scale.unwrap_or(0.4);
            let mut diagonal_g1 = Vec::new();
            let mut max_projected_gap_mm = None;
            let closure = if o.concave_diagonal_continuity != Continuity::G0 {
                let solve = if o.concave_diagonal_continuity == Continuity::G2 {
                    fill_g2_concave_spatial_boundary_curves
                } else {
                    fill_smooth_concave_spatial_boundary_curves
                };
                let fit = solve(&curves, plane.into(), scale).map_err(|e| match &e {
                    ConcaveSmoothError::Unsupported { .. } => {
                        Failure::unsupported(format!("{e:?}"))
                    }
                    ConcaveSmoothError::Residual {
                        gap_mm,
                        angle_deg,
                        shape_operator_gap,
                        ..
                    } => {
                        if *gap_mm > 1e-8 {
                            Failure::tolerance("spatial-diagonal", *gap_mm, 1e-8, "mm")
                        } else if *angle_deg > 0.1 {
                            Failure::tolerance("spatial-diagonal", *angle_deg, 0.1, "degree")
                        } else if *shape_operator_gap > 1e-7 {
                            Failure::tolerance("spatial-cap", *shape_operator_gap, 1e-7, "1/mm")
                        } else {
                            Failure::kernel(e)
                        }
                    }
                    _ => Failure::kernel(e),
                })?;
                max_projected_gap_mm = Some(fit.max_projected_gap_mm);
                for d in fit.diagonals {
                    if o.satisfy_tolerances && d.max_output_angle_deg > o.angle_tolerance_deg {
                        return Err(Failure::tolerance(
                            "spatial-diagonal",
                            d.max_output_angle_deg,
                            o.angle_tolerance_deg,
                            "degree",
                        ));
                    }
                    diagonal_g1.push(ConcaveDiagonalG1Evidence {
                        order: d.order,
                        max_input_shape_operator_gap: d.max_input_shape_operator_gap,
                        max_output_shape_operator_gap: d.max_output_shape_operator_gap,
                        vertices: d.vertices,
                        sides: d.sides,
                        max_input_angle_deg: d.max_input_angle_deg,
                        max_output_angle_deg: d.max_output_angle_deg,
                        max_gap_mm: d.max_gap_mm,
                        stations: d.stations,
                    });
                }
                fit.closure
            } else {
                fill_concave_spatial_boundary_curves(&curves, plane.into(), scale).map_err(|e| {
                    match &e {
                        ConcaveSpatialFillError::OpenLoop {
                            source_curve,
                            gap_mm,
                        }
                        | ConcaveSpatialFillError::BoundaryResidual {
                            source_curve,
                            gap_mm,
                            ..
                        } => Failure::tolerance(
                            reports
                                .get(*source_curve)
                                .map(|r| r.source_id.as_str())
                                .unwrap_or("edge"),
                            *gap_mm,
                            1e-8,
                            "mm",
                        ),
                        ConcaveSpatialFillError::DiagonalResidual { gap_mm, .. } => {
                            Failure::tolerance("region-diagonal", *gap_mm, 1e-8, "mm")
                        }
                        ConcaveSpatialFillError::ArcOutsideTriangle { .. }
                        | ConcaveSpatialFillError::RegionHullUnresolved { .. }
                        | ConcaveSpatialFillError::EarUnresolved { .. }
                        | ConcaveSpatialFillError::ProjectionNotSimple { .. } => {
                            Failure::unsupported(format!("{e:?}"))
                        }
                        _ => Failure::kernel(e),
                    }
                })?
            };
            let mut out = Vec::new();
            let mut regions = Vec::new();
            for region in &closure.regions {
                let base = out.len();
                let mut local_edges: [Vec<BoundarySegment>; 3] = std::array::from_fn(|_| vec![]);
                let mut joins = Vec::new();
                for (i, r) in region.closure.ring.iter().enumerate() {
                    let seg = grid(
                        base + i,
                        GridSide::VMin,
                        &r.patch.surface,
                        r.source_range,
                        false,
                    );
                    local_edges[r.source_curve_index].push(seg.clone());
                    if let SpatialRegionEdge::Boundary { source_curve, .. } =
                        region.edges[r.source_curve_index]
                    {
                        reports[source_curve].segments.push(seg);
                    }
                    joins.push((base + i, r.center_trim_arc, r.center_trim_reversed));
                    out.push(native_patch(&r.patch));
                }
                let center_patch = out.len();
                let center = region.closure.center.surface();
                let guard = certify_rational_surface_normal(center, o.normal_direction)
                    .map_err(Failure::kernel)?;
                out.push(PatchData {
                    surface: SurfaceData::from_native(center),
                    trim_arcs: region
                        .closure
                        .center
                        .domain()
                        .curves()
                        .iter()
                        .map(TrimArcData::from_native)
                        .collect(),
                    projected_normal_lower_bound: guard.lower_bound,
                });
                if o.satisfy_tolerances
                    && region.closure.max_center_normal_angle_deg > o.angle_tolerance_deg
                {
                    return Err(Failure::tolerance(
                        "spatial-region-cap",
                        region.closure.max_center_normal_angle_deg,
                        o.angle_tolerance_deg,
                        "degree",
                    ));
                }
                if o.satisfy_tolerances
                    && region.closure.max_internal_gap_mm > o.distance_tolerance_mm
                {
                    return Err(Failure::tolerance(
                        "spatial-region-cap",
                        region.closure.max_internal_gap_mm,
                        o.distance_tolerance_mm,
                        "mm",
                    ));
                }
                regions.push(ConcaveSpatialRegionEvidence {
                    vertices: region.vertices,
                    local_edges,
                    join: SpatialJoinEvidence {
                        ring_to_center_trim: joins,
                        center_patch,
                        max_internal_gap_mm: region.closure.max_internal_gap_mm,
                        max_center_normal_angle_deg: region.closure.max_center_normal_angle_deg,
                        max_center_shape_operator_gap: region.closure.max_center_shape_operator_gap,
                    },
                });
            }
            let diag = closure
                .diagonals
                .iter()
                .map(|d| ConcaveSpatialDiagonalEvidence {
                    vertices: d.vertices,
                    sides: d.sides,
                    max_gap_mm: d.max_gap_mm,
                    stations: d.stations,
                })
                .collect();
            if o.satisfy_tolerances && closure.max_diagonal_gap_mm > o.distance_tolerance_mm {
                return Err(Failure::tolerance(
                    "spatial-region-diagonal",
                    closure.max_diagonal_gap_mm,
                    o.distance_tolerance_mm,
                    "mm",
                ));
            }
            concave_spatial_join = Some(ConcaveSpatialEvidence {
                arc_vertices_mm: closure.arc_vertices_mm,
                regions,
                diagonals: diag,
                max_boundary_gap_mm: closure.max_boundary_gap_mm,
                max_diagonal_gap_mm: closure.max_diagonal_gap_mm,
                minimum_hull_margin_normalized: closure.minimum_hull_margin_normalized,
                diagonal_g1,
                max_projected_gap_mm,
            });
            warnings.push(match o.concave_diagonal_continuity { Continuity::G2 => "Concave diagonal G2 jointly verified; original cap joins preserved and radial spokes remain G0.".into(), Continuity::G1 => "Concave diagonal G1 jointly verified; original cap joins preserved and radial spokes remain G0.".into(), Continuity::G0 => "Concave spatial regions have checked G0 shared diagonals; higher internal continuity is not implied.".into()});
            out
        }
        FillMethod::PlanarLoop => {
            let plane = o
                .plane
                .ok_or_else(|| Failure::invalid("planar_loop requires plane frame"))?;
            let closure =
                fill_planar_boundary_curves(&curves, plane.into()).map_err(Failure::kernel)?;
            for (arc, (i, c)) in closure
                .source_curve_indices
                .iter()
                .zip(closure.arcs())
                .enumerate()
            {
                let span = c.axis().domain();
                reports[*i].segments.push(BoundarySegment {
                    source_span: span,
                    output: OutputLocation::Trim {
                        patch: 0,
                        arc,
                        native_span: span,
                    },
                });
            }
            let s = closure.surface();
            let guard =
                certify_rational_surface_normal(s, o.normal_direction).map_err(Failure::kernel)?;
            vec![PatchData {
                surface: SurfaceData::from_native(s),
                trim_arcs: closure
                    .arcs()
                    .iter()
                    .map(TrimArcData::from_native)
                    .collect(),
                projected_normal_lower_bound: guard.lower_bound,
            }]
        }
    };
    // Independent source-space validation of the actual serialized output control nets and trim curves.
    let native = patches
        .iter()
        .map(|p| p.surface.native())
        .collect::<Result<Vec<_>, _>>()?;
    let mut audit_budget = audit::AuditBudget::default();
    let mut incomplete_trim_crossing_audit = false;
    for (i, r) in reports.iter_mut().enumerate() {
        if r.segments.is_empty() {
            return Err(Failure::kernel("missing source mapping"));
        }
        r.segments
            .sort_by(|a, b| a.source_span[0].total_cmp(&b.source_span[0]));
        let mut end = curves[i].axis().domain()[0];
        for seg in &r.segments {
            if end != seg.source_span[0] || seg.source_span[1] <= end {
                return Err(Failure::kernel("noncovering source mapping"));
            }
            end = seg.source_span[1];
            let trim = match seg.output {
                OutputLocation::Trim { patch, arc, .. } => {
                    Some(patches[patch].trim_arcs[arc].native()?)
                }
                _ => None,
            };
            let source_map = audit::SpanMap {
                axis: curves[i].axis(),
                span: seg.source_span,
            };
            let (output_axis, output_span, output_controls) = match seg.output {
                OutputLocation::Grid {
                    patch,
                    side,
                    native_span,
                } => (
                    audit::grid_axis(&native[patch], side),
                    native_span,
                    native[patch].poles().len(),
                ),
                OutputLocation::Trim {
                    patch, native_span, ..
                } => (
                    trim.as_ref()
                        .ok_or_else(|| Failure::kernel("missing trim"))?
                        .axis(),
                    native_span,
                    native[patch].poles().len(),
                ),
            };
            let output_map = audit::SpanMap {
                axis: output_axis,
                span: output_span,
            };
            let stations = if let OutputLocation::Trim { patch, arc, .. } = seg.output {
                let events = audit_support::analyze(
                    trim.as_ref()
                        .ok_or_else(|| Failure::kernel("missing trim"))?,
                    &native[patch],
                    output_map,
                );
                incomplete_trim_crossing_audit |= !events.complete;
                r.support_knot_events_complete =
                    Some(r.support_knot_events_complete.unwrap_or(true) && events.complete);
                r.support_knot_events
                    .extend(events.events.into_iter().map(|event| SupportKnotEvidence {
                        source: SupportKnotLocation::OutputTrim { patch, arc },
                        selected_coincident_side: None,
                        event,
                    }));
                audit::stations_with_cuts(&[source_map, output_map], o.quality, &events.cuts)?
            } else {
                audit::stations(&[source_map, output_map], o.quality)?
            };
            audit::run(
                stations,
                &mut audit_budget,
                curves[i].poles().len() + output_controls,
                |station| {
                    let src = curves[i]
                        .jet_ordered(source_map.parameter(station), 0)
                        .map_err(Failure::kernel)?[0];
                    let dst = match seg.output {
                        OutputLocation::Grid { patch, side, .. } => {
                            let [u, v] = uv(&native[patch], side, output_map.parameter(station));
                            native[patch]
                                .jet_ordered(u, v, 0)
                                .map_err(Failure::kernel)?[0][0]
                        }
                        OutputLocation::Trim { patch, .. } => trim
                            .as_ref()
                            .ok_or_else(|| Failure::kernel("missing trim"))?
                            .lifted_jet(&native[patch], output_map.parameter(station))
                            .map_err(Failure::kernel)?[0],
                    };
                    let d = (src[0] - dst[0])
                        .hypot(src[1] - dst[1])
                        .hypot(src[2] - dst[2]);
                    if !d.is_finite() {
                        return Err(Failure::kernel("nonfinite residual"));
                    }
                    r.max_gap_mm = r.max_gap_mm.max(d);
                    r.sampled_stations += 1;
                    Ok(d / o.distance_tolerance_mm.min(1e-8))
                },
            )?;
        }
        if end != curves[i].axis().domain()[1] {
            return Err(Failure::kernel("incomplete source domain"));
        }
        if let Some(n) = &req.boundaries[i].neighbor {
            // The final surface (after guide shaping if requested) must independently
            // satisfy the original native neighbor geometry, not only the solver strip.
            let (face, edge, trim, span, reverse) = match n {
                NeighborData::Grid {
                    surface,
                    edge,
                    native_span,
                    reverse,
                    ..
                } => (surface.native()?, Some(*edge), None, *native_span, *reverse),
                NeighborData::Trimmed {
                    surface,
                    rings,
                    ring,
                    arc,
                    native_span,
                    reverse,
                    ..
                } => (
                    surface.native()?,
                    None,
                    Some(
                        rings
                            .get(*ring)
                            .and_then(|r| r.get(*arc))
                            .ok_or_else(|| Failure::invalid("trim source index"))?
                            .native()?,
                    ),
                    *native_span,
                    *reverse,
                ),
            };
            let trim_source = match n {
                NeighborData::Trimmed {
                    face_id,
                    ring,
                    arc,
                    uv_offset,
                    ..
                } => Some((face_id, *ring, *arc, *uv_offset)),
                _ => None,
            };
            let mut ngap = 0.0_f64;
            let mut angle = 0.0_f64;
            let mut shape = 0.0_f64;
            let order = r.requested_continuity.order();
            let original_domain = curves[i].axis().domain();
            for segment in &r.segments {
                let OutputLocation::Grid {
                    patch,
                    side,
                    native_span,
                } = segment.output
                else {
                    return Err(Failure::kernel("neighbor mapping requires grid output"));
                };
                let original_fraction = |t: f64| {
                    if t == original_domain[0] {
                        0.
                    } else if t == original_domain[1] {
                        1.
                    } else {
                        (t - original_domain[0]) / (original_domain[1] - original_domain[0])
                    }
                };
                let neighbor_span = segment.source_span.map(|t| {
                    let f = original_fraction(t);
                    interp(span, if reverse { 1. - f } else { f })
                });
                let neighbor_axis = match (edge, &trim) {
                    (Some(e), None) => audit::grid_axis(&face, e),
                    (None, Some(c)) => c.axis(),
                    _ => return Err(Failure::kernel("neighbor domain not mapped")),
                };
                let source_map = audit::SpanMap {
                    axis: curves[i].axis(),
                    span: segment.source_span,
                };
                let candidate_map = audit::SpanMap {
                    axis: audit::grid_axis(&native[patch], side),
                    span: native_span,
                };
                let neighbor_map = audit::SpanMap {
                    axis: neighbor_axis,
                    span: neighbor_span,
                };
                let support_events = trim
                    .as_ref()
                    .map(|c| audit_support::analyze(c, &face, neighbor_map));
                let stations =
                    if let Some(events) = &support_events {
                        let (face_id, ring, arc, offset) =
                            trim_source.ok_or(Failure::kernel("missing original trim identity"))?;
                        audit_support::require_sides(events, &face, order, Some(offset)).map_err(
                            |mut e| {
                                e.source_id = Some(r.source_id.clone());
                                e
                            },
                        )?;
                        incomplete_trim_crossing_audit |= !events.complete;
                        r.support_knot_events_complete =
                            Some(r.support_knot_events_complete.unwrap_or(true) && events.complete);
                        r.support_knot_events
                            .extend(events.events.iter().cloned().map(|event| {
                                SupportKnotEvidence {
                                    source: SupportKnotLocation::OriginalNeighbor {
                                        face_id: face_id.clone(),
                                        ring,
                                        arc,
                                    },
                                    selected_coincident_side: if order > 0
                                        && event.kind == SupportKnotEventKind::Coincident
                                    {
                                        SupportKnotSide::from_sign(offset[event.axis.index()])
                                    } else {
                                        None
                                    },
                                    event,
                                }
                            }));
                        audit::stations_with_cuts(
                            &[source_map, candidate_map, neighbor_map],
                            o.quality,
                            &events.cuts,
                        )?
                    } else {
                        audit::stations(&[source_map, candidate_map, neighbor_map], o.quality)?
                    };
                audit::run(
                    stations,
                    &mut audit_budget,
                    native[patch].poles().len() + face.poles().len(),
                    |station| {
                        let [u, v] = uv(
                            &native[patch],
                            side,
                            candidate_map.parameter_for_jet(station, order),
                        );
                        let t = neighbor_map.parameter_for_jet(station, order);
                        let [x, y] = match (edge, &trim) {
                            (Some(e), None) => uv(&face, e, t),
                            (None, Some(c)) => audit_support::source_uv(
                                c,
                                neighbor_map,
                                station,
                                order,
                                support_events.as_ref().ok_or(Failure::kernel(
                                    "missing original support event audit",
                                ))?,
                                trim_source.map(|(_, _, _, offset)| offset),
                            )?,
                            _ => return Err(Failure::kernel("neighbor domain not mapped")),
                        };
                        let a = native[patch]
                            .jet_ordered(u, v, order)
                            .map_err(Failure::kernel)?;
                        let b = face.jet_ordered(x, y, order).map_err(Failure::kernel)?;
                        let cross = |x: Point, y: Point| {
                            [
                                x[1] * y[2] - x[2] * y[1],
                                x[2] * y[0] - x[0] * y[2],
                                x[0] * y[1] - x[1] * y[0],
                            ]
                        };
                        let alignment = if order > 0
                            && cross(a[1][0], a[0][1])
                                .into_iter()
                                .zip(cross(b[1][0], b[0][1]))
                                .map(|(x, y)| x * y)
                                .sum::<f64>()
                                < 0.
                        {
                            NormalAlignment::Opposite
                        } else {
                            NormalAlignment::Same
                        };
                        let q =
                            compare_ordered(&a, &b, alignment, order).map_err(Failure::kernel)?;
                        ngap = ngap.max(q.position_gap_mm);
                        angle = angle.max(q.normal_angle_deg.unwrap_or(0.));
                        shape = shape.max(q.shape_operator_gap.unwrap_or(0.));
                        r.neighbor_sampled_stations += 1;
                        let angle_target = if o.satisfy_tolerances {
                            o.angle_tolerance_deg
                        } else {
                            0.1
                        };
                        Ok((q.position_gap_mm / o.distance_tolerance_mm.min(1e-8))
                            .max(q.normal_angle_deg.unwrap_or(0.) / angle_target)
                            .max(q.shape_operator_gap.unwrap_or(0.) / 1e-7))
                    },
                )?;
            }
            r.max_neighbor_gap_mm = Some(ngap);
            r.max_neighbor_normal_angle_deg = (order > 0).then_some(angle);
            r.max_neighbor_shape_operator_gap = (order > 1).then_some(shape);
            if shape > 1e-7 {
                return Err(Failure::tolerance(&r.source_id, shape, 1e-7, "1/mm"));
            }
        }
        // Even when satisfy_tolerances is false the original hard gates are never weakened.
        let distance = if o.satisfy_tolerances {
            o.distance_tolerance_mm.min(1e-8)
        } else {
            1e-8
        };
        let angle = if o.satisfy_tolerances {
            o.angle_tolerance_deg
        } else {
            0.1
        };
        let gap = r.max_gap_mm.max(r.max_neighbor_gap_mm.unwrap_or(0.));
        if gap > distance {
            return Err(Failure::tolerance(&r.source_id, gap, distance, "mm"));
        }
        if let Some(a) = r.max_neighbor_normal_angle_deg {
            if a > angle {
                return Err(Failure::tolerance(&r.source_id, a, angle, "degree"));
            }
        }
    }
    warnings.push("Boundary residuals are sampled evidence: native knot spans, one-sided adjacent stations, and bounded residual refinement; not a global continuity/deviation certificate.".into());
    if incomplete_trim_crossing_audit {
        warnings.push("Some nonlinear trim/support knot-line intersections could not be isolated; pcurve-knot and bounded sample evidence only, not complete support-crossing coverage.".into());
    }
    Ok(FillResult {
        schema_version: SCHEMA_VERSION,
        base_revision: req.base_revision.clone(),
        patches,
        boundaries: reports,
        warnings,
        guides: guide_evidence,
        projected_guides: projected_guide_evidence,
        spatial_join,
        concave_spatial_join,
        fan_joins,
        bridge_regularity,
    })
}

/// Same schema/geometry entrypoint as the typed desktop API.
pub fn fill_surface_json(input: &str) -> String {
    let result = if input.len() > MAX_JSON_BYTES {
        Err(Failure::invalid("JSON preview request too large"))
    } else {
        serde_json::from_str::<FillRequest>(input)
            .map_err(|e| Failure::invalid(format!("JSON schema: {e}")))
            .and_then(|req| fill_surface(&req))
    };
    let response = match result {
        Ok(result) => FillResponse::Success {
            result: Box::new(result),
        },
        Err(error) => FillResponse::Refused { error },
    };
    serde_json::to_string(&response).unwrap_or_else(|_|String::from(r#"{"status":"refused","error":{"code":"kernel_refusal","message":"response serialization failed","source_id":null,"observed":null,"target":null,"unit":null}}"#))
}

#[cfg(target_arch = "wasm32")]
#[wasm_bindgen::prelude::wasm_bindgen(js_name=fillSurfaceJson)]
pub fn fill_surface_wasm(input: &str) -> String {
    fill_surface_json(input)
}

mod preview_session;
pub use preview_session::{
    BatchCommitReceipt, BatchPreviewItem, BatchPreviewProposal, BoundaryPick, CommitReceipt,
    CommittedFill, MultiFaceBoundarySource, NativeCommittedPatch, NativeFaceSource,
    NativeLinkTarget, NativePatchId, NeighborFacePick, PreviewCommand, PreviewProposal,
    PreviewSession, SessionError, SessionSource, SourceSegmentLink,
};

mod approximation;
pub use approximation::{
    propose_corner_approximation, propose_corner_approximation_json, ApproximateEdgeResidual,
    CornerApproximationProposal, CornerApproximationResponse, CornerCurvatureLowerBound,
    CornerLowerBound,
};

mod audit;
mod audit_support;
pub use audit_support::{
    inspect_support_knot_events, SupportKnotAuditReport, SupportKnotAxis, SupportKnotEvent,
    SupportKnotEventKind, SupportKnotEvidence, SupportKnotLocation, SupportKnotSide,
    SupportKnotUnresolvedReason,
};

mod closed_trim_preview;
pub use closed_trim_preview::{
    preview_closed_trim_ring, preview_closed_trim_ring_json, ClosedTrimArcInput, ClosedTrimCapLink,
    ClosedTrimPreviewRequest, ClosedTrimPreviewResponse, ClosedTrimPreviewResult,
    ClosedTrimSegmentEvidence,
};

mod ranked_quad_preview;
pub use ranked_quad_preview::{
    preview_ranked_quads, preview_ranked_quads_json, RankedQuadBoundaryInput, RankedQuadCandidate,
    RankedQuadDiagonalEvidence, RankedQuadPreviewOptions, RankedQuadPreviewRequest,
    RankedQuadPreviewResponse, RankedQuadPreviewResult, RankedQuadRegionEvidence,
    RankedQuadSourceEvidence, RankedQuadSpokeEvidence,
};

mod spatial_holes_preview;
pub use spatial_holes_preview::{
    preview_spatial_holes, preview_spatial_holes_json, SpatialHoleCurveInput, SpatialHoleLoopInput,
    SpatialHoleProjectionData, SpatialHoleSourceMap, SpatialHolesPreviewRequest,
    SpatialHolesPreviewResponse, SpatialHolesPreviewResult,
};

pub use preview_session::{
    Native3dxClosedTrimCommand, Native3dxClosedTrimCommit, Native3dxCommand,
    Native3dxGraphWedgeCommand, Native3dxGraphWedgeCommit, Native3dxGraphWedgeRequest,
    Native3dxGraphWedgeResult, Native3dxLoopPick, Native3dxMultiLoopCommit, Native3dxOffsetCutSeam,
    Native3dxOffsetDerivedFaceLink, Native3dxOperation, Native3dxPreview, Native3dxQuadCommit,
    Native3dxRankedQuadCommand, Native3dxReceipt, Native3dxRequest, Native3dxResult,
    Native3dxSession, Native3dxSolidArc, Native3dxSolidFace, Native3dxSourceFaceLink,
    Native3dxSpatialHolesCommand, Native3dxVariableOffsetCommand, Native3dxVariableOffsetCommit,
    Native3dxVariableOffsetRequest, Native3dxVariableOffsetResult,
};

pub mod native_3dx_dispatch;

mod uniform_reverse;

mod free_bridge_map;
pub use free_bridge_map::{FreeBridgeMapEvidence, OriginalTrimBridgeEvidence};

mod mixed_network_guides_preview;
pub use mixed_network_guides_preview::*;
