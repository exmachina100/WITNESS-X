//! Native variable directional clipped offset, not a normal offset.
//! Original graph and cut-side supports reselected by immutable IDs.
use super::*;
use witness_x::graph_lens::{
    build_variable_clipped_offset_shell, VariableClippedOffsetShell, VariableClippedOffsetSpec,
};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Native3dxVariableOffsetCommand {
    pub graph_source_id: String,
    pub cut_side_source_id: String,
    pub cut: f64,
    pub displacement_u_mm: [f64; 3],
    pub displacement_v_mm: [f64; 3],
    pub tolerance_mm: f64,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Native3dxVariableOffsetRequest {
    pub schema_version: u32,
    pub base_revision: String,
    pub command: Native3dxVariableOffsetCommand,
    pub graph: SurfaceData,
    pub cut_side: SurfaceData,
}
/// Generated face is a signed +Z displacement of the selected graph,
/// not an unchanged source mapping or a true surface-normal offset.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Native3dxOffsetDerivedFaceLink {
    pub graph_source_id: String,
    pub native_offset_face_id: u64,
}
/// Exact paired native UV trim curves. The upper cap pcurve is reversed
/// relative to the corresponding original side ring arc.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Native3dxOffsetCutSeam {
    pub cap_face_id: u64,
    pub cut_side_face_id: u64,
    pub native_edge_id: u64,
    pub cap_arc_index: usize,
    pub side_arc_index: usize,
    pub side_ring_reversed: bool,
    pub cap_pcurve: TrimArcData,
    pub side_pcurve: TrimArcData,
    pub lift_gap_bound_mm: f64,
    pub sampled_lift_gap_mm: f64,
    pub stations: usize,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Native3dxVariableOffsetResult {
    pub schema_version: u32,
    pub base_revision: String,
    pub faces: Vec<Native3dxSolidFace>,
    /// Both exact unchanged supports in graph/cut-side order.
    pub source_links: [Native3dxSourceFaceLink; 2],
    pub generated_offset: Native3dxOffsetDerivedFaceLink,
    pub cut_seams: [Native3dxOffsetCutSeam; 2],
    pub edges: usize,
    pub vertices: usize,
    pub euler_characteristic: isize,
    pub genus: usize,
    pub signed_displacement_mm: [[f64; 3]; 3],
    pub thickness_bounds_mm: [f64; 2],
    pub projected_area_mm2: f64,
    pub volume_bounds_mm3: [f64; 2],
    pub max_shell_lift_gap_bound_mm: f64,
    pub max_trace_correspondence_gap: f64,
    pub trace_correspondence_stations: usize,
    pub enclosure_verified: bool,
}
#[derive(Clone, Debug, PartialEq)]
pub struct Native3dxVariableOffsetCommit {
    id: u64,
    request: Native3dxVariableOffsetRequest,
    result: Native3dxVariableOffsetResult,
    solid: VariableClippedOffsetShell,
}
impl Native3dxVariableOffsetCommit {
    pub fn id(&self) -> u64 {
        self.id
    }
    pub fn request(&self) -> &Native3dxVariableOffsetRequest {
        &self.request
    }
    pub fn result(&self) -> &Native3dxVariableOffsetResult {
        &self.result
    }
    pub fn solid(&self) -> &VariableClippedOffsetShell {
        &self.solid
    }
    pub fn links(&self) -> &[Native3dxSourceFaceLink; 2] {
        &self.result.source_links
    }
}
impl Native3dxSession {
    pub(super) fn resolve_variable_offset(
        &self,
        command: &Native3dxVariableOffsetCommand,
    ) -> Result<Native3dxVariableOffsetRequest, SessionError> {
        if command.graph_source_id == command.cut_side_source_id {
            return Err(SessionError::DuplicateSourceId(
                command.graph_source_id.clone(),
            ));
        }
        Ok(Native3dxVariableOffsetRequest {
            schema_version: SCHEMA_VERSION,
            base_revision: self.revision_token(),
            graph: self.original_face_surface(&command.graph_source_id)?,
            cut_side: self.original_face_surface(&command.cut_side_source_id)?,
            command: command.clone(),
        })
    }
}
pub(super) fn solve_variable_offset(
    req: &Native3dxVariableOffsetRequest,
) -> Result<(VariableClippedOffsetShell, Native3dxVariableOffsetResult), SessionError> {
    let c = &req.command;
    let graph = req.graph.native().map_err(kernel_error)?;
    let side = req.cut_side.native().map_err(kernel_error)?;
    let solid = build_variable_clipped_offset_shell(
        &graph,
        &side,
        VariableClippedOffsetSpec {
            cut: c.cut,
            displacement_u_mm: c.displacement_u_mm,
            displacement_v_mm: c.displacement_v_mm,
            tolerance_mm: c.tolerance_mm,
        },
    )
    .map_err(|e| {
        kernel_error(Failure::invalid(format!(
            "strict variable clipped offset: {e}"
        )))
    })?;
    let shell = solid.shell();
    let volume = solid.volume_bounds_mm3();
    let thickness = solid.thickness_bounds_mm();
    let max_gap = shell
        .edges()
        .iter()
        .map(|e| e.evidence.lift_gap_bound_mm)
        .fold(0., f64::max);
    if !solid.enclosure_verified()
        || (
            shell.faces().len(),
            shell.edges().len(),
            shell.vertex_count(),
            shell.euler_characteristic(),
            shell.genus(),
        ) != (7, 15, 10, 2, 0)
        || !(volume[0].is_finite()
            && volume[1].is_finite()
            && volume[0] > 0.
            && volume[1] >= volume[0])
        || !(thickness[0].is_finite()
            && thickness[1].is_finite()
            && thickness[0] > 0.
            && thickness[1] > thickness[0])
        || !(solid.projected_area_mm2().is_finite() && solid.projected_area_mm2() > 0.)
        || shell.edges().iter().any(|e| {
            !e.evidence.lift_gap_bound_mm.is_finite()
                || e.evidence.lift_gap_bound_mm > c.tolerance_mm
        })
        || !(solid.max_trace_correspondence_gap.is_finite()
            && solid.max_trace_correspondence_gap <= 1e-7
            && solid.trace_correspondence_stations > 0)
    {
        return Err(invalid_result(
            "invalid variable clipped offset certificate",
        ));
    }
    let face = |id| {
        shell
            .faces()
            .iter()
            .find(|f| f.id == id)
            .ok_or_else(|| invalid_result("missing native variable offset face"))
    };
    let graph_id = solid.original_graph_face_id();
    let side_id = solid.original_cut_side_face_id();
    let offset_id = solid.offset_graph_face_id();
    if face(graph_id)?.region.surface() != &graph || face(side_id)?.region.surface() != &side {
        return Err(invalid_result(
            "variable offset changed selected original support",
        ));
    }
    let displaced = face(offset_id)?.region.surface();
    let displacement = solid.signed_displacement_coefficients_mm();
    if displaced.axes() != graph.axes()
        || displaced.weights() != graph.weights()
        || graph.poles().len() != 9
        || displaced.poles().len() != 9
    {
        return Err(invalid_result(
            "variable offset changed original control layout",
        ));
    }
    for (k, (a, b)) in graph.poles().iter().zip(displaced.poles()).enumerate() {
        let d = displacement[k / 3][k % 3];
        if a[..2] != b[..2]
            || b[2] - a[2] != d
            || d != c.displacement_u_mm[k % 3] + c.displacement_v_mm[k / 3]
        {
            return Err(invalid_result("variable offset coefficient provenance"));
        }
    }
    let cut = face(side_id)?;
    let mut links = Vec::with_capacity(2);
    for (i, seg) in solid.cut_seams.iter().enumerate() {
        let cap_id = if i == 0 { 1 } else { 2 };
        let cap = face(cap_id)?;
        let cap_arc = 2;
        let side_arc = if i == 0 { 0 } else { 2 };
        let edge = cap
            .arcs
            .get(cap_arc)
            .ok_or_else(|| invalid_result("missing cut cap arc"))?;
        let side_edge = cut
            .arcs
            .get(side_arc)
            .ok_or_else(|| invalid_result("missing cut side arc"))?;
        let side_pcurve = if i == 0 {
            seg.b.clone()
        } else {
            seg.b
                .reversed_bezier()
                .map_err(|_| invalid_result("cannot reverse exact upper cut arc"))?
        };
        if edge.edge_id != side_edge.edge_id
            || cap.region.loops()[0][cap_arc] != seg.a
            || cut.region.loops()[0][side_arc] != side_pcurve
        {
            return Err(invalid_result(
                "variable offset original seam mapping mismatch",
            ));
        }
        links.push(Native3dxOffsetCutSeam {
            cap_face_id: cap_id,
            cut_side_face_id: side_id,
            native_edge_id: edge.edge_id,
            cap_arc_index: cap_arc,
            side_arc_index: side_arc,
            side_ring_reversed: i != 0,
            cap_pcurve: TrimArcData::from_native(&seg.a),
            side_pcurve: TrimArcData::from_native(&seg.b),
            lift_gap_bound_mm: seg.evidence.lift_gap_bound_mm,
            sampled_lift_gap_mm: seg.evidence.max_sample_gap_mm,
            stations: seg.evidence.stations,
        });
    }
    let result = Native3dxVariableOffsetResult {
        schema_version: req.schema_version,
        base_revision: req.base_revision.clone(),
        faces: snapshot_solid_faces(shell)?,
        source_links: [
            Native3dxSourceFaceLink {
                source_id: c.graph_source_id.clone(),
                native_face_id: graph_id,
            },
            Native3dxSourceFaceLink {
                source_id: c.cut_side_source_id.clone(),
                native_face_id: side_id,
            },
        ],
        generated_offset: Native3dxOffsetDerivedFaceLink {
            graph_source_id: c.graph_source_id.clone(),
            native_offset_face_id: offset_id,
        },
        cut_seams: links
            .try_into()
            .map_err(|_| invalid_result("variable offset cut seam count"))?,
        edges: shell.edges().len(),
        vertices: shell.vertex_count(),
        euler_characteristic: shell.euler_characteristic(),
        genus: shell.genus(),
        signed_displacement_mm: displacement,
        thickness_bounds_mm: thickness,
        projected_area_mm2: solid.projected_area_mm2(),
        volume_bounds_mm3: volume,
        max_shell_lift_gap_bound_mm: max_gap,
        max_trace_correspondence_gap: solid.max_trace_correspondence_gap,
        trace_correspondence_stations: solid.trace_correspondence_stations,
        enclosure_verified: solid.enclosure_verified(),
    };
    Ok((solid, result))
}
pub(super) fn native_variable_offset(
    id: u64,
    req: &Native3dxVariableOffsetRequest,
    result: &Native3dxVariableOffsetResult,
) -> Result<Native3dxVariableOffsetCommit, SessionError> {
    let (solid, regenerated) = solve_variable_offset(req)?;
    if !exact_typed_eq(result, &regenerated)? {
        return Err(SessionError::ReplayMismatch);
    }
    Ok(Native3dxVariableOffsetCommit {
        id,
        request: req.clone(),
        result: regenerated,
        solid,
    })
}
