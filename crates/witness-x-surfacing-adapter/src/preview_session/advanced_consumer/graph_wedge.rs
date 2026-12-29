//! Native revision-safe creation of an embedded five-face graph wedge.
//! No implicit repair, operand swap, face restriction or downgrade.
use super::*;
use witness_x::graph_lens::{build_graph_wedge, EmbeddedGraphWedge};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Native3dxGraphWedgeCommand {
    pub lower_source_id: String,
    pub upper_source_id: String,
    pub projection_axes: [usize; 3],
    pub tolerance_mm: f64,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Native3dxGraphWedgeRequest {
    pub schema_version: u32,
    pub base_revision: String,
    pub command: Native3dxGraphWedgeCommand,
    pub lower: SurfaceData,
    pub upper: SurfaceData,
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Native3dxSourceFaceLink {
    pub source_id: String,
    pub native_face_id: u64,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Native3dxSolidArc {
    pub edge_id: u64,
    pub vertices: [u64; 2],
    pub pcurve: TrimArcData,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Native3dxSolidFace {
    pub native_face_id: u64,
    pub surface: SurfaceData,
    pub reversed: bool,
    pub outer_ring: Vec<Native3dxSolidArc>,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Native3dxGraphWedgeResult {
    pub schema_version: u32,
    pub base_revision: String,
    pub faces: Vec<Native3dxSolidFace>,
    pub source_links: [Native3dxSourceFaceLink; 2],
    pub edges: usize,
    pub vertices: usize,
    pub euler_characteristic: isize,
    pub genus: usize,
    pub collapsed_side: usize,
    pub volume_bounds_mm3: [f64; 2],
    pub enclosure_verified: bool,
}
#[derive(Clone, Debug, PartialEq)]
pub struct Native3dxGraphWedgeCommit {
    id: u64,
    request: Native3dxGraphWedgeRequest,
    result: Native3dxGraphWedgeResult,
    solid: EmbeddedGraphWedge,
}
impl Native3dxGraphWedgeCommit {
    pub fn id(&self) -> u64 {
        self.id
    }
    pub fn request(&self) -> &Native3dxGraphWedgeRequest {
        &self.request
    }
    pub fn result(&self) -> &Native3dxGraphWedgeResult {
        &self.result
    }
    pub fn solid(&self) -> &EmbeddedGraphWedge {
        &self.solid
    }
    pub fn links(&self) -> &[Native3dxSourceFaceLink; 2] {
        &self.result.source_links
    }
}
impl Native3dxSession {
    pub(super) fn original_face_surface(&self, id: &str) -> Result<SurfaceData, SessionError> {
        match self.registry.source(id)? {
            SessionSource::NativeFace(f) => Ok(f.surface.clone()),
            _ => Err(SessionError::WrongSourceKind(id.into())),
        }
    }
    pub(super) fn resolve_wedge(
        &self,
        command: &Native3dxGraphWedgeCommand,
    ) -> Result<Native3dxGraphWedgeRequest, SessionError> {
        if command.lower_source_id == command.upper_source_id {
            return Err(SessionError::DuplicateSourceId(
                command.lower_source_id.clone(),
            ));
        }
        Ok(Native3dxGraphWedgeRequest {
            schema_version: SCHEMA_VERSION,
            base_revision: self.revision_token(),
            lower: self.original_face_surface(&command.lower_source_id)?,
            upper: self.original_face_surface(&command.upper_source_id)?,
            command: command.clone(),
        })
    }
}
pub(super) fn solve_wedge(
    req: &Native3dxGraphWedgeRequest,
) -> Result<(EmbeddedGraphWedge, Native3dxGraphWedgeResult), SessionError> {
    let lower = req.lower.native().map_err(kernel_error)?;
    let upper = req.upper.native().map_err(kernel_error)?;
    let solid = build_graph_wedge(
        &lower,
        &upper,
        req.command.projection_axes,
        req.command.tolerance_mm,
    )
    .map_err(|e| kernel_error(Failure::invalid(format!("strict graph wedge: {e}"))))?;
    let shell = solid.shell();
    let volume = solid.volume_bounds_mm3();
    if !solid.enclosure_verified()
        || (
            shell.faces().len(),
            shell.edges().len(),
            shell.vertex_count(),
            shell.euler_characteristic(),
            shell.genus(),
        ) != (5, 9, 6, 2, 0)
        || !(volume[0].is_finite()
            && volume[1].is_finite()
            && volume[0] > 0.
            && volume[0] <= volume[1])
    {
        return Err(invalid_result("invalid native wedge certificate"));
    }
    let linked = [
        (solid.lower_face_id(), &lower, &req.command.lower_source_id),
        (solid.upper_face_id(), &upper, &req.command.upper_source_id),
    ];
    let source_links = linked.map(|(native_face_id, _, source_id)| Native3dxSourceFaceLink {
        native_face_id,
        source_id: source_id.clone(),
    });
    for (id, source, _) in linked {
        if shell
            .faces()
            .iter()
            .find(|f| f.id == id)
            .is_none_or(|f| f.region.surface() != source)
        {
            return Err(invalid_result(
                "native wedge changed original selected surface",
            ));
        }
    }
    let faces = snapshot_solid_faces(shell)?;
    let result = Native3dxGraphWedgeResult {
        schema_version: req.schema_version,
        base_revision: req.base_revision.clone(),
        faces,
        source_links,
        edges: shell.edges().len(),
        vertices: shell.vertex_count(),
        euler_characteristic: shell.euler_characteristic(),
        genus: shell.genus(),
        collapsed_side: solid.collapsed_side(),
        volume_bounds_mm3: volume,
        enclosure_verified: solid.enclosure_verified(),
    };
    Ok((solid, result))
}
pub(super) fn native_wedge(
    id: u64,
    req: &Native3dxGraphWedgeRequest,
    result: &Native3dxGraphWedgeResult,
) -> Result<Native3dxGraphWedgeCommit, SessionError> {
    let (solid, regenerated) = solve_wedge(req)?;
    if !exact_typed_eq(result, &regenerated)? {
        return Err(SessionError::ReplayMismatch);
    }
    Ok(Native3dxGraphWedgeCommit {
        id,
        request: req.clone(),
        result: regenerated,
        solid,
    })
}

pub(super) fn snapshot_solid_faces(
    shell: &witness_x::sewing::NativeTrimShell,
) -> Result<Vec<Native3dxSolidFace>, SessionError> {
    shell
        .faces()
        .iter()
        .map(|f| {
            let [ring] = f.region.loops() else {
                return Err(invalid_result("native solid unexpected ring count"));
            };
            if ring.len() != f.arcs.len() {
                return Err(invalid_result("native solid arc identity mismatch"));
            }
            Ok(Native3dxSolidFace {
                native_face_id: f.id,
                surface: SurfaceData::from_native(f.region.surface()),
                reversed: f.reversed,
                outer_ring: ring
                    .iter()
                    .zip(&f.arcs)
                    .map(|(pcurve, id)| Native3dxSolidArc {
                        edge_id: id.edge_id,
                        vertices: id.vertices,
                        pcurve: TrimArcData::from_native(pcurve),
                    })
                    .collect(),
            })
        })
        .collect::<Result<Vec<_>, SessionError>>()
}
