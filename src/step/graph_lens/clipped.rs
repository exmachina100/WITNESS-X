//! Exact seven-face variable directional clipped offset STEP profile.
use super::super::{invalid, name, reference, Schema};
use super::fused::match_native_shell_profile;
use super::{write_graph_shell_profile, GraphLensStepExport, StepError, StepFile, StepShellFace};
use crate::{
    graph_lens::{
        build_variable_clipped_offset_shell, clipped_step_edge_poles, clipped_step_ring_ccw,
        infer_variable_clipped_step_spec, VariableClippedOffsetShell,
    },
    nurbs::Surface,
    sewing::NativeSewFace,
    trim::UvCurve,
    Error, Point,
};
use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct VariableClippedStepProvenance {
    /// Exact original graph and cut-side face entity IDs in the STEP file.
    pub original_graph_face: u64,
    pub original_cut_side_face: u64,
    /// The displaced graph face entity ID, independently checked on import.
    pub offset_graph_face: u64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct VariableClippedStepExport {
    pub exchange: GraphLensStepExport,
    /// Explicit provenance sidecar; no proprietary STEP records are used.
    pub provenance: VariableClippedStepProvenance,
}
#[derive(Clone, Debug, PartialEq)]
pub struct VariableClippedStepImport {
    pub solid: VariableClippedOffsetShell,
    pub provenance: VariableClippedStepProvenance,
    pub faces: BTreeMap<u64, u64>,
    pub edges: BTreeMap<u64, u64>,
    pub vertices: BTreeMap<u64, u64>,
    pub pcurves: BTreeMap<(u64, u64), u64>,
}
fn xyz(s: &Surface, c: &UvCurve) -> Result<Vec<Point>, StepError> {
    clipped_step_edge_poles(s, c).map_err(|_| Error::ConstraintViolation.into())
}
fn ccw(f: &NativeSewFace) -> Result<bool, StepError> {
    clipped_step_ring_ccw(f).map_err(|_| Error::ConstraintViolation.into())
}
impl StepFile {
    /// Independently recertify the actual parsed clipped offset shell. The
    /// caller supplies original graph/cut-side/offset face entity identities
    /// as explicit exchange provenance, not a claimed field, volume, or
    /// embedding certificate. The signed separable field is derived from
    /// exact parsed original and displaced caps; the cut is derived from
    /// the actual original side. All original records must match the fresh
    /// native reconstruction, including the exact 3D edge polynomials.
    pub fn variable_clipped_offset_solid(
        &self,
        id: u64,
        provenance: VariableClippedStepProvenance,
    ) -> Result<VariableClippedStepImport, StepError> {
        if self.schema() != Schema::Ap242 || self.length_scale_mm()? != 1. {
            return Err(invalid(id));
        }
        self.validate_dependencies(id)?;
        let args = self.entity(id)?.simple("MANIFOLD_SOLID_BREP", 2)?;
        name(&args[0], id)?;
        let shell = self.topological_shell(reference(&args[1], id)?)?;
        if !shell.is_closed()
            || shell.euler_characteristic() != 2
            || shell.genus() != 0
            || (
                shell.faces().len(),
                shell.edges().len(),
                shell.vertices().len(),
            ) != (7, 15, 10)
        {
            return Err(invalid(id));
        }
        let [a, b, c] = [
            provenance.original_graph_face,
            provenance.offset_graph_face,
            provenance.original_cut_side_face,
        ];
        if a == b || a == c || b == c {
            return Err(invalid(id));
        }
        let find = |id| {
            shell
                .faces()
                .iter()
                .find_map(|f| match f {
                    StepShellFace::Nurbs(n) if n.id() == id => Some(n.surface()),
                    _ => None,
                })
                .ok_or(invalid(id))
        };
        let original = find(a)?;
        let offset = find(b)?;
        let side = find(c)?;
        let spec = infer_variable_clipped_step_spec(original, offset, side, 1e-8)
            .map_err(|_| invalid(id))?;
        let solid =
            build_variable_clipped_offset_shell(original, side, spec).map_err(|_| invalid(id))?;
        let maps = match_native_shell_profile(self, id, &shell, solid.shell(), xyz, ccw)?;
        if maps.faces.get(&solid.original_graph_face_id()) != Some(&a)
            || maps.faces.get(&solid.offset_graph_face_id()) != Some(&b)
            || maps.faces.get(&solid.original_cut_side_face_id()) != Some(&c)
        {
            return Err(invalid(id));
        }
        Ok(VariableClippedStepImport {
            solid,
            provenance,
            faces: maps.faces,
            edges: maps.edges,
            vertices: maps.vertices,
            pcurves: maps.pcurves,
        })
    }
}
/// Standard AP242 MANIFOLD_SOLID_BREP: actual seven native support surfaces,
/// fifteen exact polynomial XYZ edges and thirty paired native UV pcurves.
/// No faceting or proxy. Reimport and independently prove the signed field,
/// variable enclosed volume and exact original native topology before return.
pub fn export_variable_clipped_offset(
    solid: &VariableClippedOffsetShell,
) -> Result<VariableClippedStepExport, StepError> {
    let exchange = write_graph_shell_profile(solid.shell(), "variable-clipped-offset", xyz, ccw)?;
    let provenance = VariableClippedStepProvenance {
        original_graph_face: exchange.faces[&solid.original_graph_face_id()],
        offset_graph_face: exchange.faces[&solid.offset_graph_face_id()],
        original_cut_side_face: exchange.faces[&solid.original_cut_side_face_id()],
    };
    let parsed = StepFile::parse(&exchange.text)?;
    let round = parsed.variable_clipped_offset_solid(exchange.solid_id, provenance)?;
    if round.solid.signed_displacement_coefficients_mm()
        != solid.signed_displacement_coefficients_mm()
        || round.solid.volume_bounds_mm3() != solid.volume_bounds_mm3()
        || round.solid.thickness_bounds_mm() != solid.thickness_bounds_mm()
    {
        return Err(Error::ConstraintViolation.into());
    }
    for f in solid.shell().faces() {
        let target = round
            .solid
            .shell()
            .faces()
            .iter()
            .find(|q| round.faces[&q.id] == exchange.faces[&f.id])
            .ok_or(Error::ConstraintViolation)?;
        if target.region != f.region || target.reversed != f.reversed {
            return Err(Error::ConstraintViolation.into());
        }
    }
    Ok(VariableClippedStepExport {
        exchange,
        provenance,
    })
}
