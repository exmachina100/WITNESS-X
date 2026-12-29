//! Native AP242 exchange of the actual five-face positive curved graph
//! wedge with two triangular regular planar trimmed faces.
use super::super::{invalid, name, reference, Schema};
use super::fused::match_native_shell;
use super::{
    full_rectangle, write_graph_shell, GraphLensStepExport, StepError, StepFile, StepShellFace,
};
use crate::{
    graph_lens::{
        build_graph_wedge, CrossingGraphSlabDifference, EmbeddedGraphWedge, GraphLensSourceFace,
        GraphSlabFootprint,
    },
    Error,
};
use std::collections::BTreeMap;

#[derive(Clone, Debug, PartialEq)]
pub struct GraphWedgeStepImport {
    pub solid: EmbeddedGraphWedge,
    pub faces: BTreeMap<u64, u64>,
    pub edges: BTreeMap<u64, u64>,
    pub vertices: BTreeMap<u64, u64>,
    pub pcurves: BTreeMap<(u64, u64), u64>,
}
#[derive(Clone, Debug, PartialEq)]
pub struct CrossingDifferenceWedgeStepExport {
    pub exchange: GraphLensStepExport,
    /// Original lower, upper source face identities on the input
    /// Boolean operands, and their corresponding STEP face identities.
    /// Explicit sidecar metadata; not proprietary STEP records.
    pub source_faces: [GraphLensSourceFace; 2],
    pub step_faces: [u64; 2],
    pub footprint: GraphSlabFootprint,
}
impl StepFile {
    /// Independently reconstruct the exact five-face graph wedge
    /// from its two original full-domain polynomial graph supports.
    /// Match every original STEP support, oriented UV trim curve,
    /// exact 3D edge polynomial, vertex and edge topology against the
    /// independently certified true native wedge. A regenerated or
    /// missing original triangular wall cannot silently be substituted.
    pub fn graph_wedge_solid(
        &self,
        id: u64,
        axes: [usize; 3],
    ) -> Result<GraphWedgeStepImport, StepError> {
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
            ) != (5, 9, 6)
        {
            return Err(invalid(id));
        }
        let mut graphs = Vec::new();
        for f in shell.faces() {
            let StepShellFace::Nurbs(n) = f else {
                return Err(invalid(f.id()));
            };
            let s = n.surface();
            let d = [s.axes().0.degree(), s.axes().1.degree()];
            if d.iter().all(|d| (2..=3).contains(d)) {
                if !full_rectangle(n) {
                    return Err(invalid(f.id()));
                }
                graphs.push(s);
            } else if d != [1, 1] {
                return Err(invalid(f.id()));
            }
        }
        let [a, b] = graphs.as_slice() else {
            return Err(invalid(id));
        };
        let solid = build_graph_wedge(a, b, axes, 1e-8)
            .or_else(|_| build_graph_wedge(b, a, axes, 1e-8))
            .map_err(|_| invalid(id))?;
        let maps = match_native_shell(self, id, &shell, solid.shell())?;
        Ok(GraphWedgeStepImport {
            solid,
            faces: maps.faces,
            edges: maps.edges,
            vertices: maps.vertices,
            pcurves: maps.pcurves,
        })
    }
}

/// Actual AP242 wedge shell, exact original polynomial 3D curves and
/// explicit polynomial UV pcurves on both original graph faces and
/// all three regular trimmed side planes. Independently reimport the
/// native wedge, including all original triangle/quad trim arcs,
/// orientation and geometry, before returning.
pub fn export_graph_wedge(solid: &EmbeddedGraphWedge) -> Result<GraphLensStepExport, StepError> {
    let exchange = write_graph_shell(solid.shell(), "wedge")?;
    let parsed = StepFile::parse(&exchange.text)?;
    let r = parsed.graph_wedge_solid(exchange.solid_id, solid.projection_axes())?;
    if r.solid.volume_bounds_mm3() != solid.volume_bounds_mm3() {
        return Err(Error::ConstraintViolation.into());
    }
    for f in solid.shell().faces() {
        let target = r
            .solid
            .shell()
            .faces()
            .iter()
            .find(|q| r.faces[&q.id] == exchange.faces[&f.id])
            .ok_or(Error::ConstraintViolation)?;
        if target.region != f.region || target.reversed != f.reversed {
            return Err(Error::ConstraintViolation.into());
        }
    }
    Ok(exchange)
}

/// Preserve the exact original Boolean support identities as explicit
/// provenance alongside the actual interoperable five-face native shell.
pub fn export_crossing_difference_wedge(
    source: &CrossingGraphSlabDifference,
) -> Result<CrossingDifferenceWedgeStepExport, StepError> {
    let exchange = export_graph_wedge(&source.solid)?;
    let step_faces = [
        exchange.faces[&source.solid.lower_face_id()],
        exchange.faces[&source.solid.upper_face_id()],
    ];
    Ok(CrossingDifferenceWedgeStepExport {
        exchange,
        source_faces: [source.lower, source.upper],
        step_faces,
        footprint: source.footprint,
    })
}
