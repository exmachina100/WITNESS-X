//! Canonical access to the additional strict native STEP geometry capabilities.
//! Explicit profiles prevent a rejected shape being silently admitted by a different algorithm.
use super::{StepError, StepFile};
use crate::{nurbs::Surface, step_compat as strict, Point};

pub use strict::{
    AnalyticSurface as StrictAnalyticSurface, ConvexSolid, ConvexSolidReport, CurvedNurbsFace,
    Edge as StrictEdge, ImportedPcurve, ImportedSurfaceCurve, NurbsFace as StrictNurbsFace,
    OrientedEdge as StrictOrientedEdge, PlanarFace as StrictPlanarFace,
    PlanarShellReport as StrictPlanarShellReport, SolidLocation, StepCurve as StrictStepCurve,
    Vertex as StrictVertex,
};

impl StepFile {
    /// Explicit stricter geometry admission view of the same immutable parsed records.
    /// The historical strict profile retains its 8 MiB file and 100000-list bounds,
    /// supported schema spellings, and header order. No second parsing or record copy.
    pub fn strict_profile(&self) -> Result<strict::StepFile, StepError> {
        if self.source_bytes > 8 * 1024 * 1024 || self.max_args > 100_000 {
            return Err(StepError::Limit);
        }
        if !self.strict_header {
            return Err(StepError::Syntax(0));
        }
        if self.schema == super::Schema::Ap203
            && self.schema_name.split_ascii_whitespace().next() != Some("CONFIG_CONTROL_DESIGN")
        {
            return Err(StepError::UnsupportedSchema);
        }
        Ok(strict::StepFile::from_shared(
            self.schema,
            self.entities.clone(),
        ))
    }

    /// Same canonical document, with the stricter explicit-F geometry admission.
    pub fn strict_surface(&self, id: u64) -> Result<Surface, StepError> {
        self.strict_profile()?
            .surface(id)
            .map_err(|e| e.canonical(id))
    }
    pub fn strict_curve(&self, id: u64) -> Result<StrictStepCurve, StepError> {
        self.strict_profile()?
            .curve(id)
            .map_err(|e| e.canonical(id))
    }
    pub fn strict_analytic_surface(&self, id: u64) -> Result<StrictAnalyticSurface, StepError> {
        self.strict_profile()?
            .analytic_surface(id)
            .map_err(|e| e.canonical(id))
    }
    pub fn strict_vertex(&self, id: u64) -> Result<StrictVertex, StepError> {
        self.strict_profile()?
            .vertex(id)
            .map_err(|e| e.canonical(id))
    }
    pub fn strict_edge(&self, id: u64) -> Result<StrictEdge, StepError> {
        self.strict_profile()?.edge(id).map_err(|e| e.canonical(id))
    }
    pub fn strict_oriented_edge(&self, id: u64) -> Result<StrictOrientedEdge, StepError> {
        self.strict_profile()?
            .oriented_edge(id)
            .map_err(|e| e.canonical(id))
    }
    pub fn strict_edge_loop(&self, id: u64) -> Result<Vec<StrictOrientedEdge>, StepError> {
        self.strict_profile()?
            .edge_loop(id)
            .map_err(|e| e.canonical(id))
    }
    pub fn strict_planar_face(&self, id: u64) -> Result<StrictPlanarFace, StepError> {
        self.strict_profile()?
            .planar_face(id)
            .map_err(|e| e.canonical(id))
    }
    pub fn strict_planar_shell(&self, id: u64) -> Result<StrictPlanarShellReport, StepError> {
        self.strict_profile()?
            .planar_shell(id)
            .map_err(|e| e.canonical(id))
    }
    pub fn strict_nurbs_face(&self, id: u64) -> Result<StrictNurbsFace, StepError> {
        self.strict_profile()?
            .nurbs_face(id)
            .map_err(|e| e.canonical(id))
    }
    /// Source weights in native [v][u] order, before normalization.
    pub fn raw_surface_weights(&self, id: u64) -> Result<Vec<f64>, StepError> {
        self.strict_profile()?
            .raw_surface_weights(id)
            .map_err(|e| e.canonical(id))
    }
    pub fn edge_curve_domain(&self, id: u64) -> Result<[f64; 2], StepError> {
        self.strict_profile()?
            .edge_curve_domain(id)
            .map_err(|e| e.canonical(id))
    }
    pub fn edge_point(&self, id: u64, t: f64) -> Result<Point, StepError> {
        self.strict_profile()?
            .edge_point(id, t)
            .map_err(|e| e.canonical(id))
    }
    pub fn oriented_edge_point(&self, id: u64, t: f64) -> Result<Point, StepError> {
        self.strict_profile()?
            .oriented_edge_point(id, t)
            .map_err(|e| e.canonical(id))
    }
    pub fn pcurve(&self, id: u64) -> Result<ImportedPcurve, StepError> {
        self.strict_profile()?
            .pcurve(id)
            .map_err(|e| e.canonical(id))
    }
    pub fn surface_curve(&self, id: u64) -> Result<ImportedSurfaceCurve, StepError> {
        self.strict_profile()?
            .surface_curve(id)
            .map_err(|e| e.canonical(id))
    }
    /// Existing bounded multi-span original-support profile, not arbitrary curved enclosure.
    pub fn curved_nurbs_face(&self, id: u64) -> Result<CurvedNurbsFace, StepError> {
        self.strict_profile()?
            .curved_nurbs_face(id)
            .map_err(|e| e.canonical(id))
    }
    /// Strict convex planar polygonal solid, not general B-rep solid admission.
    pub fn convex_solid(&self, id: u64) -> Result<ConvexSolid, StepError> {
        self.strict_profile()?
            .convex_solid(id)
            .map_err(|e| e.canonical(id))
    }
    pub fn export_source_surface(&self, id: u64) -> Result<String, StepError> {
        self.strict_profile()?
            .export_source_surface(id)
            .map_err(|e| e.canonical(id))
    }
    pub fn export_curved_face(&self, id: u64) -> Result<String, StepError> {
        self.strict_profile()?
            .export_curved_face(id)
            .map_err(|e| e.canonical(id))
    }
    pub fn export_convex_solid(&self, id: u64) -> Result<String, StepError> {
        self.strict_profile()?
            .export_convex_solid(id)
            .map_err(|e| e.canonical(id))
    }
}
