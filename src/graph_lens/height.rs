//! Protected native graph-lens surface design edit.
//! Move one interior polynomial control height on a certified solid;
//! retain exact boundary data and independently recertify the new body.
use super::{certify_graph_lens, EmbeddedGraphLens, GraphLensError};
use crate::{
    nurbs::Surface,
    sewing::{sew_closed_native_trim_shell, NativeSewError},
    trim::FreeTrimRegion,
    Error,
};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GraphLensHeightEdit {
    pub face_id: u64,
    /// Original native control-net column (u) and row (v).
    pub u: usize,
    pub v: usize,
    /// Signed displacement in mm along the certified graph's world height axis.
    pub displacement_mm: f64,
    /// Exact boundary data lock through order 0, 1 or 2, not a new seam fit.
    pub locked_order: usize,
    pub tolerance_mm: f64,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GraphLensHeightReport {
    pub face_id: u64,
    pub u: usize,
    pub v: usize,
    pub height_axis: usize,
    pub locked_order: usize,
    pub actual_displacement_mm: f64,
    pub changed: bool,
    pub before_volume_mm3: [f64; 2],
    pub after_volume_mm3: [f64; 2],
}
#[derive(Clone, Debug, PartialEq)]
pub struct GraphLensHeightResult {
    pub solid: EmbeddedGraphLens,
    pub report: GraphLensHeightReport,
}
#[derive(Clone, Debug, PartialEq)]
pub enum GraphLensHeightEditError {
    InvalidInput,
    UnknownFace(u64),
    LockedPole,
    NumericRange,
    Geometry(Error),
    Sewing(NativeSewError),
    Proof(GraphLensError),
    IdentityMismatch,
}
impl From<Error> for GraphLensHeightEditError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}

/// An immutable one-pole edit on the already embedded graph lens.
/// Equal constant weights and a single polynomial Bezier support are
/// enforced by its source certificate. For boundary derivative order k,
/// locking k+1 rows/columns of unchanged control positions makes the
/// edited basis coefficient and its first k derivatives vanish on all
/// four sides. With degree <=6, no interior pole can satisfy k=3 on
/// all edges; that request is explicitly unsupported.
pub fn edit_graph_lens_height(
    source: &EmbeddedGraphLens,
    edit: GraphLensHeightEdit,
) -> Result<GraphLensHeightResult, GraphLensHeightEditError> {
    use GraphLensHeightEditError::*;
    if edit.locked_order > 2
        || !edit.displacement_mm.is_finite()
        || edit.displacement_mm.abs() > 1000.
        || !edit.tolerance_mm.is_finite()
        || !(0. < edit.tolerance_mm && edit.tolerance_mm <= 0.01)
    {
        return Err(InvalidInput);
    }
    let f = source
        .shell()
        .faces()
        .iter()
        .find(|f| f.id == edit.face_id)
        .ok_or(UnknownFace(edit.face_id))?;
    let s = f.region.surface();
    let (u, v) = s.axes();
    let (nu, nv) = (u.pole_count(), v.pole_count());
    if edit.u >= nu || edit.v >= nv {
        return Err(InvalidInput);
    }
    let margin = edit.locked_order + 1;
    if edit.u < margin || edit.v < margin || edit.u + margin >= nu || edit.v + margin >= nv {
        return Err(LockedPole);
    }
    let h = source.projection_axes()[2];
    let k = edit.v * nu + edit.u;
    let mut poles = s.poles().to_vec();
    let old = poles[k][h];
    let new = old + edit.displacement_mm;
    let actual = new - old;
    if !new.is_finite() || !actual.is_finite() || actual.abs() > 1000. {
        return Err(NumericRange);
    }
    let before = source.volume_bounds_mm3();
    let mut report = GraphLensHeightReport {
        face_id: f.id,
        u: edit.u,
        v: edit.v,
        height_axis: h,
        locked_order: edit.locked_order,
        actual_displacement_mm: actual,
        changed: actual != 0.,
        before_volume_mm3: before,
        after_volume_mm3: before,
    };
    if actual == 0. {
        return Ok(GraphLensHeightResult {
            solid: source.clone(),
            report,
        });
    }
    poles[k][h] = new;
    let support = Surface::new(u.clone(), v.clone(), poles, s.weights().to_vec())?;
    let mut faces = source.shell().faces().to_vec();
    let target = faces
        .iter_mut()
        .find(|x| x.id == f.id)
        .ok_or(UnknownFace(f.id))?;
    target.region = FreeTrimRegion::new(support, f.region.loops()[0].clone(), vec![])?;
    let shell = sew_closed_native_trim_shell(&faces, edit.tolerance_mm).map_err(Sewing)?;
    let solid = certify_graph_lens(&shell, source.projection_axes()).map_err(Proof)?;
    if solid.lower_face_id() != source.lower_face_id()
        || solid.upper_face_id() != source.upper_face_id()
    {
        return Err(IdentityMismatch);
    }
    report.after_volume_mm3 = solid.volume_bounds_mm3();
    Ok(GraphLensHeightResult { solid, report })
}
