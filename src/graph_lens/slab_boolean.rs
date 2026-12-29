//! Regularized Boolean operations on actual six-face graph slabs with a
//! common exact normalized projected rectangle. Every positive output
//! interval is independently rebuilt with native side walls and certified.
use super::{
    boolean::{ordered_graph_spans, source},
    build_graph_slab, EmbeddedGraphSlab, GraphLensBooleanError, GraphLensBooleanOp,
    GraphLensSourceFace, GraphSlabError, Positive,
};
use crate::sewing::NativeSewFace;
#[derive(Clone, Debug, PartialEq)]
pub struct GraphSlabBooleanComponent {
    pub solid: EmbeddedGraphSlab,
    /// Exact original lower/upper graph support provenance. Derived side
    /// walls are regenerated from these supports, not persistent names.
    pub lower: GraphLensSourceFace,
    pub upper: GraphLensSourceFace,
}
#[derive(Clone, Debug, PartialEq)]
pub struct GraphSlabBooleanResult {
    /// Independent certified positive-volume closed six-face components,
    /// ordered in shared height coordinate. Never fused across point/edge
    /// contact with unsupported topology.
    pub components: Vec<GraphSlabBooleanComponent>,
    pub boundary_contact_possible: bool,
    pub volume_bounds_mm3: [f64; 2],
}
#[derive(Clone, Debug, PartialEq)]
pub enum GraphSlabBooleanError {
    InvalidInput,
    IncompatibleProjection,
    IndeterminateOrder {
        first: GraphLensSourceFace,
        second: GraphLensSourceFace,
    },
    Output(GraphSlabError),
    NumericRange,
}
impl From<GraphLensBooleanError> for GraphSlabBooleanError {
    fn from(e: GraphLensBooleanError) -> Self {
        match e {
            GraphLensBooleanError::IncompatibleProjection => Self::IncompatibleProjection,
            GraphLensBooleanError::IndeterminateOrder { first, second } => {
                Self::IndeterminateOrder { first, second }
            }
            _ => Self::InvalidInput,
        }
    }
}
fn face(s: &EmbeddedGraphSlab, upper: bool) -> Result<&NativeSewFace, GraphSlabBooleanError> {
    let id = if upper {
        s.upper_face_id()
    } else {
        s.lower_face_id()
    };
    s.shell()
        .faces()
        .iter()
        .find(|f| f.id == id)
        .ok_or(GraphSlabBooleanError::InvalidInput)
}

/// Regularized union, intersection and A-minus-B for certified graph slabs
/// with the same exact separable projected basis. The four lower/upper
/// height functions must be globally weakly ordered by their stored
/// Bernstein coefficients. Mixed-sign crossings refuse. An exactly
/// coincident interface can be removed; zero-volume intersections vanish.
/// Any positive result must satisfy the stricter six-face thickness proof
/// including every perimeter coefficient; if it does not, refuse the
/// entire operation instead of returning a partial or degenerately sewn
/// shape. No projection fitting, snapping or general B-rep claim.
pub fn graph_slab_boolean(
    a: &EmbeddedGraphSlab,
    b: &EmbeddedGraphSlab,
    op: GraphLensBooleanOp,
    tolerance_mm: f64,
) -> Result<GraphSlabBooleanResult, GraphSlabBooleanError> {
    use GraphSlabBooleanError::*;
    if !tolerance_mm.is_finite() || !(0. < tolerance_mm && tolerance_mm <= 0.01) {
        return Err(InvalidInput);
    }
    if a.projection_axes() != b.projection_axes() {
        return Err(IncompatibleProjection);
    }
    let faces = [
        face(a, false)?,
        face(a, true)?,
        face(b, false)?,
        face(b, true)?,
    ];
    let (spans, boundary_contact_possible) = ordered_graph_spans(faces, a.projection_axes(), op)?;
    let mut components = Vec::new();
    let mut total = Positive::exact(0.);
    for [lo, hi] in spans {
        let l = faces[lo].region.surface();
        let h = faces[hi].region.surface();
        let solid = build_graph_slab(l, h, a.projection_axes(), tolerance_mm).map_err(Output)?;
        let [l, h] = solid.volume_bounds_mm3();
        total = total.add(Positive { lo: l, hi: h });
        components.push(GraphSlabBooleanComponent {
            solid,
            lower: source(lo, faces[lo]),
            upper: source(hi, faces[hi]),
        });
    }
    if !total.lo.is_finite() || !total.hi.is_finite() || (!components.is_empty() && total.lo <= 0.)
    {
        return Err(NumericRange);
    }
    Ok(GraphSlabBooleanResult {
        components,
        boundary_contact_possible,
        volume_bounds_mm3: [total.lo, total.hi],
    })
}
