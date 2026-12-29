//! Exact directional graph thickening and signed slab face offset.
//! Normal translation is admitted only for a provably axis-aligned
//! plane. A curved graph translation is never labeled a normal offset.
use super::{build_graph_slab, slab_partial::exact_add, EmbeddedGraphSlab, GraphSlabError};
use crate::{nurbs::Surface, Error};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GraphOffsetMode {
    /// Signed world displacement along the declared projection height
    /// axis. Not a surface-normal offset, even on a tilted plane.
    ProjectionAxis,
    /// Signed displacement along the positive projection height
    /// normal of an exactly constant-height plane, independent of
    /// the source parameter traversal orientation.
    AxisAlignedNormal,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GraphSlabOffsetSpec {
    pub lower_delta_mm: f64,
    pub upper_delta_mm: f64,
    pub mode: GraphOffsetMode,
}
#[derive(Clone, Debug, PartialEq)]
pub enum GraphSlabOffsetError {
    InvalidInput,
    UnsupportedSupport,
    UnsupportedNormal,
    InexactTranslation { upper: bool, pole: usize },
    Geometry(Error),
    Slab(GraphSlabError),
    UnprovedClearance,
}
impl From<Error> for GraphSlabOffsetError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl std::fmt::Display for GraphSlabOffsetError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "native graph slab offset: {self:?}")
    }
}
impl std::error::Error for GraphSlabOffsetError {}

#[derive(Clone, Debug, PartialEq)]
pub struct GraphSlabOffset {
    pub solid: EmbeddedGraphSlab,
    pub spec: GraphSlabOffsetSpec,
    pub projection_height_axis: usize,
    /// Positive certified vertical lower-upper gap throughout common
    /// projected domain, from existing Bernstein slab enclosure proof.
    pub vertical_gap_lower_bound_mm: f64,
    /// [lower,upper][projected axis] conservative bound on absolute
    /// physical graph partial derivatives throughout each source.
    pub max_height_gradient: [[f64; 2]; 2],
    /// Conservative Euclidean clearance between the two graph supports
    /// over their complete closed rectangular projected domains.
    /// Not distance to the connecting sidewalls, which share edges.
    pub support_clearance_lower_bound_mm: f64,
    /// Only returned for axis-aligned plane normal mode.
    pub normal_thickness_lower_bound_mm: Option<f64>,
}
type R<T> = Result<T, GraphSlabOffsetError>;
fn graph(s: &EmbeddedGraphSlab, upper: bool) -> R<&Surface> {
    let id = if upper {
        s.upper_face_id()
    } else {
        s.lower_face_id()
    };
    s.shell()
        .faces()
        .iter()
        .find(|f| f.id == id)
        .map(|f| f.region.surface())
        .ok_or(GraphSlabOffsetError::UnsupportedSupport)
}
fn valid_spec(axes: [usize; 3], s: GraphSlabOffsetSpec, t: f64) -> bool {
    axes.iter().all(|&i| i < 3)
        && axes[0] != axes[1]
        && axes[0] != axes[2]
        && axes[1] != axes[2]
        && s.lower_delta_mm.is_finite()
        && s.upper_delta_mm.is_finite()
        && t.is_finite()
        && 0. < t
        && t <= 0.01
}
fn translate(s: &Surface, axis: usize, offset: f64, upper: bool) -> R<Surface> {
    use GraphSlabOffsetError::*;
    if s.weights().iter().any(|w| *w != 1.)
        || [s.axes().0, s.axes().1]
            .iter()
            .any(|a| !(2..=6).contains(&a.degree()) || a.pole_count() != a.degree() + 1)
    {
        return Err(UnsupportedSupport);
    }
    let mut poles = s.poles().to_vec();
    for (i, p) in poles.iter_mut().enumerate() {
        p[axis] = exact_add(p[axis], offset).ok_or(InexactTranslation { upper, pole: i })?;
    }
    Ok(Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        poles,
        s.weights().to_vec(),
    )?)
}
fn slope_bounds(s: &Surface, axes: [usize; 3]) -> R<[f64; 2]> {
    use GraphSlabOffsetError::UnprovedClearance;
    let nu = s.axes().0.pole_count();
    let nv = s.axes().1.pole_count();
    let p = s.poles();
    let mut bound = [0.0_f64; 2];
    // For the already certified polynomial separable graph, derivative
    // terms along each axis share positive Bernstein bases with the
    // strictly monotone projection derivative. Their coefficient ratio
    // bounds the physical height derivative even for nonlinear projection.
    for (axis, bound) in bound.iter_mut().enumerate() {
        for j in 0..nv {
            for i in 0..nu {
                let k = j * nu + i;
                let q = if axis == 0 && i + 1 < nu {
                    p[k + 1]
                } else if axis == 1 && j + 1 < nv {
                    p[k + nu]
                } else {
                    continue;
                };
                let x = p[k];
                let den = (q[axes[axis]] - x[axes[axis]]).abs().next_down();
                if !den.is_finite() || den <= 1e-200 {
                    return Err(UnprovedClearance);
                }
                let dz = (q[axes[2]] - x[axes[2]]).abs();
                if !dz.is_finite() {
                    return Err(UnprovedClearance);
                }
                if q[axes[2]] != x[axes[2]] {
                    let ratio = (dz.next_up() / den).next_up();
                    if !ratio.is_finite() {
                        return Err(UnprovedClearance);
                    }
                    *bound = bound.max(ratio);
                }
            }
        }
    }
    Ok(bound)
}
fn make(
    lower: &Surface,
    upper: &Surface,
    axes: [usize; 3],
    spec: GraphSlabOffsetSpec,
    tolerance_mm: f64,
) -> R<GraphSlabOffset> {
    use GraphSlabOffsetError::*;
    if !valid_spec(axes, spec, tolerance_mm) {
        return Err(InvalidInput);
    }
    let z = axes[2];
    if spec.mode == GraphOffsetMode::AxisAlignedNormal
        && [lower, upper]
            .iter()
            .any(|s| s.poles().iter().any(|p| p[z] != s.poles()[0][z]))
    {
        return Err(UnsupportedNormal);
    }
    let l = translate(lower, z, spec.lower_delta_mm, false)?;
    let u = translate(upper, z, spec.upper_delta_mm, true)?;
    let solid = build_graph_slab(&l, &u, axes, tolerance_mm).map_err(Slab)?;
    let vertical_gap_lower_bound_mm = solid.minimum_height_gap_mm();
    let max_height_gradient = [slope_bounds(&l, axes)?, slope_bounds(&u, axes)?];
    // For any lower point P and upper point Q, g <= |height(Q)-height(P)|
    // + L*|projected(Q)-projected(P)|, using either original graph's
    // complete-domain Lipschitz bound (the smaller one is still valid).
    // Both component distances <= |P-Q|, so g/(1+L) is a conservative
    // positive clearance lower bound. L1 slope norm avoids a square-root
    // rounding dependency. All arithmetic is guarded outwards.
    let lip = max_height_gradient.map(|[a, b]| {
        if a == 0. && b == 0. {
            0.
        } else {
            (a + b).next_up()
        }
    });
    let denom = (1. + lip[0].min(lip[1])).next_up();
    let support_clearance_lower_bound_mm = (vertical_gap_lower_bound_mm / denom).next_down();
    if !denom.is_finite()
        || !support_clearance_lower_bound_mm.is_finite()
        || support_clearance_lower_bound_mm <= 0.
    {
        return Err(UnprovedClearance);
    }
    Ok(GraphSlabOffset {
        solid,
        spec,
        projection_height_axis: z,
        vertical_gap_lower_bound_mm,
        max_height_gradient,
        support_clearance_lower_bound_mm,
        normal_thickness_lower_bound_mm: (spec.mode == GraphOffsetMode::AxisAlignedNormal)
            .then_some(vertical_gap_lower_bound_mm),
    })
}

/// Create an actual positive-thickness closed native solid between
/// two exact signed translations of one polynomial graph support.
/// For a curved or tilted face use ProjectionAxis semantics. In true
/// plane normal mode only constant-height planes are admitted. Both
/// original native support parameter domains are retained; sidewalls
/// are generated exactly and independently proved by the graph slab.
pub fn shell_graph_surface(
    source: &Surface,
    axes: [usize; 3],
    spec: GraphSlabOffsetSpec,
    tolerance_mm: f64,
) -> R<GraphSlabOffset> {
    if spec.lower_delta_mm >= spec.upper_delta_mm {
        return Err(GraphSlabOffsetError::InvalidInput);
    }
    make(source, source, axes, spec, tolerance_mm)
}
/// Offset the lower and upper graph supports of an existing certified
/// slab by signed world height displacements, then build a new native
/// closed solid. Expansion, contraction and whole-solid directional
/// translation are admitted only if exact pole translation and positive
/// height separation are reproved; collapse or crossing is refused.
pub fn offset_graph_slab(
    source: &EmbeddedGraphSlab,
    spec: GraphSlabOffsetSpec,
    tolerance_mm: f64,
) -> R<GraphSlabOffset> {
    make(
        graph(source, false)?,
        graph(source, true)?,
        source.projection_axes(),
        spec,
        tolerance_mm,
    )
}
