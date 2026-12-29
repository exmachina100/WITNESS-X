//! Embedded two-face curved ellipse lens and a bounded real slab
//! Boolean Difference, using the exact closed conic branch proof.
use super::{
    intersect_graph_ellipse, EmbeddedGraphSlab, GraphEllipseError, GraphEllipseSpec,
    GraphLensSourceFace, Positive,
};
use crate::{
    intersection::PairedPcurveLoop,
    nurbs::Surface,
    sewing::{
        sew_closed_native_trim_shell, NativeSewArc, NativeSewError, NativeSewFace, NativeTrimShell,
    },
};

#[derive(Clone, Debug, PartialEq)]
pub enum GraphEllipseLensError {
    InvalidInput,
    CommonLower,
    NonLensDifference,
    Ellipse(GraphEllipseError),
    Sewing(NativeSewError),
    NumericRange,
    Topology,
}
impl std::fmt::Display for GraphEllipseLensError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "native ellipse graph lens: {self:?}")
    }
}
impl std::error::Error for GraphEllipseLensError {}

#[derive(Clone, Debug, PartialEq)]
pub struct EmbeddedEllipseGraphLens {
    shell: NativeTrimShell,
    axes: [usize; 3],
    lower_source: GraphLensSourceFace,
    upper_source: GraphLensSourceFace,
    paired: PairedPcurveLoop,
    volume: [f64; 2],
}
impl EmbeddedEllipseGraphLens {
    pub fn shell(&self) -> &NativeTrimShell {
        &self.shell
    }
    /// Exact embedded graph/conic proof plus actual native manifold
    /// sewing; not an arbitrary sewn-shell enclosure assertion.
    pub fn enclosure_verified(&self) -> bool {
        true
    }
    pub fn projection_axes(&self) -> [usize; 3] {
        self.axes
    }
    pub fn lower_face_id(&self) -> u64 {
        1
    }
    pub fn upper_face_id(&self) -> u64 {
        2
    }
    pub fn lower_source(&self) -> GraphLensSourceFace {
        self.lower_source
    }
    pub fn upper_source(&self) -> GraphLensSourceFace {
        self.upper_source
    }
    /// Original A/B native rational UV arcs in shared parameter order.
    pub fn paired(&self) -> &PairedPcurveLoop {
        &self.paired
    }
    /// Outward-rounded analytic volume enclosure, cubic mm.
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume
    }
}

type R<T> = Result<T, GraphEllipseLensError>;

/// Build an actual positive embedded lens between the two original
/// graph supports inside their exact B19 ellipse. The height difference
/// proof is global over the shared rectangular projection: the graphs
/// coincide exactly along one closed interior ellipse and are strictly
/// ordered inside. Thus their native inside trims bound the graph lens,
/// with no extra walls or self-intersections. Preserve both original
/// support objects and all four exact rational pcurves, assign a common
/// edge/vertex identity to each corresponding arc, orient both graph
/// faces outward using world projection parity, and independently sew
/// the actual two-face manifold. Its exact mathematical volume is
/// |height_scale| * pi * rx * ry / 2, integrated over the ellipse.
/// Caller face IDs plus operand indices preserve source identity.
pub fn build_ellipse_graph_lens(
    a: &Surface,
    b: &Surface,
    source_face_ids: [u64; 2],
    axes: [usize; 3],
    spec: GraphEllipseSpec,
    tolerance_mm: f64,
) -> R<EmbeddedEllipseGraphLens> {
    use GraphEllipseLensError::*;
    if source_face_ids.contains(&0) {
        return Err(InvalidInput);
    }
    let crossing = intersect_graph_ellipse(a, b, axes, spec, tolerance_mm).map_err(Ellipse)?;
    let a_inside = crossing.partition.a.inside;
    let b_inside = crossing.partition.b.inside;
    let (lower, upper, lo_op, hi_op) = if spec.height_scale_mm < 0. {
        (b_inside, a_inside, 1, 0)
    } else {
        (a_inside, b_inside, 0, 1)
    };
    let arcs = (0..4)
        .map(|i| NativeSewArc {
            edge_id: 10 + i as u64,
            vertices: [100 + i as u64, 100 + ((i + 1) % 4) as u64],
        })
        .collect::<Vec<_>>();
    // The exact ellipse arcs traverse counterclockwise in the declared
    // world projected coordinates on both original graphs, regardless
    // of native UV permutation/reversal. Projection parity therefore
    // decides the outward world height orientation of the two faces.
    let [x, y, z] = axes;
    let ccw_positive_height =
        (usize::from(x > y) + usize::from(x > z) + usize::from(y > z)) % 2 == 0;
    let shell = sew_closed_native_trim_shell(
        &[
            NativeSewFace {
                id: 1,
                region: lower,
                reversed: ccw_positive_height,
                arcs: arcs.clone(),
            },
            NativeSewFace {
                id: 2,
                region: upper,
                reversed: !ccw_positive_height,
                arcs,
            },
        ],
        tolerance_mm,
    )
    .map_err(Sewing)?;
    if (
        shell.faces().len(),
        shell.edges().len(),
        shell.vertex_count(),
        shell.euler_characteristic(),
        shell.genus(),
    ) != (2, 4, 4, 2, 0)
    {
        return Err(Topology);
    }
    // True pi lies between these adjacent binary64 bounds around its
    // nearest representable constant. All remaining positive products
    // expand outward using the established volume interval arithmetic.
    let pi = Positive {
        lo: std::f64::consts::PI.next_down(),
        hi: std::f64::consts::PI.next_up(),
    };
    let volume = Positive::exact(spec.height_scale_mm.abs())
        .mul(Positive::exact(spec.radii[0]))
        .mul(Positive::exact(spec.radii[1]))
        .mul(pi)
        .div_exact(2.);
    if !volume.lo.is_finite() || !volume.hi.is_finite() || volume.lo <= 0. || volume.lo > volume.hi
    {
        return Err(NumericRange);
    }
    Ok(EmbeddedEllipseGraphLens {
        shell,
        axes,
        lower_source: GraphLensSourceFace {
            operand: lo_op,
            face_id: source_face_ids[lo_op],
        },
        upper_source: GraphLensSourceFace {
            operand: hi_op,
            face_id: source_face_ids[hi_op],
        },
        paired: crossing.paired,
        volume: [volume.lo, volume.hi],
    })
}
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
        .ok_or(GraphEllipseLensError::InvalidInput)
}
/// Actual regularized A-minus-B of two certified graph slabs with
/// exactly the same lower support and the exact B19 top crossing.
/// A must be higher only inside the ellipse (negative scale in
/// A-minus-B height difference). Outside the ellipse A-minus-B is
/// empty; inside it is the verified positive two-face graph lens.
/// The opposite sign gives an exterior difference region rather than
/// this bounded lens and is explicitly refused.
pub fn graph_slab_ellipse_difference(
    a: &EmbeddedGraphSlab,
    b: &EmbeddedGraphSlab,
    spec: GraphEllipseSpec,
    tolerance_mm: f64,
) -> R<EmbeddedEllipseGraphLens> {
    use GraphEllipseLensError::*;
    if a.projection_axes() != b.projection_axes() || graph(a, false)? != graph(b, false)? {
        return Err(CommonLower);
    }
    if !spec.height_scale_mm.is_finite() || spec.height_scale_mm >= 0. {
        return Err(NonLensDifference);
    }
    build_ellipse_graph_lens(
        graph(a, true)?,
        graph(b, true)?,
        [a.upper_face_id(), b.upper_face_id()],
        a.projection_axes(),
        spec,
        tolerance_mm,
    )
}
