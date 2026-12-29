//! Actual embedded common-lower graph slab Union/Intersection across one
//! strictly interior exact curved ellipse, with a true annular top face.
use super::{
    classify::classify_graph_point, intersect_graph_ellipse, EmbeddedGraphSlab, GraphEllipseError,
    GraphEllipseSpec, GraphLensBooleanOp, GraphLensError, GraphLensPointLocation,
    GraphLensSourceFace, Positive,
};
use crate::{
    intersection::PairedPcurveLoop,
    nurbs::Surface,
    sewing::{
        sew_closed_native_holed_trim_shell, NativeHoledTrimShell, NativeSewArc, NativeSewError,
        NativeSewFace,
    },
    trim::{FreeTrimRegion, UvCurve},
    Error, Point,
};

#[derive(Clone, Debug, PartialEq)]
pub enum GraphEllipseSlabBooleanError {
    InvalidInput,
    CommonLower,
    UnsupportedOperation,
    Ellipse(GraphEllipseError),
    Geometry(Error),
    Sewing(NativeSewError),
    NumericRange,
    Topology,
}
impl From<Error> for GraphEllipseSlabBooleanError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
type R<T> = Result<T, GraphEllipseSlabBooleanError>;

#[derive(Clone, Debug, PartialEq)]
pub struct EmbeddedEllipseSlabBoolean {
    shell: NativeHoledTrimShell,
    axes: [usize; 3],
    operation: GraphLensBooleanOp,
    outside_operand: usize,
    paired: PairedPcurveLoop,
    volume: [f64; 2],
}
impl EmbeddedEllipseSlabBoolean {
    pub fn shell(&self) -> &NativeHoledTrimShell {
        &self.shell
    }
    /// Verified exact graph envelope and annular topology, not a generic
    /// holed-shell enclosure assumption.
    pub fn enclosure_verified(&self) -> bool {
        true
    }
    pub fn operation(&self) -> GraphLensBooleanOp {
        self.operation
    }
    pub fn projection_axes(&self) -> [usize; 3] {
        self.axes
    }
    pub fn outside_face_id(&self) -> u64 {
        2
    }
    pub fn inside_face_id(&self) -> u64 {
        7
    }
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume
    }
    pub fn paired(&self) -> &PairedPcurveLoop {
        &self.paired
    }
    /// Original operand and face identity, including the unchanged outer
    /// slab's lower support and four exterior side faces.
    pub fn source_face(&self, id: u64) -> Option<GraphLensSourceFace> {
        if (1..=6).contains(&id) {
            Some(GraphLensSourceFace {
                operand: self.outside_operand,
                face_id: id,
            })
        } else if id == 7 {
            Some(GraphLensSourceFace {
                operand: 1 - self.outside_operand,
                face_id: 2,
            })
        } else {
            None
        }
    }
    pub fn classify_point(
        &self,
        p: Point,
        tolerance_mm: f64,
    ) -> Result<GraphLensPointLocation, GraphLensError> {
        let support = |id| {
            self.shell
                .faces()
                .iter()
                .find(|f| f.id == id)
                .map(|f| f.region.surface())
                .ok_or(GraphLensError::InvalidInput)
        };
        let l = support(1)?;
        let a = classify_graph_point(l, support(2)?, self.axes, p, tolerance_mm, true)?.location;
        let b = classify_graph_point(l, support(7)?, self.axes, p, tolerance_mm, true)?.location;
        use GraphLensPointLocation::*;
        Ok(match self.operation {
            GraphLensBooleanOp::Union => match (a, b) {
                (Inside, _) | (_, Inside) => Inside,
                (Outside, Outside) => Outside,
                (Boundary, Boundary | Outside) | (Outside, Boundary) => Boundary,
                _ => Unresolved,
            },
            GraphLensBooleanOp::Intersection => match (a, b) {
                (Outside, _) | (_, Outside) => Outside,
                (Inside, Inside) => Inside,
                (Boundary, Boundary | Inside) | (Inside, Boundary) => Boundary,
                _ => Unresolved,
            },
            _ => return Err(GraphLensError::InvalidInput),
        })
    }
}
fn original(s: &EmbeddedGraphSlab, id: u64) -> R<&Surface> {
    s.shell()
        .faces()
        .iter()
        .find(|f| f.id == id)
        .map(|f| f.region.surface())
        .ok_or(GraphEllipseSlabBooleanError::InvalidInput)
}
// Return the ring and stable original segment identities in requested
// native UV winding. Reversal is exact Bézier reversal, retaining each
// original curve domain; no rebuilt or fitted boundary geometry.
fn oriented_ring(c: &[UvCurve], ccw: bool) -> R<(Vec<UvCurve>, Vec<NativeSewArc>)> {
    use GraphEllipseSlabBooleanError::*;
    if c.len() != 4 {
        return Err(InvalidInput);
    }
    let [a, b, d] = std::array::from_fn(|i| c[i].poles()[0]);
    let sign = (b[0] - a[0]) * (d[1] - a[1]) - (b[1] - a[1]) * (d[0] - a[0]);
    if !sign.is_finite() || sign == 0. {
        return Err(NumericRange);
    }
    let reverse = (sign > 0.) != ccw;
    let mut result = Vec::with_capacity(4);
    let mut arcs = Vec::with_capacity(4);
    for k in 0..4 {
        let i = if reverse { 3 - k } else { k };
        let mut v = [200 + i as u64, 200 + ((i + 1) % 4) as u64];
        let curve = if reverse {
            v.reverse();
            c[i].reversed_bezier()?
        } else {
            c[i].clone()
        };
        result.push(curve);
        arcs.push(NativeSewArc {
            edge_id: 30 + i as u64,
            vertices: v,
        });
    }
    Ok((result, arcs))
}
fn interval(x: [f64; 2]) -> Positive {
    Positive { lo: x[0], hi: x[1] }
}
/// Build a genuinely closed positive graph slab envelope of the
/// pointwise max (Union) or min (Intersection) of two exact-certified
/// common-lower slab top supports. The exterior source exactly supplies
/// all walls and the annular top with one interior ellipse hole; the other
/// original top supplies the inside disk. B19 proves the complete height
/// difference sign, so the embedded graph envelope and unchanged walls
/// meet only along the verified original boundaries, not a sampled mesh.
/// The native incidence proof additionally sews all 16 actual edges;
/// its annular face has Euler contribution zero. Volume is the certified
/// exterior source slab ± the exact positive ellipse lens volume.
pub fn graph_slab_ellipse_boolean(
    a: &EmbeddedGraphSlab,
    b: &EmbeddedGraphSlab,
    op: GraphLensBooleanOp,
    spec: GraphEllipseSpec,
    tolerance_mm: f64,
) -> R<EmbeddedEllipseSlabBoolean> {
    use GraphEllipseSlabBooleanError::*;
    if !matches!(
        op,
        GraphLensBooleanOp::Union | GraphLensBooleanOp::Intersection
    ) {
        return Err(UnsupportedOperation);
    }
    let axes = a.projection_axes();
    if axes != b.projection_axes() || original(a, 1)? != original(b, 1)? {
        return Err(CommonLower);
    }
    let crossing =
        intersect_graph_ellipse(original(a, 2)?, original(b, 2)?, axes, spec, tolerance_mm)
            .map_err(Ellipse)?;
    let outside_operand =
        usize::from((op == GraphLensBooleanOp::Union) != (spec.height_scale_mm > 0.));
    let [pa, pb] = [crossing.partition.a, crossing.partition.b];
    let (outside, inside) = if outside_operand == 0 {
        (pa.outside, pb.inside)
    } else {
        (pb.outside, pa.inside)
    };
    let src = [a, b][outside_operand];
    let mut faces = src.shell().faces().to_vec();
    let top = faces.iter_mut().find(|f| f.id == 2).ok_or(InvalidInput)?;
    if top.region.surface() != outside.surface() || top.region.loops()[0] != outside.loops()[0] {
        return Err(Topology);
    }
    let (hole, arcs) = oriented_ring(&outside.loops()[1], false)?;
    let (disk, disk_arcs) = oriented_ring(&inside.loops()[0], true)?;
    top.region = FreeTrimRegion::new(
        outside.surface().clone(),
        outside.loops()[0].clone(),
        vec![hole],
    )?;
    top.arcs.extend(arcs);
    let reversed = top.reversed;
    faces.push(NativeSewFace {
        id: 7,
        region: FreeTrimRegion::new(inside.surface().clone(), disk, vec![])?,
        reversed,
        arcs: disk_arcs,
    });
    let shell = sew_closed_native_holed_trim_shell(&faces, tolerance_mm).map_err(Sewing)?;
    if (
        shell.faces().len(),
        shell.edges().len(),
        shell.vertex_count(),
        shell.euler_characteristic(),
        shell.genus(),
    ) != (7, 16, 12, 2, 0)
    {
        return Err(Topology);
    }
    let pi = Positive {
        lo: std::f64::consts::PI.next_down(),
        hi: std::f64::consts::PI.next_up(),
    };
    let lens = Positive::exact(spec.height_scale_mm.abs())
        .mul(Positive::exact(spec.radii[0]))
        .mul(Positive::exact(spec.radii[1]))
        .mul(pi)
        .div_exact(2.);
    let base = interval(src.volume_bounds_mm3());
    let volume = if op == GraphLensBooleanOp::Union {
        base.add(lens)
    } else {
        Positive::rounded(base.lo - lens.hi, base.hi - lens.lo)
    };
    if !lens.lo.is_finite()
        || !lens.hi.is_finite()
        || lens.lo <= 0.
        || !volume.lo.is_finite()
        || !volume.hi.is_finite()
        || volume.lo <= 0.
        || volume.hi < volume.lo
    {
        return Err(NumericRange);
    }
    Ok(EmbeddedEllipseSlabBoolean {
        shell,
        axes,
        operation: op,
        outside_operand,
        paired: crossing.paired,
        volume: [volume.lo, volume.hi],
    })
}
