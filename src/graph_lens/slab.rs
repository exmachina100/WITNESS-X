//! Embedded six-face curved graph solid. Strictly positive separation on
//! the entire projected rectangle permits four regular ruled side walls;
//! this is a different topological class from the pinched graph lens.
use super::{
    classify::classify_graph_point, degree, monotone, projected_weights, GraphLensError,
    GraphLensPointReport, Positive,
};
use crate::{
    nurbs::{Axis, Surface},
    sewing::{
        sew_closed_native_trim_shell, NativeSewArc, NativeSewError, NativeSewFace, NativeTrimShell,
    },
    trim::{FreeTrimRegion, UvCurve},
    Error, Point,
};

#[derive(Clone, Debug, PartialEq)]
pub struct EmbeddedGraphSlab {
    shell: NativeTrimShell,
    axes: [usize; 3],
    volume: [f64; 2],
    min_gap: f64,
}
impl EmbeddedGraphSlab {
    pub fn shell(&self) -> &NativeTrimShell {
        &self.shell
    }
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
    /// Ordered around the normalized UV perimeter: VMin, UMax, VMax, UMin.
    pub fn side_face_ids(&self) -> [u64; 4] {
        [3, 4, 5, 6]
    }
    /// Conservative lower enclosure of the positive vertical thickness
    /// throughout the entire projected domain (not Euclidean distance).
    pub fn minimum_height_gap_mm(&self) -> f64 {
        self.min_gap
    }
    /// Positive Bernstein integration with outward binary64 bounds.
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume
    }
    /// Exact projection membership plus conservative outward-rounded
    /// height intervals. Vertical wall points within proven interior
    /// height margins are Boundary. No Euclidean tolerance band.
    pub fn classify_point(
        &self,
        p: Point,
        tolerance_mm: f64,
    ) -> Result<GraphLensPointReport, GraphLensError> {
        let lower = self
            .shell
            .faces()
            .iter()
            .find(|f| f.id == self.lower_face_id())
            .ok_or(GraphLensError::InvalidInput)?
            .region
            .surface();
        let upper = self
            .shell
            .faces()
            .iter()
            .find(|f| f.id == self.upper_face_id())
            .ok_or(GraphLensError::InvalidInput)?
            .region
            .surface();
        classify_graph_point(lower, upper, self.axes, p, tolerance_mm, true)
    }
}
#[derive(Clone, Debug, PartialEq)]
pub enum GraphSlabError {
    InvalidInput,
    UnsupportedSupport,
    Projection,
    HeightSeparation,
    NumericRange,
    Geometry(Error),
    Sewing(NativeSewError),
    Topology,
}
impl From<Error> for GraphSlabError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
type R<T> = Result<T, GraphSlabError>;
fn unit_axis(d: usize) -> Result<Axis, Error> {
    Axis::new(d, [vec![0.; d + 1], vec![1.; d + 1]].concat())
}
pub(super) fn face(
    id: u64,
    surface: Surface,
    vertices: [u64; 4],
    edges: [u64; 4],
    reversed: bool,
) -> R<NativeSewFace> {
    let [u0, u1] = surface.axes().0.domain();
    let [v0, v1] = surface.axes().1.domain();
    let uv = [[u0, v0], [u1, v0], [u1, v1], [u0, v1]];
    let axis = unit_axis(1)?;
    let mut curves = Vec::new();
    let mut arcs = Vec::new();
    for i in 0..4 {
        let j = (i + 1) % 4;
        curves.push(UvCurve::new(axis.clone(), vec![uv[i], uv[j]], vec![1.; 2])?);
        arcs.push(NativeSewArc {
            edge_id: edges[i],
            vertices: [vertices[i], vertices[j]],
        });
    }
    Ok(NativeSewFace {
        id,
        region: FreeTrimRegion::new(surface, curves, vec![])?,
        arcs,
        reversed,
    })
}
/// Exact original control row/column along one full normalized side,
/// in the counterclockwise order of the native UV rectangle.
pub(super) fn perimeter(s: &Surface, k: usize) -> Vec<Point> {
    let (u, v) = s.axes();
    let (nu, nv) = (u.pole_count(), v.pole_count());
    match k {
        0 => s.poles()[..nu].to_vec(),
        1 => (0..nv).map(|j| s.poles()[j * nu + nu - 1]).collect(),
        2 => s.poles()[(nv - 1) * nu..nv * nu]
            .iter()
            .rev()
            .copied()
            .collect(),
        _ => (0..nv).rev().map(|j| s.poles()[j * nu]).collect(),
    }
}

/// Build the actual closed six-face boundary of a finite positive-thickness
/// region between two polynomial tensor Bezier graph supports. They must
/// have the same normalized degree and exactly identical strictly
/// monotone separable projected control coordinates, but their native
/// parameter domains can differ. Every upper-minus-lower height coefficient
/// must be strictly positive, not merely interior: the four constructed
/// side walls are regular and have a nonzero vertical edge at each corner.
///
/// Injectivity follows from strict monotone projection and positive
/// Bernstein height difference; each ruled side is injective in its
/// along-edge/projected coordinate and vertical interpolation parameter.
/// Side walls therefore meet only at their shared top/bottom and vertical
/// edges. Native topology/paired-lift validation is run in addition to
/// (not instead of) this embedding proof. No arbitrary curved B-rep claim.
pub fn build_graph_slab(
    lower: &Surface,
    upper: &Surface,
    axes: [usize; 3],
    tolerance_mm: f64,
) -> R<EmbeddedGraphSlab> {
    use GraphSlabError::*;
    if axes.iter().any(|&a| a >= 3)
        || axes[0] == axes[1]
        || axes[0] == axes[2]
        || axes[1] == axes[2]
        || !tolerance_mm.is_finite()
        || !(0. < tolerance_mm && tolerance_mm <= 0.01)
    {
        return Err(InvalidInput);
    }
    let [p, q] = degree(lower).map_err(|_| UnsupportedSupport)?;
    if degree(upper).map_err(|_| UnsupportedSupport)? != [p, q] {
        return Err(UnsupportedSupport);
    }
    let [xd, yd, zd] = axes;
    let x: Vec<_> = (0..=p).map(|i| lower.poles()[i][xd]).collect();
    let y: Vec<_> = (0..=q).map(|j| lower.poles()[j * (p + 1)][yd]).collect();
    let x_up = monotone(&x).ok_or(Projection)?;
    let y_up = monotone(&y).ok_or(Projection)?;
    let wx = projected_weights(&x);
    let wy = projected_weights(&y);
    let mut volume = Positive::exact(0.);
    let mut min_gap = f64::INFINITY;
    for (j, &yj) in y.iter().enumerate() {
        for (i, &xi) in x.iter().enumerate() {
            let k = j * (p + 1) + i;
            let a = lower.poles()[k];
            let b = upper.poles()[k];
            if a[xd] != xi || a[yd] != yj || b[xd] != xi || b[yd] != yj {
                return Err(Projection);
            }
            if b[zd] <= a[zd] {
                return Err(HeightSeparation);
            }
            let h = Positive::difference(b[zd], a[zd]);
            if !h.lo.is_finite() || !h.hi.is_finite() || h.lo <= 0. {
                return Err(NumericRange);
            }
            min_gap = min_gap.min(h.lo);
            volume = volume.add(h.mul(wx[i]).mul(wy[j]));
        }
    }
    if !volume.lo.is_finite() || !volume.hi.is_finite() || volume.lo <= 0. || volume.lo > volume.hi
    {
        return Err(NumericRange);
    }
    let perm_positive =
        (usize::from(xd > yd) + usize::from(xd > zd) + usize::from(yd > zd)) % 2 == 0;
    let normal_positive = perm_positive == (x_up == y_up);
    let mut faces = vec![
        face(
            1,
            lower.clone(),
            [100, 101, 102, 103],
            [10, 11, 12, 13],
            normal_positive,
        )?,
        face(
            2,
            upper.clone(),
            [104, 105, 106, 107],
            [14, 15, 16, 17],
            !normal_positive,
        )?,
    ];
    for k in 0..4 {
        let mut poles = perimeter(lower, k);
        let d = poles.len() - 1;
        poles.extend(perimeter(upper, k));
        let len = poles.len();
        let wall = Surface::new(unit_axis(d)?, unit_axis(1)?, poles, vec![1.; len])?;
        let i = k as u64;
        let j = (k + 1) as u64 % 4;
        faces.push(face(
            3 + i,
            wall,
            [100 + i, 100 + j, 104 + j, 104 + i],
            [10 + i, 18 + j, 14 + i, 18 + i],
            !normal_positive,
        )?);
    }
    let shell = sew_closed_native_trim_shell(&faces, tolerance_mm).map_err(Sewing)?;
    if shell.faces().len() != 6
        || shell.edges().len() != 12
        || shell.vertex_count() != 8
        || shell.euler_characteristic() != 2
        || shell.genus() != 0
    {
        return Err(Topology);
    }
    Ok(EmbeddedGraphSlab {
        shell,
        axes,
        volume: [volume.lo, volume.hi],
        min_gap,
    })
}
