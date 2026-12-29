//! Positive embedded graph wedge with one exactly collapsed section.
//! Two original graph faces share the section; regular planar trimmed
//! side faces replace the zero-height collapsed rectangular wall.
use super::{
    degree, graph_slab_crossing_boolean, monotone, projected_weights,
    slab::{face, perimeter},
    slab_partial::exact_slab_restriction,
    EmbeddedGraphSlab, GraphLensBooleanOp, GraphLensSourceFace, GraphSlabCrossingError,
    GraphSlabError, GraphSlabFootprint, GraphSlabPartialError, Positive,
};
use crate::{
    intersection::PairedPcurveSegment,
    nurbs::{Axis, Surface},
    sewing::{
        sew_closed_native_trim_shell, NativeSewArc, NativeSewError, NativeSewFace, NativeTrimShell,
    },
    trim::{FreeTrimRegion, UvCurve},
    Error, Point,
};

#[derive(Clone, Debug, PartialEq)]
pub enum GraphWedgeError {
    InvalidInput,
    UnsupportedSupport,
    Projection,
    CollapsedSection,
    Separation { pole: usize },
    NumericRange,
    Geometry(Error),
    Face(GraphSlabError),
    Sewing(NativeSewError),
    Topology,
    Crossing(GraphSlabCrossingError),
    Restriction(GraphSlabPartialError),
}
impl From<Error> for GraphWedgeError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl std::fmt::Display for GraphWedgeError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "native graph wedge: {self:?}")
    }
}
impl std::error::Error for GraphWedgeError {}
#[derive(Clone, Debug, PartialEq)]
pub struct EmbeddedGraphWedge {
    shell: NativeTrimShell,
    axes: [usize; 3],
    collapsed_side: usize,
    volume: [f64; 2],
}
impl EmbeddedGraphWedge {
    pub fn shell(&self) -> &NativeTrimShell {
        &self.shell
    }
    /// Exact single-section graph enclosure proof, in addition to
    /// checked native manifold topology. Not an abstract sewn shell.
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
    /// Native CCW side index: VMin, UMax, VMax, UMin.
    pub fn collapsed_side(&self) -> usize {
        self.collapsed_side
    }
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume
    }
}
#[derive(Clone, Debug, PartialEq)]
pub struct CrossingGraphSlabDifference {
    pub solid: EmbeddedGraphWedge,
    /// Lower and upper supports are exact restrictions of these
    /// original operand graph faces.
    pub lower: GraphLensSourceFace,
    pub upper: GraphLensSourceFace,
    pub footprint: GraphSlabFootprint,
    pub exact_upper_section: PairedPcurveSegment,
}
type R<T> = Result<T, GraphWedgeError>;
fn unit_axis(d: usize) -> Result<Axis, Error> {
    Axis::new(d, [vec![0.; d + 1], vec![1.; d + 1]].concat())
}
fn on_side(i: usize, j: usize, nu: usize, nv: usize, k: usize) -> bool {
    match k {
        0 => j == 0,
        1 => i + 1 == nu,
        2 => j + 1 == nv,
        _ => i == 0,
    }
}
struct WedgeTopology {
    lower_v: [u64; 4],
    upper_v: [u64; 4],
    lower_e: [u64; 4],
    upper_e: [u64; 4],
    wall_reversed: bool,
}
fn uv_curve(points: &[Point], vary: usize, z: usize) -> R<UvCurve> {
    Ok(UvCurve::new(
        unit_axis(points.len() - 1)?,
        points.iter().map(|p| [p[vary], p[z]]).collect(),
        vec![1.; points.len()],
    )?)
}
fn wall(
    lower: &Surface,
    upper: &Surface,
    axes: [usize; 3],
    k: usize,
    t: &WedgeTopology,
) -> R<NativeSewFace> {
    use GraphWedgeError::*;
    let l = perimeter(lower, k);
    let mut u = perimeter(upper, k);
    let vary = axes[k % 2];
    let fixed = axes[1 - k % 2];
    let z = axes[2];
    let fixed_value = l[0][fixed];
    let [v0, v1] = [l[0][vary], l.last().ok_or(InvalidInput)?[vary]];
    let [a, b] = [v0.min(v1), v0.max(v1)];
    let (lo, hi) = l
        .iter()
        .chain(&u)
        .map(|p| p[z])
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), z| {
            (lo.min(z), hi.max(z))
        });
    if !(a < b && lo < hi) || l.iter().chain(&u).any(|p| p[fixed] != fixed_value) {
        return Err(Projection);
    }
    // A noncollapsed, globally regular affine vertical support plane,
    // with true native UV = physical varying coordinate / height.
    // The two graph boundary lifts are exact polynomial UV curves;
    // the triangle is a trim region on this regular plane, not a
    // rectangular ruled surface collapsed at a vertex.
    let point = |v, zv| {
        let mut p = [0.; 3];
        p[vary] = v;
        p[fixed] = fixed_value;
        p[z] = zv;
        p
    };
    let s = Surface::new(
        Axis::new(1, vec![a, a, b, b])?,
        Axis::new(1, vec![lo, lo, hi, hi])?,
        vec![point(a, lo), point(b, lo), point(a, hi), point(b, hi)],
        vec![1.; 4],
    )?;
    let j = (k + 1) % 4;
    let mut curves = vec![uv_curve(&l, vary, z)?];
    let mut arcs = vec![NativeSewArc {
        edge_id: t.lower_e[k],
        vertices: [t.lower_v[k], t.lower_v[j]],
    }];
    if t.lower_v[j] != t.upper_v[j] {
        curves.push(uv_curve(
            &[*l.last().unwrap(), *u.last().unwrap()],
            vary,
            z,
        )?);
        arcs.push(NativeSewArc {
            edge_id: 18 + j as u64,
            vertices: [t.lower_v[j], t.upper_v[j]],
        });
    }
    u.reverse();
    curves.push(uv_curve(&u, vary, z)?);
    arcs.push(NativeSewArc {
        edge_id: t.upper_e[k],
        vertices: [t.upper_v[j], t.upper_v[k]],
    });
    if t.lower_v[k] != t.upper_v[k] {
        curves.push(uv_curve(&[*u.last().unwrap(), l[0]], vary, z)?);
        arcs.push(NativeSewArc {
            edge_id: 18 + k as u64,
            vertices: [t.upper_v[k], t.lower_v[k]],
        });
    }
    Ok(NativeSewFace {
        id: 3 + k as u64,
        region: FreeTrimRegion::new(s, curves, vec![])?,
        reversed: t.wall_reversed,
        arcs,
    })
}

/// Actual five-face embedded wedge between two unit-weight degree 2–3
/// polynomial graph supports with exactly equal normalized separable
/// strictly monotone projection. Exactly one complete boundary side
/// coincides and every other coefficient has strictly positive
/// upper-minus-lower height. The gap vanishes exactly at that section
/// and is positive everywhere else on the closed projected rectangle.
/// Construct the two original full graph faces and three regular planar
/// trimmed walls. The two adjacent walls are triangles, and the shared
/// collapsed-section edge is a direct lower/upper seam. The boundary
/// is embedded by the graph proof and closed native sewing; integrate
/// positive Bernstein coefficients for outward volume enclosure.
pub fn build_graph_wedge(
    lower: &Surface,
    upper: &Surface,
    axes: [usize; 3],
    tolerance_mm: f64,
) -> R<EmbeddedGraphWedge> {
    use GraphWedgeError::*;
    if axes.iter().any(|&a| a >= 3)
        || axes[0] == axes[1]
        || axes[0] == axes[2]
        || axes[1] == axes[2]
        || !tolerance_mm.is_finite()
        || !(0. < tolerance_mm && tolerance_mm <= 0.01)
    {
        return Err(InvalidInput);
    }
    let d = degree(lower).map_err(|_| UnsupportedSupport)?;
    if d.iter().any(|&d| d > 3)
        || degree(upper).ok() != Some(d)
        || lower
            .weights()
            .iter()
            .chain(upper.weights())
            .any(|w| *w != 1.)
    {
        return Err(UnsupportedSupport);
    }
    let [x, y, z] = axes;
    let [nu, nv] = d.map(|d| d + 1);
    let xs = (0..nu).map(|i| lower.poles()[i][x]).collect::<Vec<_>>();
    let ys = (0..nv)
        .map(|j| lower.poles()[j * nu][y])
        .collect::<Vec<_>>();
    let xu = monotone(&xs).ok_or(Projection)?;
    let yu = monotone(&ys).ok_or(Projection)?;
    for (j, &yj) in ys.iter().enumerate() {
        for (i, &xi) in xs.iter().enumerate() {
            let a = lower.poles()[j * nu + i];
            let b = upper.poles()[j * nu + i];
            if a[x] != xi || b[x] != xi || a[y] != yj || b[y] != yj {
                return Err(Projection);
            }
        }
    }
    let collapsed = (0..4)
        .filter(|&k| perimeter(lower, k) == perimeter(upper, k))
        .collect::<Vec<_>>();
    let [side] = collapsed.as_slice() else {
        return Err(CollapsedSection);
    };
    let side = *side;
    let wx = projected_weights(&xs);
    let wy = projected_weights(&ys);
    let mut volume = Positive::exact(0.);
    for (j, &wy) in wy.iter().enumerate() {
        for (i, &wx) in wx.iter().enumerate() {
            let k = j * nu + i;
            let a = lower.poles()[k];
            let b = upper.poles()[k];
            if on_side(i, j, nu, nv, side) {
                if a != b {
                    return Err(CollapsedSection);
                }
            } else {
                if b[z] <= a[z] {
                    return Err(Separation { pole: k });
                }
                let h = Positive::difference(b[z], a[z]);
                if !h.lo.is_finite() || !h.hi.is_finite() || h.lo <= 0. {
                    return Err(NumericRange);
                }
                volume = volume.add(h.mul(wx).mul(wy));
            }
        }
    }
    if !volume.lo.is_finite() || !volume.hi.is_finite() || volume.lo <= 0. || volume.lo > volume.hi
    {
        return Err(NumericRange);
    }
    let perm_positive = (usize::from(x > y) + usize::from(x > z) + usize::from(y > z)) % 2 == 0;
    let normal_positive = perm_positive == (xu == yu);
    let mut t = WedgeTopology {
        lower_v: [100, 101, 102, 103],
        upper_v: [104, 105, 106, 107],
        lower_e: [10, 11, 12, 13],
        upper_e: [14, 15, 16, 17],
        wall_reversed: !normal_positive,
    };
    for k in [side, (side + 1) % 4] {
        t.upper_v[k] = t.lower_v[k];
    }
    t.upper_e[side] = t.lower_e[side];
    let mut faces = vec![
        face(1, lower.clone(), t.lower_v, t.lower_e, normal_positive).map_err(Face)?,
        face(2, upper.clone(), t.upper_v, t.upper_e, !normal_positive).map_err(Face)?,
    ];
    for k in 0..4 {
        if k != side {
            faces.push(wall(lower, upper, axes, k, &t)?);
        }
    }
    let shell = sew_closed_native_trim_shell(&faces, tolerance_mm).map_err(Sewing)?;
    if (
        shell.faces().len(),
        shell.edges().len(),
        shell.vertex_count(),
        shell.euler_characteristic(),
        shell.genus(),
    ) != (5, 9, 6, 2, 0)
    {
        return Err(Topology);
    }
    Ok(EmbeddedGraphWedge {
        shell,
        axes,
        collapsed_side: side,
        volume: [volume.lo, volume.hi],
    })
}
fn top(s: &EmbeddedGraphSlab) -> R<&Surface> {
    s.shell()
        .faces()
        .iter()
        .find(|f| f.id == s.upper_face_id())
        .map(|f| f.region.surface())
        .ok_or(GraphWedgeError::UnsupportedSupport)
}

/// Actual regularized A-minus-B of the single-section #36 curved
/// crossing slab profile. The positive region is between the original
/// B upper support (lower graph) and A upper support (upper graph)
/// on the exact selected subrectangle. No zero-height slab or
/// unsupported coincident wall is emitted.
pub fn graph_slab_crossing_difference(
    a: &EmbeddedGraphSlab,
    b: &EmbeddedGraphSlab,
    axis: usize,
    cut: f64,
    tolerance_mm: f64,
) -> R<CrossingGraphSlabDifference> {
    use GraphWedgeError::*;
    let proved =
        graph_slab_crossing_boolean(a, b, GraphLensBooleanOp::Union, axis, cut, tolerance_mm)
            .map_err(Crossing)?;
    let i = proved
        .cells
        .iter()
        .position(|c| c.upper.operand == 0)
        .ok_or(Topology)?;
    let footprint = proved.footprints[i];
    let ca = exact_slab_restriction(a, footprint, tolerance_mm).map_err(Restriction)?;
    let cb = exact_slab_restriction(b, footprint, tolerance_mm).map_err(Restriction)?;
    let solid = build_graph_wedge(top(&cb)?, top(&ca)?, a.projection_axes(), tolerance_mm)?;
    Ok(CrossingGraphSlabDifference {
        solid,
        lower: GraphLensSourceFace {
            operand: 1,
            face_id: b.upper_face_id(),
        },
        upper: GraphLensSourceFace {
            operand: 0,
            face_id: a.upper_face_id(),
        },
        footprint,
        exact_upper_section: proved.exact_upper_section,
    })
}
