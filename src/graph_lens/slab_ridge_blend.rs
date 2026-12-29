//! Exact symmetric graph-ridge blend on an admitted crossing slab.
//! This is a G1/G2 polynomial strip replacement, not a constant-radius
//! rolling-ball fillet. All retained exterior supports are native exact
//! restrictions and the result is a true independently certified solid.
use super::{
    build_graph_slab, fuse_graph_slabs, graph_slab_crossing_boolean,
    slab_partial::{exact_add, exact_mul, exact_slab_footprint, exact_slab_restriction, exact_sub},
    EmbeddedGraphSlab, FusedGraphSlab, GraphLensBooleanOp, GraphSlabCrossingError, GraphSlabError,
    GraphSlabFusionError, GraphSlabPartialError,
};
use crate::{
    differential::{compare_ordered, NormalAlignment},
    nurbs::{Axis, Surface},
    Error, Point,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RidgeBlendContinuity {
    G1,
    G2,
}
#[derive(Clone, Debug, PartialEq)]
pub enum GraphSlabRidgeBlendError {
    InvalidInput,
    UnsupportedProfile,
    InexactArithmetic,
    Crossing(GraphSlabCrossingError),
    Restriction(GraphSlabPartialError),
    Geometry(Error),
    Slab(GraphSlabError),
    Fusion(GraphSlabFusionError),
    Continuity {
        gap_mm: f64,
        angle_deg: f64,
        shape_gap: Option<f64>,
    },
}
impl From<Error> for GraphSlabRidgeBlendError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl std::fmt::Display for GraphSlabRidgeBlendError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "graph slab ridge blend: {self:?}")
    }
}
impl std::error::Error for GraphSlabRidgeBlendError {}
#[derive(Clone, Debug, PartialEq)]
pub struct GraphSlabRidgeBlend {
    pub fused: FusedGraphSlab,
    /// Exact left outer restriction, constructed blend strip, exact
    /// right outer restriction, all independently enclosed.
    pub cells: [EmbeddedGraphSlab; 3],
    /// Original upper support operand for each retained outer cell.
    pub upper_operands: [usize; 2],
    pub continuity: RidgeBlendContinuity,
    pub half_width_mm: f64,
    /// Independent sampled diagnostic (exact coefficient proof is used
    /// for continuity construction, not these samples alone).
    pub max_seam_gap_mm: f64,
    pub max_normal_angle_deg: f64,
    pub max_shape_operator_gap: Option<f64>,
}
type R<T> = Result<T, GraphSlabRidgeBlendError>;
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
        .ok_or(GraphSlabRidgeBlendError::UnsupportedProfile)
}
fn pole(s: &Surface, axis: usize, across: usize, along: usize) -> Point {
    let n = s.axes().0.pole_count();
    let (i, j) = if axis == 0 {
        (across, along)
    } else {
        (along, across)
    };
    s.poles()[j * n + i]
}
fn add(a: f64, b: f64) -> R<f64> {
    exact_add(a, b).ok_or(GraphSlabRidgeBlendError::InexactArithmetic)
}
fn sub(a: f64, b: f64) -> R<f64> {
    exact_sub(a, b).ok_or(GraphSlabRidgeBlendError::InexactArithmetic)
}
fn mul(a: f64, b: f64) -> R<f64> {
    exact_mul(a, b).ok_or(GraphSlabRidgeBlendError::InexactArithmetic)
}
fn count(s: &Surface, k: usize) -> usize {
    [s.axes().0, s.axes().1][k].pole_count()
}
fn domain(s: &Surface, k: usize) -> [f64; 2] {
    [s.axes().0, s.axes().1][k].domain()
}

/// Blend the exact transverse ridge of a #36 union/intersection by a
/// symmetric quadratic G1 or quartic G2 strip of specified physical
/// half-width, extending along the entire original crossing.
/// Source heights must be strictly affine in the crossing coordinate
/// with opposing coefficient slopes and a common curved along-edge
/// graph. The common lower support must be independent of crossing
/// coordinate. Exact dyadic restrictions preserve outer geometry.
/// Across each along-edge coefficient, let E be the equal original
/// heights at the two strip ends and C their original crossing height.
/// G1 coefficients [E,C,E], or G2 [E,(E+C)/2,C,(E+C)/2,E], match
/// original first derivatives exactly at both ends (and second
/// derivatives for G2). The affine world projection and unchanged
/// along-axis coefficients establish physical continuity of the
/// original surfaces' entire shared boundaries. Build and certify
/// an actual positive strip slab, then exact full-wall fuse all three
/// slabs. No arbitrary corner blends, true radius or general offsets.
// All arguments are explicit geometric inputs; no implicit default
// continuity, width, axis or Boolean selection.
#[allow(clippy::too_many_arguments)]
pub fn blend_graph_slab_ridge(
    a: &EmbeddedGraphSlab,
    b: &EmbeddedGraphSlab,
    op: GraphLensBooleanOp,
    axis: usize,
    cut: f64,
    half_width_mm: f64,
    continuity: RidgeBlendContinuity,
    tolerance_mm: f64,
) -> R<GraphSlabRidgeBlend> {
    use GraphSlabRidgeBlendError::*;
    use RidgeBlendContinuity::*;
    if axis > 1
        || !cut.is_finite()
        || !half_width_mm.is_finite()
        || half_width_mm <= 0.
        || op == GraphLensBooleanOp::Difference
        || !tolerance_mm.is_finite()
        || !(0. < tolerance_mm && tolerance_mm <= 0.01)
    {
        return Err(InvalidInput);
    }
    let rect = exact_slab_footprint(a).map_err(Restriction)?;
    let lo = sub(cut, half_width_mm)?;
    let hi = add(cut, half_width_mm)?;
    if !(rect[axis][0] < lo && lo < cut && cut < hi && hi < rect[axis][1]) {
        return Err(InvalidInput);
    }
    let crossed =
        graph_slab_crossing_boolean(a, b, op, axis, cut, tolerance_mm).map_err(Crossing)?;
    let originals = [a, b];
    let upper_operands = [
        crossed.cells[0].upper.operand,
        crossed.cells[1].upper.operand,
    ];
    let lower = graph(a, false)?;
    let at = graph(a, true)?;
    let bt = graph(b, true)?;
    let axes = a.projection_axes();
    let d = axes[axis];
    let z = axes[2];
    let nx = count(lower, axis);
    let ny = count(lower, 1 - axis);
    // Bounded exact source profile. Only increasing native projection
    // in the crossing axis; along-axis direction may be reversed.
    if pole(lower, axis, 0, 0)[d] >= pole(lower, axis, nx - 1, 0)[d] {
        return Err(UnsupportedProfile);
    }
    for j in 0..ny {
        let l = pole(lower, axis, 0, j)[z];
        let sa = sub(pole(at, axis, 1, j)[z], pole(at, axis, 0, j)[z])?;
        let sb = sub(pole(bt, axis, 1, j)[z], pole(bt, axis, 0, j)[z])?;
        if sa == 0. || sa != -sb {
            return Err(UnsupportedProfile);
        }
        for k in 0..nx {
            if pole(lower, axis, k, j)[z] != l
                || (k > 0
                    && (sub(pole(at, axis, k, j)[z], pole(at, axis, k - 1, j)[z])? != sa
                        || sub(pole(bt, axis, k, j)[z], pole(bt, axis, k - 1, j)[z])? != sb))
            {
                return Err(UnsupportedProfile);
            }
        }
    }
    let mut lr = rect;
    lr[axis][1] = lo;
    let mut rr = rect;
    rr[axis][0] = hi;
    let left = exact_slab_restriction(originals[upper_operands[0]], lr, tolerance_mm)
        .map_err(Restriction)?;
    let right = exact_slab_restriction(originals[upper_operands[1]], rr, tolerance_mm)
        .map_err(Restriction)?;
    let lt = graph(&left, true)?;
    let rt = graph(&right, true)?;
    let c = graph(&crossed.cells[0].solid, true)?;
    let p = if continuity == G1 { 2 } else { 4 };
    let step = mul(mul(2., half_width_mm)?, 1. / p as f64)?;
    let grid = (0..=p)
        .map(|i| add(lo, mul(i as f64, step)?))
        .collect::<R<Vec<_>>>()?;
    if grid[p] != hi {
        return Err(InexactArithmetic);
    }
    let mut heights = Vec::with_capacity(ny);
    for j in 0..ny {
        let l = pole(lt, axis, nx - 1, j)[z];
        let r = pole(rt, axis, 0, j)[z];
        let center = pole(c, axis, nx - 1, j)[z];
        if l != r || l == center {
            return Err(UnsupportedProfile);
        }
        heights.push(if continuity == G1 {
            vec![l, center, l]
        } else {
            let mid = mul(add(l, center)?, 0.5)?;
            vec![l, mid, center, mid, l]
        });
    }
    let (nu, nv) = if axis == 0 { (p + 1, ny) } else { (ny, p + 1) };
    let mut lower_poles = Vec::new();
    let mut upper_poles = Vec::new();
    for j in 0..nv {
        for i in 0..nu {
            let (k, h) = if axis == 0 { (i, j) } else { (j, i) };
            let mut q = pole(lower, axis, 0, h);
            q[d] = grid[k];
            lower_poles.push(q);
            q[z] = heights[h][k];
            upper_poles.push(q);
        }
    }
    let new_domain = [domain(lt, axis)[1], domain(rt, axis)[0]];
    let new_axis = Axis::new(
        p,
        [vec![new_domain[0]; p + 1], vec![new_domain[1]; p + 1]].concat(),
    )?;
    let (u, v) = if axis == 0 {
        (new_axis, lower.axes().1.clone())
    } else {
        (lower.axes().0.clone(), new_axis)
    };
    let bl = Surface::new(u.clone(), v.clone(), lower_poles, vec![1.; nu * nv])?;
    let bu = Surface::new(u, v, upper_poles, vec![1.; nu * nv])?;
    let bridge = build_graph_slab(&bl, &bu, axes, tolerance_mm).map_err(Slab)?;
    // Independently measure actual seam differentials on the source
    // restrictions and generated bridge, rather than trusting formulas.
    let order = if continuity == G1 { 1 } else { 2 };
    let mut gap = 0.0_f64;
    let mut angle = 0.0_f64;
    let mut shape = 0.0_f64;
    for (k, outside) in [lt, rt].into_iter().enumerate() {
        let [a, b] = domain(&bu, 1 - axis);
        for i in 0..=16 {
            let mut uv = [0.; 2];
            uv[axis] = new_domain[k];
            uv[1 - axis] = if i == 16 {
                b
            } else {
                a + (b - a) * i as f64 / 16.
            };
            let m = compare_ordered(
                &outside.jet_ordered(uv[0], uv[1], order)?,
                &bu.jet_ordered(uv[0], uv[1], order)?,
                NormalAlignment::Same,
                order,
            )?;
            gap = gap.max(m.position_gap_mm);
            angle = angle.max(m.normal_angle_deg.unwrap_or(f64::INFINITY));
            if let Some(s) = m.shape_operator_gap {
                shape = shape.max(s);
            }
        }
    }
    let shape_gap = (order == 2).then_some(shape);
    if gap > tolerance_mm || angle > 1e-7 || shape_gap.is_some_and(|s| s > 1e-8) {
        return Err(Continuity {
            gap_mm: gap,
            angle_deg: angle,
            shape_gap,
        });
    }
    let cells = [left, bridge, right];
    let fused = fuse_graph_slabs(&cells, tolerance_mm).map_err(Fusion)?;
    Ok(GraphSlabRidgeBlend {
        fused,
        cells,
        upper_operands,
        continuity,
        half_width_mm,
        max_seam_gap_mm: gap,
        max_normal_angle_deg: angle,
        max_shape_operator_gap: shape_gap,
    })
}
