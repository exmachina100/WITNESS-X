//! Partial-footprint regularized cell Booleans on exact affine projected
//! graph slabs. Preserve individual certified slab cells; do not fuse
//! touching faces or claim a single manifold output.
use super::{
    build_graph_slab, graph_slab_boolean, EmbeddedGraphSlab, GraphLensBooleanOp,
    GraphLensSourceFace, GraphSlabBooleanError, GraphSlabError, Positive,
};
use crate::{nurbs::Surface, refine::restrict_surface, Error};

pub type GraphSlabFootprint = [[f64; 2]; 2];
const FIDELITY_MM: f64 = 1e-8;
#[derive(Clone, Debug, PartialEq)]
pub struct GraphSlabCell {
    pub solid: EmbeddedGraphSlab,
    /// Increasing bounds along the two declared world projection axes.
    pub footprint: GraphSlabFootprint,
    pub lower: GraphLensSourceFace,
    pub upper: GraphLensSourceFace,
    /// Conservative L1 control-coefficient discrepancy bound to the
    /// exact polynomial restriction, hence an upper bound on full-cell
    /// positional deviation (including height arithmetic roundoff).
    pub max_source_fidelity_bound_mm: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct GraphSlabPartialResult {
    /// Positive-volume individually certified cells. Interiors disjoint;
    /// touching cell faces are NOT fused into a single manifold solid.
    pub components: Vec<GraphSlabCell>,
    pub boundary_contact_possible: bool,
    /// Outward-rounded sum for the actual stored native output cells.
    pub volume_bounds_mm3: [f64; 2],
}
#[derive(Clone, Debug, PartialEq)]
pub enum GraphSlabPartialError {
    InvalidInput,
    UnsupportedProjection,
    UnsupportedCut,
    RestrictionBound,
    UnresolvedOrder,
    NumericRange,
    Geometry(Error),
    Slab(GraphSlabError),
    Boolean(GraphSlabBooleanError),
}
impl From<Error> for GraphSlabPartialError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl From<GraphSlabError> for GraphSlabPartialError {
    fn from(e: GraphSlabError) -> Self {
        Self::Slab(e)
    }
}
impl From<GraphSlabBooleanError> for GraphSlabPartialError {
    fn from(e: GraphSlabBooleanError) -> Self {
        Self::Boolean(e)
    }
}
type R<T> = Result<T, GraphSlabPartialError>;

// Error-free transform for bounded normal binary64 arithmetic. Refuse
// the subnormal regime rather than treating an underflowed residual as a
// proof. Zero operands are exact. Used for projection and native cuts.
pub(super) fn exact_add(a: f64, b: f64) -> Option<f64> {
    let s = a + b;
    if !s.is_finite() || [a, b, s].iter().any(|v| *v != 0. && v.abs() < 1e-200) {
        return None;
    }
    let bp = s - a;
    let e = (a - (s - bp)) + (b - bp);
    (e == 0.).then_some(s)
}
pub(super) fn exact_sub(a: f64, b: f64) -> Option<f64> {
    exact_add(a, -b)
}
pub(super) fn exact_mul(a: f64, b: f64) -> Option<f64> {
    let p = a * b;
    if !p.is_finite() {
        return None;
    }
    if a == 0. || b == 0. {
        return Some(p);
    }
    if p.abs() < 1e-180 || a.abs() < 1e-180 || b.abs() < 1e-180 {
        return None;
    }
    (a.mul_add(b, -p) == 0.).then_some(p)
}
#[derive(Clone, Copy)]
struct Projection {
    ends: [[f64; 2]; 2],
    rect: GraphSlabFootprint,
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
        .ok_or(GraphSlabPartialError::InvalidInput)
}
fn projection(s: &Surface, axes: [usize; 3]) -> R<Projection> {
    use GraphSlabPartialError::*;
    let (u, v) = s.axes();
    let nu = u.pole_count();
    let nv = v.pole_count();
    let x: Vec<_> = (0..nu).map(|i| s.poles()[i][axes[0]]).collect();
    let y: Vec<_> = (0..nv).map(|j| s.poles()[j * nu][axes[1]]).collect();
    let prove = |p: &[f64]| -> R<[f64; 2]> {
        if p.iter().any(|x| !x.is_finite() || x.abs() > 1e9) {
            return Err(UnsupportedProjection);
        }
        let step = exact_sub(p[1], p[0]).ok_or(UnsupportedProjection)?;
        if step.abs() < 1e-8 || p.windows(2).any(|w| exact_sub(w[1], w[0]) != Some(step)) {
            return Err(UnsupportedProjection);
        }
        Ok([p[0], *p.last().ok_or(UnsupportedProjection)?])
    };
    let ends = [prove(&x)?, prove(&y)?];
    let rect = ends.map(|[a, b]| [a.min(b), a.max(b)]);
    Ok(Projection { ends, rect })
}
fn fraction(ends: [f64; 2], cut: f64) -> R<f64> {
    use GraphSlabPartialError::UnsupportedCut;
    if cut == ends[0] {
        return Ok(0.);
    }
    if cut == ends[1] {
        return Ok(1.);
    }
    let d = exact_sub(cut, ends[0]).ok_or(UnsupportedCut)?;
    let extent = exact_sub(ends[1], ends[0]).ok_or(UnsupportedCut)?;
    let f = d / extent;
    if !(0. < f && f < 1.) || exact_mul(f, extent) != Some(d) || (f * 65536.).fract() != 0. {
        return Err(UnsupportedCut);
    }
    Ok(f)
}
fn native_parameter(domain: [f64; 2], f: f64) -> R<f64> {
    use GraphSlabPartialError::UnsupportedCut;
    if f == 0. {
        return Ok(domain[0]);
    }
    if f == 1. {
        return Ok(domain[1]);
    }
    let d = exact_sub(domain[1], domain[0]).ok_or(UnsupportedCut)?;
    let t = exact_add(domain[0], exact_mul(f, d).ok_or(UnsupportedCut)?).ok_or(UnsupportedCut)?;
    if !(domain[0] < t && t < domain[1]) {
        return Err(UnsupportedCut);
    }
    Ok(t)
}
#[derive(Clone, Copy)]
struct I {
    lo: f64,
    hi: f64,
}
impl I {
    fn point(x: f64) -> Self {
        Self { lo: x, hi: x }
    }
    fn scale(self, w: f64) -> Self {
        if w == 0. {
            return Self::point(0.);
        }
        if w == 1. {
            return self;
        }
        if self.lo == self.hi {
            if let Some(p) = exact_mul(self.lo, w) {
                return Self::point(p);
            }
        }
        Self {
            lo: (self.lo * w).next_down(),
            hi: (self.hi * w).next_up(),
        }
    }
    fn add(self, b: Self) -> Self {
        if self.lo == self.hi && b.lo == b.hi {
            if let Some(p) = exact_add(self.lo, b.lo) {
                return Self::point(p);
            }
        }
        Self {
            lo: (self.lo + b.lo).next_down(),
            hi: (self.hi + b.hi).next_up(),
        }
    }
    fn blend(self, b: Self, t: f64) -> Self {
        self.scale(1. - t).add(b.scale(t))
    }
    fn error(self, p: f64) -> f64 {
        if self.lo == p && self.hi == p {
            return 0.;
        }
        ((p - self.lo).abs().max((p - self.hi).abs())).next_up()
    }
}
/// Independent polynomial blossom on exact dyadic interval parameters.
/// With d-i arguments at the left cut and i at the right, this encloses
/// each exact restricted Bernstein coefficient, without intermediate
/// division by a potentially non-dyadic ratio. We compare this reference
/// to the canonical knot-insertion output; never fit or snap controls.
fn blossom(points: &[I], bounds: [f64; 2], i: usize) -> I {
    let mut p = points.to_vec();
    let d = p.len() - 1;
    for k in 0..d {
        let t = if k < d - i { bounds[0] } else { bounds[1] };
        for j in 0..d - k {
            p[j] = p[j].blend(p[j + 1], t)
        }
    }
    p[0]
}
fn restriction_bound(original: &Surface, restricted: &Surface, f: [[f64; 2]; 2]) -> R<f64> {
    let (u, v) = original.axes();
    let (nu, nv) = (u.pole_count(), v.pole_count());
    if restricted.axes().0.pole_count() != nu || restricted.axes().1.pole_count() != nv {
        return Err(GraphSlabPartialError::RestrictionBound);
    }
    let mut bound = 0.0_f64;
    for i in 0..nu {
        let rows: Vec<[I; 3]> = (0..nv)
            .map(|j| {
                std::array::from_fn(|d| {
                    let p: Vec<_> = (0..nu)
                        .map(|k| I::point(original.poles()[j * nu + k][d]))
                        .collect();
                    blossom(&p, f[0], i)
                })
            })
            .collect();
        for j in 0..nv {
            let ref_p: [I; 3] = std::array::from_fn(|d| {
                let p: Vec<_> = rows.iter().map(|r| r[d]).collect();
                blossom(&p, f[1], j)
            });
            let point = restricted.poles()[j * nu + i];
            let mut l1 = 0.;
            for d in 0..3 {
                if !ref_p[d].lo.is_finite() || !ref_p[d].hi.is_finite() || ref_p[d].lo > ref_p[d].hi
                {
                    return Err(GraphSlabPartialError::NumericRange);
                }
                let e = ref_p[d].error(point[d]);
                if e > 0. {
                    l1 = (l1 + e).next_up();
                }
            }
            if !l1.is_finite() || l1 > FIDELITY_MM {
                return Err(GraphSlabPartialError::RestrictionBound);
            }
            bound = bound.max(l1);
        }
    }
    Ok(bound)
}
fn restrict_graph(
    s: &Surface,
    axes: [usize; 3],
    map: Projection,
    cell: GraphSlabFootprint,
) -> R<(Surface, f64)> {
    if cell == map.rect {
        return Ok((s.clone(), 0.));
    }
    let mut f = [[0.; 2]; 2];
    let mut b = [[0.; 2]; 2];
    let domains = [s.axes().0.domain(), s.axes().1.domain()];
    for k in 0..2 {
        let a = fraction(map.ends[k], cell[k][0])?;
        let c = fraction(map.ends[k], cell[k][1])?;
        f[k] = [a.min(c), a.max(c)];
        b[k] = [
            native_parameter(domains[k], f[k][0])?,
            native_parameter(domains[k], f[k][1])?,
        ];
    }
    let cut = restrict_surface(s, b)?;
    let actual = projection(&cut, axes)?;
    if actual.rect != cell {
        return Err(GraphSlabPartialError::UnsupportedCut);
    }
    let bound = restriction_bound(s, &cut, f)?;
    Ok((cut, bound))
}
struct Restricted {
    solid: EmbeddedGraphSlab,
    bound: f64,
}
fn restricted(
    s: &EmbeddedGraphSlab,
    map: Projection,
    cell: GraphSlabFootprint,
    tolerance: f64,
) -> R<Restricted> {
    if cell == map.rect {
        return Ok(Restricted {
            solid: s.clone(),
            bound: 0.,
        });
    }
    let (lower, l) = restrict_graph(graph(s, false)?, s.projection_axes(), map, cell)?;
    let (upper, h) = restrict_graph(graph(s, true)?, s.projection_axes(), map, cell)?;
    Ok(Restricted {
        solid: build_graph_slab(&lower, &upper, s.projection_axes(), tolerance)?,
        bound: l.max(h),
    })
}
fn contains(a: GraphSlabFootprint, b: GraphSlabFootprint) -> bool {
    (0..2).all(|k| a[k][0] <= b[k][0] && b[k][1] <= a[k][1])
}
/// If restriction rounded a height coefficient, require every cross-
/// operand comparison to have a strict order margin beyond the source
/// fidelity bounds. Exact restriction can use the existing weak-order
/// semantics. No near-equality tolerance is used to choose topology.
fn robust_order(a: &Restricted, b: &Restricted) -> R<()> {
    if a.bound == 0. && b.bound == 0. {
        return Ok(());
    }
    let z = a.solid.projection_axes()[2];
    let margin = (a.bound + b.bound).next_up();
    for x in [graph(&a.solid, false)?, graph(&a.solid, true)?] {
        for y in [graph(&b.solid, false)?, graph(&b.solid, true)?] {
            if x.poles().len() != y.poles().len() {
                return Err(GraphSlabPartialError::UnsupportedProjection);
            }
            let mut order = 0i8;
            for (p, q) in x.poles().iter().zip(y.poles()) {
                let d = p[z] - q[z];
                if !d.is_finite() {
                    return Err(GraphSlabPartialError::NumericRange);
                }
                let sign = if d.next_down() > margin {
                    1
                } else if (-d).next_down() > margin {
                    -1
                } else {
                    return Err(GraphSlabPartialError::UnresolvedOrder);
                };
                if order != 0 && order != sign {
                    return Err(GraphSlabPartialError::UnresolvedOrder);
                }
                order = sign;
            }
        }
    }
    Ok(())
}
/// Rectangular footprint cell decomposition of union/intersection/A-minus-B.
/// Every returned component is a separately certified native six-face
/// curved solid; common cell faces remain separate. Require exact affine
/// separable world projection and exact dyadic cut/native correspondence.
/// Reuse canonical native knot-insertion restriction, independently bound
/// its polynomial coefficient fidelity by blossom, then re-prove each
/// slab and apply the existing coefficient-order Boolean on common cells.
/// Unsupported cuts/crossings fail atomically; no silent snapping.
pub fn graph_slab_partial_boolean(
    a: &EmbeddedGraphSlab,
    b: &EmbeddedGraphSlab,
    op: GraphLensBooleanOp,
    tolerance_mm: f64,
) -> R<GraphSlabPartialResult> {
    use GraphLensBooleanOp::*;
    use GraphSlabPartialError::*;
    if a.projection_axes() != b.projection_axes()
        || !tolerance_mm.is_finite()
        || !(0. < tolerance_mm && tolerance_mm <= 0.01)
    {
        return Err(InvalidInput);
    }
    let axes = a.projection_axes();
    let ar = projection(graph(a, false)?, axes)?;
    let br = projection(graph(b, false)?, axes)?;
    let cuts: [Vec<f64>; 2] = std::array::from_fn(|k| {
        let mut p = vec![ar.rect[k][0], ar.rect[k][1], br.rect[k][0], br.rect[k][1]];
        p.sort_by(f64::total_cmp);
        p.dedup();
        p
    });
    let mut components = Vec::new();
    let mut total = Positive::exact(0.);
    let mut contact = false;
    for x in cuts[0].windows(2) {
        for y in cuts[1].windows(2) {
            let cell = [[x[0], x[1]], [y[0], y[1]]];
            let ca = contains(ar.rect, cell);
            let cb = contains(br.rect, cell);
            let keep = match op {
                Intersection => ca && cb,
                Union => ca || cb,
                Difference => ca,
            };
            if !keep {
                continue;
            }
            let mut emitted = Vec::new();
            if ca && cb {
                let a = restricted(a, ar, cell, tolerance_mm)?;
                let b = restricted(b, br, cell, tolerance_mm)?;
                robust_order(&a, &b)?;
                let bound = a.bound.max(b.bound);
                let result = graph_slab_boolean(&a.solid, &b.solid, op, tolerance_mm)?;
                contact |= result.boundary_contact_possible;
                for c in result.components {
                    emitted.push(GraphSlabCell {
                        solid: c.solid,
                        footprint: cell,
                        lower: c.lower,
                        upper: c.upper,
                        max_source_fidelity_bound_mm: bound,
                    });
                }
            } else {
                let (s, map, operand) = if ca { (a, ar, 0) } else { (b, br, 1) };
                let r = restricted(s, map, cell, tolerance_mm)?;
                emitted.push(GraphSlabCell {
                    solid: r.solid,
                    footprint: cell,
                    lower: GraphLensSourceFace {
                        operand,
                        face_id: s.lower_face_id(),
                    },
                    upper: GraphLensSourceFace {
                        operand,
                        face_id: s.upper_face_id(),
                    },
                    max_source_fidelity_bound_mm: r.bound,
                });
            }
            for c in emitted {
                let [lo, hi] = c.solid.volume_bounds_mm3();
                total = total.add(Positive { lo, hi });
                for prev in &components {
                    let prev: &GraphSlabCell = prev;
                    if prev.footprint != c.footprint
                        && (0..2).all(|k| {
                            prev.footprint[k][0] <= c.footprint[k][1]
                                && c.footprint[k][0] <= prev.footprint[k][1]
                        })
                    {
                        contact = true;
                    }
                }
                components.push(c);
            }
        }
    }
    if !total.lo.is_finite() || !total.hi.is_finite() || (!components.is_empty() && total.lo <= 0.)
    {
        return Err(NumericRange);
    }
    Ok(GraphSlabPartialResult {
        components,
        boundary_contact_possible: contact,
        volume_bounds_mm3: [total.lo, total.hi],
    })
}

/// Reuse the same independent blossom certificate for a subdivision
/// intended for exact contact topology. No bounded nonzero error may
/// be used to infer wall coincidence.
pub(super) fn exact_slab_footprint(s: &EmbeddedGraphSlab) -> R<GraphSlabFootprint> {
    Ok(projection(graph(s, false)?, s.projection_axes())?.rect)
}

pub(super) fn exact_slab_restriction(
    s: &EmbeddedGraphSlab,
    cell: GraphSlabFootprint,
    tolerance_mm: f64,
) -> R<EmbeddedGraphSlab> {
    let map = projection(graph(s, false)?, s.projection_axes())?;
    if !contains(map.rect, cell) {
        return Err(GraphSlabPartialError::UnsupportedCut);
    }
    let r = restricted(s, map, cell, tolerance_mm)?;
    if r.bound != 0. {
        return Err(GraphSlabPartialError::RestrictionBound);
    }
    Ok(r.solid)
}
