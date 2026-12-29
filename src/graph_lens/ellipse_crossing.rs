//! Exact isolated conic crossing of two curved graph supports. The
//! complete polynomial height-difference proof establishes the entire
//! unique closed branch, independent of numerical tracing.
use super::slab_partial::{exact_add, exact_mul, exact_sub};
use crate::{
    intersection::{
        partition_surface_pair_by_pcurves, validate_paired_pcurves, PairedPartitionError,
        PairedPcurveLoop, PairedPcurveSegment, PairedSurfacePartition, PcurveError,
    },
    nurbs::{Axis, Surface},
    trim::UvCurve,
    Error,
};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GraphEllipseSpec {
    /// World center and semiaxes in declared projected coordinate order.
    pub center: [f64; 2],
    pub radii: [f64; 2],
    /// Nonzero signed multiplier of the complete height-difference
    /// polynomial ((x-cx)/rx)^2+((y-cy)/ry)^2-1.
    pub height_scale_mm: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub enum GraphEllipseError {
    InvalidInput,
    UnsupportedProjection {
        side: usize,
    },
    InexactArithmetic,
    BoundaryContact,
    CoefficientMismatch {
        canonical_pole: [usize; 2],
        actual: f64,
        expected: f64,
    },
    Geometry(Error),
    Pcurve(PcurveError),
    Partition(PairedPartitionError),
    Closure,
}
impl From<Error> for GraphEllipseError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl std::fmt::Display for GraphEllipseError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "exact graph ellipse: {self:?}")
    }
}
impl std::error::Error for GraphEllipseError {}
#[derive(Clone, Debug, PartialEq)]
pub struct GraphEllipseIntersection {
    pub paired: PairedPcurveLoop,
    pub partition: PairedSurfacePartition,
    pub spec: GraphEllipseSpec,
    pub projection_axes: [usize; 3],
    /// Strict conservative lower bound on norm of the world-projected
    /// gradient of the height difference anywhere on the ellipse.
    /// Proves the two graph normals are nonparallel on the whole branch.
    pub transverse_gradient_lower_bound: f64,
}
type R<T> = Result<T, GraphEllipseError>;
fn add(a: f64, b: f64) -> R<f64> {
    exact_add(a, b).ok_or(GraphEllipseError::InexactArithmetic)
}
fn sub(a: f64, b: f64) -> R<f64> {
    exact_sub(a, b).ok_or(GraphEllipseError::InexactArithmetic)
}
fn mul(a: f64, b: f64) -> R<f64> {
    exact_mul(a, b).ok_or(GraphEllipseError::InexactArithmetic)
}
fn div(a: f64, b: f64) -> R<f64> {
    let q = a / b;
    if !q.is_finite() || exact_mul(q, b) != Some(a) {
        return Err(GraphEllipseError::InexactArithmetic);
    }
    Ok(q)
}
struct Projection {
    native_to_world: [usize; 2],
    ends: [[f64; 2]; 2],
    bounds: [[f64; 2]; 2],
    domains: [[f64; 2]; 2],
    heights: [[f64; 3]; 3],
}
impl Projection {
    fn new(s: &Surface, axes: [usize; 3], side: usize) -> R<Self> {
        let bad = || GraphEllipseError::UnsupportedProjection { side };
        if s.axes().0.degree() != 2
            || s.axes().1.degree() != 2
            || s.poles().len() != 9
            || s.weights().iter().any(|w| *w != 1.)
        {
            return Err(bad());
        }
        let p = s.poles();
        let varying = (0..2)
            .filter(|&k| p[1][axes[k]] != p[0][axes[k]])
            .collect::<Vec<_>>();
        let [u] = varying.as_slice() else {
            return Err(bad());
        };
        let map = [*u, 1 - *u];
        let u_points = [p[0][axes[map[0]]], p[1][axes[map[0]]], p[2][axes[map[0]]]];
        let v_points = [p[0][axes[map[1]]], p[3][axes[map[1]]], p[6][axes[map[1]]]];
        let series = [u_points, v_points];
        for q in series {
            let d = sub(q[1], q[0])?;
            if d == 0. || sub(q[2], q[1])? != d {
                return Err(bad());
            }
        }
        for j in 0..3 {
            for i in 0..3 {
                if p[j * 3 + i][axes[map[0]]] != series[0][i]
                    || p[j * 3 + i][axes[map[1]]] != series[1][j]
                {
                    return Err(bad());
                }
            }
        }
        let ends = series.map(|q| [q[0], q[2]]);
        let mut bounds = [[0.; 2]; 2];
        for k in 0..2 {
            bounds[map[k]] = [ends[k][0].min(ends[k][1]), ends[k][0].max(ends[k][1])];
        }
        let heights = std::array::from_fn(|j| {
            std::array::from_fn(|i| {
                let canonical = [i, j];
                let native = std::array::from_fn::<_, 2, _>(|k| {
                    let n = canonical[map[k]];
                    if ends[k][0] < ends[k][1] {
                        n
                    } else {
                        2 - n
                    }
                });
                p[native[1] * 3 + native[0]][axes[2]]
            })
        });
        Ok(Self {
            native_to_world: map,
            ends,
            bounds,
            domains: [s.axes().0.domain(), s.axes().1.domain()],
            heights,
        })
    }
    fn native(&self, p: [f64; 2]) -> R<[f64; 2]> {
        let mut out = [0.; 2];
        for (k, out) in out.iter_mut().enumerate() {
            let start = self.ends[k][0];
            let t = div(
                sub(p[self.native_to_world[k]], start)?,
                sub(self.ends[k][1], start)?,
            )?;
            let [a, b] = self.domains[k];
            *out = add(a, mul(t, sub(b, a)?)?)?;
        }
        Ok(out)
    }
}

/// Certify the *whole* original height-difference polynomial to be a
/// specified strict interior ellipse, over a shared world rectangular
/// affine projection of two original unit-weight biquadratic graphs.
/// Supports may independently swap/reverse native axes and have
/// different affine native domains. Exact dyadic arithmetic is required
/// for all coefficient proof and native pcurve mappings. The conic
/// difference has one isolated regular closed branch and no other
/// zeros in the rectangle. Construct rational quadratic paired UV
/// paths using exact alternating weights 1,1,2 / 2,1,1. Each quarter
/// ellipse is an exact rational half-angle representation, not a
/// sampled fit. Alternating endpoint speeds give continuous first
/// derivatives across all four joins, including closure. Reuse native
/// paired-lift verification and actual complementary trim partitions;
/// unsupported graph projections, inconclusive coefficients, domain
/// contact or unadmitted native loops refuse.
pub fn intersect_graph_ellipse(
    a: &Surface,
    b: &Surface,
    axes: [usize; 3],
    spec: GraphEllipseSpec,
    tolerance_mm: f64,
) -> R<GraphEllipseIntersection> {
    use GraphEllipseError::*;
    if axes.iter().any(|&k| k >= 3)
        || axes[0] == axes[1]
        || axes[0] == axes[2]
        || axes[1] == axes[2]
        || spec.center.iter().any(|x| !x.is_finite())
        || spec.radii.iter().any(|x| !x.is_finite() || *x <= 0.)
        || !spec.height_scale_mm.is_finite()
        || spec.height_scale_mm == 0.
        || !tolerance_mm.is_finite()
        || !(0. < tolerance_mm && tolerance_mm <= 0.01)
    {
        return Err(InvalidInput);
    }
    let pa = Projection::new(a, axes, 0)?;
    let pb = Projection::new(b, axes, 1)?;
    if pa.bounds != pb.bounds {
        return Err(UnsupportedProjection { side: 1 });
    }
    let mut bounds = [[0.; 2]; 2];
    let mut squares = [[0.; 3]; 2];
    for k in 0..2 {
        bounds[k] = [
            sub(spec.center[k], spec.radii[k])?,
            add(spec.center[k], spec.radii[k])?,
        ];
        if !(pa.bounds[k][0] < bounds[k][0]
            && bounds[k][0] < bounds[k][1]
            && bounds[k][1] < pa.bounds[k][1])
        {
            return Err(BoundaryContact);
        }
        let [l, h] = pa.bounds[k];
        let x = div(sub(l, spec.center[k])?, spec.radii[k])?;
        let y = div(sub(h, spec.center[k])?, spec.radii[k])?;
        squares[k] = [mul(x, x)?, mul(x, y)?, mul(y, y)?];
    }
    for j in 0..3 {
        for i in 0..3 {
            let actual = sub(pa.heights[j][i], pb.heights[j][i])?;
            let expected = mul(
                spec.height_scale_mm,
                sub(add(squares[0][i], squares[1][j])?, 1.)?,
            )?;
            if actual != expected {
                return Err(CoefficientMismatch {
                    canonical_pole: [i, j],
                    actual,
                    expected,
                });
            }
        }
    }
    let gradient =
        (mul(2., spec.height_scale_mm.abs())? / spec.radii[0].max(spec.radii[1])).next_down();
    if !gradient.is_finite() || gradient <= 0. {
        return Err(InexactArithmetic);
    }
    let [[xl, xh], [yl, yh]] = bounds;
    let [cx, cy] = spec.center;
    let ends = [[xh, cy], [cx, yh], [xl, cy], [cx, yl]];
    let corners = [[xh, yh], [xl, yh], [xl, yl], [xh, yl]];
    let mut segments = Vec::new();
    for i in 0..4 {
        let points = [ends[i], corners[i], ends[(i + 1) % 4]];
        let w = if i % 2 == 0 {
            vec![1., 1., 2.]
        } else {
            vec![2., 1., 1.]
        };
        let t = i as f64;
        let axis = Axis::new(2, vec![t, t, t, t + 1., t + 1., t + 1.])?;
        let ca = UvCurve::new(
            axis.clone(),
            points
                .into_iter()
                .map(|p| pa.native(p))
                .collect::<R<Vec<_>>>()?,
            w.clone(),
        )?;
        let cb = UvCurve::new(
            axis,
            points
                .into_iter()
                .map(|p| pb.native(p))
                .collect::<R<Vec<_>>>()?,
            w,
        )?;
        let evidence = validate_paired_pcurves(a, b, &ca, &cb, tolerance_mm).map_err(Pcurve)?;
        segments.push(PairedPcurveSegment {
            a: ca,
            b: cb,
            evidence,
        });
    }
    let mut join_gap = 0.0_f64;
    for i in 0..4 {
        let next = &segments[(i + 1) % 4];
        for (left, right, projection) in [
            (&segments[i].a, &next.a, &pa),
            (&segments[i].b, &next.b, &pb),
        ] {
            if left.poles().last() != right.poles().first() {
                return Err(Closure);
            }
            let d = left.jet(left.axis().domain()[1])?[1];
            let e = right.jet(right.axis().domain()[0])?[1];
            let w = projection.domains.map(|p| p[1] - p[0]);
            let g = ((d[0] - e[0]) / w[0]).hypot((d[1] - e[1]) / w[1]);
            if !g.is_finite() || g > 1e-10 {
                return Err(Closure);
            }
            join_gap = join_gap.max(g);
        }
    }
    let paired = PairedPcurveLoop {
        max_lift_gap_bound_mm: segments
            .iter()
            .map(|s| s.evidence.lift_gap_bound_mm)
            .fold(0., f64::max),
        max_sample_gap_mm: segments
            .iter()
            .map(|s| s.evidence.max_sample_gap_mm)
            .fold(0., f64::max),
        segments,
        closure_adjustment_mm: 0.,
        normalized_closure_adjustment: 0.,
        max_join_derivative_gap: join_gap,
    };
    let partition =
        partition_surface_pair_by_pcurves(a, b, &paired, tolerance_mm).map_err(Partition)?;
    Ok(GraphEllipseIntersection {
        paired,
        partition,
        spec,
        projection_axes: axes,
        transverse_gradient_lower_bound: gradient,
    })
}
