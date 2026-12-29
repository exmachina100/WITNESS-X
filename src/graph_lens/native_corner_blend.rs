//! Exact bounded spherical corner joining three cylindrical edge blends
//! and original orthogonal affine planar faces. No general corner solver.
use super::slab_partial::{exact_add, exact_mul};
use crate::{
    cross,
    differential::{compare_ordered, NormalAlignment},
    distance,
    intersection::{validate_paired_pcurves, PairedPcurveSegment, PcurveError},
    norm,
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, UvCurve},
    Error, Point,
};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativeCornerBlendSpec {
    pub axes: [usize; 3],
    pub signs: [i8; 3],
    pub radius_mm: f64,
    pub position_tolerance_mm: f64,
    pub normal_tolerance_deg: f64,
    /// Numerical tolerance around the analytically nonzero shape gap 1/r.
    /// This is not a G2 continuity claim or target of zero.
    pub shape_diagnostic_tolerance_per_mm: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub enum NativeCornerBlendError {
    InvalidInput,
    IncompatibleSource {
        face: usize,
    },
    NoncoincidentCorner,
    IncompatibleExtents {
        axis: usize,
    },
    RadiusOverlap {
        axis: usize,
        length_mm: f64,
    },
    /// Some exact common rational homogeneous gauges can be represented only
    /// at a restricted set of radii in binary64. Refuse rather than fit.
    InexactArithmetic,
    Geometry(Error),
    PairedTrim(PcurveError),
    Residual {
        metric: &'static str,
        value: f64,
        target: f64,
    },
}
impl From<Error> for NativeCornerBlendError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl From<PcurveError> for NativeCornerBlendError {
    fn from(e: PcurveError) -> Self {
        Self::PairedTrim(e)
    }
}
impl std::fmt::Display for NativeCornerBlendError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "native spherical corner: {self:?}")
    }
}
impl std::error::Error for NativeCornerBlendError {}
type R<T> = Result<T, NativeCornerBlendError>;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NativeCornerFace {
    Original(usize),
    /// Edge strip identified by its axial local coordinate.
    Edge(usize),
    Cap,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NativeCornerSeam {
    pub faces: [NativeCornerFace; 2],
    pub ring_arcs: [usize; 2],
    pub ring_forward: [bool; 2],
    /// Normalized subinterval within the corresponding actual ring arc.
    /// The equator has two cap arcs paired to two subintervals of one cylinder arc.
    pub ring_spans: [[f64; 2]; 2],
    pub paired: PairedPcurveSegment,
    pub max_position_gap_mm: f64,
    pub max_normal_angle_deg: f64,
    /// Nonzero expected jump 1/r on both plane/cylinder and cylinder/sphere.
    pub max_shape_gap_per_mm: f64,
    pub max_shape_gap_error_per_mm: f64,
    pub independent_stations: usize,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativeCornerCertificate {
    pub radius_mm: f64,
    pub original_lengths_mm: [f64; 3],
    /// Entire cap support square, not just the retained quarter-disk.
    pub cap_jacobian_area_lower_mm2_per_native_uv: f64,
    pub edge_jacobian_area_lower_mm2_per_native_uv: f64,
    pub expected_shape_gap_per_mm: f64,
    pub exact_sphere_gauge_coefficients: usize,
    pub exact_g1_all_nine_seams: bool,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativeCornerEvidence {
    pub cap_stations: usize,
    pub edge_stations: usize,
    pub max_edge_radius_gap_mm: f64,
    pub minimum_edge_jacobian_area_mm2_per_native_uv: f64,
    pub max_cap_radius_gap_mm: f64,
    pub minimum_cap_jacobian_area_mm2_per_native_uv: f64,
    pub max_paired_lift_bound_mm: f64,
    pub max_original_seam_position_gap_mm: f64,
    pub max_seam_normal_angle_deg: f64,
    pub max_shape_gap_error_per_mm: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NativeCornerBlend {
    /// Original source indexed by its local normal coordinate.
    pub retained: [FreeTrimRegion; 3],
    /// Cylindrical side strips indexed by local axial coordinate.
    pub edges: [FreeTrimRegion; 3],
    /// Native stereographic rational support trimmed to the true octant.
    pub cap: FreeTrimRegion,
    pub seams: Vec<NativeCornerSeam>,
    pub certificate: NativeCornerCertificate,
    pub evidence: NativeCornerEvidence,
}
impl NativeCornerBlend {
    pub fn face(&self, id: NativeCornerFace) -> Option<&FreeTrimRegion> {
        match id {
            NativeCornerFace::Original(i) => self.retained.get(i),
            NativeCornerFace::Edge(i) => self.edges.get(i),
            NativeCornerFace::Cap => Some(&self.cap),
        }
    }
}
fn others(i: usize) -> [usize; 2] {
    match i {
        0 => [1, 2],
        1 => [0, 2],
        _ => [0, 1],
    }
}
fn axis(degree: usize, domain: [f64; 2]) -> R<Axis> {
    Ok(Axis::new(
        degree,
        [vec![domain[0]; degree + 1], vec![domain[1]; degree + 1]].concat(),
    )?)
}
fn line(a: [f64; 2], b: [f64; 2], domain: [f64; 2]) -> R<UvCurve> {
    Ok(UvCurve::new(axis(1, domain)?, vec![a, b], vec![1.; 2])?)
}
fn rect(s: &Surface, u: [f64; 2], v: [f64; 2]) -> R<FreeTrimRegion> {
    let p = [[u[0], v[0]], [u[1], v[0]], [u[1], v[1]], [u[0], v[1]]];
    let ring = (0..4)
        .map(|i| line(p[i], p[(i + 1) % 4], [0., 1.]))
        .collect::<R<Vec<_>>>()?;
    Ok(FreeTrimRegion::new(s.clone(), ring, vec![])?)
}
fn world(origin: Point, local: Point, spec: NativeCornerBlendSpec) -> R<Point> {
    let mut p = origin;
    for k in 0..3 {
        p[spec.axes[k]] = exact_add(origin[spec.axes[k]], f64::from(spec.signs[k]) * local[k])
            .ok_or(NativeCornerBlendError::InexactArithmetic)?;
    }
    Ok(p)
}
fn original_uv(normal: usize, lateral: usize, axial: usize, r: f64, v: f64) -> [f64; 2] {
    let indices = others(normal);
    std::array::from_fn(|k| {
        if indices[k] == lateral {
            r
        } else {
            debug_assert_eq!(indices[k], axial);
            v
        }
    })
}
fn gate(metric: &'static str, value: f64, target: f64) -> R<()> {
    if !value.is_finite() || value > target {
        return Err(NativeCornerBlendError::Residual {
            metric,
            value,
            target,
        });
    }
    Ok(())
}
fn ratio(r: f64, n: i32, d: i32) -> R<f64> {
    let d = f64::from(d);
    let v = exact_mul(r, f64::from(n)).ok_or(NativeCornerBlendError::InexactArithmetic)?;
    let q = v / d;
    if exact_mul(q, d) != Some(v) {
        return Err(NativeCornerBlendError::InexactArithmetic);
    }
    Ok(q)
}
// Exact homogeneous stereographic polynomial multiplied by the positive
// Q(u)=3+(7/2)u-6u². Its degree-(4,2) Bernstein W coefficients max at 8,
// so normalization by 8 is dyadic. Coefficients below are W/8 times 64,
// and Euclidean local coordinate ratios (X/W,Y/W,Z/W) in units of r.
// Formula before cancellation:
// W=1+u²+v², X=W-2u, Y=W-2v, Z=2(u²+v²).
const WEIGHTS_64: [u8; 15] = [24, 31, 34, 40, 8, 24, 31, 34, 40, 8, 48, 62, 64, 61, 12];
const RATIOS: [[[i32; 2]; 3]; 15] = [
    [[1, 1], [1, 1], [0, 1]],
    [[19, 31], [1, 1], [0, 1]],
    [[1, 51], [1, 1], [4, 17]],
    [[0, 1], [1, 1], [19, 20]],
    [[0, 1], [1, 1], [1, 1]],
    [[1, 1], [0, 1], [0, 1]],
    [[19, 31], [0, 1], [0, 1]],
    [[1, 51], [2, 17], [4, 17]],
    [[0, 1], [19, 40], [19, 20]],
    [[0, 1], [1, 2], [1, 1]],
    [[1, 1], [0, 1], [1, 1]],
    [[25, 31], [0, 1], [1, 1]],
    [[23, 48], [1, 16], [17, 16]],
    [[21, 61], [19, 61], [80, 61]],
    [[1, 3], [1, 3], [4, 3]],
];
// Independent integer power-to-Bernstein reconstruction of Q*W and Q*N.
// Scaling by 48 clears every binomial denominator for degree (4,2).
fn choose_integer(n: usize, k: usize) -> i64 {
    if k > n {
        return 0;
    }
    (0..k).fold(1_i64, |a, j| a * (n - j) as i64 / (j + 1) as i64)
}
fn coefficient48(i: usize, j: usize, monomials: &[(usize, usize, i64)]) -> i64 {
    let mut sum = 0;
    for (k, q) in [(0, 6), (1, 7), (2, -12)] {
        for &(a, b, n) in monomials {
            let a = a + k;
            if a <= i && b <= j {
                let numerator = 24 * q * n * choose_integer(i, a) * choose_integer(j, b);
                let denominator = choose_integer(4, a) * choose_integer(2, b);
                debug_assert_eq!(numerator % denominator, 0);
                sum += numerator / denominator;
            }
        }
    }
    sum
}
fn check_exact_gauge() -> R<()> {
    let w = [(0, 0, 1), (2, 0, 1), (0, 2, 1)];
    let x = [(0, 0, 1), (2, 0, 1), (0, 2, 1), (1, 0, -2)];
    let y = [(0, 0, 1), (2, 0, 1), (0, 2, 1), (0, 1, -2)];
    let z = [(2, 0, 2), (0, 2, 2)];
    for j in 0..3 {
        for i in 0..5 {
            let k = j * 5 + i;
            let cw = coefficient48(i, j, &w);
            if cw != 6 * i64::from(WEIGHTS_64[k]) || cw <= 0 {
                return Err(NativeCornerBlendError::InexactArithmetic);
            }
            for (c, [n, d]) in [&x[..], &y[..], &z[..]].into_iter().zip(RATIOS[k]) {
                if cw * i64::from(n) != coefficient48(i, j, c) * i64::from(d) {
                    return Err(NativeCornerBlendError::InexactArithmetic);
                }
            }
        }
    }
    Ok(())
}
const CAP_UV_SCALE: f64 = 15.;
pub(super) fn cap_surface(origin: Point, spec: NativeCornerBlendSpec) -> R<Surface> {
    check_exact_gauge()?;
    let mut p = Vec::with_capacity(15);
    for row in RATIOS {
        let mut q = [0.; 3];
        for (k, [n, d]) in row.into_iter().enumerate() {
            q[k] = ratio(spec.radius_mm, n, d)?;
        }
        p.push(world(origin, q, spec)?);
    }
    let w = WEIGHTS_64
        .into_iter()
        .map(|w| f64::from(w) / 64.)
        .collect::<Vec<_>>();
    let s = Surface::new(
        axis(4, [0., CAP_UV_SCALE])?,
        axis(2, [0., CAP_UV_SCALE])?,
        p,
        w.clone(),
    )?;
    if s.weights() != w {
        return Err(NativeCornerBlendError::InexactArithmetic);
    }
    Ok(s)
}
// Split exact UV circle at Pythagorean point (12,9). The first
// cap arc is a projective reparameterization of t in [0,1/2] with
// cylinder pcurve weights [5/8,1]. The second is t in [1/2,1] linear.
// Each actual native Bezier weight normalization and pole is dyadic.
fn cap_equator(part: usize) -> R<UvCurve> {
    let (p, w) = if part == 0 {
        (
            vec![[0., 15.], [7.5, 15.], [12., 9.]],
            vec![5. / 16., 0.5, 1.],
        )
    } else {
        (
            vec![[12., 9.], [15., 5.], [15., 0.]],
            vec![5. / 8., 0.75, 1.],
        )
    };
    Ok(UvCurve::new(axis(2, [0., 1.])?, p, w)?)
}
pub(super) fn cap_region(s: Surface) -> R<FreeTrimRegion> {
    Ok(FreeTrimRegion::new(
        s,
        vec![
            line([0., 0.], [15., 0.], [0., 1.])?,
            cap_equator(1)?.reversed_bezier()?,
            cap_equator(0)?.reversed_bezier()?,
            line([0., 15.], [0., 0.], [0., 1.])?,
        ],
        vec![],
    )?)
}
fn edge_strip(origin: Point, k: usize, l: f64, spec: NativeCornerBlendSpec) -> R<FreeTrimRegion> {
    let [a, b] = others(k);
    let r = spec.radius_mm;
    let mut p = vec![];
    for v in [r, l] {
        for xy in [[r, 0.], [0., 0.], [0., r]] {
            let mut q = [0.; 3];
            q[a] = xy[0];
            q[b] = xy[1];
            q[k] = v;
            p.push(world(origin, q, spec)?);
        }
    }
    let s = Surface::new(
        axis(2, [0., 1.])?,
        axis(1, [r, l])?,
        p,
        vec![0.5, 0.5, 1., 0.5, 0.5, 1.],
    )?;
    rect(&s, [0., 1.], [r, l])
}
fn check_seam(
    faces: [NativeCornerFace; 2],
    ring_arcs: [usize; 2],
    ring_forward: [bool; 2],
    ring_spans: [[f64; 2]; 2],
    surfaces: [&Surface; 2],
    curves: [UvCurve; 2],
    spec: NativeCornerBlendSpec,
) -> R<NativeCornerSeam> {
    let [a, b] = curves;
    let evidence =
        validate_paired_pcurves(surfaces[0], surfaces[1], &a, &b, spec.position_tolerance_mm)?;
    let mut result = NativeCornerSeam {
        faces,
        ring_arcs,
        ring_forward,
        ring_spans,
        paired: PairedPcurveSegment { a, b, evidence },
        max_position_gap_mm: 0.,
        max_normal_angle_deg: 0.,
        max_shape_gap_per_mm: 0.,
        max_shape_gap_error_per_mm: 0.,
        independent_stations: 0,
    };
    for j in 0..=20 {
        let f = match j {
            0 => 0.,
            20 => 1.,
            _ => (j as f64 - 0.371) / 20.,
        };
        let mut jets = [[[[0.; 3]; 4]; 4]; 2];
        for (i, c) in [&result.paired.a, &result.paired.b].into_iter().enumerate() {
            let [lo, hi] = c.axis().domain();
            let t = match j {
                0 => lo,
                20 => hi,
                _ => lo + (hi - lo) * f,
            };
            let uv = c.jet(t)?[0];
            jets[i] = surfaces[i].jet_ordered(uv[0], uv[1], 2)?;
        }
        let n = cross(jets[0][1][0], jets[0][0][1]);
        let m = cross(jets[1][1][0], jets[1][0][1]);
        let alignment = if n.iter().zip(m).map(|(x, y)| x * y).sum::<f64>() >= 0. {
            NormalAlignment::Same
        } else {
            NormalAlignment::Opposite
        };
        let q = compare_ordered(&jets[0], &jets[1], alignment, 2)?;
        let angle = q
            .normal_angle_deg
            .ok_or(NativeCornerBlendError::InexactArithmetic)?;
        let shape = q
            .shape_operator_gap
            .ok_or(NativeCornerBlendError::InexactArithmetic)?;
        let shape_error = (shape - 1. / spec.radius_mm).abs();
        gate("seam_gap_mm", q.position_gap_mm, spec.position_tolerance_mm)?;
        gate("seam_normal_angle_deg", angle, spec.normal_tolerance_deg)?;
        gate(
            "shape_gap_error_per_mm",
            shape_error,
            spec.shape_diagnostic_tolerance_per_mm,
        )?;
        result.max_position_gap_mm = result.max_position_gap_mm.max(q.position_gap_mm);
        result.max_normal_angle_deg = result.max_normal_angle_deg.max(angle);
        result.max_shape_gap_per_mm = result.max_shape_gap_per_mm.max(shape);
        result.max_shape_gap_error_per_mm = result.max_shape_gap_error_per_mm.max(shape_error);
        result.independent_stations += 1;
    }
    Ok(result)
}
/// Exact local orthogonal corner profile: actual three original planar
/// rectangles meet at the same origin, each original face normal to its
/// local coordinate i and U/V along the other two in increasing order.
/// All three edge strips have equal positive radius below all extents.
/// Stereographic cap over (U/15)²+(V/15)²≤1 is the negative sphere octant of
/// center (r,r,r), joined to actual cylindrical edge strips at x_i=r.
/// Q(u)>0 (concave, endpoints 3 and 1/2); normalized weights remain exact
/// in binary64 and ratio/corner translations must be exactly representable.
/// Cap is injective with area Jacobian (2r/(15W))² on full square (W≤3).
/// Edge strips are injective with area Jacobian ≥r at all native stations.
/// Cap, strips and retained planes occupy disjoint local coordinate sectors
/// and meet only at their declared boundaries. Sphere/cylinder and
/// cylinder/plane normals match geometrically; shape gap is nonzero 1/r.
/// Not a watertight solid, arbitrary curved corner, G2 or variable-radius junction.
pub fn blend_native_spherical_corner(
    originals: [&Surface; 3],
    spec: NativeCornerBlendSpec,
) -> R<NativeCornerBlend> {
    use NativeCornerBlendError::*;
    let mut axes = spec.axes;
    axes.sort_unstable();
    let r = spec.radius_mm;
    if axes != [0, 1, 2]
        || spec.signs.iter().any(|&s| s != 1 && s != -1)
        || !r.is_finite()
        || r <= 0.
        || !(spec.position_tolerance_mm.is_finite()
            && spec.position_tolerance_mm > 0.
            && spec.position_tolerance_mm <= 0.01)
        || !(spec.normal_tolerance_deg.is_finite()
            && spec.normal_tolerance_deg > 0.
            && spec.normal_tolerance_deg <= 0.1)
        || !(spec.shape_diagnostic_tolerance_per_mm.is_finite()
            && spec.shape_diagnostic_tolerance_per_mm > 0.
            && spec.shape_diagnostic_tolerance_per_mm <= 0.01)
    {
        return Err(InvalidInput);
    }
    let origin = originals[0].poles()[0];
    let mut lengths = [None; 3];
    for (i, s) in originals.iter().enumerate() {
        let [a, b] = others(i);
        let (u, v) = s.axes();
        if u.degree() != 1
            || v.degree() != 1
            || u.pole_count() != 2
            || v.pole_count() != 2
            || u.domain()[0] != 0.
            || v.domain()[0] != 0.
            || s.weights() != [1.; 4]
        {
            return Err(IncompatibleSource { face: i });
        }
        if s.poles()[0] != origin {
            return Err(NoncoincidentCorner);
        }
        let la = u.domain()[1];
        let lb = v.domain()[1];
        for (k, l) in [(a, la), (b, lb)] {
            if lengths[k].is_some_and(|n| n != l) {
                return Err(IncompatibleExtents { axis: k });
            }
            if r >= l {
                return Err(RadiusOverlap {
                    axis: k,
                    length_mm: l,
                });
            }
            lengths[k] = Some(l);
        }
        for (j, v) in [0., lb].into_iter().enumerate() {
            for (k, u) in [0., la].into_iter().enumerate() {
                let mut q = [0.; 3];
                q[a] = u;
                q[b] = v;
                if s.poles()[j * 2 + k] != world(origin, q, spec)? {
                    return Err(IncompatibleSource { face: i });
                }
            }
        }
    }
    let lengths = lengths.map(|v| v.unwrap_or(0.));
    let cap_lower = (r * r * 0.25 / (CAP_UV_SCALE * CAP_UV_SCALE)).next_down();
    let edge_lower = (r * 0.5).next_down();
    if !cap_lower.is_finite() || cap_lower <= 0. || !edge_lower.is_finite() || edge_lower <= 0. {
        return Err(InexactArithmetic);
    }
    let retained = (0..3)
        .map(|i| {
            let [a, b] = others(i);
            rect(originals[i], [r, lengths[a]], [r, lengths[b]])
        })
        .collect::<R<Vec<_>>>()?
        .try_into()
        .map_err(|_| InvalidInput)?;
    let edges: [FreeTrimRegion; 3] = (0..3)
        .map(|i| edge_strip(origin, i, lengths[i], spec))
        .collect::<R<Vec<_>>>()?
        .try_into()
        .map_err(|_| InvalidInput)?;
    let cap = cap_region(cap_surface(origin, spec)?)?;
    let mut seams = Vec::with_capacity(10);
    for (k, edge) in edges.iter().enumerate() {
        let [a, b] = others(k);
        let l = lengths[k];
        for (side, normal, lateral) in [(0, b, a), (1, a, b)] {
            let ca = line(
                original_uv(normal, lateral, k, r, r),
                original_uv(normal, lateral, k, r, l),
                [r, l],
            )?;
            let cb = line([side as f64, r], [side as f64, l], [r, l])?;
            let source_forward = others(normal)[1] == lateral;
            let source_arc = if source_forward { 0 } else { 3 };
            let edge_forward = side == 1;
            seams.push(check_seam(
                [
                    NativeCornerFace::Original(normal),
                    NativeCornerFace::Edge(k),
                ],
                [source_arc, if edge_forward { 1 } else { 3 }],
                [source_forward, edge_forward],
                [[0., 1.]; 2],
                [originals[normal], edge.surface()],
                [ca, cb],
                spec,
            )?);
        }
        if k == 2 {
            // Two exact parameter subintervals of the one axial cylinder ring.
            for part in 0..2 {
                let span = if part == 0 { [0., 0.5] } else { [0.5, 1.] };
                let ca = if part == 0 {
                    UvCurve::new(
                        axis(1, [0., 1.])?,
                        vec![[0., r], [0.5, r]],
                        vec![5. / 8., 1.],
                    )?
                } else {
                    line([0.5, r], [1., r], [0., 1.])?
                };
                seams.push(check_seam(
                    [NativeCornerFace::Edge(k), NativeCornerFace::Cap],
                    [0, if part == 0 { 2 } else { 1 }],
                    [true, false],
                    [span, [0., 1.]],
                    [edge.surface(), cap.surface()],
                    [ca, cap_equator(part)?],
                    spec,
                )?);
            }
        } else {
            let (cap_arc, cap_forward, cb) = if k == 0 {
                (3, false, line([0., 0.], [0., 15.], [0., 1.])?)
            } else {
                (0, true, line([0., 0.], [15., 0.], [0., 1.])?)
            };
            seams.push(check_seam(
                [NativeCornerFace::Edge(k), NativeCornerFace::Cap],
                [0, cap_arc],
                [true, cap_forward],
                [[0., 1.]; 2],
                [edge.surface(), cap.surface()],
                [line([0., r], [1., r], [0., 1.])?, cb],
                spec,
            )?);
        }
    }
    let center = world(origin, [r; 3], spec)?;
    let mut evidence = NativeCornerEvidence {
        cap_stations: 0,
        edge_stations: 0,
        max_edge_radius_gap_mm: 0.,
        minimum_edge_jacobian_area_mm2_per_native_uv: f64::INFINITY,
        max_cap_radius_gap_mm: 0.,
        minimum_cap_jacobian_area_mm2_per_native_uv: f64::INFINITY,
        max_paired_lift_bound_mm: 0.,
        max_original_seam_position_gap_mm: 0.,
        max_seam_normal_angle_deg: 0.,
        max_shape_gap_error_per_mm: 0.,
    };
    // Independent full-square evidence (including the regular stereographic pole).
    for i in 0..=12 {
        let u = match i {
            0 => 0.,
            12 => 1.,
            _ => (i as f64 - 0.293) / 12.,
        };
        for j in 0..=12 {
            let v = match j {
                0 => 0.,
                12 => 1.,
                _ => (j as f64 - 0.419) / 12.,
            };
            let q = cap
                .surface()
                .jet_ordered(u * CAP_UV_SCALE, v * CAP_UV_SCALE, 1)?;
            let gap = (distance(q[0][0], center) - r).abs();
            let area = norm(cross(q[1][0], q[0][1]));
            gate("sphere_radius_mm", gap, spec.position_tolerance_mm)?;
            if !area.is_finite() || area < cap_lower {
                return Err(InexactArithmetic);
            }
            evidence.cap_stations += 1;
            evidence.max_cap_radius_gap_mm = evidence.max_cap_radius_gap_mm.max(gap);
            evidence.minimum_cap_jacobian_area_mm2_per_native_uv = evidence
                .minimum_cap_jacobian_area_mm2_per_native_uv
                .min(area);
        }
    }
    for (k, edge) in edges.iter().enumerate() {
        let [a, b] = others(k);
        for i in 0..=12 {
            let t = match i {
                0 => 0.,
                12 => 1.,
                _ => (i as f64 - 0.193) / 12.,
            };
            for j in 0..=8 {
                let f = match j {
                    0 => 0.,
                    8 => 1.,
                    _ => (j as f64 - 0.241) / 8.,
                };
                let v = match j {
                    0 => r,
                    8 => lengths[k],
                    _ => r + (lengths[k] - r) * f,
                };
                let q = edge.surface().jet_ordered(t, v, 1)?;
                let x = (q[0][0][spec.axes[a]] - origin[spec.axes[a]]) * f64::from(spec.signs[a]);
                let y = (q[0][0][spec.axes[b]] - origin[spec.axes[b]]) * f64::from(spec.signs[b]);
                let gap = ((x - r).hypot(y - r) - r).abs();
                let area = norm(cross(q[1][0], q[0][1]));
                gate("cylinder_radius_mm", gap, spec.position_tolerance_mm)?;
                if !area.is_finite() || area < edge_lower {
                    return Err(InexactArithmetic);
                }
                evidence.edge_stations += 1;
                evidence.max_edge_radius_gap_mm = evidence.max_edge_radius_gap_mm.max(gap);
                evidence.minimum_edge_jacobian_area_mm2_per_native_uv = evidence
                    .minimum_edge_jacobian_area_mm2_per_native_uv
                    .min(area);
            }
        }
    }
    for seam in &seams {
        evidence.max_paired_lift_bound_mm = evidence
            .max_paired_lift_bound_mm
            .max(seam.paired.evidence.lift_gap_bound_mm);
        if matches!(seam.faces[0], NativeCornerFace::Original(_)) {
            evidence.max_original_seam_position_gap_mm = evidence
                .max_original_seam_position_gap_mm
                .max(seam.max_position_gap_mm);
        }
        evidence.max_seam_normal_angle_deg = evidence
            .max_seam_normal_angle_deg
            .max(seam.max_normal_angle_deg);
        evidence.max_shape_gap_error_per_mm = evidence
            .max_shape_gap_error_per_mm
            .max(seam.max_shape_gap_error_per_mm);
    }
    Ok(NativeCornerBlend {
        retained,
        edges,
        cap,
        seams,
        evidence,
        certificate: NativeCornerCertificate {
            radius_mm: r,
            original_lengths_mm: lengths,
            cap_jacobian_area_lower_mm2_per_native_uv: cap_lower,
            edge_jacobian_area_lower_mm2_per_native_uv: edge_lower,
            expected_shape_gap_per_mm: 1. / r,
            exact_sphere_gauge_coefficients: 15,
            exact_g1_all_nine_seams: true,
        },
    })
}
