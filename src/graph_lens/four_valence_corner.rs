//! Native convex four-valence pyramidal corner: exact pole-regular spherical
//! cap, four circular cylindrical edge strips, four retained original planes.
//! The admitted positive offset of a convex cone is an embedded open network.
use super::{
    slab_partial::{exact_add, exact_mul},
    Positive,
};
use crate::{
    cross,
    differential::{compare_ordered, NormalAlignment},
    distance,
    intersection::{validate_paired_pcurves, PcurveError, PcurveEvidence},
    norm,
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, UvCurve},
    Error, Point,
};
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FourValenceCornerSpec {
    pub center_mm: Point,
    pub radius_mm: f64,
    pub strip_parameter_length: f64,
    pub position_tolerance_mm: f64,
    pub normal_tolerance_deg: f64,
    pub shape_tolerance_per_mm: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub enum FourValenceCornerError {
    InvalidInput,
    IncompatibleOriginalPlane {
        index: usize,
    },
    InexactArithmetic,
    Geometry(Error),
    Paired(PcurveError),
    Residual {
        metric: &'static str,
        value: f64,
        target: f64,
    },
}
impl From<Error> for FourValenceCornerError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl From<PcurveError> for FourValenceCornerError {
    fn from(e: PcurveError) -> Self {
        Self::Paired(e)
    }
}
impl std::fmt::Display for FourValenceCornerError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "native four-valence corner: {self:?}")
    }
}
impl std::error::Error for FourValenceCornerError {}
type R<T> = Result<T, FourValenceCornerError>;
#[derive(Clone, Debug, PartialEq)]
pub struct NativeFourValenceCorner {
    pub original_planes: [Surface; 4],
    pub retained_planes: [FreeTrimRegion; 4],
    pub cylinders: [FreeTrimRegion; 4],
    pub cap: FreeTrimRegion,
    pub cap_to_cylinder: [PcurveEvidence; 4],
    pub original_plane_to_cylinder: [[PcurveEvidence; 2]; 4],
    pub original_apex_mm: Point,
    pub cap_whole_jacobian_lower: f64,
    pub cylinder_whole_jacobian_lower: f64,
    pub independent_cap_stations: usize,
    pub independent_original_seam_stations: usize,
    pub max_sphere_gap_mm: f64,
    pub max_seam_gap_mm: f64,
    pub max_original_and_cap_g1_normal_deg: f64,
    pub max_expected_shape_jump_error_per_mm: f64,
}
fn add(a: f64, b: f64) -> R<f64> {
    exact_add(a, b).ok_or(FourValenceCornerError::InexactArithmetic)
}
fn mul(a: f64, b: f64) -> R<f64> {
    exact_mul(a, b).ok_or(FourValenceCornerError::InexactArithmetic)
}
fn ratio(r: f64, n: i64, d: i64) -> R<f64> {
    let v = mul(r, n as f64)?;
    let x = v / d as f64;
    if !x.is_finite() || exact_mul(x, d as f64) != Some(v) {
        Err(FourValenceCornerError::InexactArithmetic)
    } else {
        Ok(x)
    }
}
fn axis(d: usize, lo: f64, hi: f64) -> R<Axis> {
    Ok(Axis::new(d, [vec![lo; d + 1], vec![hi; d + 1]].concat())?)
}
fn line(a: [f64; 2], b: [f64; 2]) -> R<UvCurve> {
    Ok(UvCurve::new(axis(1, 0., 1.)?, vec![a, b], vec![1.; 2])?)
}
fn rect(sf: Surface, u: [f64; 2], v: [f64; 2]) -> R<FreeTrimRegion> {
    let p = [[u[0], v[0]], [u[1], v[0]], [u[1], v[1]], [u[0], v[1]]];
    Ok(FreeTrimRegion::new(
        sf,
        (0..4)
            .map(|i| line(p[i], p[(i + 1) % 4]))
            .collect::<R<Vec<_>>>()?,
        vec![],
    )?)
}
fn rot<T: Copy + std::ops::Neg<Output = T>>([x, y, z]: [T; 3], i: usize) -> [T; 3] {
    match i % 4 {
        0 => [x, y, z],
        1 => [-y, x, z],
        2 => [-x, -y, z],
        _ => [y, -x, z],
    }
}
fn edge(i: usize) -> [f64; 3] {
    rot([3., 3., -4.], i)
}
fn world(s: FourValenceCornerSpec, p: Point) -> R<Point> {
    let mut q = [0.; 3];
    for k in 0..3 {
        q[k] = add(s.center_mm[k], p[k])?;
    }
    Ok(q)
}
fn along(p: Point, e: Point, t: f64) -> R<Point> {
    let mut q = [0.; 3];
    for k in 0..3 {
        q[k] = add(p[k], mul(e[k], t)?)?;
    }
    Ok(q)
}
fn contact(s: FourValenceCornerSpec, i: usize) -> R<Point> {
    world(
        s,
        rot(
            [ratio(s.radius_mm, 4, 5)?, 0., ratio(s.radius_mm, 3, 5)?],
            i,
        ),
    )
}
fn valid(s: FourValenceCornerSpec) -> R<()> {
    if !s.radius_mm.is_finite()
        || s.radius_mm <= 0.
        || !s.strip_parameter_length.is_finite()
        || s.strip_parameter_length <= 0.
        || s.center_mm.iter().any(|x| !x.is_finite())
        || [
            s.position_tolerance_mm,
            s.normal_tolerance_deg,
            s.shape_tolerance_per_mm,
        ]
        .iter()
        .any(|x| !x.is_finite() || *x <= 0. || *x > 0.01)
    {
        return Err(FourValenceCornerError::InvalidInput);
    }
    Ok(())
}
/// Exact original four planar source supports through common sharp apex
/// P=O+(0,0,5r/3), each actual physical tangent plane of sphere. Domain
/// contains both exact sharp apex and the retained section. Does not
/// construct an approximate replacement for arbitrary user planes.
pub fn native_four_valence_source_planes(s: FourValenceCornerSpec) -> R<[Surface; 4]> {
    valid(s)?;
    let a = -ratio(s.radius_mm, 2, 15)?;
    let l = s.strip_parameter_length;
    let mut result = vec![];
    for i in 0..4 {
        let p = contact(s, i)?;
        let mut poles = vec![];
        for v in [a, l] {
            for u in [a, l] {
                poles.push(along(along(p, edge(i + 3), u)?, edge(i), v)?);
            }
        }
        result.push(Surface::new(
            axis(1, a, l)?,
            axis(1, a, l)?,
            poles,
            vec![1.; 4],
        )?);
    }
    result
        .try_into()
        .map_err(|_| FourValenceCornerError::InexactArithmetic)
}
// Standard stereographic sphere S=r(2u,2v,1-u²-v²)/(1+u²+v²),
// u,v in [-1/2,1/2]. Q=12-u-12u² positive. Exact Bernstein gauge
// W*Q / 16 has all dyadic positive coefficients, degree (4,2).
const W128: [i64; 15] = [
    114, 128, 116, 124, 102, 76, 79, 64, 77, 68, 114, 128, 116, 124, 102,
];
const RATIOS: [[[i64; 2]; 3]; 15] = [
    [[-2, 3], [-2, 3], [1, 3]],
    [[-15, 32], [-49, 64], [17, 32]],
    [[1, 87], [-26, 29], [23, 29]],
    [[15, 31], [-47, 62], [16, 31]],
    [[2, 3], [-2, 3], [1, 3]],
    [[-1, 1], [0, 1], [1, 1]],
    [[-60, 79], [0, 1], [117, 79]],
    [[1, 48], [0, 1], [9, 4]],
    [[60, 77], [0, 1], [111, 77]],
    [[1, 1], [0, 1], [1, 1]],
    [[-2, 3], [2, 3], [1, 3]],
    [[-15, 32], [49, 64], [17, 32]],
    [[1, 87], [26, 29], [23, 29]],
    [[15, 31], [47, 62], [16, 31]],
    [[2, 3], [2, 3], [1, 3]],
];
fn choose(n: usize, k: usize) -> i64 {
    if k > n {
        0
    } else {
        (0..k).fold(1, |a, j| a * (n - j) as i64 / (j + 1) as i64)
    }
}
fn coefficient(i: usize, j: usize, terms: &[(usize, usize, i64)]) -> i64 {
    // u=x-1/2, v=y-1/2: Q2=19+22x-24x²; W2 and N2 below.
    let mut sum = 0;
    for (k, q) in [(0, 19), (1, 22), (2, -24)] {
        for &(a, b, c) in terms {
            let a = a + k;
            if a <= i && b <= j {
                sum += 24 * q * c * choose(i, a) * choose(j, b) / (choose(4, a) * choose(2, b));
            }
        }
    }
    sum
}
fn cap_surface(s: FourValenceCornerSpec) -> R<Surface> {
    let w = [(0, 0, 3), (1, 0, -2), (0, 1, -2), (2, 0, 2), (0, 2, 2)];
    let x = [(0, 0, -2), (1, 0, 4)];
    let y = [(0, 0, -2), (0, 1, 4)];
    let z = [(0, 0, 1), (1, 0, 2), (0, 1, 2), (2, 0, -2), (0, 2, -2)];
    let mut p = vec![];
    for j in 0..3 {
        for i in 0..5 {
            let k = j * 5 + i;
            let cw = coefficient(i, j, &w);
            if cw != 12 * W128[k] || cw <= 0 {
                return Err(FourValenceCornerError::InexactArithmetic);
            }
            let mut q = [0.; 3];
            for (dim, (terms, [n, d])) in [&x[..], &y[..], &z[..]]
                .into_iter()
                .zip(RATIOS[k])
                .enumerate()
            {
                if cw * n != coefficient(i, j, terms) * d {
                    return Err(FourValenceCornerError::InexactArithmetic);
                }
                q[dim] = ratio(s.radius_mm, n, d)?;
            }
            p.push(world(s, q)?);
        }
    }
    let weights = W128.map(|w| w as f64 / 128.).to_vec();
    let sf = Surface::new(axis(4, -8., 8.)?, axis(2, -8., 8.)?, p, weights.clone())?;
    if sf.weights() != weights {
        return Err(FourValenceCornerError::InexactArithmetic);
    }
    Ok(sf)
}
fn cap_arc(i: usize) -> R<UvCurve> {
    let p = [[8., 0., 0.], [5., 5., 0.], [0., 8., 0.]].map(|x| {
        let q = rot(x, i);
        [q[0], q[1]]
    });
    Ok(UvCurve::new(
        axis(2, 0., 1.)?,
        p.to_vec(),
        vec![1., 5. / 8., 425. / 1024.],
    )?)
}
fn cylinder(s: FourValenceCornerSpec, i: usize) -> R<Surface> {
    let a = contact(s, i)?;
    let b = contact(s, i + 1)?;
    let middle = world(
        s,
        rot(
            [
                ratio(s.radius_mm, 10, 17)?,
                ratio(s.radius_mm, 10, 17)?,
                ratio(s.radius_mm, 15, 17)?,
            ],
            i,
        ),
    )?;
    let mut p = vec![];
    for v in [0., s.strip_parameter_length] {
        for q in [a, middle, b] {
            p.push(along(q, edge(i), v)?);
        }
    }
    let w = [1., 17. / 32., 425. / 1024.];
    Ok(Surface::new(
        axis(2, 0., 1.)?,
        axis(1, 0., s.strip_parameter_length)?,
        p,
        [w, w].concat(),
    )?)
}
fn gate(metric: &'static str, value: f64, target: f64) -> R<()> {
    if !value.is_finite() || value > target {
        Err(FourValenceCornerError::Residual {
            metric,
            value,
            target,
        })
    } else {
        Ok(())
    }
}
fn audit(
    out: &mut NativeFourValenceCorner,
    a: &Surface,
    b: &Surface,
    ca: &UvCurve,
    cb: &UvCurve,
    s: FourValenceCornerSpec,
) -> R<PcurveEvidence> {
    let evidence = validate_paired_pcurves(a, b, ca, cb, s.position_tolerance_mm)?;
    for i in 0..=24 {
        let t = if i == 0 {
            0.
        } else if i == 24 {
            1.
        } else {
            (i as f64 - 0.371) / 24.
        };
        let x = ca.jet(t)?[0];
        let y = cb.jet(t)?[0];
        let p = a.jet_ordered(x[0], x[1], 2)?;
        let q = b.jet_ordered(y[0], y[1], 2)?;
        let gap = distance(p[0][0], q[0][0]);
        let c = compare_ordered(&p, &q, NormalAlignment::Opposite, 2)?;
        let angle = c
            .normal_angle_deg
            .ok_or(FourValenceCornerError::InexactArithmetic)?;
        let shape = c
            .shape_operator_gap
            .ok_or(FourValenceCornerError::InexactArithmetic)?;
        let error = (shape - 1. / s.radius_mm).abs();
        gate(
            "original_corner_join_position",
            gap,
            s.position_tolerance_mm,
        )?;
        gate("original_corner_join_normal", angle, s.normal_tolerance_deg)?;
        gate(
            "expected_original_curvature_jump",
            error,
            s.shape_tolerance_per_mm,
        )?;
        out.independent_original_seam_stations += 1;
        out.max_seam_gap_mm = out.max_seam_gap_mm.max(gap);
        out.max_original_and_cap_g1_normal_deg = out.max_original_and_cap_g1_normal_deg.max(angle);
        out.max_expected_shape_jump_error_per_mm =
            out.max_expected_shape_jump_error_per_mm.max(error);
    }
    Ok(evidence)
}
/// Actual bounded four-valence source corner. The inward offset cone K
/// is defined by n_i·(X-O)<=0, n_i rotations of (4/5,0,3/5).
/// Its positive radius offset K+B(r) has unique projection onto convex K:
/// face interiors, four edge rays, apex normal cone disjoint. Our retained
/// original planes, analytic cylinders and stereographic cap are respective
/// finite subsets. No overlap; cap exact great-circle boundary, G1 (not G2).
/// Open network; no generic arbitrary valence or unrelated source claim.
pub fn blend_native_four_valence_corner(
    original: &[Surface; 4],
    s: FourValenceCornerSpec,
) -> R<NativeFourValenceCorner> {
    valid(s)?;
    let expected = native_four_valence_source_planes(s)?;
    for i in 0..4 {
        if original[i] != expected[i] {
            return Err(FourValenceCornerError::IncompatibleOriginalPlane { index: i });
        }
    }
    let l = s.strip_parameter_length;
    let mut planes = vec![];
    let mut cylinders = vec![];
    let mut arcs = vec![];
    for (i, source) in original.iter().enumerate() {
        planes.push(rect(source.clone(), [0., l], [0., l])?);
        cylinders.push(rect(cylinder(s, i)?, [0., 1.], [0., l])?);
        arcs.push(cap_arc(i)?);
    }
    let cap = FreeTrimRegion::new(cap_surface(s)?, arcs, vec![])?;
    let cap_jac = Positive::exact(s.radius_mm)
        .mul(Positive::exact(s.radius_mm))
        .div_exact(512.)
        .lo;
    let cyl_jac = Positive::exact(s.radius_mm).div_exact(100.).lo;
    if cap_jac <= 0. || cyl_jac <= 0. {
        return Err(FourValenceCornerError::InexactArithmetic);
    }
    let empty = PcurveEvidence {
        lift_gap_bound_mm: 0.,
        max_sample_gap_mm: 0.,
        denominator_lower_bound: 0.,
        floating_margin_mm: 0.,
        stations: 0,
    };
    let mut out = NativeFourValenceCorner {
        original_planes: original.clone(),
        retained_planes: planes
            .try_into()
            .map_err(|_| FourValenceCornerError::InexactArithmetic)?,
        cylinders: cylinders
            .try_into()
            .map_err(|_| FourValenceCornerError::InexactArithmetic)?,
        cap,
        cap_to_cylinder: [empty; 4],
        original_plane_to_cylinder: [[empty; 2]; 4],
        original_apex_mm: world(s, [0., 0., ratio(s.radius_mm, 5, 3)?])?,
        cap_whole_jacobian_lower: cap_jac,
        cylinder_whole_jacobian_lower: cyl_jac,
        independent_cap_stations: 0,
        independent_original_seam_stations: 0,
        max_sphere_gap_mm: 0.,
        max_seam_gap_mm: 0.,
        max_original_and_cap_g1_normal_deg: 0.,
        max_expected_shape_jump_error_per_mm: 0.,
    };
    let ss = out.cap.surface().clone();
    for j in 0..=16 {
        for i in 0..=16 {
            let u = -8. + i as f64;
            let v = -8. + j as f64;
            let p = ss.jet_ordered(u, v, 1)?;
            let r = distance(p[0][0], s.center_mm);
            let gap = (r - s.radius_mm).abs();
            gate("sphere_whole_support", gap, s.position_tolerance_mm)?;
            if norm(cross(p[1][0], p[0][1])) < cap_jac {
                return Err(FourValenceCornerError::InexactArithmetic);
            }
            out.independent_cap_stations += 1;
            out.max_sphere_gap_mm = out.max_sphere_gap_mm.max(gap);
        }
    }
    for i in 0..4 {
        let cyl = out.cylinders[i].surface().clone();
        for j in 0..=8 {
            for k in 0..=8 {
                let p = cyl.jet_ordered(j as f64 / 8., l * k as f64 / 8., 1)?;
                if norm(cross(p[1][0], p[0][1])) < cyl_jac {
                    return Err(FourValenceCornerError::InexactArithmetic);
                }
            }
        }
        out.cap_to_cylinder[i] = audit(
            &mut out,
            &ss,
            &cyl,
            &cap_arc(i)?,
            &line([0., 0.], [1., 0.])?,
            s,
        )?;
        out.original_plane_to_cylinder[i][0] = audit(
            &mut out,
            &original[i],
            &cyl,
            &line([0., 0.], [0., l])?,
            &line([0., 0.], [0., l])?,
            s,
        )?;
        out.original_plane_to_cylinder[i][1] = audit(
            &mut out,
            &original[(i + 1) % 4],
            &cyl,
            &line([0., 0.], [l, 0.])?,
            &line([1., 0.], [1., l])?,
            s,
        )?;
    }
    Ok(out)
}
