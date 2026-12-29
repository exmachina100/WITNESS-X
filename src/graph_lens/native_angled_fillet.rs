//! Radius fillets of original non-collinear affine segments in their own
//! 3D plane. Stored roundoff is bounded by outward Bernstein coefficients.
use super::NativeCurveToolError as Failure;
use crate::{
    cross, distance, norm,
    nurbs::{Axis, IsoCurve},
    Point,
};

type R<T> = Result<T, Failure>;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AngledCurveFilletSpec {
    pub radius_mm: f64,
    pub position_tolerance_mm: f64,
    pub tangent_tolerance_deg: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct NativeAngledCurveFillet {
    pub original: [IsoCurve; 2],
    pub retained: [IsoCurve; 2],
    pub fillet: IsoCurve,
    pub original_trim_parameters: [f64; 2],
    pub center_mm: Point,
    pub radius_mm: f64,
    /// Angle between the two original travel directions; excludes reversal.
    pub turn_angle_deg: f64,
    pub setback_mm: f64,
    pub max_join_gap_mm: f64,
    pub max_join_tangent_angle_deg: f64,
    /// Entire retained segments, not merely matched samples.
    pub retained_source_gap_bound_mm: f64,
    /// Entire positive-weight rational arc via quartic Bernstein enclosure.
    pub radius_gap_bound_mm: f64,
    /// Entire rational arc's distance from the source corner plane.
    pub plane_gap_bound_mm: f64,
    /// Positive derivative lower bound along the travel-direction bisector,
    /// proving no reversal, stagnation or duplicate point along the arc.
    pub projected_speed_lower_mm_per_parameter: f64,
    pub projection_direction: Point,
}

#[derive(Clone, Copy)]
struct I {
    lo: f64,
    hi: f64,
}
impl I {
    fn point(x: f64) -> R<Self> {
        Self::checked(x, x)
    }
    fn checked(lo: f64, hi: f64) -> R<Self> {
        if !lo.is_finite() || !hi.is_finite() || lo > hi {
            return Err(Failure::InexactArithmetic);
        }
        Ok(Self { lo, hi })
    }
    fn outward(lo: f64, hi: f64) -> R<Self> {
        Self::checked(lo.next_down(), hi.next_up())
    }
    fn add(self, rhs: Self) -> R<Self> {
        Self::outward(self.lo + rhs.lo, self.hi + rhs.hi)
    }
    fn sub(self, rhs: Self) -> R<Self> {
        Self::outward(self.lo - rhs.hi, self.hi - rhs.lo)
    }
    fn mul(self, rhs: Self) -> R<Self> {
        let products = [
            self.lo * rhs.lo,
            self.lo * rhs.hi,
            self.hi * rhs.lo,
            self.hi * rhs.hi,
        ];
        if products.iter().any(|p| !p.is_finite()) {
            return Err(Failure::InexactArithmetic);
        }
        Self::outward(
            products.into_iter().fold(f64::INFINITY, f64::min),
            products.into_iter().fold(f64::NEG_INFINITY, f64::max),
        )
    }
    fn div_positive(self, rhs: Self) -> R<Self> {
        if rhs.lo <= 0. {
            return Err(Failure::InexactArithmetic);
        }
        self.mul(Self::outward(1. / rhs.hi, 1. / rhs.lo)?)
    }
    fn abs_max(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }
}

fn vec_sub(a: Point, b: Point) -> R<[I; 3]> {
    Ok([
        I::point(a[0])?.sub(I::point(b[0])?)?,
        I::point(a[1])?.sub(I::point(b[1])?)?,
        I::point(a[2])?.sub(I::point(b[2])?)?,
    ])
}
fn dot_i(a: [I; 3], b: [I; 3]) -> R<I> {
    a[0].mul(b[0])?.add(a[1].mul(b[1])?)?.add(a[2].mul(b[2])?)
}
fn ipoint(a: Point) -> R<[I; 3]> {
    Ok([I::point(a[0])?, I::point(a[1])?, I::point(a[2])?])
}
fn dot(a: Point, b: Point) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn unit(a: Point) -> R<Point> {
    let n = norm(a);
    if !n.is_finite() || n <= 0. {
        return Err(Failure::InexactArithmetic);
    }
    Ok(a.map(|x| x / n))
}
fn angle(a: Point, b: Point) -> R<f64> {
    let a = unit(a)?;
    let b = unit(b)?;
    Ok(norm(cross(a, b)).atan2(dot(a, b)).to_degrees())
}
fn set_gate(metric: &'static str, value: f64, target: f64) -> R<()> {
    if value.is_finite() && value <= target {
        Ok(())
    } else {
        Err(Failure::Residual {
            metric,
            value,
            target,
        })
    }
}
fn valid_tol(x: f64) -> bool {
    x.is_finite() && x > 0. && x <= 0.01
}
fn is_affine(c: &IsoCurve) -> bool {
    c.axis().degree() == 1 && c.poles().len() == 2 && c.weights() == [1.; 2]
}
fn affine(a: Point, b: Point, lo: f64, hi: f64) -> R<IsoCurve> {
    Ok(IsoCurve::new(
        Axis::new(1, vec![lo, lo, hi, hi])?,
        vec![a, b],
        vec![1.; 2],
    )?)
}

/// Source restriction and output are affine over the same native interval:
/// the entire difference is in the convex hull of the endpoint differences.
/// One original endpoint is unchanged; enclose the computed cut's difference
/// from the real-valued original affine map using outward arithmetic.
fn retained_gap(c: &IsoCurve, t: f64, p: Point) -> R<f64> {
    let [lo, hi] = c.axis().domain();
    let fraction = I::point(t)?
        .sub(I::point(lo)?)?
        .div_positive(I::point(hi)?.sub(I::point(lo)?)?)?;
    let mut bound = I::point(0.)?;
    for (k, &x) in p.iter().enumerate() {
        let a = I::point(c.poles()[0][k])?;
        let b = I::point(c.poles()[1][k])?;
        let source = a.add(b.sub(a)?.mul(fraction)?)?;
        bound = bound.add(I::point(source.sub(I::point(x)?)?.abs_max())?)?;
    }
    Ok(bound.hi)
}

/// For a degree-two rational Bezier with center-relative controls Q_i,
/// enclose the quartic Bernstein coefficients of
/// ||sum w_i Q_i B_i||² - radius² (sum w_i B_i)².
/// Positivity of the denominator makes the resulting bound valid on [0,1].
fn certify_radius(arc: &IsoCurve, center: Point, r: f64) -> R<f64> {
    let c = [
        vec_sub(arc.poles()[0], center)?,
        vec_sub(arc.poles()[1], center)?,
        vec_sub(arc.poles()[2], center)?,
    ];
    let w = arc.weights();
    let r2 = I::point(r)?.mul(I::point(r)?)?;
    let choose2 = [1., 2., 1.];
    let choose4 = [1., 4., 6., 4., 1.];
    let mut numerator_bound = 0.0_f64;
    for (k, &denom) in choose4.iter().enumerate() {
        let mut coeff = I::point(0.)?;
        for i in 0..3 {
            if let Some(j) = k.checked_sub(i).filter(|&j| j < 3) {
                let factor = I::point(choose2[i] * choose2[j])?.div_positive(I::point(denom)?)?;
                let term = dot_i(c[i], c[j])?
                    .sub(r2)?
                    .mul(I::point(w[i])?)?
                    .mul(I::point(w[j])?)?
                    .mul(factor)?;
                coeff = coeff.add(term)?;
            }
        }
        numerator_bound = numerator_bound.max(coeff.abs_max());
    }
    let min_w = w.iter().copied().fold(f64::INFINITY, f64::min);
    // rho + radius >= radius, and W(t) >= min(w_i).
    let denominator = I::point(min_w)?.mul(I::point(min_w)?)?.mul(I::point(r)?)?;
    Ok(I::point(numerator_bound)?.div_positive(denominator)?.hi)
}

/// A positive-weight rational curve is a convex combination of its controls.
/// Distance to the plane is bounded by the maximum control-plane distance.
fn certify_plane(arc: &IsoCurve, source_ends: [Point; 2], corner: Point, normal: Point) -> R<f64> {
    let normal = ipoint(normal)?;
    let normal_lower = dot_i(normal, normal)?.lo.sqrt().next_down();
    if normal_lower <= 0. || !normal_lower.is_finite() {
        return Err(Failure::InexactArithmetic);
    }
    let mut max = 0.0_f64;
    for p in arc.poles().iter().copied().chain(source_ends) {
        let d = dot_i(vec_sub(p, corner)?, normal)?.abs_max();
        max = max.max(d);
    }
    Ok(I::point(max)?.div_positive(I::point(normal_lower)?)?.hi)
}

/// The projected derivative numerator of a rational quadratic has Bernstein
/// coefficients 2w0w1(s1-s0), w0w2(s2-s0), 2w1w2(s2-s1).
/// The denominator is W² and normalized positive weights satisfy max(w)=1.
fn certify_progress(arc: &IsoCurve, direction: Point) -> R<f64> {
    let p = arc.poles();
    let w = arc.weights();
    let d = ipoint(direction)?;
    let mut lower = f64::INFINITY;
    for (i, j, factor) in [(0, 1, 2.), (0, 2, 1.), (1, 2, 2.)] {
        let coeff = dot_i(vec_sub(p[j], p[i])?, d)?
            .mul(I::point(w[i])?)?
            .mul(I::point(w[j])?)?
            .mul(I::point(factor)?)?;
        lower = lower.min(coeff.lo);
    }
    if lower <= 0. || !lower.is_finite() {
        return Err(Failure::InexactArithmetic);
    }
    Ok(lower)
}

/// Native nonorthogonal line fillet. The source curves must be strictly
/// affine, share the exact first-end/second-start corner, and have a
/// non-collinear turn. Radius setback follows r tan(turn/2), with stable
/// half-angle formula; the tangent-intersection control is the original
/// corner and the middle rational weight is cos(turn/2).
///
/// The trim is solved on each source's own native parameter domain and
/// independently checked against its actual lifted source. Near-collinear,
/// oversized, noncoincident or numerically uncertifiable cases refuse.
/// This is not a general arbitrary curve/curve fillet.
pub fn fillet_native_angled_lines(
    first: &IsoCurve,
    second: &IsoCurve,
    spec: AngledCurveFilletSpec,
) -> R<NativeAngledCurveFillet> {
    let r = spec.radius_mm;
    if !r.is_finite()
        || r <= 0.
        || !valid_tol(spec.position_tolerance_mm)
        || !valid_tol(spec.tangent_tolerance_deg)
    {
        return Err(Failure::InvalidInput);
    }
    if !is_affine(first) || !is_affine(second) {
        return Err(Failure::UnsupportedSource);
    }
    let a = first.poles()[0];
    let corner = first.poles()[1];
    let b = second.poles()[1];
    if corner != second.poles()[0] {
        return Err(Failure::NoncoincidentCorner);
    }
    let d1: Point = std::array::from_fn(|k| corner[k] - a[k]);
    let d2: Point = std::array::from_fn(|k| b[k] - corner[k]);
    let la = norm(d1);
    let lb = norm(d2);
    if !la.is_finite() || !lb.is_finite() || la <= 0. || lb <= 0. {
        return Err(Failure::UnsupportedSource);
    }
    let e1 = unit(d1)?;
    let e2 = unit(d2)?;
    let n = cross(e1, e2);
    let sine = norm(n);
    let cosine = dot(e1, e2).clamp(-1., 1.);
    // Do not let cancellation or an almost degenerate arc masquerade as
    // a resolved construction. This bound narrows admission, not tolerances.
    if !sine.is_finite() || sine <= 1e-8 {
        return Err(Failure::UnsupportedSource);
    }
    let tan_half = if cosine >= 0. {
        sine / (1. + cosine)
    } else {
        (1. - cosine) / sine
    };
    let setback = r * tan_half;
    if !setback.is_finite() || setback <= 0. || setback >= la || setback >= lb {
        return Err(Failure::IncompatibleFilletRadius);
    }
    let [u0, u1] = first.axis().domain();
    let [v0, v1] = second.axis().domain();
    let u = u1 - (u1 - u0) * (setback / la);
    let v = v0 + (v1 - v0) * (setback / lb);
    if !(u0 < u && u < u1 && v0 < v && v < v1) {
        return Err(Failure::IncompatibleFilletRadius);
    }
    let orig = [first.jet_ordered(u, 1)?, second.jet_ordered(v, 1)?];
    let p = orig[0][0];
    let q = orig[1][0];
    let normal = unit(n)?;
    let toward = cross(normal, e1);
    let center: Point = std::array::from_fn(|k| p[k] + r * toward[k]);
    let weight = 1. / 1.0_f64.hypot(tan_half);
    let arc = IsoCurve::new(
        Axis::new(2, vec![0., 0., 0., 1., 1., 1.])?,
        vec![p, corner, q],
        vec![1., weight, 1.],
    )?;
    let retained = [affine(a, p, u0, u)?, affine(q, b, v, v1)?];
    let source_gap = retained_gap(first, u, p)?.max(retained_gap(second, v, q)?);
    let arc_jets = [arc.jet_ordered(0., 1)?, arc.jet_ordered(1., 1)?];
    let retained_jets = [
        retained[0].jet_ordered(u, 1)?,
        retained[1].jet_ordered(v, 1)?,
    ];
    let mut join_gap = 0.0_f64;
    let mut tangent_gap = 0.0_f64;
    for i in 0..2 {
        join_gap = join_gap
            .max(distance(orig[i][0], arc_jets[i][0]))
            .max(distance(retained_jets[i][0], arc_jets[i][0]));
        tangent_gap = tangent_gap
            .max(angle(orig[i][1], arc_jets[i][1])?)
            .max(angle(retained_jets[i][1], arc_jets[i][1])?);
    }
    let setback_gap = (distance(corner, p) - setback)
        .abs()
        .max((distance(corner, q) - setback).abs());
    let radial_bound = certify_radius(&arc, center, r)?;
    let plane_bound = certify_plane(&arc, [a, b], corner, normal)?;
    let direction = unit(std::array::from_fn(|k| e1[k] + e2[k]))?;
    let progress = certify_progress(&arc, direction)?;
    set_gate(
        "angled_fillet_source_mm",
        source_gap,
        spec.position_tolerance_mm,
    )?;
    set_gate(
        "angled_fillet_join_mm",
        join_gap,
        spec.position_tolerance_mm,
    )?;
    set_gate(
        "angled_fillet_setback_mm",
        setback_gap,
        spec.position_tolerance_mm,
    )?;
    set_gate(
        "angled_fillet_radius_bound_mm",
        radial_bound,
        spec.position_tolerance_mm,
    )?;
    set_gate(
        "angled_fillet_plane_bound_mm",
        plane_bound,
        spec.position_tolerance_mm,
    )?;
    set_gate(
        "angled_fillet_tangent_deg",
        tangent_gap,
        spec.tangent_tolerance_deg,
    )?;
    Ok(NativeAngledCurveFillet {
        original: [first.clone(), second.clone()],
        retained,
        fillet: arc,
        original_trim_parameters: [u, v],
        center_mm: center,
        radius_mm: r,
        turn_angle_deg: sine.atan2(cosine).to_degrees(),
        setback_mm: setback,
        max_join_gap_mm: join_gap,
        max_join_tangent_angle_deg: tangent_gap,
        retained_source_gap_bound_mm: source_gap,
        radius_gap_bound_mm: radial_bound,
        plane_gap_bound_mm: plane_bound,
        projected_speed_lower_mm_per_parameter: progress,
        projection_direction: direction,
    })
}

mod circle_line;
pub use circle_line::{
    fillet_native_circle_circle, fillet_native_circle_line, CircleCircleFilletError,
    CircleCircleFilletSpec, CircleLineFilletError, CircleLineFilletSpec, NativeCircleCircleFillet,
    NativeCircleLineFillet,
};
