//! Fillet between an actual original rational circular arc and an affine
//! line. Geometry and source restriction are certified on the stored NURBS.
use super::{
    affine, angle, certify_plane, certify_progress, certify_radius, cross, distance, dot,
    is_affine, norm, retained_gap, set_gate, unit, valid_tol, vec_sub, Axis, Failure, IsoCurve,
    Point, I, R,
};
use crate::Error;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CircleLineFilletSpec {
    /// Caller-declared original circle, verified against the entire source.
    pub source_center_mm: Point,
    pub source_radius_mm: f64,
    pub radius_mm: f64,
    pub position_tolerance_mm: f64,
    pub tangent_tolerance_deg: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub enum CircleLineFilletError {
    Curve(Failure),
    /// Radius-offset loci do not yield a certifiable strict interior pair.
    NoInteriorContact,
    /// Offset loci yielded two distinct certifiable interior fillets.
    AmbiguousCenters,
    /// The contacts require a turn opposite to the original oriented corner.
    WrongSideContact,
}

impl From<Failure> for CircleLineFilletError {
    fn from(e: Failure) -> Self {
        Self::Curve(e)
    }
}
impl From<Error> for CircleLineFilletError {
    fn from(e: Error) -> Self {
        Self::Curve(e.into())
    }
}
impl std::fmt::Display for CircleLineFilletError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "native circular arc/line fillet: {self:?}")
    }
}
impl std::error::Error for CircleLineFilletError {}

type F<T> = Result<T, CircleLineFilletError>;

#[derive(Clone, Debug, PartialEq)]
pub struct NativeCircleLineFillet {
    pub original: [IsoCurve; 2],
    pub retained: [IsoCurve; 2],
    pub fillet: IsoCurve,
    pub original_trim_parameters: [f64; 2],
    pub center_mm: Point,
    pub radius_mm: f64,
    /// +1 means a turn toward the source circle center, -1 away.
    pub oriented_offset_side: i8,
    pub line_setback_mm: f64,
    pub source_circle_radius_gap_bound_mm: f64,
    pub retained_arc_source_gap_bound_mm: f64,
    pub retained_line_source_gap_bound_mm: f64,
    pub radius_gap_bound_mm: f64,
    pub plane_gap_bound_mm: f64,
    pub max_join_gap_mm: f64,
    pub max_join_tangent_angle_deg: f64,
    pub projected_speed_lower_mm_per_parameter: f64,
    pub projection_direction: Point,
}

fn difference(a: Point, b: Point) -> Point {
    std::array::from_fn(|k| a[k] - b[k])
}
fn plus_scaled(a: Point, b: Point, scale: f64) -> Point {
    std::array::from_fn(|k| a[k] + scale * b[k])
}

fn homogeneous(p: Point, w: f64, origin: Point) -> R<[I; 4]> {
    let d = vec_sub(p, origin)?;
    let w = I::point(w)?;
    Ok([d[0].mul(w)?, d[1].mul(w)?, d[2].mul(w)?, w])
}
fn mix(a: [I; 4], b: [I; 4], s: I) -> R<[I; 4]> {
    let c = I::point(1.)?.sub(s)?;
    let blend = |i: usize| a[i].mul(c)?.add(b[i].mul(s)?);
    Ok([blend(0)?, blend(1)?, blend(2)?, blend(3)?])
}
fn left_source_controls(c: &IsoCurve, cut: f64, origin: Point) -> R<[[I; 4]; 3]> {
    let [lo, hi] = c.axis().domain();
    let s = I::point(cut)?
        .sub(I::point(lo)?)?
        .div_positive(I::point(hi)?.sub(I::point(lo)?)?)?;
    let h0 = homogeneous(c.poles()[0], c.weights()[0], origin)?;
    let h1 = homogeneous(c.poles()[1], c.weights()[1], origin)?;
    let h2 = homogeneous(c.poles()[2], c.weights()[2], origin)?;
    let h01 = mix(h0, h1, s)?;
    let h12 = mix(h1, h2, s)?;
    Ok([h0, h01, mix(h01, h12, s)?])
}

/// Entire source restriction vs stored retained curve, not sampled fitting.
/// For each coordinate the cross-multiplied rational difference is a
/// degree-four Bernstein polynomial. The denominator product has a positive
/// lower bound from the two positive-weight control sets.
fn rational_retained_bound(original: &IsoCurve, cut: f64, output: &IsoCurve) -> R<f64> {
    let origin = original.poles()[0];
    let h = left_source_controls(original, cut, origin)?;
    rational_restriction_bound(h, output, origin)
}

fn rational_restriction_bound(h: [[I; 4]; 3], output: &IsoCurve, origin: Point) -> R<f64> {
    let g = [
        homogeneous(output.poles()[0], output.weights()[0], origin)?,
        homogeneous(output.poles()[1], output.weights()[1], origin)?,
        homogeneous(output.poles()[2], output.weights()[2], origin)?,
    ];
    let w_h = h.iter().map(|p| p[3].lo).fold(f64::INFINITY, f64::min);
    let w_g = g.iter().map(|p| p[3].lo).fold(f64::INFINITY, f64::min);
    let denominator = I::point(w_h)?.mul(I::point(w_g)?)?;
    let choose2 = [1., 2., 1.];
    let choose4 = [1., 4., 6., 4., 1.];
    let mut total = I::point(0.)?;
    for coord in 0..3 {
        let mut bound = 0.0_f64;
        for (k, &denom) in choose4.iter().enumerate() {
            let mut coeff = I::point(0.)?;
            for i in 0..3 {
                if let Some(j) = k.checked_sub(i).filter(|&j| j < 3) {
                    let factor =
                        I::point(choose2[i] * choose2[j])?.div_positive(I::point(denom)?)?;
                    let value = h[i][coord]
                        .mul(g[j][3])?
                        .sub(g[j][coord].mul(h[i][3])?)?
                        .mul(factor)?;
                    coeff = coeff.add(value)?;
                }
            }
            bound = bound.max(coeff.abs_max());
        }
        total = total.add(I::point(bound)?.div_positive(denominator)?)?;
    }
    Ok(total.hi)
}

fn split_left(original: &IsoCurve, cut: f64) -> R<IsoCurve> {
    let [lo, hi] = original.axis().domain();
    if !(lo < cut && cut < hi) {
        return Err(Failure::IncompatibleFilletRadius);
    }
    let s = (cut - lo) / (hi - lo);
    let origin = original.poles()[0];
    let h: [[f64; 4]; 3] = std::array::from_fn(|i| {
        let p = original.poles()[i];
        let w = original.weights()[i];
        [
            (p[0] - origin[0]) * w,
            (p[1] - origin[1]) * w,
            (p[2] - origin[2]) * w,
            w,
        ]
    });
    let blend = |a: [f64; 4], b: [f64; 4]| std::array::from_fn(|k| (1. - s) * a[k] + s * b[k]);
    let h01 = blend(h[0], h[1]);
    let h12 = blend(h[1], h[2]);
    let left = [h[0], h01, blend(h01, h12)];
    let weights = left.map(|p| p[3]);
    let poles = left.map(|p| std::array::from_fn(|k| origin[k] + p[k] / p[3]));
    Ok(IsoCurve::new(
        Axis::new(2, vec![lo, lo, lo, cut, cut, cut])?,
        poles.to_vec(),
        weights.to_vec(),
    )?)
}

/// Strictly monotone chord projection is certified in the caller.
/// Retain the closest representable native parameter to the requested
/// physical source contact, then independently gate the original lift.
fn source_parameter(arc: &IsoCurve, target: Point, chord: Point, tolerance: f64) -> F<f64> {
    let start = arc.poles()[0];
    let proj = |p| dot(difference(p, start), chord);
    let dest = proj(target);
    let upper = proj(arc.poles()[2]);
    if !dest.is_finite() || !(dest > 0. && dest < upper) {
        return Err(CircleLineFilletError::NoInteriorContact);
    }
    let [a, b] = arc.axis().domain();
    let mut lo = a;
    let mut hi = b;
    for _ in 0..96 {
        let mid = lo + (hi - lo) * 0.5;
        if mid == lo || mid == hi {
            break;
        }
        let v = proj(arc.jet_ordered(mid, 0)?[0]);
        if v < dest {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let cut = [lo, hi]
        .into_iter()
        .filter(|t| a < *t && *t < b)
        .map(|t| arc.jet_ordered(t, 0).map(|j| (t, distance(j[0], target))))
        .collect::<Result<Vec<_>, _>>()?
        .into_iter()
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .ok_or(CircleLineFilletError::NoInteriorContact)?;
    if !cut.1.is_finite() || cut.1 > tolerance {
        return Err(CircleLineFilletError::NoInteriorContact);
    }
    Ok(cut.0)
}

struct Admission<'a> {
    arc: &'a IsoCurve,
    line: &'a IsoCurve,
    spec: CircleLineFilletSpec,
    normal: Point,
    chord: Point,
    travel: Point,
    length: f64,
    side: i8,
    offset_radius: f64,
    source_bound: f64,
}

impl Admission<'_> {
    fn candidate(&self, line_distance: f64) -> F<NativeCircleLineFillet> {
        let CircleLineFilletSpec {
            source_center_mm: origin,
            source_radius_mm: source_radius,
            radius_mm: r,
            position_tolerance_mm: pt,
            tangent_tolerance_deg: tt,
        } = self.spec;
        if !(line_distance > 0. && line_distance < self.length) {
            return Err(CircleLineFilletError::NoInteriorContact);
        }
        let [v0, v1] = self.line.axis().domain();
        let v = v0 + (v1 - v0) * line_distance / self.length;
        if !(v0 < v && v < v1) {
            return Err(CircleLineFilletError::NoInteriorContact);
        }
        let line_jet = self.line.jet_ordered(v, 1)?;
        let q = line_jet[0];
        let center = plus_scaled(q, cross(self.normal, self.travel), f64::from(self.side) * r);
        let radial = difference(center, origin);
        let radial_error = (norm(radial) - self.offset_radius).abs();
        set_gate("circle_line_center_offset_mm", radial_error, pt)?;
        let target = plus_scaled(origin, unit(radial)?, source_radius);
        let u = source_parameter(self.arc, target, self.chord, pt)?;
        let arc_jet = self.arc.jet_ordered(u, 1)?;
        let p = arc_jet[0];
        let e0 = unit(arc_jet[1])?;
        let e1 = unit(line_jet[1])?;
        // True source radial tangent at the selected retained contact.
        let source_tangent = cross(self.normal, unit(difference(p, origin))?);
        set_gate(
            "circle_line_source_contact_tangent_deg",
            angle(source_tangent, e0)?,
            tt,
        )?;
        let det = dot(self.normal, cross(e0, e1));
        if det.abs() <= 1e-8 || det.signum() != f64::from(self.side) {
            return Err(CircleLineFilletError::WrongSideContact);
        }
        let sine = norm(cross(e0, e1));
        let cosine = dot(e0, e1).clamp(-1., 1.);
        let tan_half = if cosine >= 0. {
            sine / (1. + cosine)
        } else {
            (1. - cosine) / sine
        };
        let t = r * tan_half;
        if !t.is_finite() || t <= 0. {
            return Err(CircleLineFilletError::WrongSideContact);
        }
        let m = plus_scaled(p, e0, t);
        let m2 = plus_scaled(q, e1, -t);
        set_gate("circle_line_tangent_intersection_mm", distance(m, m2), pt)?;
        // Also prove the fillet center is on the intended side of the actual
        // original tangent, not just at a matching unsigned radius.
        let expected_center = plus_scaled(p, cross(self.normal, e0), f64::from(self.side) * r);
        set_gate(
            "circle_line_oriented_source_center_mm",
            distance(center, expected_center),
            pt,
        )?;
        let weight = 1. / 1.0_f64.hypot(tan_half);
        let fillet = IsoCurve::new(
            Axis::new(2, vec![0., 0., 0., 1., 1., 1.])?,
            vec![p, m, q],
            vec![1., weight, 1.],
        )?;
        let retained_arc = split_left(self.arc, u)?;
        let retained_line = affine(q, self.line.poles()[1], v, v1)?;
        let arc_bound = rational_retained_bound(self.arc, u, &retained_arc)?;
        let line_bound = retained_gap(self.line, v, q)?;
        let radius_bound = certify_radius(&fillet, center, r)?;
        let corner = self.arc.poles()[2];
        let plane_bound =
            certify_plane(&fillet, [corner, self.line.poles()[1]], corner, self.normal)?;
        let direction = unit(std::array::from_fn(|k| e0[k] + e1[k]))?;
        let progress = certify_progress(&fillet, direction)?;
        let original = [arc_jet, line_jet];
        let kept = [
            retained_arc.jet_ordered(u, 1)?,
            retained_line.jet_ordered(v, 1)?,
        ];
        let added = [fillet.jet_ordered(0., 1)?, fillet.jet_ordered(1., 1)?];
        let mut join = 0.0_f64;
        let mut tangent = 0.0_f64;
        for i in 0..2 {
            join = join
                .max(distance(original[i][0], added[i][0]))
                .max(distance(kept[i][0], added[i][0]));
            tangent = tangent
                .max(angle(original[i][1], added[i][1])?)
                .max(angle(kept[i][1], added[i][1])?);
        }
        set_gate("circle_line_retained_arc_bound_mm", arc_bound, pt)?;
        set_gate("circle_line_retained_line_bound_mm", line_bound, pt)?;
        set_gate("circle_line_radius_bound_mm", radius_bound, pt)?;
        set_gate("circle_line_plane_bound_mm", plane_bound, pt)?;
        set_gate("circle_line_join_mm", join, pt)?;
        set_gate("circle_line_join_tangent_deg", tangent, tt)?;
        Ok(NativeCircleLineFillet {
            original: [self.arc.clone(), self.line.clone()],
            retained: [retained_arc, retained_line],
            fillet,
            original_trim_parameters: [u, v],
            center_mm: center,
            radius_mm: r,
            oriented_offset_side: self.side,
            line_setback_mm: line_distance,
            source_circle_radius_gap_bound_mm: self.source_bound,
            retained_arc_source_gap_bound_mm: arc_bound,
            retained_line_source_gap_bound_mm: line_bound,
            radius_gap_bound_mm: radius_bound,
            plane_gap_bound_mm: plane_bound,
            max_join_gap_mm: join,
            max_join_tangent_angle_deg: tangent,
            projected_speed_lower_mm_per_parameter: progress,
            projection_direction: direction,
        })
    }
}

/// True radius fillet into a native original circular rational quadratic
/// (one nonperiodic span, minor arc under 180 degrees) followed by a native
/// affine segment sharing the exact oriented corner.
///
/// The source circle declaration is independently bounded over the whole
/// stored rational arc. Intersect the oriented line-offset locus with the
/// source circle offset locus R +/- r; every candidate must yield strict
/// interior original native cuts, correct directed contacts, an entire
/// certified circular fillet and an entire certified retained source
/// restriction. No fitting or substitution of the source by a sampled curve.
pub fn fillet_native_circle_line(
    arc: &IsoCurve,
    line: &IsoCurve,
    spec: CircleLineFilletSpec,
) -> F<NativeCircleLineFillet> {
    let CircleLineFilletSpec {
        source_center_mm: origin,
        source_radius_mm: source_radius,
        radius_mm: r,
        position_tolerance_mm: pt,
        tangent_tolerance_deg: tt,
    } = spec;
    if !source_radius.is_finite()
        || source_radius <= 0.
        || !r.is_finite()
        || r <= 0.
        || origin.iter().any(|x| !x.is_finite())
        || !valid_tol(pt)
        || !valid_tol(tt)
    {
        return Err(Failure::InvalidInput.into());
    }
    if arc.axis().degree() != 2 || arc.poles().len() != 3 || !is_affine(line) {
        return Err(Failure::UnsupportedSource.into());
    }
    let start = arc.poles()[0];
    let corner = arc.poles()[2];
    if corner != line.poles()[0] {
        return Err(Failure::NoncoincidentCorner.into());
    }
    let first_radial = unit(difference(start, origin))?;
    let last_radial = unit(difference(corner, origin))?;
    let n = cross(first_radial, last_radial);
    if norm(n) <= 1e-8 {
        return Err(Failure::UnsupportedSource.into());
    }
    let normal = unit(n)?;
    let chord = unit(difference(corner, start))?;
    certify_progress(arc, chord)?;
    let source_bound = certify_radius(arc, origin, source_radius)?;
    set_gate("circle_line_original_circle_bound_mm", source_bound, pt)?;
    let source_plane = certify_plane(arc, [origin, line.poles()[1]], corner, normal)?;
    if source_plane > pt {
        return Err(Failure::Noncoplanar.into());
    }
    let [lo, hi] = arc.axis().domain();
    for (t, radial) in [(lo, first_radial), (hi, last_radial)] {
        let j = arc.jet_ordered(t, 1)?;
        set_gate(
            "circle_line_original_circle_tangent_deg",
            angle(j[1], cross(normal, radial))?,
            tt,
        )?;
    }
    let line_vec = difference(line.poles()[1], corner);
    let length = norm(line_vec);
    if !length.is_finite() || length <= 0. {
        return Err(Failure::UnsupportedSource.into());
    }
    let travel = unit(line_vec)?;
    let incoming = unit(arc.jet_ordered(hi, 1)?[1])?;
    let turn = dot(normal, cross(incoming, travel));
    if turn.abs() <= 1e-8 {
        return Err(Failure::UnsupportedSource.into());
    }
    let side = if turn > 0. { 1 } else { -1 };
    let offset_radius = source_radius - f64::from(side) * r;
    if !offset_radius.is_finite() || offset_radius <= 0. {
        return Err(Failure::RadiusCollapse.into());
    }
    let offset = plus_scaled(
        difference(corner, origin),
        cross(normal, travel),
        f64::from(side) * r,
    );
    let projection = dot(offset, travel);
    let perpendicular = plus_scaled(offset, travel, -projection);
    let discriminant = offset_radius * offset_radius - dot(perpendicular, perpendicular);
    if !discriminant.is_finite() || discriminant <= 0. {
        return Err(CircleLineFilletError::NoInteriorContact);
    }
    let root = discriminant.sqrt();
    let admission = Admission {
        arc,
        line,
        spec,
        normal,
        chord,
        travel,
        length,
        side,
        offset_radius,
        source_bound,
    };
    let mut accepted = None;
    let mut failure = CircleLineFilletError::NoInteriorContact;
    for d in [-projection - root, -projection + root] {
        match admission.candidate(d) {
            Ok(result) => {
                if accepted.is_some() {
                    return Err(CircleLineFilletError::AmbiguousCenters);
                }
                accepted = Some(result);
            }
            Err(CircleLineFilletError::NoInteriorContact) => {}
            Err(e) => failure = e,
        }
    }
    accepted.ok_or(failure)
}

mod circle_circle;
pub use circle_circle::{
    fillet_native_circle_circle, CircleCircleFilletError, CircleCircleFilletSpec,
    NativeCircleCircleFillet,
};
