//! Two actual original rational circular minor arcs joined by a certified
//! radius fillet. Both rational source restrictions retain native domains.
use super::{
    angle, certify_plane, certify_progress, certify_radius, cross, difference, distance, dot,
    homogeneous, mix, norm, plus_scaled, rational_restriction_bound, rational_retained_bound,
    set_gate, source_parameter, split_left, unit, valid_tol, Axis, CircleLineFilletError, Failure,
    IsoCurve, Point, I, R,
};
use crate::Error;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CircleCircleFilletSpec {
    /// Both caller-declared original circles are independently certified.
    pub source_centers_mm: [Point; 2],
    pub source_radii_mm: [f64; 2],
    pub radius_mm: f64,
    pub position_tolerance_mm: f64,
    pub tangent_tolerance_deg: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub enum CircleCircleFilletError {
    Curve(Failure),
    /// The offset circles are coincident/concentric or have no distinct
    /// transverse intersections with strict interior source contacts.
    NoInteriorContact,
    /// More than one distinct certifiable radius fillet survived admission.
    AmbiguousCenters,
    /// An offset intersection is on the wrong oriented tangent side.
    WrongSideContact,
}

impl From<Failure> for CircleCircleFilletError {
    fn from(e: Failure) -> Self {
        Self::Curve(e)
    }
}
impl From<Error> for CircleCircleFilletError {
    fn from(e: Error) -> Self {
        Self::Curve(e.into())
    }
}
impl From<CircleLineFilletError> for CircleCircleFilletError {
    fn from(e: CircleLineFilletError) -> Self {
        match e {
            CircleLineFilletError::Curve(e) => Self::Curve(e),
            CircleLineFilletError::NoInteriorContact => Self::NoInteriorContact,
            CircleLineFilletError::AmbiguousCenters => Self::AmbiguousCenters,
            CircleLineFilletError::WrongSideContact => Self::WrongSideContact,
        }
    }
}
impl std::fmt::Display for CircleCircleFilletError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "native original circle/circle fillet: {self:?}")
    }
}
impl std::error::Error for CircleCircleFilletError {}

type F<T> = Result<T, CircleCircleFilletError>;

#[derive(Clone, Debug, PartialEq)]
pub struct NativeCircleCircleFillet {
    pub original: [IsoCurve; 2],
    pub retained: [IsoCurve; 2],
    pub fillet: IsoCurve,
    pub original_trim_parameters: [f64; 2],
    pub center_mm: Point,
    pub radius_mm: f64,
    /// Orientations relative to the first original circle's plane normal.
    pub source_orientations: [i8; 2],
    /// Sign of the actual corner turn in that same oriented plane.
    pub oriented_offset_side: i8,
    pub offset_radii_mm: [f64; 2],
    pub source_circle_radius_gap_bounds_mm: [f64; 2],
    /// Entire original rational left/right restrictions versus stored curves.
    pub retained_source_gap_bounds_mm: [f64; 2],
    pub radius_gap_bound_mm: f64,
    pub plane_gap_bound_mm: f64,
    pub max_center_offset_gap_mm: f64,
    pub max_join_gap_mm: f64,
    pub max_join_tangent_angle_deg: f64,
    pub projected_speed_lower_mm_per_parameter: f64,
    pub projection_direction: Point,
}

fn right_source_controls(c: &IsoCurve, cut: f64, origin: Point) -> R<[[I; 4]; 3]> {
    let [lo, hi] = c.axis().domain();
    let s = I::point(cut)?
        .sub(I::point(lo)?)?
        .div_positive(I::point(hi)?.sub(I::point(lo)?)?)?;
    let h0 = homogeneous(c.poles()[0], c.weights()[0], origin)?;
    let h1 = homogeneous(c.poles()[1], c.weights()[1], origin)?;
    let h2 = homogeneous(c.poles()[2], c.weights()[2], origin)?;
    let h01 = mix(h0, h1, s)?;
    let h12 = mix(h1, h2, s)?;
    Ok([mix(h01, h12, s)?, h12, h2])
}
fn split_right(original: &IsoCurve, cut: f64) -> R<IsoCurve> {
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
    let right = [blend(h01, h12), h12, h[2]];
    let weights = right.map(|p| p[3]);
    let poles = right.map(|p| std::array::from_fn(|k| origin[k] + p[k] / p[3]));
    Ok(IsoCurve::new(
        Axis::new(2, vec![cut, cut, cut, hi, hi, hi])?,
        poles.to_vec(),
        weights.to_vec(),
    )?)
}
fn right_retained_bound(original: &IsoCurve, cut: f64, output: &IsoCurve) -> R<f64> {
    let origin = original.poles()[0];
    let h = right_source_controls(original, cut, origin)?;
    rational_restriction_bound(h, output, origin)
}

#[derive(Clone, Copy)]
struct SourceAdmission {
    normal: Point,
    chord: Point,
    radius_bound: f64,
}

/// For a single rational quadratic minor arc, certify radius and a strictly
/// monotone source chord projection, plus its oriented endpoint tangents.
fn admit_source(
    arc: &IsoCurve,
    center: Point,
    radius: f64,
    position_tol: f64,
    tangent_tol: f64,
) -> F<SourceAdmission> {
    if arc.axis().degree() != 2 || arc.poles().len() != 3 {
        return Err(Failure::UnsupportedSource.into());
    }
    let start = arc.poles()[0];
    let end = arc.poles()[2];
    let radial = [
        unit(difference(start, center))?,
        unit(difference(end, center))?,
    ];
    let n = cross(radial[0], radial[1]);
    if norm(n) <= 1e-8 {
        return Err(Failure::UnsupportedSource.into());
    }
    let normal = unit(n)?;
    let chord = unit(difference(end, start))?;
    certify_progress(arc, chord)?;
    let radius_bound = certify_radius(arc, center, radius)?;
    set_gate(
        "circle_circle_original_radius_bound_mm",
        radius_bound,
        position_tol,
    )?;
    let [lo, hi] = arc.axis().domain();
    for (t, r) in [(lo, radial[0]), (hi, radial[1])] {
        let jet = arc.jet_ordered(t, 1)?;
        set_gate(
            "circle_circle_original_tangent_deg",
            angle(jet[1], cross(normal, r))?,
            tangent_tol,
        )?;
    }
    Ok(SourceAdmission {
        normal,
        chord,
        radius_bound,
    })
}

struct Admission<'a> {
    sources: [&'a IsoCurve; 2],
    spec: CircleCircleFilletSpec,
    source: [SourceAdmission; 2],
    normal: Point,
    orientation: [i8; 2],
    side: i8,
    offset_radii: [f64; 2],
    corner: Point,
}
impl Admission<'_> {
    fn candidate(&self, center: Point) -> F<NativeCircleCircleFillet> {
        let CircleCircleFilletSpec {
            source_centers_mm: centers,
            source_radii_mm: radii,
            radius_mm: r,
            position_tolerance_mm: pt,
            tangent_tolerance_deg: tt,
        } = self.spec;
        let radial = [
            difference(center, centers[0]),
            difference(center, centers[1]),
        ];
        let center_gap = (norm(radial[0]) - self.offset_radii[0])
            .abs()
            .max((norm(radial[1]) - self.offset_radii[1]).abs());
        set_gate("circle_circle_offset_center_mm", center_gap, pt)?;
        let targets = [
            plus_scaled(centers[0], unit(radial[0])?, radii[0]),
            plus_scaled(centers[1], unit(radial[1])?, radii[1]),
        ];
        let cuts = [
            source_parameter(self.sources[0], targets[0], self.source[0].chord, pt)?,
            source_parameter(self.sources[1], targets[1], self.source[1].chord, pt)?,
        ];
        let original = [
            self.sources[0].jet_ordered(cuts[0], 1)?,
            self.sources[1].jet_ordered(cuts[1], 1)?,
        ];
        let points = [original[0][0], original[1][0]];
        let tangents = [unit(original[0][1])?, unit(original[1][1])?];
        for i in 0..2 {
            let source_radial = unit(difference(points[i], centers[i]))?;
            let normal = self.normal.map(|x| x * f64::from(self.orientation[i]));
            set_gate(
                "circle_circle_original_contact_tangent_deg",
                angle(tangents[i], cross(normal, source_radial))?,
                tt,
            )?;
        }
        let det = dot(self.normal, cross(tangents[0], tangents[1]));
        if det.abs() <= 1e-8 || det.signum() != f64::from(self.side) {
            return Err(CircleCircleFilletError::WrongSideContact);
        }
        for i in 0..2 {
            let expected = plus_scaled(
                points[i],
                cross(self.normal, tangents[i]),
                f64::from(self.side) * r,
            );
            set_gate(
                "circle_circle_oriented_center_contact_mm",
                distance(expected, center),
                pt,
            )?;
        }
        let sine = norm(cross(tangents[0], tangents[1]));
        let cosine = dot(tangents[0], tangents[1]).clamp(-1., 1.);
        let tan_half = if cosine >= 0. {
            sine / (1. + cosine)
        } else {
            (1. - cosine) / sine
        };
        let t = r * tan_half;
        if !t.is_finite() || t <= 0. {
            return Err(CircleCircleFilletError::WrongSideContact);
        }
        let middle = plus_scaled(points[0], tangents[0], t);
        let middle2 = plus_scaled(points[1], tangents[1], -t);
        set_gate(
            "circle_circle_tangent_intersection_mm",
            distance(middle, middle2),
            pt,
        )?;
        let weight = 1. / 1.0_f64.hypot(tan_half);
        let fillet = IsoCurve::new(
            Axis::new(2, vec![0., 0., 0., 1., 1., 1.])?,
            vec![points[0], middle, points[1]],
            vec![1., weight, 1.],
        )?;
        let retained = [
            split_left(self.sources[0], cuts[0])?,
            split_right(self.sources[1], cuts[1])?,
        ];
        let retained_bounds = [
            rational_retained_bound(self.sources[0], cuts[0], &retained[0])?,
            right_retained_bound(self.sources[1], cuts[1], &retained[1])?,
        ];
        let radial_bound = certify_radius(&fillet, center, r)?;
        let plane_bound = certify_plane(&fillet, centers, self.corner, self.normal)?;
        let direction = unit(std::array::from_fn(|k| tangents[0][k] + tangents[1][k]))?;
        let progress = certify_progress(&fillet, direction)?;
        let kept = [
            retained[0].jet_ordered(cuts[0], 1)?,
            retained[1].jet_ordered(cuts[1], 1)?,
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
        set_gate(
            "circle_circle_retained_first_bound_mm",
            retained_bounds[0],
            pt,
        )?;
        set_gate(
            "circle_circle_retained_second_bound_mm",
            retained_bounds[1],
            pt,
        )?;
        set_gate("circle_circle_fillet_radius_bound_mm", radial_bound, pt)?;
        set_gate("circle_circle_fillet_plane_bound_mm", plane_bound, pt)?;
        set_gate("circle_circle_fillet_join_mm", join, pt)?;
        set_gate("circle_circle_fillet_tangent_deg", tangent, tt)?;
        Ok(NativeCircleCircleFillet {
            original: [self.sources[0].clone(), self.sources[1].clone()],
            retained,
            fillet,
            original_trim_parameters: cuts,
            center_mm: center,
            radius_mm: r,
            source_orientations: self.orientation,
            oriented_offset_side: self.side,
            offset_radii_mm: self.offset_radii,
            source_circle_radius_gap_bounds_mm: self.source.map(|s| s.radius_bound),
            retained_source_gap_bounds_mm: retained_bounds,
            radius_gap_bound_mm: radial_bound,
            plane_gap_bound_mm: plane_bound,
            max_center_offset_gap_mm: center_gap,
            max_join_gap_mm: join,
            max_join_tangent_angle_deg: tangent,
            projected_speed_lower_mm_per_parameter: progress,
            projection_direction: direction,
        })
    }
}

/// Radius fillet between two actual single-span original rational quadratic
/// circular minor arcs sharing the exact first-end/second-start corner in a
/// common plane. Each source circle may have an independent radius and
/// rational projective parameterization, and either orientation.
///
/// Both source circles are verified across their entire stored support.
/// Intersect their signed offset circles R_i +/- r, recover the actual
/// original native contacts by certified monotone chord projections, and
/// keep the left/right original rational restrictions. Wrong-side contacts,
/// ambiguous centers, non-interior cuts, degenerate loci, or any failed
/// whole-radius, retained-source, plane, regularity or G1 gate are refused.
pub fn fillet_native_circle_circle(
    first: &IsoCurve,
    second: &IsoCurve,
    spec: CircleCircleFilletSpec,
) -> F<NativeCircleCircleFillet> {
    let CircleCircleFilletSpec {
        source_centers_mm: centers,
        source_radii_mm: radii,
        radius_mm: r,
        position_tolerance_mm: pt,
        tangent_tolerance_deg: tt,
    } = spec;
    if !r.is_finite()
        || r <= 0.
        || radii.iter().any(|x| !x.is_finite() || *x <= 0.)
        || centers.iter().flatten().any(|x| !x.is_finite())
        || !valid_tol(pt)
        || !valid_tol(tt)
    {
        return Err(Failure::InvalidInput.into());
    }
    if first.poles().len() != 3 || second.poles().len() != 3 {
        return Err(Failure::UnsupportedSource.into());
    }
    let corner = first.poles()[2];
    if corner != second.poles()[0] {
        return Err(Failure::NoncoincidentCorner.into());
    }
    let source = [
        admit_source(first, centers[0], radii[0], pt, tt)?,
        admit_source(second, centers[1], radii[1], pt, tt)?,
    ];
    let normal = source[0].normal;
    let second_orientation = if dot(normal, source[1].normal) >= 0. {
        1
    } else {
        -1
    };
    let orientation = [1_i8, second_orientation];
    let second_normal = source[1].normal.map(|x| x * f64::from(second_orientation));
    if angle(normal, second_normal)? > tt
        || certify_plane(first, centers, corner, normal)? > pt
        || certify_plane(second, centers, corner, normal)? > pt
    {
        return Err(Failure::Noncoplanar.into());
    }
    let t0 = unit(first.jet_ordered(first.axis().domain()[1], 1)?[1])?;
    let t1 = unit(second.jet_ordered(second.axis().domain()[0], 1)?[1])?;
    let turn = dot(normal, cross(t0, t1));
    if turn.abs() <= 1e-8 {
        return Err(Failure::UnsupportedSource.into());
    }
    let side = if turn > 0. { 1 } else { -1 };
    let offset_radii: [f64; 2] =
        std::array::from_fn(|i| radii[i] - f64::from(side * orientation[i]) * r);
    if offset_radii.iter().any(|x| !x.is_finite() || *x <= 0.) {
        return Err(Failure::RadiusCollapse.into());
    }
    let delta = difference(centers[1], centers[0]);
    let d = norm(delta);
    if !d.is_finite() || d <= 0. {
        return Err(CircleCircleFilletError::NoInteriorContact);
    }
    let a = offset_radii[0];
    let b = offset_radii[1];
    // Equality is a tangent offset locus, not two transverse centers.
    if !(d > (a - b).abs() && d < a + b) {
        return Err(CircleCircleFilletError::NoInteriorContact);
    }
    let axial = (a * a - b * b + d * d) / (2. * d);
    let h2 = a * a - axial * axial;
    if !h2.is_finite() || h2 <= 0. {
        return Err(CircleCircleFilletError::NoInteriorContact);
    }
    let e = unit(delta)?;
    let perpendicular = unit(cross(normal, e))?;
    let midpoint = plus_scaled(centers[0], e, axial);
    let h = h2.sqrt();
    let admission = Admission {
        sources: [first, second],
        spec,
        source,
        normal,
        orientation,
        side,
        offset_radii,
        corner,
    };
    let mut accepted = None;
    let mut failure = CircleCircleFilletError::NoInteriorContact;
    for sign in [-1., 1.] {
        let center = plus_scaled(midpoint, perpendicular, sign * h);
        match admission.candidate(center) {
            Ok(result) => {
                if accepted.is_some() {
                    return Err(CircleCircleFilletError::AmbiguousCenters);
                }
                accepted = Some(result);
            }
            Err(CircleCircleFilletError::NoInteriorContact) => {}
            Err(e) => failure = e,
        }
    }
    accepted.ok_or(failure)
}
