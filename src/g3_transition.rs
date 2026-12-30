//! Septic homogeneous Hermite bridge across original opposite V edges.
//! Compatible along-edge spline bases, independent nonstationary denominator
//! jets, affine positive transverse scales. No trim, corner or solid sewing.
use crate::{
    differential::{certify_septic_transition_normal, compare_ordered, NormalAlignment},
    nurbs::{Axis, Surface},
    Error, Point,
};

#[derive(Clone, Debug, PartialEq)]
pub struct RationalG3Transition {
    pub surface: Surface,
    pub normal_lower_bound: f64,
    pub normal_pair_count: usize,
    pub max_position_gap_mm: f64,
    pub max_normal_angle_deg: f64,
    pub max_shape_operator_gap: f64,
    pub max_curvature_gradient_gap: f64,
    sources: [Surface; 2],
    pub original_v_edges: [f64; 2],
    pub transverse_scales: [f64; 2],
}

impl RationalG3Transition {
    /// Source identity is exact, including native axes, poles and weights.
    pub fn matches_sources(&self, left: &Surface, right: &Surface) -> bool {
        &self.sources[0] == left && &self.sources[1] == right
    }
}

type HPoint = [f64; 4];

fn collar(surface: &Surface, upper: bool, scale: f64) -> Result<Vec<[HPoint; 4]>, Error> {
    let (u, v) = surface.axes();
    let t = v.domain()[usize::from(upper)];
    let basis = v.basis_derivatives(t, 3)?;
    let n = u.pole_count();
    let mut data = vec![[[0.; 4]; 4]; n];
    for (i, jets) in data.iter_mut().enumerate() {
        for (j, b) in basis.iter().enumerate() {
            let k = j * n + i;
            let p = surface.poles()[k];
            let w = surface.weights()[k];
            let h = [w * p[0], w * p[1], w * p[2], w];
            for (order, jet) in jets.iter_mut().enumerate() {
                for (component, value) in jet.iter_mut().enumerate() {
                    *value += b[order] * h[component];
                }
            }
        }
        // The first/second/third derivatives are in the bridge chart [0,1].
        for k in 0..4 {
            jets[1][k] *= scale;
            jets[2][k] *= scale * scale;
            jets[3][k] *= scale * scale * scale;
        }
    }
    if data.iter().flatten().flatten().any(|x| !x.is_finite()) {
        return Err(Error::Singular);
    }
    Ok(data)
}

/// Original VMax on `left` and VMin on `right`, in increasing native U.
/// Positive scales are ds/dt for each original native V coordinate versus
/// bridge V t. U basis must match exactly and be C3 at interior knots.
/// Homogeneous endpoint 3-jets specify the eight septic rows: the quotient
/// recurrence then matches the Euclidean 3-jet with its affine chain rule.
/// Nonpositive reconstructed weights or failed regularity/actual original
/// seam checks are refused. This is not global injectivity certification.
pub fn bridge_rational_g3(
    left: &Surface,
    right: &Surface,
    transverse_scales: [f64; 2],
    normal_direction: Point,
) -> Result<RationalG3Transition, Error> {
    let (u, lv) = left.axes();
    let (ru, rv) = right.axes();
    if u != ru || u.degree() > 6 || !transverse_scales.iter().all(|x| (1e-3..=1e3).contains(x)) {
        return Err(Error::InvalidInput);
    }
    let n = u.pole_count();
    let d = u.degree();
    let distinct = &u.knots()[d + 1..n];
    if distinct
        .iter()
        .any(|k| distinct.iter().filter(|v| *v == k).count() + 3 > d)
    {
        return Err(Error::ConstraintViolation);
    }
    let a = collar(left, true, transverse_scales[0])?;
    let b = collar(right, false, transverse_scales[1])?;
    let mut poles = Vec::with_capacity(n * 8);
    let mut weights = Vec::with_capacity(n * 8);
    for row in 0..8 {
        for i in 0..n {
            let (jets, sign, distance) = if row < 4 {
                (a[i], 1., row)
            } else {
                (b[i], -1., 7 - row)
            };
            let h: HPoint = std::array::from_fn(|k| {
                let d = distance as f64;
                jets[0][k]
                    + sign * d * jets[1][k] / 7.
                    + d * (d - 1.) * jets[2][k] / 84.
                    + sign * d * (d - 1.) * (d - 2.) * jets[3][k] / 1260.
            });
            if !h.iter().all(|x| x.is_finite()) || h[3] <= 0. {
                return Err(Error::ConstraintViolation);
            }
            let p = match row {
                0 => left.poles()[(lv.pole_count() - 1) * n + i],
                7 => right.poles()[i],
                _ => [h[0] / h[3], h[1] / h[3], h[2] / h[3]],
            };
            poles.push(p);
            weights.push(h[3]);
        }
    }
    let surface = Surface::new(
        u.clone(),
        Axis::new(7, [vec![0.; 8], vec![1.; 8]].concat())?,
        poles,
        weights,
    )?;
    let cert = certify_septic_transition_normal(&surface, normal_direction)?;
    let mut maxima = [0.0_f64; 4];
    // Include every original along-knot and stations in each nonzero span.
    for span in u.knots().windows(2).filter(|s| s[1] > s[0]) {
        for i in 0..=32 {
            let t = if i == 32 {
                span[1]
            } else {
                span[0] + (span[1] - span[0]) * i as f64 / 32.
            };
            for (s, v, q) in [(left, lv.domain()[1], 0.), (right, rv.domain()[0], 1.)] {
                let original = s.jet_ordered(t, v, 3)?;
                let result = surface.jet_ordered(t, q, 3)?;
                let r = compare_ordered(&original, &result, NormalAlignment::Same, 3)?;
                let current = [
                    r.position_gap_mm,
                    r.normal_angle_deg.ok_or(Error::ConstraintViolation)?,
                    r.shape_operator_gap.ok_or(Error::ConstraintViolation)?,
                    r.curvature_gradient_gap.ok_or(Error::ConstraintViolation)?,
                ];
                for (m, c) in maxima.iter_mut().zip(current) {
                    *m = m.max(c);
                }
            }
        }
    }
    if maxima[0] > 1e-8 || maxima[1] > 0.1 || maxima[2] > 1e-7 || maxima[3] > 1e-8 {
        return Err(Error::ConstraintViolation);
    }
    Ok(RationalG3Transition {
        surface,
        normal_lower_bound: cert.lower_bound,
        normal_pair_count: cert.pairs,
        max_position_gap_mm: maxima[0],
        max_normal_angle_deg: maxima[1],
        max_shape_operator_gap: maxima[2],
        max_curvature_gradient_gap: maxima[3],
        sources: [left.clone(), right.clone()],
        original_v_edges: [lv.domain()[1], rv.domain()[0]],
        transverse_scales,
    })
}

/// Immutable trim selection with an inward native-UV transverse vector.
/// Full or partial native pcurve interval; reverse controls correspondence.
#[derive(Clone, Copy, Debug)]
pub struct TrimG3Side<'a> {
    pub face: &'a crate::trim::FreeTrimRegion,
    pub ring: usize,
    pub arc: usize,
    pub span: [f64; 2],
    pub reverse: bool,
    pub inward: [f64; 2],
}

#[derive(Clone, Debug, PartialEq)]
pub struct TrimmedG3Transition {
    pub bridge: RationalG3Transition,
    pub max_original_residuals: [f64; 4],
    pub original_stations: usize,
    originals: [crate::trim::FreeTrimRegion; 2],
}
impl TrimmedG3Transition {
    pub fn matches_faces(
        &self,
        left: &crate::trim::FreeTrimRegion,
        right: &crate::trim::FreeTrimRegion,
    ) -> bool {
        &self.originals[0] == left && &self.originals[1] == right
    }
}

fn unit_axis(degree: usize) -> Result<Axis, Error> {
    Axis::new(
        degree,
        [vec![0.; degree + 1], vec![1.; degree + 1]].concat(),
    )
}

fn selected_strip(side: TrimG3Side<'_>, left: bool) -> Result<Surface, Error> {
    let curve = side
        .face
        .loops()
        .get(side.ring)
        .and_then(|r| r.get(side.arc))
        .ok_or(Error::InvalidInput)?;
    let mid = curve.jet((side.span[0] + side.span[1]) * 0.5)?[0];
    let inward = (1..=4).any(|k| {
        let s = 0.1_f64.powi(k);
        let a = std::array::from_fn(|i| mid[i] - s * side.inward[i]);
        let b = std::array::from_fn(|i| mid[i] + s * side.inward[i]);
        side.face.clip_segment(a, b).is_ok_and(|segs| {
            segs.len() == 1 && (segs[0][0] - 0.5).abs() <= 1e-6 && (segs[0][1] - 1.).abs() <= 1e-8
        })
    });
    if !inward {
        return Err(Error::ConstraintViolation);
    }
    // Exact original support-equivalent pullback, not the approximate
    // extension fallback: no crossing slanted native-cell boundaries.
    let strip =
        crate::boundary::trim_edge_strip(side.face, side.ring, side.arc, side.span, side.inward)
            .map_err(|_| Error::ConstraintViolation)?;
    let (u, v) = strip.axes();
    if u.pole_count() != u.degree() + 1 || v.pole_count() != v.degree() + 1 || u.degree() > 6 {
        return Err(Error::InvalidInput);
    }
    let (nu, nv) = (u.pole_count(), v.pole_count());
    let mut poles = Vec::with_capacity(nu * nv);
    let mut weights = Vec::with_capacity(nu * nv);
    for j in 0..nv {
        for i in 0..nu {
            let k = (if left { nv - 1 - j } else { j }) * nu
                + if side.reverse { nu - 1 - i } else { i };
            poles.push(strip.poles()[k]);
            weights.push(strip.weights()[k]);
        }
    }
    Surface::new(
        unit_axis(u.degree())?,
        unit_axis(v.degree())?,
        poles,
        weights,
    )
}

/// G3 construction over actual selected rational trim arcs. Bounded
/// native single-cell pullback; both composed along bases elevated to
/// their exact common degree, independent native UV scales and reversal.
/// A strip's transverse orientation must enter the retained face.
/// Returns local projected normal certificate; not global embedding.
pub fn bridge_trimmed_g3(
    left: TrimG3Side<'_>,
    right: TrimG3Side<'_>,
    normal_direction: Point,
) -> Result<TrimmedG3Transition, Error> {
    let mut a = selected_strip(left, true)?;
    let mut b = selected_strip(right, false)?;
    use crate::refine::{elevate_degree, Direction};
    while a.axes().0.degree() < b.axes().0.degree() {
        a = elevate_degree(&a, Direction::U)?;
    }
    while b.axes().0.degree() < a.axes().0.degree() {
        b = elevate_degree(&b, Direction::U)?;
    }
    let bridge = bridge_rational_g3(&a, &b, [1., 1.], normal_direction)?;
    let mut maxima = [0.0_f64; 4];
    let mut stations = 0;
    for (side, q, sign) in [(left, 0., -1.), (right, 1., 1.)] {
        let curve = &side.face.loops()[side.ring][side.arc];
        for i in 0..=128 {
            let f = i as f64 / 128.;
            let t = side.span[0]
                + (side.span[1] - side.span[0]) * if side.reverse { 1. - f } else { f };
            let c = curve.jet(t)?;
            let orientation = sign
                * if side.reverse { -1. } else { 1. }
                * (c[1][0] * side.inward[1] - c[1][1] * side.inward[0]);
            if !orientation.is_finite() || orientation == 0. {
                return Err(Error::Singular);
            }
            let original = side.face.surface().jet_ordered(c[0][0], c[0][1], 3)?;
            let out = bridge.surface.jet_ordered(f, q, 3)?;
            let r = compare_ordered(
                &original,
                &out,
                if orientation > 0. {
                    NormalAlignment::Same
                } else {
                    NormalAlignment::Opposite
                },
                3,
            )?;
            for (m, x) in maxima.iter_mut().zip([
                r.position_gap_mm,
                r.normal_angle_deg.ok_or(Error::ConstraintViolation)?,
                r.shape_operator_gap.ok_or(Error::ConstraintViolation)?,
                r.curvature_gradient_gap.ok_or(Error::ConstraintViolation)?,
            ]) {
                *m = m.max(x);
            }
            stations += 1;
        }
    }
    if maxima[0] > 1e-8 || maxima[1] > 0.1 || maxima[2] > 1e-7 || maxima[3] > 1e-8 {
        return Err(Error::ConstraintViolation);
    }
    Ok(TrimmedG3Transition {
        bridge,
        max_original_residuals: maxima,
        original_stations: stations,
        originals: [left.face.clone(), right.face.clone()],
    })
}
