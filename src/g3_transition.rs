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
