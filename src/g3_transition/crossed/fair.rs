//! Deterministic bounded quadratic line minimization in a genuine
//! homogeneous crossed-guide nullspace. W and all protected constraints
//! are unchanged. The explicit parametric energy is not visual fairness.
use super::{coefficient_match, CrossGuidedG3, TrimG3Side};
use crate::{
    nurbs::{IsoCurve, Surface},
    refine::Direction,
    Error, Point,
};

#[derive(Clone, Debug, PartialEq)]
pub enum FairGuideError {
    InvalidInput,
    NoDegreeOfFreedom,
    NoImprovement,
    Uncertified,
    Geometry(Error),
}
impl From<Error> for FairGuideError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
#[derive(Clone, Debug, PartialEq)]
pub struct FairCrossedG3 {
    pub surface: Surface,
    pub objective_before: f64,
    pub objective_after: f64,
    pub nullspace_dimension: usize,
    pub selected_mode: usize,
    pub line_step_mm: f64,
    pub max_pole_movement_mm: f64,
    pub normal_lower_bound_before: f64,
    pub normal_lower_bound: f64,
    pub normal_pair_count: usize,
    pub max_original_residuals: [f64; 4],
    pub max_boundary_jet_gap: f64,
    pub max_guide_gap_mm: f64,
    pub max_guide_derivative_gap: f64,
    pub quadrature_stations: usize,
}
type Station = (f64, f64, f64);
const X: [f64; 12] = [
    -0.9815606342467192,
    -0.9041172563704749,
    -0.7699026741943047,
    -0.5873179542866175,
    -0.3678314989981802,
    -0.1252334085114689,
    0.1252334085114689,
    0.3678314989981802,
    0.5873179542866175,
    0.7699026741943047,
    0.9041172563704749,
    0.9815606342467192,
];
const W: [f64; 12] = [
    0.04717533638651183,
    0.1069393259953184,
    0.1600783285433462,
    0.2031674267230659,
    0.2334925365383548,
    0.2491470458134028,
    0.2491470458134028,
    0.2334925365383548,
    0.2031674267230659,
    0.1600783285433462,
    0.1069393259953184,
    0.04717533638651183,
];
fn quadrature(s: &Surface) -> Vec<Station> {
    let mut result = Vec::new();
    for u in s.axes().0.knots().windows(2).filter(|w| w[0] < w[1]) {
        for v in s.axes().1.knots().windows(2).filter(|w| w[0] < w[1]) {
            let (hu, hv) = ((u[1] - u[0]) * 0.5, (v[1] - v[0]) * 0.5);
            let (mu, mv) = (u[0] + hu, v[0] + hv);
            for (x, wx) in X.into_iter().zip(W) {
                for (y, wy) in X.into_iter().zip(W) {
                    result.push((mu + hu * x, mv + hv * y, hu * hv * wx * wy));
                }
            }
        }
    }
    result
}
fn second(s: &Surface, u: f64, v: f64) -> Result<[Point; 3], Error> {
    let j = s.jet_ordered(u, v, 2)?;
    Ok([j[2][0], j[1][1].map(|x| x * 2f64.sqrt()), j[0][2]])
}
fn dot(a: [Point; 3], b: [Point; 3]) -> f64 {
    a.into_iter()
        .flatten()
        .zip(b.into_iter().flatten())
        .map(|(x, y)| x * y)
        .sum()
}
fn energy(s: &Surface, stations: &[Station]) -> Result<f64, Error> {
    let mut e = 0.;
    for &(u, v, w) in stations {
        let d = second(s, u, v)?;
        e += w * dot(d, d);
    }
    if !e.is_finite() {
        return Err(Error::Singular);
    }
    Ok(e)
}
fn measure(
    base: &CrossGuidedG3,
    s: &Surface,
    left: TrimG3Side<'_>,
    right: TrimG3Side<'_>,
) -> Result<([f64; 4], f64, f64, f64), FairGuideError> {
    if s.weights() != base.surface.weights() {
        return Err(FairGuideError::Uncertified);
    }
    let (original, _) = super::super::audit_original_trim_seams(s, left, right)?;
    let target = IsoCurve::new(
        s.axes().1.clone(),
        base.crossing.1.poles().to_vec(),
        base.crossing.1.weights().to_vec(),
    )?;
    if !coefficient_match(&s.iso_curve(Direction::V, base.crossing.0)?, &target) {
        return Err(FairGuideError::Uncertified);
    }
    for (t, g) in &base.parallel {
        if !coefficient_match(&s.iso_curve(Direction::U, *t)?, g) {
            return Err(FairGuideError::Uncertified);
        }
    }
    let mut border = 0f64;
    let mut pos = 0f64;
    let mut derivative = 0f64;
    for span in s.axes().0.knots().windows(2).filter(|w| w[0] < w[1]) {
        for k in 0..=32 {
            let t = if k == 32 {
                span[1]
            } else {
                span[0] + (span[1] - span[0]) * f64::from(k) / 32.
            };
            for v in [0., 1.] {
                let a = base.surface.jet_ordered(t, v, 3)?;
                let b = s.jet_ordered(t, v, 3)?;
                for i in 0..=3 {
                    for j in 0..=3 - i {
                        border = border.max(crate::distance(a[i][j], b[i][j]));
                    }
                }
            }
            for (v, g) in &base.parallel {
                let a = g.jet(t)?;
                let b = s.jet_ordered(t, *v, 3)?;
                pos = pos.max(crate::distance(a[0], b[0][0]));
                for d in 1..=3 {
                    derivative = derivative.max(crate::distance(a[d], b[d][0]));
                }
            }
        }
    }
    let [lo, hi] = base.crossing.1.axis().domain();
    for k in 0..=64 {
        let t = f64::from(k) / 64.;
        let a = base
            .crossing
            .1
            .jet(if k == 64 { hi } else { lo + (hi - lo) * t })?;
        let b = s.jet_ordered(base.crossing.0, t, 3)?;
        pos = pos.max(crate::distance(a[0], b[0][0]));
        for d in 1..=3 {
            derivative = derivative.max(crate::distance(
                a[d].map(|x| x * (hi - lo).powi(d as i32)),
                b[0][d],
            ));
        }
        for e in [0., 1.] {
            border = border.max(crate::distance(
                base.surface.jet_ordered(e, t, 0)?[0][0],
                s.jet_ordered(e, t, 0)?[0][0],
            ));
        }
    }
    if border > 1e-7 || pos > 1e-8 || derivative > 1e-7 {
        return Err(FairGuideError::Uncertified);
    }
    Ok((original, border, pos, derivative))
}

/// For the admitted degree-ten transverse profile the exact polynomial
/// nullspace is V^4(1-V)^4(V-a)(V-b) (one transverse dimension). The U
/// nullspace has zero first/last controls and zero evaluation at the
/// crossing station; eliminate the largest nonzero interior basis value
/// to construct one independent mode per remaining interior coefficient.
/// Keep W fixed. Along each mode the chosen 12x12-per-cell quadrature energy
/// E = integral (|Suu|² + 2|Suv|² + |Svv|²) is exactly quadratic in the
/// scalar edit. Choose the best bounded line candidate, then backtrack
/// if the existing normal guard/actual hard-guide replay cannot admit it.
/// This is a bounded coordinate line minimization, not a global optimum.
pub fn fair_crossed_g3(
    left: TrimG3Side<'_>,
    right: TrimG3Side<'_>,
    base: &CrossGuidedG3,
    normal: Point,
    max_motion_mm: f64,
) -> Result<FairCrossedG3, FairGuideError> {
    if !base.matches_faces(left.face, right.face)
        || !max_motion_mm.is_finite()
        || !(0. < max_motion_mm && max_motion_mm <= 0.1)
    {
        return Err(FairGuideError::InvalidInput);
    }
    let l = normal.iter().map(|x| x * x).sum::<f64>().sqrt();
    if !l.is_finite() || l <= 0. {
        return Err(FairGuideError::InvalidInput);
    }
    let direction = normal.map(|x| x / l);
    let s = &base.surface;
    let (u, v) = s.axes();
    let n = u.pole_count();
    // A fixed-weight displacement parallel to the projection normal
    // leaves the projected coordinates (and projected cross product)
    // unchanged for the entire bounded line in exact arithmetic. Require
    // the original positive coefficient certificate in that same gauge,
    // plus independent final native replay to guard numerical roundoff.
    let original_cert = crate::differential::certify_multiguide_transition_normal(s, normal)
        .map_err(|_| FairGuideError::Uncertified)?;
    measure(base, s, left, right)?;
    if base.parallel.len() != 2 || v.degree() != 10 || v.pole_count() != 11 || n < 4 {
        return Err(FairGuideError::NoDegreeOfFreedom);
    }
    let b = u.basis_derivatives(base.crossing.0, 0)?;
    let pivot = (1..n - 1)
        .max_by(|a, c| b[*a][0].abs().total_cmp(&b[*c][0].abs()))
        .ok_or(FairGuideError::NoDegreeOfFreedom)?;
    if b[pivot][0].abs() <= 1e-12 {
        return Err(FairGuideError::NoDegreeOfFreedom);
    }
    let a = base.parallel[0].0;
    let c = base.parallel[1].0;
    let vb = [
        a * c / 210.,
        (2. * a * c - a - c) / 252.,
        (1. - a) * (1. - c) / 210.,
    ];
    let stations = quadrature(s);
    let before = energy(s, &stations)?;
    let mut choices = Vec::new();
    for i in (1..n - 1).filter(|&i| i != pivot) {
        let mut values = vec![[0.; 3]; s.poles().len()];
        for (j, f) in vb.into_iter().enumerate() {
            for (k, m) in [(i, 1.), (pivot, -b[i][0] / b[pivot][0])] {
                let index = (4 + j) * n + k;
                values[index] = direction.map(|d| d * f * m / s.weights()[index]);
            }
        }
        let maximum = values
            .iter()
            .map(|p| p.iter().map(|x| x * x).sum::<f64>().sqrt())
            .fold(0., f64::max);
        if maximum <= 0. || !maximum.is_finite() {
            continue;
        }
        values
            .iter_mut()
            .for_each(|p| p.iter_mut().for_each(|x| *x /= maximum));
        let mode = Surface::new(u.clone(), v.clone(), values.clone(), s.weights().to_vec())?;
        let (mut g, mut h) = (0., 0.);
        for &(u, v, w) in &stations {
            let x = second(s, u, v)?;
            let y = second(&mode, u, v)?;
            g += w * dot(x, y);
            h += w * dot(y, y);
        }
        if h <= 0. || !h.is_finite() || !g.is_finite() {
            continue;
        }
        let t = (-g / h).clamp(-max_motion_mm, max_motion_mm);
        let improvement = -(2. * g * t + h * t * t);
        if improvement > 1e-12 * before.max(1.) {
            choices.push((improvement, i, t, values));
        }
    }
    let dimension = n - 3;
    if choices.is_empty() {
        return Err(FairGuideError::NoImprovement);
    }
    choices.sort_by(|a, b| b.0.total_cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
    for (_, mode, mut step, values) in choices {
        for _ in 0..=10 {
            let poles = s
                .poles()
                .iter()
                .zip(&values)
                .map(|(p, q)| std::array::from_fn(|d| p[d] + step * q[d]))
                .collect();
            if let Ok(candidate) = Surface::new(u.clone(), v.clone(), poles, s.weights().to_vec()) {
                if let Ok(cert) =
                    crate::differential::certify_multiguide_transition_normal(&candidate, normal)
                {
                    if let Ok((original, border, pos, derivative)) =
                        measure(base, &candidate, left, right)
                    {
                        let after = energy(&candidate, &stations)?;
                        let movement = candidate
                            .poles()
                            .iter()
                            .zip(s.poles())
                            .map(|(p, q)| crate::distance(*p, *q))
                            .fold(0., f64::max);
                        if before - after > 1e-12 * before.max(1.)
                            && movement <= max_motion_mm + 1e-12
                        {
                            return Ok(FairCrossedG3 {
                                surface: candidate,
                                objective_before: before,
                                objective_after: after,
                                nullspace_dimension: dimension,
                                selected_mode: mode,
                                line_step_mm: step,
                                max_pole_movement_mm: movement,
                                normal_lower_bound_before: original_cert.lower_bound,
                                normal_lower_bound: cert.lower_bound,
                                normal_pair_count: cert.pairs,
                                max_original_residuals: original,
                                max_boundary_jet_gap: border,
                                max_guide_gap_mm: pos,
                                max_guide_derivative_gap: derivative,
                                quadrature_stations: stations.len(),
                            });
                        }
                    }
                }
            }
            step *= 0.5;
        }
    }
    Err(FairGuideError::Uncertified)
}
