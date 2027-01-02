//! Designer-defined quantitative curvature control: bounded protected
//! polynomial native chart; no donor, emotional inference or optical target.
use crate::{
    differential::{analyze, certify_projected_normal},
    distance, norm,
    nurbs::{Axis, Surface},
    Error, Jet, Point,
};

const DEGREE: usize = 10;
const COUNT: usize = DEGREE + 1;
const TARGET_TOL: f64 = 1e-8;
const PROTECTION_TOL: f64 = 1e-8;

#[derive(Clone, Debug, PartialEq)]
pub struct CharacterProposal {
    /// Independently constructed native geometry; input remains immutable.
    pub surface: Surface,
    /// Signed normal curvatures in the native increasing U and V directions,
    /// respectively, measured at the chart center (inverse mm). These are
    /// not necessarily principal curvatures.
    pub achieved_curvatures_per_mm: [f64; 2],
    /// Actual whole-support conservative motion bound: maximum stored pole
    /// displacement, using unchanged unit weights and positive basis.
    pub max_pole_motion_mm: f64,
    /// Existing whole-support projected derivative normal certificate.
    pub projected_normal_lower_bound: f64,
    pub normal_pairs: usize,
    /// Actual measured center position and normalized protected jet residual.
    pub center_position_gap_mm: f64,
    pub protected_center_jet_gap: f64,
}
fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
/// An outward binary64 upper bound on the exact Euclidean distance between
/// the two *stored* pole positions. Each nonnegative operation is rounded
/// outward; zero is exact only for equal coordinates. In particular a
/// nonzero subnormal whose square underflows still contributes a positive
/// upper bound. A nonfinite intermediate is rejected rather than admitted.
fn stored_motion_upper(a: Point, b: Point) -> Result<f64, Error> {
    let mut sum = 0.0_f64;
    for (x, y) in a.into_iter().zip(b) {
        if !x.is_finite() || !y.is_finite() {
            return Err(Error::ConstraintViolation);
        }
        if x == y {
            continue;
        }
        let delta = (x - y).abs().next_up();
        let square = (delta * delta).next_up();
        sum = (sum + square).next_up();
        if !sum.is_finite() {
            return Err(Error::ConstraintViolation);
        }
    }
    if sum == 0. {
        return Ok(0.);
    }
    let upper = sum.sqrt().next_up();
    if !upper.is_finite() {
        return Err(Error::ConstraintViolation);
    }
    Ok(upper)
}
fn curvature(j: &Jet, normal: Point) -> Result<[f64; 2], Error> {
    let a = norm(j[1][0]);
    let b = norm(j[0][1]);
    if !a.is_finite() || !b.is_finite() || a <= 0. || b <= 0. {
        return Err(Error::Singular);
    }
    let out = [dot(j[2][0], normal) / a / a, dot(j[0][2], normal) / b / b];
    if out.iter().any(|v| !v.is_finite()) {
        return Err(Error::Singular);
    }
    Ok(out)
}

/// Realize two independently specified signed **directional normal** curvature
/// targets at the normalized chart center, retaining the original center
/// position and first/mixed jets, plus complete boundary derivatives through
/// order three. Bounded admission: unit weights, degree10 clamped single span
/// in each axis, regular original and result under the same projected normal.
///
/// A=S(u)S(v)(u-1/2)^2 and B=S(u)S(v)(v-1/2)^2 for S(t)=[4t(1-t)]^4.
/// Both scalar modes have support only in degree10 Bernstein control rows and
/// columns 4..=6. Their center Hessians are respectively diag(2,0) and
/// diag(0,2) in normalized parameters; all other protected center derivatives
/// vanish. This is a bounded inverse character control, not a donor transfer.
/// The projected normal certificate is a regularity check, not global
/// embedding or industrial Class-A certification.
pub fn solve_center_character(
    source: &Surface,
    targets_per_mm: [f64; 2],
    max_pole_motion_mm: f64,
) -> Result<CharacterProposal, Error> {
    let (u, v) = source.axes();
    if [u, v]
        .iter()
        .any(|a| a.degree() != DEGREE || a.pole_count() != COUNT)
        || source.weights().iter().any(|&w| w != 1.)
        || targets_per_mm.iter().any(|v| !v.is_finite())
        || !max_pole_motion_mm.is_finite()
        || max_pole_motion_mm <= 0.
    {
        return Err(Error::InvalidInput);
    }
    // The native mathematical midpoint can lie strictly between adjacent
    // binary64 knot values. A single-span clamped chart is exactly the same
    // Bernstein control net under positive affine normalization, so evaluate
    // normalized copies at the exactly representable midpoint instead.
    // The returned surface, and projected-normal certificate, retain the
    // original native axes.
    let normalized_axis = Axis::new(DEGREE, [vec![0.; COUNT], vec![1.; COUNT]].concat())?;
    let normalized = |s: &Surface| {
        Surface::new(
            normalized_axis.clone(),
            normalized_axis.clone(),
            s.poles().to_vec(),
            s.weights().to_vec(),
        )
    };
    let old = normalized(source)?.jet(0.5, 0.5)?;
    let normal = analyze(&old)?.normal;
    certify_projected_normal(source, normal)?;
    let original = curvature(&old, normal)?;
    let length = [norm(old[1][0]), norm(old[0][1])];
    let amplitude: [f64; 2] =
        std::array::from_fn(|i| 0.5 * (targets_per_mm[i] - original[i]) * length[i] * length[i]);
    if length.iter().any(|l| !l.is_finite() || *l <= 0.) || amplitude.iter().any(|a| !a.is_finite())
    {
        return Err(Error::ConstraintViolation);
    }
    // Exact Bernstein power expansions in degree10. S(t)=256 t^4(1-t)^4
    // elevated by (t+(1-t))^2; multiply instead by (t-1/2)^2 for Q.
    // C(10,4)=210, C(10,5)=252, C(10,6)=210.
    let s = [256. / 210., 512. / 252., 256. / 210.];
    let q = [64. / 210., -128. / 252., 64. / 210.];
    let mut poles = source.poles().to_vec();
    let mut motion = 0.0_f64;
    for (j, (&sj, &qj)) in s.iter().zip(&q).enumerate() {
        for (i, (&si, &qi)) in s.iter().zip(&q).enumerate() {
            let idx = (4 + j) * COUNT + 4 + i;
            let delta = amplitude[0] * qi * sj + amplitude[1] * si * qj;
            let candidate = std::array::from_fn(|k| poles[idx][k] + normal[k] * delta);
            let actual = stored_motion_upper(candidate, poles[idx])?;
            if actual > max_pole_motion_mm {
                return Err(Error::ConstraintViolation);
            }
            motion = motion.max(actual);
            poles[idx] = candidate;
        }
    }
    let surface = Surface::new(u.clone(), v.clone(), poles, source.weights().to_vec())?;
    let cert = certify_projected_normal(&surface, normal)?;
    let new = normalized(&surface)?.jet(0.5, 0.5)?;
    let new_normal = analyze(&new)?.normal;
    let achieved = curvature(&new, new_normal)?;
    let center_gap = distance(old[0][0], new[0][0]);
    let mut jet_gap = 0.0_f64;
    for (i, j) in [(1, 0), (0, 1), (1, 1)] {
        let gap = distance(old[i][j], new[i][j]);
        if !gap.is_finite() {
            return Err(Error::ConstraintViolation);
        }
        jet_gap = jet_gap.max(gap);
    }
    if !center_gap.is_finite()
        || center_gap > PROTECTION_TOL
        || jet_gap > PROTECTION_TOL
        || distance(normal, new_normal) > PROTECTION_TOL
        || achieved
            .iter()
            .zip(targets_per_mm)
            .any(|(&a, b)| (a - b).abs() > TARGET_TOL)
    {
        return Err(Error::ConstraintViolation);
    }
    Ok(CharacterProposal {
        surface,
        achieved_curvatures_per_mm: achieved,
        max_pole_motion_mm: motion,
        projected_normal_lower_bound: cert.lower_bound,
        normal_pairs: cert.pairs,
        center_position_gap_mm: center_gap,
        protected_center_jet_gap: jet_gap,
    })
}
