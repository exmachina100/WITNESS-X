//! Bounded intersecting complete rational guide net on immutable original
//! trimmed G3 seam bridge. No general guide inversion or fairness parity.
use super::{audit_original_trim_seams, guide_trimmed_g3_multi, G3GuideSection, TrimG3Side};
use crate::{
    nurbs::{IsoCurve, Surface},
    refine::{elevate_degree, Direction},
    Error, Point,
};

#[derive(Clone, Debug, PartialEq)]
pub enum CrossGuideError {
    InvalidInput,
    IncompatibleGuide,
    Geometry(Error),
}
impl From<Error> for CrossGuideError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
#[derive(Clone, Debug, PartialEq)]
pub struct CrossGuidedG3 {
    pub surface: Surface,
    pub normal_lower_bound: f64,
    pub normal_pair_count: usize,
    pub max_original_residuals: [f64; 4],
    pub max_boundary_jet_gap: f64,
    pub max_guide_position_gap_mm: f64,
    pub max_guide_derivative_gap: f64,
    pub original_stations: usize,
    /// Sampled squared Euclidean parametric second-derivative proxy;
    /// it is not intrinsic bending or an aesthetic fairness optimum.
    pub sampled_bending_proxy: [f64; 2],
    sources: [crate::trim::FreeTrimRegion; 2],
    parallel: Vec<(f64, IsoCurve)>,
    crossing: (f64, IsoCurve),
}
impl CrossGuidedG3 {
    pub fn matches_faces(
        &self,
        a: &crate::trim::FreeTrimRegion,
        b: &crate::trim::FreeTrimRegion,
    ) -> bool {
        &self.sources[0] == a && &self.sources[1] == b
    }
    pub fn matches_guides(
        &self,
        parallel: &[G3GuideSection<'_>],
        cross: &IsoCurve,
        u: f64,
    ) -> bool {
        parallel.len() == self.parallel.len()
            && parallel
                .iter()
                .zip(&self.parallel)
                .all(|(g, (t, c))| g.parameter == *t && g.curve == c)
            && self.crossing.0 == u
            && &self.crossing.1 == cross
    }
}
fn coefficient_match(a: &IsoCurve, b: &IsoCurve) -> bool {
    a.axis() == b.axis()
        && a.weights()
            .iter()
            .zip(b.weights())
            .all(|(x, y)| (x - y).abs() <= 1e-12)
        && a.poles()
            .iter()
            .zip(b.poles())
            .all(|(x, y)| crate::distance(*x, *y) <= 1e-8)
}
fn bending(s: &Surface) -> Result<f64, Error> {
    let mut sum = 0.;
    for i in 0..16 {
        for j in 0..16 {
            let p = s.jet_ordered((f64::from(i) + 0.5) / 16., (f64::from(j) + 0.5) / 16., 2)?;
            for (a, b, f) in [(2, 0, 1.), (1, 1, 2.), (0, 2, 1.)] {
                sum += f * p[a][b].iter().map(|x| x * x).sum::<f64>() / 256.;
            }
        }
    }
    if !sum.is_finite() {
        return Err(Error::Singular);
    }
    Ok(sum)
}
/// Two original compatible along guides and one complete transverse guide
/// on an independent affine native parameter interval. The transverse
/// guide must be a degree-ten single-span rational curve; its endpoint
/// homogeneous third jets and projective crossings must agree. Only
/// interior U control coefficients and middle V rows 4..6 move in the
/// second correction, preserving both original trimmed G3 seams and the
/// previously constrained U exterior positions and along guide sections.
pub fn guide_trimmed_g3_crossed(
    left: TrimG3Side<'_>,
    right: TrimG3Side<'_>,
    parallel: &[G3GuideSection<'_>],
    cross: &IsoCurve,
    u0: f64,
    normal: Point,
) -> Result<CrossGuidedG3, CrossGuideError> {
    if parallel.len() != 2
        || !(0.2..=0.8).contains(&u0)
        || cross.axis().degree() != 10
        || cross.axis().pole_count() != 11
    {
        return Err(CrossGuideError::InvalidInput);
    }
    let prior = guide_trimmed_g3_multi(left, right, parallel, normal)?;
    let old = elevate_degree(&prior.surface, Direction::V)?;
    let (u, v) = old.axes();
    if u.domain() != [0., 1.] || v.domain() != [0., 1.] || v.pole_count() != 11 {
        return Err(CrossGuideError::InvalidInput);
    }
    let target = IsoCurve::new(v.clone(), cross.poles().to_vec(), cross.weights().to_vec())?;
    let n = u.pole_count();
    let basis = u.basis_derivatives(u0, 0)?;
    let norm2: f64 = basis[1..n - 1].iter().map(|b| b[0] * b[0]).sum();
    if norm2 <= 1e-12 || !norm2.is_finite() {
        return Err(CrossGuideError::InvalidInput);
    }
    let origin = old.poles()[0];
    let slice: Vec<[f64; 4]> = (0..11)
        .map(|j| {
            std::array::from_fn(|d| {
                basis
                    .iter()
                    .enumerate()
                    .map(|(i, b)| {
                        let k = j * n + i;
                        let w = old.weights()[k];
                        b[0] * w
                            * if d == 3 {
                                1.
                            } else {
                                old.poles()[k][d] - origin[d]
                            }
                    })
                    .sum()
            })
        })
        .collect();
    let gauge = slice[0][3] / target.weights()[0];
    if gauge <= 0. || !gauge.is_finite() {
        return Err(CrossGuideError::IncompatibleGuide);
    }
    let residual: Vec<[f64; 4]> = (0..11)
        .map(|j| {
            std::array::from_fn(|d| {
                gauge
                    * target.weights()[j]
                    * if d == 3 {
                        1.
                    } else {
                        target.poles()[j][d] - origin[d]
                    }
                    - slice[j][d]
            })
        })
        .collect();
    if residual
        .iter()
        .enumerate()
        .any(|(j, r)| !(4..=6).contains(&j) && r.iter().any(|x| x.abs() > 1e-10))
    {
        return Err(CrossGuideError::IncompatibleGuide);
    }
    for g in parallel {
        let vb = v.basis_derivatives(g.parameter, 0)?;
        let crossings: [f64; 4] =
            std::array::from_fn(|d| (4..=6).map(|j| vb[j][0] * residual[j][d]).sum());
        if crossings.iter().any(|q| !q.is_finite() || q.abs() > 1e-10) {
            return Err(CrossGuideError::IncompatibleGuide);
        }
    }
    let mut points = old.poles().to_vec();
    let mut weights = old.weights().to_vec();
    for (j, r) in residual.iter().enumerate().take(7).skip(4) {
        for (i, b) in basis.iter().enumerate().take(n - 1).skip(1) {
            let k = j * n + i;
            let alpha = b[0] / norm2;
            let w = weights[k];
            let nw = w + alpha * r[3];
            if !nw.is_finite() || nw <= 0. {
                return Err(CrossGuideError::IncompatibleGuide);
            }
            points[k] = std::array::from_fn(|d| {
                origin[d] + (w * (points[k][d] - origin[d]) + alpha * r[d]) / nw
            });
            weights[k] = nw;
        }
    }
    let surface = Surface::new(u.clone(), v.clone(), points, weights)?;
    let cert = crate::differential::certify_multiguide_transition_normal(&surface, normal)?;
    let achieved = surface.iso_curve(Direction::V, u0)?;
    if !coefficient_match(&achieved, &target) {
        return Err(CrossGuideError::IncompatibleGuide);
    }
    for g in parallel {
        if !coefficient_match(&surface.iso_curve(Direction::U, g.parameter)?, g.curve) {
            return Err(CrossGuideError::IncompatibleGuide);
        }
    }
    let (max_original_residuals, original_stations) =
        audit_original_trim_seams(&surface, left, right)?;
    let mut max_boundary_jet_gap = prior.max_boundary_jet_gap;
    let mut max_guide_position_gap_mm = 0f64;
    let mut max_guide_derivative_gap = 0f64;
    for span in u.knots().windows(2).filter(|w| w[0] < w[1]) {
        for k in 0..=32 {
            let t = if k == 32 {
                span[1]
            } else {
                span[0] + (span[1] - span[0]) * f64::from(k) / 32.
            };
            for edge in [0., 1.] {
                let a = old.jet_ordered(t, edge, 3)?;
                let b = surface.jet_ordered(t, edge, 3)?;
                for i in 0..=3 {
                    for j in 0..=3 - i {
                        max_boundary_jet_gap =
                            max_boundary_jet_gap.max(crate::distance(a[i][j], b[i][j]));
                    }
                }
            }
            for g in parallel {
                let a = g.curve.jet(t)?;
                let b = surface.jet_ordered(t, g.parameter, 3)?;
                max_guide_position_gap_mm =
                    max_guide_position_gap_mm.max(crate::distance(a[0], b[0][0]));
                for d in 1..=3 {
                    max_guide_derivative_gap =
                        max_guide_derivative_gap.max(crate::distance(a[d], b[d][0]));
                }
            }
        }
    }
    let [lo, hi] = cross.axis().domain();
    for k in 0..=64 {
        let t = f64::from(k) / 64.;
        let a = cross.jet(if k == 64 { hi } else { lo + (hi - lo) * t })?;
        let b = surface.jet_ordered(u0, t, 3)?;
        max_guide_position_gap_mm = max_guide_position_gap_mm.max(crate::distance(a[0], b[0][0]));
        for d in 1..=3 {
            max_guide_derivative_gap = max_guide_derivative_gap.max(crate::distance(
                a[d].map(|x| x * (hi - lo).powi(d as i32)),
                b[0][d],
            ));
        }
        for e in [0., 1.] {
            max_boundary_jet_gap = max_boundary_jet_gap.max(crate::distance(
                old.jet_ordered(e, t, 0)?[0][0],
                surface.jet_ordered(e, t, 0)?[0][0],
            ));
        }
    }
    if max_boundary_jet_gap > 1e-7
        || max_guide_position_gap_mm > 1e-8
        || max_guide_derivative_gap > 1e-7
    {
        return Err(CrossGuideError::IncompatibleGuide);
    }
    Ok(CrossGuidedG3 {
        sampled_bending_proxy: [bending(&old)?, bending(&surface)?],
        surface,
        normal_lower_bound: cert.lower_bound,
        normal_pair_count: cert.pairs,
        max_original_residuals,
        max_boundary_jet_gap,
        max_guide_position_gap_mm,
        max_guide_derivative_gap,
        original_stations,
        sources: [left.face.clone(), right.face.clone()],
        parallel: parallel
            .iter()
            .map(|g| (g.parameter, g.curve.clone()))
            .collect(),
        crossing: (u0, cross.clone()),
    })
}

/// Deterministic bounded fairness in the exact crossed-guide nullspace.
pub mod fair;
