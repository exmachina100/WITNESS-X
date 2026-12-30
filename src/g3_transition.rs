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
    // Exact original support-equivalent pullback, never the auxiliary
    // extrapolation fallback. Multi-cell strips require transverse-independent
    // native knot crossings and the original strip's algebraic join checks.
    let mut strip =
        crate::boundary::trim_edge_strip(side.face, side.ring, side.arc, side.span, side.inward)
            .map_err(|_| Error::ConstraintViolation)?;
    let (u, v) = strip.axes();
    if v.pole_count() != v.degree() + 1 || u.degree() > 6 {
        return Err(Error::InvalidInput);
    }
    // Existing strip assembly proves at most C2 through exact inverse
    // insertion. Require C3 at every interior break using the same bounded
    // homogeneous reconstruction; reject real C2/C1 jumps, never smooth.
    let mut removals = Vec::new();
    for t in interior_breaks(u) {
        let multiplicity = u.knots().iter().filter(|&&x| x == t).count();
        let allowed = u
            .degree()
            .checked_sub(3)
            .ok_or(Error::ConstraintViolation)?;
        if allowed == 0 {
            return Err(Error::ConstraintViolation);
        }
        for _ in allowed..multiplicity {
            removals.push((crate::refine::Direction::U, t));
        }
    }
    if !removals.is_empty() {
        strip = crate::refine::remove_knots(&strip, &removals)?;
    }
    let (u, v) = strip.axes();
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
    let [lo, hi] = u.domain();
    let normalized = |t: f64| {
        if side.reverse {
            (hi - t) / (hi - lo)
        } else {
            (t - lo) / (hi - lo)
        }
    };
    let knots: Vec<_> = if side.reverse {
        u.knots().iter().rev().copied().map(normalized).collect()
    } else {
        u.knots().iter().copied().map(normalized).collect()
    };
    Surface::new(
        Axis::new(u.degree(), knots)?,
        unit_axis(v.degree())?,
        poles,
        weights,
    )
}

fn interior_breaks(axis: &Axis) -> Vec<f64> {
    let [lo, hi] = axis.domain();
    let mut breaks: Vec<_> = axis
        .knots()
        .iter()
        .copied()
        .filter(|&t| lo < t && t < hi)
        .collect();
    breaks.dedup();
    breaks
}

// Both strips are already recharted to the exact normalized correspondence.
// Take the literal union of breaks, not a tolerance-based snapping of
// independent native knot layouts, then insert each missing multiplicity.
fn common_trim_basis(mut a: Surface, mut b: Surface) -> Result<(Surface, Surface), Error> {
    use crate::refine::{elevate_degree, insert_knot, Direction};
    while a.axes().0.degree() < b.axes().0.degree() {
        a = elevate_degree(&a, Direction::U)?;
    }
    while b.axes().0.degree() < a.axes().0.degree() {
        b = elevate_degree(&b, Direction::U)?;
    }
    let mut breaks = interior_breaks(a.axes().0);
    breaks.extend(interior_breaks(b.axes().0));
    breaks.sort_by(f64::total_cmp);
    breaks.dedup();
    // Near but unequal crossings cannot safely become vanishing cells.
    if breaks.windows(2).any(|w| w[1] - w[0] <= 1e-8) {
        return Err(Error::ConstraintViolation);
    }
    for t in breaks {
        if t <= 1e-8 || t >= 1. - 1e-8 {
            return Err(Error::ConstraintViolation);
        }
        let ma = a.axes().0.knots().iter().filter(|&&x| x == t).count();
        let mb = b.axes().0.knots().iter().filter(|&&x| x == t).count();
        for _ in ma..mb {
            a = insert_knot(&a, Direction::U, t)?;
        }
        for _ in mb..ma {
            b = insert_knot(&b, Direction::U, t)?;
        }
    }
    if a.axes().0 != b.axes().0 {
        return Err(Error::ConstraintViolation);
    }
    Ok((a, b))
}

/// G3 construction over actual selected rational trim arcs. Bounded
/// native multi-cell pullback with transverse-independent breaks;
/// both composed along bases elevated/refined to their exact common
/// knot basis, independent native UV scales and reversal.
/// A strip's transverse orientation must enter the retained face.
/// Returns local projected normal certificate; not global embedding.
pub fn bridge_trimmed_g3(
    left: TrimG3Side<'_>,
    right: TrimG3Side<'_>,
    normal_direction: Point,
) -> Result<TrimmedG3Transition, Error> {
    let (a, b) = common_trim_basis(selected_strip(left, true)?, selected_strip(right, false)?)?;
    let bridge = bridge_rational_g3(&a, &b, [1., 1.], normal_direction)?;
    let (maxima, stations) = audit_original_trim_seams(&bridge.surface, left, right)?;
    Ok(TrimmedG3Transition {
        bridge,
        max_original_residuals: maxima,
        original_stations: stations,
        originals: [left.face.clone(), right.face.clone()],
    })
}

fn audit_original_trim_seams(
    surface: &Surface,
    left: TrimG3Side<'_>,
    right: TrimG3Side<'_>,
) -> Result<([f64; 4], usize), Error> {
    let mut maxima = [0.0_f64; 4];
    let mut stations = 0;
    let mut fractions: Vec<_> = (0..=128).map(|i| i as f64 / 128.).collect();
    let axis = surface.axes().0;
    if !interior_breaks(axis).is_empty() {
        for span in axis.knots().windows(2).filter(|w| w[0] < w[1]) {
            for t in [0., 0.00001, 0.25, 0.5, 0.75, 0.99999, 1.] {
                fractions.push(if t == 1. {
                    span[1]
                } else {
                    span[0] + t * (span[1] - span[0])
                });
            }
        }
        fractions.sort_by(f64::total_cmp);
        fractions.dedup();
    }
    for (side, q, sign) in [(left, 0., -1.), (right, 1., 1.)] {
        let curve = &side.face.loops()[side.ring][side.arc];
        for &f in &fractions {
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
            let out = surface.jet_ordered(f, q, 3)?;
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
    Ok((maxima, stations))
}

/// Exact interior guide-section constraint on the bounded trimmed G3 bridge.
/// Original trim boundaries and guide remain immutable.
#[derive(Clone, Debug, PartialEq)]
pub struct GuidedTrimmedG3Transition {
    pub surface: Surface,
    pub guide_parameter: f64,
    pub max_original_residuals: [f64; 4],
    pub original_stations: usize,
    pub max_guide_position_gap_mm: f64,
    pub max_guide_derivative_gap: f64,
    pub guide_stations: usize,
    pub max_boundary_jet_gap: f64,
    pub max_sampled_movement_mm: f64,
    pub normal_lower_bound: f64,
    pub normal_pair_count: usize,
    sources: [crate::trim::FreeTrimRegion; 2],
    guide: crate::nurbs::IsoCurve,
}

impl GuidedTrimmedG3Transition {
    pub fn matches_faces(
        &self,
        left: &crate::trim::FreeTrimRegion,
        right: &crate::trim::FreeTrimRegion,
    ) -> bool {
        &self.sources[0] == left && &self.sources[1] == right
    }

    pub fn matches_guide(&self, guide: &crate::nurbs::IsoCurve) -> bool {
        &self.guide == guide
    }
}

/// The guide is a complete rational curve in the exact common native U basis
/// and parameter correspondence of the unconstrained trimmed G3 bridge.
/// It is enforced at a selected interior transverse parameter, not fit to
/// samples. Degree elevation followed by altering only row 4 of degree 8
/// multiplies the homogeneous correction by 70*v^4*(1-v)^4: all boundary
/// homogeneous derivatives through third order remain invariant. Negative
/// reconstructed weights, unmatched basis and failed normal or seam guards
/// refuse. There is no global aesthetic fairness or embedding claim.
pub fn guide_trimmed_g3(
    left: TrimG3Side<'_>,
    right: TrimG3Side<'_>,
    guide: &crate::nurbs::IsoCurve,
    guide_parameter: f64,
    normal_direction: Point,
) -> Result<GuidedTrimmedG3Transition, Error> {
    use crate::refine::{elevate_degree, Direction};
    if !(0.2..=0.8).contains(&guide_parameter) {
        return Err(Error::InvalidInput);
    }
    let base = bridge_trimmed_g3(left, right, normal_direction)?;
    if guide.axis() != base.bridge.surface.axes().0 {
        return Err(Error::InvalidInput);
    }
    let elevated = elevate_degree(&base.bridge.surface, Direction::V)?;
    let (u, v) = elevated.axes();
    if v.degree() != 8 || v.pole_count() != 9 {
        return Err(Error::ConstraintViolation);
    }
    let n = u.pole_count();
    let basis = v.basis_derivatives(guide_parameter, 0)?;
    let factor = basis[4][0];
    if !factor.is_finite() || factor <= 0. {
        return Err(Error::ConstraintViolation);
    }
    let slice_weights: Vec<f64> = (0..n)
        .map(|i| {
            basis
                .iter()
                .enumerate()
                .map(|(j, b)| b[0] * elevated.weights()[j * n + i])
                .sum()
        })
        .collect();
    // IsoCurve weights are max-normalized. Fix its projective gauge
    // to the largest denominator coefficient of the original section.
    let gauge = slice_weights.iter().copied().fold(0., f64::max);
    let mut poles = elevated.poles().to_vec();
    let mut weights = elevated.weights().to_vec();
    for (i, &slice_w) in slice_weights.iter().enumerate() {
        let k = 4 * n + i;
        let old = poles[k];
        let target_w = gauge * guide.weights()[i];
        let new_w = weights[k] + (target_w - slice_w) / factor;
        if !new_w.is_finite() || new_w <= 0. {
            return Err(Error::ConstraintViolation);
        }
        // Work in a translated homogeneous gauge about the original
        // central pole to avoid cancellation under rigid translation.
        let mut slice_offset = [0.; 3];
        for (j, b) in basis.iter().enumerate() {
            let index = j * n + i;
            for (xyz, x) in slice_offset.iter_mut().enumerate() {
                *x += b[0] * weights[index] * (poles[index][xyz] - old[xyz]);
            }
        }
        poles[k] = std::array::from_fn(|xyz| {
            old[xyz]
                + (target_w * (guide.poles()[i][xyz] - old[xyz]) - slice_offset[xyz])
                    / (factor * new_w)
        });
        weights[k] = new_w;
    }
    let surface = Surface::new(u.clone(), v.clone(), poles, weights)?;
    let cert = crate::differential::certify_guided_transition_normal(&surface, normal_direction)?;
    // A full iso-curve coefficient comparison independently verifies the
    // derived guide equation, including its rational denominator.
    let realized = surface.iso_curve(Direction::U, guide_parameter)?;
    if realized.axis() != guide.axis()
        || realized
            .weights()
            .iter()
            .zip(guide.weights())
            .any(|(x, y)| (x - y).abs() > 1e-12)
        || realized
            .poles()
            .iter()
            .zip(guide.poles())
            .any(|(x, y)| crate::distance(*x, *y) > 1e-8)
    {
        return Err(Error::ConstraintViolation);
    }
    let (max_original_residuals, original_stations) =
        audit_original_trim_seams(&surface, left, right)?;
    let mut max_guide_position_gap_mm = 0.0_f64;
    let mut max_guide_derivative_gap = 0.0_f64;
    let mut max_boundary_jet_gap = 0.0_f64;
    let mut max_sampled_movement_mm = 0.0_f64;
    let mut guide_stations = 0;
    for span in surface.axes().0.knots().windows(2).filter(|w| w[0] < w[1]) {
        for k in 0..=32 {
            let t = if k == 32 {
                span[1]
            } else {
                span[0] + (span[1] - span[0]) * k as f64 / 32.
            };
            let reference = guide.jet(t)?;
            let actual = surface.jet_ordered(t, guide_parameter, 3)?;
            max_guide_position_gap_mm =
                max_guide_position_gap_mm.max(crate::distance(reference[0], actual[0][0]));
            for d in 1..=3 {
                max_guide_derivative_gap =
                    max_guide_derivative_gap.max(crate::distance(reference[d], actual[d][0]));
            }
            for edge in [0., 1.] {
                let a = base.bridge.surface.jet_ordered(t, edge, 3)?;
                let b = surface.jet_ordered(t, edge, 3)?;
                for (x, row) in a.iter().enumerate() {
                    for (y, p) in row.iter().enumerate().take(4 - x) {
                        max_boundary_jet_gap =
                            max_boundary_jet_gap.max(crate::distance(*p, b[x][y]));
                    }
                }
            }
            for j in 0..=16 {
                let q = j as f64 / 16.;
                let a = base.bridge.surface.jet_ordered(t, q, 0)?[0][0];
                let b = surface.jet_ordered(t, q, 0)?[0][0];
                max_sampled_movement_mm = max_sampled_movement_mm.max(crate::distance(a, b));
            }
            guide_stations += 1;
        }
    }
    if max_guide_position_gap_mm > 1e-8
        || max_guide_derivative_gap > 1e-7
        || max_boundary_jet_gap > 1e-7
    {
        return Err(Error::ConstraintViolation);
    }
    Ok(GuidedTrimmedG3Transition {
        surface,
        guide_parameter,
        max_original_residuals,
        original_stations,
        max_guide_position_gap_mm,
        max_guide_derivative_gap,
        guide_stations,
        max_boundary_jet_gap,
        max_sampled_movement_mm,
        normal_lower_bound: cert.lower_bound,
        normal_pair_count: cert.pairs,
        sources: [left.face.clone(), right.face.clone()],
        guide: guide.clone(),
    })
}

/// One complete rational guide curve at a normalized transverse station.
#[derive(Clone, Copy, Debug)]
pub struct G3GuideSection<'a> {
    pub curve: &'a crate::nurbs::IsoCurve,
    pub parameter: f64,
}

/// Independent actual section replay of one constrained guide curve.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct G3GuideSectionReport {
    pub parameter: f64,
    pub max_position_gap_mm: f64,
    pub max_derivative_gap: f64,
    pub stations: usize,
}

#[derive(Clone, Debug, PartialEq)]
pub struct MultiGuidedTrimmedG3Transition {
    pub surface: Surface,
    pub guide_reports: Vec<G3GuideSectionReport>,
    pub max_original_residuals: [f64; 4],
    pub original_stations: usize,
    pub max_boundary_jet_gap: f64,
    pub max_sampled_movement_mm: f64,
    pub interpolation_condition: f64,
    pub normal_lower_bound: f64,
    pub normal_pair_count: usize,
    sources: [crate::trim::FreeTrimRegion; 2],
    guides: Vec<(f64, crate::nurbs::IsoCurve)>,
}

impl MultiGuidedTrimmedG3Transition {
    pub fn matches_faces(
        &self,
        left: &crate::trim::FreeTrimRegion,
        right: &crate::trim::FreeTrimRegion,
    ) -> bool {
        &self.sources[0] == left && &self.sources[1] == right
    }

    pub fn matches_guides(&self, guides: &[G3GuideSection<'_>]) -> bool {
        guides.len() == self.guides.len()
            && guides
                .iter()
                .zip(&self.guides)
                .all(|(a, (t, c))| a.parameter == *t && a.curve == c)
    }
}

// Bounded pivoted inversion of the guide collocation matrix. The
// infinity-norm condition estimate and independent product residual
// prevent ill-conditioned stations from being silently regularized.
fn invert_guide_collocation(
    matrix: &[[f64; 3]; 3],
    count: usize,
) -> Result<([[f64; 3]; 3], f64), Error> {
    let mut augmented = [[0.; 6]; 3];
    for i in 0..count {
        augmented[i][..count].copy_from_slice(&matrix[i][..count]);
        augmented[i][count + i] = 1.;
    }
    for k in 0..count {
        let pivot = (k..count)
            .max_by(|&i, &j| augmented[i][k].abs().total_cmp(&augmented[j][k].abs()))
            .ok_or(Error::Singular)?;
        augmented.swap(k, pivot);
        let value = augmented[k][k];
        if !value.is_finite() || value.abs() < 1e-12 {
            return Err(Error::Singular);
        }
        for x in &mut augmented[k][..2 * count] {
            *x /= value;
        }
        let pivot_row = augmented[k];
        for (i, row) in augmented.iter_mut().enumerate().take(count) {
            if i != k {
                let factor = row[k];
                for j in 0..2 * count {
                    row[j] -= factor * pivot_row[j];
                }
            }
        }
    }
    let mut inverse = [[0.; 3]; 3];
    for i in 0..count {
        inverse[i][..count].copy_from_slice(&augmented[i][count..2 * count]);
    }
    let norm = |a: &[[f64; 3]; 3]| {
        a[..count]
            .iter()
            .map(|r| r[..count].iter().map(|x| x.abs()).sum::<f64>())
            .fold(0., f64::max)
    };
    let condition = norm(matrix) * norm(&inverse);
    if !condition.is_finite() || condition > 1e4 {
        return Err(Error::ConstraintViolation);
    }
    for (i, row) in matrix.iter().enumerate().take(count) {
        for (j, _) in inverse[0].iter().enumerate().take(count) {
            let value: f64 = row[..count]
                .iter()
                .enumerate()
                .map(|(k, x)| x * inverse[k][j])
                .sum();
            let identity = if i == j { 1. } else { 0. };
            if !value.is_finite() || (value - identity).abs() > 1e-12 {
                return Err(Error::ConstraintViolation);
            }
        }
    }
    Ok((inverse, condition))
}

/// Constrain two or three complete, independently stationed rational
/// interior guide curves on the original trimmed G3 bridge. All guides
/// must use the exact common normalized along basis and stations must
/// be increasing in [0.2,0.8], separated by at least 0.05. For m guides
/// elevate the septic transverse basis to degree 7+m and modify only
/// rows 4..3+m. Each such Bernstein function is divisible by
/// v^4(1-v)^4, preserving every homogeneous boundary jet through
/// order three. The collocation solve exactly enforces the entire
/// rational guide curve in each section. Positive denominator,
/// whole local normal certificate, independent guide and original
/// seam replay remain mandatory; no global aesthetic fairness claim.
pub fn guide_trimmed_g3_multi(
    left: TrimG3Side<'_>,
    right: TrimG3Side<'_>,
    guides: &[G3GuideSection<'_>],
    normal_direction: Point,
) -> Result<MultiGuidedTrimmedG3Transition, Error> {
    use crate::refine::{elevate_degree, Direction};
    let count = guides.len();
    if !(2..=3).contains(&count)
        || guides.iter().any(|g| !(0.2..=0.8).contains(&g.parameter))
        || guides
            .windows(2)
            .any(|w| w[1].parameter - w[0].parameter < 0.05)
    {
        return Err(Error::InvalidInput);
    }
    let base = bridge_trimmed_g3(left, right, normal_direction)?;
    if guides
        .iter()
        .any(|g| g.curve.axis() != base.bridge.surface.axes().0)
    {
        return Err(Error::InvalidInput);
    }
    let mut elevated = base.bridge.surface.clone();
    for _ in 0..count {
        elevated = elevate_degree(&elevated, Direction::V)?;
    }
    let (u, v) = elevated.axes();
    if v.degree() != 7 + count || v.pole_count() != 8 + count {
        return Err(Error::ConstraintViolation);
    }
    let n = u.pole_count();
    let basis = guides
        .iter()
        .map(|g| v.basis_derivatives(g.parameter, 0))
        .collect::<Result<Vec<_>, _>>()?;
    let mut matrix = [[0.; 3]; 3];
    for (i, row) in matrix.iter_mut().enumerate().take(count) {
        for (j, x) in row.iter_mut().enumerate().take(count) {
            *x = basis[i][4 + j][0];
        }
    }
    let (inverse, interpolation_condition) = invert_guide_collocation(&matrix, count)?;
    // Each independent normalized rational guide is assigned the same
    // gauge as the maximum original denominator coefficient at its
    // own section. Preserve the denominator profile rather than
    // collapsing all guides to unit or common weights.
    let mut gauges = [0.0_f64; 3];
    for (s, b) in basis.iter().enumerate() {
        for i in 0..n {
            let w: f64 = b
                .iter()
                .enumerate()
                .map(|(j, q)| q[0] * elevated.weights()[j * n + i])
                .sum();
            gauges[s] = gauges[s].max(w);
        }
    }
    let mut poles = elevated.poles().to_vec();
    let mut weights = elevated.weights().to_vec();
    for i in 0..n {
        let origin = elevated.poles()[4 * n + i];
        let mut residual = [[0.; 4]; 3];
        // Homogeneous section residuals are computed in one translated
        // projective gauge per along basis coefficient, never from
        // sampled points or independent Euclidean row corrections.
        for (s, g) in guides.iter().enumerate() {
            let target_w = gauges[s] * g.curve.weights()[i];
            let old: HPoint = std::array::from_fn(|xyz| {
                basis[s]
                    .iter()
                    .enumerate()
                    .map(|(j, q)| {
                        let k = j * n + i;
                        let w = q[0] * elevated.weights()[k];
                        if xyz == 3 {
                            w
                        } else {
                            w * (elevated.poles()[k][xyz] - origin[xyz])
                        }
                    })
                    .sum()
            });
            residual[s] = std::array::from_fn(|xyz| {
                if xyz == 3 {
                    target_w - old[3]
                } else {
                    target_w * (g.curve.poles()[i][xyz] - origin[xyz]) - old[xyz]
                }
            });
        }
        for (r, coefficients) in inverse.iter().enumerate().take(count) {
            let k = (4 + r) * n + i;
            let old_w = elevated.weights()[k];
            let corrected: HPoint = std::array::from_fn(|xyz| {
                let delta: f64 = coefficients[..count]
                    .iter()
                    .enumerate()
                    .map(|(s, x)| x * residual[s][xyz])
                    .sum();
                if xyz == 3 {
                    old_w + delta
                } else {
                    old_w * (elevated.poles()[k][xyz] - origin[xyz]) + delta
                }
            });
            if !corrected.iter().all(|x| x.is_finite()) || corrected[3] <= 0. {
                return Err(Error::ConstraintViolation);
            }
            weights[k] = corrected[3];
            poles[k] = std::array::from_fn(|xyz| origin[xyz] + corrected[xyz] / corrected[3]);
        }
    }
    let surface = Surface::new(u.clone(), v.clone(), poles, weights)?;
    let cert =
        crate::differential::certify_multiguide_transition_normal(&surface, normal_direction)?;
    let mut guide_reports = Vec::with_capacity(count);
    for g in guides {
        let realized = surface.iso_curve(Direction::U, g.parameter)?;
        if realized.axis() != g.curve.axis()
            || realized
                .weights()
                .iter()
                .zip(g.curve.weights())
                .any(|(x, y)| (x - y).abs() > 1e-12)
            || realized
                .poles()
                .iter()
                .zip(g.curve.poles())
                .any(|(x, y)| crate::distance(*x, *y) > 1e-8)
        {
            return Err(Error::ConstraintViolation);
        }
        guide_reports.push(G3GuideSectionReport {
            parameter: g.parameter,
            max_position_gap_mm: 0.,
            max_derivative_gap: 0.,
            stations: 0,
        });
    }
    let (max_original_residuals, original_stations) =
        audit_original_trim_seams(&surface, left, right)?;
    let mut max_boundary_jet_gap = 0.0_f64;
    let mut max_sampled_movement_mm = 0.0_f64;
    for span in surface.axes().0.knots().windows(2).filter(|w| w[0] < w[1]) {
        for k in 0..=32 {
            let t = if k == 32 {
                span[1]
            } else {
                span[0] + (span[1] - span[0]) * k as f64 / 32.
            };
            for (g, report) in guides.iter().zip(&mut guide_reports) {
                let ref_jet = g.curve.jet(t)?;
                let actual = surface.jet_ordered(t, g.parameter, 3)?;
                report.max_position_gap_mm = report
                    .max_position_gap_mm
                    .max(crate::distance(ref_jet[0], actual[0][0]));
                for d in 1..=3 {
                    report.max_derivative_gap = report
                        .max_derivative_gap
                        .max(crate::distance(ref_jet[d], actual[d][0]));
                }
                report.stations += 1;
            }
            for edge in [0., 1.] {
                let a = base.bridge.surface.jet_ordered(t, edge, 3)?;
                let b = surface.jet_ordered(t, edge, 3)?;
                for (x, row) in a.iter().enumerate() {
                    for (y, p) in row.iter().enumerate().take(4 - x) {
                        max_boundary_jet_gap =
                            max_boundary_jet_gap.max(crate::distance(*p, b[x][y]));
                    }
                }
            }
            for g in guides {
                let a = base.bridge.surface.jet_ordered(t, g.parameter, 0)?[0][0];
                let b = surface.jet_ordered(t, g.parameter, 0)?[0][0];
                max_sampled_movement_mm = max_sampled_movement_mm.max(crate::distance(a, b));
            }
            for j in 0..=16 {
                let q = j as f64 / 16.;
                let a = base.bridge.surface.jet_ordered(t, q, 0)?[0][0];
                let b = surface.jet_ordered(t, q, 0)?[0][0];
                max_sampled_movement_mm = max_sampled_movement_mm.max(crate::distance(a, b));
            }
        }
    }
    if max_boundary_jet_gap > 1e-7
        || guide_reports
            .iter()
            .any(|r| r.max_position_gap_mm > 1e-8 || r.max_derivative_gap > 1e-7)
    {
        return Err(Error::ConstraintViolation);
    }
    Ok(MultiGuidedTrimmedG3Transition {
        surface,
        guide_reports,
        max_original_residuals,
        original_stations,
        max_boundary_jet_gap,
        max_sampled_movement_mm,
        interpolation_condition,
        normal_lower_bound: cert.lower_bound,
        normal_pair_count: cert.pairs,
        sources: [left.face.clone(), right.face.clone()],
        guides: guides
            .iter()
            .map(|g| (g.parameter, g.curve.clone()))
            .collect(),
    })
}

/// Bounded exact crossing rational guide net on trimmed G3 bridge.
pub mod crossed;
