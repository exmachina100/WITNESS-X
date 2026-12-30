//! Native fixed-frame rational translational sweep of original curves.
//! Exact product weights and strict geometric monotonicity certificate;
//! not an oriented/Frenet or general self-intersection solver.
use super::{
    slab_partial::{exact_add, exact_mul, exact_sub},
    Positive,
};
use crate::{
    cross, distance, norm,
    nurbs::{Axis, IsoCurve, Surface},
    trim::{FreeTrimRegion, UvCurve},
    Error, Point,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SweepOrientation {
    FixedFrameTranslation,
    /// Explicitly unsupported. No silent approximation by a fixed frame.
    FollowRailTangent,
    RotationMinimizingFrame,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativeRationalSweepSpec {
    pub orientation: SweepOrientation,
    /// Axis normal to the fixed section plane; the rail must be strictly
    /// monotone in this gauge, in the specified sign.
    pub rail_gauge_axis: usize,
    pub rail_gauge_sign: i8,
    /// Signed linear projection in the section plane, components -1/0/+1,
    /// strict monotonicity required throughout the original native section.
    pub section_projection: [i8; 3],
    pub position_tolerance_mm: f64,
    pub first_jet_tolerance_mm_per_native_parameter: f64,
    pub second_jet_tolerance_mm_per_native_parameter_squared: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub enum NativeRationalSweepError {
    InvalidInput,
    UnsupportedOrientation,
    UnsupportedNativeCurve {
        section: bool,
    },
    NonplanarSection,
    UnprovedSectionMonotonicity,
    UnprovedRailMonotonicity,
    StraightRail,
    InexactArithmetic,
    Geometry(Error),
    Residual {
        metric: &'static str,
        value: f64,
        target: f64,
    },
}
impl From<Error> for NativeRationalSweepError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl std::fmt::Display for NativeRationalSweepError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "native fixed-frame rational sweep: {self:?}")
    }
}
impl std::error::Error for NativeRationalSweepError {}
type R<T> = Result<T, NativeRationalSweepError>;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SweepMonotonicCertificate {
    /// Positive whole-domain derivative numerator Bernstein coefficient count.
    /// For subdivided rail proofs this counts all certified leaf coefficients.
    pub derivative_coefficients: usize,
    pub projected_derivative_lower_mm_per_native_parameter: f64,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativeRationalSweepCertificate {
    pub section: SweepMonotonicCertificate,
    pub rail: SweepMonotonicCertificate,
    /// Lower bound for ||dS/du × dS/dv|| on the whole native support.
    pub jacobian_area_lower_mm2_per_native_uv: f64,
    pub exact_product_weights: usize,
    pub native_section_domain: [f64; 2],
    pub native_rail_domain: [f64; 2],
    pub rail_is_nonlinear: bool,
    pub injective_fixed_frame: bool,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativeRationalSweepEvidence {
    pub stations: usize,
    pub boundary_stations: usize,
    pub max_position_gap_mm: f64,
    pub max_first_jet_gap_mm_per_native_parameter: f64,
    pub max_second_jet_gap_mm_per_native_parameter_squared: f64,
    pub max_mixed_jet_mm_per_native_uv: f64,
    pub max_boundary_position_gap_mm: f64,
    pub minimum_observed_jacobian_area_mm2_per_native_uv: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NativeRationalSweepBoundaries {
    /// Actual untranslated original section and terminal displaced section.
    pub start_section: IsoCurve,
    pub end_section: IsoCurve,
    /// Actual rail translated so that its start is each section endpoint.
    pub rail_at_section_start: IsoCurve,
    pub rail_at_section_end: IsoCurve,
    pub rail_offsets_mm: [Point; 2],
    /// Native full rectangular ring order: start-section, rail-at-end,
    /// end-section, rail-at-start. Last two ring traversals are reversed.
    pub ring_forward: [bool; 4],
}
#[derive(Clone, Debug, PartialEq)]
pub struct NativeRationalSweep {
    pub source_section: IsoCurve,
    pub source_rail: IsoCurve,
    pub region: FreeTrimRegion,
    pub boundaries: NativeRationalSweepBoundaries,
    pub certificate: NativeRationalSweepCertificate,
    pub evidence: NativeRationalSweepEvidence,
}

fn admitted(c: &IsoCurve, min: usize) -> bool {
    let a = c.axis();
    (min..=6).contains(&a.degree()) && a.pole_count() == a.degree() + 1 && c.weights().contains(&1.)
}
fn point_sub(a: Point, b: Point) -> R<Point> {
    let mut p = [0.; 3];
    for (k, v) in p.iter_mut().enumerate() {
        *v = exact_sub(a[k], b[k]).ok_or(NativeRationalSweepError::InexactArithmetic)?;
    }
    Ok(p)
}
fn point_add(a: Point, b: Point) -> R<Point> {
    let mut p = [0.; 3];
    for (k, v) in p.iter_mut().enumerate() {
        *v = exact_add(a[k], b[k]).ok_or(NativeRationalSweepError::InexactArithmetic)?;
    }
    Ok(p)
}
fn projection(p: Point, origin: Point, dir: [i8; 3]) -> R<f64> {
    let mut x = 0.;
    for (k, d) in dir.into_iter().enumerate() {
        if d != 0 {
            let q =
                exact_sub(p[k], origin[k]).ok_or(NativeRationalSweepError::InexactArithmetic)?;
            x = exact_add(x, f64::from(d) * q)
                .ok_or(NativeRationalSweepError::InexactArithmetic)?;
        }
    }
    Ok(x)
}
fn choose(n: usize, k: usize) -> f64 {
    if k > n {
        return 0.;
    }
    (0..k).fold(1_u32, |a, j| a * (n - j) as u32 / (j + 1) as u32) as f64
}
/// Strict rational Bézier projection. Pairwise Bernstein differentiation:
/// numerator P'W-PW' = sum_{i>j} (i-j) wi wj (pi-pj)
///   C(n,i)C(n,j) t^(i+j-1)(1-t)^(2n-i-j-1).
/// With increasing projected controls all coefficients positive, and
/// every degree-(2n-2) basis coefficient has a contributing pair.
/// W<=1 under native normalized positive weights, so the numerator
/// lower bound divided by the actual native span is a derivative bound.
fn monotone(c: &IsoCurve, dir: [i8; 3], section: bool) -> R<SweepMonotonicCertificate> {
    use NativeRationalSweepError::*;
    let refusal = if section {
        UnprovedSectionMonotonicity
    } else {
        UnprovedRailMonotonicity
    };
    let n = c.axis().degree();
    let values = c
        .poles()
        .iter()
        .map(|&p| projection(p, c.poles()[0], dir))
        .collect::<R<Vec<_>>>()?;
    if values.windows(2).any(|p| p[0] >= p[1]) {
        // Section admission stays unchanged. A rail with a nonmonotone
        // control polygon can nonetheless have a strictly positive actual
        // rational projection derivative. Prove that over its entire span.
        if section {
            return Err(refusal);
        }
        return signed_rail_monotone(c, &values, refusal);
    }
    let mut coeff = vec![Positive::exact(0.); 2 * n - 1];
    for i in 1..=n {
        for j in 0..i {
            let delta = exact_sub(values[i], values[j]).ok_or(InexactArithmetic)?;
            if delta <= 0. {
                return Err(refusal);
            }
            let k = i + j - 1;
            let term = Positive::exact(delta)
                .mul(Positive::exact(c.weights()[i]))
                .mul(Positive::exact(c.weights()[j]))
                .mul(Positive::exact((i - j) as f64))
                .mul(Positive::exact(choose(n, i)))
                .mul(Positive::exact(choose(n, j)))
                .div_exact(choose(2 * n - 2, k));
            coeff[k] = coeff[k].add(term);
        }
    }
    let [lo, hi] = c.axis().domain();
    let span = exact_sub(hi, lo).ok_or(InexactArithmetic)?;
    if span <= 0. {
        return Err(InexactArithmetic);
    }
    if coeff
        .iter()
        .any(|x| !x.lo.is_finite() || !x.hi.is_finite() || x.lo <= 0.)
    {
        return Err(refusal);
    }
    let lower = coeff
        .iter()
        .map(|x| x.div_exact(span).lo)
        .fold(f64::INFINITY, f64::min);
    if !lower.is_finite() || lower <= 0. {
        return Err(refusal);
    }
    Ok(SweepMonotonicCertificate {
        derivative_coefficients: coeff.len(),
        projected_derivative_lower_mm_per_native_parameter: lower,
    })
}
/// Signed outward enclosure for the rational derivative numerator. The
/// magnitude of every pair coefficient is bounded with Positive; signed
/// cancellation and de Casteljau combinations use both directed bounds.
#[derive(Clone, Copy)]
struct SignedBernstein {
    lo: f64,
    hi: f64,
}
impl SignedBernstein {
    fn exact(x: f64) -> Self {
        Self { lo: x, hi: x }
    }
    fn from_magnitude(x: Positive, positive: bool) -> Self {
        if positive {
            Self { lo: x.lo, hi: x.hi }
        } else {
            Self {
                lo: -x.hi,
                hi: -x.lo,
            }
        }
    }
    fn valid(self) -> bool {
        self.lo.is_finite() && self.hi.is_finite() && self.lo <= self.hi
    }
    fn add(self, other: Self) -> Self {
        Self {
            lo: (self.lo + other.lo).next_down(),
            hi: (self.hi + other.hi).next_up(),
        }
    }
    fn midpoint(self, other: Self) -> Self {
        let sum = self.add(other);
        Self {
            lo: (sum.lo * 0.5).next_down(),
            hi: (sum.hi * 0.5).next_up(),
        }
    }
}

/// Certify the *original* derivative numerator polynomial over all
/// normalized subintervals, not derivatives reparametrized to each child.
/// The Bernstein convex hull is a whole-domain lower bound on every
/// admitted leaf. All uncertain or nonpositive leaves fail closed.
fn subdivided_positive_lower(
    coefficients: Vec<SignedBernstein>,
    refusal: NativeRationalSweepError,
) -> R<(f64, usize)> {
    const MAX_DEPTH: usize = 16;
    const MAX_NODES: usize = 4096;
    let mut nodes = 0;
    let mut lower = f64::INFINITY;
    let mut count = 0;
    let mut pending = vec![(coefficients, 0usize)];
    while let Some((mut c, depth)) = pending.pop() {
        nodes += 1;
        if nodes > MAX_NODES || c.iter().any(|x| !x.valid()) {
            return Err(refusal);
        }
        if c.iter().all(|x| x.lo > 0.) {
            lower = lower.min(c.iter().map(|x| x.lo).fold(f64::INFINITY, f64::min));
            count += c.len();
            continue;
        }
        // Endpoints are exact Bernstein interpolation stations. If either
        // lower interval is not positive, no strict proof can be made.
        if depth == MAX_DEPTH || c[0].lo <= 0. || c[c.len() - 1].lo <= 0. {
            return Err(refusal);
        }
        let mut left = vec![c[0]];
        let mut right = vec![c[c.len() - 1]];
        while c.len() > 1 {
            c = c.windows(2).map(|w| w[0].midpoint(w[1])).collect();
            left.push(c[0]);
            right.push(c[c.len() - 1]);
        }
        right.reverse();
        pending.push((right, depth + 1));
        pending.push((left, depth + 1));
    }
    if !lower.is_finite() || lower <= 0. || count == 0 {
        return Err(refusal);
    }
    Ok((lower, count))
}

fn signed_rail_monotone(
    c: &IsoCurve,
    values: &[f64],
    refusal: NativeRationalSweepError,
) -> R<SweepMonotonicCertificate> {
    use NativeRationalSweepError::InexactArithmetic;
    let n = c.axis().degree();
    let mut coeff = vec![SignedBernstein::exact(0.); 2 * n - 1];
    for i in 1..=n {
        for j in 0..i {
            let delta = exact_sub(values[i], values[j]).ok_or(InexactArithmetic)?;
            if delta == 0. {
                continue;
            }
            let k = i + j - 1;
            let magnitude = Positive::exact(delta.abs())
                .mul(Positive::exact(c.weights()[i]))
                .mul(Positive::exact(c.weights()[j]))
                .mul(Positive::exact((i - j) as f64))
                .mul(Positive::exact(choose(n, i)))
                .mul(Positive::exact(choose(n, j)))
                .div_exact(choose(2 * n - 2, k));
            if !magnitude.lo.is_finite() || !magnitude.hi.is_finite() {
                return Err(refusal);
            }
            coeff[k] = coeff[k].add(SignedBernstein::from_magnitude(magnitude, delta > 0.));
        }
    }
    let (lower, derivative_coefficients) = subdivided_positive_lower(coeff, refusal.clone())?;
    let [lo, hi] = c.axis().domain();
    let span = exact_sub(hi, lo).ok_or(InexactArithmetic)?;
    if span <= 0. {
        return Err(InexactArithmetic);
    }
    let lower = Positive::exact(lower).div_exact(span).lo;
    if !lower.is_finite() || lower <= 0. {
        return Err(refusal);
    }
    Ok(SweepMonotonicCertificate {
        derivative_coefficients,
        projected_derivative_lower_mm_per_native_parameter: lower,
    })
}

fn nonstraight(c: &IsoCurve) -> R<bool> {
    let delta = c
        .poles()
        .iter()
        .map(|&p| point_sub(p, c.poles()[0]))
        .collect::<R<Vec<_>>>()?;
    let mut unresolved = false;
    for i in 1..delta.len() {
        for j in 1..i {
            for (a, b) in [(0, 1), (0, 2), (1, 2)] {
                let det = exact_mul(delta[i][a], delta[j][b]).and_then(|u| {
                    exact_mul(delta[i][b], delta[j][a]).and_then(|v| exact_sub(u, v))
                });
                match det {
                    Some(d) if d != 0. => return Ok(true),
                    Some(_) => {}
                    None => unresolved = true,
                }
            }
        }
    }
    if unresolved {
        Err(NativeRationalSweepError::InexactArithmetic)
    } else {
        Ok(false)
    }
}
fn line(a: [f64; 2], b: [f64; 2]) -> R<UvCurve> {
    Ok(UvCurve::new(
        Axis::new(1, vec![0., 0., 1., 1.])?,
        vec![a, b],
        vec![1.; 2],
    )?)
}
fn gate(metric: &'static str, value: f64, target: f64) -> R<()> {
    if !value.is_finite() || value > target {
        return Err(NativeRationalSweepError::Residual {
            metric,
            value,
            target,
        });
    }
    Ok(())
}
fn parameter([lo, hi]: [f64; 2], i: usize, n: usize, offset: f64) -> f64 {
    if i == 0 {
        lo
    } else if i == n {
        hi
    } else {
        lo + (hi - lo) * (i as f64 - offset) / n as f64
    }
}
fn translated_curve(c: &IsoCurve, offset: Point) -> R<IsoCurve> {
    let poles = c
        .poles()
        .iter()
        .map(|&p| point_add(p, offset))
        .collect::<R<Vec<_>>>()?;
    Ok(IsoCurve::new(
        c.axis().clone(),
        poles,
        c.weights().to_vec(),
    )?)
}

/// Native exact fixed-frame translational sweep:
/// S(u,v)=C(u)+R(v)-R(v0). For actual positive weights c_i,r_j, use
/// product c_i*r_j and position C_i+R_j-R_0. All arithmetic checked exact.
/// Preserves both original native single-cell knot domains and weights
/// mathematically, source section plane orientation never transported,
/// flipped or scaled. The strict rail gauge uniquely recovers v because
/// the original section is in a plane of constant gauge coordinate.
/// The strict section projection then uniquely determines u. Since
/// dC/du lies in that plane, cross-product magnitude ≥ |C'|·|R'_gauge|;
/// projection direction length≤2 gives conservative area bound mC*mR/2.
/// Refuses uncertified projection folds, closed/nonmonotone sections,
/// straight rail, unsupported transport, multispan and inexact arithmetic.
/// It returns an actual open trimmed surface, not closed-solid sweep.
pub fn sweep_native_rational_section(
    section: &IsoCurve,
    rail: &IsoCurve,
    spec: NativeRationalSweepSpec,
) -> R<NativeRationalSweep> {
    use NativeRationalSweepError::*;
    if spec.orientation != SweepOrientation::FixedFrameTranslation {
        return Err(UnsupportedOrientation);
    }
    if spec.rail_gauge_axis >= 3
        || ![-1, 1].contains(&spec.rail_gauge_sign)
        || spec
            .section_projection
            .iter()
            .any(|&x| !(-1..=1).contains(&x))
        || spec.section_projection == [0_i8; 3]
        || spec.section_projection[spec.rail_gauge_axis] != 0
        || [
            spec.position_tolerance_mm,
            spec.first_jet_tolerance_mm_per_native_parameter,
            spec.second_jet_tolerance_mm_per_native_parameter_squared,
        ]
        .iter()
        .any(|&x| !x.is_finite() || x <= 0. || x > 0.01)
    {
        return Err(InvalidInput);
    }
    if !admitted(section, 1) {
        return Err(UnsupportedNativeCurve { section: true });
    }
    if !admitted(rail, 2) {
        return Err(UnsupportedNativeCurve { section: false });
    }
    let gauge = spec.rail_gauge_axis;
    if section
        .poles()
        .iter()
        .any(|p| p[gauge] != section.poles()[0][gauge])
    {
        return Err(NonplanarSection);
    }
    let mut rail_projection = [0_i8; 3];
    rail_projection[gauge] = spec.rail_gauge_sign;
    let cs = monotone(section, spec.section_projection, true)?;
    let cr = monotone(rail, rail_projection, false)?;
    if !nonstraight(rail)? {
        return Err(StraightRail);
    }
    let area_bound = Positive::exact(cs.projected_derivative_lower_mm_per_native_parameter)
        .mul(Positive::exact(
            cr.projected_derivative_lower_mm_per_native_parameter,
        ))
        .div_exact(2.)
        .lo;
    if !area_bound.is_finite() || area_bound <= 0. {
        return Err(InexactArithmetic);
    }
    let mut poles = vec![];
    let mut weights = vec![];
    let rail0 = rail.poles()[0];
    for (&p, &w) in rail.poles().iter().zip(rail.weights()) {
        let delta = point_sub(p, rail0)?;
        for (&c, &z) in section.poles().iter().zip(section.weights()) {
            poles.push(point_add(c, delta)?);
            weights.push(exact_mul(w, z).ok_or(InexactArithmetic)?);
        }
    }
    let surface = Surface::new(
        section.axis().clone(),
        rail.axis().clone(),
        poles,
        weights.clone(),
    )?;
    if surface.weights() != weights {
        return Err(InexactArithmetic);
    }
    let ud = section.axis().domain();
    let vd = rail.axis().domain();
    let corners = [
        [ud[0], vd[0]],
        [ud[1], vd[0]],
        [ud[1], vd[1]],
        [ud[0], vd[1]],
    ];
    let ring = (0..4)
        .map(|i| line(corners[i], corners[(i + 1) % 4]))
        .collect::<R<Vec<_>>>()?;
    let region = FreeTrimRegion::new(surface, ring, vec![])?;
    let end_delta = point_sub(*rail.poles().last().ok_or(InvalidInput)?, rail0)?;
    let rail_offsets_mm = [
        point_sub(section.poles()[0], rail0)?,
        point_sub(*section.poles().last().ok_or(InvalidInput)?, rail0)?,
    ];
    let boundaries = NativeRationalSweepBoundaries {
        start_section: section.clone(),
        end_section: translated_curve(section, end_delta)?,
        rail_at_section_start: translated_curve(rail, rail_offsets_mm[0])?,
        rail_at_section_end: translated_curve(rail, rail_offsets_mm[1])?,
        rail_offsets_mm,
        ring_forward: [true, true, false, false],
    };
    let mut e = NativeRationalSweepEvidence {
        stations: 0,
        boundary_stations: 0,
        max_position_gap_mm: 0.,
        max_first_jet_gap_mm_per_native_parameter: 0.,
        max_second_jet_gap_mm_per_native_parameter_squared: 0.,
        max_mixed_jet_mm_per_native_uv: 0.,
        max_boundary_position_gap_mm: 0.,
        minimum_observed_jacobian_area_mm2_per_native_uv: f64::INFINITY,
    };
    for i in 0..=18 {
        let u = parameter(ud, i, 18, 0.271);
        let c = section.jet_ordered(u, 2)?;
        for j in 0..=16 {
            let v = parameter(vd, j, 16, 0.379);
            let r = rail.jet_ordered(v, 2)?;
            let s = region.surface().jet_ordered(u, v, 2)?;
            // Independent direct curve jet formula on original native domains.
            let expected = std::array::from_fn(|k| c[0][k] + (r[0][k] - rail0[k]));
            let pos = distance(expected, s[0][0]);
            let first = distance(c[1], s[1][0]).max(distance(r[1], s[0][1]));
            let second = distance(c[2], s[2][0]).max(distance(r[2], s[0][2]));
            let mixed = norm(s[1][1]);
            let area = norm(cross(s[1][0], s[0][1]));
            gate("position_mm", pos, spec.position_tolerance_mm)?;
            gate(
                "first_jet_mm_per_native_parameter",
                first,
                spec.first_jet_tolerance_mm_per_native_parameter,
            )?;
            gate(
                "second_jet_mm_per_native_parameter_squared",
                second,
                spec.second_jet_tolerance_mm_per_native_parameter_squared,
            )?;
            gate(
                "mixed_jet_mm_per_native_uv",
                mixed,
                spec.second_jet_tolerance_mm_per_native_parameter_squared,
            )?;
            if !area.is_finite() || area < area_bound {
                return Err(InexactArithmetic);
            }
            e.stations += 1;
            e.max_position_gap_mm = e.max_position_gap_mm.max(pos);
            e.max_first_jet_gap_mm_per_native_parameter =
                e.max_first_jet_gap_mm_per_native_parameter.max(first);
            e.max_second_jet_gap_mm_per_native_parameter_squared = e
                .max_second_jet_gap_mm_per_native_parameter_squared
                .max(second);
            e.max_mixed_jet_mm_per_native_uv = e.max_mixed_jet_mm_per_native_uv.max(mixed);
            e.minimum_observed_jacobian_area_mm2_per_native_uv =
                e.minimum_observed_jacobian_area_mm2_per_native_uv.min(area);
            let edges = [
                (j == 0, &boundaries.start_section, u),
                (j == 16, &boundaries.end_section, u),
                (i == 0, &boundaries.rail_at_section_start, v),
                (i == 18, &boundaries.rail_at_section_end, v),
            ];
            for (on, curve, t) in edges {
                if on {
                    let gap = distance(curve.jet_ordered(t, 0)?[0], s[0][0]);
                    gate("boundary_position_mm", gap, spec.position_tolerance_mm)?;
                    e.boundary_stations += 1;
                    e.max_boundary_position_gap_mm = e.max_boundary_position_gap_mm.max(gap);
                }
            }
        }
    }
    Ok(NativeRationalSweep {
        source_section: section.clone(),
        source_rail: rail.clone(),
        region,
        boundaries,
        evidence: e,
        certificate: NativeRationalSweepCertificate {
            section: cs,
            rail: cr,
            jacobian_area_lower_mm2_per_native_uv: area_bound,
            exact_product_weights: weights.len(),
            native_section_domain: ud,
            native_rail_domain: vd,
            rail_is_nonlinear: true,
            injective_fixed_frame: true,
        },
    })
}
