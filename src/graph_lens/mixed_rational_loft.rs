//! Exact rational common-denominator lifting before native C2 loft.
//! No approximate knot/weight fitting or loss of original section identity.
use super::{
    loft_native_rational_sections,
    slab_partial::{exact_add, exact_mul},
    NativeLoftSection, NativeRationalLoft, NativeRationalLoftError, NativeRationalLoftSpec,
};
use crate::{
    distance,
    nurbs::{Axis, IsoCurve},
    Point,
};
#[derive(Clone, Debug, PartialEq)]
pub struct NativeMixedLoftResult {
    pub loft: NativeRationalLoft,
    pub original_sections: Vec<NativeLoftSection>,
    pub common_denominator_degree: usize,
    pub unique_denominators: usize,
    pub independent_original_stations: usize,
    pub independent_between_section_stations: usize,
    pub max_original_position_gap_mm: f64,
    pub max_original_first_jet_gap: f64,
    pub max_original_second_jet_gap: f64,
}
type R<T> = Result<T, NativeRationalLoftError>;
fn mul(a: f64, b: f64) -> R<f64> {
    exact_mul(a, b).ok_or(NativeRationalLoftError::InexactArithmetic)
}
fn add(a: f64, b: f64) -> R<f64> {
    exact_add(a, b).ok_or(NativeRationalLoftError::InexactArithmetic)
}
fn divide(a: f64, b: f64) -> R<f64> {
    let x = a / b;
    if !x.is_finite() || exact_mul(x, b) != Some(a) {
        Err(NativeRationalLoftError::InexactArithmetic)
    } else {
        Ok(x)
    }
}
fn binomial(n: usize, k: usize) -> f64 {
    (0..k.min(n - k)).fold(1usize, |m, i| m * (n - i) / (i + 1)) as f64
}
fn bernstein_product(a: &[f64], b: &[f64]) -> R<Vec<f64>> {
    let p = a.len() - 1;
    let q = b.len() - 1;
    let mut out = vec![0.; p + q + 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            let term = mul(mul(x, y)?, mul(binomial(p, i), binomial(q, j))?)?;
            out[i + j] = add(out[i + j], term)?;
        }
    }
    for (i, x) in out.iter_mut().enumerate() {
        *x = divide(*x, binomial(p + q, i))?;
    }
    Ok(out)
}
fn gate(metric: &'static str, value: f64, target: f64) -> R<()> {
    if !value.is_finite() || value > target {
        Err(NativeRationalLoftError::Residual {
            metric,
            value,
            target,
        })
    } else {
        Ok(())
    }
}
/// Same native physical gauge and C2 progression as the original loft,
/// now genuinely distinct original rational denominator polynomials.
/// Exact Bernstein multiplication by the other original denominators
/// gives a common denominator; exact Euclidean pole reconstruction is
/// required. No approximate algebra, degree cap 6, positive original weights,
/// single-clamped native Bezier sections sharing parameter domain.
pub fn loft_native_mixed_rational_sections(
    source: &[NativeLoftSection],
    spec: NativeRationalLoftSpec,
) -> R<NativeMixedLoftResult> {
    use NativeRationalLoftError::*;
    if !(3..=16).contains(&source.len()) {
        return Err(InvalidInput);
    }
    let domain = source[0].curve.axis().domain();
    let mut factors: Vec<Vec<f64>> = vec![];
    for (i, s) in source.iter().enumerate() {
        let c = &s.curve;
        let d = c.axis().degree();
        if c.axis().domain() != domain || !(1..=3).contains(&d) || c.axis().pole_count() != d + 1 {
            return Err(UnsupportedSection { index: i });
        }
        if !factors.iter().any(|f| f == c.weights()) {
            factors.push(c.weights().to_vec());
        }
    }
    if factors.len() < 2 {
        return Err(InvalidInput);
    }
    // A differing endpoint chord is a direct geometric witness that these
    // source curves are not merely translations with changed parameters.
    // Equal-chord mixed shapes may be useful, but this bounded profile refuses.
    let chord = |c: &IsoCurve| -> R<Point> {
        let p = c.poles()[0];
        let q = *c.poles().last().ok_or(InexactArithmetic)?;
        let mut d = [0.; 3];
        for k in 0..3 {
            d[k] = super::slab_partial::exact_sub(q[k], p[k]).ok_or(InexactArithmetic)?;
        }
        Ok(d)
    };
    let first_chord = chord(&source[0].curve)?;
    let mut different = false;
    for s in source.iter().skip(1) {
        different |= chord(&s.curve)? != first_chord;
    }
    if !different {
        return Err(TranslateOnly);
    }

    let total: usize = factors.iter().map(|v| v.len() - 1).sum();
    if total > 6 {
        return Err(UnsupportedSection { index: 0 });
    }
    let common = factors
        .iter()
        .try_fold(vec![1.], |a, b| bernstein_product(&a, b))?;
    // Surface and curve constructors must not implicitly round a normalization.
    if common.iter().any(|&w| w <= 0. || w > 1.) || !common.contains(&1.) {
        return Err(InexactArithmetic);
    }
    let axis = Axis::new(
        total,
        [vec![domain[0]; total + 1], vec![domain[1]; total + 1]].concat(),
    )?;
    let mut compatible = vec![];
    for s in source {
        let c = &s.curve;
        let i = factors
            .iter()
            .position(|f| f == c.weights())
            .ok_or(InexactArithmetic)?;
        let mut h: [Vec<f64>; 4] = std::array::from_fn(|_| vec![]);
        for (p, &w) in c.poles().iter().zip(c.weights()) {
            for k in 0..3 {
                h[k].push(mul(p[k], w)?);
            }
            h[3].push(w);
        }
        for (j, f) in factors.iter().enumerate() {
            if j != i {
                for arr in &mut h {
                    *arr = bernstein_product(arr, f)?;
                }
            }
        }
        if h[3] != common {
            return Err(InexactArithmetic);
        }
        let mut poles = vec![];
        for (j, &w) in common.iter().enumerate() {
            let mut p = [0.; 3];
            for k in 0..3 {
                p[k] = divide(h[k][j], w)?;
            }
            poles.push(p);
        }
        let c = IsoCurve::new(axis.clone(), poles, common.clone())?;
        if c.weights() != common {
            return Err(InexactArithmetic);
        }
        compatible.push(NativeLoftSection {
            station: s.station,
            curve: c,
        });
    }
    let mut loft = loft_native_rational_sections(&compatible, spec)?;
    let mut maxp: f64 = 0.;
    let mut max1: f64 = 0.;
    let mut max2: f64 = 0.;
    let mut n0 = 0;
    let mut n1 = 0;
    let gauge = spec.axial_gauge_axis;
    let sign = f64::from(spec.axial_gauge_sign);
    for i in 0..=16 {
        let u = if i == 16 {
            domain[1]
        } else if i == 0 {
            domain[0]
        } else {
            domain[0] + (domain[1] - domain[0]) * (i as f64 - 0.289) / 16.
        };
        for s in source {
            let a = s.curve.jet_ordered(u, 2)?;
            let b = loft.region.surface().jet_ordered(u, s.station, 2)?;
            let mut dv = [0.; 3];
            dv[gauge] = sign;
            maxp = maxp.max(distance(a[0], b[0][0]));
            max1 = max1.max(distance(a[1], b[1][0])).max(distance(dv, b[0][1]));
            max2 = max2
                .max(distance(a[2], b[2][0]))
                .max(distance([0.; 3], b[1][1]))
                .max(distance([0.; 3], b[0][2]));
            n0 += 1;
        }
        for pair in source.windows(2) {
            let a = pair[0].curve.jet_ordered(u, 2)?;
            let b = pair[1].curve.jet_ordered(u, 2)?;
            let span = pair[1].station - pair[0].station;
            for j in 0..13 {
                let t = (j as f64 + 0.317) / 13.;
                let v = pair[0].station + span * t;
                let q = 1. - t;
                let h = 10. * t.powi(3) * q * q + 5. * t.powi(4) * q + t.powi(5);
                let hp = 30. * t * t * q * q / span;
                let hpp = 60. * t * q * (1. - 2. * t) / span.powi(2);
                let blend = |a: Point, b: Point| -> Point {
                    std::array::from_fn(|k| a[k] + (b[k] - a[k]) * h)
                };
                let delta = |a: Point, b: Point, f: f64| -> Point {
                    std::array::from_fn(|k| (b[k] - a[k]) * f)
                };
                let mut p = blend(a[0], b[0]);
                p[gauge] = a[0][gauge] + sign * span * t;
                let du = blend(a[1], b[1]);
                let mut dv = delta(a[0], b[0], hp);
                dv[gauge] = sign;
                let duu = blend(a[2], b[2]);
                let mut dvv = delta(a[0], b[0], hpp);
                dvv[gauge] = 0.;
                let duv = delta(a[1], b[1], hp);
                let s = loft.region.surface().jet_ordered(u, v, 2)?;
                maxp = maxp.max(distance(p, s[0][0]));
                max1 = max1.max(distance(du, s[1][0])).max(distance(dv, s[0][1]));
                max2 = max2
                    .max(distance(duu, s[2][0]))
                    .max(distance(dvv, s[0][2]))
                    .max(distance(duv, s[1][1]));
                n1 += 1;
            }
        }
    }
    gate(
        "original_mixed_loft_position",
        maxp,
        spec.position_tolerance_mm,
    )?;
    gate(
        "original_mixed_loft_first_jet",
        max1,
        spec.first_jet_tolerance_mm_per_native_parameter,
    )?;
    gate(
        "original_mixed_loft_second_jet",
        max2,
        spec.second_jet_tolerance_mm_per_native_parameter_squared,
    )?;
    loft.original_sections = source.to_vec();
    loft.boundaries.initial_section = source[0].curve.clone();
    loft.boundaries.terminal_section = source.last().ok_or(InvalidInput)?.curve.clone();
    Ok(NativeMixedLoftResult {
        loft,
        original_sections: source.to_vec(),
        common_denominator_degree: total,
        unique_denominators: factors.len(),
        independent_original_stations: n0,
        independent_between_section_stations: n1,
        max_original_position_gap_mm: maxp,
        max_original_first_jet_gap: max1,
        max_original_second_jet_gap: max2,
    })
}
