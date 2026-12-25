//! Area-weighted geometric energy over untrimmed rational surfaces.
//! Composite five-point Gauss-Legendre quadrature, separated at knot spans.
use crate::differential::analyze;
use crate::nurbs::Surface;
use crate::{cross, norm, Error, Jet, Patch, Point};

const NODES: [f64; 5] = [
    -0.906179845938664,
    -0.5384693101056831,
    0.0,
    0.5384693101056831,
    0.906179845938664,
];
const WEIGHTS: [f64; 5] = [
    0.2369268850561891,
    0.4786286704993665,
    0.5688888888888889,
    0.4786286704993665,
    0.2369268850561891,
];
const MAX_SAMPLES: usize = 250_000;

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Energy {
    pub area_mm2: f64,
    /// Integral of k1²+k2² over area (dimensionless).
    pub bending: f64,
    /// Integral of ||covariant derivative of II||² over area (1/mm²).
    pub variation: f64,
    pub samples: usize,
}

fn spans(knots: &[f64]) -> Vec<[f64; 2]> {
    knots
        .windows(2)
        .filter(|w| w[1] > w[0])
        .map(|w| [w[0], w[1]])
        .collect()
}

fn nodes(intervals: &[[f64; 2]], subdivisions: usize) -> Result<Vec<(f64, f64)>, Error> {
    let mut result = Vec::with_capacity(intervals.len() * subdivisions * 5);
    for &[a, b] in intervals {
        let step = (b - a) / subdivisions as f64;
        if !step.is_finite() || step <= 0.0 {
            return Err(Error::Singular);
        }
        for i in 0..subdivisions {
            let left = a + i as f64 * step;
            let right = if i + 1 == subdivisions {
                b
            } else {
                a + (i + 1) as f64 * step
            };
            let half = (right - left) * 0.5;
            for (node, weight) in NODES.iter().zip(WEIGHTS) {
                let t = left + (1.0 + node) * half;
                if !t.is_finite() || t <= left || t >= right || half <= 0.0 {
                    return Err(Error::Singular);
                }
                result.push((t, half * weight));
            }
        }
    }
    Ok(result)
}

fn integrate(
    u_spans: &[[f64; 2]],
    v_spans: &[[f64; 2]],
    subdivisions: usize,
    jet: impl Fn(f64, f64) -> Result<Jet, Error>,
) -> Result<Energy, Error> {
    if !(1..=16).contains(&subdivisions) {
        return Err(Error::InvalidInput);
    }
    let samples = u_spans
        .len()
        .checked_mul(v_spans.len())
        .and_then(|n| n.checked_mul(25 * subdivisions * subdivisions))
        .ok_or(Error::InvalidInput)?;
    if samples == 0 || samples > MAX_SAMPLES {
        return Err(Error::InvalidInput);
    }
    let us = nodes(u_spans, subdivisions)?;
    let vs = nodes(v_spans, subdivisions)?;
    let mut result = Energy::default();
    for &(u, wu) in &us {
        for &(v, wv) in &vs {
            let j = jet(u, v)?;
            let q = analyze(&j)?;
            let da = norm(cross(j[1][0], j[0][1])) * wu * wv;
            if !da.is_finite() || da <= 0.0 {
                return Err(Error::Singular);
            }
            result.area_mm2 += da;
            result.bending += da * (q.principal[0].powi(2) + q.principal[1].powi(2));
            result.variation += da * q.curvature_gradient_norm.powi(2);
            result.samples += 1;
        }
    }
    if ![result.area_mm2, result.bending, result.variation]
        .iter()
        .all(|x| x.is_finite())
    {
        return Err(Error::Singular);
    }
    Ok(result)
}

/// Integrate a single bicubic patch on its native unit domain.
pub fn patch_energy(patch: &Patch, subdivisions: usize) -> Result<Energy, Error> {
    integrate(&[[0.0, 1.0]], &[[0.0, 1.0]], subdivisions, |u, v| {
        patch.jet(u, v)
    })
}

/// Integrate each positive knot span separately; never sample a knot discontinuity.
/// Interior derivative jumps, trim boundaries and global self-intersections are not penalized.
pub fn surface_energy(surface: &Surface, subdivisions: usize) -> Result<Energy, Error> {
    let (u, v) = surface.axes();
    integrate(
        &spans(u.knots()),
        &spans(v.knots()),
        subdivisions,
        |u, v| surface.jet(u, v),
    )
}

fn density(jet: &Jet, length: f64) -> Result<f64, Error> {
    let d = analyze(jet)?;
    let area = norm(cross(jet[1][0], jet[0][1]));
    let value = area
        * (d.principal[0].powi(2)
            + d.principal[1].powi(2)
            + length.powi(2) * d.curvature_gradient_norm.powi(2));
    if !value.is_finite() || area <= 0.0 {
        return Err(Error::Singular);
    }
    Ok(value)
}

/// Chain a numerical local energy-density derivative through the exact sparse
/// fixed-weight pole Jacobian. This is not a fully analytic curvature gradient.
/// No perturbed surface or repeated global NURBS evaluation is needed per pole.
pub fn surface_energy_gradient(
    surface: &Surface,
    subdivisions: usize,
    length: f64,
) -> Result<Vec<Point>, Error> {
    if !(1..=4).contains(&subdivisions)
        || !(0.0..=1000.0).contains(&length)
        || surface.poles().len() > 256
    {
        return Err(Error::InvalidInput);
    }
    let (u, v) = surface.axes();
    let us = nodes(&spans(u.knots()), subdivisions)?;
    let vs = nodes(&spans(v.knots()), subdivisions)?;
    if us.len().checked_mul(vs.len()).ok_or(Error::InvalidInput)? > 16000 {
        return Err(Error::InvalidInput);
    }
    let mut result = vec![[0.0; 3]; surface.poles().len()];
    for &(u, wu) in &us {
        for &(v, wv) in &vs {
            let jet = surface.jet(u, v)?;
            let _ = density(&jet, length)?;
            let terms = surface.pole_sensitivities(u, v)?;
            let mut partial = [[[0.0; 3]; 4]; 4];
            for (a, row) in partial.iter_mut().enumerate() {
                for (b, p) in row.iter_mut().enumerate().take(4 - a) {
                    if a + b == 0 || (a + b == 3 && length == 0.0) {
                        continue;
                    }
                    let step = 1e-5 * norm(jet[a][b]).max(1.0);
                    for (k, value) in p.iter_mut().enumerate() {
                        let mut plus = jet;
                        let mut minus = jet;
                        plus[a][b][k] += step;
                        minus[a][b][k] -= step;
                        let delta = plus[a][b][k] - minus[a][b][k];
                        if !delta.is_finite() || delta <= 0.0 {
                            return Err(Error::Singular);
                        }
                        *value = (density(&plus, length)? - density(&minus, length)?) / delta;
                    }
                }
            }
            for term in terms {
                for (a, row) in partial.iter().enumerate() {
                    for (b, p) in row.iter().enumerate().take(4 - a) {
                        for (value, derivative) in result[term.index].iter_mut().zip(p) {
                            *value += wu * wv * term.jet[a][b] * derivative;
                        }
                    }
                }
            }
        }
    }
    if !result.iter().flatten().all(|x| x.is_finite()) {
        return Err(Error::Singular);
    }
    Ok(result)
}
