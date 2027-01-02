//! GENOME research: sampled intrinsic signatures and exact bounded feature
//! transplantation. Correspondence is normalized chart parameter, not semantics.
mod rational;
use crate::{
    cross,
    differential::{analyze, certify_projected_normal, NormalCertificate},
    norm,
    nurbs::Surface,
    Error, Point,
};
pub use rational::{
    capture_degree_elevated_rational_feature, capture_rational_feature,
    transplant_degree_elevated_rational_feature, transplant_rational_feature, RationalFeature,
    RationalFeatureTransfer,
};

const GRID: usize = 9;
const CENTER: usize = 40;
const BUBBLE_PEAK: f64 = (70.0 / 256.0) * (70.0 / 256.0);
const ROUND_OFF: f64 = 1e-10;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SignatureStation {
    /// Affine normalized chart coordinates; original chart orientation retained.
    pub normalized_uv: [f64; 2],
    pub principal_per_mm: [f64; 2],
    pub gradient_per_mm2: f64,
    pub normalized_principal: [f64; 2],
    pub normalized_gradient: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct SurfaceSignature {
    /// Fixed midpoint quadrature, not a certified integral.
    pub area_estimate_mm2: f64,
    pub length_mm: f64,
    /// Deterministic v-major / u-minor midpoint order.
    pub stations: Vec<SignatureStation>,
}

fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(a, b)| a * b).sum()
}

fn subtract(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| a[i] - b[i])
}

fn chart(surface: &Surface, [u, v]: [f64; 2]) -> [f64; 2] {
    let [a, b] = surface.axes().0.domain();
    let [c, d] = surface.axes().1.domain();
    [a + (b - a) * u, c + (d - c) * v]
}

/// Intrinsic differential values at fixed normalized chart midpoint stations.
/// Proper rigid invariance and positive uniform scale response are expected
/// within floating-point residuals. Not invariant under arbitrary reparameterization,
/// normal reversal, or chart changes; regularity is sampled rather than certified.
pub fn signature(surface: &Surface) -> Result<SurfaceSignature, Error> {
    let [a, b] = surface.axes().0.domain();
    let [c, d] = surface.axes().1.domain();
    let mut area_estimate_mm2 = 0.0;
    let mut stations = Vec::with_capacity(GRID * GRID);
    for j in 0..GRID {
        for i in 0..GRID {
            let uv = [
                (i as f64 + 0.5) / GRID as f64,
                (j as f64 + 0.5) / GRID as f64,
            ];
            let [u, v] = chart(surface, uv);
            let jet = surface.jet(u, v)?;
            let data = analyze(&jet)?;
            let du = jet[1][0].map(|x| x * (b - a));
            let dv = jet[0][1].map(|x| x * (d - c));
            let jacobian = norm(cross(du, dv));
            if !jacobian.is_finite() || jacobian <= 0.0 {
                return Err(Error::Singular);
            }
            area_estimate_mm2 += jacobian / (GRID * GRID) as f64;
            stations.push(SignatureStation {
                normalized_uv: uv,
                principal_per_mm: data.principal,
                gradient_per_mm2: data.curvature_gradient_norm,
                normalized_principal: [0.0; 2],
                normalized_gradient: 0.0,
            });
        }
    }
    let length_mm = area_estimate_mm2.sqrt();
    if !length_mm.is_finite() || length_mm <= 0.0 {
        return Err(Error::Singular);
    }
    for station in &mut stations {
        station.normalized_principal = station.principal_per_mm.map(|k| k * length_mm);
        station.normalized_gradient = station.gradient_per_mm2 * area_estimate_mm2;
        if !station.normalized_principal.iter().all(|x| x.is_finite())
            || !station.normalized_gradient.is_finite()
        {
            return Err(Error::Singular);
        }
    }
    Ok(SurfaceSignature {
        area_estimate_mm2,
        length_mm,
        stations,
    })
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NormalFeature {
    normalized_amplitude: f64,
    source_length_mm: f64,
}

impl NormalFeature {
    /// Signed central pole displacement in donor characteristic lengths.
    pub fn normalized_amplitude(&self) -> f64 {
        self.normalized_amplitude
    }
    pub fn source_length_mm(&self) -> f64 {
        self.source_length_mm
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct FeatureTransfer {
    /// Independent proposal geometry, never mutating the borrowed destination.
    pub surface: Surface,
    /// Actual pole-delta norm times the exact tensor Bernstein peak.
    pub peak_displacement_mm: f64,
    /// Whole-profile projected-normal coefficient bound in native chart units.
    pub normal_lower_bound: f64,
    pub normal_pairs: usize,
}

fn profile(surface: &Surface) -> Result<(Point, NormalCertificate), Error> {
    let (u, v) = surface.axes();
    if [u, v]
        .iter()
        .any(|a| a.degree() != 8 || a.pole_count() != GRID)
        || surface.weights().iter().any(|&w| w != 1.0)
    {
        return Err(Error::InvalidInput);
    }
    let [u, v] = chart(surface, [0.5, 0.5]);
    let normal = analyze(&surface.jet(u, v)?)?.normal;
    let cert = certify_projected_normal(surface, normal)?;
    Ok((normal, cert))
}

fn normal_component(delta: Point, normal: Point) -> Result<f64, Error> {
    let magnitude = norm(delta);
    let signed = dot(delta, normal);
    let tangent = subtract(delta, normal.map(|x| x * signed));
    if !magnitude.is_finite()
        || magnitude <= 0.0
        || !signed.is_finite()
        || !norm(tangent).is_finite()
        || norm(tangent) > ROUND_OFF * magnitude
    {
        return Err(Error::ConstraintViolation);
    }
    Ok(signed)
}

/// Capture one actual signed normal-only central Bernstein pole edit, with
/// identical basis and all other poles fixed. The central degree-eight bubble
/// vanishes with derivatives through order three on the complete perimeter.
pub fn capture_normal_feature(base: &Surface, edited: &Surface) -> Result<NormalFeature, Error> {
    let (normal, _) = profile(base)?;
    profile(edited)?;
    if base.axes() != edited.axes() || base.weights() != edited.weights() {
        return Err(Error::InvalidInput);
    }
    if base
        .poles()
        .iter()
        .zip(edited.poles())
        .enumerate()
        .any(|(i, (a, b))| i != CENTER && a != b)
    {
        return Err(Error::ConstraintViolation);
    }
    let signed = normal_component(
        subtract(edited.poles()[CENTER], base.poles()[CENTER]),
        normal,
    )?;
    let length = signature(base)?.length_mm;
    let normalized_amplitude = signed / length;
    if !normalized_amplitude.is_finite() || normalized_amplitude.abs() <= 1e-12 {
        return Err(Error::ConstraintViolation);
    }
    Ok(NormalFeature {
        normalized_amplitude,
        source_length_mm: length,
    })
}

/// Transfer the bounded normalized feature onto another actual polynomial
/// degree-eight chart. Exact hard locks use normalized UV. Any interior hard
/// lock conflicts with this nonzero bubble; complete boundary 3-jets remain
/// fixed. The actual finite pole delta, peak budget and whole projected
/// normal certificate are verified; no global embedding claim.
pub fn transplant_normal_feature(
    feature: &NormalFeature,
    destination: &Surface,
    max_displacement_mm: f64,
    protected_uv: &[[f64; 2]],
) -> Result<FeatureTransfer, Error> {
    if !max_displacement_mm.is_finite() || max_displacement_mm <= 0.0 {
        return Err(Error::InvalidInput);
    }
    for &[u, v] in protected_uv {
        if !(0.0..=1.0).contains(&u) || !(0.0..=1.0).contains(&v) {
            return Err(Error::InvalidInput);
        }
        if u > 0.0 && u < 1.0 && v > 0.0 && v < 1.0 {
            return Err(Error::ConstraintViolation);
        }
    }
    let (normal, _) = profile(destination)?;
    let length = signature(destination)?.length_mm;
    let signed = feature.normalized_amplitude * length;
    if !signed.is_finite() || signed == 0.0 || signed.abs() * BUBBLE_PEAK > max_displacement_mm {
        return Err(Error::ConstraintViolation);
    }
    let mut poles = destination.poles().to_vec();
    for (k, coordinate) in poles[CENTER].iter_mut().enumerate() {
        *coordinate += normal[k] * signed;
    }
    let delta = subtract(poles[CENTER], destination.poles()[CENTER]);
    let actual_signed = normal_component(delta, normal)?;
    let peak_displacement_mm = norm(delta) * BUBBLE_PEAK;
    if !peak_displacement_mm.is_finite()
        || peak_displacement_mm > max_displacement_mm
        || (actual_signed - signed).abs() > ROUND_OFF * signed.abs()
    {
        return Err(Error::ConstraintViolation);
    }
    let surface = Surface::new(
        destination.axes().0.clone(),
        destination.axes().1.clone(),
        poles,
        destination.weights().to_vec(),
    )?;
    let cert = certify_projected_normal(&surface, normal)?;
    Ok(FeatureTransfer {
        surface,
        peak_displacement_mm,
        normal_lower_bound: cert.lower_bound,
        normal_pairs: cert.pairs,
    })
}
