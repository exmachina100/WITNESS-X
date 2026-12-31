//! PHOTON-010: exact protected rational-conic and perimeter mode.
//! One quantized scalar native Z edit; whole stored Bernstein delta is
//! checked exactly. No sample-based assertion of trim preservation.
use super::{
    camera_stroke::{required_improvement, screen_rms, validate_stroke_inputs, weighted_target},
    check_sampled_regularity,
    coupled::{coupled_seam_report, validate_graph},
    map_trimmed_camera_stroke,
    projected::{columns, dot4, residual},
    trimmed_stroke::validate_trimmed_panels,
    CameraStrokeControls, CameraStrokeError, CameraStrokeRequest, NativeTrimmedPhotonPanel,
    PoleVariable, ProjectedTarget, TrimmedCameraHit, TrimmedStrokeError,
};
use crate::{network::Seam, nurbs::Surface, trim::FreeTrimRegion, Error};
use std::collections::BTreeMap;
const U: usize = 10;
const V: usize = 8;
const QUANTUM: f64 = 1. / 1024.;
const SCALE: f64 = 4194304.;
const LU: i64 = 2520;
const LV: i64 = 280;

#[derive(Clone, Debug, PartialEq)]
pub enum ProtectedTrimModeError {
    InvalidRequest,
    MissingSource(String),
    UnsupportedConic {
        source_id: String,
    },
    UnsupportedSurface {
        source_id: String,
    },
    UnprotectedHardpoint {
        uv: [f64; 2],
    },
    UnsupportedSeamOrder {
        order: usize,
    },
    InexactControlEdit {
        pole: usize,
    },
    UnprovedStoredMode,
    NoFeasibleImprovement,
    RankDeficient,
    RequiredSharedSeam,
    NoVisibleSource {
        source_id: String,
    },
    ConflictingSourceViews {
        audits: Vec<ProtectedCrossSourceViewAudit>,
    },
    ConflictingViews {
        audits: Vec<super::MultiViewOpticalAudit>,
    },
    VisibilityChanged {
        sample: usize,
    },
    Camera(CameraStrokeError),
    Trim(TrimmedStrokeError),
    Native(Error),
    StaleProposal,
    ReplayMismatch,
}
impl From<Error> for ProtectedTrimModeError {
    fn from(e: Error) -> Self {
        Self::Native(e)
    }
}
impl From<CameraStrokeError> for ProtectedTrimModeError {
    fn from(e: CameraStrokeError) -> Self {
        Self::Camera(e)
    }
}
impl From<TrimmedStrokeError> for ProtectedTrimModeError {
    fn from(e: TrimmedStrokeError) -> Self {
        Self::Trim(e)
    }
}
impl std::fmt::Display for ProtectedTrimModeError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "PHOTON protected trim mode: {self:?}")
    }
}
impl std::error::Error for ProtectedTrimModeError {}
type R<T> = Result<T, ProtectedTrimModeError>;

/// The square factors preserve value and both first partial derivatives
/// along the entire exact conic, perimeter, and protected native U=1/8
/// iso. A single scalar amplitude in mm is quantized to 1/1024 mm.
#[derive(Clone, Debug, PartialEq)]
pub struct ProtectedTrimModeOptions {
    pub source_id: String,
    pub max_amplitude_mm: f64,
    pub hardpoints: Vec<[f64; 2]>,
}
#[derive(Clone, Debug, PartialEq)]
pub struct ProtectedTrimModeProof {
    pub source_id: String,
    pub degree: [usize; 2],
    pub conic_zero_homogeneous_coefficients: usize,
    pub protected_derivative_order: usize,
    pub protected_iso_u: f64,
    pub amplitude_mm: f64,
    pub quantum_mm: f64,
    pub changed_poles: usize,
    pub max_pole_displacement_mm: f64,
    pub protected_hardpoint_count: usize,
}
#[derive(Clone, Debug, PartialEq)]
pub struct ProtectedTrimModePreview {
    pub candidate_panels: Vec<NativeTrimmedPhotonPanel>,
    pub original_hits: Vec<TrimmedCameraHit>,
    pub candidate_hits: Vec<TrimmedCameraHit>,
    pub proof: ProtectedTrimModeProof,
    pub fixed_uv_rms_before: f64,
    pub fixed_uv_rms_after: f64,
    pub screen_rms_before: f64,
    pub screen_rms_after: f64,
    pub max_material_drift_px: f64,
    pub max_hardpoint_gap_mm: f64,
    pub seams_after: Vec<[f64; 4]>,
    pub accepted_steps: usize,
}
// Error-free binary64 operations restricted away from underflow.
fn finite_normal(x: f64) -> bool {
    x.is_finite() && (x == 0. || x.abs() >= 1e-200)
}
fn add(a: f64, b: f64) -> Option<f64> {
    let c = a + b;
    let p = c - a;
    ([a, b, c].iter().all(|x| finite_normal(*x)) && (a - (c - p)) + (b - p) == 0.).then_some(c)
}
fn sub(a: f64, b: f64) -> Option<f64> {
    add(a, -b)
}
fn mul(a: f64, b: f64) -> Option<f64> {
    let c = a * b;
    ([a, b, c].iter().all(|x| finite_normal(*x))
        && (a == 0. || b == 0. || c != 0.)
        && a.mul_add(b, -c) == 0.)
        .then_some(c)
}
fn div(a: f64, b: f64) -> Option<f64> {
    let q = a / b;
    (b != 0.
        && [a, b, q].iter().all(|x| finite_normal(*x))
        && (a == 0. || q != 0.)
        && q.mul_add(b, -a) == 0.)
        .then_some(q)
}
fn choose(n: usize, k: usize) -> i64 {
    let k = k.min(n - k);
    (0..k).fold(1_i64, |a, i| a * (n - i) as i64 / (i + 1) as i64)
}
type Polynomial = BTreeMap<(usize, usize), i64>;
fn polynomial_product(a: &Polynomial, b: &Polynomial) -> Polynomial {
    let mut c = Polynomial::new();
    for (&(i, j), &x) in a {
        for (&(k, l), &y) in b {
            *c.entry((i + k, j + l)).or_default() += x * y;
        }
    }
    c
}
/// Exact integer power-to-Bernstein conversion. Every binomial
/// denominator divides LU or LV, then scaling by a power of two makes
/// all 99 stored mode coefficients exactly representable binary64.
/// Formula: b_ij=sum c_ab*C(i,a)*C(j,b)/(C(U,a)*C(V,b)).
pub fn protected_trim_mode_coefficients() -> Vec<f64> {
    let mut p = Polynomial::from([((0, 0), 1)]);
    let q = Polynomial::from([
        ((2, 0), 16),
        ((1, 0), -16),
        ((0, 2), 16),
        ((0, 1), -16),
        ((0, 0), 7),
    ]);
    for f in [
        Polynomial::from([((2, 0), 1), ((3, 0), -2), ((4, 0), 1)]),
        Polynomial::from([((0, 2), 1), ((0, 3), -2), ((0, 4), 1)]),
        q.clone(),
        q,
        Polynomial::from([((2, 0), 64), ((1, 0), -16), ((0, 0), 1)]),
    ] {
        p = polynomial_product(&p, &f);
    }
    let mut mode = Vec::with_capacity((U + 1) * (V + 1));
    for j in 0..=V {
        for i in 0..=U {
            let b = p
                .iter()
                .filter(|((a, b), _)| *a <= i && *b <= j)
                .map(|(&(a, b), &c)| {
                    c * (LU / choose(U, a)) * (LV / choose(V, b)) * choose(i, a) * choose(j, b)
                })
                .sum::<i64>();
            mode.push(b as f64 / SCALE);
        }
    }
    mode
}
fn outer_rectangle(region: &FreeTrimRegion) -> bool {
    let [outer, _] = region.loops() else {
        return false;
    };
    if outer.len() != 4 {
        return false;
    }
    let corners = [[0., 0.], [1., 0.], [1., 1.], [0., 1.]];
    let mut seen = [false; 4];
    for a in outer {
        if a.axis().degree() != 1 || a.poles().len() != 2 {
            return false;
        }
        let p = a.poles();
        let Some(i) = corners.iter().position(|x| *x == p[0]) else {
            return false;
        };
        let Some(j) = corners.iter().position(|x| *x == p[1]) else {
            return false;
        };
        if seen[i] || !((i + 1) % 4 == j || (j + 1) % 4 == i) {
            return false;
        }
        seen[i] = true;
    }
    seen.into_iter().all(|b| b)
}
/// Prove the actual stored rational trim polynomial satisfies
/// (4u-2)^2+(4v-2)^2-1=0 identically at every parameter. For homogeneous
/// Bernstein degree 2, multiply the exact product coefficients by
/// C(4,k); all five numerator coefficients must be exactly zero.
pub(super) fn conic_zero_coefficients(region: &FreeTrimRegion) -> Option<usize> {
    if !outer_rectangle(region) {
        return None;
    }
    let hole = &region.loops()[1];
    if hole.len() != 4 {
        return None;
    }
    let mut count = 0;
    for arc in hole {
        if arc.axis().degree() != 2 || arc.poles().len() != 3 {
            return None;
        }
        let [a, b] = arc.axis().domain();
        if arc.axis().knots() != [a, a, a, b, b, b] {
            return None;
        }
        let mut h = [[0.; 3]; 3];
        for (i, (p, &w)) in arc.poles().iter().zip(arc.weights()).enumerate() {
            h[i] = [
                mul(sub(mul(4., p[0])?, 2.)?, w)?,
                mul(sub(mul(4., p[1])?, 2.)?, w)?,
                w,
            ];
        }
        for k in 0..=4 {
            let mut sum = 0.;
            for i in 0..=2 {
                if k < i || k - i > 2 {
                    continue;
                }
                let j = k - i;
                let q = sub(
                    add(mul(h[i][0], h[j][0])?, mul(h[i][1], h[j][1])?)?,
                    mul(h[i][2], h[j][2])?,
                )?;
                let weighted = mul(q, (choose(2, i) * choose(2, j)) as f64)?;
                sum = add(sum, weighted)?;
            }
            if sum != 0. {
                return None;
            }
            count += 1;
        }
    }
    Some(count)
}
fn mode_surface(s: &Surface) -> bool {
    let (u, v) = s.axes();
    u.degree() == U
        && v.degree() == V
        && u.pole_count() == U + 1
        && v.pole_count() == V + 1
        && [u, v].iter().all(|a| {
            a.domain() == [0., 1.]
                && a.knots()[..=a.degree()].iter().all(|x| *x == 0.)
                && a.knots()[a.degree() + 1..].iter().all(|x| *x == 1.)
        })
        && s.weights().iter().all(|w| *w == 1.)
}
fn mode_zero(uv: [f64; 2]) -> bool {
    let [u, v] = uv;
    if !(0. ..=1.).contains(&u) || !(0. ..=1.).contains(&v) {
        return false;
    }
    if u == 0. || u == 1. || v == 0. || v == 1. || u == 0.125 {
        return true;
    }
    let value = || {
        let a = sub(mul(4., u)?, 2.)?;
        let b = sub(mul(4., v)?, 2.)?;
        sub(add(mul(a, a)?, mul(b, b)?)?, 1.)
    };
    value() == Some(0.)
}
fn source_index(panels: &[NativeTrimmedPhotonPanel], source_id: &str) -> R<usize> {
    panels
        .iter()
        .position(|p| p.source_id == source_id)
        .ok_or_else(|| ProtectedTrimModeError::MissingSource(source_id.into()))
}
pub(super) fn validate_mode_source(
    panels: &[NativeTrimmedPhotonPanel],
    source_id: &str,
) -> R<(usize, usize)> {
    validate_trimmed_panels(panels)?;
    let index = source_index(panels, source_id)?;
    let p = &panels[index];
    if !mode_surface(p.region.surface()) {
        return Err(ProtectedTrimModeError::UnsupportedSurface {
            source_id: source_id.into(),
        });
    }
    let count = conic_zero_coefficients(&p.region).ok_or_else(|| {
        ProtectedTrimModeError::UnsupportedConic {
            source_id: source_id.into(),
        }
    })?;
    Ok((index, count))
}
fn exact_candidate(old: &Surface, mode: &[f64], ticks: i64) -> R<Surface> {
    let amplitude = ticks as f64 * QUANTUM;
    let mut poles = old.poles().to_vec();
    for (k, (p, &m)) in poles.iter_mut().zip(mode).enumerate() {
        let error = || ProtectedTrimModeError::InexactControlEdit { pole: k };
        let delta = mul(amplitude, m).ok_or_else(error)?;
        let z = add(p[2], delta).ok_or_else(error)?;
        // Check actual stored XYZ delta, not a desired unrounded delta.
        if sub(z, p[2]) != Some(delta) {
            return Err(error());
        }
        p[2] = z;
    }
    Ok(Surface::new(
        old.axes().0.clone(),
        old.axes().1.clone(),
        poles,
        old.weights().to_vec(),
    )?)
}
/// A stored candidate must be exactly one quantized scalar multiple of
/// the analytic mode relative to its immutable original net. This
/// also verifies cumulative commits and undo/redo against original
/// trim identities, without storing a second mutable history.
fn stored_ticks(old: &Surface, new: &Surface, mode: &[f64]) -> R<i64> {
    if !mode_surface(old)
        || old.axes() != new.axes()
        || old.weights() != new.weights()
        || old.poles().len() != mode.len()
    {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    let mut amplitude = None;
    for ((a, b), &m) in old.poles().iter().zip(new.poles()).zip(mode) {
        if a[..2] != b[..2] {
            return Err(ProtectedTrimModeError::UnprovedStoredMode);
        }
        let d = sub(b[2], a[2]).ok_or(ProtectedTrimModeError::UnprovedStoredMode)?;
        if m == 0. {
            if d != 0. {
                return Err(ProtectedTrimModeError::UnprovedStoredMode);
            }
        } else if amplitude.is_none() {
            amplitude = Some(div(d, m).ok_or(ProtectedTrimModeError::UnprovedStoredMode)?);
        }
        if let Some(a0) = amplitude {
            if mul(a0, m) != Some(d) {
                return Err(ProtectedTrimModeError::UnprovedStoredMode);
            }
        }
    }
    let a = amplitude.ok_or(ProtectedTrimModeError::UnprovedStoredMode)?;
    let ticks = div(a, QUANTUM).ok_or(ProtectedTrimModeError::UnprovedStoredMode)?;
    if !ticks.is_finite() || ticks.abs() > 1024000. || ticks.fract() != 0. {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    Ok(ticks as i64)
}
pub(super) fn rebuild_protected_trim_panels(
    original: &[NativeTrimmedPhotonPanel],
    surfaces: &[Surface],
    source_id: &str,
) -> R<Vec<NativeTrimmedPhotonPanel>> {
    if original.len() != surfaces.len() {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    let (index, _) = validate_mode_source(original, source_id)?;
    let mode = protected_trim_mode_coefficients();
    let mut panels = Vec::with_capacity(original.len());
    for (i, (p, s)) in original.iter().zip(surfaces).enumerate() {
        if i == index {
            stored_ticks(p.region.surface(), s, &mode)?;
        } else if p.region.surface() != s {
            return Err(ProtectedTrimModeError::UnprovedStoredMode);
        }
        let loops = p.region.loops();
        let region = FreeTrimRegion::new(s.clone(), loops[0].clone(), loops[1..].to_vec())?;
        if region.loops() != loops {
            return Err(ProtectedTrimModeError::UnprovedStoredMode);
        }
        panels.push(NativeTrimmedPhotonPanel {
            source_id: p.source_id.clone(),
            region,
        });
    }
    Ok(panels)
}
struct Sample {
    panel: usize,
    target: ProjectedTarget,
    weight: f64,
}
fn objective(
    s: &[Surface],
    targets: &[Sample],
    index: usize,
    mode: &[f64],
    derivative: bool,
) -> R<(f64, f64, f64)> {
    let mut value = 0.;
    let mut grad = 0.;
    let mut hessian = 0.;
    let vars = if derivative {
        mode.iter()
            .enumerate()
            .filter(|(_, m)| **m != 0.)
            .map(|(pole_index, _)| PoleVariable {
                pole_index,
                axis: 2,
                max_displacement_mm: 1.,
            })
            .collect::<Vec<_>>()
    } else {
        vec![]
    };
    for t in targets {
        let r = residual(&s[t.panel], &t.target)?;
        value += t.weight * dot4(r, r);
        if derivative && t.panel == index {
            let col = columns(&s[index], &t.target, &vars)?;
            let mut j = [0.; 4];
            for (v, c) in vars.iter().zip(col) {
                for k in 0..4 {
                    j[k] += mode[v.pole_index] * c[k];
                }
            }
            grad += t.weight * dot4(r, j);
            hessian += t.weight * dot4(j, j);
        }
    }
    if ![value, grad, hessian].iter().all(|x| x.is_finite()) {
        return Err(ProtectedTrimModeError::NoFeasibleImprovement);
    }
    Ok((value, grad, hessian))
}
/// Exact constrained one-dimensional inverse. The original selected
/// native UVs come only from calibrated trimmed ray hits. Optimize one
/// physical Z mode with analytic native optical columns and quantized
/// monotonic backtracking, then re-raycast and enforce all trim identities
/// and full native boundary/seam/first-jet proof before any proposal.
pub fn preview_protected_trim_mode(
    panels: &[NativeTrimmedPhotonPanel],
    seams: &[Seam],
    req: &CameraStrokeRequest,
    options: &ProtectedTrimModeOptions,
) -> R<ProtectedTrimModePreview> {
    let (index, count) = validate_mode_source(panels, &options.source_id)?;
    if !(QUANTUM..=1000.).contains(&options.max_amplitude_mm) || options.hardpoints.len() > 256 {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    for &uv in &options.hardpoints {
        if !mode_zero(uv) {
            return Err(ProtectedTrimModeError::UnprotectedHardpoint { uv });
        }
    }
    for seam in seams {
        if (seam.a.patch == index || seam.b.patch == index) && seam.order > 1 {
            return Err(ProtectedTrimModeError::UnsupportedSeamOrder { order: seam.order });
        }
    }
    let original = panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    validate_graph(&original, seams)?;
    validate_stroke_inputs(
        &original,
        req,
        &vec![
            CameraStrokeControls {
                variables: vec![],
                hardpoints: vec![]
            };
            panels.len()
        ],
    )?;
    let pixels = req.samples.iter().map(|s| s.pixel).collect::<Vec<_>>();
    let original_hits = map_trimmed_camera_stroke(&req.camera, panels, &pixels)?;
    if !original_hits.iter().any(|h| h.selected.hit.panel == index) {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    let raw = original_hits
        .iter()
        .map(|h| h.selected.hit)
        .collect::<Vec<_>>();
    let screen_before = screen_rms(&original, req, &raw)?;
    let max_weight = req.samples.iter().map(|s| s.weight).fold(0., f64::max);
    let scaled = req
        .samples
        .iter()
        .map(|s| s.weight / max_weight)
        .collect::<Vec<_>>();
    let total = scaled.iter().sum::<f64>();
    let mut targets = Vec::with_capacity(raw.len());
    for (i, h) in raw.iter().enumerate() {
        let weight = scaled[i] / total;
        if !weight.is_finite() || weight <= 0. {
            return Err(ProtectedTrimModeError::InvalidRequest);
        }
        targets.push(Sample {
            panel: h.panel,
            target: weighted_target(req, i, h, weight)?,
            weight,
        });
    }
    let mode = protected_trim_mode_coefficients();
    if mode.len() != original[index].poles().len()
        || mode.iter().any(|x| !x.is_finite() || x.abs() > 1.)
    {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    let (before, _, _) = objective(&original, &targets, index, &mode, false)?;
    let mut current = original.clone();
    let mut cost = before;
    let max_ticks = (options.max_amplitude_mm / QUANTUM).floor() as i64;
    let mut ticks = 0_i64;
    let mut steps = 0;
    let mut exact_refusal = None;
    let mut tried_exact = false;
    for _ in 0..32 {
        let (_, g, h) = objective(&current, &targets, index, &mode, true)?;
        if h <= 1e-24 || g.abs() <= 1e-20 {
            break;
        }
        let proposed = (-g / h / QUANTUM).clamp(-2. * max_ticks as f64, 2. * max_ticks as f64);
        if !proposed.is_finite() {
            return Err(ProtectedTrimModeError::NoFeasibleImprovement);
        }
        let mut step = proposed;
        let mut accepted = false;
        for _ in 0..16 {
            let next = (ticks as f64 + step)
                .round()
                .clamp(-max_ticks as f64, max_ticks as f64) as i64;
            if next == ticks {
                break;
            }
            match exact_candidate(&original[index], &mode, next) {
                Ok(surface) => {
                    tried_exact = true;
                    let mut candidate = current.clone();
                    candidate[index] = surface;
                    if let Ok((trial, _, _)) = objective(&candidate, &targets, index, &mode, false)
                    {
                        if trial < cost {
                            current = candidate;
                            ticks = next;
                            cost = trial;
                            steps += 1;
                            accepted = true;
                            break;
                        }
                    }
                }
                Err(e @ ProtectedTrimModeError::InexactControlEdit { .. }) => {
                    exact_refusal = Some(e);
                }
                Err(e) => return Err(e),
            }
            step *= 0.5;
        }
        if !accepted || cost.sqrt() <= 1e-12 {
            break;
        }
    }
    if ticks == 0 || steps == 0 || cost >= before {
        return Err(if tried_exact {
            ProtectedTrimModeError::NoFeasibleImprovement
        } else {
            exact_refusal.unwrap_or(ProtectedTrimModeError::NoFeasibleImprovement)
        });
    }
    if stored_ticks(&original[index], &current[index], &mode)? != ticks {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    validate_graph(&current, seams)?;
    for s in &current {
        check_sampled_regularity(s)?;
    }
    let seams_after = coupled_seam_report(&current, seams)?;
    let mut max_hardpoint_gap_mm = 0.0_f64;
    for &uv in &options.hardpoints {
        let a = original[index].jet_ordered(uv[0], uv[1], 0)?[0][0];
        let b = current[index].jet_ordered(uv[0], uv[1], 0)?[0][0];
        max_hardpoint_gap_mm =
            max_hardpoint_gap_mm.max((a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2]));
    }
    if max_hardpoint_gap_mm > 1e-8 {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    let candidate_panels = rebuild_protected_trim_panels(panels, &current, &options.source_id)?;
    let candidate_hits = map_trimmed_camera_stroke(&req.camera, &candidate_panels, &pixels)?;
    let mut max_drift = 0.0_f64;
    for (i, (a, b)) in original_hits.iter().zip(&candidate_hits).enumerate() {
        if a.selected.source_id != b.selected.source_id
            || a.skipped_foreground
                .iter()
                .map(|h| &h.source_id)
                .ne(b.skipped_foreground.iter().map(|h| &h.source_id))
        {
            return Err(ProtectedTrimModeError::VisibilityChanged { sample: i });
        }
        let h = a.selected.hit;
        let p = current[h.panel].jet_ordered(h.native_uv[0], h.native_uv[1], 0)?[0][0];
        let pixel = req.camera.project(p)?.pixel;
        let drift = (pixel[0] - pixels[i][0]).hypot(pixel[1] - pixels[i][1]);
        if !drift.is_finite() || drift > req.max_material_drift_px {
            return Err(CameraStrokeError::Drift {
                sample: i,
                gap_px: drift,
                limit_px: req.max_material_drift_px,
            }
            .into());
        }
        max_drift = max_drift.max(drift);
    }
    let hits = candidate_hits
        .iter()
        .map(|h| h.selected.hit)
        .collect::<Vec<_>>();
    let screen_after = screen_rms(&current, req, &hits)?;
    if !required_improvement(screen_before, screen_after, req.min_screen_rms_reduction) {
        return Err(CameraStrokeError::InsufficientImprovement {
            before: screen_before,
            after: screen_after,
            required_reduction: req.min_screen_rms_reduction,
        }
        .into());
    }
    let mut changed = 0;
    let mut max_pole_displacement_mm = 0.0_f64;
    for (a, b) in original[index].poles().iter().zip(current[index].poles()) {
        let gap = (a[2] - b[2]).abs();
        if gap > 0. {
            changed += 1;
        }
        max_pole_displacement_mm = max_pole_displacement_mm.max(gap);
    }
    Ok(ProtectedTrimModePreview {
        candidate_panels,
        original_hits,
        candidate_hits,
        proof: ProtectedTrimModeProof {
            source_id: options.source_id.clone(),
            degree: [U, V],
            conic_zero_homogeneous_coefficients: count,
            protected_derivative_order: 1,
            protected_iso_u: 0.125,
            amplitude_mm: ticks as f64 * QUANTUM,
            quantum_mm: QUANTUM,
            changed_poles: changed,
            max_pole_displacement_mm,
            protected_hardpoint_count: options.hardpoints.len(),
        },
        fixed_uv_rms_before: before.sqrt(),
        fixed_uv_rms_after: cost.sqrt(),
        screen_rms_before: screen_before,
        screen_rms_after: screen_after,
        max_material_drift_px: max_drift,
        max_hardpoint_gap_mm,
        seams_after,
        accepted_steps: steps,
    })
}

/// Exact even and odd protected conic Z basis coefficients in V-major order.
/// Each vector is degree 10×9; both have whole-perimeter, conic and
/// U=1/8 first-jet zero factors.
pub fn protected_trim_multi_mode_coefficients() -> [Vec<f64>; 2] {
    let mut p = Polynomial::from([((0, 0), 1)]);
    let q = Polynomial::from([
        ((2, 0), 16),
        ((1, 0), -16),
        ((0, 2), 16),
        ((0, 1), -16),
        ((0, 0), 7),
    ]);
    for f in [
        Polynomial::from([((2, 0), 1), ((3, 0), -2), ((4, 0), 1)]),
        Polynomial::from([((0, 2), 1), ((0, 3), -2), ((0, 4), 1)]),
        q.clone(),
        q,
        Polynomial::from([((2, 0), 64), ((1, 0), -16), ((0, 0), 1)]),
    ] {
        p = polynomial_product(&p, &f);
    }
    let odd = polynomial_product(&p, &Polynomial::from([((0, 1), 2), ((0, 0), -1)]));
    [p, odd].map(|p| {
        let mut mode = Vec::with_capacity((U + 1) * (9 + 1));
        for j in 0..=9 {
            for i in 0..=U {
                let b = p
                    .iter()
                    .filter(|((a, b), _)| *a <= i && *b <= j)
                    .map(|(&(a, b), &c)| {
                        c * (LU / choose(U, a)) * (252 / choose(9, b)) * choose(i, a) * choose(j, b)
                    })
                    .sum::<i64>();
                mode.push(b as f64 / SCALE);
            }
        }
        mode
    })
}
fn multi_surface(s: &Surface) -> bool {
    let (u, v) = s.axes();
    u.degree() == U
        && v.degree() == 9
        && u.pole_count() == U + 1
        && v.pole_count() == 9 + 1
        && [u, v].iter().all(|a| {
            a.domain() == [0., 1.]
                && a.knots()[..=a.degree()].iter().all(|x| *x == 0.)
                && a.knots()[a.degree() + 1..].iter().all(|x| *x == 1.)
        })
        && s.weights().iter().all(|w| *w == 1.)
}
pub(super) fn validate_multi_source(
    panels: &[NativeTrimmedPhotonPanel],
    source_id: &str,
) -> R<(usize, usize)> {
    validate_trimmed_panels(panels)?;
    let index = source_index(panels, source_id)?;
    let p = &panels[index];
    if !multi_surface(p.region.surface()) {
        return Err(ProtectedTrimModeError::UnsupportedSurface {
            source_id: source_id.into(),
        });
    }
    let count = conic_zero_coefficients(&p.region).ok_or_else(|| {
        ProtectedTrimModeError::UnsupportedConic {
            source_id: source_id.into(),
        }
    })?;
    Ok((index, count))
}
fn multi_exact_candidate(old: &Surface, mode: &[Vec<f64>; 2], ticks: [i64; 2]) -> R<Surface> {
    let amplitude = ticks.map(|x| x as f64 * QUANTUM);
    let mut poles = old.poles().to_vec();
    for (k, p) in poles.iter_mut().enumerate() {
        let error = || ProtectedTrimModeError::InexactControlEdit { pole: k };
        let delta = multi_delta([mode[0][k], mode[1][k]], amplitude).ok_or_else(error)?;
        let z = add(p[2], delta).ok_or_else(error)?;
        // Check actual stored XYZ delta, not a desired unrounded delta.
        if sub(z, p[2]) != Some(delta) {
            return Err(error());
        }
        p[2] = z;
    }
    Ok(Surface::new(
        old.axes().0.clone(),
        old.axes().1.clone(),
        poles,
        old.weights().to_vec(),
    )?)
}
pub(super) fn rebuild_multi_panels(
    original: &[NativeTrimmedPhotonPanel],
    surfaces: &[Surface],
    source_id: &str,
) -> R<Vec<NativeTrimmedPhotonPanel>> {
    if original.len() != surfaces.len() {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    let (index, _) = validate_multi_source(original, source_id)?;
    let mode = protected_trim_multi_mode_coefficients();
    let mut panels = Vec::with_capacity(original.len());
    for (i, (p, s)) in original.iter().zip(surfaces).enumerate() {
        if i == index {
            multi_stored_ticks(p.region.surface(), s, &mode)?;
        } else if p.region.surface() != s {
            return Err(ProtectedTrimModeError::UnprovedStoredMode);
        }
        let loops = p.region.loops();
        let region = FreeTrimRegion::new(s.clone(), loops[0].clone(), loops[1..].to_vec())?;
        if region.loops() != loops {
            return Err(ProtectedTrimModeError::UnprovedStoredMode);
        }
        panels.push(NativeTrimmedPhotonPanel {
            source_id: p.source_id.clone(),
            region,
        });
    }
    Ok(panels)
}

fn multi_delta(m: [f64; 2], a: [f64; 2]) -> Option<f64> {
    add(mul(a[0], m[0])?, mul(a[1], m[1])?)
}
fn multi_stored_ticks(old: &Surface, new: &Surface, m: &[Vec<f64>; 2]) -> R<[i64; 2]> {
    let error = ProtectedTrimModeError::UnprovedStoredMode;
    if !multi_surface(old)
        || old.axes() != new.axes()
        || old.weights() != new.weights()
        || m.iter().any(|a| a.len() != old.poles().len())
    {
        return Err(error);
    }
    // Recover both amplitudes exactly using the even/odd mirrored pair.
    let k = (0..55)
        .find(|&i| m[0][i] != 0. && m[1][i] != 0.)
        .ok_or(error.clone())?;
    let l = (9 - k / 11) * 11 + k % 11;
    if m[0][k] != m[0][l] || m[1][k] != -m[1][l] {
        return Err(error);
    }
    let d = sub(new.poles()[k][2], old.poles()[k][2]).ok_or(error.clone())?;
    let e = sub(new.poles()[l][2], old.poles()[l][2]).ok_or(error.clone())?;
    let a = [
        div(add(d, e).ok_or(error.clone())?, 2. * m[0][k]),
        div(sub(d, e).ok_or(error.clone())?, 2. * m[1][k]),
    ];
    let a = [a[0].ok_or(error.clone())?, a[1].ok_or(error.clone())?];
    let mut ticks = [0; 2];
    for i in 0..2 {
        let t = div(a[i], QUANTUM).ok_or(error.clone())?;
        if !t.is_finite() || t.fract() != 0. || t.abs() > 1024000. {
            return Err(error);
        }
        ticks[i] = t as i64;
    }
    for (k, (x, y)) in old.poles().iter().zip(new.poles()).enumerate() {
        let actual = sub(y[2], x[2]).ok_or(error.clone())?;
        if x[..2] != y[..2] || multi_delta([m[0][k], m[1][k]], a) != Some(actual) {
            return Err(error);
        }
    }
    Ok(ticks)
}
#[derive(Clone, Debug, PartialEq)]
pub struct ProtectedTrimMultiModeView {
    pub audit: super::MultiViewOpticalAudit,
    pub original_hits: Vec<TrimmedCameraHit>,
    pub candidate_hits: Vec<TrimmedCameraHit>,
}
#[derive(Clone, Debug, PartialEq)]
pub struct ProtectedTrimMultiModePreview {
    pub candidate_panels: Vec<NativeTrimmedPhotonPanel>,
    pub views: Vec<ProtectedTrimMultiModeView>,
    pub amplitudes_mm: [f64; 2],
    pub normal_matrix_rank: usize,
    pub conic_zero_homogeneous_coefficients: usize,
    pub changed_poles: usize,
    pub max_pole_displacement_mm: f64,
    pub max_hardpoint_gap_mm: f64,
    pub seams_after: Vec<[f64; 4]>,
    pub accepted_steps: usize,
    pub fixed_uv_rms_before: f64,
    pub fixed_uv_rms_after: f64,
}
fn multi_objective(
    s: &[Surface],
    targets: &[Sample],
    index: usize,
    m: &[Vec<f64>; 2],
    derivative: bool,
) -> R<(f64, [f64; 2], [[f64; 2]; 2])> {
    let vars = (0..m[0].len())
        .filter(|&k| derivative && (m[0][k] != 0. || m[1][k] != 0.))
        .map(|pole_index| PoleVariable {
            pole_index,
            axis: 2,
            max_displacement_mm: 1.,
        })
        .collect::<Vec<_>>();
    let mut cost = 0.;
    let mut g = [0.; 2];
    let mut h = [[0.; 2]; 2];
    for t in targets {
        let r = residual(&s[t.panel], &t.target)?;
        cost += t.weight * dot4(r, r);
        if derivative && t.panel == index {
            let mut j = [[0.; 4]; 2];
            for (var, c) in vars.iter().zip(columns(&s[index], &t.target, &vars)?) {
                for a in 0..2 {
                    for (k, v) in c.iter().enumerate() {
                        j[a][k] += m[a][var.pole_index] * v;
                    }
                }
            }
            for a in 0..2 {
                g[a] += t.weight * dot4(r, j[a]);
                for b in 0..2 {
                    h[a][b] += t.weight * dot4(j[a], j[b]);
                }
            }
        }
    }
    if !cost.is_finite() || g.iter().chain(h.iter().flatten()).any(|x| !x.is_finite()) {
        return Err(ProtectedTrimModeError::NoFeasibleImprovement);
    }
    Ok((cost, g, h))
}
fn multi_normalize(w: &[f64]) -> R<Vec<f64>> {
    if w.is_empty() || w.iter().any(|x| !x.is_finite() || *x <= 0.) {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    let max = w.iter().copied().fold(0., f64::max);
    let scaled = w.iter().map(|x| x / max).collect::<Vec<_>>();
    let sum = scaled.iter().sum::<f64>();
    let out = scaled.iter().map(|x| x / sum).collect::<Vec<_>>();
    if out.iter().any(|x| !x.is_finite() || *x <= 0.) {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    Ok(out)
}
/// Joint rank-two quantized native inverse across 2–4 calibrated views.
/// Every view independently re-raycasts and passes strict optical and
/// material identity requirements. No sequential or sacrificed view.
pub fn preview_protected_trim_multi_mode(
    panels: &[NativeTrimmedPhotonPanel],
    seams: &[Seam],
    views: &[super::CameraStrokeView],
    options: &ProtectedTrimModeOptions,
) -> R<ProtectedTrimMultiModePreview> {
    let (index, count) = validate_multi_source(panels, &options.source_id)?;
    if !(2..=4).contains(&views.len())
        || views.iter().map(|v| v.stroke.samples.len()).sum::<usize>() > 256
        || !(QUANTUM..=1000.).contains(&options.max_amplitude_mm)
        || options.hardpoints.len() > 256
    {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    let mut ids = std::collections::BTreeSet::new();
    for v in views {
        if v.view_id.is_empty() || v.view_id.len() > 128 || !ids.insert(&v.view_id) {
            return Err(ProtectedTrimModeError::InvalidRequest);
        }
    }
    for &uv in &options.hardpoints {
        if !mode_zero(uv) {
            return Err(ProtectedTrimModeError::UnprotectedHardpoint { uv });
        }
    }
    for seam in seams {
        if (seam.a.patch == index || seam.b.patch == index) && seam.order > 1 {
            return Err(ProtectedTrimModeError::UnsupportedSeamOrder { order: seam.order });
        }
    }
    let original = panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    validate_graph(&original, seams)?;
    let vw = multi_normalize(&views.iter().map(|v| v.view_weight).collect::<Vec<_>>())?;
    let mut targets = vec![];
    let mut prepared = vec![];
    for (v, &w) in views.iter().zip(&vw) {
        let req = &v.stroke;
        validate_stroke_inputs(
            &original,
            req,
            &vec![
                CameraStrokeControls {
                    variables: vec![],
                    hardpoints: vec![]
                };
                panels.len()
            ],
        )?;
        let pixels = req.samples.iter().map(|s| s.pixel).collect::<Vec<_>>();
        let hits = map_trimmed_camera_stroke(&req.camera, panels, &pixels)?;
        let raw = hits.iter().map(|h| h.selected.hit).collect::<Vec<_>>();
        let before = screen_rms(&original, req, &raw)?;
        let sw = multi_normalize(&req.samples.iter().map(|s| s.weight).collect::<Vec<_>>())?;
        for (i, (h, weight)) in raw.iter().zip(sw).enumerate() {
            let weight = weight * w;
            if !weight.is_finite() || weight <= 0. {
                return Err(ProtectedTrimModeError::InvalidRequest);
            }
            targets.push(Sample {
                panel: h.panel,
                target: weighted_target(req, i, h, weight)?,
                weight,
            });
        }
        prepared.push((pixels, hits, before));
    }
    let m = protected_trim_multi_mode_coefficients();
    let (before, _, _) = multi_objective(&original, &targets, index, &m, false)?;
    let mut current = original.clone();
    let mut cost = before;
    let max = (options.max_amplitude_mm / QUANTUM).floor();
    let mut ticks = [0_i64; 2];
    let mut steps = 0;
    let mut tried_exact = false;
    let mut exact_refusal = None;
    for _ in 0..32 {
        let (_, g, h) = multi_objective(&current, &targets, index, &m, true)?;
        let det = h[0][0] * h[1][1] - h[0][1] * h[1][0];
        if h[0][0] <= 1e-24 || h[1][1] <= 1e-24 || det <= 1e-10 * h[0][0] * h[1][1] {
            return Err(ProtectedTrimModeError::RankDeficient);
        }
        let mut step = [
            (-g[0] * h[1][1] + g[1] * h[0][1]) / det / QUANTUM,
            (-g[1] * h[0][0] + g[0] * h[1][0]) / det / QUANTUM,
        ]
        .map(|x| x.clamp(-2. * max, 2. * max));
        if step.iter().any(|x| !x.is_finite()) {
            return Err(ProtectedTrimModeError::NoFeasibleImprovement);
        }
        let mut accepted = false;
        for _ in 0..16 {
            let next = std::array::from_fn(|i| {
                (ticks[i] as f64 + step[i]).round().clamp(-max, max) as i64
            });
            if next == ticks {
                break;
            }
            match multi_exact_candidate(&original[index], &m, next) {
                Ok(s) => {
                    tried_exact = true;
                    let mut c = current.clone();
                    c[index] = s;
                    if let Ok((trial, _, _)) = multi_objective(&c, &targets, index, &m, false) {
                        if trial < cost {
                            current = c;
                            ticks = next;
                            cost = trial;
                            steps += 1;
                            accepted = true;
                            break;
                        }
                    }
                }
                Err(e @ ProtectedTrimModeError::InexactControlEdit { .. }) => {
                    exact_refusal = Some(e)
                }
                Err(e) => return Err(e),
            }
            step = step.map(|x| x * 0.5);
        }
        if !accepted || cost.sqrt() <= 1e-12 {
            break;
        }
    }
    if ticks == [0, 0] || steps == 0 || cost >= before {
        return Err(if tried_exact {
            ProtectedTrimModeError::NoFeasibleImprovement
        } else {
            exact_refusal.unwrap_or(ProtectedTrimModeError::NoFeasibleImprovement)
        });
    }
    if multi_stored_ticks(&original[index], &current[index], &m)? != ticks {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    validate_graph(&current, seams)?;
    for s in &current {
        check_sampled_regularity(s)?;
    }
    let seams_after = coupled_seam_report(&current, seams)?;
    let mut max_hardpoint_gap_mm = 0.0_f64;
    for &uv in &options.hardpoints {
        let a = original[index].jet_ordered(uv[0], uv[1], 0)?[0][0];
        let b = current[index].jet_ordered(uv[0], uv[1], 0)?[0][0];
        max_hardpoint_gap_mm =
            max_hardpoint_gap_mm.max((a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2]));
    }
    if max_hardpoint_gap_mm > 1e-8 {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    let candidate_panels = rebuild_multi_panels(panels, &current, &options.source_id)?;
    let mut reports = vec![];
    for ((view, &w), (pixels, original_hits, before)) in views.iter().zip(&vw).zip(prepared) {
        let req = &view.stroke;
        let candidate_hits = map_trimmed_camera_stroke(&req.camera, &candidate_panels, &pixels)?;
        let mut drift = 0.0_f64;
        for (i, (a, b)) in original_hits.iter().zip(&candidate_hits).enumerate() {
            if a.selected.source_id != b.selected.source_id
                || a.skipped_foreground
                    .iter()
                    .map(|h| &h.source_id)
                    .ne(b.skipped_foreground.iter().map(|h| &h.source_id))
            {
                return Err(ProtectedTrimModeError::VisibilityChanged { sample: i });
            }
            let h = a.selected.hit;
            let p = current[h.panel].jet_ordered(h.native_uv[0], h.native_uv[1], 0)?[0][0];
            let px = req.camera.project(p)?.pixel;
            let d = (px[0] - pixels[i][0]).hypot(px[1] - pixels[i][1]);
            if !d.is_finite() || d > req.max_material_drift_px {
                return Err(CameraStrokeError::Drift {
                    sample: i,
                    gap_px: d,
                    limit_px: req.max_material_drift_px,
                }
                .into());
            }
            drift = drift.max(d);
        }
        let raw = candidate_hits
            .iter()
            .map(|h| h.selected.hit)
            .collect::<Vec<_>>();
        let after = screen_rms(&current, req, &raw)?;
        reports.push(ProtectedTrimMultiModeView {
            audit: super::MultiViewOpticalAudit {
                view_id: view.view_id.clone(),
                normalized_view_weight: w,
                screen_rms_before: before,
                screen_rms_after: after,
                required_rms_reduction: req.min_screen_rms_reduction,
                max_material_drift_px: drift,
                material_drift_limit_px: req.max_material_drift_px,
                optical_accepted: required_improvement(before, after, req.min_screen_rms_reduction),
            },
            original_hits,
            candidate_hits,
        });
    }
    if reports.iter().any(|r| !r.audit.optical_accepted) {
        return Err(ProtectedTrimModeError::ConflictingViews {
            audits: reports.into_iter().map(|r| r.audit).collect(),
        });
    }
    let gaps = original[index]
        .poles()
        .iter()
        .zip(current[index].poles())
        .map(|(a, b)| (a[2] - b[2]).abs())
        .collect::<Vec<_>>();
    Ok(ProtectedTrimMultiModePreview {
        candidate_panels,
        views: reports,
        amplitudes_mm: ticks.map(|x| x as f64 * QUANTUM),
        normal_matrix_rank: 2,
        conic_zero_homogeneous_coefficients: count,
        changed_poles: gaps.iter().filter(|x| **x > 0.).count(),
        max_pole_displacement_mm: gaps.into_iter().fold(0., f64::max),
        max_hardpoint_gap_mm,
        seams_after,
        accepted_steps: steps,
        fixed_uv_rms_before: before.sqrt(),
        fixed_uv_rms_after: cost.sqrt(),
    })
}

/// Exact degree 12×12 protected mode, with both disjoint original
/// conic implicit factors squared, and squared rectangular perimeter.
pub fn protected_double_trim_mode_coefficients() -> Vec<f64> {
    let circle = |c: i64| {
        Polynomial::from([
            ((2, 0), 64),
            ((1, 0), -16 * c),
            ((0, 2), 64),
            ((0, 1), -64),
            ((0, 0), c * c + 15),
        ])
    };
    let mut p = Polynomial::from([((0, 0), 1)]);
    for f in [
        Polynomial::from([((2, 0), 1), ((3, 0), -2), ((4, 0), 1)]),
        Polynomial::from([((0, 2), 1), ((0, 3), -2), ((0, 4), 1)]),
        circle(2),
        circle(2),
        circle(6),
        circle(6),
    ] {
        p = polynomial_product(&p, &f);
    }
    let mut mode = Vec::with_capacity(169);
    for j in 0..=12 {
        for i in 0..=12 {
            // C(12,k) divides LCM 27720. The exact numerator requires
            // i128 for intermediate products; final coefficients < 2^40.
            let b = p
                .iter()
                .filter(|((a, b), _)| *a <= i && *b <= j)
                .map(|(&(a, b), &c)| {
                    i128::from(c)
                        * i128::from(27720 / choose(12, a))
                        * i128::from(27720 / choose(12, b))
                        * i128::from(choose(i, a))
                        * i128::from(choose(j, b))
                })
                .sum::<i128>();
            assert!(b.abs() < (1_i128 << 40));
            mode.push(b as f64 / 1099511627776.);
        }
    }
    mode
}
fn double_outer_rectangle(region: &FreeTrimRegion) -> bool {
    let [outer, _, _] = region.loops() else {
        return false;
    };
    if outer.len() != 4 {
        return false;
    }
    let corners = [[0., 0.], [1., 0.], [1., 1.], [0., 1.]];
    let mut seen = [false; 4];
    for a in outer {
        if a.axis().degree() != 1 || a.poles().len() != 2 {
            return false;
        }
        let p = a.poles();
        let Some(i) = corners.iter().position(|x| *x == p[0]) else {
            return false;
        };
        let Some(j) = corners.iter().position(|x| *x == p[1]) else {
            return false;
        };
        if seen[i] || !((i + 1) % 4 == j || (j + 1) % 4 == i) {
            return false;
        }
        seen[i] = true;
    }
    seen.into_iter().all(|b| b)
}
fn double_circle_zero_coefficients(hole: &[crate::trim::UvCurve], center: f64) -> Option<usize> {
    if hole.len() != 4 {
        return None;
    }
    let mut count = 0;
    for arc in hole {
        if arc.axis().degree() != 2 || arc.poles().len() != 3 {
            return None;
        }
        let [a, b] = arc.axis().domain();
        if arc.axis().knots() != [a, a, a, b, b, b] {
            return None;
        }
        let mut h = [[0.; 3]; 3];
        for (i, (p, &w)) in arc.poles().iter().zip(arc.weights()).enumerate() {
            h[i] = [
                mul(sub(mul(8., p[0])?, center)?, w)?,
                mul(sub(mul(8., p[1])?, 4.)?, w)?,
                w,
            ];
        }
        for k in 0..=4 {
            let mut sum = 0.;
            for i in 0..=2 {
                if k < i || k - i > 2 {
                    continue;
                }
                let j = k - i;
                let q = sub(
                    add(mul(h[i][0], h[j][0])?, mul(h[i][1], h[j][1])?)?,
                    mul(h[i][2], h[j][2])?,
                )?;
                let weighted = mul(q, (choose(2, i) * choose(2, j)) as f64)?;
                sum = add(sum, weighted)?;
            }
            if sum != 0. {
                return None;
            }
            count += 1;
        }
    }
    Some(count)
}
fn double_conic_counts(region: &FreeTrimRegion) -> Option<[(usize, usize); 2]> {
    if !double_outer_rectangle(region) {
        return None;
    }
    let loops = region.loops();
    for ordering in [[1, 2], [2, 1]] {
        if let (Some(left), Some(right)) = (
            double_circle_zero_coefficients(&loops[ordering[0]], 2.),
            double_circle_zero_coefficients(&loops[ordering[1]], 6.),
        ) {
            return Some([(ordering[0], left), (ordering[1], right)]);
        }
    }
    None
}
fn double_surface(s: &Surface) -> bool {
    let (u, v) = s.axes();
    u.degree() == 12
        && v.degree() == 12
        && u.pole_count() == 12 + 1
        && v.pole_count() == 12 + 1
        && [u, v].iter().all(|a| {
            a.domain() == [0., 1.]
                && a.knots()[..=a.degree()].iter().all(|x| *x == 0.)
                && a.knots()[a.degree() + 1..].iter().all(|x| *x == 1.)
        })
        && s.weights().iter().all(|w| *w == 1.)
}
fn double_mode_zero(uv: [f64; 2]) -> bool {
    let [u, v] = uv;
    if !(0. ..=1.).contains(&u) || !(0. ..=1.).contains(&v) {
        return false;
    }
    if u == 0. || u == 1. || v == 0. || v == 1. {
        return true;
    }
    [2., 6.].into_iter().any(|center| {
        let value = || {
            let a = sub(mul(8., u)?, center)?;
            let b = sub(mul(8., v)?, 4.)?;
            sub(add(mul(a, a)?, mul(b, b)?)?, 1.)
        };
        value() == Some(0.)
    })
}
pub(super) fn validate_double_source(
    panels: &[NativeTrimmedPhotonPanel],
    source_id: &str,
) -> R<(usize, [(usize, usize); 2])> {
    validate_trimmed_panels(panels)?;
    let index = source_index(panels, source_id)?;
    let p = &panels[index];
    if !double_surface(p.region.surface()) {
        return Err(ProtectedTrimModeError::UnsupportedSurface {
            source_id: source_id.into(),
        });
    }
    let count =
        double_conic_counts(&p.region).ok_or_else(|| ProtectedTrimModeError::UnsupportedConic {
            source_id: source_id.into(),
        })?;
    Ok((index, count))
}
fn double_stored_ticks(old: &Surface, new: &Surface, mode: &[f64]) -> R<i64> {
    if !double_surface(old)
        || old.axes() != new.axes()
        || old.weights() != new.weights()
        || old.poles().len() != mode.len()
    {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    let mut amplitude = None;
    for ((a, b), &m) in old.poles().iter().zip(new.poles()).zip(mode) {
        if a[..2] != b[..2] {
            return Err(ProtectedTrimModeError::UnprovedStoredMode);
        }
        let d = sub(b[2], a[2]).ok_or(ProtectedTrimModeError::UnprovedStoredMode)?;
        if m == 0. {
            if d != 0. {
                return Err(ProtectedTrimModeError::UnprovedStoredMode);
            }
        } else if amplitude.is_none() {
            amplitude = Some(div(d, m).ok_or(ProtectedTrimModeError::UnprovedStoredMode)?);
        }
        if let Some(a0) = amplitude {
            if mul(a0, m) != Some(d) {
                return Err(ProtectedTrimModeError::UnprovedStoredMode);
            }
        }
    }
    let a = amplitude.ok_or(ProtectedTrimModeError::UnprovedStoredMode)?;
    let ticks = div(a, QUANTUM).ok_or(ProtectedTrimModeError::UnprovedStoredMode)?;
    if !ticks.is_finite() || ticks.abs() > 1024000. || ticks.fract() != 0. {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    Ok(ticks as i64)
}
pub(super) fn rebuild_double_panels(
    original: &[NativeTrimmedPhotonPanel],
    surfaces: &[Surface],
    source_id: &str,
) -> R<Vec<NativeTrimmedPhotonPanel>> {
    if original.len() != surfaces.len() {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    let (index, _) = validate_double_source(original, source_id)?;
    let mode = protected_double_trim_mode_coefficients();
    let mut panels = Vec::with_capacity(original.len());
    for (i, (p, s)) in original.iter().zip(surfaces).enumerate() {
        if i == index {
            double_stored_ticks(p.region.surface(), s, &mode)?;
        } else if p.region.surface() != s {
            return Err(ProtectedTrimModeError::UnprovedStoredMode);
        }
        let loops = p.region.loops();
        let region = FreeTrimRegion::new(s.clone(), loops[0].clone(), loops[1..].to_vec())?;
        if region.loops() != loops {
            return Err(ProtectedTrimModeError::UnprovedStoredMode);
        }
        panels.push(NativeTrimmedPhotonPanel {
            source_id: p.source_id.clone(),
            region,
        });
    }
    Ok(panels)
}
#[derive(Clone, Debug, PartialEq)]
pub struct ProtectedDoubleTrimModePreview {
    pub source_id: String,
    /// Original source ring indices, in left/right exact conic order.
    pub conic_ring_indices: [usize; 2],
    pub candidate_panels: Vec<NativeTrimmedPhotonPanel>,
    pub views: Vec<ProtectedTrimMultiModeView>,
    pub amplitude_mm: f64,
    pub protected_derivative_order: usize,
    pub conic_zero_homogeneous_coefficients: [usize; 2],
    pub changed_poles: usize,
    pub max_pole_displacement_mm: f64,
    pub max_hardpoint_gap_mm: f64,
    pub seams_after: Vec<[f64; 4]>,
    pub accepted_steps: usize,
    pub fixed_uv_rms_before: f64,
    pub fixed_uv_rms_after: f64,
}
/// Joint calibrated optical inverse on one doubly apertured native surface.
pub fn preview_protected_double_trim_mode(
    panels: &[NativeTrimmedPhotonPanel],
    seams: &[Seam],
    views: &[super::CameraStrokeView],
    options: &ProtectedTrimModeOptions,
) -> R<ProtectedDoubleTrimModePreview> {
    let (index, count) = validate_double_source(panels, &options.source_id)?;
    if !(2..=4).contains(&views.len())
        || views.iter().map(|v| v.stroke.samples.len()).sum::<usize>() > 256
        || !(QUANTUM..=1000.).contains(&options.max_amplitude_mm)
        || options.hardpoints.len() > 256
    {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    let mut ids = std::collections::BTreeSet::new();
    for v in views {
        if v.view_id.is_empty() || v.view_id.len() > 128 || !ids.insert(&v.view_id) {
            return Err(ProtectedTrimModeError::InvalidRequest);
        }
    }
    for &uv in &options.hardpoints {
        if !double_mode_zero(uv) {
            return Err(ProtectedTrimModeError::UnprotectedHardpoint { uv });
        }
    }
    for seam in seams {
        if (seam.a.patch == index || seam.b.patch == index) && seam.order > 1 {
            return Err(ProtectedTrimModeError::UnsupportedSeamOrder { order: seam.order });
        }
    }
    let original = panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    validate_graph(&original, seams)?;
    let vw = multi_normalize(&views.iter().map(|v| v.view_weight).collect::<Vec<_>>())?;
    let mut targets = vec![];
    let mut prepared = vec![];
    for (v, &w) in views.iter().zip(&vw) {
        let req = &v.stroke;
        validate_stroke_inputs(
            &original,
            req,
            &vec![
                CameraStrokeControls {
                    variables: vec![],
                    hardpoints: vec![]
                };
                panels.len()
            ],
        )?;
        let pixels = req.samples.iter().map(|s| s.pixel).collect::<Vec<_>>();
        let hits = map_trimmed_camera_stroke(&req.camera, panels, &pixels)?;
        let raw = hits.iter().map(|h| h.selected.hit).collect::<Vec<_>>();
        let before = screen_rms(&original, req, &raw)?;
        let sw = multi_normalize(&req.samples.iter().map(|s| s.weight).collect::<Vec<_>>())?;
        for (i, (h, weight)) in raw.iter().zip(sw).enumerate() {
            let weight = weight * w;
            if !weight.is_finite() || weight <= 0. {
                return Err(ProtectedTrimModeError::InvalidRequest);
            }
            targets.push(Sample {
                panel: h.panel,
                target: weighted_target(req, i, h, weight)?,
                weight,
            });
        }
        prepared.push((pixels, hits, before));
    }
    let m = protected_double_trim_mode_coefficients();
    let (before, _, _) = objective(&original, &targets, index, &m, false)?;
    let mut current = original.clone();
    let mut cost = before;
    let max = (options.max_amplitude_mm / QUANTUM).floor();
    let mut ticks = 0_i64;
    let mut steps = 0;
    let mut exact_refusal = None;
    let mut tried_exact = false;
    for _ in 0..32 {
        let (_, g, h) = objective(&current, &targets, index, &m, true)?;
        if h <= 1e-24 || g.abs() <= 1e-20 {
            break;
        }
        let proposed = (-g / h / QUANTUM).clamp(-2. * max, 2. * max);
        if !proposed.is_finite() {
            return Err(ProtectedTrimModeError::NoFeasibleImprovement);
        }
        let mut step = proposed;
        let mut accepted = false;
        for _ in 0..16 {
            let next = (ticks as f64 + step).round().clamp(-max, max) as i64;
            if next == ticks {
                break;
            }
            match exact_candidate(&original[index], &m, next) {
                Ok(surface) => {
                    tried_exact = true;
                    let mut candidate = current.clone();
                    candidate[index] = surface;
                    if let Ok((trial, _, _)) = objective(&candidate, &targets, index, &m, false) {
                        if trial < cost {
                            current = candidate;
                            ticks = next;
                            cost = trial;
                            steps += 1;
                            accepted = true;
                            break;
                        }
                    }
                }
                Err(e @ ProtectedTrimModeError::InexactControlEdit { .. }) => {
                    exact_refusal = Some(e);
                }
                Err(e) => return Err(e),
            }
            step *= 0.5;
        }
        if !accepted || cost.sqrt() <= 1e-12 {
            break;
        }
    }
    if ticks == 0 || steps == 0 || cost >= before {
        return Err(if tried_exact {
            ProtectedTrimModeError::NoFeasibleImprovement
        } else {
            exact_refusal.unwrap_or(ProtectedTrimModeError::NoFeasibleImprovement)
        });
    }
    if double_stored_ticks(&original[index], &current[index], &m)? != ticks {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    validate_graph(&current, seams)?;
    for s in &current {
        check_sampled_regularity(s)?;
    }
    let seams_after = coupled_seam_report(&current, seams)?;
    let mut max_hardpoint_gap_mm = 0.0_f64;
    for &uv in &options.hardpoints {
        let a = original[index].jet_ordered(uv[0], uv[1], 0)?[0][0];
        let b = current[index].jet_ordered(uv[0], uv[1], 0)?[0][0];
        max_hardpoint_gap_mm =
            max_hardpoint_gap_mm.max((a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2]));
    }
    if max_hardpoint_gap_mm > 1e-8 {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    let candidate_panels = rebuild_double_panels(panels, &current, &options.source_id)?;
    let mut reports = vec![];
    for ((view, &w), (pixels, original_hits, before)) in views.iter().zip(&vw).zip(prepared) {
        let req = &view.stroke;
        let candidate_hits = map_trimmed_camera_stroke(&req.camera, &candidate_panels, &pixels)?;
        let mut drift = 0.0_f64;
        for (i, (a, b)) in original_hits.iter().zip(&candidate_hits).enumerate() {
            if a.selected.source_id != b.selected.source_id
                || a.skipped_foreground
                    .iter()
                    .map(|h| &h.source_id)
                    .ne(b.skipped_foreground.iter().map(|h| &h.source_id))
            {
                return Err(ProtectedTrimModeError::VisibilityChanged { sample: i });
            }
            let h = a.selected.hit;
            let p = current[h.panel].jet_ordered(h.native_uv[0], h.native_uv[1], 0)?[0][0];
            let px = req.camera.project(p)?.pixel;
            let d = (px[0] - pixels[i][0]).hypot(px[1] - pixels[i][1]);
            if !d.is_finite() || d > req.max_material_drift_px {
                return Err(CameraStrokeError::Drift {
                    sample: i,
                    gap_px: d,
                    limit_px: req.max_material_drift_px,
                }
                .into());
            }
            drift = drift.max(d);
        }
        let raw = candidate_hits
            .iter()
            .map(|h| h.selected.hit)
            .collect::<Vec<_>>();
        let after = screen_rms(&current, req, &raw)?;
        reports.push(ProtectedTrimMultiModeView {
            audit: super::MultiViewOpticalAudit {
                view_id: view.view_id.clone(),
                normalized_view_weight: w,
                screen_rms_before: before,
                screen_rms_after: after,
                required_rms_reduction: req.min_screen_rms_reduction,
                max_material_drift_px: drift,
                material_drift_limit_px: req.max_material_drift_px,
                optical_accepted: required_improvement(before, after, req.min_screen_rms_reduction),
            },
            original_hits,
            candidate_hits,
        });
    }
    if reports.iter().any(|r| !r.audit.optical_accepted) {
        return Err(ProtectedTrimModeError::ConflictingViews {
            audits: reports.into_iter().map(|r| r.audit).collect(),
        });
    }
    let gaps = original[index]
        .poles()
        .iter()
        .zip(current[index].poles())
        .map(|(a, b)| (a[2] - b[2]).abs())
        .collect::<Vec<_>>();
    Ok(ProtectedDoubleTrimModePreview {
        source_id: options.source_id.clone(),
        conic_ring_indices: count.map(|x| x.0),
        candidate_panels,
        views: reports,
        amplitude_mm: ticks as f64 * QUANTUM,
        protected_derivative_order: 1,
        conic_zero_homogeneous_coefficients: count.map(|x| x.1),
        changed_poles: gaps.iter().filter(|x| **x > 0.).count(),
        max_pole_displacement_mm: gaps.into_iter().fold(0., f64::max),
        max_hardpoint_gap_mm,
        seams_after,
        accepted_steps: steps,
        fixed_uv_rms_before: before.sqrt(),
        fixed_uv_rms_after: cost.sqrt(),
    })
}

#[derive(Clone, Debug, PartialEq)]
pub struct ProtectedCrossSourceViewAudit {
    pub source_id: String,
    pub view_id: String,
    pub screen_rms_before: f64,
    pub screen_rms_after: f64,
    pub optical_accepted: bool,
}
#[derive(Clone, Debug, PartialEq)]
pub struct ProtectedCrossPanelModePreview {
    pub candidate_panels: Vec<NativeTrimmedPhotonPanel>,
    pub views: Vec<ProtectedTrimMultiModeView>,
    pub source_proofs: [ProtectedTrimModeProof; 2],
    pub source_view_audits: Vec<ProtectedCrossSourceViewAudit>,
    pub shared_seam_indices: Vec<usize>,
    pub normal_matrix_rank: usize,
    pub max_hardpoint_gap_mm: f64,
    pub seams_after: Vec<[f64; 4]>,
    pub accepted_steps: usize,
    pub fixed_uv_rms_before: f64,
    pub fixed_uv_rms_after: f64,
}
pub(super) fn validate_cross_sources(
    panels: &[NativeTrimmedPhotonPanel],
    ids: &[String; 2],
) -> R<([usize; 2], [usize; 2])> {
    if ids[0] == ids[1] {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    let a = validate_mode_source(panels, &ids[0])?;
    let b = validate_mode_source(panels, &ids[1])?;
    Ok(([a.0, b.0], [a.1, b.1]))
}
pub(super) fn rebuild_cross_panels(
    original: &[NativeTrimmedPhotonPanel],
    surfaces: &[Surface],
    ids: &[String; 2],
) -> R<Vec<NativeTrimmedPhotonPanel>> {
    if original.len() != surfaces.len() {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    let (indices, _) = validate_cross_sources(original, ids)?;
    let mode = protected_trim_mode_coefficients();
    original
        .iter()
        .zip(surfaces)
        .enumerate()
        .map(|(i, (p, s))| {
            if indices.contains(&i) {
                stored_ticks(p.region.surface(), s, &mode)?;
            } else if p.region.surface() != s {
                return Err(ProtectedTrimModeError::UnprovedStoredMode);
            }
            let loops = p.region.loops();
            let region = FreeTrimRegion::new(s.clone(), loops[0].clone(), loops[1..].to_vec())?;
            if region.loops() != loops {
                return Err(ProtectedTrimModeError::UnprovedStoredMode);
            }
            Ok(NativeTrimmedPhotonPanel {
                source_id: p.source_id.clone(),
                region,
            })
        })
        .collect()
}
/// One optical edit spanning two distinct original conic-trimmed
/// native panels joined by an admitted shared first-derivative seam.
/// Both complete source trim/perimeter first jets remain exact.
pub fn preview_protected_cross_panel_modes(
    panels: &[NativeTrimmedPhotonPanel],
    seams: &[Seam],
    views: &[super::CameraStrokeView],
    options: &[ProtectedTrimModeOptions; 2],
) -> R<ProtectedCrossPanelModePreview> {
    let source_ids = (*options).clone().map(|o| o.source_id);
    let (indices, counts) = validate_cross_sources(panels, &source_ids)?;
    if !(2..=4).contains(&views.len())
        || views.iter().map(|v| v.stroke.samples.len()).sum::<usize>() > 256
    {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    let mut ids = std::collections::BTreeSet::new();
    for v in views {
        if v.view_id.is_empty() || v.view_id.len() > 128 || !ids.insert(&v.view_id) {
            return Err(ProtectedTrimModeError::InvalidRequest);
        }
    }
    for opt in options {
        if !(QUANTUM..=1000.).contains(&opt.max_amplitude_mm) || opt.hardpoints.len() > 256 {
            return Err(ProtectedTrimModeError::InvalidRequest);
        }
        for &uv in &opt.hardpoints {
            if !mode_zero(uv) {
                return Err(ProtectedTrimModeError::UnprotectedHardpoint { uv });
            }
        }
    }
    let mut shared_seam_indices = vec![];
    for (i, seam) in seams.iter().enumerate() {
        if (indices.contains(&seam.a.patch) || indices.contains(&seam.b.patch)) && seam.order > 1 {
            return Err(ProtectedTrimModeError::UnsupportedSeamOrder { order: seam.order });
        }
        if indices.contains(&seam.a.patch) && indices.contains(&seam.b.patch) && seam.order == 1 {
            shared_seam_indices.push(i);
        }
    }
    if shared_seam_indices.is_empty() {
        return Err(ProtectedTrimModeError::RequiredSharedSeam);
    }
    let original = panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    validate_graph(&original, seams)?;
    let vw = multi_normalize(&views.iter().map(|v| v.view_weight).collect::<Vec<_>>())?;
    let mut ray_inputs = vec![];
    for v in views {
        let req = &v.stroke;
        validate_stroke_inputs(
            &original,
            req,
            &vec![
                CameraStrokeControls {
                    variables: vec![],
                    hardpoints: vec![]
                };
                panels.len()
            ],
        )?;
        let pixels = req.samples.iter().map(|s| s.pixel).collect::<Vec<_>>();
        let hits = map_trimmed_camera_stroke(&req.camera, panels, &pixels)?;
        ray_inputs.push((pixels, hits));
    }
    // Check source visibility before evaluating any optical target on
    // an occluder: an invisible requested source is explicitly refused.
    for (&index, id) in indices.iter().zip(&source_ids) {
        if !ray_inputs
            .iter()
            .any(|(_, hits)| hits.iter().any(|h| h.selected.hit.panel == index))
        {
            return Err(ProtectedTrimModeError::NoVisibleSource {
                source_id: id.clone(),
            });
        }
    }
    if !ray_inputs.iter().any(|(_, hits)| {
        indices
            .iter()
            .all(|i| hits.iter().any(|h| h.selected.hit.panel == *i))
    }) {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    let mut targets = vec![];
    let mut prepared = vec![];
    for ((v, &w), (pixels, hits)) in views.iter().zip(&vw).zip(ray_inputs) {
        let req = &v.stroke;
        let raw = hits.iter().map(|h| h.selected.hit).collect::<Vec<_>>();
        let before = screen_rms(&original, req, &raw)?;
        let sw = multi_normalize(&req.samples.iter().map(|s| s.weight).collect::<Vec<_>>())?;
        for (i, (h, weight)) in raw.iter().zip(sw).enumerate() {
            let weight = weight * w;
            if !weight.is_finite() || weight <= 0. {
                return Err(ProtectedTrimModeError::InvalidRequest);
            }
            targets.push(Sample {
                panel: h.panel,
                target: weighted_target(req, i, h, weight)?,
                weight,
            });
        }
        prepared.push((pixels, hits, before));
    }
    let m = protected_trim_mode_coefficients();
    let (before, _, _) = objective(&original, &targets, indices[0], &m, false)?;
    let mut current = original.clone();
    let mut cost = before;
    let max = (*options)
        .clone()
        .map(|o| (o.max_amplitude_mm / QUANTUM).floor());
    let mut ticks = [0_i64; 2];
    let mut steps = 0;
    let mut tried_exact = false;
    let mut exact_refusal = None;
    for _ in 0..32 {
        let (_, g0, h0) = objective(&current, &targets, indices[0], &m, true)?;
        let (_, g1, h1) = objective(&current, &targets, indices[1], &m, true)?;
        // Each observation sees exactly one source; with the full original
        // shared seam/first jets locked, the two columns have disjoint
        // rows and the joint normal matrix is analytically diagonal.
        if h0 <= 1e-24 || h1 <= 1e-24 {
            return Err(ProtectedTrimModeError::RankDeficient);
        }
        let mut step = [
            (-g0 / h0 / QUANTUM).clamp(-2. * max[0], 2. * max[0]),
            (-g1 / h1 / QUANTUM).clamp(-2. * max[1], 2. * max[1]),
        ];
        if step.iter().any(|x| !x.is_finite()) {
            return Err(ProtectedTrimModeError::NoFeasibleImprovement);
        }
        let mut accepted = false;
        for _ in 0..16 {
            let next = std::array::from_fn(|i| {
                (ticks[i] as f64 + step[i]).round().clamp(-max[i], max[i]) as i64
            });
            if next == ticks {
                break;
            }
            match (
                exact_candidate(&original[indices[0]], &m, next[0]),
                exact_candidate(&original[indices[1]], &m, next[1]),
            ) {
                (Ok(a), Ok(b)) => {
                    tried_exact = true;
                    let mut c = current.clone();
                    c[indices[0]] = a;
                    c[indices[1]] = b;
                    if let Ok((trial, _, _)) = objective(&c, &targets, indices[0], &m, false) {
                        if trial < cost {
                            current = c;
                            ticks = next;
                            cost = trial;
                            steps += 1;
                            accepted = true;
                            break;
                        }
                    }
                }
                (Err(e @ ProtectedTrimModeError::InexactControlEdit { .. }), _)
                | (_, Err(e @ ProtectedTrimModeError::InexactControlEdit { .. })) => {
                    exact_refusal = Some(e)
                }
                (Err(e), _) | (_, Err(e)) => return Err(e),
            }
            step = step.map(|x| x * 0.5);
        }
        if !accepted || cost.sqrt() <= 1e-12 {
            break;
        }
    }
    if ticks.contains(&0) || steps == 0 || cost >= before {
        return Err(if tried_exact {
            ProtectedTrimModeError::NoFeasibleImprovement
        } else {
            exact_refusal.unwrap_or(ProtectedTrimModeError::NoFeasibleImprovement)
        });
    }
    for (j, &index) in indices.iter().enumerate() {
        if stored_ticks(&original[index], &current[index], &m)? != ticks[j] {
            return Err(ProtectedTrimModeError::UnprovedStoredMode);
        }
    }
    validate_graph(&current, seams)?;
    for s in &current {
        check_sampled_regularity(s)?;
    }
    let seams_after = coupled_seam_report(&current, seams)?;
    let mut max_hardpoint_gap_mm = 0.0_f64;
    for (j, &index) in indices.iter().enumerate() {
        for &uv in &options[j].hardpoints {
            let a = original[index].jet_ordered(uv[0], uv[1], 0)?[0][0];
            let b = current[index].jet_ordered(uv[0], uv[1], 0)?[0][0];
            max_hardpoint_gap_mm =
                max_hardpoint_gap_mm.max((a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2]));
        }
    }
    if max_hardpoint_gap_mm > 1e-8 {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    let candidate_panels = rebuild_cross_panels(panels, &current, &source_ids)?;
    let mut source_view_audits = vec![];
    let mut reports = vec![];
    for ((view, &w), (pixels, original_hits, before)) in views.iter().zip(&vw).zip(prepared) {
        let req = &view.stroke;
        let candidate_hits = map_trimmed_camera_stroke(&req.camera, &candidate_panels, &pixels)?;
        let mut drift = 0.0_f64;
        for (i, (a, b)) in original_hits.iter().zip(&candidate_hits).enumerate() {
            if a.selected.source_id != b.selected.source_id
                || a.skipped_foreground
                    .iter()
                    .map(|h| &h.source_id)
                    .ne(b.skipped_foreground.iter().map(|h| &h.source_id))
            {
                return Err(ProtectedTrimModeError::VisibilityChanged { sample: i });
            }
            let h = a.selected.hit;
            let p = current[h.panel].jet_ordered(h.native_uv[0], h.native_uv[1], 0)?[0][0];
            let px = req.camera.project(p)?.pixel;
            let d = (px[0] - pixels[i][0]).hypot(px[1] - pixels[i][1]);
            if !d.is_finite() || d > req.max_material_drift_px {
                return Err(CameraStrokeError::Drift {
                    sample: i,
                    gap_px: d,
                    limit_px: req.max_material_drift_px,
                }
                .into());
            }
            drift = drift.max(d);
        }
        let raw = candidate_hits
            .iter()
            .map(|h| h.selected.hit)
            .collect::<Vec<_>>();
        let after = screen_rms(&current, req, &raw)?;
        // Each visible edited source must meet the view's optical
        // contract individually; a dominant panel cannot hide another.
        for (&index, id) in indices.iter().zip(&source_ids) {
            let mut subreq = req.clone();
            subreq.samples.clear();
            let mut a = vec![];
            let mut b = vec![];
            for (i, (old, new)) in original_hits.iter().zip(&candidate_hits).enumerate() {
                if old.selected.hit.panel == index {
                    subreq.samples.push(req.samples[i]);
                    a.push(old.selected.hit);
                    b.push(new.selected.hit);
                }
            }
            if !a.is_empty() {
                let before = screen_rms(&original, &subreq, &a)?;
                let after = screen_rms(&current, &subreq, &b)?;
                source_view_audits.push(ProtectedCrossSourceViewAudit {
                    source_id: id.clone(),
                    view_id: view.view_id.clone(),
                    screen_rms_before: before,
                    screen_rms_after: after,
                    optical_accepted: required_improvement(
                        before,
                        after,
                        req.min_screen_rms_reduction,
                    ),
                });
            }
        }

        reports.push(ProtectedTrimMultiModeView {
            audit: super::MultiViewOpticalAudit {
                view_id: view.view_id.clone(),
                normalized_view_weight: w,
                screen_rms_before: before,
                screen_rms_after: after,
                required_rms_reduction: req.min_screen_rms_reduction,
                max_material_drift_px: drift,
                material_drift_limit_px: req.max_material_drift_px,
                optical_accepted: required_improvement(before, after, req.min_screen_rms_reduction),
            },
            original_hits,
            candidate_hits,
        });
    }
    if reports.iter().any(|r| !r.audit.optical_accepted) {
        return Err(ProtectedTrimModeError::ConflictingViews {
            audits: reports.into_iter().map(|r| r.audit).collect(),
        });
    }
    if source_view_audits.iter().any(|a| !a.optical_accepted) {
        return Err(ProtectedTrimModeError::ConflictingSourceViews {
            audits: source_view_audits,
        });
    }
    let source_proofs = std::array::from_fn(|j| {
        let i = indices[j];
        let gaps = original[i]
            .poles()
            .iter()
            .zip(current[i].poles())
            .map(|(a, b)| (a[2] - b[2]).abs())
            .collect::<Vec<_>>();
        ProtectedTrimModeProof {
            source_id: source_ids[j].clone(),
            degree: [U, V],
            conic_zero_homogeneous_coefficients: counts[j],
            protected_derivative_order: 1,
            protected_iso_u: 0.125,
            amplitude_mm: ticks[j] as f64 * QUANTUM,
            quantum_mm: QUANTUM,
            changed_poles: gaps.iter().filter(|x| **x > 0.).count(),
            max_pole_displacement_mm: gaps.into_iter().fold(0., f64::max),
            protected_hardpoint_count: options[j].hardpoints.len(),
        }
    });
    Ok(ProtectedCrossPanelModePreview {
        candidate_panels,
        views: reports,
        source_proofs,
        source_view_audits,
        shared_seam_indices,
        normal_matrix_rank: 2,
        max_hardpoint_gap_mm,
        seams_after,
        accepted_steps: steps,
        fixed_uv_rms_before: before.sqrt(),
        fixed_uv_rms_after: cost.sqrt(),
    })
}

#[derive(Clone, Debug, PartialEq)]
pub struct ProtectedMovingSeamModePreview {
    pub candidate_panels: Vec<NativeTrimmedPhotonPanel>,
    pub views: Vec<ProtectedTrimMultiModeView>,
    pub source_proofs: [ProtectedTrimModeProof; 2],
    pub source_view_audits: Vec<ProtectedCrossSourceViewAudit>,
    pub shared_seam_indices: Vec<usize>,
    pub normal_matrix_rank: usize,
    pub max_hardpoint_gap_mm: f64,
    pub seams_after: Vec<[f64; 4]>,
    pub accepted_steps: usize,
    pub fixed_uv_rms_before: f64,
    pub fixed_uv_rms_after: f64,
    pub shared_amplitude_mm: f64,
    pub seam_center_displacement_mm: f64,
}
/// Native degree10×10 exact seam and interior Bernstein bases in canonical
/// s from fixed exterior (0) to moving seam (1), V-major. Both conic
/// and prescribed exterior/iso first jets vanish. For q0=q(1,v),
/// f=s²(8s−1)², f(1)=49,f'(1)=210, q_s(1)=16.
/// K=49q0+(1-s)(210q0+1568), so (f q² K)_s(1)=0.
/// V squared perimeter factor ensures both end first jets remain fixed.
pub fn moving_seam_mode_coefficients() -> [Vec<f64>; 2] {
    let q = Polynomial::from([
        ((2, 0), 16),
        ((1, 0), -16),
        ((0, 2), 16),
        ((0, 1), -16),
        ((0, 0), 7),
    ]);
    let q0 = Polynomial::from([((0, 2), 16), ((0, 1), -16), ((0, 0), 7)]);
    let iso = Polynomial::from([((2, 0), 64), ((1, 0), -16), ((0, 0), 1)]);
    let v = Polynomial::from([((0, 2), 1), ((0, 3), -2), ((0, 4), 1)]);
    let mut k = Polynomial::new();
    for (&(_, j), &c) in &q0 {
        *k.entry((0, j)).or_default() += 259 * c;
        *k.entry((1, j)).or_default() -= 210 * c;
    }
    *k.entry((0, 0)).or_default() += 1568;
    *k.entry((1, 0)).or_default() -= 1568;
    let mut common = Polynomial::from([((2, 0), 1)]);
    for x in [&iso, &q, &q, &v, &k] {
        common = polynomial_product(&common, x);
    }
    let mut interior = Polynomial::from([((2, 0), 1), ((3, 0), -2), ((4, 0), 1)]);
    for x in [&iso, &q, &q, &v] {
        interior = polynomial_product(&interior, x);
    }
    std::array::from_fn(|which| {
        let p = if which == 0 { &common } else { &interior };
        let scale = if which == 0 { 137438953472. } else { 33554432. };
        let mut out = Vec::with_capacity(121);
        for j in 0..=10 {
            for i in 0..=10 {
                let b = p
                    .iter()
                    .filter(|((a, b), _)| *a <= i && *b <= j)
                    .map(|(&(a, b), &c)| {
                        i128::from(c)
                            * i128::from(LU / choose(10, a))
                            * i128::from(LU / choose(10, b))
                            * i128::from(choose(i, a))
                            * i128::from(choose(j, b))
                    })
                    .sum::<i128>();
                assert!(b.abs() < (1_i128 << 37));
                out.push(b as f64 / scale);
            }
        }
        out
    })
}
fn prove_moving_seam_basis(m: &[Vec<f64>; 2]) -> R<()> {
    if m.iter()
        .any(|v| v.len() != 121 || v.iter().any(|x| !x.is_finite() || x.abs() > 1.))
    {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    for j in 0..=10 {
        if m[0][j * 11 + 10] != m[0][j * 11 + 9]
            || m[1][j * 11 + 10] != 0.
            || m[1][j * 11 + 9] != 0.
        {
            return Err(ProtectedTrimModeError::UnprovedStoredMode);
        }
        for i in 0..=10 {
            if (i <= 1 || j <= 1 || j >= 9) && m.iter().any(|v| v[j * 11 + i] != 0.) {
                return Err(ProtectedTrimModeError::UnprovedStoredMode);
            }
        }
    }
    Ok(())
}
fn moving_mode_surface(s: &Surface) -> bool {
    let (u, v) = s.axes();
    [u, v].iter().all(|a| {
        a.degree() == 10
            && a.pole_count() == 11
            && a.domain() == [0., 1.]
            && a.knots()[..=10].iter().all(|x| *x == 0.)
            && a.knots()[11..].iter().all(|x| *x == 1.)
    }) && s.weights().iter().all(|w| *w == 1.)
}
fn moving_mode_zero(uv: [f64; 2], mirror: bool) -> bool {
    let [u, v] = uv;
    if !(0. ..=1.).contains(&u) || !(0. ..=1.).contains(&v) {
        return false;
    }
    let s = if mirror {
        let Some(x) = sub(1., u) else {
            return false;
        };
        x
    } else {
        u
    };
    (s != 1. || v == 0. || v == 1.) && mode_zero([s, v])
}
pub(super) fn validate_moving_sources(
    panels: &[NativeTrimmedPhotonPanel],
    ids: &[String; 2],
) -> R<([usize; 2], [usize; 2])> {
    validate_trimmed_panels(panels)?;
    if ids[0] == ids[1] {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    let indices = [
        source_index(panels, &ids[0])?,
        source_index(panels, &ids[1])?,
    ];
    let mut counts = [0; 2];
    for (&i, c) in indices.iter().zip(&mut counts) {
        if !moving_mode_surface(panels[i].region.surface()) {
            return Err(ProtectedTrimModeError::UnsupportedSurface {
                source_id: panels[i].source_id.clone(),
            });
        }
        *c = conic_zero_coefficients(&panels[i].region).ok_or_else(|| {
            ProtectedTrimModeError::UnsupportedConic {
                source_id: panels[i].source_id.clone(),
            }
        })?;
    }
    Ok((indices, counts))
}
fn moving_index(i: usize, mirror: bool) -> usize {
    if mirror {
        i / 11 * 11 + 10 - i % 11
    } else {
        i
    }
}
fn exact_moving_surface(
    old: &Surface,
    m: &[Vec<f64>; 2],
    ticks: [i64; 2],
    mirror: bool,
) -> R<Surface> {
    let a = ticks.map(|x| x as f64 * QUANTUM);
    let mut poles = old.poles().to_vec();
    for (i, p) in poles.iter_mut().enumerate() {
        let k = moving_index(i, mirror);
        let error = || ProtectedTrimModeError::InexactControlEdit { pole: i };
        let d = multi_delta([m[0][k], m[1][k]], a).ok_or_else(error)?;
        let z = add(p[2], d).ok_or_else(error)?;
        if sub(z, p[2]) != Some(d) {
            return Err(error());
        }
        p[2] = z;
    }
    Ok(Surface::new(
        old.axes().0.clone(),
        old.axes().1.clone(),
        poles,
        old.weights().to_vec(),
    )?)
}
fn stored_moving_ticks(
    old: &Surface,
    new: &Surface,
    m: &[Vec<f64>; 2],
    mirror: bool,
) -> R<[i64; 2]> {
    let error = ProtectedTrimModeError::UnprovedStoredMode;
    if !moving_mode_surface(old) || old.axes() != new.axes() || old.weights() != new.weights() {
        return Err(error);
    }
    let delta = |k: usize| {
        let i = moving_index(k, mirror);
        sub(new.poles()[i][2], old.poles()[i][2])
    };
    let k = (0..=10)
        .map(|j| j * 11 + 10)
        .find(|&k| m[0][k] != 0.)
        .ok_or(error.clone())?;
    let a = div(delta(k).ok_or(error.clone())?, m[0][k]).ok_or(error.clone())?;
    let k = (0..121).find(|&k| m[1][k] != 0.).ok_or(error.clone())?;
    let b = div(
        sub(
            delta(k).ok_or(error.clone())?,
            mul(a, m[0][k]).ok_or(error.clone())?,
        )
        .ok_or(error.clone())?,
        m[1][k],
    )
    .ok_or(error.clone())?;
    let mut ticks = [0; 2];
    for (i, x) in [a, b].into_iter().enumerate() {
        let t = div(x, QUANTUM).ok_or(error.clone())?;
        if !t.is_finite() || t.fract() != 0. || t.abs() > 1024000. {
            return Err(error);
        }
        ticks[i] = t as i64;
    }
    for (i, (x, y)) in old.poles().iter().zip(new.poles()).enumerate() {
        let k = moving_index(i, mirror);
        let d = sub(y[2], x[2]).ok_or(error.clone())?;
        if x[..2] != y[..2] || multi_delta([m[0][k], m[1][k]], [a, b]) != Some(d) {
            return Err(error);
        }
    }
    Ok(ticks)
}
pub(super) fn rebuild_moving_panels(
    original: &[NativeTrimmedPhotonPanel],
    surfaces: &[Surface],
    ids: &[String; 2],
) -> R<Vec<NativeTrimmedPhotonPanel>> {
    let (indices, _) = validate_moving_sources(original, ids)?;
    if original.len() != surfaces.len() {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    let m = moving_seam_mode_coefficients();
    prove_moving_seam_basis(&m)?;
    let a = stored_moving_ticks(
        original[indices[0]].region.surface(),
        &surfaces[indices[0]],
        &m,
        false,
    )?;
    let b = stored_moving_ticks(
        original[indices[1]].region.surface(),
        &surfaces[indices[1]],
        &m,
        true,
    )?;
    if a[0] != b[0] {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    original
        .iter()
        .zip(surfaces)
        .enumerate()
        .map(|(i, (p, s))| {
            if !indices.contains(&i) && p.region.surface() != s {
                return Err(ProtectedTrimModeError::UnprovedStoredMode);
            }
            let loops = p.region.loops();
            let region = FreeTrimRegion::new(s.clone(), loops[0].clone(), loops[1..].to_vec())?;
            if region.loops() != loops {
                return Err(ProtectedTrimModeError::UnprovedStoredMode);
            }
            Ok(NativeTrimmedPhotonPanel {
                source_id: p.source_id.clone(),
                region,
            })
        })
        .collect()
}
type MovingNormal = (f64, [f64; 3], [[f64; 3]; 3]);
fn moving_objective(
    s: &[Surface],
    targets: &[Sample],
    indices: [usize; 2],
    m: &[Vec<f64>; 2],
    derivative: bool,
) -> R<MovingNormal> {
    let vars: [Vec<PoleVariable>; 2] = std::array::from_fn(|j| {
        (0..121)
            .filter(|&i| {
                let k = moving_index(i, j == 1);
                derivative && (m[0][k] != 0. || m[1][k] != 0.)
            })
            .map(|pole_index| PoleVariable {
                pole_index,
                axis: 2,
                max_displacement_mm: 1.,
            })
            .collect()
    });
    let mut value = 0.;
    let mut g = [0.; 3];
    let mut h = [[0.; 3]; 3];
    for t in targets {
        let r = residual(&s[t.panel], &t.target)?;
        value += t.weight * dot4(r, r);
        if !derivative {
            continue;
        }
        let Some(j) = indices.iter().position(|i| *i == t.panel) else {
            continue;
        };
        let mut cols = [[0.; 4]; 3];
        for (v, c) in vars[j]
            .iter()
            .zip(columns(&s[t.panel], &t.target, &vars[j])?)
        {
            let k = moving_index(v.pole_index, j == 1);
            for (l, x) in c.iter().enumerate() {
                cols[0][l] += m[0][k] * x;
                cols[j + 1][l] += m[1][k] * x;
            }
        }
        for (a, col) in cols.iter().enumerate() {
            g[a] += t.weight * dot4(r, *col);
            for (b, c) in cols.iter().enumerate() {
                h[a][b] += t.weight * dot4(*col, *c);
            }
        }
    }
    if !value.is_finite() || g.iter().chain(h.iter().flatten()).any(|x| !x.is_finite()) {
        return Err(ProtectedTrimModeError::NoFeasibleImprovement);
    }
    Ok((value, g, h))
}
/// Genuine coupled shared seam displacement plus independent interior
/// modes, with exact original conic/other prescribed first jets.
pub fn preview_protected_moving_seam_modes(
    panels: &[NativeTrimmedPhotonPanel],
    seams: &[Seam],
    views: &[super::CameraStrokeView],
    options: &[ProtectedTrimModeOptions; 2],
    max_seam_amplitude_mm: f64,
) -> R<ProtectedMovingSeamModePreview> {
    let source_ids = (*options).clone().map(|o| o.source_id);
    let (indices, counts) = validate_moving_sources(panels, &source_ids)?;
    if !(2..=4).contains(&views.len())
        || views.iter().map(|v| v.stroke.samples.len()).sum::<usize>() > 256
    {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    let mut ids = std::collections::BTreeSet::new();
    for v in views {
        if v.view_id.is_empty() || v.view_id.len() > 128 || !ids.insert(&v.view_id) {
            return Err(ProtectedTrimModeError::InvalidRequest);
        }
    }
    if !(QUANTUM..=1000.).contains(&max_seam_amplitude_mm) {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    for (j, opt) in options.iter().enumerate() {
        if !(QUANTUM..=1000.).contains(&opt.max_amplitude_mm) || opt.hardpoints.len() > 256 {
            return Err(ProtectedTrimModeError::InvalidRequest);
        }
        for &uv in &opt.hardpoints {
            if !moving_mode_zero(uv, j == 1) {
                return Err(ProtectedTrimModeError::UnprotectedHardpoint { uv });
            }
        }
    }
    let mut shared_seam_indices = vec![];
    use crate::network::Edge;
    for (i, seam) in seams.iter().enumerate() {
        if (indices.contains(&seam.a.patch) || indices.contains(&seam.b.patch)) && seam.order > 1 {
            return Err(ProtectedTrimModeError::UnsupportedSeamOrder { order: seam.order });
        }
        let forward = seam.a.patch == indices[0]
            && seam.a.edge == Edge::UMax
            && seam.b.patch == indices[1]
            && seam.b.edge == Edge::UMin;
        let backward = seam.b.patch == indices[0]
            && seam.b.edge == Edge::UMax
            && seam.a.patch == indices[1]
            && seam.a.edge == Edge::UMin;
        if seam.order == 1 && !seam.reverse && (forward || backward) {
            shared_seam_indices.push(i);
        } else if (seam.a.patch == indices[0] && seam.a.edge == Edge::UMax)
            || (seam.b.patch == indices[0] && seam.b.edge == Edge::UMax)
            || (seam.a.patch == indices[1] && seam.a.edge == Edge::UMin)
            || (seam.b.patch == indices[1] && seam.b.edge == Edge::UMin)
        {
            return Err(ProtectedTrimModeError::RequiredSharedSeam);
        }
    }
    if shared_seam_indices.len() != 1 {
        return Err(ProtectedTrimModeError::RequiredSharedSeam);
    }
    let original = panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    validate_graph(&original, seams)?;
    let vw = multi_normalize(&views.iter().map(|v| v.view_weight).collect::<Vec<_>>())?;
    let mut ray_inputs = vec![];
    for v in views {
        let req = &v.stroke;
        validate_stroke_inputs(
            &original,
            req,
            &vec![
                CameraStrokeControls {
                    variables: vec![],
                    hardpoints: vec![]
                };
                panels.len()
            ],
        )?;
        let pixels = req.samples.iter().map(|s| s.pixel).collect::<Vec<_>>();
        let hits = map_trimmed_camera_stroke(&req.camera, panels, &pixels)?;
        ray_inputs.push((pixels, hits));
    }
    // Check source visibility before evaluating any optical target on
    // an occluder: an invisible requested source is explicitly refused.
    for (&index, id) in indices.iter().zip(&source_ids) {
        if !ray_inputs
            .iter()
            .any(|(_, hits)| hits.iter().any(|h| h.selected.hit.panel == index))
        {
            return Err(ProtectedTrimModeError::NoVisibleSource {
                source_id: id.clone(),
            });
        }
    }
    if !ray_inputs.iter().any(|(_, hits)| {
        indices
            .iter()
            .all(|i| hits.iter().any(|h| h.selected.hit.panel == *i))
    }) {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    let mut targets = vec![];
    let mut prepared = vec![];
    for ((v, &w), (pixels, hits)) in views.iter().zip(&vw).zip(ray_inputs) {
        let req = &v.stroke;
        let raw = hits.iter().map(|h| h.selected.hit).collect::<Vec<_>>();
        let before = screen_rms(&original, req, &raw)?;
        let sw = multi_normalize(&req.samples.iter().map(|s| s.weight).collect::<Vec<_>>())?;
        for (i, (h, weight)) in raw.iter().zip(sw).enumerate() {
            let weight = weight * w;
            if !weight.is_finite() || weight <= 0. {
                return Err(ProtectedTrimModeError::InvalidRequest);
            }
            targets.push(Sample {
                panel: h.panel,
                target: weighted_target(req, i, h, weight)?,
                weight,
            });
        }
        prepared.push((pixels, hits, before));
    }
    let m = moving_seam_mode_coefficients();
    prove_moving_seam_basis(&m)?;
    let (before, _, _) = moving_objective(&original, &targets, indices, &m, false)?;
    let mut current = original.clone();
    let mut cost = before;
    let max = [
        max_seam_amplitude_mm,
        options[0].max_amplitude_mm,
        options[1].max_amplitude_mm,
    ]
    .map(|x| (x / QUANTUM).floor());
    let mut ticks = [0_i64; 3];
    let mut steps = 0;
    let mut tried_exact = false;
    let mut exact_refusal = None;
    for _ in 0..32 {
        let (_, g, h) = moving_objective(&current, &targets, indices, &m, true)?;
        // Shared column couples both source supports; local interior
        // columns have disjoint observed rows. Exact 3×3 arrowhead
        // Schur complement, refusing poorly conditioned rank.
        let d1 = h[1][1];
        let d2 = h[2][2];
        if h[0][0] <= 1e-24 || d1 <= 1e-24 || d2 <= 1e-24 {
            return Err(ProtectedTrimModeError::RankDeficient);
        }
        let schur = h[0][0] - h[0][1] * h[0][1] / d1 - h[0][2] * h[0][2] / d2;
        if !schur.is_finite() || schur <= 1e-10 * h[0][0] {
            return Err(ProtectedTrimModeError::RankDeficient);
        }
        let x0 = (-g[0] + h[0][1] * g[1] / d1 + h[0][2] * g[2] / d2) / schur;
        let mut step = [x0, (-g[1] - h[0][1] * x0) / d1, (-g[2] - h[0][2] * x0) / d2];
        for (a, v) in step.iter_mut().zip(max) {
            *a = (*a / QUANTUM).clamp(-2. * v, 2. * v);
        }
        if step.iter().any(|x| !x.is_finite()) {
            return Err(ProtectedTrimModeError::NoFeasibleImprovement);
        }
        let mut accepted = false;
        for _ in 0..16 {
            let next = std::array::from_fn(|i| {
                (ticks[i] as f64 + step[i]).round().clamp(-max[i], max[i]) as i64
            });
            if next == ticks {
                break;
            }
            match (
                exact_moving_surface(&original[indices[0]], &m, [next[0], next[1]], false),
                exact_moving_surface(&original[indices[1]], &m, [next[0], next[2]], true),
            ) {
                (Ok(a), Ok(b)) => {
                    tried_exact = true;
                    let mut c = current.clone();
                    c[indices[0]] = a;
                    c[indices[1]] = b;
                    if let Ok((trial, _, _)) = moving_objective(&c, &targets, indices, &m, false) {
                        if trial < cost {
                            current = c;
                            ticks = next;
                            cost = trial;
                            steps += 1;
                            accepted = true;
                            break;
                        }
                    }
                }
                (Err(e @ ProtectedTrimModeError::InexactControlEdit { .. }), _)
                | (_, Err(e @ ProtectedTrimModeError::InexactControlEdit { .. })) => {
                    exact_refusal = Some(e)
                }
                (Err(e), _) | (_, Err(e)) => return Err(e),
            }
            step = step.map(|x| x * 0.5);
        }
        if !accepted || cost.sqrt() <= 1e-12 {
            break;
        }
    }
    if ticks.contains(&0) || steps == 0 || cost >= before {
        return Err(if tried_exact {
            ProtectedTrimModeError::NoFeasibleImprovement
        } else {
            exact_refusal.unwrap_or(ProtectedTrimModeError::NoFeasibleImprovement)
        });
    }
    for (j, &index) in indices.iter().enumerate() {
        if stored_moving_ticks(&original[index], &current[index], &m, j == 1)?
            != [ticks[0], ticks[j + 1]]
        {
            return Err(ProtectedTrimModeError::UnprovedStoredMode);
        }
    }
    validate_graph(&current, seams)?;
    for s in &current {
        check_sampled_regularity(s)?;
    }
    let seams_after = coupled_seam_report(&current, seams)?;
    let mut max_hardpoint_gap_mm = 0.0_f64;
    for (j, &index) in indices.iter().enumerate() {
        for &uv in &options[j].hardpoints {
            let a = original[index].jet_ordered(uv[0], uv[1], 0)?[0][0];
            let b = current[index].jet_ordered(uv[0], uv[1], 0)?[0][0];
            max_hardpoint_gap_mm =
                max_hardpoint_gap_mm.max((a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2]));
        }
    }
    if max_hardpoint_gap_mm > 1e-8 {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    let candidate_panels = rebuild_moving_panels(panels, &current, &source_ids)?;
    let mut source_view_audits = vec![];
    let mut reports = vec![];
    for ((view, &w), (pixels, original_hits, before)) in views.iter().zip(&vw).zip(prepared) {
        let req = &view.stroke;
        let candidate_hits = map_trimmed_camera_stroke(&req.camera, &candidate_panels, &pixels)?;
        let mut drift = 0.0_f64;
        for (i, (a, b)) in original_hits.iter().zip(&candidate_hits).enumerate() {
            if a.selected.source_id != b.selected.source_id
                || a.skipped_foreground
                    .iter()
                    .map(|h| &h.source_id)
                    .ne(b.skipped_foreground.iter().map(|h| &h.source_id))
            {
                return Err(ProtectedTrimModeError::VisibilityChanged { sample: i });
            }
            let h = a.selected.hit;
            let p = current[h.panel].jet_ordered(h.native_uv[0], h.native_uv[1], 0)?[0][0];
            let px = req.camera.project(p)?.pixel;
            let d = (px[0] - pixels[i][0]).hypot(px[1] - pixels[i][1]);
            if !d.is_finite() || d > req.max_material_drift_px {
                return Err(CameraStrokeError::Drift {
                    sample: i,
                    gap_px: d,
                    limit_px: req.max_material_drift_px,
                }
                .into());
            }
            drift = drift.max(d);
        }
        let raw = candidate_hits
            .iter()
            .map(|h| h.selected.hit)
            .collect::<Vec<_>>();
        let after = screen_rms(&current, req, &raw)?;
        // Each visible edited source must meet the view's optical
        // contract individually; a dominant panel cannot hide another.
        for (&index, id) in indices.iter().zip(&source_ids) {
            let mut subreq = req.clone();
            subreq.samples.clear();
            let mut a = vec![];
            let mut b = vec![];
            for (i, (old, new)) in original_hits.iter().zip(&candidate_hits).enumerate() {
                if old.selected.hit.panel == index {
                    subreq.samples.push(req.samples[i]);
                    a.push(old.selected.hit);
                    b.push(new.selected.hit);
                }
            }
            if !a.is_empty() {
                let before = screen_rms(&original, &subreq, &a)?;
                let after = screen_rms(&current, &subreq, &b)?;
                source_view_audits.push(ProtectedCrossSourceViewAudit {
                    source_id: id.clone(),
                    view_id: view.view_id.clone(),
                    screen_rms_before: before,
                    screen_rms_after: after,
                    optical_accepted: required_improvement(
                        before,
                        after,
                        req.min_screen_rms_reduction,
                    ),
                });
            }
        }

        reports.push(ProtectedTrimMultiModeView {
            audit: super::MultiViewOpticalAudit {
                view_id: view.view_id.clone(),
                normalized_view_weight: w,
                screen_rms_before: before,
                screen_rms_after: after,
                required_rms_reduction: req.min_screen_rms_reduction,
                max_material_drift_px: drift,
                material_drift_limit_px: req.max_material_drift_px,
                optical_accepted: required_improvement(before, after, req.min_screen_rms_reduction),
            },
            original_hits,
            candidate_hits,
        });
    }
    if reports.iter().any(|r| !r.audit.optical_accepted) {
        return Err(ProtectedTrimModeError::ConflictingViews {
            audits: reports.into_iter().map(|r| r.audit).collect(),
        });
    }
    if source_view_audits.iter().any(|a| !a.optical_accepted) {
        return Err(ProtectedTrimModeError::ConflictingSourceViews {
            audits: source_view_audits,
        });
    }
    let source_proofs = std::array::from_fn(|j| {
        let i = indices[j];
        let gaps = original[i]
            .poles()
            .iter()
            .zip(current[i].poles())
            .map(|(a, b)| (a[2] - b[2]).abs())
            .collect::<Vec<_>>();
        ProtectedTrimModeProof {
            source_id: source_ids[j].clone(),
            degree: [10, 10],
            conic_zero_homogeneous_coefficients: counts[j],
            protected_derivative_order: 1,
            protected_iso_u: if j == 0 { 0.125 } else { 0.875 },
            amplitude_mm: ticks[j + 1] as f64 * QUANTUM,
            quantum_mm: QUANTUM,
            changed_poles: gaps.iter().filter(|x| **x > 0.).count(),
            max_pole_displacement_mm: gaps.into_iter().fold(0., f64::max),
            protected_hardpoint_count: options[j].hardpoints.len(),
        }
    });
    // Actual native seam center displacement (not control-net movement).
    let old = original[indices[0]].jet_ordered(1., 0.5, 0)?[0][0];
    let new = current[indices[0]].jet_ordered(1., 0.5, 0)?[0][0];
    let seam_center_displacement_mm = (new[0] - old[0])
        .hypot(new[1] - old[1])
        .hypot(new[2] - old[2]);
    if seam_center_displacement_mm <= 1e-8 {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    Ok(ProtectedMovingSeamModePreview {
        candidate_panels,
        views: reports,
        source_proofs,
        source_view_audits,
        shared_seam_indices,
        normal_matrix_rank: 3,
        max_hardpoint_gap_mm,
        seams_after,
        accepted_steps: steps,
        fixed_uv_rms_before: before.sqrt(),
        fixed_uv_rms_after: cost.sqrt(),
        shared_amplitude_mm: ticks[0] as f64 * QUANTUM,
        seam_center_displacement_mm,
    })
}

#[derive(Clone, Debug, PartialEq)]
pub struct ProtectedG2MovingSeamModePreview {
    pub candidate_panels: Vec<NativeTrimmedPhotonPanel>,
    pub views: Vec<ProtectedTrimMultiModeView>,
    pub source_proofs: [ProtectedTrimModeProof; 2],
    pub source_view_audits: Vec<ProtectedCrossSourceViewAudit>,
    pub shared_seam_indices: Vec<usize>,
    pub normal_matrix_rank: usize,
    pub max_hardpoint_gap_mm: f64,
    pub seams_after: Vec<[f64; 4]>,
    pub accepted_steps: usize,
    pub fixed_uv_rms_before: f64,
    pub fixed_uv_rms_after: f64,
    pub shared_amplitude_mm: f64,
    pub seam_center_displacement_mm: f64,
    pub exact_canonical_second_jet_rows: usize,
    pub seam_max_normal_gap_deg: f64,
    pub seam_max_shape_operator_gap: f64,
    pub seam_center_shape_operator_change: f64,
}
/// Native degree11×10 exact seam and interior Bernstein bases in canonical
/// s from fixed exterior (0) to moving seam (1), V-major. Both conic
/// and prescribed exterior/iso first jets vanish. For q0=q(1,v),
/// f=s²(8s−1)², f(1)=49,f'(1)=210, q_s(1)=16.
/// K=49q0+(1-s)(210q0+1568), so (f q² K)_s(1)=0.
/// V squared perimeter factor ensures both end first jets remain fixed.
/// The independent interior cubic seam factor zeros its entire second jet.
pub fn g2_moving_seam_mode_coefficients() -> [Vec<f64>; 2] {
    let q = Polynomial::from([
        ((2, 0), 16),
        ((1, 0), -16),
        ((0, 2), 16),
        ((0, 1), -16),
        ((0, 0), 7),
    ]);
    let q0 = Polynomial::from([((0, 2), 16), ((0, 1), -16), ((0, 0), 7)]);
    let iso = Polynomial::from([((2, 0), 64), ((1, 0), -16), ((0, 0), 1)]);
    let v = Polynomial::from([((0, 2), 1), ((0, 3), -2), ((0, 4), 1)]);
    let mut k = Polynomial::new();
    for (&(_, j), &c) in &q0 {
        *k.entry((0, j)).or_default() += 259 * c;
        *k.entry((1, j)).or_default() -= 210 * c;
    }
    *k.entry((0, 0)).or_default() += 1568;
    *k.entry((1, 0)).or_default() -= 1568;
    let mut common = Polynomial::from([((2, 0), 1)]);
    for x in [&iso, &q, &q, &v, &k] {
        common = polynomial_product(&common, x);
    }
    let mut interior = Polynomial::from([((2, 0), 1), ((3, 0), -3), ((4, 0), 3), ((5, 0), -1)]);
    for x in [&iso, &q, &q, &v] {
        interior = polynomial_product(&interior, x);
    }
    std::array::from_fn(|which| {
        let p = if which == 0 { &common } else { &interior };
        let scale = if which == 0 { 137438953472. } else { 16777216. };
        let mut out = Vec::with_capacity(132);
        for j in 0..=10 {
            for i in 0..=11 {
                let b = p
                    .iter()
                    .filter(|((a, b), _)| *a <= i && *b <= j)
                    .map(|(&(a, b), &c)| {
                        i128::from(c)
                            * i128::from(2310 / choose(11, a))
                            * i128::from(LU / choose(10, b))
                            * i128::from(choose(i, a))
                            * i128::from(choose(j, b))
                    })
                    .sum::<i128>();
                assert!(b.abs() < (1_i128 << 37));
                out.push(b as f64 / scale);
            }
        }
        out
    })
}
fn prove_g2_moving_seam_basis(m: &[Vec<f64>; 2]) -> R<()> {
    if m.iter()
        .any(|v| v.len() != 132 || v.iter().any(|x| !x.is_finite() || x.abs() > 1.))
    {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    for j in 0..=10 {
        if m[0][j * 12 + 11] != m[0][j * 12 + 10]
            || m[1][j * 12 + 11] != 0.
            || m[1][j * 12 + 10] != 0.
            || m[1][j * 12 + 9] != 0.
        {
            return Err(ProtectedTrimModeError::UnprovedStoredMode);
        }
        for i in 0..=11 {
            if (i <= 1 || j <= 1 || j >= 9) && m.iter().any(|v| v[j * 12 + i] != 0.) {
                return Err(ProtectedTrimModeError::UnprovedStoredMode);
            }
        }
    }
    Ok(())
}
fn prove_g2_shared_rows(left: &Surface, right: &Surface) -> R<()> {
    if !g2_moving_mode_surface(left) || !g2_moving_mode_surface(right) {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    let difference = |a: f64, b: f64| sub(a, b).ok_or(ProtectedTrimModeError::UnprovedStoredMode);
    for j in 0..11 {
        let l = &left.poles()[j * 12..j * 12 + 12];
        let r = &right.poles()[j * 12..j * 12 + 12];
        for axis in 0..3 {
            if l[11][axis] != r[0][axis] {
                return Err(ProtectedTrimModeError::UnprovedStoredMode);
            }
            let dl = difference(l[11][axis], l[10][axis])?;
            let dr = difference(r[1][axis], r[0][axis])?;
            if dl != dr {
                return Err(ProtectedTrimModeError::UnprovedStoredMode);
            }
            let ddl = difference(dl, difference(l[10][axis], l[9][axis])?)?;
            let ddr = difference(difference(r[2][axis], r[1][axis])?, dr)?;
            if ddl != ddr {
                return Err(ProtectedTrimModeError::UnprovedStoredMode);
            }
        }
    }
    Ok(())
}
fn g2_moving_mode_surface(s: &Surface) -> bool {
    let (u, v) = s.axes();
    [u, v].iter().zip([11, 10]).all(|(a, d)| {
        a.degree() == d
            && a.pole_count() == d + 1
            && a.domain() == [0., 1.]
            && a.knots()[..=d].iter().all(|x| *x == 0.)
            && a.knots()[d + 1..].iter().all(|x| *x == 1.)
    }) && s.weights().iter().all(|w| *w == 1.)
}
pub(super) fn validate_g2_moving_sources(
    panels: &[NativeTrimmedPhotonPanel],
    ids: &[String; 2],
) -> R<([usize; 2], [usize; 2])> {
    validate_trimmed_panels(panels)?;
    if ids[0] == ids[1] {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    let indices = [
        source_index(panels, &ids[0])?,
        source_index(panels, &ids[1])?,
    ];
    let mut counts = [0; 2];
    for (&i, c) in indices.iter().zip(&mut counts) {
        if !g2_moving_mode_surface(panels[i].region.surface()) {
            return Err(ProtectedTrimModeError::UnsupportedSurface {
                source_id: panels[i].source_id.clone(),
            });
        }
        *c = conic_zero_coefficients(&panels[i].region).ok_or_else(|| {
            ProtectedTrimModeError::UnsupportedConic {
                source_id: panels[i].source_id.clone(),
            }
        })?;
    }
    Ok((indices, counts))
}
fn g2_moving_index(i: usize, mirror: bool) -> usize {
    if mirror {
        i / 12 * 12 + 11 - i % 12
    } else {
        i
    }
}
fn exact_g2_moving_surface(
    old: &Surface,
    m: &[Vec<f64>; 2],
    ticks: [i64; 2],
    mirror: bool,
) -> R<Surface> {
    let a = ticks.map(|x| x as f64 * QUANTUM);
    let mut poles = old.poles().to_vec();
    for (i, p) in poles.iter_mut().enumerate() {
        let k = g2_moving_index(i, mirror);
        let error = || ProtectedTrimModeError::InexactControlEdit { pole: i };
        let d = multi_delta([m[0][k], m[1][k]], a).ok_or_else(error)?;
        let z = add(p[2], d).ok_or_else(error)?;
        if sub(z, p[2]) != Some(d) {
            return Err(error());
        }
        p[2] = z;
    }
    Ok(Surface::new(
        old.axes().0.clone(),
        old.axes().1.clone(),
        poles,
        old.weights().to_vec(),
    )?)
}
fn stored_g2_moving_ticks(
    old: &Surface,
    new: &Surface,
    m: &[Vec<f64>; 2],
    mirror: bool,
) -> R<[i64; 2]> {
    let error = ProtectedTrimModeError::UnprovedStoredMode;
    if !g2_moving_mode_surface(old) || old.axes() != new.axes() || old.weights() != new.weights() {
        return Err(error);
    }
    let delta = |k: usize| {
        let i = g2_moving_index(k, mirror);
        sub(new.poles()[i][2], old.poles()[i][2])
    };
    let k = (0..=10)
        .map(|j| j * 12 + 11)
        .find(|&k| m[0][k] != 0.)
        .ok_or(error.clone())?;
    let a = div(delta(k).ok_or(error.clone())?, m[0][k]).ok_or(error.clone())?;
    let k = (0..132).find(|&k| m[1][k] != 0.).ok_or(error.clone())?;
    let b = div(
        sub(
            delta(k).ok_or(error.clone())?,
            mul(a, m[0][k]).ok_or(error.clone())?,
        )
        .ok_or(error.clone())?,
        m[1][k],
    )
    .ok_or(error.clone())?;
    let mut ticks = [0; 2];
    for (i, x) in [a, b].into_iter().enumerate() {
        let t = div(x, QUANTUM).ok_or(error.clone())?;
        if !t.is_finite() || t.fract() != 0. || t.abs() > 1024000. {
            return Err(error);
        }
        ticks[i] = t as i64;
    }
    for (i, (x, y)) in old.poles().iter().zip(new.poles()).enumerate() {
        let k = g2_moving_index(i, mirror);
        let d = sub(y[2], x[2]).ok_or(error.clone())?;
        if x[..2] != y[..2] || multi_delta([m[0][k], m[1][k]], [a, b]) != Some(d) {
            return Err(error);
        }
    }
    Ok(ticks)
}
pub(super) fn rebuild_g2_moving_panels(
    original: &[NativeTrimmedPhotonPanel],
    surfaces: &[Surface],
    ids: &[String; 2],
) -> R<Vec<NativeTrimmedPhotonPanel>> {
    let (indices, _) = validate_g2_moving_sources(original, ids)?;
    if original.len() != surfaces.len() {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    let m = g2_moving_seam_mode_coefficients();
    prove_g2_moving_seam_basis(&m)?;
    let a = stored_g2_moving_ticks(
        original[indices[0]].region.surface(),
        &surfaces[indices[0]],
        &m,
        false,
    )?;
    let b = stored_g2_moving_ticks(
        original[indices[1]].region.surface(),
        &surfaces[indices[1]],
        &m,
        true,
    )?;
    prove_g2_shared_rows(
        original[indices[0]].region.surface(),
        original[indices[1]].region.surface(),
    )?;
    prove_g2_shared_rows(&surfaces[indices[0]], &surfaces[indices[1]])?;
    if a[0] != b[0] {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    original
        .iter()
        .zip(surfaces)
        .enumerate()
        .map(|(i, (p, s))| {
            if !indices.contains(&i) && p.region.surface() != s {
                return Err(ProtectedTrimModeError::UnprovedStoredMode);
            }
            let loops = p.region.loops();
            let region = FreeTrimRegion::new(s.clone(), loops[0].clone(), loops[1..].to_vec())?;
            if region.loops() != loops {
                return Err(ProtectedTrimModeError::UnprovedStoredMode);
            }
            Ok(NativeTrimmedPhotonPanel {
                source_id: p.source_id.clone(),
                region,
            })
        })
        .collect()
}
fn g2_moving_objective(
    s: &[Surface],
    targets: &[Sample],
    indices: [usize; 2],
    m: &[Vec<f64>; 2],
    derivative: bool,
) -> R<MovingNormal> {
    let vars: [Vec<PoleVariable>; 2] = std::array::from_fn(|j| {
        (0..132)
            .filter(|&i| {
                let k = g2_moving_index(i, j == 1);
                derivative && (m[0][k] != 0. || m[1][k] != 0.)
            })
            .map(|pole_index| PoleVariable {
                pole_index,
                axis: 2,
                max_displacement_mm: 1.,
            })
            .collect()
    });
    let mut value = 0.;
    let mut g = [0.; 3];
    let mut h = [[0.; 3]; 3];
    for t in targets {
        let r = residual(&s[t.panel], &t.target)?;
        value += t.weight * dot4(r, r);
        if !derivative {
            continue;
        }
        let Some(j) = indices.iter().position(|i| *i == t.panel) else {
            continue;
        };
        let mut cols = [[0.; 4]; 3];
        for (v, c) in vars[j]
            .iter()
            .zip(columns(&s[t.panel], &t.target, &vars[j])?)
        {
            let k = g2_moving_index(v.pole_index, j == 1);
            for (l, x) in c.iter().enumerate() {
                cols[0][l] += m[0][k] * x;
                cols[j + 1][l] += m[1][k] * x;
            }
        }
        for (a, col) in cols.iter().enumerate() {
            g[a] += t.weight * dot4(r, *col);
            for (b, c) in cols.iter().enumerate() {
                h[a][b] += t.weight * dot4(*col, *c);
            }
        }
    }
    if !value.is_finite() || g.iter().chain(h.iter().flatten()).any(|x| !x.is_finite()) {
        return Err(ProtectedTrimModeError::NoFeasibleImprovement);
    }
    Ok((value, g, h))
}
/// Genuine G2 coupled moving shared seam and independent interior modes.
/// Exact original and candidate whole shared position, first and second
/// canonical Bernstein derivative rows, equal physical transverse widths,
/// and original conic/other prescribed first jets.
pub fn preview_protected_g2_moving_seam_modes(
    panels: &[NativeTrimmedPhotonPanel],
    seams: &[Seam],
    views: &[super::CameraStrokeView],
    options: &[ProtectedTrimModeOptions; 2],
    max_seam_amplitude_mm: f64,
) -> R<ProtectedG2MovingSeamModePreview> {
    let source_ids = (*options).clone().map(|o| o.source_id);
    let (indices, counts) = validate_g2_moving_sources(panels, &source_ids)?;
    if !(2..=4).contains(&views.len())
        || views.iter().map(|v| v.stroke.samples.len()).sum::<usize>() > 256
    {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    let mut ids = std::collections::BTreeSet::new();
    for v in views {
        if v.view_id.is_empty() || v.view_id.len() > 128 || !ids.insert(&v.view_id) {
            return Err(ProtectedTrimModeError::InvalidRequest);
        }
    }
    if !(QUANTUM..=1000.).contains(&max_seam_amplitude_mm) {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    for (j, opt) in options.iter().enumerate() {
        if !(QUANTUM..=1000.).contains(&opt.max_amplitude_mm) || opt.hardpoints.len() > 256 {
            return Err(ProtectedTrimModeError::InvalidRequest);
        }
        for &uv in &opt.hardpoints {
            if !moving_mode_zero(uv, j == 1) {
                return Err(ProtectedTrimModeError::UnprotectedHardpoint { uv });
            }
        }
    }
    let mut shared_seam_indices = vec![];
    use crate::network::Edge;
    for (i, seam) in seams.iter().enumerate() {
        let forward = seam.a.patch == indices[0]
            && seam.a.edge == Edge::UMax
            && seam.b.patch == indices[1]
            && seam.b.edge == Edge::UMin;
        let backward = seam.b.patch == indices[0]
            && seam.b.edge == Edge::UMax
            && seam.a.patch == indices[1]
            && seam.a.edge == Edge::UMin;
        if seam.order == 2
            && !seam.reverse
            && seam.widths[0] == seam.widths[1]
            && (forward || backward)
        {
            shared_seam_indices.push(i);
        } else if (seam.a.patch == indices[0] && seam.a.edge == Edge::UMax)
            || (seam.b.patch == indices[0] && seam.b.edge == Edge::UMax)
            || (seam.a.patch == indices[1] && seam.a.edge == Edge::UMin)
            || (seam.b.patch == indices[1] && seam.b.edge == Edge::UMin)
        {
            return Err(ProtectedTrimModeError::RequiredSharedSeam);
        } else if (indices.contains(&seam.a.patch) || indices.contains(&seam.b.patch))
            && seam.order > 1
        {
            return Err(ProtectedTrimModeError::UnsupportedSeamOrder { order: seam.order });
        }
    }
    if shared_seam_indices.len() != 1 {
        return Err(ProtectedTrimModeError::RequiredSharedSeam);
    }
    let original = panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    validate_graph(&original, seams)?;
    prove_g2_shared_rows(&original[indices[0]], &original[indices[1]])?;
    let vw = multi_normalize(&views.iter().map(|v| v.view_weight).collect::<Vec<_>>())?;
    let mut ray_inputs = vec![];
    for v in views {
        let req = &v.stroke;
        validate_stroke_inputs(
            &original,
            req,
            &vec![
                CameraStrokeControls {
                    variables: vec![],
                    hardpoints: vec![]
                };
                panels.len()
            ],
        )?;
        let pixels = req.samples.iter().map(|s| s.pixel).collect::<Vec<_>>();
        let hits = map_trimmed_camera_stroke(&req.camera, panels, &pixels)?;
        ray_inputs.push((pixels, hits));
    }
    // Check source visibility before evaluating any optical target on
    // an occluder: an invisible requested source is explicitly refused.
    for (&index, id) in indices.iter().zip(&source_ids) {
        if !ray_inputs
            .iter()
            .any(|(_, hits)| hits.iter().any(|h| h.selected.hit.panel == index))
        {
            return Err(ProtectedTrimModeError::NoVisibleSource {
                source_id: id.clone(),
            });
        }
    }
    if !ray_inputs.iter().any(|(_, hits)| {
        indices
            .iter()
            .all(|i| hits.iter().any(|h| h.selected.hit.panel == *i))
    }) {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    let mut targets = vec![];
    let mut prepared = vec![];
    for ((v, &w), (pixels, hits)) in views.iter().zip(&vw).zip(ray_inputs) {
        let req = &v.stroke;
        let raw = hits.iter().map(|h| h.selected.hit).collect::<Vec<_>>();
        let before = screen_rms(&original, req, &raw)?;
        let sw = multi_normalize(&req.samples.iter().map(|s| s.weight).collect::<Vec<_>>())?;
        for (i, (h, weight)) in raw.iter().zip(sw).enumerate() {
            let weight = weight * w;
            if !weight.is_finite() || weight <= 0. {
                return Err(ProtectedTrimModeError::InvalidRequest);
            }
            targets.push(Sample {
                panel: h.panel,
                target: weighted_target(req, i, h, weight)?,
                weight,
            });
        }
        prepared.push((pixels, hits, before));
    }
    let m = g2_moving_seam_mode_coefficients();
    prove_g2_moving_seam_basis(&m)?;
    let (before, _, _) = g2_moving_objective(&original, &targets, indices, &m, false)?;
    let mut current = original.clone();
    let mut cost = before;
    let max = [
        max_seam_amplitude_mm,
        options[0].max_amplitude_mm,
        options[1].max_amplitude_mm,
    ]
    .map(|x| (x / QUANTUM).floor());
    let mut ticks = [0_i64; 3];
    let mut steps = 0;
    let mut tried_exact = false;
    let mut exact_refusal = None;
    for _ in 0..32 {
        let (_, g, h) = g2_moving_objective(&current, &targets, indices, &m, true)?;
        // Shared column couples both source supports; local interior
        // columns have disjoint observed rows. Exact 3×3 arrowhead
        // Schur complement, refusing poorly conditioned rank.
        let d1 = h[1][1];
        let d2 = h[2][2];
        if h[0][0] <= 1e-24 || d1 <= 1e-24 || d2 <= 1e-24 {
            return Err(ProtectedTrimModeError::RankDeficient);
        }
        let schur = h[0][0] - h[0][1] * h[0][1] / d1 - h[0][2] * h[0][2] / d2;
        if !schur.is_finite() || schur <= 1e-10 * h[0][0] {
            return Err(ProtectedTrimModeError::RankDeficient);
        }
        let x0 = (-g[0] + h[0][1] * g[1] / d1 + h[0][2] * g[2] / d2) / schur;
        let mut step = [x0, (-g[1] - h[0][1] * x0) / d1, (-g[2] - h[0][2] * x0) / d2];
        for (a, v) in step.iter_mut().zip(max) {
            *a = (*a / QUANTUM).clamp(-2. * v, 2. * v);
        }
        if step.iter().any(|x| !x.is_finite()) {
            return Err(ProtectedTrimModeError::NoFeasibleImprovement);
        }
        let mut accepted = false;
        for _ in 0..16 {
            let next = std::array::from_fn(|i| {
                (ticks[i] as f64 + step[i]).round().clamp(-max[i], max[i]) as i64
            });
            if next == ticks {
                break;
            }
            match (
                exact_g2_moving_surface(&original[indices[0]], &m, [next[0], next[1]], false),
                exact_g2_moving_surface(&original[indices[1]], &m, [next[0], next[2]], true),
            ) {
                (Ok(a), Ok(b)) => {
                    tried_exact = true;
                    let mut c = current.clone();
                    c[indices[0]] = a;
                    c[indices[1]] = b;
                    if let Ok((trial, _, _)) = g2_moving_objective(&c, &targets, indices, &m, false)
                    {
                        if trial < cost {
                            current = c;
                            ticks = next;
                            cost = trial;
                            steps += 1;
                            accepted = true;
                            break;
                        }
                    }
                }
                (Err(e @ ProtectedTrimModeError::InexactControlEdit { .. }), _)
                | (_, Err(e @ ProtectedTrimModeError::InexactControlEdit { .. })) => {
                    exact_refusal = Some(e)
                }
                (Err(e), _) | (_, Err(e)) => return Err(e),
            }
            step = step.map(|x| x * 0.5);
        }
        if !accepted || cost.sqrt() <= 1e-12 {
            break;
        }
    }
    if ticks.contains(&0) || steps == 0 || cost >= before {
        return Err(if tried_exact {
            ProtectedTrimModeError::NoFeasibleImprovement
        } else {
            exact_refusal.unwrap_or(ProtectedTrimModeError::NoFeasibleImprovement)
        });
    }
    for (j, &index) in indices.iter().enumerate() {
        if stored_g2_moving_ticks(&original[index], &current[index], &m, j == 1)?
            != [ticks[0], ticks[j + 1]]
        {
            return Err(ProtectedTrimModeError::UnprovedStoredMode);
        }
    }
    validate_graph(&current, seams)?;
    prove_g2_shared_rows(&current[indices[0]], &current[indices[1]])?;
    for s in &current {
        check_sampled_regularity(s)?;
    }
    let seams_after = coupled_seam_report(&current, seams)?;
    let mut max_hardpoint_gap_mm = 0.0_f64;
    for (j, &index) in indices.iter().enumerate() {
        for &uv in &options[j].hardpoints {
            let a = original[index].jet_ordered(uv[0], uv[1], 0)?[0][0];
            let b = current[index].jet_ordered(uv[0], uv[1], 0)?[0][0];
            max_hardpoint_gap_mm =
                max_hardpoint_gap_mm.max((a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2]));
        }
    }
    if max_hardpoint_gap_mm > 1e-8 {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    let candidate_panels = rebuild_g2_moving_panels(panels, &current, &source_ids)?;
    let mut source_view_audits = vec![];
    let mut reports = vec![];
    for ((view, &w), (pixels, original_hits, before)) in views.iter().zip(&vw).zip(prepared) {
        let req = &view.stroke;
        let candidate_hits = map_trimmed_camera_stroke(&req.camera, &candidate_panels, &pixels)?;
        let mut drift = 0.0_f64;
        for (i, (a, b)) in original_hits.iter().zip(&candidate_hits).enumerate() {
            if a.selected.source_id != b.selected.source_id
                || a.skipped_foreground
                    .iter()
                    .map(|h| &h.source_id)
                    .ne(b.skipped_foreground.iter().map(|h| &h.source_id))
            {
                return Err(ProtectedTrimModeError::VisibilityChanged { sample: i });
            }
            let h = a.selected.hit;
            let p = current[h.panel].jet_ordered(h.native_uv[0], h.native_uv[1], 0)?[0][0];
            let px = req.camera.project(p)?.pixel;
            let d = (px[0] - pixels[i][0]).hypot(px[1] - pixels[i][1]);
            if !d.is_finite() || d > req.max_material_drift_px {
                return Err(CameraStrokeError::Drift {
                    sample: i,
                    gap_px: d,
                    limit_px: req.max_material_drift_px,
                }
                .into());
            }
            drift = drift.max(d);
        }
        let raw = candidate_hits
            .iter()
            .map(|h| h.selected.hit)
            .collect::<Vec<_>>();
        let after = screen_rms(&current, req, &raw)?;
        // Each visible edited source must meet the view's optical
        // contract individually; a dominant panel cannot hide another.
        for (&index, id) in indices.iter().zip(&source_ids) {
            let mut subreq = req.clone();
            subreq.samples.clear();
            let mut a = vec![];
            let mut b = vec![];
            for (i, (old, new)) in original_hits.iter().zip(&candidate_hits).enumerate() {
                if old.selected.hit.panel == index {
                    subreq.samples.push(req.samples[i]);
                    a.push(old.selected.hit);
                    b.push(new.selected.hit);
                }
            }
            if !a.is_empty() {
                let before = screen_rms(&original, &subreq, &a)?;
                let after = screen_rms(&current, &subreq, &b)?;
                source_view_audits.push(ProtectedCrossSourceViewAudit {
                    source_id: id.clone(),
                    view_id: view.view_id.clone(),
                    screen_rms_before: before,
                    screen_rms_after: after,
                    optical_accepted: required_improvement(
                        before,
                        after,
                        req.min_screen_rms_reduction,
                    ),
                });
            }
        }

        reports.push(ProtectedTrimMultiModeView {
            audit: super::MultiViewOpticalAudit {
                view_id: view.view_id.clone(),
                normalized_view_weight: w,
                screen_rms_before: before,
                screen_rms_after: after,
                required_rms_reduction: req.min_screen_rms_reduction,
                max_material_drift_px: drift,
                material_drift_limit_px: req.max_material_drift_px,
                optical_accepted: required_improvement(before, after, req.min_screen_rms_reduction),
            },
            original_hits,
            candidate_hits,
        });
    }
    if reports.iter().any(|r| !r.audit.optical_accepted) {
        return Err(ProtectedTrimModeError::ConflictingViews {
            audits: reports.into_iter().map(|r| r.audit).collect(),
        });
    }
    if source_view_audits.iter().any(|a| !a.optical_accepted) {
        return Err(ProtectedTrimModeError::ConflictingSourceViews {
            audits: source_view_audits,
        });
    }
    let source_proofs = std::array::from_fn(|j| {
        let i = indices[j];
        let gaps = original[i]
            .poles()
            .iter()
            .zip(current[i].poles())
            .map(|(a, b)| (a[2] - b[2]).abs())
            .collect::<Vec<_>>();
        ProtectedTrimModeProof {
            source_id: source_ids[j].clone(),
            degree: [11, 10],
            conic_zero_homogeneous_coefficients: counts[j],
            protected_derivative_order: 1,
            protected_iso_u: if j == 0 { 0.125 } else { 0.875 },
            amplitude_mm: ticks[j + 1] as f64 * QUANTUM,
            quantum_mm: QUANTUM,
            changed_poles: gaps.iter().filter(|x| **x > 0.).count(),
            max_pole_displacement_mm: gaps.into_iter().fold(0., f64::max),
            protected_hardpoint_count: options[j].hardpoints.len(),
        }
    });
    // Actual native seam center displacement (not control-net movement).
    let old = original[indices[0]].jet_ordered(1., 0.5, 0)?[0][0];
    let new = current[indices[0]].jet_ordered(1., 0.5, 0)?[0][0];
    let seam_center_displacement_mm = (new[0] - old[0])
        .hypot(new[1] - old[1])
        .hypot(new[2] - old[2]);
    if seam_center_displacement_mm <= 1e-8 {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    use crate::differential::{compare_ordered, NormalAlignment};
    let mut seam_max_normal_gap_deg = 0.0_f64;
    let mut seam_max_shape_operator_gap = 0.0_f64;
    for j in 0..=64 {
        let v = j as f64 / 64.;
        let a = current[indices[0]].jet_ordered(1., v, 2)?;
        let b = current[indices[1]].jet_ordered(0., v, 2)?;
        let audit = compare_ordered(&a, &b, NormalAlignment::Same, 2)?;
        seam_max_normal_gap_deg = seam_max_normal_gap_deg.max(
            audit
                .normal_angle_deg
                .ok_or(ProtectedTrimModeError::UnprovedStoredMode)?,
        );
        seam_max_shape_operator_gap = seam_max_shape_operator_gap.max(
            audit
                .shape_operator_gap
                .ok_or(ProtectedTrimModeError::UnprovedStoredMode)?,
        );
    }
    let o = original[indices[0]].jet_ordered(1., 0.5, 2)?;
    let n = current[indices[0]].jet_ordered(1., 0.5, 2)?;
    let seam_center_shape_operator_change = compare_ordered(&o, &n, NormalAlignment::Same, 2)?
        .shape_operator_gap
        .ok_or(ProtectedTrimModeError::UnprovedStoredMode)?;
    if seam_max_normal_gap_deg > 1e-7
        || seam_max_shape_operator_gap > 1e-8
        || seam_center_shape_operator_change <= 1e-8
    {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    Ok(ProtectedG2MovingSeamModePreview {
        candidate_panels,
        views: reports,
        source_proofs,
        source_view_audits,
        shared_seam_indices,
        normal_matrix_rank: 3,
        max_hardpoint_gap_mm,
        seams_after,
        accepted_steps: steps,
        fixed_uv_rms_before: before.sqrt(),
        fixed_uv_rms_after: cost.sqrt(),
        shared_amplitude_mm: ticks[0] as f64 * QUANTUM,
        seam_center_displacement_mm,
        exact_canonical_second_jet_rows: 11,
        seam_max_normal_gap_deg,
        seam_max_shape_operator_gap,
        seam_center_shape_operator_change,
    })
}

pub fn three_panel_network_mode_coefficients() -> [Vec<f64>; 2] {
    let q = Polynomial::from([
        ((2, 0), 16),
        ((1, 0), -16),
        ((0, 2), 16),
        ((0, 1), -16),
        ((0, 0), 7),
    ]);
    let q0 = Polynomial::from([((0, 2), 16), ((0, 1), -16), ((0, 0), 7)]);
    let iso = Polynomial::from([((2, 0), 64), ((1, 0), -16), ((0, 0), 1)]);
    let v = Polynomial::from([((0, 2), 1), ((0, 3), -2), ((0, 4), 1)]);
    let mut k = Polynomial::new();
    for (&(_, j), &c) in &q0 {
        *k.entry((0, j)).or_default() += 308 * c;
        *k.entry((1, j)).or_default() -= 259 * c;
    }
    *k.entry((0, 0)).or_default() += 1568;
    *k.entry((1, 0)).or_default() -= 1568;
    let mut common = Polynomial::from([((3, 0), 1)]);
    for x in [&iso, &q, &q, &v, &k] {
        common = polynomial_product(&common, x);
    }
    let mut interior = Polynomial::from([((3, 0), 1), ((4, 0), -3), ((5, 0), 3), ((6, 0), -1)]);
    for x in [&q, &q, &v] {
        interior = polynomial_product(&interior, x);
    }
    std::array::from_fn(|which| {
        let p = if which == 0 { &common } else { &interior };
        let scale = if which == 0 { 2199023255552. } else { 2097152. };
        let mut out = Vec::with_capacity(143);
        for j in 0..=10 {
            for i in 0..=12 {
                let b = p
                    .iter()
                    .filter(|((a, b), _)| *a <= i && *b <= j)
                    .map(|(&(a, b), &c)| {
                        i128::from(c)
                            * i128::from(27720 / choose(12, a))
                            * i128::from(LU / choose(10, b))
                            * i128::from(choose(i, a))
                            * i128::from(choose(j, b))
                    })
                    .sum::<i128>();
                assert!(b.abs() < (1_i128 << 41));
                out.push(b as f64 / scale);
            }
        }
        out
    })
}
fn prove_three_shared_rows(left: &Surface, right: &Surface) -> R<()> {
    if !three_mode_surface(left) || !three_mode_surface(right) {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    let difference = |a: f64, b: f64| sub(a, b).ok_or(ProtectedTrimModeError::UnprovedStoredMode);
    for j in 0..11 {
        let l = &left.poles()[j * 13..j * 13 + 13];
        let r = &right.poles()[j * 13..j * 13 + 13];
        for axis in 0..3 {
            if l[12][axis] != r[0][axis] {
                return Err(ProtectedTrimModeError::UnprovedStoredMode);
            }
            let dl = difference(l[12][axis], l[11][axis])?;
            let dr = difference(r[1][axis], r[0][axis])?;
            if dl != dr {
                return Err(ProtectedTrimModeError::UnprovedStoredMode);
            }
            let ddl = difference(dl, difference(l[11][axis], l[10][axis])?)?;
            let ddr = difference(difference(r[2][axis], r[1][axis])?, dr)?;
            if ddl != ddr {
                return Err(ProtectedTrimModeError::UnprovedStoredMode);
            }
        }
    }
    Ok(())
}
fn three_mode_surface(s: &Surface) -> bool {
    let (u, v) = s.axes();
    [u, v].iter().zip([12, 10]).all(|(a, d)| {
        a.degree() == d
            && a.pole_count() == d + 1
            && a.domain() == [0., 1.]
            && a.knots()[..=d].iter().all(|x| *x == 0.)
            && a.knots()[d + 1..].iter().all(|x| *x == 1.)
    }) && s.weights().iter().all(|w| *w == 1.)
}

#[derive(Clone, Debug, PartialEq)]
pub struct ProtectedThreePanelNetworkOptions {
    pub source_ids: [String; 3],
    /// Left seam, right seam, middle interior amplitudes in mm.
    pub max_amplitudes_mm: [f64; 3],
    pub hardpoints: [Vec<[f64; 2]>; 3],
}
#[derive(Clone, Debug, PartialEq)]
pub struct ThreePanelSourceProof {
    pub source_id: String,
    pub conic_zero_homogeneous_coefficients: usize,
    pub changed_poles: usize,
    pub max_pole_displacement_mm: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct ThreePanelSeamProof {
    pub seam_index: usize,
    pub left_source_id: String,
    pub right_source_id: String,
    pub exact_canonical_second_jet_rows: usize,
    pub amplitude_mm: f64,
    pub center_displacement_mm: f64,
    pub max_normal_gap_deg: f64,
    pub max_shape_operator_gap: f64,
    pub center_shape_operator_change: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct ProtectedThreePanelNetworkPreview {
    pub candidate_panels: Vec<NativeTrimmedPhotonPanel>,
    pub views: Vec<ProtectedTrimMultiModeView>,
    pub source_proofs: [ThreePanelSourceProof; 3],
    pub source_view_audits: Vec<ProtectedCrossSourceViewAudit>,
    pub seam_proofs: Vec<ThreePanelSeamProof>,
    pub middle_amplitude_mm: f64,
    pub normal_matrix_rank: usize,
    pub initial_coupling: f64,
    pub max_hardpoint_gap_mm: f64,
    pub seams_after: Vec<[f64; 4]>,
    pub accepted_steps: usize,
    pub fixed_uv_rms_before: f64,
    pub fixed_uv_rms_after: f64,
}
fn prove_three_basis(m: &[Vec<f64>; 2]) -> R<()> {
    if m.iter()
        .any(|v| v.len() != 143 || v.iter().any(|x| !x.is_finite() || x.abs() > 1.))
    {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    for j in 0..11 {
        if m[0][j * 13 + 12] != m[0][j * 13 + 11]
            || m[0][j * 13..j * 13 + 3].iter().any(|x| *x != 0.)
            || m[1][j * 13..j * 13 + 3]
                .iter()
                .chain(&m[1][j * 13 + 10..j * 13 + 13])
                .any(|x| *x != 0.)
        {
            return Err(ProtectedTrimModeError::UnprovedStoredMode);
        }
        if (j <= 1 || j >= 9)
            && m.iter()
                .any(|v| v[j * 13..j * 13 + 13].iter().any(|x| *x != 0.))
        {
            return Err(ProtectedTrimModeError::UnprovedStoredMode);
        }
    }
    Ok(())
}
fn three_mode_zero(uv: [f64; 2], j: usize) -> bool {
    if j == 0 {
        return moving_mode_zero(uv, false);
    }
    if j == 2 {
        return moving_mode_zero(uv, true);
    }
    let [u, v] = uv;
    if !(0. ..=1.).contains(&u) || !(0. ..=1.).contains(&v) {
        return false;
    }
    if v == 0. || v == 1. {
        return true;
    }
    let value = || {
        let a = sub(mul(4., u)?, 2.)?;
        let b = sub(mul(4., v)?, 2.)?;
        sub(add(mul(a, a)?, mul(b, b)?)?, 1.)
    };
    value() == Some(0.)
}
pub(super) fn validate_three_sources(
    panels: &[NativeTrimmedPhotonPanel],
    ids: &[String; 3],
) -> R<([usize; 3], [usize; 3])> {
    validate_trimmed_panels(panels)?;
    if ids[0] == ids[1] || ids[0] == ids[2] || ids[1] == ids[2] {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    let indices = [
        source_index(panels, &ids[0])?,
        source_index(panels, &ids[1])?,
        source_index(panels, &ids[2])?,
    ];
    let mut counts = [0; 3];
    for (&i, c) in indices.iter().zip(&mut counts) {
        if !three_mode_surface(panels[i].region.surface()) {
            return Err(ProtectedTrimModeError::UnsupportedSurface {
                source_id: panels[i].source_id.clone(),
            });
        }
        *c = conic_zero_coefficients(&panels[i].region).ok_or_else(|| {
            ProtectedTrimModeError::UnsupportedConic {
                source_id: panels[i].source_id.clone(),
            }
        })?;
    }
    Ok((indices, counts))
}
type ThreeBasis = [[Vec<f64>; 3]; 3];
fn three_network_basis(m: &[Vec<f64>; 2]) -> ThreeBasis {
    let zero = vec![0.; 143];
    let mirror = (0..143)
        .map(|i| m[0][i / 13 * 13 + 12 - i % 13])
        .collect::<Vec<_>>();
    [
        [m[0].clone(), zero.clone(), zero.clone()],
        [mirror.clone(), m[0].clone(), m[1].clone()],
        [zero.clone(), mirror, zero],
    ]
}
fn three_delta(b: &[Vec<f64>; 3], k: usize, a: [f64; 3]) -> Option<f64> {
    add(
        add(mul(a[0], b[0][k])?, mul(a[1], b[1][k])?)?,
        mul(a[2], b[2][k])?,
    )
}
fn exact_three_candidate(
    original: &[Surface],
    indices: [usize; 3],
    basis: &ThreeBasis,
    ticks: [i64; 3],
) -> R<Vec<Surface>> {
    let a = ticks.map(|x| x as f64 * QUANTUM);
    let mut current = original.to_vec();
    for (j, &i) in indices.iter().enumerate() {
        let s = &original[i];
        let mut poles = s.poles().to_vec();
        for (k, p) in poles.iter_mut().enumerate() {
            let error = || ProtectedTrimModeError::InexactControlEdit { pole: k };
            let d = three_delta(&basis[j], k, a).ok_or_else(error)?;
            let z = add(p[2], d).ok_or_else(error)?;
            if sub(z, p[2]) != Some(d) {
                return Err(error());
            }
            p[2] = z;
        }
        current[i] = Surface::new(
            s.axes().0.clone(),
            s.axes().1.clone(),
            poles,
            s.weights().to_vec(),
        )?;
    }
    Ok(current)
}
fn stored_three_ticks(
    original: &[Surface],
    current: &[Surface],
    indices: [usize; 3],
    basis: &ThreeBasis,
) -> R<[i64; 3]> {
    let e = ProtectedTrimModeError::UnprovedStoredMode;
    if original.len() != current.len() {
        return Err(e);
    }
    for &i in &indices {
        if !three_mode_surface(&original[i])
            || original[i].axes() != current[i].axes()
            || original[i].weights() != current[i].weights()
        {
            return Err(e);
        }
    }
    let mid = indices[1];
    let b = &basis[1];
    let delta =
        |k: usize| sub(current[mid].poles()[k][2], original[mid].poles()[k][2]).ok_or(e.clone());
    let l = (0..11)
        .map(|j| j * 13)
        .find(|k| b[0][*k] != 0.)
        .ok_or(e.clone())?;
    let r = (0..11)
        .map(|j| j * 13 + 12)
        .find(|k| b[1][*k] != 0.)
        .ok_or(e.clone())?;
    let a0 = div(delta(l)?, b[0][l]).ok_or(e.clone())?;
    let a1 = div(delta(r)?, b[1][r]).ok_or(e.clone())?;
    let k = (0..143).find(|k| b[2][*k] != 0.).ok_or(e.clone())?;
    let ab = three_delta(b, k, [a0, a1, 0.]).ok_or(e.clone())?;
    let a2 = div(sub(delta(k)?, ab).ok_or(e.clone())?, b[2][k]).ok_or(e.clone())?;
    let a = [a0, a1, a2];
    let mut ticks = [0; 3];
    for (j, x) in a.into_iter().enumerate() {
        let t = div(x, QUANTUM).ok_or(e.clone())?;
        if t.fract() != 0. || !t.is_finite() || t.abs() > 1024000. {
            return Err(e);
        }
        ticks[j] = t as i64;
    }
    for (i, (x, y)) in original.iter().zip(current).enumerate() {
        if let Some(j) = indices.iter().position(|k| *k == i) {
            for (k, (p, q)) in x.poles().iter().zip(y.poles()).enumerate() {
                if p[..2] != q[..2]
                    || three_delta(&basis[j], k, a) != Some(sub(q[2], p[2]).ok_or(e.clone())?)
                {
                    return Err(e);
                }
            }
        } else if x != y {
            return Err(e);
        }
    }
    Ok(ticks)
}
pub(super) fn rebuild_three_panels(
    original: &[NativeTrimmedPhotonPanel],
    surfaces: &[Surface],
    ids: &[String; 3],
) -> R<Vec<NativeTrimmedPhotonPanel>> {
    let (indices, _) = validate_three_sources(original, ids)?;
    let m = three_panel_network_mode_coefficients();
    prove_three_basis(&m)?;
    let old = original
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    stored_three_ticks(&old, surfaces, indices, &three_network_basis(&m))?;
    for j in 0..2 {
        prove_three_shared_rows(&old[indices[j]], &old[indices[j + 1]])?;
        prove_three_shared_rows(&surfaces[indices[j]], &surfaces[indices[j + 1]])?;
    }
    original
        .iter()
        .zip(surfaces)
        .map(|(p, s)| {
            let loops = p.region.loops();
            let region = FreeTrimRegion::new(s.clone(), loops[0].clone(), loops[1..].to_vec())?;
            if region.loops() != loops {
                return Err(ProtectedTrimModeError::UnprovedStoredMode);
            }
            Ok(NativeTrimmedPhotonPanel {
                source_id: p.source_id.clone(),
                region,
            })
        })
        .collect()
}
fn three_objective(
    s: &[Surface],
    targets: &[Sample],
    indices: [usize; 3],
    basis: &ThreeBasis,
    derivative: bool,
) -> R<MovingNormal> {
    let vars: [Vec<PoleVariable>; 3] = std::array::from_fn(|j| {
        (0..143)
            .filter(|&k| derivative && basis[j].iter().any(|m| m[k] != 0.))
            .map(|pole_index| PoleVariable {
                pole_index,
                axis: 2,
                max_displacement_mm: 1.,
            })
            .collect()
    });
    let mut cost = 0.;
    let mut g = [0.; 3];
    let mut h = [[0.; 3]; 3];
    for t in targets {
        let r = residual(&s[t.panel], &t.target)?;
        cost += t.weight * dot4(r, r);
        if !derivative {
            continue;
        }
        let Some(j) = indices.iter().position(|i| *i == t.panel) else {
            continue;
        };
        let mut c = [[0.; 4]; 3];
        for (v, x) in vars[j]
            .iter()
            .zip(columns(&s[t.panel], &t.target, &vars[j])?)
        {
            for (a, col) in c.iter_mut().enumerate() {
                for (l, x) in x.iter().enumerate() {
                    col[l] += basis[j][a][v.pole_index] * x;
                }
            }
        }
        for (a, col) in c.iter().enumerate() {
            g[a] += t.weight * dot4(r, *col);
            for (b, x) in c.iter().enumerate() {
                h[a][b] += t.weight * dot4(*col, *x);
            }
        }
    }
    if !cost.is_finite() || g.iter().chain(h.iter().flatten()).any(|x| !x.is_finite()) {
        return Err(ProtectedTrimModeError::NoFeasibleImprovement);
    }
    Ok((cost, g, h))
}
fn three_scaled(h: [[f64; 3]; 3]) -> R<([f64; 3], [[f64; 3]; 3])> {
    let d = std::array::from_fn(|i| h[i][i].sqrt());
    if d.iter().any(|x| !x.is_finite() || *x <= 1e-12) {
        return Err(ProtectedTrimModeError::RankDeficient);
    }
    Ok((
        d,
        std::array::from_fn(|i| std::array::from_fn(|j| h[i][j] / (d[i] * d[j]))),
    ))
}
fn three_coupling(h: [[f64; 3]; 3]) -> R<f64> {
    let (_, c) = three_scaled(h)?;
    Ok(c[0][1].abs().max(c[0][2].abs()).max(c[1][2].abs()))
}
fn three_solve(h: [[f64; 3]; 3], g: [f64; 3]) -> R<[f64; 3]> {
    let (d, b) = three_scaled(h)?;
    let l00 = b[0][0].sqrt();
    let l10 = b[1][0] / l00;
    let l20 = b[2][0] / l00;
    let t = b[1][1] - l10 * l10;
    if !t.is_finite() || t <= 1e-10 {
        return Err(ProtectedTrimModeError::RankDeficient);
    }
    let l11 = t.sqrt();
    let l21 = (b[2][1] - l20 * l10) / l11;
    let t = b[2][2] - l20 * l20 - l21 * l21;
    if !t.is_finite() || t <= 1e-10 {
        return Err(ProtectedTrimModeError::RankDeficient);
    }
    let l22 = t.sqrt();
    let rhs = std::array::from_fn::<_, 3, _>(|i| -g[i] / d[i]);
    let y0 = rhs[0] / l00;
    let y1 = (rhs[1] - l10 * y0) / l11;
    let y2 = (rhs[2] - l20 * y0 - l21 * y1) / l22;
    let z2 = y2 / l22;
    let z1 = (y1 - l21 * z2) / l11;
    let z0 = (y0 - l10 * z1 - l20 * z2) / l00;
    Ok([z0 / d[0], z1 / d[1], z2 / d[2]])
}
pub fn preview_protected_three_panel_network(
    panels: &[NativeTrimmedPhotonPanel],
    seams: &[Seam],
    views: &[super::CameraStrokeView],
    options: &ProtectedThreePanelNetworkOptions,
) -> R<ProtectedThreePanelNetworkPreview> {
    let source_ids = options.source_ids.clone();
    let (indices, counts) = validate_three_sources(panels, &source_ids)?;
    if !(2..=4).contains(&views.len())
        || views.iter().map(|v| v.stroke.samples.len()).sum::<usize>() > 256
    {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    let mut ids = std::collections::BTreeSet::new();
    for v in views {
        if v.view_id.is_empty() || v.view_id.len() > 128 || !ids.insert(&v.view_id) {
            return Err(ProtectedTrimModeError::InvalidRequest);
        }
    }
    if options
        .max_amplitudes_mm
        .iter()
        .any(|x| !(QUANTUM..=1000.).contains(x))
    {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    for (j, points) in options.hardpoints.iter().enumerate() {
        if points.len() > 256 {
            return Err(ProtectedTrimModeError::InvalidRequest);
        }
        for &uv in points {
            if !three_mode_zero(uv, j) {
                return Err(ProtectedTrimModeError::UnprotectedHardpoint { uv });
            }
        }
    }
    let mut shared_seam_indices = [None, None];
    use crate::network::Edge;
    for (i, seam) in seams.iter().enumerate() {
        let mut matched = false;
        for j in 0..2 {
            let forward = seam.a.patch == indices[j]
                && seam.a.edge == Edge::UMax
                && seam.b.patch == indices[j + 1]
                && seam.b.edge == Edge::UMin;
            let backward = seam.b.patch == indices[j]
                && seam.b.edge == Edge::UMax
                && seam.a.patch == indices[j + 1]
                && seam.a.edge == Edge::UMin;
            if seam.order == 2
                && !seam.reverse
                && seam.widths[0] == seam.widths[1]
                && (forward || backward)
            {
                shared_seam_indices[j] = Some(i);
                matched = true;
            }
        }
        if !matched {
            let is_moving_edge = |e: crate::network::EdgeRef| {
                (e.patch == indices[0] && e.edge == Edge::UMax)
                    || (e.patch == indices[1] && (e.edge == Edge::UMax || e.edge == Edge::UMin))
                    || (e.patch == indices[2] && e.edge == Edge::UMin)
            };
            if is_moving_edge(seam.a) || is_moving_edge(seam.b) {
                return Err(ProtectedTrimModeError::RequiredSharedSeam);
            }
            if (indices.contains(&seam.a.patch) || indices.contains(&seam.b.patch))
                && seam.order > 1
            {
                return Err(ProtectedTrimModeError::UnsupportedSeamOrder { order: seam.order });
            }
        }
    }
    let shared_seam_indices = [
        shared_seam_indices[0].ok_or(ProtectedTrimModeError::RequiredSharedSeam)?,
        shared_seam_indices[1].ok_or(ProtectedTrimModeError::RequiredSharedSeam)?,
    ];
    let original = panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    validate_graph(&original, seams)?;
    for j in 0..2 {
        prove_three_shared_rows(&original[indices[j]], &original[indices[j + 1]])?;
    }
    let vw = multi_normalize(&views.iter().map(|v| v.view_weight).collect::<Vec<_>>())?;
    let mut ray_inputs = vec![];
    for v in views {
        let req = &v.stroke;
        validate_stroke_inputs(
            &original,
            req,
            &vec![
                CameraStrokeControls {
                    variables: vec![],
                    hardpoints: vec![]
                };
                panels.len()
            ],
        )?;
        let pixels = req.samples.iter().map(|s| s.pixel).collect::<Vec<_>>();
        let hits = map_trimmed_camera_stroke(&req.camera, panels, &pixels)?;
        ray_inputs.push((pixels, hits));
    }
    // Check source visibility before evaluating any optical target on
    // an occluder: an invisible requested source is explicitly refused.
    for (&index, id) in indices.iter().zip(&source_ids) {
        if !ray_inputs
            .iter()
            .any(|(_, hits)| hits.iter().any(|h| h.selected.hit.panel == index))
        {
            return Err(ProtectedTrimModeError::NoVisibleSource {
                source_id: id.clone(),
            });
        }
    }
    if !ray_inputs.iter().any(|(_, hits)| {
        indices
            .iter()
            .all(|i| hits.iter().any(|h| h.selected.hit.panel == *i))
    }) {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    let mut targets = vec![];
    let mut prepared = vec![];
    for ((v, &w), (pixels, hits)) in views.iter().zip(&vw).zip(ray_inputs) {
        let req = &v.stroke;
        let raw = hits.iter().map(|h| h.selected.hit).collect::<Vec<_>>();
        let before = screen_rms(&original, req, &raw)?;
        let sw = multi_normalize(&req.samples.iter().map(|s| s.weight).collect::<Vec<_>>())?;
        for (i, (h, weight)) in raw.iter().zip(sw).enumerate() {
            let weight = weight * w;
            if !weight.is_finite() || weight <= 0. {
                return Err(ProtectedTrimModeError::InvalidRequest);
            }
            targets.push(Sample {
                panel: h.panel,
                target: weighted_target(req, i, h, weight)?,
                weight,
            });
        }
        prepared.push((pixels, hits, before));
    }
    let m = three_panel_network_mode_coefficients();
    prove_three_basis(&m)?;
    let basis = three_network_basis(&m);
    let (before, _, h0) = three_objective(&original, &targets, indices, &basis, true)?;
    let mut current = original.clone();
    let mut cost = before;
    let max = options.max_amplitudes_mm.map(|x| (x / QUANTUM).floor());
    let initial_coupling = three_coupling(h0)?;
    if initial_coupling <= 1e-8 {
        return Err(ProtectedTrimModeError::RankDeficient);
    }
    let mut ticks = [0_i64; 3];
    let mut steps = 0;
    let mut tried_exact = false;
    let mut exact_refusal = None;
    for _ in 0..32 {
        let (_, g, h) = three_objective(&current, &targets, indices, &basis, true)?;
        let mut step = three_solve(h, g)?;
        for (a, v) in step.iter_mut().zip(max) {
            *a = (*a / QUANTUM).clamp(-2. * v, 2. * v);
        }
        if step.iter().any(|x| !x.is_finite()) {
            return Err(ProtectedTrimModeError::NoFeasibleImprovement);
        }
        let mut accepted = false;
        for _ in 0..16 {
            let next = std::array::from_fn(|i| {
                (ticks[i] as f64 + step[i]).round().clamp(-max[i], max[i]) as i64
            });
            if next == ticks {
                break;
            }
            match exact_three_candidate(&original, indices, &basis, next) {
                Ok(c) => {
                    tried_exact = true;
                    if let Ok((trial, _, _)) = three_objective(&c, &targets, indices, &basis, false)
                    {
                        if trial < cost {
                            current = c;
                            ticks = next;
                            cost = trial;
                            steps += 1;
                            accepted = true;
                            break;
                        }
                    }
                }
                Err(e @ ProtectedTrimModeError::InexactControlEdit { .. }) => {
                    exact_refusal = Some(e)
                }
                Err(e) => return Err(e),
            }
            step = step.map(|x| x * 0.5);
        }
        if !accepted || cost.sqrt() <= 1e-12 {
            break;
        }
    }
    if ticks.contains(&0) || steps == 0 || cost >= before {
        return Err(if tried_exact {
            ProtectedTrimModeError::NoFeasibleImprovement
        } else {
            exact_refusal.unwrap_or(ProtectedTrimModeError::NoFeasibleImprovement)
        });
    }
    if stored_three_ticks(&original, &current, indices, &basis)? != ticks {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    validate_graph(&current, seams)?;
    for j in 0..2 {
        prove_three_shared_rows(&current[indices[j]], &current[indices[j + 1]])?;
    }
    for s in &current {
        check_sampled_regularity(s)?;
    }
    let seams_after = coupled_seam_report(&current, seams)?;
    let mut max_hardpoint_gap_mm = 0.0_f64;
    for (j, &index) in indices.iter().enumerate() {
        for &uv in &options.hardpoints[j] {
            let a = original[index].jet_ordered(uv[0], uv[1], 0)?[0][0];
            let b = current[index].jet_ordered(uv[0], uv[1], 0)?[0][0];
            max_hardpoint_gap_mm =
                max_hardpoint_gap_mm.max((a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2]));
        }
    }
    if max_hardpoint_gap_mm > 1e-8 {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    let candidate_panels = rebuild_three_panels(panels, &current, &source_ids)?;
    let mut source_view_audits = vec![];
    let mut reports = vec![];
    for ((view, &w), (pixels, original_hits, before)) in views.iter().zip(&vw).zip(prepared) {
        let req = &view.stroke;
        let candidate_hits = map_trimmed_camera_stroke(&req.camera, &candidate_panels, &pixels)?;
        let mut drift = 0.0_f64;
        for (i, (a, b)) in original_hits.iter().zip(&candidate_hits).enumerate() {
            if a.selected.source_id != b.selected.source_id
                || a.skipped_foreground
                    .iter()
                    .map(|h| &h.source_id)
                    .ne(b.skipped_foreground.iter().map(|h| &h.source_id))
            {
                return Err(ProtectedTrimModeError::VisibilityChanged { sample: i });
            }
            let h = a.selected.hit;
            let p = current[h.panel].jet_ordered(h.native_uv[0], h.native_uv[1], 0)?[0][0];
            let px = req.camera.project(p)?.pixel;
            let d = (px[0] - pixels[i][0]).hypot(px[1] - pixels[i][1]);
            if !d.is_finite() || d > req.max_material_drift_px {
                return Err(CameraStrokeError::Drift {
                    sample: i,
                    gap_px: d,
                    limit_px: req.max_material_drift_px,
                }
                .into());
            }
            drift = drift.max(d);
        }
        let raw = candidate_hits
            .iter()
            .map(|h| h.selected.hit)
            .collect::<Vec<_>>();
        let after = screen_rms(&current, req, &raw)?;
        // Each visible edited source must meet the view's optical
        // contract individually; a dominant panel cannot hide another.
        for (&index, id) in indices.iter().zip(&source_ids) {
            let mut subreq = req.clone();
            subreq.samples.clear();
            let mut a = vec![];
            let mut b = vec![];
            for (i, (old, new)) in original_hits.iter().zip(&candidate_hits).enumerate() {
                if old.selected.hit.panel == index {
                    subreq.samples.push(req.samples[i]);
                    a.push(old.selected.hit);
                    b.push(new.selected.hit);
                }
            }
            if !a.is_empty() {
                let before = screen_rms(&original, &subreq, &a)?;
                let after = screen_rms(&current, &subreq, &b)?;
                source_view_audits.push(ProtectedCrossSourceViewAudit {
                    source_id: id.clone(),
                    view_id: view.view_id.clone(),
                    screen_rms_before: before,
                    screen_rms_after: after,
                    optical_accepted: required_improvement(
                        before,
                        after,
                        req.min_screen_rms_reduction,
                    ),
                });
            }
        }

        reports.push(ProtectedTrimMultiModeView {
            audit: super::MultiViewOpticalAudit {
                view_id: view.view_id.clone(),
                normalized_view_weight: w,
                screen_rms_before: before,
                screen_rms_after: after,
                required_rms_reduction: req.min_screen_rms_reduction,
                max_material_drift_px: drift,
                material_drift_limit_px: req.max_material_drift_px,
                optical_accepted: required_improvement(before, after, req.min_screen_rms_reduction),
            },
            original_hits,
            candidate_hits,
        });
    }
    if reports.iter().any(|r| !r.audit.optical_accepted) {
        return Err(ProtectedTrimModeError::ConflictingViews {
            audits: reports.into_iter().map(|r| r.audit).collect(),
        });
    }
    if source_view_audits.iter().any(|a| !a.optical_accepted) {
        return Err(ProtectedTrimModeError::ConflictingSourceViews {
            audits: source_view_audits,
        });
    }
    let source_proofs = std::array::from_fn(|j| {
        let i = indices[j];
        let gaps = original[i]
            .poles()
            .iter()
            .zip(current[i].poles())
            .map(|(a, b)| (a[2] - b[2]).abs())
            .collect::<Vec<_>>();
        ThreePanelSourceProof {
            source_id: source_ids[j].clone(),
            conic_zero_homogeneous_coefficients: counts[j],
            changed_poles: gaps.iter().filter(|x| **x > 0.).count(),
            max_pole_displacement_mm: gaps.into_iter().fold(0., f64::max),
        }
    });
    use crate::differential::{compare_ordered, NormalAlignment};
    let mut seam_proofs = vec![];
    for j in 0..2 {
        let mut normal = 0.0_f64;
        let mut shape = 0.0_f64;
        for k in 0..=64 {
            let v = k as f64 / 64.;
            let a = current[indices[j]].jet_ordered(1., v, 2)?;
            let b = current[indices[j + 1]].jet_ordered(0., v, 2)?;
            let r = compare_ordered(&a, &b, NormalAlignment::Same, 2)?;
            normal = normal.max(
                r.normal_angle_deg
                    .ok_or(ProtectedTrimModeError::UnprovedStoredMode)?,
            );
            shape = shape.max(
                r.shape_operator_gap
                    .ok_or(ProtectedTrimModeError::UnprovedStoredMode)?,
            );
        }
        let a = original[indices[j]].jet_ordered(1., 0.5, 2)?;
        let b = current[indices[j]].jet_ordered(1., 0.5, 2)?;
        let motion = (a[0][0][0] - b[0][0][0])
            .hypot(a[0][0][1] - b[0][0][1])
            .hypot(a[0][0][2] - b[0][0][2]);
        let change = compare_ordered(&a, &b, NormalAlignment::Same, 2)?
            .shape_operator_gap
            .ok_or(ProtectedTrimModeError::UnprovedStoredMode)?;
        if normal > 1e-7 || shape > 1e-8 || motion <= 1e-8 || change <= 1e-8 {
            return Err(ProtectedTrimModeError::UnprovedStoredMode);
        }
        seam_proofs.push(ThreePanelSeamProof {
            seam_index: shared_seam_indices[j],
            left_source_id: source_ids[j].clone(),
            right_source_id: source_ids[j + 1].clone(),
            exact_canonical_second_jet_rows: 11,
            amplitude_mm: ticks[j] as f64 * QUANTUM,
            center_displacement_mm: motion,
            max_normal_gap_deg: normal,
            max_shape_operator_gap: shape,
            center_shape_operator_change: change,
        });
    }
    Ok(ProtectedThreePanelNetworkPreview {
        candidate_panels,
        views: reports,
        source_proofs,
        source_view_audits,
        seam_proofs,
        normal_matrix_rank: 3,
        initial_coupling,
        max_hardpoint_gap_mm,
        seams_after,
        accepted_steps: steps,
        fixed_uv_rms_before: before.sqrt(),
        fixed_uv_rms_after: cost.sqrt(),
        middle_amplitude_mm: ticks[2] as f64 * QUANTUM,
    })
}

#[derive(Clone, Debug, PartialEq)]
pub struct ExactOpticalChartFrame {
    origin_mm: crate::Point,
    /// Chart X/Y/Z axes as signed world X/Y/Z indices ±1,±2,±3.
    axes: [i8; 3],
}
impl ExactOpticalChartFrame {
    pub fn new(origin_mm: crate::Point, axes: [i8; 3]) -> R<Self> {
        if origin_mm
            .iter()
            .any(|x| !finite_normal(*x) || x.abs() > 1e6)
        {
            return Err(ProtectedTrimModeError::InvalidRequest);
        }
        let mut used = [false; 3];
        for axis in axes {
            if !(-3..=3).contains(&axis) || axis == 0 {
                return Err(ProtectedTrimModeError::InvalidRequest);
            }
            let k = axis.unsigned_abs() as usize - 1;
            if used[k] {
                return Err(ProtectedTrimModeError::InvalidRequest);
            }
            used[k] = true;
        }
        let f = Self { origin_mm, axes };
        let x = f.vector_to_world([1., 0., 0.]);
        let y = f.vector_to_world([0., 1., 0.]);
        let z = f.vector_to_world([0., 0., 1.]);
        if crate::cross(x, y) != z {
            return Err(ProtectedTrimModeError::InvalidRequest);
        }
        Ok(f)
    }
    pub fn origin_mm(&self) -> crate::Point {
        self.origin_mm
    }
    pub fn axes(&self) -> [i8; 3] {
        self.axes
    }
    pub fn vector_to_world(&self, p: crate::Point) -> crate::Point {
        let mut out = [0.; 3];
        for (j, a) in self.axes.iter().enumerate() {
            out[a.unsigned_abs() as usize - 1] = if *a > 0 { p[j] } else { -p[j] };
        }
        out
    }
    pub fn vector_to_chart(&self, p: crate::Point) -> crate::Point {
        std::array::from_fn(|j| {
            let a = self.axes[j];
            let x = p[a.unsigned_abs() as usize - 1];
            if a > 0 {
                x
            } else {
                -x
            }
        })
    }
    /// Exact point transform; refuse binary64 translation rounding.
    pub fn point_to_world(&self, p: crate::Point) -> R<crate::Point> {
        let p = self.vector_to_world(p);
        let mut q = [0.; 3];
        for j in 0..3 {
            q[j] =
                add(p[j], self.origin_mm[j]).ok_or(ProtectedTrimModeError::UnprovedStoredMode)?;
        }
        Ok(q)
    }
    pub fn point_to_chart(&self, p: crate::Point) -> R<crate::Point> {
        let mut q = [0.; 3];
        for j in 0..3 {
            q[j] =
                sub(p[j], self.origin_mm[j]).ok_or(ProtectedTrimModeError::UnprovedStoredMode)?;
        }
        Ok(self.vector_to_chart(q))
    }
}
#[derive(Clone, Debug, PartialEq)]
pub struct ProtectedOrientedNetworkPreview {
    pub frame: ExactOpticalChartFrame,
    /// Actual native WORLD surfaces and world ray-hit points.
    pub network: ProtectedThreePanelNetworkPreview,
    pub max_world_ray_gap_mm: f64,
    pub max_world_projection_gap_px: f64,
}
fn surface_in_frame(s: &Surface, frame: &ExactOpticalChartFrame, world: bool) -> R<Surface> {
    let poles = s
        .poles()
        .iter()
        .map(|p| {
            if world {
                frame.point_to_world(*p)
            } else {
                frame.point_to_chart(*p)
            }
        })
        .collect::<R<Vec<_>>>()?;
    Ok(Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        poles,
        s.weights().to_vec(),
    )?)
}
fn panels_in_frame(
    panels: &[NativeTrimmedPhotonPanel],
    frame: &ExactOpticalChartFrame,
    world: bool,
) -> R<Vec<NativeTrimmedPhotonPanel>> {
    panels
        .iter()
        .map(|p| {
            let s = surface_in_frame(p.region.surface(), frame, world)?;
            let loops = p.region.loops();
            let region = FreeTrimRegion::new(s, loops[0].clone(), loops[1..].to_vec())?;
            if region.loops() != loops {
                return Err(ProtectedTrimModeError::UnprovedStoredMode);
            }
            Ok(NativeTrimmedPhotonPanel {
                source_id: p.source_id.clone(),
                region,
            })
        })
        .collect()
}
pub(super) fn validate_oriented_sources(
    panels: &[NativeTrimmedPhotonPanel],
    ids: &[String; 3],
    frame: &ExactOpticalChartFrame,
) -> R<()> {
    let chart = panels_in_frame(panels, frame, false)?;
    validate_three_sources(&chart, ids)?;
    if panels_in_frame(&chart, frame, true)? != panels {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    Ok(())
}
pub(super) fn rebuild_oriented_panels(
    original: &[NativeTrimmedPhotonPanel],
    world_surfaces: &[Surface],
    ids: &[String; 3],
    frame: &ExactOpticalChartFrame,
) -> R<Vec<NativeTrimmedPhotonPanel>> {
    validate_oriented_sources(original, ids, frame)?;
    let chart = panels_in_frame(original, frame, false)?;
    let chart_surfaces = world_surfaces
        .iter()
        .map(|s| surface_in_frame(s, frame, false))
        .collect::<R<Vec<_>>>()?;
    let rebuilt = rebuild_three_panels(&chart, &chart_surfaces, ids)?;
    let world = panels_in_frame(&rebuilt, frame, true)?;
    if world
        .iter()
        .map(|p| p.region.surface())
        .ne(world_surfaces.iter())
    {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    Ok(world)
}
fn view_to_chart(
    view: &super::CameraStrokeView,
    frame: &ExactOpticalChartFrame,
) -> R<super::CameraStrokeView> {
    let mut out = view.clone();
    let mut c = out.stroke.camera.calibration();
    c.origin_mm = frame.point_to_chart(c.origin_mm)?;
    c.right = frame.vector_to_chart(c.right);
    c.up = frame.vector_to_chart(c.up);
    c.forward = frame.vector_to_chart(c.forward);
    out.stroke.camera = super::PinholeCamera::new(c)?;
    let bar = out.stroke.bar;
    out.stroke.bar = super::LightBar {
        start: frame.point_to_chart(bar.start)?,
        direction: frame.vector_to_chart(bar.direction),
        length: bar.length,
    };
    Ok(out)
}
fn audit_world_support(
    h: &mut super::TrimmedSupportHit,
    panels: &[NativeTrimmedPhotonPanel],
    frame: &ExactOpticalChartFrame,
    req: &CameraStrokeRequest,
    sample: usize,
    inside: bool,
) -> R<(f64, f64)> {
    let panel = &panels[h.hit.panel];
    if panel.source_id != h.source_id {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    let uv = h.hit.native_uv;
    let loc = panel.region.classify(uv)?;
    if (inside && loc != crate::trim::TrimLocation::Inside)
        || (!inside && loc != crate::trim::TrimLocation::Outside)
    {
        return Err(ProtectedTrimModeError::VisibilityChanged { sample });
    }
    // Use actual world native surface evaluation, not transformed chart
    // hit coordinates as the world geometry oracle.
    let p = panel.region.surface().jet_ordered(uv[0], uv[1], 0)?[0][0];
    let q = frame.vector_to_world(h.hit.point_mm);
    let q: crate::Point = std::array::from_fn(|j| q[j] + frame.origin_mm[j]);
    if crate::norm(std::array::from_fn(|j| p[j] - q[j])) > 1e-7 {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    let pixel = req.samples[sample].pixel;
    let ray = req.camera.ray(pixel)?;
    let delta = std::array::from_fn(|j| p[j] - ray.origin_mm[j]);
    let t = super::dot(delta, ray.direction);
    let lift = crate::norm(std::array::from_fn(|j| delta[j] - t * ray.direction[j]));
    let projected = req.camera.project(p)?;
    let px = (projected.pixel[0] - pixel[0]).hypot(projected.pixel[1] - pixel[1]);
    if !lift.is_finite()
        || lift > 1e-7
        || !px.is_finite()
        || px > 1e-5
        || !(ray.distance_range_mm[0]..=ray.distance_range_mm[1]).contains(&t)
        || (t - h.hit.ray_distance_mm).abs() > 1e-7
        || (projected.depth_mm - h.hit.camera_depth_mm).abs() > 1e-7
    {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    h.hit.point_mm = p;
    h.hit.ray_distance_mm = t;
    h.hit.camera_depth_mm = projected.depth_mm;
    h.hit.ray_gap_mm = lift;
    h.hit.projection_gap_px = px;
    Ok((lift, px))
}
fn audit_world_hits(
    hits: &mut [TrimmedCameraHit],
    panels: &[NativeTrimmedPhotonPanel],
    frame: &ExactOpticalChartFrame,
    req: &CameraStrokeRequest,
) -> R<(f64, f64)> {
    let mut lift = 0.0_f64;
    let mut px = 0.0_f64;
    for (i, h) in hits.iter_mut().enumerate() {
        let (a, b) = audit_world_support(&mut h.selected, panels, frame, req, i, true)?;
        lift = lift.max(a);
        px = px.max(b);
        for skipped in &mut h.skipped_foreground {
            let (a, b) = audit_world_support(skipped, panels, frame, req, i, false)?;
            if skipped.hit.ray_distance_mm >= h.selected.hit.ray_distance_mm {
                return Err(ProtectedTrimModeError::VisibilityChanged { sample: i });
            }
            lift = lift.max(a);
            px = px.max(b);
        }
    }
    Ok((lift, px))
}
/// Actual calibrated WORLD geometry -> exact oriented graph chart ->
/// coupled native G2 optical edit -> exact original WORLD native net.
pub fn preview_protected_oriented_three_panel_network(
    world_panels: &[NativeTrimmedPhotonPanel],
    seams: &[Seam],
    world_views: &[super::CameraStrokeView],
    options: &ProtectedThreePanelNetworkOptions,
    frame: &ExactOpticalChartFrame,
) -> R<ProtectedOrientedNetworkPreview> {
    validate_oriented_sources(world_panels, &options.source_ids, frame)?;
    let chart_panels = panels_in_frame(world_panels, frame, false)?;
    let chart_views = world_views
        .iter()
        .map(|v| view_to_chart(v, frame))
        .collect::<R<Vec<_>>>()?;
    let mut network =
        preview_protected_three_panel_network(&chart_panels, seams, &chart_views, options)?;
    let world_candidate = panels_in_frame(&network.candidate_panels, frame, true)?;
    if panels_in_frame(&world_candidate, frame, false)? != network.candidate_panels {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    let old = world_panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    let new = world_candidate
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    let indices = [
        source_index(world_panels, &options.source_ids[0])?,
        source_index(world_panels, &options.source_ids[1])?,
        source_index(world_panels, &options.source_ids[2])?,
    ];
    for j in 0..2 {
        prove_three_shared_rows(&old[indices[j]], &old[indices[j + 1]])?;
        prove_three_shared_rows(&new[indices[j]], &new[indices[j + 1]])?;
    }
    validate_graph(&old, seams)?;
    validate_graph(&new, seams)?;
    // Re-prove exact cumulative original chart deltas after restoration.
    rebuild_oriented_panels(world_panels, &new, &options.source_ids, frame)?;
    let mut max_lift = 0.0_f64;
    let mut max_px = 0.0_f64;
    let mut source_audits = vec![];
    for (view, report) in world_views.iter().zip(&mut network.views) {
        let req = &view.stroke;
        let (a, b) = audit_world_hits(&mut report.original_hits, world_panels, frame, req)?;
        max_lift = max_lift.max(a);
        max_px = max_px.max(b);
        let (a, b) = audit_world_hits(&mut report.candidate_hits, &world_candidate, frame, req)?;
        max_lift = max_lift.max(a);
        max_px = max_px.max(b);
        let old_hits = report
            .original_hits
            .iter()
            .map(|h| h.selected.hit)
            .collect::<Vec<_>>();
        let new_hits = report
            .candidate_hits
            .iter()
            .map(|h| h.selected.hit)
            .collect::<Vec<_>>();
        let before = screen_rms(&old, req, &old_hits)?;
        let after = screen_rms(&new, req, &new_hits)?;
        if (before - report.audit.screen_rms_before).abs() > 1e-9 * (1. + before)
            || (after - report.audit.screen_rms_after).abs() > 1e-9 * (1. + after)
        {
            return Err(ProtectedTrimModeError::UnprovedStoredMode);
        }
        let mut drift = 0.0_f64;
        for (i, h) in old_hits.iter().enumerate() {
            let p = new[h.panel].jet_ordered(h.native_uv[0], h.native_uv[1], 0)?[0][0];
            let px = req.camera.project(p)?.pixel;
            let original = req.samples[i].pixel;
            let d = (px[0] - original[0]).hypot(px[1] - original[1]);
            if !d.is_finite() || d > req.max_material_drift_px {
                return Err(CameraStrokeError::Drift {
                    sample: i,
                    gap_px: d,
                    limit_px: req.max_material_drift_px,
                }
                .into());
            }
            drift = drift.max(d);
        }
        report.audit.screen_rms_before = before;
        report.audit.screen_rms_after = after;
        report.audit.max_material_drift_px = drift;
        report.audit.optical_accepted =
            required_improvement(before, after, req.min_screen_rms_reduction);
        for (&index, id) in indices.iter().zip(&options.source_ids) {
            let mut subreq = req.clone();
            subreq.samples.clear();
            let mut a = vec![];
            let mut b = vec![];
            for (i, (o, n)) in old_hits.iter().zip(&new_hits).enumerate() {
                if o.panel == index {
                    subreq.samples.push(req.samples[i]);
                    a.push(*o);
                    b.push(*n);
                }
            }
            if !a.is_empty() {
                let before = screen_rms(&old, &subreq, &a)?;
                let after = screen_rms(&new, &subreq, &b)?;
                source_audits.push(ProtectedCrossSourceViewAudit {
                    source_id: id.clone(),
                    view_id: view.view_id.clone(),
                    screen_rms_before: before,
                    screen_rms_after: after,
                    optical_accepted: required_improvement(
                        before,
                        after,
                        req.min_screen_rms_reduction,
                    ),
                });
            }
        }
    }
    if network.views.iter().any(|r| !r.audit.optical_accepted) {
        return Err(ProtectedTrimModeError::ConflictingViews {
            audits: network.views.into_iter().map(|r| r.audit).collect(),
        });
    }
    if source_audits.iter().any(|a| !a.optical_accepted) {
        return Err(ProtectedTrimModeError::ConflictingSourceViews {
            audits: source_audits,
        });
    }
    let mut hardpoint_gap = 0.0_f64;
    for (j, &index) in indices.iter().enumerate() {
        for &uv in &options.hardpoints[j] {
            let a = old[index].jet_ordered(uv[0], uv[1], 0)?[0][0];
            let b = new[index].jet_ordered(uv[0], uv[1], 0)?[0][0];
            hardpoint_gap = hardpoint_gap.max(crate::norm(std::array::from_fn(|k| a[k] - b[k])));
        }
    }
    if hardpoint_gap > 1e-8 {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    network.max_hardpoint_gap_mm = hardpoint_gap;
    network.source_view_audits = source_audits;
    network.candidate_panels = world_candidate;
    network.seams_after = coupled_seam_report(&new, seams)?;
    // Independent world intrinsic differential compatibility (not merely
    // carrying chart-space metrics through rigid transform).
    use crate::differential::{compare_ordered, NormalAlignment};
    for (j, proof) in network.seam_proofs.iter_mut().enumerate() {
        let mut normal = 0.0_f64;
        let mut shape = 0.0_f64;
        for k in 0..=64 {
            let v = k as f64 / 64.;
            let a = new[indices[j]].jet_ordered(1., v, 2)?;
            let b = new[indices[j + 1]].jet_ordered(0., v, 2)?;
            let r = compare_ordered(&a, &b, NormalAlignment::Same, 2)?;
            normal = normal.max(
                r.normal_angle_deg
                    .ok_or(ProtectedTrimModeError::UnprovedStoredMode)?,
            );
            shape = shape.max(
                r.shape_operator_gap
                    .ok_or(ProtectedTrimModeError::UnprovedStoredMode)?,
            );
        }
        let a = old[indices[j]].jet_ordered(1., 0.5, 2)?;
        let b = new[indices[j]].jet_ordered(1., 0.5, 2)?;
        let change = compare_ordered(&a, &b, NormalAlignment::Same, 2)?
            .shape_operator_gap
            .ok_or(ProtectedTrimModeError::UnprovedStoredMode)?;
        let motion = crate::norm(std::array::from_fn(|k| a[0][0][k] - b[0][0][k]));
        if normal > 1e-7
            || shape > 1e-8
            || change <= 1e-8
            || motion <= 1e-8
            || (motion - proof.center_displacement_mm).abs() > 1e-8
            || (change - proof.center_shape_operator_change).abs() > 1e-8
        {
            return Err(ProtectedTrimModeError::UnprovedStoredMode);
        }
        proof.max_normal_gap_deg = normal;
        proof.max_shape_operator_gap = shape;
        proof.center_shape_operator_change = change;
        proof.center_displacement_mm = motion;
    }
    Ok(ProtectedOrientedNetworkPreview {
        frame: frame.clone(),
        network,
        max_world_ray_gap_mm: max_lift,
        max_world_projection_gap_px: max_px,
    })
}

#[derive(Clone, Debug, PartialEq)]
pub struct ProtectedG3SourceProof {
    pub source_id: String,
    pub conic_zero_homogeneous_coefficients: usize,
    pub protected_trim_derivative_order: usize,
    pub amplitude_mm: f64,
    pub changed_poles: usize,
    pub max_pole_displacement_mm: f64,
    pub protected_hardpoint_count: usize,
}
#[derive(Clone, Debug, PartialEq)]
pub struct ProtectedG3MovingSeamModePreview {
    pub candidate_panels: Vec<NativeTrimmedPhotonPanel>,
    pub views: Vec<ProtectedTrimMultiModeView>,
    pub source_proofs: [ProtectedG3SourceProof; 2],
    pub source_view_audits: Vec<ProtectedCrossSourceViewAudit>,
    pub shared_seam_indices: Vec<usize>,
    pub normal_matrix_rank: usize,
    pub max_hardpoint_gap_mm: f64,
    pub seams_after: Vec<[f64; 4]>,
    pub accepted_steps: usize,
    pub fixed_uv_rms_before: f64,
    pub fixed_uv_rms_after: f64,
    pub shared_amplitude_mm: f64,
    pub seam_center_displacement_mm: f64,
    pub exact_canonical_third_jet_rows: usize,
    pub seam_max_curvature_gradient_gap: f64,
    pub seam_offcenter_curvature_gradient_change: f64,
    pub seam_max_normal_gap_deg: f64,
    pub seam_max_shape_operator_gap: f64,
    pub seam_center_shape_operator_change: f64,
}

/// Degree10×12 exact common moving seam, canonical s=0 fixed exterior,
/// s=1 moving seam. With t=1−s and Q=q(1,v), the cubic K below makes
/// the t and t³ coefficients of s²q²K identically zero. The independent
/// interior includes a fourth shared-edge zero, eliminating its entire
/// shared jet through order three. The conic and other prescribed
/// boundary first jets are preserved, no additional protected iso.
pub fn g3_moving_seam_mode_coefficients() -> [Vec<f64>; 2] {
    let q = Polynomial::from([
        ((2, 0), 16),
        ((1, 0), -16),
        ((0, 2), 16),
        ((0, 1), -16),
        ((0, 0), 7),
    ]);
    let q0 = Polynomial::from([((0, 2), 16), ((0, 1), -16), ((0, 0), 7)]);
    let q02 = polynomial_product(&q0, &q0);
    let t = Polynomial::from([((0, 0), 1), ((1, 0), -1)]);
    let t2 = polynomial_product(&t, &t);
    let t3 = polynomial_product(&t2, &t);
    let mut k = Polynomial::new();
    for (a, factor) in [
        (q02.clone(), 1),
        (polynomial_product(&q02, &t), 2),
        (polynomial_product(&q0, &t), 32),
        (polynomial_product(&q02, &t2), 1),
        (polynomial_product(&q0, &t2), 48),
        (t2, 256),
        (t3, -512),
    ] {
        for (key, c) in a {
            *k.entry(key).or_default() += factor * c;
        }
    }
    let v = Polynomial::from([((0, 2), 1), ((0, 3), -2), ((0, 4), 1)]);
    let mut common = Polynomial::from([((2, 0), 1)]);
    for x in [&q, &q, &v, &k] {
        common = polynomial_product(&common, x);
    }
    let mut interior = Polynomial::from([
        ((2, 0), 1),
        ((3, 0), -4),
        ((4, 0), 6),
        ((5, 0), -4),
        ((6, 0), 1),
    ]);
    for x in [&q, &q, &v] {
        interior = polynomial_product(&interior, x);
    }
    std::array::from_fn(|which| {
        let p = if which == 0 { &common } else { &interior };
        let scale = if which == 0 { 4294967296. } else { 4194304. };
        let mut out = Vec::with_capacity(143);
        for j in 0..=12 {
            for i in 0..=10 {
                let b = p
                    .iter()
                    .filter(|((a, b), _)| *a <= i && *b <= j)
                    .map(|(&(a, b), &c)| {
                        i128::from(c)
                            * i128::from(LU / choose(10, a))
                            * i128::from(27720 / choose(12, b))
                            * i128::from(choose(i, a))
                            * i128::from(choose(j, b))
                    })
                    .sum::<i128>();
                assert!(b.abs() < (1_i128 << 32));
                out.push(b as f64 / scale);
            }
        }
        out
    })
}
fn exact_row_differences(a: [f64; 4]) -> Option<[f64; 3]> {
    // Consecutive forward finite differences in one common U direction.
    let d = sub(a[1], a[0])?;
    let e = sub(a[2], a[1])?;
    let f = sub(a[3], a[2])?;
    let dd = sub(e, d)?;
    let ee = sub(f, e)?;
    Some([d, dd, sub(ee, dd)?])
}
fn prove_g3_moving_seam_basis(m: &[Vec<f64>; 2]) -> R<()> {
    if m.iter()
        .any(|v| v.len() != 143 || v.iter().any(|x| !x.is_finite() || x.abs() > 1.))
    {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    for j in 0..13 {
        let a = &m[0][j * 11..j * 11 + 11];
        let b = &m[1][j * 11..j * 11 + 11];
        // Exact first and third differences from last four coefficients.
        let d = exact_row_differences([a[10], a[9], a[8], a[7]])
            .ok_or(ProtectedTrimModeError::UnprovedStoredMode)?;
        if d[0] != 0. || d[2] != 0. || b[7..=10].iter().any(|x| *x != 0.) {
            return Err(ProtectedTrimModeError::UnprovedStoredMode);
        }
        if a[..2].iter().chain(&b[..2]).any(|x| *x != 0.)
            || ((j <= 1 || j >= 11) && a.iter().chain(b).any(|x| *x != 0.))
        {
            return Err(ProtectedTrimModeError::UnprovedStoredMode);
        }
    }
    Ok(())
}
fn prove_g3_shared_rows(left: &Surface, right: &Surface) -> R<()> {
    if !g3_moving_mode_surface(left) || !g3_moving_mode_surface(right) {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    for j in 0..13 {
        let l = &left.poles()[j * 11..j * 11 + 11];
        let r = &right.poles()[j * 11..j * 11 + 11];
        for k in 0..3 {
            if l[10][k] != r[0][k] {
                return Err(ProtectedTrimModeError::UnprovedStoredMode);
            }
            // Left backward differences are reversed into common forward
            // physical U; even order retains sign, odd order flips.
            let a = exact_row_differences([l[10][k], l[9][k], l[8][k], l[7][k]])
                .ok_or(ProtectedTrimModeError::UnprovedStoredMode)?;
            let b = exact_row_differences([r[0][k], r[1][k], r[2][k], r[3][k]])
                .ok_or(ProtectedTrimModeError::UnprovedStoredMode)?;
            if [-a[0], a[1], -a[2]] != b {
                return Err(ProtectedTrimModeError::UnprovedStoredMode);
            }
        }
    }
    Ok(())
}
fn g3_moving_mode_surface(s: &Surface) -> bool {
    let (u, v) = s.axes();
    [u, v].iter().zip([10, 12]).all(|(a, d)| {
        a.degree() == d
            && a.pole_count() == d + 1
            && a.domain() == [0., 1.]
            && a.knots()[..=d].iter().all(|x| *x == 0.)
            && a.knots()[d + 1..].iter().all(|x| *x == 1.)
    }) && s.weights().iter().all(|w| *w == 1.)
}
fn g3_mode_zero(uv: [f64; 2], mirror: bool) -> bool {
    let [u, v] = uv;
    if !(0. ..=1.).contains(&u) || !(0. ..=1.).contains(&v) {
        return false;
    }
    let s = if mirror {
        let Some(x) = sub(1., u) else {
            return false;
        };
        x
    } else {
        u
    };
    if s == 0. || v == 0. || v == 1. {
        return true;
    }
    let value = || {
        let a = sub(mul(4., s)?, 2.)?;
        let b = sub(mul(4., v)?, 2.)?;
        sub(add(mul(a, a)?, mul(b, b)?)?, 1.)
    };
    value() == Some(0.)
}
pub(super) fn validate_g3_moving_sources(
    panels: &[NativeTrimmedPhotonPanel],
    ids: &[String; 2],
) -> R<([usize; 2], [usize; 2])> {
    validate_trimmed_panels(panels)?;
    if ids[0] == ids[1] {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    let indices = [
        source_index(panels, &ids[0])?,
        source_index(panels, &ids[1])?,
    ];
    let mut counts = [0; 2];
    for (&i, c) in indices.iter().zip(&mut counts) {
        if !g3_moving_mode_surface(panels[i].region.surface()) {
            return Err(ProtectedTrimModeError::UnsupportedSurface {
                source_id: panels[i].source_id.clone(),
            });
        }
        *c = conic_zero_coefficients(&panels[i].region).ok_or_else(|| {
            ProtectedTrimModeError::UnsupportedConic {
                source_id: panels[i].source_id.clone(),
            }
        })?;
    }
    Ok((indices, counts))
}
fn g3_moving_index(i: usize, mirror: bool) -> usize {
    if mirror {
        i / 11 * 11 + 10 - i % 11
    } else {
        i
    }
}
fn exact_g3_moving_surface(
    old: &Surface,
    m: &[Vec<f64>; 2],
    ticks: [i64; 2],
    mirror: bool,
) -> R<Surface> {
    let a = ticks.map(|x| x as f64 * QUANTUM);
    let mut poles = old.poles().to_vec();
    for (i, p) in poles.iter_mut().enumerate() {
        let k = g3_moving_index(i, mirror);
        let error = || ProtectedTrimModeError::InexactControlEdit { pole: i };
        let d = multi_delta([m[0][k], m[1][k]], a).ok_or_else(error)?;
        let z = add(p[2], d).ok_or_else(error)?;
        if sub(z, p[2]) != Some(d) {
            return Err(error());
        }
        p[2] = z;
    }
    Ok(Surface::new(
        old.axes().0.clone(),
        old.axes().1.clone(),
        poles,
        old.weights().to_vec(),
    )?)
}
fn stored_g3_moving_ticks(
    old: &Surface,
    new: &Surface,
    m: &[Vec<f64>; 2],
    mirror: bool,
) -> R<[i64; 2]> {
    let error = ProtectedTrimModeError::UnprovedStoredMode;
    if !g3_moving_mode_surface(old) || old.axes() != new.axes() || old.weights() != new.weights() {
        return Err(error);
    }
    let delta = |k: usize| {
        let i = g3_moving_index(k, mirror);
        sub(new.poles()[i][2], old.poles()[i][2])
    };
    let k = (0..=12)
        .map(|j| j * 11 + 10)
        .find(|&k| m[0][k] != 0.)
        .ok_or(error.clone())?;
    let a = div(delta(k).ok_or(error.clone())?, m[0][k]).ok_or(error.clone())?;
    let k = (0..143).find(|&k| m[1][k] != 0.).ok_or(error.clone())?;
    let b = div(
        sub(
            delta(k).ok_or(error.clone())?,
            mul(a, m[0][k]).ok_or(error.clone())?,
        )
        .ok_or(error.clone())?,
        m[1][k],
    )
    .ok_or(error.clone())?;
    let mut ticks = [0; 2];
    for (i, x) in [a, b].into_iter().enumerate() {
        let t = div(x, QUANTUM).ok_or(error.clone())?;
        if !t.is_finite() || t.fract() != 0. || t.abs() > 1024000. {
            return Err(error);
        }
        ticks[i] = t as i64;
    }
    for (i, (x, y)) in old.poles().iter().zip(new.poles()).enumerate() {
        let k = g3_moving_index(i, mirror);
        let d = sub(y[2], x[2]).ok_or(error.clone())?;
        if x[..2] != y[..2] || multi_delta([m[0][k], m[1][k]], [a, b]) != Some(d) {
            return Err(error);
        }
    }
    Ok(ticks)
}
pub(super) fn rebuild_g3_moving_panels(
    original: &[NativeTrimmedPhotonPanel],
    surfaces: &[Surface],
    ids: &[String; 2],
) -> R<Vec<NativeTrimmedPhotonPanel>> {
    let (indices, _) = validate_g3_moving_sources(original, ids)?;
    if original.len() != surfaces.len() {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    let m = g3_moving_seam_mode_coefficients();
    prove_g3_moving_seam_basis(&m)?;
    let a = stored_g3_moving_ticks(
        original[indices[0]].region.surface(),
        &surfaces[indices[0]],
        &m,
        false,
    )?;
    let b = stored_g3_moving_ticks(
        original[indices[1]].region.surface(),
        &surfaces[indices[1]],
        &m,
        true,
    )?;
    prove_g3_shared_rows(
        original[indices[0]].region.surface(),
        original[indices[1]].region.surface(),
    )?;
    prove_g3_shared_rows(&surfaces[indices[0]], &surfaces[indices[1]])?;
    if a[0] != b[0] {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    original
        .iter()
        .zip(surfaces)
        .enumerate()
        .map(|(i, (p, s))| {
            if !indices.contains(&i) && p.region.surface() != s {
                return Err(ProtectedTrimModeError::UnprovedStoredMode);
            }
            let loops = p.region.loops();
            let region = FreeTrimRegion::new(s.clone(), loops[0].clone(), loops[1..].to_vec())?;
            if region.loops() != loops {
                return Err(ProtectedTrimModeError::UnprovedStoredMode);
            }
            Ok(NativeTrimmedPhotonPanel {
                source_id: p.source_id.clone(),
                region,
            })
        })
        .collect()
}
fn g3_moving_objective(
    s: &[Surface],
    targets: &[Sample],
    indices: [usize; 2],
    m: &[Vec<f64>; 2],
    derivative: bool,
) -> R<MovingNormal> {
    let vars: [Vec<PoleVariable>; 2] = std::array::from_fn(|j| {
        (0..143)
            .filter(|&i| {
                let k = g3_moving_index(i, j == 1);
                derivative && (m[0][k] != 0. || m[1][k] != 0.)
            })
            .map(|pole_index| PoleVariable {
                pole_index,
                axis: 2,
                max_displacement_mm: 1.,
            })
            .collect()
    });
    let mut value = 0.;
    let mut g = [0.; 3];
    let mut h = [[0.; 3]; 3];
    for t in targets {
        let r = residual(&s[t.panel], &t.target)?;
        value += t.weight * dot4(r, r);
        if !derivative {
            continue;
        }
        let Some(j) = indices.iter().position(|i| *i == t.panel) else {
            continue;
        };
        let mut cols = [[0.; 4]; 3];
        for (v, c) in vars[j]
            .iter()
            .zip(columns(&s[t.panel], &t.target, &vars[j])?)
        {
            let k = g3_moving_index(v.pole_index, j == 1);
            for (l, x) in c.iter().enumerate() {
                cols[0][l] += m[0][k] * x;
                cols[j + 1][l] += m[1][k] * x;
            }
        }
        for (a, col) in cols.iter().enumerate() {
            g[a] += t.weight * dot4(r, *col);
            for (b, c) in cols.iter().enumerate() {
                h[a][b] += t.weight * dot4(*col, *c);
            }
        }
    }
    if !value.is_finite() || g.iter().chain(h.iter().flatten()).any(|x| !x.is_finite()) {
        return Err(ProtectedTrimModeError::NoFeasibleImprovement);
    }
    Ok((value, g, h))
}
/// Genuine G3 coupled moving shared seam and independent interior modes.
/// Exact original and candidate whole shared position, first, second and third
/// canonical Bernstein derivative rows, equal physical transverse widths,
/// and original conic/other prescribed first jets.
pub fn preview_protected_g3_moving_seam_modes(
    panels: &[NativeTrimmedPhotonPanel],
    seams: &[Seam],
    views: &[super::CameraStrokeView],
    options: &[ProtectedTrimModeOptions; 2],
    max_seam_amplitude_mm: f64,
) -> R<ProtectedG3MovingSeamModePreview> {
    let source_ids = (*options).clone().map(|o| o.source_id);
    let (indices, counts) = validate_g3_moving_sources(panels, &source_ids)?;
    if !(2..=4).contains(&views.len())
        || views.iter().map(|v| v.stroke.samples.len()).sum::<usize>() > 256
    {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    let mut ids = std::collections::BTreeSet::new();
    for v in views {
        if v.view_id.is_empty() || v.view_id.len() > 128 || !ids.insert(&v.view_id) {
            return Err(ProtectedTrimModeError::InvalidRequest);
        }
    }
    if !(QUANTUM..=1000.).contains(&max_seam_amplitude_mm) {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    for (j, opt) in options.iter().enumerate() {
        if !(QUANTUM..=1000.).contains(&opt.max_amplitude_mm) || opt.hardpoints.len() > 256 {
            return Err(ProtectedTrimModeError::InvalidRequest);
        }
        for &uv in &opt.hardpoints {
            if !g3_mode_zero(uv, j == 1) {
                return Err(ProtectedTrimModeError::UnprotectedHardpoint { uv });
            }
        }
    }
    let mut shared_seam_indices = vec![];
    use crate::network::Edge;
    for (i, seam) in seams.iter().enumerate() {
        let forward = seam.a.patch == indices[0]
            && seam.a.edge == Edge::UMax
            && seam.b.patch == indices[1]
            && seam.b.edge == Edge::UMin;
        let backward = seam.b.patch == indices[0]
            && seam.b.edge == Edge::UMax
            && seam.a.patch == indices[1]
            && seam.a.edge == Edge::UMin;
        if seam.order == 3
            && !seam.reverse
            && seam.widths[0] == seam.widths[1]
            && (forward || backward)
        {
            shared_seam_indices.push(i);
        } else if (seam.a.patch == indices[0] && seam.a.edge == Edge::UMax)
            || (seam.b.patch == indices[0] && seam.b.edge == Edge::UMax)
            || (seam.a.patch == indices[1] && seam.a.edge == Edge::UMin)
            || (seam.b.patch == indices[1] && seam.b.edge == Edge::UMin)
        {
            return Err(ProtectedTrimModeError::RequiredSharedSeam);
        } else if (indices.contains(&seam.a.patch) || indices.contains(&seam.b.patch))
            && seam.order > 1
        {
            return Err(ProtectedTrimModeError::UnsupportedSeamOrder { order: seam.order });
        }
    }
    if shared_seam_indices.len() != 1 {
        return Err(ProtectedTrimModeError::RequiredSharedSeam);
    }
    let original = panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    validate_graph(&original, seams)?;
    prove_g3_shared_rows(&original[indices[0]], &original[indices[1]])?;
    let vw = multi_normalize(&views.iter().map(|v| v.view_weight).collect::<Vec<_>>())?;
    let mut ray_inputs = vec![];
    for v in views {
        let req = &v.stroke;
        validate_stroke_inputs(
            &original,
            req,
            &vec![
                CameraStrokeControls {
                    variables: vec![],
                    hardpoints: vec![]
                };
                panels.len()
            ],
        )?;
        let pixels = req.samples.iter().map(|s| s.pixel).collect::<Vec<_>>();
        let hits = map_trimmed_camera_stroke(&req.camera, panels, &pixels)?;
        ray_inputs.push((pixels, hits));
    }
    // Check source visibility before evaluating any optical target on
    // an occluder: an invisible requested source is explicitly refused.
    for (&index, id) in indices.iter().zip(&source_ids) {
        if !ray_inputs
            .iter()
            .any(|(_, hits)| hits.iter().any(|h| h.selected.hit.panel == index))
        {
            return Err(ProtectedTrimModeError::NoVisibleSource {
                source_id: id.clone(),
            });
        }
    }
    if !ray_inputs.iter().any(|(_, hits)| {
        indices
            .iter()
            .all(|i| hits.iter().any(|h| h.selected.hit.panel == *i))
    }) {
        return Err(ProtectedTrimModeError::InvalidRequest);
    }
    let mut targets = vec![];
    let mut prepared = vec![];
    for ((v, &w), (pixels, hits)) in views.iter().zip(&vw).zip(ray_inputs) {
        let req = &v.stroke;
        let raw = hits.iter().map(|h| h.selected.hit).collect::<Vec<_>>();
        let before = screen_rms(&original, req, &raw)?;
        let sw = multi_normalize(&req.samples.iter().map(|s| s.weight).collect::<Vec<_>>())?;
        for (i, (h, weight)) in raw.iter().zip(sw).enumerate() {
            let weight = weight * w;
            if !weight.is_finite() || weight <= 0. {
                return Err(ProtectedTrimModeError::InvalidRequest);
            }
            targets.push(Sample {
                panel: h.panel,
                target: weighted_target(req, i, h, weight)?,
                weight,
            });
        }
        prepared.push((pixels, hits, before));
    }
    let m = g3_moving_seam_mode_coefficients();
    prove_g3_moving_seam_basis(&m)?;
    let (before, _, _) = g3_moving_objective(&original, &targets, indices, &m, false)?;
    let mut current = original.clone();
    let mut cost = before;
    let max = [
        max_seam_amplitude_mm,
        options[0].max_amplitude_mm,
        options[1].max_amplitude_mm,
    ]
    .map(|x| (x / QUANTUM).floor());
    let mut ticks = [0_i64; 3];
    let mut steps = 0;
    let mut tried_exact = false;
    let mut exact_refusal = None;
    for _ in 0..32 {
        let (_, g, h) = g3_moving_objective(&current, &targets, indices, &m, true)?;
        // Shared column couples both source supports; local interior
        // columns have disjoint observed rows. Exact 3×3 arrowhead
        // Schur complement, refusing poorly conditioned rank.
        let d1 = h[1][1];
        let d2 = h[2][2];
        if h[0][0] <= 1e-24 || d1 <= 1e-24 || d2 <= 1e-24 {
            return Err(ProtectedTrimModeError::RankDeficient);
        }
        let schur = h[0][0] - h[0][1] * h[0][1] / d1 - h[0][2] * h[0][2] / d2;
        if !schur.is_finite() || schur <= 1e-10 * h[0][0] {
            return Err(ProtectedTrimModeError::RankDeficient);
        }
        let x0 = (-g[0] + h[0][1] * g[1] / d1 + h[0][2] * g[2] / d2) / schur;
        let mut step = [x0, (-g[1] - h[0][1] * x0) / d1, (-g[2] - h[0][2] * x0) / d2];
        for (a, v) in step.iter_mut().zip(max) {
            *a = (*a / QUANTUM).clamp(-2. * v, 2. * v);
        }
        if step.iter().any(|x| !x.is_finite()) {
            return Err(ProtectedTrimModeError::NoFeasibleImprovement);
        }
        let mut accepted = false;
        for _ in 0..16 {
            let next = std::array::from_fn(|i| {
                (ticks[i] as f64 + step[i]).round().clamp(-max[i], max[i]) as i64
            });
            if next == ticks {
                break;
            }
            match (
                exact_g3_moving_surface(&original[indices[0]], &m, [next[0], next[1]], false),
                exact_g3_moving_surface(&original[indices[1]], &m, [next[0], next[2]], true),
            ) {
                (Ok(a), Ok(b)) => {
                    tried_exact = true;
                    let mut c = current.clone();
                    c[indices[0]] = a;
                    c[indices[1]] = b;
                    if let Ok((trial, _, _)) = g3_moving_objective(&c, &targets, indices, &m, false)
                    {
                        if trial < cost {
                            current = c;
                            ticks = next;
                            cost = trial;
                            steps += 1;
                            accepted = true;
                            break;
                        }
                    }
                }
                (Err(e @ ProtectedTrimModeError::InexactControlEdit { .. }), _)
                | (_, Err(e @ ProtectedTrimModeError::InexactControlEdit { .. })) => {
                    exact_refusal = Some(e)
                }
                (Err(e), _) | (_, Err(e)) => return Err(e),
            }
            step = step.map(|x| x * 0.5);
        }
        if !accepted || cost.sqrt() <= 1e-12 {
            break;
        }
    }
    if ticks.contains(&0) || steps == 0 || cost >= before {
        return Err(if tried_exact {
            ProtectedTrimModeError::NoFeasibleImprovement
        } else {
            exact_refusal.unwrap_or(ProtectedTrimModeError::NoFeasibleImprovement)
        });
    }
    for (j, &index) in indices.iter().enumerate() {
        if stored_g3_moving_ticks(&original[index], &current[index], &m, j == 1)?
            != [ticks[0], ticks[j + 1]]
        {
            return Err(ProtectedTrimModeError::UnprovedStoredMode);
        }
    }
    validate_graph(&current, seams)?;
    prove_g3_shared_rows(&current[indices[0]], &current[indices[1]])?;
    for s in &current {
        check_sampled_regularity(s)?;
    }
    let seams_after = coupled_seam_report(&current, seams)?;
    let mut max_hardpoint_gap_mm = 0.0_f64;
    for (j, &index) in indices.iter().enumerate() {
        for &uv in &options[j].hardpoints {
            let a = original[index].jet_ordered(uv[0], uv[1], 0)?[0][0];
            let b = current[index].jet_ordered(uv[0], uv[1], 0)?[0][0];
            max_hardpoint_gap_mm =
                max_hardpoint_gap_mm.max((a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2]));
        }
    }
    if max_hardpoint_gap_mm > 1e-8 {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    let candidate_panels = rebuild_g3_moving_panels(panels, &current, &source_ids)?;
    let mut source_view_audits = vec![];
    let mut reports = vec![];
    for ((view, &w), (pixels, original_hits, before)) in views.iter().zip(&vw).zip(prepared) {
        let req = &view.stroke;
        let candidate_hits = map_trimmed_camera_stroke(&req.camera, &candidate_panels, &pixels)?;
        let mut drift = 0.0_f64;
        for (i, (a, b)) in original_hits.iter().zip(&candidate_hits).enumerate() {
            if a.selected.source_id != b.selected.source_id
                || a.skipped_foreground
                    .iter()
                    .map(|h| &h.source_id)
                    .ne(b.skipped_foreground.iter().map(|h| &h.source_id))
            {
                return Err(ProtectedTrimModeError::VisibilityChanged { sample: i });
            }
            let h = a.selected.hit;
            let p = current[h.panel].jet_ordered(h.native_uv[0], h.native_uv[1], 0)?[0][0];
            let px = req.camera.project(p)?.pixel;
            let d = (px[0] - pixels[i][0]).hypot(px[1] - pixels[i][1]);
            if !d.is_finite() || d > req.max_material_drift_px {
                return Err(CameraStrokeError::Drift {
                    sample: i,
                    gap_px: d,
                    limit_px: req.max_material_drift_px,
                }
                .into());
            }
            drift = drift.max(d);
        }
        let raw = candidate_hits
            .iter()
            .map(|h| h.selected.hit)
            .collect::<Vec<_>>();
        let after = screen_rms(&current, req, &raw)?;
        // Each visible edited source must meet the view's optical
        // contract individually; a dominant panel cannot hide another.
        for (&index, id) in indices.iter().zip(&source_ids) {
            let mut subreq = req.clone();
            subreq.samples.clear();
            let mut a = vec![];
            let mut b = vec![];
            for (i, (old, new)) in original_hits.iter().zip(&candidate_hits).enumerate() {
                if old.selected.hit.panel == index {
                    subreq.samples.push(req.samples[i]);
                    a.push(old.selected.hit);
                    b.push(new.selected.hit);
                }
            }
            if !a.is_empty() {
                let before = screen_rms(&original, &subreq, &a)?;
                let after = screen_rms(&current, &subreq, &b)?;
                source_view_audits.push(ProtectedCrossSourceViewAudit {
                    source_id: id.clone(),
                    view_id: view.view_id.clone(),
                    screen_rms_before: before,
                    screen_rms_after: after,
                    optical_accepted: required_improvement(
                        before,
                        after,
                        req.min_screen_rms_reduction,
                    ),
                });
            }
        }

        reports.push(ProtectedTrimMultiModeView {
            audit: super::MultiViewOpticalAudit {
                view_id: view.view_id.clone(),
                normalized_view_weight: w,
                screen_rms_before: before,
                screen_rms_after: after,
                required_rms_reduction: req.min_screen_rms_reduction,
                max_material_drift_px: drift,
                material_drift_limit_px: req.max_material_drift_px,
                optical_accepted: required_improvement(before, after, req.min_screen_rms_reduction),
            },
            original_hits,
            candidate_hits,
        });
    }
    if reports.iter().any(|r| !r.audit.optical_accepted) {
        return Err(ProtectedTrimModeError::ConflictingViews {
            audits: reports.into_iter().map(|r| r.audit).collect(),
        });
    }
    if source_view_audits.iter().any(|a| !a.optical_accepted) {
        return Err(ProtectedTrimModeError::ConflictingSourceViews {
            audits: source_view_audits,
        });
    }
    let source_proofs = std::array::from_fn(|j| {
        let i = indices[j];
        let gaps = original[i]
            .poles()
            .iter()
            .zip(current[i].poles())
            .map(|(a, b)| (a[2] - b[2]).abs())
            .collect::<Vec<_>>();
        ProtectedG3SourceProof {
            source_id: source_ids[j].clone(),
            conic_zero_homogeneous_coefficients: counts[j],
            protected_trim_derivative_order: 1,
            amplitude_mm: ticks[j + 1] as f64 * QUANTUM,
            changed_poles: gaps.iter().filter(|x| **x > 0.).count(),
            max_pole_displacement_mm: gaps.into_iter().fold(0., f64::max),
            protected_hardpoint_count: options[j].hardpoints.len(),
        }
    });
    // Actual native seam center displacement (not control-net movement).
    let old = original[indices[0]].jet_ordered(1., 0.5, 0)?[0][0];
    let new = current[indices[0]].jet_ordered(1., 0.5, 0)?[0][0];
    let seam_center_displacement_mm = (new[0] - old[0])
        .hypot(new[1] - old[1])
        .hypot(new[2] - old[2]);
    if seam_center_displacement_mm <= 1e-8 {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    use crate::differential::{compare_ordered, NormalAlignment};
    let mut seam_max_normal_gap_deg = 0.0_f64;
    let mut seam_max_shape_operator_gap = 0.0_f64;
    let mut seam_max_curvature_gradient_gap = 0.0_f64;
    for j in 0..=64 {
        let v = j as f64 / 64.;
        let a = current[indices[0]].jet_ordered(1., v, 3)?;
        let b = current[indices[1]].jet_ordered(0., v, 3)?;
        let audit = compare_ordered(&a, &b, NormalAlignment::Same, 3)?;
        seam_max_normal_gap_deg = seam_max_normal_gap_deg.max(
            audit
                .normal_angle_deg
                .ok_or(ProtectedTrimModeError::UnprovedStoredMode)?,
        );
        seam_max_shape_operator_gap = seam_max_shape_operator_gap.max(
            audit
                .shape_operator_gap
                .ok_or(ProtectedTrimModeError::UnprovedStoredMode)?,
        );
        seam_max_curvature_gradient_gap = seam_max_curvature_gradient_gap.max(
            audit
                .curvature_gradient_gap
                .ok_or(ProtectedTrimModeError::UnprovedStoredMode)?,
        );
    }
    let o = original[indices[0]].jet_ordered(1., 0.5, 2)?;
    let n = current[indices[0]].jet_ordered(1., 0.5, 2)?;
    let seam_center_shape_operator_change = compare_ordered(&o, &n, NormalAlignment::Same, 2)?
        .shape_operator_gap
        .ok_or(ProtectedTrimModeError::UnprovedStoredMode)?;
    let a = original[indices[0]].jet_ordered(1., 0.375, 3)?;
    let b = current[indices[0]].jet_ordered(1., 0.375, 3)?;
    let seam_offcenter_curvature_gradient_change =
        compare_ordered(&a, &b, NormalAlignment::Same, 3)?
            .curvature_gradient_gap
            .ok_or(ProtectedTrimModeError::UnprovedStoredMode)?;
    if seam_max_curvature_gradient_gap > 1e-8 || seam_offcenter_curvature_gradient_change <= 1e-8 {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    if seam_max_normal_gap_deg > 1e-7
        || seam_max_shape_operator_gap > 1e-8
        || seam_center_shape_operator_change <= 1e-8
    {
        return Err(ProtectedTrimModeError::UnprovedStoredMode);
    }
    Ok(ProtectedG3MovingSeamModePreview {
        candidate_panels,
        views: reports,
        source_proofs,
        source_view_audits,
        shared_seam_indices,
        normal_matrix_rank: 3,
        max_hardpoint_gap_mm,
        seams_after,
        accepted_steps: steps,
        fixed_uv_rms_before: before.sqrt(),
        fixed_uv_rms_after: cost.sqrt(),
        shared_amplitude_mm: ticks[0] as f64 * QUANTUM,
        seam_center_displacement_mm,
        exact_canonical_third_jet_rows: 13,
        seam_max_curvature_gradient_gap,
        seam_offcenter_curvature_gradient_change,
        seam_max_normal_gap_deg,
        seam_max_shape_operator_gap,
        seam_center_shape_operator_change,
    })
}
