//! Bounded, deterministic design alternatives on a guarded native spline graph.
//! Every accepted alternative is an immutable, revision-bound hard-constraint
//! proposal; ranking never overrides geometric admission or source locks.
use crate::{
    energy::surface_energy,
    network::{Edit, NetworkError},
    nurbs::Surface,
    spline_network::{SplineCandidate, SplineDocument, SplineProposal},
    Point,
};

const TOL_MM: f64 = 1e-8;
const MAX_VARIANTS: usize = 32;
const MAX_POLES: usize = 256;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SourceLock {
    Pole { patch: usize, u: usize, v: usize },
    Point { patch: usize, uv: [f64; 2] },
}

#[derive(Clone, Debug, PartialEq)]
pub struct HandleSweep {
    pub patch: usize,
    /// Native knot-domain coordinates, not normalized UV.
    pub uv: [f64; 2],
    /// World-space direction; normalized on admission.
    pub direction: Point,
    /// Signed offsets in mm from the original native handle point.
    pub levels_mm: Vec<f64>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MultiverseOptions {
    pub max_pole_displacement_mm: f64,
    pub minimum_rms_separation_mm: f64,
    pub energy_subdivisions: usize,
    pub variation_length_mm: f64,
}
impl Default for MultiverseOptions {
    fn default() -> Self {
        Self {
            max_pole_displacement_mm: 20.,
            minimum_rms_separation_mm: 0.05,
            energy_subdivisions: 2,
            variation_length_mm: 10.,
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct MultiverseRequest {
    pub shared_locks: Vec<SourceLock>,
    /// Cartesian product, in supplied order, with bounded total size.
    pub handles: Vec<HandleSweep>,
    pub options: MultiverseOptions,
}

/// One native world-point handle shared by a set of linked design states.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CoupledHandle {
    pub patch: usize,
    pub uv: [f64; 2],
    /// World-space direction, normalized on admission.
    pub direction: Point,
}

/// Ordered, sparse physical recipes rather than a Cartesian product.
/// Each row contains one signed offset in mm per handle, and its row
/// index is the stable report/candidate ID. Only these rows are solved.
#[derive(Clone, Debug, PartialEq)]
pub struct CoupledVariantRequest {
    pub shared_locks: Vec<SourceLock>,
    pub handles: Vec<CoupledHandle>,
    pub offsets_mm: Vec<Vec<f64>>,
    pub options: MultiverseOptions,
}

/// A preferred (not hard-constrained) physical native point. Relative
/// world displacement is resolved once against the immutable source.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PreferenceTarget {
    pub patch: usize,
    pub uv: [f64; 2],
    pub preferred_offset_mm: Point,
    pub weight: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PreferenceResidual {
    pub actual_mm: Point,
    pub target_mm: Point,
    pub error_mm: f64,
    pub weight: f64,
}

#[derive(Clone, Copy)]
struct ResolvedPreference {
    patch: usize,
    uv: [f64; 2],
    target_mm: Point,
    weight: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VariantMetrics {
    /// Fixed ordered basis and weights make pole distances comparable.
    pub rms_displacement_mm: f64,
    pub max_pole_displacement_mm: f64,
    pub area_mm2: f64,
    pub bending: f64,
    pub variation_per_mm2: f64,
    /// Bending + variation_length_mm² * variation.
    pub fairness: f64,
    /// Weighted RMS world-point preference error, zero for no preferences.
    /// Preference targets do not become hard rows or relax existing locks.
    pub weighted_preference_rms_mm: f64,
    pub max_lock_residual_mm: f64,
    pub max_handle_residual_mm: f64,
    pub max_seam_residual: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum VariantRejection {
    Network(NetworkError),
    NonFiniteOrInvalidResult,
    MovementLimit { measured_mm: f64, limit_mm: f64 },
    SourceDuplicate { rms_mm: f64 },
    VariantDuplicate { preferred_id: usize, rms_mm: f64 },
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum VariantState {
    Feasible {
        metrics: VariantMetrics,
        /// One-based index among admitted, distinct alternatives.
        rank: usize,
        /// One-based Pareto front before diversity suppression.
        pareto_front: usize,
    },
    Rejected(VariantRejection),
}

#[derive(Clone, Debug, PartialEq)]
pub struct VariantReport {
    pub id: usize,
    pub offsets_mm: Vec<f64>,
    pub state: VariantState,
    /// Independently evaluated for geometrically admitted alternatives,
    /// including subsequent duplicate suppression. No diagnostics are
    /// manufactured for a failed native proposal.
    pub preference_residuals: Vec<PreferenceResidual>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MultiverseError {
    InvalidInput,
    UnguardedNetwork,
    UnknownVariant,
    RejectedVariant,
    Commit(NetworkError),
}

/// Reports and candidates are read-only. Selection consumes the set; the
/// ordinary spline document independently replays and validates its proposal.
#[derive(Debug)]
pub struct VariantSet {
    revision: u64,
    reports: Vec<VariantReport>,
    proposals: Vec<Option<SplineProposal>>,
    ranked: Vec<usize>,
    minimum_pairwise_rms_mm: Option<f64>,
}
impl VariantSet {
    pub fn source_revision(&self) -> u64 {
        self.revision
    }
    pub fn reports(&self) -> &[VariantReport] {
        &self.reports
    }
    pub fn ranked_ids(&self) -> &[usize] {
        &self.ranked
    }
    pub fn minimum_pairwise_rms_mm(&self) -> Option<f64> {
        self.minimum_pairwise_rms_mm
    }
    pub fn candidate(&self, id: usize) -> Option<&SplineCandidate> {
        self.proposals
            .get(id)?
            .as_ref()
            .map(SplineProposal::candidate)
    }
    pub fn commit(
        mut self,
        document: &mut SplineDocument,
        id: usize,
    ) -> Result<(), MultiverseError> {
        let slot = self
            .proposals
            .get_mut(id)
            .ok_or(MultiverseError::UnknownVariant)?;
        let proposal = slot.take().ok_or(MultiverseError::RejectedVariant)?;
        document.commit(proposal).map_err(MultiverseError::Commit)
    }
}

fn point_distance(a: Point, b: Point) -> f64 {
    a.into_iter()
        .zip(b)
        .fold(0.0_f64, |d, (x, y)| d.hypot(x - y))
}

fn point_on(surfaces: &[Surface], patch: usize, uv: [f64; 2]) -> Option<Point> {
    Some(surfaces.get(patch)?.jet_ordered(uv[0], uv[1], 0).ok()?[0][0])
}
fn pole_on(surfaces: &[Surface], patch: usize, u: usize, v: usize) -> Option<Point> {
    let s = surfaces.get(patch)?;
    let (a, b) = s.axes();
    if u >= a.pole_count() || v >= b.pole_count() {
        return None;
    }
    s.poles().get(v * a.pole_count() + u).copied()
}
fn actual(surfaces: &[Surface], e: Edit) -> Option<Point> {
    match e {
        Edit::Pole { patch, u, v, .. } => pole_on(surfaces, patch, u, v),
        Edit::Point { patch, uv, .. } => point_on(surfaces, patch, uv),
    }
}
fn residual(surfaces: &[Surface], edits: &[Edit]) -> Option<f64> {
    let mut max = 0.0_f64;
    for &edit in edits {
        let target = match edit {
            Edit::Pole { target, .. } | Edit::Point { target, .. } => target,
        };
        let d = point_distance(actual(surfaces, edit)?, target);
        if !d.is_finite() || d > TOL_MM {
            return None;
        }
        max = max.max(d);
    }
    Some(max)
}

fn pole_metrics(a: &[Surface], b: &[Surface]) -> Option<(f64, f64)> {
    if a.len() != b.len() || a.is_empty() {
        return None;
    }
    let mut norm = 0.0_f64;
    let mut max = 0.0_f64;
    let mut n = 0;
    for (s, t) in a.iter().zip(b) {
        if s.axes() != t.axes() || s.weights() != t.weights() || s.poles().len() != t.poles().len()
        {
            return None;
        }
        for (&p, &q) in s.poles().iter().zip(t.poles()) {
            let d = point_distance(p, q);
            if !d.is_finite() {
                return None;
            }
            norm = norm.hypot(d);
            max = max.max(d);
            n += 1;
        }
    }
    let rms = norm / (n as f64).sqrt();
    rms.is_finite().then_some((rms, max))
}

fn evaluate_preferences(
    surfaces: &[Surface],
    preferences: &[ResolvedPreference],
) -> Option<(f64, Vec<PreferenceResidual>)> {
    let mut residuals = Vec::with_capacity(preferences.len());
    let mut numerator = 0.0_f64;
    let mut weight_sum = 0.0_f64;
    for p in preferences {
        let actual_mm = point_on(surfaces, p.patch, p.uv)?;
        let error_mm = point_distance(actual_mm, p.target_mm);
        if !error_mm.is_finite() {
            return None;
        }
        numerator = numerator.hypot(p.weight.sqrt() * error_mm);
        weight_sum += p.weight;
        residuals.push(PreferenceResidual {
            actual_mm,
            target_mm: p.target_mm,
            error_mm,
            weight: p.weight,
        });
    }
    let rms = if preferences.is_empty() {
        0.0
    } else {
        numerator / weight_sum.sqrt()
    };
    rms.is_finite().then_some((rms, residuals))
}

fn metrics(
    source: &[Surface],
    candidate: &SplineCandidate,
    locks: &[Edit],
    handles: &[Edit],
    preferences: &[ResolvedPreference],
    o: MultiverseOptions,
) -> Result<(VariantMetrics, Vec<PreferenceResidual>), VariantRejection> {
    let invalid = VariantRejection::NonFiniteOrInvalidResult;
    let (rms, maximum) = pole_metrics(source, &candidate.surfaces).ok_or(invalid)?;
    let max_lock_residual_mm = residual(&candidate.surfaces, locks).ok_or(invalid)?;
    let max_handle_residual_mm = residual(&candidate.surfaces, handles).ok_or(invalid)?;
    if !candidate.max_seam_residual.is_finite()
        || candidate.max_seam_residual > TOL_MM
        || !candidate.max_edit_residual.is_finite()
        || candidate.max_edit_residual > TOL_MM
    {
        return Err(invalid);
    }
    if maximum > o.max_pole_displacement_mm {
        return Err(VariantRejection::MovementLimit {
            measured_mm: maximum,
            limit_mm: o.max_pole_displacement_mm,
        });
    }
    if rms < o.minimum_rms_separation_mm {
        return Err(VariantRejection::SourceDuplicate { rms_mm: rms });
    }
    let mut area = 0.;
    let mut bending = 0.;
    let mut variation = 0.;
    for s in &candidate.surfaces {
        let e = surface_energy(s, o.energy_subdivisions)
            .map_err(|e| VariantRejection::Network(NetworkError::Geometry(e)))?;
        area += e.area_mm2;
        bending += e.bending;
        variation += e.variation;
    }
    let fairness = bending + o.variation_length_mm.powi(2) * variation;
    if ![area, bending, variation, fairness]
        .iter()
        .all(|x| x.is_finite() && *x >= 0.)
        || area <= 0.
    {
        return Err(invalid);
    }
    let (weighted_preference_rms_mm, preference_residuals) =
        evaluate_preferences(&candidate.surfaces, preferences).ok_or(invalid)?;
    Ok((
        VariantMetrics {
            rms_displacement_mm: rms,
            max_pole_displacement_mm: maximum,
            area_mm2: area,
            bending,
            variation_per_mm2: variation,
            fairness,
            weighted_preference_rms_mm,
            max_lock_residual_mm,
            max_handle_residual_mm,
            max_seam_residual: candidate.max_seam_residual,
        },
        preference_residuals,
    ))
}

fn dominates(a: VariantMetrics, b: VariantMetrics) -> bool {
    a.fairness <= b.fairness
        && a.rms_displacement_mm <= b.rms_displacement_mm
        && a.weighted_preference_rms_mm <= b.weighted_preference_rms_mm
        && (a.fairness < b.fairness
            || a.rms_displacement_mm < b.rms_displacement_mm
            || a.weighted_preference_rms_mm < b.weighted_preference_rms_mm)
}

/// Deterministic nondominated fronts. Within one front prefer the
/// declared physical preference RMS, then fairness, displacement RMS,
/// then original Cartesian-product ID. No weighted blend of unlike units.
fn ordered_fronts(
    mut pending: Vec<(usize, VariantMetrics)>,
) -> Vec<(usize, VariantMetrics, usize)> {
    let mut result = Vec::with_capacity(pending.len());
    let mut layer = 1;
    while !pending.is_empty() {
        let mut front: Vec<_> = pending
            .iter()
            .copied()
            .filter(|&(_, b)| !pending.iter().any(|&(_, a)| dominates(a, b)))
            .collect();
        front.sort_by(|a, b| {
            a.1.weighted_preference_rms_mm
                .total_cmp(&b.1.weighted_preference_rms_mm)
                .then_with(|| a.1.fairness.total_cmp(&b.1.fairness))
                .then_with(|| a.1.rms_displacement_mm.total_cmp(&b.1.rms_displacement_mm))
                .then_with(|| a.0.cmp(&b.0))
        });
        pending.retain(|(id, _)| !front.iter().any(|(f, _)| id == f));
        result.extend(front.into_iter().map(|(id, m)| (id, m, layer)));
        layer += 1;
    }
    result
}

pub fn generate_variants(
    document: &SplineDocument,
    request: &MultiverseRequest,
) -> Result<VariantSet, MultiverseError> {
    generate_variants_with_preferences(document, request, &[])
}

/// Evaluate up to 16 source-relative world-point preferences as a
/// separate third objective. The exact same geometry solver and hard
/// rows are used; preferences affect only independent post-solve ranking.
pub fn generate_variants_with_preferences(
    document: &SplineDocument,
    request: &MultiverseRequest,
    preferences: &[PreferenceTarget],
) -> Result<VariantSet, MultiverseError> {
    // Preserve the original precedence: an unguarded network is never
    // admitted even if an additional request field is invalid.
    if document.network().projected_normals().is_none() {
        return Err(MultiverseError::UnguardedNetwork);
    }
    let invalid = MultiverseError::InvalidInput;
    if !(1..=4).contains(&request.handles.len()) {
        return Err(invalid);
    }
    let mut count = 1usize;
    for h in &request.handles {
        if !(1..=8).contains(&h.levels_mm.len())
            || !h.levels_mm.iter().all(|x| x.is_finite() && x.abs() <= 1e6)
        {
            return Err(invalid);
        }
        count = count.checked_mul(h.levels_mm.len()).ok_or(invalid)?;
        if count > MAX_VARIANTS {
            return Err(invalid);
        }
    }
    let handles: Vec<_> = request
        .handles
        .iter()
        .map(|h| CoupledHandle {
            patch: h.patch,
            uv: h.uv,
            direction: h.direction,
        })
        .collect();
    let recipes: Vec<_> = (0..count)
        .map(|mut index| {
            let mut levels = vec![0.; handles.len()];
            for k in (0..handles.len()).rev() {
                let values = &request.handles[k].levels_mm;
                levels[k] = values[index % values.len()];
                index /= values.len();
            }
            levels
        })
        .collect();
    generate_recipe_variants(
        document,
        &request.shared_locks,
        &handles,
        &recipes,
        request.options,
        preferences,
    )
}

/// Compare 1..32 explicitly linked alternatives across 1..4 native
/// handles. No independent combination is synthesized. Hard rows,
/// projected regularity, geometric admission, preference ranking,
/// diversity and revision-bound commit are identical to the original
/// Cartesian generator. Malformed matrix or handle data reject the
/// whole request; incompatible individual rows retain typed refusals.
pub fn generate_coupled_variants(
    document: &SplineDocument,
    request: &CoupledVariantRequest,
    preferences: &[PreferenceTarget],
) -> Result<VariantSet, MultiverseError> {
    generate_recipe_variants(
        document,
        &request.shared_locks,
        &request.handles,
        &request.offsets_mm,
        request.options,
        preferences,
    )
}

fn generate_recipe_variants(
    document: &SplineDocument,
    shared_locks: &[SourceLock],
    sites: &[CoupledHandle],
    recipes: &[Vec<f64>],
    o: MultiverseOptions,
    preferences: &[PreferenceTarget],
) -> Result<VariantSet, MultiverseError> {
    let invalid = MultiverseError::InvalidInput;
    let source = document.network().surfaces();
    if document.network().projected_normals().is_none() {
        return Err(MultiverseError::UnguardedNetwork);
    }
    if source.is_empty()
        || source.len() > 8
        || source.iter().map(|s| s.poles().len()).sum::<usize>() > MAX_POLES
        || shared_locks.is_empty()
        || shared_locks.len() > 256
        || preferences.len() > 16
        || !(1..=4).contains(&sites.len())
        || !(1..=MAX_VARIANTS).contains(&recipes.len())
        || recipes.iter().any(|row| {
            row.len() != sites.len() || row.iter().any(|x| !x.is_finite() || x.abs() > 1e6)
        })
        || !o.max_pole_displacement_mm.is_finite()
        || o.max_pole_displacement_mm <= 0.
        || !o.minimum_rms_separation_mm.is_finite()
        || o.minimum_rms_separation_mm <= 0.
        || o.minimum_rms_separation_mm > o.max_pole_displacement_mm
        || !(1..=4).contains(&o.energy_subdivisions)
        || !(0.0..=1000.0).contains(&o.variation_length_mm)
    {
        return Err(invalid);
    }
    let locks = shared_locks
        .iter()
        .map(|lock| match *lock {
            SourceLock::Pole { patch, u, v } => Some(Edit::Pole {
                patch,
                u,
                v,
                target: pole_on(source, patch, u, v)?,
            }),
            SourceLock::Point { patch, uv } => Some(Edit::Point {
                patch,
                uv,
                target: point_on(source, patch, uv)?,
            }),
        })
        .collect::<Option<Vec<_>>>()
        .ok_or(invalid)?;
    let resolved_preferences = preferences
        .iter()
        .map(|p| {
            if !(1e-6..=1e6).contains(&p.weight)
                || !p
                    .preferred_offset_mm
                    .iter()
                    .all(|x| x.is_finite() && x.abs() <= 1e6)
            {
                return None;
            }
            let origin = point_on(source, p.patch, p.uv)?;
            let target_mm = std::array::from_fn(|k| origin[k] + p.preferred_offset_mm[k]);
            target_mm
                .iter()
                .all(|x| x.is_finite())
                .then_some(ResolvedPreference {
                    patch: p.patch,
                    uv: p.uv,
                    target_mm,
                    weight: p.weight,
                })
        })
        .collect::<Option<Vec<_>>>()
        .ok_or(invalid)?;
    let count = recipes.len();
    let mut handles = Vec::new();
    for h in sites {
        if !h.direction.iter().all(|x| x.is_finite()) {
            return Err(invalid);
        }
        let n = h.direction.into_iter().fold(0.0_f64, f64::hypot);
        if !n.is_finite() || n <= 1e-12 {
            return Err(invalid);
        }
        handles.push((
            point_on(source, h.patch, h.uv).ok_or(invalid)?,
            h.direction.map(|x| x / n),
        ));
    }
    let mut set = VariantSet {
        revision: document.revision(),
        reports: Vec::with_capacity(count),
        proposals: Vec::with_capacity(count),
        ranked: Vec::new(),
        minimum_pairwise_rms_mm: None,
    };
    let mut eligible = Vec::new();
    for (id, levels) in recipes.iter().enumerate() {
        let edits: Vec<_> = handles
            .iter()
            .zip(levels)
            .zip(sites)
            .map(|((&(origin, dir), &level), h)| Edit::Point {
                patch: h.patch,
                uv: h.uv,
                target: std::array::from_fn(|k| origin[k] + dir[k] * level),
            })
            .collect();
        let all: Vec<_> = locks.iter().chain(&edits).copied().collect();
        let attempt = document
            .preview(&all)
            .map_err(VariantRejection::Network)
            .and_then(|p| {
                metrics(
                    source,
                    p.candidate(),
                    &locks,
                    &edits,
                    &resolved_preferences,
                    o,
                )
                .map(|(m, r)| (p, m, r))
            });
        let (state, proposal, preference_residuals) = match attempt {
            Ok((p, m, r)) => {
                eligible.push((id, m));
                (
                    VariantState::Feasible {
                        metrics: m,
                        rank: 0,
                        pareto_front: 0,
                    },
                    Some(p),
                    r,
                )
            }
            Err(e) => (VariantState::Rejected(e), None, Vec::new()),
        };
        set.reports.push(VariantReport {
            id,
            offsets_mm: levels.clone(),
            state,
            preference_residuals,
        });
        set.proposals.push(proposal);
    }
    for (id, m, front) in ordered_fronts(eligible) {
        let mut duplicate = None;
        let mut nearest = f64::INFINITY;
        for &preferred_id in &set.ranked {
            // Both were already verified to share the original basis.
            let d = pole_metrics(
                &set.proposals[id]
                    .as_ref()
                    .ok_or(invalid)?
                    .candidate()
                    .surfaces,
                &set.proposals[preferred_id]
                    .as_ref()
                    .ok_or(invalid)?
                    .candidate()
                    .surfaces,
            )
            .ok_or(invalid)?
            .0;
            nearest = nearest.min(d);
            if d < o.minimum_rms_separation_mm {
                duplicate = Some(VariantRejection::VariantDuplicate {
                    preferred_id,
                    rms_mm: d,
                });
                break;
            }
        }
        if let Some(reason) = duplicate {
            set.proposals[id] = None;
            set.reports[id].state = VariantState::Rejected(reason);
        } else {
            if nearest.is_finite() {
                set.minimum_pairwise_rms_mm = Some(
                    set.minimum_pairwise_rms_mm
                        .map_or(nearest, |x| x.min(nearest)),
                );
            }
            set.ranked.push(id);
            set.reports[id].state = VariantState::Feasible {
                metrics: m,
                rank: set.ranked.len(),
                pareto_front: front,
            };
        }
    }
    Ok(set)
}
