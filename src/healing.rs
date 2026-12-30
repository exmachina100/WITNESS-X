//! Bounded immutable G0 seam repair for exactly compatible native spline edges.
//! A positional repair is not a continuity, regularity or manifold certificate.
use crate::{
    network::Edge,
    nurbs::{Axis, Surface},
    Point,
};

const MAX_REPAIR_MM: f64 = 0.01;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SeamHealError {
    InvalidRequest,
    IncompatibleBasis,
    IncompatibleWeights,
    ProtectedPole { index: usize },
    OutsideBudget { upper_mm: f64, budget_mm: f64 },
    InvalidCandidate,
}

#[derive(Clone, Debug, PartialEq)]
pub struct SeamGapAudit {
    pub fixed_edge: Edge,
    pub moving_edge: Edge,
    pub reverse: bool,
    /// Source-fixed and source-moving control indices in corresponding order.
    pub correspondence: Vec<(usize, usize)>,
    /// Whole-edge L1 upper bound, hence also an XYZ Euclidean upper bound.
    pub whole_gap_upper_mm: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct SeamRepair {
    pub before: SeamGapAudit,
    pub after: SeamGapAudit,
    /// Whole moving support displacement upper bound from unchanged positive
    /// rational basis, not just a sampled boundary error.
    pub support_displacement_upper_mm: f64,
    pub changed_moving_poles: Vec<usize>,
    original_fixed: Surface,
    original_moving: Surface,
    candidate: Surface,
}

impl SeamRepair {
    /// Exact source-data check before a caller uses this proposal in a larger edit.
    pub fn matches_sources(&self, fixed: &Surface, moving: &Surface) -> bool {
        &self.original_fixed == fixed && &self.original_moving == moving
    }

    pub fn candidate(&self) -> &Surface {
        &self.candidate
    }
}

fn edge_indices(s: &Surface, edge: Edge) -> (&Axis, Vec<usize>) {
    let (u, v) = s.axes();
    let nu = u.pole_count();
    let nv = v.pole_count();
    match edge {
        Edge::UMin => (v, (0..nv).map(|j| j * nu).collect()),
        Edge::UMax => (v, (0..nv).map(|j| j * nu + nu - 1).collect()),
        Edge::VMin => (u, (0..nu).collect()),
        Edge::VMax => (u, ((nv - 1) * nu..nv * nu).collect()),
    }
}

// Verify exact equality of reflected binary64 knots, rather than admitting
// a near-match on sampled normalized parameters.
fn exact_sum(a: f64, b: f64) -> Option<f64> {
    let s = a + b;
    let z = s - a;
    let err = (a - (s - z)) + (b - z);
    (s.is_finite() && err == 0.0).then_some(s)
}

fn compatible(a: &Axis, b: &Axis, reverse: bool) -> bool {
    if a.degree() != b.degree() || a.domain() != b.domain() || a.knots().len() != b.knots().len() {
        return false;
    }
    if !reverse {
        return a == b;
    }
    let [lo, hi] = a.domain();
    exact_sum(lo, hi).is_some_and(|centre_twice| {
        a.knots()
            .iter()
            .zip(b.knots().iter().rev())
            .all(|(&x, &y)| exact_sum(x, y) == Some(centre_twice))
    })
}

fn upper_l1(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).fold(0.0_f64, |acc, (x, y)| {
        if x == y {
            acc
        } else {
            (acc + (x - y).abs().next_up()).next_up()
        }
    })
}

/// Audit the complete corresponding edges, retaining their original pole IDs.
/// Unsupported basis/weight correspondence refuses; no approximate matching.
pub fn audit_compatible_seam_gap(
    fixed: &Surface,
    fixed_edge: Edge,
    moving: &Surface,
    moving_edge: Edge,
    reverse: bool,
) -> Result<SeamGapAudit, SeamHealError> {
    let (a, ia) = edge_indices(fixed, fixed_edge);
    let (b, mut ib) = edge_indices(moving, moving_edge);
    if !compatible(a, b, reverse) {
        return Err(SeamHealError::IncompatibleBasis);
    }
    if reverse {
        ib.reverse();
    }
    let correspondence: Vec<_> = ia.into_iter().zip(ib).collect();
    if correspondence
        .iter()
        .any(|&(i, j)| fixed.weights()[i] != moving.weights()[j])
    {
        return Err(SeamHealError::IncompatibleWeights);
    }
    let whole_gap_upper_mm = correspondence.iter().fold(0.0_f64, |m, &(i, j)| {
        m.max(upper_l1(fixed.poles()[i], moving.poles()[j]))
    });
    Ok(SeamGapAudit {
        fixed_edge,
        moving_edge,
        reverse,
        correspondence,
        whole_gap_upper_mm,
    })
}

/// Move only the selected moving boundary poles to their corresponding fixed
/// poles. Both source supports remain immutable; all other poles, weights,
/// native knots and protected IDs remain unchanged. Budget must be explicit
/// and no larger than 0.01 mm. The result is only a G0 repair proposal;
/// callers must independently validate regularity, other seams and topology.
pub fn propose_bounded_seam_repair(
    fixed: &Surface,
    fixed_edge: Edge,
    moving: &Surface,
    moving_edge: Edge,
    reverse: bool,
    protected_moving_poles: &[usize],
    budget_mm: f64,
) -> Result<SeamRepair, SeamHealError> {
    if !budget_mm.is_finite()
        || budget_mm <= 0.0
        || budget_mm > MAX_REPAIR_MM
        || protected_moving_poles
            .iter()
            .any(|&i| i >= moving.poles().len())
    {
        return Err(SeamHealError::InvalidRequest);
    }
    let before = audit_compatible_seam_gap(fixed, fixed_edge, moving, moving_edge, reverse)?;
    if before.whole_gap_upper_mm > budget_mm {
        return Err(SeamHealError::OutsideBudget {
            upper_mm: before.whole_gap_upper_mm,
            budget_mm,
        });
    }
    let mut poles = moving.poles().to_vec();
    let mut changed_moving_poles = Vec::new();
    for &(i, j) in &before.correspondence {
        if poles[j] != fixed.poles()[i] {
            if protected_moving_poles.contains(&j) {
                return Err(SeamHealError::ProtectedPole { index: j });
            }
            poles[j] = fixed.poles()[i];
            changed_moving_poles.push(j);
        }
    }
    let (u, v) = moving.axes();
    let candidate = Surface::new(u.clone(), v.clone(), poles, moving.weights().to_vec())
        .map_err(|_| SeamHealError::InvalidCandidate)?;
    if candidate.weights() != moving.weights() {
        return Err(SeamHealError::InvalidCandidate);
    }
    let after = audit_compatible_seam_gap(fixed, fixed_edge, &candidate, moving_edge, reverse)?;
    if after.whole_gap_upper_mm != 0.0 {
        return Err(SeamHealError::InvalidCandidate);
    }
    let support_displacement_upper_mm = before.whole_gap_upper_mm;
    Ok(SeamRepair {
        before,
        after,
        support_displacement_upper_mm,
        changed_moving_poles,
        original_fixed: fixed.clone(),
        original_moving: moving.clone(),
        candidate,
    })
}

/// Whole-shell repair for explicitly identified rectangular native faces.
#[derive(Clone, Debug, PartialEq)]
pub enum ShellHealError {
    InvalidTopology,
    UnsupportedProfile,
    IncompatibleSeam(SeamHealError),
    ProtectedConflict,
    OutsideBudget { upper_mm: f64, budget_mm: f64 },
    InvalidCandidate,
    Sewing(crate::sewing::NativeSewError),
}
#[derive(Clone, Debug, PartialEq)]
pub struct RectangularShellRepair {
    original: Vec<crate::sewing::NativeSewFace>,
    pub shell: crate::sewing::NativeTrimShell,
    pub changed_poles: usize,
    /// Conservative whole-support L1 displacement bound across every face.
    pub max_support_displacement_upper_mm: f64,
    /// Individual original face identity and maximum support displacement.
    pub face_bounds_mm: Vec<(u64, f64)>,
    pub min_projected_normal_lower_bound: f64,
}
impl RectangularShellRepair {
    pub fn matches_sources(&self, faces: &[crate::sewing::NativeSewFace]) -> bool {
        self.original == faces
    }
}
fn representative(parents: &[usize], mut i: usize) -> usize {
    while parents[i] != i {
        i = parents[i];
    }
    i
}

/// Assemble all compatible pole equalities at once from original edge IDs,
/// including transitive shared corners. A component takes the immutable
/// protected value if present; otherwise its lowest face-ID/pole value.
/// Every original pole is checked directly against the final value (no
/// transitive budget inflation). No inferred topology or tolerance inflation.
/// The returned shell proves manifold closure and paired lifts, not embedding.
pub fn repair_rectangular_native_shell(
    faces: &[crate::sewing::NativeSewFace],
    protected_face_ids: &[u64],
    budget_mm: f64,
    sewing_tolerance_mm: f64,
) -> Result<RectangularShellRepair, ShellHealError> {
    repair_rectangular_impl(
        faces,
        protected_face_ids,
        budget_mm,
        sewing_tolerance_mm,
        false,
    )
}
fn repair_rectangular_impl(
    faces: &[crate::sewing::NativeSewFace],
    protected_face_ids: &[u64],
    budget_mm: f64,
    sewing_tolerance_mm: f64,
    multicell: bool,
) -> Result<RectangularShellRepair, ShellHealError> {
    use crate::{
        sewing::{sew_closed_native_multicell_rectangular_shell, sew_closed_native_trim_shell},
        trim::FreeTrimRegion,
    };
    use std::collections::{BTreeMap, BTreeSet};
    use ShellHealError::*;
    if faces.is_empty()
        || faces.len() > 256
        || !budget_mm.is_finite()
        || !(0. < budget_mm && budget_mm <= MAX_REPAIR_MM)
        || !sewing_tolerance_mm.is_finite()
        || !(0. < sewing_tolerance_mm && sewing_tolerance_mm <= MAX_REPAIR_MM)
    {
        return Err(InvalidTopology);
    }
    let mut ordered = faces.to_vec();
    ordered.sort_by_key(|f| f.id);
    if ordered.windows(2).any(|f| f[0].id == f[1].id)
        || protected_face_ids
            .iter()
            .any(|id| !ordered.iter().any(|f| f.id == *id))
    {
        return Err(InvalidTopology);
    }
    let mut edges = BTreeMap::<u64, Vec<(usize, usize)>>::new();
    let mut starts = Vec::new();
    let mut poles = Vec::new();
    let mut protected = BTreeSet::new();
    for (i, f) in ordered.iter().enumerate() {
        let s = f.region.surface();
        let expected = FreeTrimRegion::untrimmed(s.clone()).map_err(|_| UnsupportedProfile)?;
        if f.region.loops() != expected.loops() || f.arcs.len() != 4 {
            return Err(UnsupportedProfile);
        }
        starts.push(poles.len());
        if protected_face_ids.contains(&f.id) {
            protected.extend(poles.len()..poles.len() + s.poles().len());
        }
        poles.extend_from_slice(s.poles());
        if poles.len() > 65536 {
            return Err(UnsupportedProfile);
        }
        for (j, a) in f.arcs.iter().enumerate() {
            if a.vertices[1] != f.arcs[(j + 1) % 4].vertices[0] || a.vertices[0] == a.vertices[1] {
                return Err(InvalidTopology);
            }
            edges.entry(a.edge_id).or_default().push((i, j));
        }
    }
    let mut parents: Vec<_> = (0..poles.len()).collect();
    let side = [Edge::VMin, Edge::UMax, Edge::VMax, Edge::UMin];
    for uses in edges.values() {
        let &[(a, j), (b, k)] = uses.as_slice() else {
            return Err(InvalidTopology);
        };
        if a == b {
            return Err(InvalidTopology);
        }
        let x = ordered[a].arcs[j].vertices;
        let y = ordered[b].arcs[k].vertices;
        let same = x == y;
        if !same && x != [y[1], y[0]] {
            return Err(InvalidTopology);
        }
        // Domain-ring indices 2 and 3 traverse descending native coordinates.
        let reverse = !same ^ (j >= 2) ^ (k >= 2);
        let audit = audit_compatible_seam_gap(
            ordered[a].region.surface(),
            side[j],
            ordered[b].region.surface(),
            side[k],
            reverse,
        )
        .map_err(IncompatibleSeam)?;
        for (p, q) in audit.correspondence {
            let p = representative(&parents, starts[a] + p);
            let q = representative(&parents, starts[b] + q);
            parents[p.max(q)] = p.min(q);
        }
    }
    let mut anchors = BTreeMap::new();
    for &i in &protected {
        let r = representative(&parents, i);
        if let Some(&p) = anchors.get(&r) {
            if poles[p] != poles[i] {
                return Err(ProtectedConflict);
            }
        } else {
            anchors.insert(r, i);
        }
    }
    let mut changed_poles = 0;
    let mut max_support_displacement_upper_mm = 0.0_f64;
    let mut face_bounds_mm = Vec::new();
    let mut min_projected_normal_lower_bound = f64::INFINITY;
    for (i, f) in ordered.iter_mut().enumerate() {
        let s = f.region.surface();
        let mut local = Vec::new();
        let mut bound = 0.0_f64;
        for j in 0..s.poles().len() {
            let p = starts[i] + j;
            let r = representative(&parents, p);
            let value = poles[*anchors.get(&r).unwrap_or(&r)];
            let displacement = upper_l1(poles[p], value);
            if displacement > budget_mm {
                return Err(OutsideBudget {
                    upper_mm: displacement,
                    budget_mm,
                });
            }
            changed_poles += usize::from(poles[p] != value);
            bound = bound.max(displacement);
            local.push(value);
        }
        let (u, v) = s.axes();
        let repaired = Surface::new(u.clone(), v.clone(), local, s.weights().to_vec())
            .map_err(|_| InvalidCandidate)?;
        let mid = |d: [f64; 2]| d[0] + 0.5 * (d[1] - d[0]);
        let jets = s
            .jet(mid(u.domain()), mid(v.domain()))
            .map_err(|_| InvalidCandidate)?;
        let n = crate::differential::analyze(&jets)
            .map_err(|_| InvalidCandidate)?
            .normal;
        crate::differential::certify_rational_surface_normal(s, n)
            .map_err(|_| UnsupportedProfile)?;
        let cert = crate::differential::certify_rational_surface_normal(&repaired, n)
            .map_err(|_| InvalidCandidate)?;
        min_projected_normal_lower_bound = min_projected_normal_lower_bound.min(cert.lower_bound);
        f.region = FreeTrimRegion::new(repaired, f.region.loops()[0].clone(), vec![])
            .map_err(|_| InvalidCandidate)?;
        face_bounds_mm.push((f.id, bound));
        max_support_displacement_upper_mm = max_support_displacement_upper_mm.max(bound);
    }
    let sew = if multicell {
        sew_closed_native_multicell_rectangular_shell
    } else {
        sew_closed_native_trim_shell
    };
    let shell = sew(&ordered, sewing_tolerance_mm).map_err(Sewing)?;
    Ok(RectangularShellRepair {
        original: faces.to_vec(),
        shell,
        changed_poles,
        max_support_displacement_upper_mm,
        face_bounds_mm,
        min_projected_normal_lower_bound,
    })
}

/// Source-preserving reconciliation of different knot partitions before repair.
/// The returned repaired shell has the original face and edge identities, but
/// may have refined control nets; pole indices are not persistent IDs.
#[derive(Clone, Debug, PartialEq)]
pub struct ReconciledShellRepair {
    original: Vec<crate::sewing::NativeSewFace>,
    pub repair: RectangularShellRepair,
    pub exact_insertions: usize,
    pub exact_elevations: usize,
}
impl ReconciledShellRepair {
    pub fn matches_sources(&self, faces: &[crate::sewing::NativeSewFace]) -> bool {
        self.original == faces
    }
}

fn exact_product(a: f64, b: f64) -> Option<f64> {
    let p = a * b;
    if !p.is_finite() {
        return None;
    }
    if a == 0. || b == 0. {
        return Some(p);
    }
    (p.abs() >= 1e-180 && a.abs() >= 1e-180 && b.abs() >= 1e-180 && a.mul_add(b, -p) == 0.)
        .then_some(p)
}
fn safe_sum(a: f64, b: f64) -> Option<f64> {
    let s = exact_sum(a, b)?;
    [a, b, s]
        .iter()
        .all(|x| *x == 0. || x.abs() >= 1e-180)
        .then_some(s)
}
fn exact_poly_insert(
    s: &Surface,
    dir: crate::refine::Direction,
    t: f64,
) -> Result<Surface, ShellHealError> {
    use crate::refine::Direction;
    use ShellHealError::*;
    let (u, v) = s.axes();
    let axis = match dir {
        Direction::U => u,
        Direction::V => v,
    };
    let p = axis.degree();
    let knots = axis.knots();
    let span = knots
        .partition_point(|k| *k <= t)
        .checked_sub(1)
        .ok_or(UnsupportedProfile)?;
    let mult = knots.iter().filter(|&&k| k == t).count();
    let next = crate::refine::insert_knot(s, dir, t).map_err(|_| UnsupportedProfile)?;
    let nu = u.pole_count();
    let old = |i: usize, j: usize| {
        s.poles()[match dir {
            Direction::U => j * nu + i,
            Direction::V => i * nu + j,
        }]
    };
    let (un, vn) = next.axes();
    for row in 0..vn.pole_count() {
        for col in 0..un.pole_count() {
            let (i, j) = match dir {
                Direction::U => (col, row),
                Direction::V => (row, col),
            };
            let expected = if i <= span - p {
                old(i, j)
            } else if i > span - mult {
                old(i - 1, j)
            } else {
                let n = safe_sum(t, -knots[i]).ok_or(UnsupportedProfile)?;
                let d = safe_sum(knots[i + p], -knots[i]).ok_or(UnsupportedProfile)?;
                let alpha = n / d;
                if exact_product(alpha, d) != Some(n) {
                    return Err(UnsupportedProfile);
                }
                let beta = safe_sum(1., -alpha).ok_or(UnsupportedProfile)?;
                let mut point = [0.; 3];
                for (k, target) in point.iter_mut().enumerate() {
                    let a = exact_product(beta, old(i - 1, j)[k]).ok_or(UnsupportedProfile)?;
                    let b = exact_product(alpha, old(i, j)[k]).ok_or(UnsupportedProfile)?;
                    *target = safe_sum(a, b).ok_or(UnsupportedProfile)?;
                }
                point
            };
            let idx = row * un.pole_count() + col;
            if next.poles()[idx] != expected || next.weights()[idx] != 1. {
                return Err(UnsupportedProfile);
            }
        }
    }
    Ok(next)
}

// Exact homogeneous Boehm insertion for strictly positive rational
// weights. Each coefficient construction, Euclidean division and final
// common denominator normalization must round-trip in binary64.
fn exact_rational_insert(
    s: &Surface,
    dir: crate::refine::Direction,
    t: f64,
) -> Result<Surface, ShellHealError> {
    use crate::refine::Direction;
    use ShellHealError::*;
    let (u, v) = s.axes();
    let axis = match dir {
        Direction::U => u,
        Direction::V => v,
    };
    let [lo, hi] = axis.domain();
    if !t.is_finite() || t <= lo || t >= hi || axis.pole_count() >= 256 {
        return Err(UnsupportedProfile);
    }
    let p = axis.degree();
    let knots = axis.knots();
    let span = knots
        .partition_point(|x| *x <= t)
        .checked_sub(1)
        .ok_or(UnsupportedProfile)?;
    let mult = knots.iter().filter(|&&x| x == t).count();
    if mult >= p {
        return Err(UnsupportedProfile);
    }
    let mut new_knots = knots.to_vec();
    new_knots.insert(span + 1, t);
    let axis = Axis::new(p, new_knots).map_err(|_| UnsupportedProfile)?;
    let (new_u, new_v) = match dir {
        Direction::U => (axis, v.clone()),
        Direction::V => (u.clone(), axis),
    };
    let nu = u.pole_count();
    let old = |i: usize, j: usize| {
        let index = match dir {
            Direction::U => j * nu + i,
            Direction::V => i * nu + j,
        };
        (s.poles()[index], s.weights()[index])
    };
    let mut poles = Vec::new();
    let mut weights = Vec::new();
    for row in 0..new_v.pole_count() {
        for col in 0..new_u.pole_count() {
            let (i, j) = match dir {
                Direction::U => (col, row),
                Direction::V => (row, col),
            };
            let (point, w) = if i <= span - p {
                old(i, j)
            } else if i > span - mult {
                old(i - 1, j)
            } else {
                let numerator = safe_sum(t, -knots[i]).ok_or(UnsupportedProfile)?;
                let denominator = safe_sum(knots[i + p], -knots[i]).ok_or(UnsupportedProfile)?;
                let alpha = numerator / denominator;
                if exact_product(alpha, denominator) != Some(numerator) {
                    return Err(UnsupportedProfile);
                }
                let beta = safe_sum(1., -alpha).ok_or(UnsupportedProfile)?;
                let (a, wa) = old(i - 1, j);
                let (b, wb) = old(i, j);
                let aw = exact_product(beta, wa).ok_or(UnsupportedProfile)?;
                let bw = exact_product(alpha, wb).ok_or(UnsupportedProfile)?;
                let w = safe_sum(aw, bw).ok_or(UnsupportedProfile)?;
                if w <= 0. {
                    return Err(UnsupportedProfile);
                }
                let mut point = [0.; 3];
                for (k, x) in point.iter_mut().enumerate() {
                    let ah = exact_product(a[k], wa)
                        .and_then(|h| exact_product(h, beta))
                        .ok_or(UnsupportedProfile)?;
                    let bh = exact_product(b[k], wb)
                        .and_then(|h| exact_product(h, alpha))
                        .ok_or(UnsupportedProfile)?;
                    let h = safe_sum(ah, bh).ok_or(UnsupportedProfile)?;
                    *x = h / w;
                    if exact_product(*x, w) != Some(h) {
                        return Err(UnsupportedProfile);
                    }
                }
                (point, w)
            };
            poles.push(point);
            weights.push(w);
        }
    }
    let max = weights.iter().copied().fold(0., f64::max);
    let mut normalized = Vec::with_capacity(weights.len());
    for &w in &weights {
        let q = w / max;
        if exact_product(q, max) != Some(w) {
            return Err(UnsupportedProfile);
        }
        normalized.push(q);
    }
    let next = Surface::new(new_u, new_v, poles, weights).map_err(|_| UnsupportedProfile)?;
    if next.weights() != normalized {
        return Err(UnsupportedProfile);
    }
    Ok(next)
}

// Exact degree elevation of each rational Bezier span. Existing knots are
// refined to full degree multiplicity first, with exact C37 insertion.
// The elevated representation retains full interior multiplicities (C0
// encoding, not a claim of diminished underlying geometric continuity).
fn exact_rational_elevate(
    original: &Surface,
    dir: crate::refine::Direction,
) -> Result<(Surface, usize), ShellHealError> {
    use crate::refine::Direction;
    use ShellHealError::*;
    let axis = match dir {
        Direction::U => original.axes().0,
        Direction::V => original.axes().1,
    };
    let p = axis.degree();
    let q = p + 1;
    if q > 6 {
        return Err(UnsupportedProfile);
    }
    let [lo, hi] = axis.domain();
    let mut interior = axis
        .knots()
        .iter()
        .copied()
        .filter(|x| lo < *x && *x < hi)
        .collect::<Vec<_>>();
    interior.dedup();
    let mut refined = original.clone();
    let mut insertions = 0;
    for &t in &interior {
        let axis = match dir {
            Direction::U => refined.axes().0,
            Direction::V => refined.axes().1,
        };
        let m = axis.knots().iter().filter(|&&x| x == t).count();
        for _ in m..p {
            refined = exact_rational_insert(&refined, dir, t)?;
            insertions += 1;
        }
    }
    let (u, v) = refined.axes();
    let axis = match dir {
        Direction::U => u,
        Direction::V => v,
    };
    let n = interior.len() + 1;
    if axis.pole_count() != n * p + 1 || n * q + 1 >= 256 {
        return Err(UnsupportedProfile);
    }
    let mut knots = vec![lo; q + 1];
    for &t in &interior {
        knots.extend(std::iter::repeat_n(t, q));
    }
    knots.extend(std::iter::repeat_n(hi, q + 1));
    let axis = Axis::new(q, knots).map_err(|_| UnsupportedProfile)?;
    let (new_u, new_v) = match dir {
        Direction::U => (axis, v.clone()),
        Direction::V => (u.clone(), axis),
    };
    let nu = u.pole_count();
    let old = |i: usize, j: usize| {
        let k = match dir {
            Direction::U => j * nu + i,
            Direction::V => i * nu + j,
        };
        (refined.poles()[k], refined.weights()[k])
    };
    let mix = |a: f64, b: f64, k: usize| -> Option<f64> {
        // H'_k = [k H_(k-1) +(q-k) H_k] / q; use exact
        // integer numerator rather than rounded non-dyadic alpha.
        let x = exact_product(k as f64, a)?;
        let y = exact_product((q - k) as f64, b)?;
        let numerator = safe_sum(x, y)?;
        let value = numerator / q as f64;
        (exact_product(value, q as f64) == Some(numerator)).then_some(value)
    };
    let mut poles = Vec::new();
    let mut weights = Vec::new();
    for row in 0..new_v.pole_count() {
        for col in 0..new_u.pole_count() {
            let (i, j) = match dir {
                Direction::U => (col, row),
                Direction::V => (row, col),
            };
            let segment = (i / q).min(n - 1);
            let k = i - segment * q;
            let start = segment * p;
            let (point, w) = if k == 0 {
                old(start, j)
            } else if k == q {
                old(start + p, j)
            } else {
                let (a, wa) = old(start + k - 1, j);
                let (b, wb) = old(start + k, j);
                let w = mix(wa, wb, k).ok_or(UnsupportedProfile)?;
                if w <= 0. {
                    return Err(UnsupportedProfile);
                }
                let mut point = [0.; 3];
                for (d, x) in point.iter_mut().enumerate() {
                    let ah = exact_product(a[d], wa).ok_or(UnsupportedProfile)?;
                    let bh = exact_product(b[d], wb).ok_or(UnsupportedProfile)?;
                    let h = mix(ah, bh, k).ok_or(UnsupportedProfile)?;
                    *x = h / w;
                    if exact_product(*x, w) != Some(h) {
                        return Err(UnsupportedProfile);
                    }
                }
                (point, w)
            };
            poles.push(point);
            weights.push(w);
        }
    }
    let max = weights.iter().copied().fold(0., f64::max);
    let mut normalized = Vec::new();
    for &w in &weights {
        let x = w / max;
        if exact_product(x, max) != Some(w) {
            return Err(UnsupportedProfile);
        }
        normalized.push(x);
    }
    let result = Surface::new(new_u, new_v, poles, weights).map_err(|_| UnsupportedProfile)?;
    if result.weights() != normalized {
        return Err(UnsupportedProfile);
    }
    Ok((result, insertions))
}

/// Admit unit-weight equal-degree spline faces with exact binary64
/// knot-insertion arithmetic. Propagate all oriented knot unions before
/// assigning shared-pole equalities. Exact homogeneous polynomial refinement
/// changes no source geometry, including protected faces. Reject nonexact
/// arithmetic or rational/degree-incompatible reconciliation rather than
/// adding an unbounded refinement error to the approved displacement budget.
pub fn reconcile_and_repair_rectangular_native_shell(
    faces: &[crate::sewing::NativeSewFace],
    protected_face_ids: &[u64],
    budget_mm: f64,
    sewing_tolerance_mm: f64,
) -> Result<ReconciledShellRepair, ShellHealError> {
    reconcile_rectangular_impl(
        faces,
        protected_face_ids,
        budget_mm,
        sewing_tolerance_mm,
        false,
        false,
    )
}

/// Opt-in rational extension of exact knot-union repair. Every intermediate
/// homogeneous coefficient and normalized weight must remain exact. Existing
/// protected-geometry and denominator-compatibility repair checks are retained.
pub fn reconcile_and_repair_rational_rectangular_native_shell(
    faces: &[crate::sewing::NativeSewFace],
    protected_face_ids: &[u64],
    budget_mm: f64,
    sewing_tolerance_mm: f64,
) -> Result<ReconciledShellRepair, ShellHealError> {
    reconcile_rectangular_impl(
        faces,
        protected_face_ids,
        budget_mm,
        sewing_tolerance_mm,
        true,
        false,
    )
}

/// Opt-in mixed-degree exact rational reconciliation. Degree propagation
/// occurs before compatible pole constraints, with exact homogeneous
/// elevation and retained source UV domains, topology and protected shape.
pub fn reconcile_and_repair_mixed_rational_rectangular_native_shell(
    faces: &[crate::sewing::NativeSewFace],
    protected_face_ids: &[u64],
    budget_mm: f64,
    sewing_tolerance_mm: f64,
) -> Result<ReconciledShellRepair, ShellHealError> {
    reconcile_rectangular_impl(
        faces,
        protected_face_ids,
        budget_mm,
        sewing_tolerance_mm,
        true,
        true,
    )
}
fn reconcile_rectangular_impl(
    faces: &[crate::sewing::NativeSewFace],
    protected_face_ids: &[u64],
    budget_mm: f64,
    sewing_tolerance_mm: f64,
    rational: bool,
    mixed: bool,
) -> Result<ReconciledShellRepair, ShellHealError> {
    use crate::{refine::Direction, trim::FreeTrimRegion};
    use std::collections::BTreeMap;
    use ShellHealError::*;
    if faces.is_empty() || faces.len() > 16 {
        return Err(UnsupportedProfile);
    }
    let mut ordered = faces.to_vec();
    ordered.sort_by_key(|f| f.id);
    let mut edges = BTreeMap::<u64, Vec<(usize, usize)>>::new();
    for (i, f) in ordered.iter().enumerate() {
        let s = f.region.surface();
        if (!rational && s.weights().iter().any(|&w| w != 1.))
            || s.poles()
                .iter()
                .flatten()
                .any(|v| *v != 0. && v.abs() < 1e-180)
            || f.region.loops()
                != FreeTrimRegion::untrimmed(s.clone())
                    .map_err(|_| UnsupportedProfile)?
                    .loops()
            || f.arcs.len() != 4
        {
            return Err(UnsupportedProfile);
        }
        for (j, a) in f.arcs.iter().enumerate() {
            edges.entry(a.edge_id).or_default().push((i, j));
        }
    }
    let mut inserts = 0;
    let mut elevations = 0;
    let side = [Edge::VMin, Edge::UMax, Edge::VMax, Edge::UMin];
    for _ in 0..=4096 {
        let before = (inserts, elevations);
        for uses in edges.values() {
            let &[(a, j), (b, k)] = uses.as_slice() else {
                return Err(InvalidTopology);
            };
            if a == b {
                return Err(InvalidTopology);
            }
            let x = ordered[a].arcs[j].vertices;
            let y = ordered[b].arcs[k].vertices;
            let same = x == y;
            if !same && x != [y[1], y[0]] {
                return Err(InvalidTopology);
            }
            let reverse = !same ^ (j >= 2) ^ (k >= 2);
            let (aa, _) = edge_indices(ordered[a].region.surface(), side[j]);
            let (bb, _) = edge_indices(ordered[b].region.surface(), side[k]);
            if aa.domain() != bb.domain() {
                return Err(UnsupportedProfile);
            }
            let degrees = [aa.degree(), bb.degree()];
            if degrees[0] != degrees[1] {
                if !mixed {
                    return Err(UnsupportedProfile);
                }
                let target = degrees[0].max(degrees[1]);
                for (index, edge, degree) in [(a, j, degrees[0]), (b, k, degrees[1])] {
                    let dir = if edge.is_multiple_of(2) {
                        Direction::U
                    } else {
                        Direction::V
                    };
                    for _ in degree..target {
                        let f = &mut ordered[index];
                        let (next, prep) = exact_rational_elevate(f.region.surface(), dir)?;
                        f.region = FreeTrimRegion::new(next, f.region.loops()[0].clone(), vec![])
                            .map_err(|_| InvalidCandidate)?;
                        elevations += 1;
                        inserts += prep;
                        if inserts + elevations > 4096 {
                            return Err(UnsupportedProfile);
                        }
                    }
                }
            }
            let (aa, _) = edge_indices(ordered[a].region.surface(), side[j]);
            let (bb, _) = edge_indices(ordered[b].region.surface(), side[k]);
            let [lo, hi] = aa.domain();
            let reflect = |x: f64| {
                if reverse {
                    safe_sum(lo, hi)
                        .and_then(|q| safe_sum(q, -x))
                        .ok_or(UnsupportedProfile)
                } else {
                    Ok(x)
                }
            };
            let ak = aa.knots().to_vec();
            let bk = bb
                .knots()
                .iter()
                .map(|&x| reflect(x))
                .collect::<Result<Vec<_>, _>>()?;
            let mut union = ak
                .iter()
                .chain(&bk)
                .copied()
                .filter(|x| lo < *x && *x < hi)
                .collect::<Vec<_>>();
            union.sort_by(f64::total_cmp);
            union.dedup();
            for t in union {
                let ac = ak.iter().filter(|&&x| x == t).count();
                let bc = bk.iter().filter(|&&x| x == t).count();
                for (idx, edge, target, count) in [
                    (a, j, t, bc.saturating_sub(ac)),
                    (b, k, reflect(t)?, ac.saturating_sub(bc)),
                ] {
                    let dir = if edge.is_multiple_of(2) {
                        Direction::U
                    } else {
                        Direction::V
                    };
                    for _ in 0..count {
                        let f = &mut ordered[idx];
                        let next = if rational {
                            exact_rational_insert(f.region.surface(), dir, target)?
                        } else {
                            exact_poly_insert(f.region.surface(), dir, target)?
                        };
                        f.region = FreeTrimRegion::new(next, f.region.loops()[0].clone(), vec![])
                            .map_err(|_| InvalidCandidate)?;
                        inserts += 1;
                        if inserts + elevations > 4096 {
                            return Err(UnsupportedProfile);
                        }
                    }
                }
            }
            if ordered
                .iter()
                .map(|f| f.region.surface().poles().len())
                .sum::<usize>()
                > 4096
            {
                return Err(UnsupportedProfile);
            }
        }
        if (inserts, elevations) == before {
            let repair = repair_rectangular_impl(
                &ordered,
                protected_face_ids,
                budget_mm,
                sewing_tolerance_mm,
                true,
            )?;
            return Ok(ReconciledShellRepair {
                original: faces.to_vec(),
                repair,
                exact_insertions: inserts,
                exact_elevations: elevations,
            });
        }
    }
    Err(UnsupportedProfile)
}
