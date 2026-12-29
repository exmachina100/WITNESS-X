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
