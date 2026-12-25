//! X0.4h: compatible multi-span rational NURBS networks with fixed weights.
use crate::constraints::{solve, Constraint};
use crate::network::{Edge, EdgeRef, Edit, NetworkError, Seam};
use crate::nurbs::{Axis, Surface};
use crate::{cross, distance, norm, Point};
use std::collections::BTreeSet;

const TOL: f64 = 1e-8;
const MAX_POLES: usize = 256;
const MAX_ROWS: usize = 1024;

#[derive(Clone, Debug, PartialEq)]
pub struct SplineCandidate {
    pub surfaces: Vec<Surface>,
    pub max_seam_residual: f64,
    pub max_edit_residual: f64,
    pub rank: usize,
}

#[derive(Clone, Debug)]
pub struct SplineNetwork {
    surfaces: Vec<Surface>,
    seams: Vec<Seam>,
    offsets: Vec<usize>,
    seam_rows: Vec<Constraint>,
}

struct Boundary<'a> {
    surface: &'a Surface,
    edge: Edge,
    offset: usize,
}

impl Boundary<'_> {
    fn transverse_u(&self) -> bool {
        matches!(self.edge, Edge::UMin | Edge::UMax)
    }

    fn at_max(&self) -> bool {
        matches!(self.edge, Edge::UMax | Edge::VMax)
    }

    fn axes(&self) -> (&Axis, &Axis) {
        let (u, v) = self.surface.axes();
        if self.transverse_u() {
            (u, v)
        } else {
            (v, u)
        }
    }

    fn index(&self, along: usize, transverse: usize) -> usize {
        let nu = self.surface.axes().0.pole_count();
        if self.transverse_u() {
            along * nu + transverse
        } else {
            transverse * nu + along
        }
    }

    fn transverse_basis(&self, width: f64) -> Result<Vec<[f64; 4]>, NetworkError> {
        let axis = self.axes().0;
        let [a, b] = axis.domain();
        let scale = (b - a) / width * if self.at_max() { -1.0 } else { 1.0 };
        let mut values = axis
            .basis_jet(if self.at_max() { b } else { a })
            .map_err(NetworkError::Geometry)?;
        for value in &mut values {
            for (k, derivative) in value.iter_mut().enumerate() {
                *derivative *= scale.powi(k as i32);
                if !derivative.is_finite() {
                    return Err(NetworkError::Validation);
                }
            }
        }
        Ok(values)
    }

    fn inward_jet(&self, t: f64, width: f64) -> Result<[Point; 4], NetworkError> {
        let (transverse, along) = self.axes();
        let [a, b] = transverse.domain();
        let [c, d] = along.domain();
        let x = if self.at_max() { b } else { a };
        let y = (c + (d - c) * t).clamp(c, d);
        let j = if self.transverse_u() {
            self.surface.jet(x, y)
        } else {
            self.surface.jet(y, x)
        }
        .map_err(NetworkError::Geometry)?;
        let scale = (b - a) / width * if self.at_max() { -1.0 } else { 1.0 };
        Ok(std::array::from_fn(|k| {
            let p = if self.transverse_u() {
                j[k][0]
            } else {
                j[0][k]
            };
            p.map(|value| value * scale.powi(k as i32))
        }))
    }
}

fn normalized_knots(axis: &Axis) -> Vec<f64> {
    let [a, b] = axis.domain();
    axis.knots().iter().map(|k| (k - a) / (b - a)).collect()
}

fn same_basis(a: &Axis, b: &Axis, reverse: bool) -> bool {
    if a.degree() != b.degree() || a.pole_count() != b.pole_count() {
        return false;
    }
    let a = normalized_knots(a);
    let mut b = normalized_knots(b);
    if reverse {
        b.reverse();
        for k in &mut b {
            *k = 1.0 - *k;
        }
    }
    a.iter().zip(b).all(|(x, y)| (x - y).abs() <= 1e-12)
}

fn samples(axis: &Axis) -> Vec<f64> {
    let knots = normalized_knots(axis);
    let mut values = vec![0.0];
    for w in knots.windows(2).filter(|w| w[1] > w[0]) {
        for i in 1..=5 {
            values.push(w[0] + (w[1] - w[0]) * i as f64 / 5.0);
        }
    }
    values
}

fn seam_constraints(
    a: &Boundary<'_>,
    b: &Boundary<'_>,
    seam: &Seam,
) -> Result<Vec<Constraint>, NetworkError> {
    let along = a.axes().1;
    if !same_basis(along, b.axes().1, seam.reverse) {
        return Err(NetworkError::Unsupported);
    }
    let count = along.pole_count();
    let ba = a.transverse_basis(seam.widths[0])?;
    let bb = b.transverse_basis(seam.widths[1])?;
    let weight = |edge: &Boundary<'_>, along: usize, basis: &[[f64; 4]], k: usize| -> f64 {
        basis
            .iter()
            .enumerate()
            .map(|(i, c)| c[k] * edge.surface.weights()[edge.index(along, i)])
            .sum()
    };
    let paired = |j: usize| if seam.reverse { count - 1 - j } else { j };
    let ratio = weight(a, 0, &ba, 0) / weight(b, paired(0), &bb, 0);
    if !(1e-6..=1e6).contains(&ratio) {
        return Err(NetworkError::Unsupported);
    }
    let mut rows = Vec::new();
    for k in 0..=seam.order {
        let sign = if k.is_multiple_of(2) { -1.0 } else { 1.0 };
        for j in 0..count {
            let mut terms = Vec::new();
            let mut denominator_residual = 0.0;
            let mut magnitude = 0.0;
            for (edge, along, basis, factor) in
                [(a, j, &ba, 1.0), (b, paired(j), &bb, ratio * sign)]
            {
                for (i, value) in basis.iter().enumerate() {
                    let index = edge.index(along, i);
                    let coefficient = value[k] * edge.surface.weights()[index] * factor;
                    if !coefficient.is_finite() {
                        return Err(NetworkError::Validation);
                    }
                    if coefficient != 0.0 {
                        terms.push((edge.offset + index, coefficient));
                        denominator_residual += coefficient;
                        magnitude += coefficient.abs();
                    }
                }
            }
            if !magnitude.is_finite() || denominator_residual.abs() > 1e-12 * magnitude.max(1e-12) {
                return Err(NetworkError::Unsupported);
            }
            if !terms.is_empty() {
                rows.push(Constraint {
                    terms,
                    target: [0.0; 3],
                });
            }
        }
    }
    Ok(rows)
}

impl SplineNetwork {
    pub fn new(surfaces: Vec<Surface>, seams: Vec<Seam>) -> Result<Self, NetworkError> {
        if surfaces.is_empty() || surfaces.len() > 16 || seams.len() > 2 * surfaces.len() {
            return Err(NetworkError::InvalidInput);
        }
        let mut offsets = vec![0];
        for surface in &surfaces {
            let next = offsets.last().copied().unwrap_or(0) + surface.poles().len();
            if next > MAX_POLES {
                return Err(NetworkError::InvalidInput);
            }
            offsets.push(next);
        }
        let mut network = Self {
            surfaces,
            seams,
            offsets,
            seam_rows: Vec::new(),
        };
        let mut used = BTreeSet::new();
        for seam in &network.seams {
            if seam.a.patch >= network.surfaces.len()
                || seam.b.patch >= network.surfaces.len()
                || seam.a.patch == seam.b.patch
                || seam.order > 3
                || !seam.widths.iter().all(|w| (1e-3..=1e3).contains(w))
                || !used.insert(seam.a)
                || !used.insert(seam.b)
            {
                return Err(NetworkError::InvalidInput);
            }
            let rows =
                seam_constraints(&network.boundary(seam.a), &network.boundary(seam.b), seam)?;
            if network.seam_rows.len() + rows.len() > MAX_ROWS {
                return Err(NetworkError::InvalidInput);
            }
            network.seam_rows.extend(rows);
        }
        Ok(network)
    }

    pub fn surfaces(&self) -> &[Surface] {
        &self.surfaces
    }

    fn boundary(&self, edge: EdgeRef) -> Boundary<'_> {
        Boundary {
            surface: &self.surfaces[edge.patch],
            edge: edge.edge,
            offset: self.offsets[edge.patch],
        }
    }

    fn edit_row(&self, edit: Edit) -> Result<Constraint, NetworkError> {
        let patch = match edit {
            Edit::Pole { patch, .. } | Edit::Point { patch, .. } => patch,
        };
        let surface = self.surfaces.get(patch).ok_or(NetworkError::InvalidInput)?;
        let (u_axis, v_axis) = surface.axes();
        let offset = self.offsets[patch];
        let (terms, target) = match edit {
            Edit::Pole { u, v, target, .. } => {
                if u >= u_axis.pole_count() || v >= v_axis.pole_count() {
                    return Err(NetworkError::InvalidInput);
                }
                (vec![(offset + v * u_axis.pole_count() + u, 1.0)], target)
            }
            Edit::Point { uv, target, .. } => {
                let u = u_axis.basis_jet(uv[0]).map_err(NetworkError::Geometry)?;
                let v = v_axis.basis_jet(uv[1]).map_err(NetworkError::Geometry)?;
                let mut terms = Vec::new();
                for (j, b) in v.iter().enumerate() {
                    for (i, a) in u.iter().enumerate() {
                        let index = j * u.len() + i;
                        let coefficient = a[0] * b[0] * surface.weights()[index];
                        if coefficient != 0.0 {
                            terms.push((offset + index, coefficient));
                        }
                    }
                }
                let sum: f64 = terms.iter().map(|(_, c)| c).sum();
                if !sum.is_finite() || sum <= 0.0 {
                    return Err(NetworkError::Validation);
                }
                for (_, c) in &mut terms {
                    *c /= sum;
                }
                (terms, target)
            }
        };
        if !target.iter().all(|x| x.is_finite()) {
            return Err(NetworkError::InvalidInput);
        }
        Ok(Constraint { terms, target })
    }

    pub fn propose(&self, edits: &[Edit]) -> Result<SplineCandidate, NetworkError> {
        if edits.len() > MAX_ROWS - self.seam_rows.len() {
            return Err(NetworkError::InvalidInput);
        }
        let reference: Vec<Point> = self
            .surfaces
            .iter()
            .flat_map(|s| s.poles().iter().copied())
            .collect();
        let mut rows = self.seam_rows.clone();
        for &edit in edits {
            rows.push(self.edit_row(edit)?);
        }
        let solution = solve(&reference, &rows).map_err(NetworkError::Solve)?;
        let mut surfaces = Vec::new();
        for (i, s) in self.surfaces.iter().enumerate() {
            let (u, v) = s.axes();
            let next = Surface::new(
                u.clone(),
                v.clone(),
                solution.points[self.offsets[i]..self.offsets[i + 1]].to_vec(),
                s.weights().to_vec(),
            )
            .map_err(NetworkError::Geometry)?;
            let [u0, u1] = u.domain();
            let [v0, v1] = v.domain();
            for a in samples(u) {
                for b in samples(v) {
                    let j = next
                        .jet(
                            (u0 + (u1 - u0) * a).clamp(u0, u1),
                            (v0 + (v1 - v0) * b).clamp(v0, v1),
                        )
                        .map_err(NetworkError::Geometry)?;
                    let magnitude = norm(cross(j[1][0], j[0][1]));
                    if !magnitude.is_finite() || magnitude <= TOL {
                        return Err(NetworkError::Validation);
                    }
                }
            }
            surfaces.push(next);
        }
        let next = Self::new(surfaces, self.seams.clone())?;
        let mut max_seam_residual = 0.0_f64;
        for seam in &next.seams {
            let a = next.boundary(seam.a);
            let b = next.boundary(seam.b);
            for t in samples(a.axes().1) {
                let x = a.inward_jet(t, seam.widths[0])?;
                let y = b.inward_jet(if seam.reverse { 1.0 - t } else { t }, seam.widths[1])?;
                for k in 0..=seam.order {
                    let sign = if k.is_multiple_of(2) { 1.0 } else { -1.0 };
                    let gap = distance(x[k], y[k].map(|c| c * sign));
                    if !gap.is_finite() || gap > TOL {
                        return Err(NetworkError::Validation);
                    }
                    max_seam_residual = max_seam_residual.max(gap);
                }
            }
        }
        let mut max_edit_residual = 0.0_f64;
        for &edit in edits {
            let (actual, target) = match edit {
                Edit::Pole {
                    patch,
                    u,
                    v,
                    target,
                } => {
                    let s = &next.surfaces[patch];
                    (s.poles()[v * s.axes().0.pole_count() + u], target)
                }
                Edit::Point { patch, uv, target } => (
                    next.surfaces[patch]
                        .jet(uv[0], uv[1])
                        .map_err(NetworkError::Geometry)?[0][0],
                    target,
                ),
            };
            let gap = distance(actual, target);
            if !gap.is_finite() || gap > TOL {
                return Err(NetworkError::Validation);
            }
            max_edit_residual = max_edit_residual.max(gap);
        }
        Ok(SplineCandidate {
            surfaces: next.surfaces,
            max_edit_residual,
            max_seam_residual,
            rank: solution.rank,
        })
    }
}

/// Revision-safe document for an already refined and compatible spline graph.
/// Refinement changes pole indexing and must occur before document construction.
#[derive(Debug)]
pub struct SplineDocument {
    id: u64,
    revision: u64,
    network: SplineNetwork,
    undo: Vec<SplineNetwork>,
}

#[derive(Debug)]
pub struct SplineProposal {
    document_id: u64,
    revision: u64,
    edits: Vec<Edit>,
    candidate: SplineCandidate,
}

impl SplineProposal {
    pub fn candidate(&self) -> &SplineCandidate {
        &self.candidate
    }
}

impl SplineDocument {
    pub fn new(network: SplineNetwork) -> Result<Self, NetworkError> {
        use std::sync::atomic::Ordering;
        let id = crate::NEXT_DOCUMENT
            .try_update(Ordering::Relaxed, Ordering::Relaxed, |id| id.checked_add(1))
            .map_err(|_| NetworkError::RevisionExhausted)?;
        Ok(Self {
            id,
            revision: 0,
            network,
            undo: Vec::new(),
        })
    }

    pub fn revision(&self) -> u64 {
        self.revision
    }

    pub fn network(&self) -> &SplineNetwork {
        &self.network
    }

    pub fn preview(&self, edits: &[Edit]) -> Result<SplineProposal, NetworkError> {
        let candidate = self.network.propose(edits)?;
        Ok(SplineProposal {
            document_id: self.id,
            revision: self.revision,
            edits: edits.to_vec(),
            candidate,
        })
    }

    pub fn commit(&mut self, proposal: SplineProposal) -> Result<(), NetworkError> {
        if proposal.document_id != self.id || proposal.revision != self.revision {
            return Err(NetworkError::StaleProposal);
        }
        let revision = self
            .revision
            .checked_add(1)
            .ok_or(NetworkError::RevisionExhausted)?;
        let verified = self.network.propose(&proposal.edits)?;
        if verified != proposal.candidate {
            return Err(NetworkError::Validation);
        }
        let next = SplineNetwork::new(verified.surfaces, self.network.seams.clone())?;
        let previous = std::mem::replace(&mut self.network, next);
        if self.undo.len() == 32 {
            self.undo.remove(0);
        }
        self.undo.push(previous);
        self.revision = revision;
        Ok(())
    }

    pub fn undo(&mut self) -> Result<(), NetworkError> {
        let revision = self
            .revision
            .checked_add(1)
            .ok_or(NetworkError::RevisionExhausted)?;
        let previous = self.undo.pop().ok_or(NetworkError::NoUndo)?;
        self.network = previous;
        self.revision = revision;
        Ok(())
    }
}
