//! LIVING research: persistent protected design handles on native rational networks.
use crate::{
    cross,
    differential::{compare_ordered, NormalAlignment},
    distance,
    network::{Edge, EdgeRef, Edit, NetworkError, Seam},
    nurbs::Surface,
    spline_network::{PreparedDrag, SplineDocument, SplineNetwork, SplineProposal},
    Point,
};
use std::collections::{BTreeMap, BTreeSet};

const LOCK_TOL: f64 = 1e-8;
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LivingHandle {
    pub id: u64,
    pub patch: usize,
    pub uv: [f64; 2],
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PackagePoint {
    pub patch: usize,
    pub uv: [f64; 2],
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LivingError {
    InvalidInput,
    UnknownHandle,
    MotionBudget,
    Protection,
    Network(NetworkError),
}
impl From<NetworkError> for LivingError {
    fn from(e: NetworkError) -> Self {
        Self::Network(e)
    }
}
impl From<crate::Error> for LivingError {
    fn from(e: crate::Error) -> Self {
        Self::Network(NetworkError::Geometry(e))
    }
}
type Result<T> = std::result::Result<T, LivingError>;

#[derive(Clone, Debug, PartialEq)]
pub struct LivingDiagnostics {
    pub max_handle_residual_mm: f64,
    pub max_package_gap_mm: f64,
    pub max_exterior_pole_gap_mm: f64,
    pub max_seam_position_gap_mm: f64,
    pub max_seam_angle_deg: f64,
    pub max_shape_gap_per_mm: f64,
    pub max_curvature_gradient_gap_per_mm2: f64,
    pub max_seam_motion_mm: f64,
    /// Every surface's entire displacement is bounded by its maximum
    /// original pole displacement because fixed rational weights are positive.
    pub patch_pole_motion_bounds_mm: Vec<f64>,
    pub seam_stations: usize,
}
pub struct LivingDocument {
    document: SplineDocument,
    original: Vec<Surface>,
    locks: Vec<Edit>,
    seams: Vec<Seam>,
    alignment: Vec<NormalAlignment>,
    handles: BTreeMap<u64, LivingHandle>,
    budget: f64,
}
pub struct LivingDrag<'a> {
    owner: &'a LivingDocument,
    prepared: PreparedDrag<'a>,
    fixed_targets: Vec<Point>,
    handle: LivingHandle,
}
/// One revision-bound prepared solve for a stable ordered selection of
/// native world-space handles, with all original protection rows retained.
pub struct LivingMultiDrag<'a> {
    owner: &'a LivingDocument,
    prepared: PreparedDrag<'a>,
    fixed_targets: Vec<Point>,
    handles: Vec<LivingHandle>,
}
pub struct LivingPreview {
    proposal: SplineProposal,
    diagnostics: LivingDiagnostics,
}
impl LivingPreview {
    pub fn surfaces(&self) -> &[Surface] {
        &self.proposal.candidate().surfaces
    }
    pub fn diagnostics(&self) -> &LivingDiagnostics {
        &self.diagnostics
    }
}
fn target(edit: Edit) -> Point {
    match edit {
        Edit::Pole { target, .. } | Edit::Point { target, .. } => target,
    }
}
fn at(s: &Surface, uv: [f64; 2]) -> Result<Point> {
    Ok(s.jet_ordered(uv[0], uv[1], 0)?[0][0])
}
fn seam_uv(s: &Surface, edge: Edge, t: f64) -> [f64; 2] {
    let [u0, u1] = s.axes().0.domain();
    let [v0, v1] = s.axes().1.domain();
    let u = (u0 + (u1 - u0) * t).clamp(u0, u1);
    let v = (v0 + (v1 - v0) * t).clamp(v0, v1);
    match edge {
        Edge::UMin => [u0, v],
        Edge::UMax => [u1, v],
        Edge::VMin => [u, v0],
        Edge::VMax => [u, v1],
    }
}
fn aligned_jet(s: &Surface, e: Edge, t: f64, order: usize) -> Result<crate::Jet> {
    let uv = seam_uv(s, e, t);
    Ok(s.jet_ordered(uv[0], uv[1], order)?)
}

// The world-frame curvature at an exact along-edge knot has only one
// geometric value when the along basis provides the requested order there.
// In particular, a reversed C1 quadratic seam would compare opposite
// one-sided second derivatives at its internal knots. Refuse that graph
// for this globally smooth seam profile rather than hiding the station.
fn along_regular(s: &Surface, e: Edge, order: usize) -> bool {
    let a = if matches!(e, Edge::UMin | Edge::UMax) {
        s.axes().1
    } else {
        s.axes().0
    };
    let [lo, hi] = a.domain();
    let knots = a.knots();
    let mut i = 0;
    while i < knots.len() {
        let value = knots[i];
        let mut end = i + 1;
        while end < knots.len() && knots[end] == value {
            end += 1;
        }
        if value > lo && value < hi && a.degree().saturating_sub(end - i) < order {
            return false;
        }
        i = end;
    }
    true
}

impl LivingDocument {
    /// Admit one connected sparse native graph with G2/G3 seams, declared
    /// per-surface projected-normal directions, persistent native UV handles
    /// and package points. All exterior edge poles are automatically locked
    /// to the original design. Budget is whole-support displacement in mm.
    pub fn new(
        surfaces: Vec<Surface>,
        seams: Vec<Seam>,
        handles: Vec<LivingHandle>,
        package_points: Vec<PackagePoint>,
        normal_directions: Vec<Point>,
        max_motion_mm: f64,
    ) -> Result<Self> {
        if surfaces.len() < 2
            || seams.is_empty()
            || handles.is_empty()
            || !max_motion_mm.is_finite()
            || max_motion_mm <= 0.
            || seams.iter().any(|s| {
                s.order < 2
                    || s.order > 3
                    || s.a.patch >= surfaces.len()
                    || s.b.patch >= surfaces.len()
            })
        {
            return Err(LivingError::InvalidInput);
        }
        let mut reached = BTreeSet::from([0]);
        loop {
            let count = reached.len();
            for seam in &seams {
                if reached.contains(&seam.a.patch) {
                    reached.insert(seam.b.patch);
                }
                if reached.contains(&seam.b.patch) {
                    reached.insert(seam.a.patch);
                }
            }
            if count == reached.len() {
                break;
            }
        }
        if reached.len() != surfaces.len() {
            return Err(LivingError::InvalidInput);
        }
        if seams.iter().any(|s| {
            !along_regular(&surfaces[s.a.patch], s.a.edge, s.order)
                || !along_regular(&surfaces[s.b.patch], s.b.edge, s.order)
        }) {
            return Err(LivingError::InvalidInput);
        }
        let network = SplineNetwork::new_sparse(surfaces.clone(), seams.clone())?
            .with_projected_normals(normal_directions)?;
        let internal = seams
            .iter()
            .flat_map(|s| [s.a, s.b])
            .collect::<BTreeSet<_>>();
        let mut boundary = BTreeSet::new();
        for (patch, s) in surfaces.iter().enumerate() {
            let nu = s.axes().0.pole_count();
            let nv = s.axes().1.pole_count();
            for edge in [Edge::UMin, Edge::UMax, Edge::VMin, Edge::VMax] {
                if internal.contains(&EdgeRef { patch, edge }) {
                    continue;
                }
                for i in 0..if matches!(edge, Edge::UMin | Edge::UMax) {
                    nv
                } else {
                    nu
                } {
                    let (u, v) = match edge {
                        Edge::UMin => (0, i),
                        Edge::UMax => (nu - 1, i),
                        Edge::VMin => (i, 0),
                        Edge::VMax => (i, nv - 1),
                    };
                    boundary.insert((patch, u, v));
                }
            }
        }
        let mut locks = Vec::new();
        for (patch, u, v) in boundary {
            locks.push(Edit::Pole {
                patch,
                u,
                v,
                target: surfaces[patch].poles()[v * surfaces[patch].axes().0.pole_count() + u],
            });
        }
        for p in package_points {
            let s = surfaces.get(p.patch).ok_or(LivingError::InvalidInput)?;
            locks.push(Edit::Point {
                patch: p.patch,
                uv: p.uv,
                target: at(s, p.uv)?,
            });
        }
        let mut ids = BTreeMap::new();
        for h in handles {
            if h.id == 0 || ids.contains_key(&h.id) {
                return Err(LivingError::InvalidInput);
            }
            at(
                surfaces.get(h.patch).ok_or(LivingError::InvalidInput)?,
                h.uv,
            )?;
            ids.insert(h.id, h);
        }
        // Baseline must already be a valid constrained graph: do not
        // silently repair a broken seam at document creation.
        let initial = network.propose(&locks)?;
        if initial.surfaces.iter().zip(&surfaces).any(|(a, b)| {
            a.poles()
                .iter()
                .zip(b.poles())
                .any(|(&p, &q)| distance(p, q) > LOCK_TOL)
        }) {
            return Err(LivingError::Protection);
        }
        let mut alignment = Vec::new();
        for seam in &seams {
            let a = aligned_jet(&surfaces[seam.a.patch], seam.a.edge, 0.5, 2)?;
            let b = aligned_jet(&surfaces[seam.b.patch], seam.b.edge, 0.5, 2)?;
            let x = cross(a[1][0], a[0][1]);
            let y = cross(b[1][0], b[0][1]);
            alignment.push(if x.iter().zip(y).map(|(&p, q)| p * q).sum::<f64>() >= 0. {
                NormalAlignment::Same
            } else {
                NormalAlignment::Opposite
            });
        }
        Ok(Self {
            document: SplineDocument::new(network)?,
            original: surfaces,
            locks,
            seams,
            alignment,
            handles: ids,
            budget: max_motion_mm,
        })
    }
    pub fn revision(&self) -> u64 {
        self.document.revision()
    }
    pub fn surfaces(&self) -> &[Surface] {
        self.document.network().surfaces()
    }
    pub fn handle_position(&self, id: u64) -> Result<Point> {
        let h = self.handles.get(&id).ok_or(LivingError::UnknownHandle)?;
        at(&self.surfaces()[h.patch], h.uv)
    }
    pub fn begin_drag(&self, id: u64) -> Result<LivingDrag<'_>> {
        let h = *self.handles.get(&id).ok_or(LivingError::UnknownHandle)?;
        let mut edits = self.locks.clone();
        edits.push(Edit::Point {
            patch: h.patch,
            uv: h.uv,
            target: self.handle_position(id)?,
        });
        Ok(LivingDrag {
            owner: self,
            prepared: self.document.prepare_drag(&edits)?,
            fixed_targets: self.locks.iter().copied().map(target).collect(),
            handle: h,
        })
    }
    /// Prepare all distinct requested handle rows together. The input order
    /// is the target order for every frame; original fixed protection rows
    /// and the document revision are unchanged. No sequence of single edits.
    pub fn begin_multi_drag(&self, ids: &[u64]) -> Result<LivingMultiDrag<'_>> {
        if ids.is_empty() {
            return Err(LivingError::InvalidInput);
        }
        let mut seen = BTreeSet::new();
        let mut handles = Vec::with_capacity(ids.len());
        let mut edits = self.locks.clone();
        for &id in ids {
            if !seen.insert(id) {
                return Err(LivingError::InvalidInput);
            }
            let h = *self.handles.get(&id).ok_or(LivingError::UnknownHandle)?;
            edits.push(Edit::Point {
                patch: h.patch,
                uv: h.uv,
                target: self.handle_position(id)?,
            });
            handles.push(h);
        }
        Ok(LivingMultiDrag {
            owner: self,
            prepared: self.document.prepare_drag(&edits)?,
            fixed_targets: self.locks.iter().copied().map(target).collect(),
            handles,
        })
    }
    pub fn commit(&mut self, preview: LivingPreview) -> Result<()> {
        // Underlying transaction independently solves and checks document ID,
        // revision and complete native candidate equality.
        Ok(self.document.commit(preview.proposal)?)
    }
    pub fn undo(&mut self) -> Result<()> {
        Ok(self.document.undo()?)
    }

    fn diagnostics(
        &self,
        surfaces: &[Surface],
        handle: LivingHandle,
        wanted: Point,
    ) -> Result<LivingDiagnostics> {
        let mut d = LivingDiagnostics {
            max_handle_residual_mm: distance(at(&surfaces[handle.patch], handle.uv)?, wanted),
            max_package_gap_mm: 0.,
            max_exterior_pole_gap_mm: 0.,
            max_seam_position_gap_mm: 0.,
            max_seam_angle_deg: 0.,
            max_shape_gap_per_mm: 0.,
            max_curvature_gradient_gap_per_mm2: 0.,
            max_seam_motion_mm: 0.,
            patch_pole_motion_bounds_mm: Vec::new(),
            seam_stations: 0,
        };
        for lock in &self.locks {
            match *lock {
                Edit::Pole {
                    patch,
                    u,
                    v,
                    target,
                } => {
                    let s = &surfaces[patch];
                    let p = s.poles()[v * s.axes().0.pole_count() + u];
                    d.max_exterior_pole_gap_mm =
                        d.max_exterior_pole_gap_mm.max(distance(p, target));
                }
                Edit::Point { patch, uv, target } => {
                    d.max_package_gap_mm = d
                        .max_package_gap_mm
                        .max(distance(at(&surfaces[patch], uv)?, target));
                }
            }
        }
        for (s, original) in surfaces.iter().zip(&self.original) {
            if s.axes() != original.axes() || s.weights() != original.weights() {
                return Err(LivingError::Protection);
            }
            let motion = s
                .poles()
                .iter()
                .zip(original.poles())
                .map(|(&p, &q)| distance(p, q))
                .fold(0_f64, f64::max);
            if !motion.is_finite() || motion > self.budget {
                return Err(LivingError::MotionBudget);
            }
            d.patch_pole_motion_bounds_mm.push(motion);
        }
        for (i, seam) in self.seams.iter().enumerate() {
            for j in 0..=32 {
                let t = j as f64 / 32.;
                let a = aligned_jet(&surfaces[seam.a.patch], seam.a.edge, t, seam.order)?;
                let b = aligned_jet(
                    &surfaces[seam.b.patch],
                    seam.b.edge,
                    if seam.reverse { 1. - t } else { t },
                    seam.order,
                )?;
                let m = compare_ordered(&a, &b, self.alignment[i], seam.order)?;
                d.max_seam_position_gap_mm = d.max_seam_position_gap_mm.max(m.position_gap_mm);
                d.max_seam_angle_deg = d.max_seam_angle_deg.max(m.normal_angle_deg.unwrap_or(0.));
                d.max_shape_gap_per_mm = d
                    .max_shape_gap_per_mm
                    .max(m.shape_operator_gap.unwrap_or(0.));
                d.max_curvature_gradient_gap_per_mm2 = d
                    .max_curvature_gradient_gap_per_mm2
                    .max(m.curvature_gradient_gap.unwrap_or(0.));
                let base = aligned_jet(&self.original[seam.a.patch], seam.a.edge, t, 0)?[0][0];
                d.max_seam_motion_mm = d.max_seam_motion_mm.max(distance(a[0][0], base));
                d.seam_stations += 1;
            }
        }
        if d.max_handle_residual_mm > LOCK_TOL
            || d.max_package_gap_mm > LOCK_TOL
            || d.max_exterior_pole_gap_mm > LOCK_TOL
            || d.max_seam_position_gap_mm > LOCK_TOL
            || d.max_seam_angle_deg > 0.1
            || d.max_shape_gap_per_mm > 1e-7
            || d.max_curvature_gradient_gap_per_mm2 > 1e-7
        {
            return Err(LivingError::Protection);
        }
        Ok(d)
    }
}
impl LivingDrag<'_> {
    pub fn reused_factors(&self) -> bool {
        self.prepared.reused_factors()
    }
    pub fn preview(&self, new_position: Point) -> Result<LivingPreview> {
        if !new_position.iter().all(|v| v.is_finite()) {
            return Err(LivingError::InvalidInput);
        }
        if distance(
            new_position,
            at(&self.owner.original[self.handle.patch], self.handle.uv)?,
        ) > self.owner.budget
        {
            return Err(LivingError::MotionBudget);
        }
        let mut targets = self.fixed_targets.clone();
        targets.push(new_position);
        let proposal = self.prepared.preview(&targets)?;
        let diagnostics =
            self.owner
                .diagnostics(&proposal.candidate().surfaces, self.handle, new_position)?;
        Ok(LivingPreview {
            proposal,
            diagnostics,
        })
    }
}

impl LivingMultiDrag<'_> {
    /// Exact ordered hard-row matrix reused from a prior preparation.
    pub fn reused_factors(&self) -> bool {
        self.prepared.reused_factors()
    }

    /// Solve all world targets simultaneously with original package and
    /// perimeter locks. Return a non-mutating, revision-bound preview only
    /// after every target, protected region and seam check passes.
    pub fn preview(&self, positions: &[Point]) -> Result<LivingPreview> {
        if positions.len() != self.handles.len()
            || !positions.iter().flatten().all(|v| v.is_finite())
        {
            return Err(LivingError::InvalidInput);
        }
        for (h, &wanted) in self.handles.iter().zip(positions) {
            let displacement = distance(wanted, at(&self.owner.original[h.patch], h.uv)?);
            if !displacement.is_finite() || displacement > self.owner.budget {
                return Err(LivingError::MotionBudget);
            }
        }
        let mut targets = self.fixed_targets.clone();
        targets.extend_from_slice(positions);
        let proposal = self.prepared.preview(&targets)?;
        let surfaces = &proposal.candidate().surfaces;
        // Share the established protection, whole positive-weight pole
        // motion and seam diagnostics once, not once per dynamic handle.
        let mut diagnostics = self
            .owner
            .diagnostics(surfaces, self.handles[0], positions[0])?;
        for (h, &wanted) in self.handles.iter().zip(positions) {
            let residual = distance(at(&surfaces[h.patch], h.uv)?, wanted);
            if !residual.is_finite() || residual > LOCK_TOL {
                return Err(LivingError::Protection);
            }
            diagnostics.max_handle_residual_mm = diagnostics.max_handle_residual_mm.max(residual);
        }
        Ok(LivingPreview {
            proposal,
            diagnostics,
        })
    }
}
