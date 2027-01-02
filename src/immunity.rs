//! IMMUNITY research: explicit native diagnosis, bounded repair proposals,
//! independent revalidation, and revision-safe acceptance. Not a general
//! automatic geometry healer or an embedded-solid certification.
use crate::{
    differential::{analyze, certify_rational_surface_normal},
    distance,
    healing::{
        audit_compatible_seam_gap, reconcile_and_repair_rational_rectangular_native_shell,
        repair_rectangular_native_shell, RectangularShellRepair, SeamHealError, ShellHealError,
    },
    network::Edge,
    sewing::{
        sew_closed_native_multicell_rectangular_shell, sew_closed_native_region_shell,
        sew_closed_native_trim_shell, NativeSewError, NativeSewFace, NativeTrimShell,
    },
    trim::{FreeTrimRegion, TrimLocation, UvCurve},
    Point, NEXT_DOCUMENT,
};
mod curvature;

use std::{
    collections::{BTreeMap, BTreeSet},
    sync::atomic::Ordering,
};

#[derive(Clone, Debug, PartialEq)]
pub struct ImmunityPolicy {
    pub repair_budget_mm: f64,
    pub sewing_tolerance_mm: f64,
    pub protected_face_ids: Vec<u64>,
    pub protected_hardpoints: Vec<ProtectedHardpoint>,
    /// Optional user-selected diagnostic ceiling, not a generic Class-A gate.
    pub max_abs_principal_curvature_per_mm: Option<f64>,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ProtectedHardpoint {
    pub face_id: u64,
    pub uv: [f64; 2],
    pub max_move_mm: f64,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Actionability {
    RepairCandidate,
    Refuse,
    Observation,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SeamBasis {
    Compatible,
    NeedsExactReconciliation,
    IncompatibleWeights,
    UnsupportedTrim,
}
#[derive(Clone, Debug, PartialEq)]
pub enum DefectKind {
    InvalidFace {
        face_id: u64,
    },
    EdgeIncidence {
        edge_id: u64,
        uses: usize,
    },
    EdgeOrientation {
        edge_id: u64,
    },
    MalformedRing {
        face_id: u64,
    },
    SeamGap {
        edge_id: u64,
        max_sample_mm: f64,
        whole_coefficient_bound_mm: Option<f64>,
    },
    BasisUnaligned {
        edge_id: u64,
    },
    NonRectangularRepairProfile {
        face_id: u64,
    },
    SingularSurface {
        face_id: u64,
        uv: [f64; 2],
    },
    CurvatureExceeded {
        face_id: u64,
        uv: [f64; 2],
        measured_per_mm: f64,
        limit_per_mm: f64,
    },
    UncertifiedRegularity {
        face_id: u64,
    },
    NoTrimStations {
        face_id: u64,
    },
    UncertifiedSewing {
        error: NativeSewError,
    },
}
#[derive(Clone, Debug, PartialEq)]
pub struct DiagnosticIssue {
    pub kind: DefectKind,
    pub actionability: Actionability,
}
#[derive(Clone, Debug, PartialEq)]
pub struct FaceDiagnosis {
    pub face_id: u64,
    pub rectangular_profile: bool,
    pub sampled_stations: usize,
    pub max_abs_principal_curvature_per_mm: f64,
    pub projected_normal_lower_bound: Option<f64>,
}
#[derive(Clone, Debug, PartialEq)]
pub struct SeamDiagnosis {
    pub edge_id: u64,
    pub faces: [u64; 2],
    pub basis: SeamBasis,
    pub max_sample_gap_mm: f64,
    pub whole_coefficient_bound_mm: Option<f64>,
    pub sampled_stations: usize,
}
#[derive(Clone, Debug, PartialEq)]
pub struct ImmunityReport {
    pub issues: Vec<DiagnosticIssue>,
    pub faces: Vec<FaceDiagnosis>,
    pub seams: Vec<SeamDiagnosis>,
    pub original_or_candidate_sewing_error: Option<NativeSewError>,
}
impl ImmunityReport {
    /// Within the declared profile and requested policy. Not an arbitrary
    /// embedded solid, all-continuity or visual-fairness certificate.
    pub fn is_healthy(&self) -> bool {
        self.original_or_candidate_sewing_error.is_none()
            && self
                .issues
                .iter()
                .all(|x| x.actionability == Actionability::Observation)
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RepairMethod {
    Compatible,
    ExactRationalReconcile,
    PlanarCurvatureRelaxation,
}
#[derive(Clone, Debug, PartialEq)]
pub enum RefusalReason {
    DisqualifyingDefect,
    NoAdmittedRepair,
    BoundedRepair(ShellHealError),
    SourceLineage,
    Revalidation,
    ProtectedFaceMoved {
        face_id: u64,
    },
    HardpointMoved {
        face_id: u64,
        uv: [f64; 2],
        movement_mm: f64,
        allowance_mm: f64,
    },
}
#[derive(Clone, Debug, PartialEq)]
pub struct ImmunityRefusal {
    pub reason: RefusalReason,
    pub before: ImmunityReport,
}
#[derive(Clone, Debug, PartialEq)]
pub struct CurvatureRepairCertificate {
    pub face_id: u64,
    pub plane_axis: usize,
    pub plane_coordinate_mm: f64,
    pub displacement_upper_mm: f64,
    pub before_peak_curvature_per_mm: f64,
    pub after_peak_curvature_per_mm: f64,
    /// Exact coefficient plane and regular chart proof, not a sampled estimate.
    pub certified_planar_curvature_per_mm: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct RepairMeasurements {
    pub whole_support_displacement_upper_mm: f64,
    pub max_sampled_support_displacement_mm: f64,
    pub max_protected_face_sample_move_mm: f64,
    pub max_protected_hardpoint_move_mm: f64,
    pub max_paired_lift_bound_mm: f64,
    pub independent_source_stations: usize,
    pub changed_poles: usize,
    pub exact_insertions: usize,
    pub min_projected_normal_lower_bound: f64,
    pub curvature_repairs: Vec<CurvatureRepairCertificate>,
}
#[derive(Clone, Debug, PartialEq)]
pub struct ImmunityProposal {
    document_id: u64,
    base_revision: u64,
    source: Vec<NativeSewFace>,
    method: RepairMethod,
    before: ImmunityReport,
    after: ImmunityReport,
    shell: NativeTrimShell,
    measurements: RepairMeasurements,
}
impl ImmunityProposal {
    pub fn method(&self) -> RepairMethod {
        self.method
    }
    pub fn before(&self) -> &ImmunityReport {
        &self.before
    }
    pub fn after(&self) -> &ImmunityReport {
        &self.after
    }
    pub fn shell(&self) -> &NativeTrimShell {
        &self.shell
    }
    pub fn measurements(&self) -> &RepairMeasurements {
        &self.measurements
    }
}
#[derive(Clone, Debug, PartialEq)]
pub enum ImmunityPreview {
    Healthy(Box<ImmunityReport>),
    Repair(Box<ImmunityProposal>),
    Refused(Box<ImmunityRefusal>),
}
/// Explicit opt-in atomic compatible seam and planar interior repair.
#[derive(Clone, Debug, PartialEq)]
pub struct MixedImmunityProposal {
    data: PreparedProposal,
}
impl MixedImmunityProposal {
    pub fn before(&self) -> &ImmunityReport {
        &self.data.before
    }
    pub fn after(&self) -> &ImmunityReport {
        &self.data.after
    }
    pub fn shell(&self) -> &NativeTrimShell {
        &self.data.shell
    }
    pub fn measurements(&self) -> &RepairMeasurements {
        &self.data.measurements
    }
}
/// Mixed repair is a distinct opt-in contract, not a legacy RepairMethod.
#[derive(Clone, Debug, PartialEq)]
pub enum MixedImmunityPreview {
    Healthy(Box<ImmunityReport>),
    Repair(Box<MixedImmunityProposal>),
    Refused(Box<ImmunityRefusal>),
}
#[derive(Clone, Debug, PartialEq)]
struct PreparedProposal {
    document_id: u64,
    base_revision: u64,
    source: Vec<NativeSewFace>,
    before: ImmunityReport,
    after: ImmunityReport,
    shell: NativeTrimShell,
    measurements: RepairMeasurements,
}
impl PreparedProposal {
    fn into_legacy(self, method: RepairMethod) -> ImmunityProposal {
        ImmunityProposal {
            document_id: self.document_id,
            base_revision: self.base_revision,
            source: self.source,
            method,
            before: self.before,
            after: self.after,
            shell: self.shell,
            measurements: self.measurements,
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum PreviewMode {
    Legacy,
    Mixed,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum DraftMethod {
    Legacy(RepairMethod),
    Mixed,
}
enum PreparedPreview {
    Healthy(Box<ImmunityReport>),
    Repair(DraftMethod, Box<PreparedProposal>),
    Refused(Box<ImmunityRefusal>),
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ImmunityError {
    InvalidInput,
    RevisionExhausted,
    ForeignProposal,
    StaleProposal,
    RevalidationFailed,
}
#[derive(Debug)]
pub struct ImmunityDocument {
    id: u64,
    revision: u64,
    faces: Vec<NativeSewFace>,
    policy: ImmunityPolicy,
    protected_targets: Vec<Point>,
}

fn valid_policy(policy: &ImmunityPolicy) -> bool {
    [policy.repair_budget_mm, policy.sewing_tolerance_mm]
        .iter()
        .all(|&x| x.is_finite() && 0. < x && x <= 0.01)
        && policy
            .max_abs_principal_curvature_per_mm
            .is_none_or(|x| x.is_finite() && x > 0.)
        && policy.protected_face_ids.len() <= 16
        && policy.protected_hardpoints.len() <= 128
        && policy.protected_hardpoints.iter().all(|x| {
            x.uv.iter().all(|v| v.is_finite())
                && x.max_move_mm.is_finite()
                && (0.0..=1e-8).contains(&x.max_move_mm)
        })
}
fn rectangular(f: &NativeSewFace) -> bool {
    f.arcs.len() == 4
        && FreeTrimRegion::untrimmed(f.region.surface().clone())
            .is_ok_and(|r| r.loops() == f.region.loops())
}
fn curve(f: &NativeSewFace, i: usize) -> Option<&UvCurve> {
    f.region.loops().iter().flatten().nth(i)
}
fn param(c: &UvCurve, t: f64) -> f64 {
    let [lo, hi] = c.axis().domain();
    if t == 0. {
        lo
    } else if t == 1. {
        hi
    } else {
        lo + (hi - lo) * t
    }
}
fn position(f: &NativeSewFace, uv: [f64; 2]) -> Option<Point> {
    Some(f.region.surface().jet_ordered(uv[0], uv[1], 0).ok()?[0][0])
}
fn edge_position(f: &NativeSewFace, c: &UvCurve, t: f64) -> Option<Point> {
    position(f, c.jet(param(c, t)).ok()?[0])
}
fn issue(issues: &mut Vec<DiagnosticIssue>, kind: DefectKind, actionability: Actionability) {
    issues.push(DiagnosticIssue {
        kind,
        actionability,
    });
}
fn diagnose(faces: &[NativeSewFace], policy: &ImmunityPolicy) -> ImmunityReport {
    use Actionability::*;
    let mut issues = Vec::new();
    let mut face_data = Vec::new();
    let mut seams = Vec::new();
    let mut ids = BTreeSet::new();
    let mut edges = BTreeMap::<u64, Vec<(usize, usize)>>::new();
    let all_rect = faces.iter().all(rectangular);
    for (i, f) in faces.iter().enumerate() {
        if f.id == 0 || !ids.insert(f.id) {
            issue(
                &mut issues,
                DefectKind::InvalidFace { face_id: f.id },
                Refuse,
            );
        }
        let rect = rectangular(f);
        if !rect {
            issue(
                &mut issues,
                DefectKind::NonRectangularRepairProfile { face_id: f.id },
                Observation,
            );
        }
        let expected = f.region.loops().iter().map(Vec::len).sum::<usize>();
        if f.arcs.len() != expected {
            issue(
                &mut issues,
                DefectKind::MalformedRing { face_id: f.id },
                Refuse,
            );
        } else {
            let mut off = 0;
            for ring in f.region.loops() {
                for j in 0..ring.len() {
                    let a = f.arcs[off + j];
                    if a.vertices[0] == a.vertices[1]
                        || a.vertices[1] != f.arcs[off + (j + 1) % ring.len()].vertices[0]
                    {
                        issue(
                            &mut issues,
                            DefectKind::MalformedRing { face_id: f.id },
                            Refuse,
                        );
                    }
                    edges.entry(a.edge_id).or_default().push((i, off + j));
                }
                off += ring.len();
            }
        }
        let surface = f.region.surface();
        let [u0, u1] = surface.axes().0.domain();
        let [v0, v1] = surface.axes().1.domain();
        let mut sampled_stations = 0;
        let mut peak = 0.0_f64;
        let mut worst = [u0, v0];
        let mut singular = None;
        let mut direction = None;
        let mut points = Vec::new();
        for j in 0..=10 {
            for k in 0..=10 {
                let uv = [
                    u0 + (u1 - u0) * j as f64 / 10.,
                    v0 + (v1 - v0) * k as f64 / 10.,
                ];
                if f.region
                    .classify(uv)
                    .is_ok_and(|p| p != TrimLocation::Outside)
                {
                    points.push(uv);
                }
            }
        }
        // Boundary samples supplement chart-grid stations for trimmed faces.
        for c in f.region.loops().iter().flatten() {
            for j in 0..=8 {
                if let Ok(p) = c.jet(param(c, j as f64 / 8.)) {
                    points.push(p[0]);
                }
            }
        }
        for uv in points {
            match surface.jet(uv[0], uv[1]).and_then(|j| analyze(&j)) {
                Ok(data) => {
                    sampled_stations += 1;
                    let p = data.principal[0].abs().max(data.principal[1].abs());
                    if !p.is_finite() {
                        singular.get_or_insert(uv);
                        continue;
                    }
                    if p > peak {
                        peak = p;
                        worst = uv;
                    }
                    direction.get_or_insert(data.normal);
                }
                Err(_) => {
                    singular.get_or_insert(uv);
                }
            }
        }
        if let Some(uv) = singular {
            issue(
                &mut issues,
                DefectKind::SingularSurface { face_id: f.id, uv },
                Refuse,
            );
        }
        if sampled_stations == 0 {
            issue(
                &mut issues,
                DefectKind::NoTrimStations { face_id: f.id },
                Refuse,
            );
        }
        if let Some(limit) = policy.max_abs_principal_curvature_per_mm {
            if peak > limit {
                issue(
                    &mut issues,
                    DefectKind::CurvatureExceeded {
                        face_id: f.id,
                        uv: worst,
                        measured_per_mm: peak,
                        limit_per_mm: limit,
                    },
                    if !policy.protected_face_ids.contains(&f.id)
                        && curvature::propose_planar_patch(f, policy.repair_budget_mm).is_some()
                    {
                        RepairCandidate
                    } else {
                        Refuse
                    },
                );
            }
        }
        let lower = direction.and_then(|n| {
            certify_rational_surface_normal(surface, n)
                .ok()
                .map(|p| p.lower_bound)
        });
        if lower.is_none() {
            issue(
                &mut issues,
                DefectKind::UncertifiedRegularity { face_id: f.id },
                Observation,
            );
        }
        face_data.push(FaceDiagnosis {
            face_id: f.id,
            rectangular_profile: rect,
            sampled_stations,
            max_abs_principal_curvature_per_mm: peak,
            projected_normal_lower_bound: lower,
        });
    }
    let sew_result = if all_rect {
        sew_closed_native_multicell_rectangular_shell(faces, policy.sewing_tolerance_mm).map(|_| ())
    } else if faces.iter().any(|f| f.region.loops().len() > 1) {
        sew_closed_native_region_shell(faces, policy.sewing_tolerance_mm).map(|_| ())
    } else {
        sew_closed_native_trim_shell(faces, policy.sewing_tolerance_mm).map(|_| ())
    };
    let sewing_error = sew_result.err();
    let side = [Edge::VMin, Edge::UMax, Edge::VMax, Edge::UMin];
    for (id, uses) in edges {
        let [(a, j), (b, k)] = uses.as_slice() else {
            issue(
                &mut issues,
                DefectKind::EdgeIncidence {
                    edge_id: id,
                    uses: uses.len(),
                },
                Refuse,
            );
            continue;
        };
        let f = &faces[*a];
        let g = &faces[*b];
        let x = f.arcs[*j].vertices;
        let y = g.arcs[*k].vertices;
        let oriented = |v: [u64; 2], reversed: bool| if reversed { [v[1], v[0]] } else { v };
        let [p, q] = oriented(y, g.reversed);
        if f.id == g.id || oriented(x, f.reversed) != [q, p] {
            issue(
                &mut issues,
                DefectKind::EdgeOrientation { edge_id: id },
                Refuse,
            );
            continue;
        }
        let same = x == y;
        let Some(ca) = curve(f, *j) else { continue };
        let Some(cb) = curve(g, *k) else { continue };
        let mut peak = 0.0_f64;
        let mut n = 0;
        for i in 0..=24 {
            let t = i as f64 / 24.;
            if let (Some(p), Some(q)) = (
                edge_position(f, ca, t),
                edge_position(g, cb, if same { t } else { 1. - t }),
            ) {
                peak = peak.max(distance(p, q));
                n += 1;
            }
        }
        if n != 25 {
            issue(
                &mut issues,
                DefectKind::UncertifiedSewing {
                    error: NativeSewError::SingularBoundary {
                        face_id: f.id,
                        arc_index: *j,
                    },
                },
                Refuse,
            );
        }
        let (basis, bound) = if rectangular(f) && rectangular(g) {
            let reverse = !same ^ (*j >= 2) ^ (*k >= 2);
            match audit_compatible_seam_gap(
                f.region.surface(),
                side[*j],
                g.region.surface(),
                side[*k],
                reverse,
            ) {
                Ok(a) => (SeamBasis::Compatible, Some(a.whole_gap_upper_mm)),
                Err(SeamHealError::IncompatibleBasis) => {
                    (SeamBasis::NeedsExactReconciliation, None)
                }
                Err(_) => (SeamBasis::IncompatibleWeights, None),
            }
        } else {
            (SeamBasis::UnsupportedTrim, None)
        };
        let fixable = all_rect
            && matches!(
                basis,
                SeamBasis::Compatible | SeamBasis::NeedsExactReconciliation
            );
        let candidate = peak > policy.sewing_tolerance_mm
            || (sewing_error.is_some() && bound.is_some_and(|b| b > policy.sewing_tolerance_mm));
        if candidate {
            // The triangle inequality supplies an actual impossibility
            // witness only when a measured gap exceeds both displacement budgets.
            let action = if fixable && peak <= 2. * policy.repair_budget_mm + 1e-12 {
                RepairCandidate
            } else {
                Refuse
            };
            issue(
                &mut issues,
                DefectKind::SeamGap {
                    edge_id: id,
                    max_sample_mm: peak,
                    whole_coefficient_bound_mm: bound,
                },
                action,
            );
        } else if basis == SeamBasis::NeedsExactReconciliation && sewing_error.is_some() && all_rect
        {
            issue(
                &mut issues,
                DefectKind::BasisUnaligned { edge_id: id },
                RepairCandidate,
            );
        }
        seams.push(SeamDiagnosis {
            edge_id: id,
            faces: [f.id, g.id],
            basis,
            max_sample_gap_mm: peak,
            whole_coefficient_bound_mm: bound,
            sampled_stations: n,
        });
    }
    if let Some(error) = &sewing_error {
        let recoverable = matches!(
            error,
            NativeSewError::VertexGap { .. } | NativeSewError::Seam { .. }
        ) && issues.iter().any(|x| x.actionability == RepairCandidate);
        if !recoverable {
            issue(
                &mut issues,
                DefectKind::UncertifiedSewing {
                    error: error.clone(),
                },
                Refuse,
            );
        }
    }
    ImmunityReport {
        issues,
        faces: face_data,
        seams,
        original_or_candidate_sewing_error: sewing_error,
    }
}

struct RepairDraft {
    shell: NativeTrimShell,
    max_support_displacement_upper_mm: f64,
    face_bounds_mm: Vec<(u64, f64)>,
    changed_poles: usize,
    min_projected_normal_lower_bound: f64,
    exact_insertions: usize,
    planar_faces: Vec<(u64, usize, f64, f64)>,
}
impl RepairDraft {
    fn from_core(r: RectangularShellRepair, exact_insertions: usize) -> Self {
        Self {
            shell: r.shell,
            max_support_displacement_upper_mm: r.max_support_displacement_upper_mm,
            face_bounds_mm: r.face_bounds_mm,
            changed_poles: r.changed_poles,
            min_projected_normal_lower_bound: r.min_projected_normal_lower_bound,
            exact_insertions,
            planar_faces: vec![],
        }
    }
}
fn planar_draft(
    faces: &[NativeSewFace],
    policy: &ImmunityPolicy,
    targets: &BTreeSet<u64>,
) -> Result<RepairDraft, RefusalReason> {
    let mut repaired = Vec::new();
    let mut face_bounds_mm = Vec::new();
    let mut planar_faces = Vec::new();
    let mut max_support_displacement_upper_mm = 0.0_f64;
    let mut min_projected_normal_lower_bound = f64::INFINITY;
    let mut changed_poles = 0;
    for f in faces {
        if targets.contains(&f.id) {
            if policy.protected_face_ids.contains(&f.id) {
                return Err(RefusalReason::ProtectedFaceMoved { face_id: f.id });
            }
            let r = curvature::propose_planar_patch(f, policy.repair_budget_mm)
                .ok_or(RefusalReason::NoAdmittedRepair)?;
            face_bounds_mm.push((f.id, r.displacement_upper_mm));
            planar_faces.push((f.id, r.axis, r.coordinate, r.displacement_upper_mm));
            max_support_displacement_upper_mm =
                max_support_displacement_upper_mm.max(r.displacement_upper_mm);
            min_projected_normal_lower_bound = min_projected_normal_lower_bound.min(r.normal_lower);
            changed_poles += r.changed_poles;
            repaired.push(r.face);
        } else {
            face_bounds_mm.push((f.id, 0.));
            min_projected_normal_lower_bound = min_projected_normal_lower_bound
                .min(curvature::whole_normal_lower(f).ok_or(RefusalReason::Revalidation)?);
            repaired.push(f.clone());
        }
    }
    let shell =
        sew_closed_native_multicell_rectangular_shell(&repaired, policy.sewing_tolerance_mm)
            .map_err(|_| RefusalReason::Revalidation)?;
    Ok(RepairDraft {
        shell,
        max_support_displacement_upper_mm,
        face_bounds_mm,
        changed_poles,
        min_projected_normal_lower_bound,
        exact_insertions: 0,
        planar_faces,
    })
}

/// Compose two admitted repairs against one immutable source. Curvature
/// targets are exact stage-one anchors: their original perimeter and full
/// control net may not be changed by seam repair. The intermediate shell
/// is never published, and its fresh diagnosis must contain exactly the
/// original curvature defects and no other active defects.
fn mixed_compatible_planar_draft(
    faces: &[NativeSewFace],
    policy: &ImmunityPolicy,
    before: &ImmunityReport,
    targets: &BTreeSet<u64>,
) -> Result<RepairDraft, RefusalReason> {
    if targets.is_empty()
        || before
            .seams
            .iter()
            .any(|s| s.basis != SeamBasis::Compatible)
        || !before.issues.iter().any(|issue| {
            issue.actionability == Actionability::RepairCandidate
                && matches!(issue.kind, DefectKind::SeamGap { .. })
        })
        || before.issues.iter().any(|issue| {
            issue.actionability == Actionability::RepairCandidate
                && !matches!(
                    issue.kind,
                    DefectKind::SeamGap { .. } | DefectKind::CurvatureExceeded { .. }
                )
        })
    {
        return Err(RefusalReason::NoAdmittedRepair);
    }
    // These additional anchors are stage-local; the actual policy is
    // preserved for stage two and final source hardpoint acceptance.
    let protected: Vec<u64> = policy
        .protected_face_ids
        .iter()
        .copied()
        .chain(targets.iter().copied())
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    let seam = repair_rectangular_native_shell(
        faces,
        &protected,
        policy.repair_budget_mm,
        policy.sewing_tolerance_mm,
    )
    .map_err(RefusalReason::BoundedRepair)?;
    if !seam.matches_sources(faces) {
        return Err(RefusalReason::SourceLineage);
    }
    let intermediate = seam.shell.faces();
    for f in intermediate {
        let original = faces
            .iter()
            .find(|src| src.id == f.id)
            .ok_or(RefusalReason::SourceLineage)?;
        if original.region.loops() != f.region.loops()
            || original.arcs != f.arcs
            || original.reversed != f.reversed
            || original.region.surface().axes() != f.region.surface().axes()
            || original.region.surface().weights() != f.region.surface().weights()
        {
            return Err(RefusalReason::SourceLineage);
        }
        if protected.contains(&f.id) && original != f {
            return Err(RefusalReason::ProtectedFaceMoved { face_id: f.id });
        }
    }
    let mid = diagnose(intermediate, policy);
    if mid.original_or_candidate_sewing_error.is_some()
        || mid.issues.iter().any(|issue| {
            issue.actionability == Actionability::Refuse
                || (issue.actionability == Actionability::RepairCandidate
                    && !matches!(issue.kind, DefectKind::CurvatureExceeded { .. }))
        })
    {
        return Err(RefusalReason::Revalidation);
    }
    let mid_targets: BTreeSet<_> = mid
        .issues
        .iter()
        .filter_map(|issue| match (&issue.actionability, &issue.kind) {
            (Actionability::RepairCandidate, DefectKind::CurvatureExceeded { face_id, .. }) => {
                Some(*face_id)
            }
            _ => None,
        })
        .collect();
    if &mid_targets != targets {
        return Err(RefusalReason::Revalidation);
    }
    let mut planar = planar_draft(intermediate, policy, targets)?;
    // Compose per-original-face whole-support bounds by the triangle
    // inequality; never sum unrelated face maxima or treat two independent
    // stage allowances as a larger caller budget. Zero is exact.
    let mut max_bound = 0.0_f64;
    for (id, b) in &mut planar.face_bounds_mm {
        let &(_, a) = seam
            .face_bounds_mm
            .iter()
            .find(|(source_id, _)| source_id == id)
            .ok_or(RefusalReason::SourceLineage)?;
        *b = if a == 0. {
            *b
        } else if *b == 0. {
            a
        } else {
            (a + *b).next_up()
        };
        if !b.is_finite() || *b > policy.repair_budget_mm {
            return Err(RefusalReason::BoundedRepair(
                ShellHealError::OutsideBudget {
                    upper_mm: *b,
                    budget_mm: policy.repair_budget_mm,
                },
            ));
        }
        max_bound = max_bound.max(*b);
    }
    planar.max_support_displacement_upper_mm = max_bound;
    planar.changed_poles += seam.changed_poles;
    planar.min_projected_normal_lower_bound = planar
        .min_projected_normal_lower_bound
        .min(seam.min_projected_normal_lower_bound);
    Ok(planar)
}

impl ImmunityDocument {
    pub fn new(faces: Vec<NativeSewFace>, policy: ImmunityPolicy) -> Result<Self, ImmunityError> {
        if faces.is_empty()
            || faces.len() > 16
            || !valid_policy(&policy)
            || policy
                .protected_face_ids
                .iter()
                .any(|id| !faces.iter().any(|f| f.id == *id))
        {
            return Err(ImmunityError::InvalidInput);
        }
        let targets = policy
            .protected_hardpoints
            .iter()
            .map(|h| {
                let f = faces.iter().find(|f| f.id == h.face_id)?;
                if f.region.classify(h.uv).ok()? == TrimLocation::Outside {
                    return None;
                }
                position(f, h.uv)
            })
            .collect::<Option<Vec<_>>>()
            .ok_or(ImmunityError::InvalidInput)?;
        let id = NEXT_DOCUMENT
            .try_update(Ordering::Relaxed, Ordering::Relaxed, |x| x.checked_add(1))
            .map_err(|_| ImmunityError::RevisionExhausted)?;
        Ok(Self {
            id,
            revision: 0,
            faces,
            policy,
            protected_targets: targets,
        })
    }
    pub fn revision(&self) -> u64 {
        self.revision
    }
    pub fn faces(&self) -> &[NativeSewFace] {
        &self.faces
    }
    pub fn diagnose(&self) -> ImmunityReport {
        diagnose(&self.faces, &self.policy)
    }
    /// Legacy repair contract. Combined active defects remain explicitly refused.
    pub fn preview(&self) -> ImmunityPreview {
        match self.prepare_preview(PreviewMode::Legacy) {
            PreparedPreview::Healthy(report) => ImmunityPreview::Healthy(report),
            PreparedPreview::Refused(refusal) => ImmunityPreview::Refused(refusal),
            PreparedPreview::Repair(DraftMethod::Legacy(method), data) => {
                ImmunityPreview::Repair(Box::new(data.into_legacy(method)))
            }
            PreparedPreview::Repair(DraftMethod::Mixed, data) => {
                ImmunityPreview::Refused(Box::new(ImmunityRefusal {
                    reason: RefusalReason::Revalidation,
                    before: data.before,
                }))
            }
        }
    }
    /// Explicitly request the bounded mixed operation. Healthy input is
    /// reported unchanged; a single repair strategy must use legacy preview.
    pub fn preview_mixed(&self) -> MixedImmunityPreview {
        match self.prepare_preview(PreviewMode::Mixed) {
            PreparedPreview::Healthy(report) => MixedImmunityPreview::Healthy(report),
            PreparedPreview::Refused(refusal) => MixedImmunityPreview::Refused(refusal),
            PreparedPreview::Repair(DraftMethod::Mixed, data) => {
                MixedImmunityPreview::Repair(Box::new(MixedImmunityProposal { data: *data }))
            }
            PreparedPreview::Repair(DraftMethod::Legacy(_), data) => {
                MixedImmunityPreview::Refused(Box::new(ImmunityRefusal {
                    reason: RefusalReason::Revalidation,
                    before: data.before,
                }))
            }
        }
    }
    fn prepare_preview(&self, mode: PreviewMode) -> PreparedPreview {
        let before = self.diagnose();
        let refusal = |reason| {
            PreparedPreview::Refused(Box::new(ImmunityRefusal {
                reason,
                before: before.clone(),
            }))
        };
        if before.is_healthy() {
            return PreparedPreview::Healthy(Box::new(before));
        }
        if before
            .issues
            .iter()
            .any(|x| x.actionability == Actionability::Refuse)
        {
            return refusal(RefusalReason::DisqualifyingDefect);
        }
        if !before
            .issues
            .iter()
            .any(|x| x.actionability == Actionability::RepairCandidate)
            || !self.faces.iter().all(rectangular)
        {
            return refusal(RefusalReason::NoAdmittedRepair);
        }
        let curvature_targets = before
            .issues
            .iter()
            .filter_map(|i| {
                if i.actionability == Actionability::RepairCandidate {
                    if let DefectKind::CurvatureExceeded { face_id, .. } = i.kind {
                        return Some(face_id);
                    }
                }
                None
            })
            .collect::<BTreeSet<_>>();
        let mixed_defects = !curvature_targets.is_empty()
            && (before.original_or_candidate_sewing_error.is_some()
                || before.issues.iter().any(|i| {
                    i.actionability == Actionability::RepairCandidate
                        && !matches!(i.kind, DefectKind::CurvatureExceeded { .. })
                }));
        let method = match mode {
            PreviewMode::Legacy if mixed_defects => {
                return refusal(RefusalReason::NoAdmittedRepair);
            }
            PreviewMode::Mixed if mixed_defects => DraftMethod::Mixed,
            PreviewMode::Mixed => return refusal(RefusalReason::NoAdmittedRepair),
            PreviewMode::Legacy if !curvature_targets.is_empty() => {
                DraftMethod::Legacy(RepairMethod::PlanarCurvatureRelaxation)
            }
            PreviewMode::Legacy
                if before
                    .seams
                    .iter()
                    .any(|x| x.basis == SeamBasis::NeedsExactReconciliation) =>
            {
                DraftMethod::Legacy(RepairMethod::ExactRationalReconcile)
            }
            PreviewMode::Legacy => DraftMethod::Legacy(RepairMethod::Compatible),
        };
        let policy = &self.policy;
        let repair = match method {
            DraftMethod::Legacy(RepairMethod::Compatible) => match repair_rectangular_native_shell(
                &self.faces,
                &policy.protected_face_ids,
                policy.repair_budget_mm,
                policy.sewing_tolerance_mm,
            ) {
                Ok(r) if r.matches_sources(&self.faces) => RepairDraft::from_core(r, 0),
                Ok(_) => return refusal(RefusalReason::SourceLineage),
                Err(e) => return refusal(RefusalReason::BoundedRepair(e)),
            },
            DraftMethod::Legacy(RepairMethod::ExactRationalReconcile) => {
                match reconcile_and_repair_rational_rectangular_native_shell(
                    &self.faces,
                    &policy.protected_face_ids,
                    policy.repair_budget_mm,
                    policy.sewing_tolerance_mm,
                ) {
                    Ok(r) if r.matches_sources(&self.faces) => {
                        RepairDraft::from_core(r.repair, r.exact_insertions)
                    }
                    Ok(_) => return refusal(RefusalReason::SourceLineage),
                    Err(e) => return refusal(RefusalReason::BoundedRepair(e)),
                }
            }
            DraftMethod::Legacy(RepairMethod::PlanarCurvatureRelaxation) => {
                match planar_draft(&self.faces, policy, &curvature_targets) {
                    Ok(r) => r,
                    Err(e) => return refusal(e),
                }
            }
            DraftMethod::Mixed => {
                match mixed_compatible_planar_draft(
                    &self.faces,
                    policy,
                    &before,
                    &curvature_targets,
                ) {
                    Ok(r) => r,
                    Err(e) => return refusal(e),
                }
            }
        };
        // Independent re-sew and fresh full diagnostic pass from candidate
        // supports, not trusting a construction report or a cached score.
        let candidate = repair.shell.faces();
        let verified = match sew_closed_native_multicell_rectangular_shell(
            candidate,
            policy.sewing_tolerance_mm,
        ) {
            Ok(s) => s,
            Err(_) => return refusal(RefusalReason::Revalidation),
        };
        if verified != repair.shell {
            return refusal(RefusalReason::Revalidation);
        }
        let after = diagnose(candidate, policy);
        if !after.is_healthy()
            || candidate.len() != self.faces.len()
            || repair.max_support_displacement_upper_mm > policy.repair_budget_mm
        {
            return refusal(RefusalReason::Revalidation);
        }
        let mut measurements = RepairMeasurements {
            whole_support_displacement_upper_mm: repair.max_support_displacement_upper_mm,
            max_sampled_support_displacement_mm: 0.,
            max_protected_face_sample_move_mm: 0.,
            max_protected_hardpoint_move_mm: 0.,
            max_paired_lift_bound_mm: 0.,
            independent_source_stations: 0,
            changed_poles: repair.changed_poles,
            exact_insertions: repair.exact_insertions,
            min_projected_normal_lower_bound: repair.min_projected_normal_lower_bound,
            curvature_repairs: Vec::new(),
        };
        for f in candidate {
            let Some(src) = self.faces.iter().find(|x| x.id == f.id) else {
                return refusal(RefusalReason::SourceLineage);
            };
            if src.region.loops() != f.region.loops()
                || src.arcs != f.arcs
                || src.reversed != f.reversed
            {
                return refusal(RefusalReason::SourceLineage);
            }
            let Some(&(_, bound)) = repair.face_bounds_mm.iter().find(|x| x.0 == f.id) else {
                return refusal(RefusalReason::Revalidation);
            };
            let protected = policy.protected_face_ids.contains(&f.id);
            if protected
                && ((method != DraftMethod::Legacy(RepairMethod::ExactRationalReconcile)
                    && src != f)
                    || bound != 0.)
            {
                return refusal(RefusalReason::ProtectedFaceMoved { face_id: f.id });
            }
            let [u0, u1] = src.region.surface().axes().0.domain();
            let [v0, v1] = src.region.surface().axes().1.domain();
            for i in 0..=20 {
                for j in 0..=20 {
                    let uv = [
                        u0 + (u1 - u0) * i as f64 / 20.,
                        v0 + (v1 - v0) * j as f64 / 20.,
                    ];
                    let (Some(p), Some(q)) = (position(src, uv), position(f, uv)) else {
                        return refusal(RefusalReason::Revalidation);
                    };
                    let d = distance(p, q);
                    if !d.is_finite() || d > bound + 1e-12 {
                        return refusal(RefusalReason::Revalidation);
                    }
                    measurements.independent_source_stations += 1;
                    measurements.max_sampled_support_displacement_mm =
                        measurements.max_sampled_support_displacement_mm.max(d);
                    if protected {
                        measurements.max_protected_face_sample_move_mm =
                            measurements.max_protected_face_sample_move_mm.max(d);
                        if d > 1e-12 {
                            return refusal(RefusalReason::ProtectedFaceMoved { face_id: f.id });
                        }
                    }
                }
            }
        }
        // Independently verify the exact plane identity after actual native
        // sewing, then record before/after sampled curvature for every
        // diagnosed target. No zero-curvature claim for unmodified supports.
        for &(id, axis, plane, bound) in &repair.planar_faces {
            let Some(src) = self.faces.iter().find(|f| f.id == id) else {
                return refusal(RefusalReason::SourceLineage);
            };
            let Some(out) = candidate.iter().find(|f| f.id == id) else {
                return refusal(RefusalReason::SourceLineage);
            };
            if !curvature::verify_projection(src, out, axis, plane, bound) {
                return refusal(RefusalReason::Revalidation);
            }
            let Some(pre) = before.faces.iter().find(|f| f.face_id == id) else {
                return refusal(RefusalReason::Revalidation);
            };
            let Some(post) = after.faces.iter().find(|f| f.face_id == id) else {
                return refusal(RefusalReason::Revalidation);
            };
            if post.max_abs_principal_curvature_per_mm >= pre.max_abs_principal_curvature_per_mm {
                return refusal(RefusalReason::Revalidation);
            }
            measurements
                .curvature_repairs
                .push(CurvatureRepairCertificate {
                    face_id: id,
                    plane_axis: axis,
                    plane_coordinate_mm: plane,
                    displacement_upper_mm: bound,
                    before_peak_curvature_per_mm: pre.max_abs_principal_curvature_per_mm,
                    after_peak_curvature_per_mm: post.max_abs_principal_curvature_per_mm,
                    certified_planar_curvature_per_mm: 0.,
                });
        }
        for (h, &target) in policy
            .protected_hardpoints
            .iter()
            .zip(&self.protected_targets)
        {
            let Some(f) = candidate.iter().find(|f| f.id == h.face_id) else {
                return refusal(RefusalReason::SourceLineage);
            };
            let Some(q) = position(f, h.uv) else {
                return refusal(RefusalReason::Revalidation);
            };
            let d = distance(q, target);
            if !d.is_finite() || d > h.max_move_mm {
                return refusal(RefusalReason::HardpointMoved {
                    face_id: h.face_id,
                    uv: h.uv,
                    movement_mm: d,
                    allowance_mm: h.max_move_mm,
                });
            }
            measurements.max_protected_hardpoint_move_mm =
                measurements.max_protected_hardpoint_move_mm.max(d);
        }
        measurements.max_paired_lift_bound_mm = verified
            .edges()
            .iter()
            .map(|e| e.evidence.lift_gap_bound_mm)
            .fold(0., f64::max);
        if measurements.max_paired_lift_bound_mm > policy.sewing_tolerance_mm {
            return refusal(RefusalReason::Revalidation);
        }
        PreparedPreview::Repair(
            method,
            Box::new(PreparedProposal {
                document_id: self.id,
                base_revision: self.revision,
                source: self.faces.clone(),
                before,
                after,
                shell: verified,
                measurements,
            }),
        )
    }
    /// The proposal is immutable, document/revision-bound, and deterministically
    /// replayed against the exact current source and original hardpoint targets
    /// before publishing geometry. Failed, foreign and stale commits do nothing.
    pub fn commit(&mut self, proposal: &ImmunityProposal) -> Result<ImmunityReport, ImmunityError> {
        if proposal.document_id != self.id {
            return Err(ImmunityError::ForeignProposal);
        }
        if proposal.base_revision != self.revision || proposal.source != self.faces {
            return Err(ImmunityError::StaleProposal);
        }
        let revision = self
            .revision
            .checked_add(1)
            .ok_or(ImmunityError::RevisionExhausted)?;
        let ImmunityPreview::Repair(replay) = self.preview() else {
            return Err(ImmunityError::RevalidationFailed);
        };
        if *replay != *proposal {
            return Err(ImmunityError::RevalidationFailed);
        }
        self.faces = replay.shell.faces().to_vec();
        self.revision = revision;
        Ok(replay.after)
    }
    /// Commit only the typed opt-in proposal, with the same exact source,
    /// document identity, revision and deterministic replay requirements.
    /// No intermediate geometry is published.
    pub fn commit_mixed(
        &mut self,
        proposal: &MixedImmunityProposal,
    ) -> Result<ImmunityReport, ImmunityError> {
        if proposal.data.document_id != self.id {
            return Err(ImmunityError::ForeignProposal);
        }
        if proposal.data.base_revision != self.revision || proposal.data.source != self.faces {
            return Err(ImmunityError::StaleProposal);
        }
        let revision = self
            .revision
            .checked_add(1)
            .ok_or(ImmunityError::RevisionExhausted)?;
        let MixedImmunityPreview::Repair(replay) = self.preview_mixed() else {
            return Err(ImmunityError::RevalidationFailed);
        };
        if *replay != *proposal {
            return Err(ImmunityError::RevalidationFailed);
        }
        self.faces = replay.data.shell.faces().to_vec();
        self.revision = revision;
        Ok(replay.data.after)
    }
}
