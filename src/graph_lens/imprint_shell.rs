//! Actual native closed shell assembly of selected corresponding interior
//! disk regions from an exact persistent closed imprint. The four-use
//! imprint graph is never treated as a solid. Only one admitted connected
//! graph-enclosed component is sewn per operation.
use super::{
    intersect_multicell_graph_ellipse, partition_two_circle_graphs, ClosedImprintDocument,
    ClosedImprintGraph, ClosedImprintRecipe, ClosedImprintRef, ImprintEdgeRole, ImprintRegionRole,
    MultiCellEllipseError, Positive, TwoCircleGraphError,
};
use crate::{
    intersection::{partition_surface_pair_by_pcurves, PairedPartitionError, PairedPcurveLoop},
    sewing::{
        sew_closed_native_trim_shell, NativeSewArc, NativeSewError, NativeSewFace, NativeTrimShell,
    },
    trim::FreeTrimRegion,
};
use std::collections::BTreeSet;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ImprintShellFaceSource {
    pub shell_face_id: u64,
    pub original_face_id: u64,
    pub source_side: usize,
}
#[derive(Clone, Debug, PartialEq)]
pub struct EmbeddedImprintShell {
    shell: NativeTrimShell,
    sources: [ImprintShellFaceSource; 2],
    revision: ClosedImprintRef,
    loop_index: usize,
    volume: [f64; 2],
    footprint: super::ImprintFootprint,
}
impl EmbeddedImprintShell {
    pub fn shell(&self) -> &NativeTrimShell {
        &self.shell
    }
    pub fn sources(&self) -> &[ImprintShellFaceSource; 2] {
        &self.sources
    }
    pub fn revision(&self) -> ClosedImprintRef {
        self.revision
    }
    pub fn loop_index(&self) -> usize {
        self.loop_index
    }
    /// Exact admitted affine-XY graph/conic separation proof AND native
    /// orientable manifold sewing, not a generic sewn-shell solid claim.
    pub fn enclosure_verified(&self) -> bool {
        true
    }
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume
    }
    pub fn footprint(&self) -> super::ImprintFootprint {
        self.footprint
    }
}
#[derive(Clone, Debug, PartialEq)]
pub enum ImprintShellError {
    StaleSelection,
    ReplayMismatch,
    DuplicateRegion,
    UnknownRegion(u64),
    OpenBoundary,
    NonSingleComponent,
    InvalidTopology,
    Unsupported,
    NumericRange,
    Multicell(MultiCellEllipseError),
    Circles(TwoCircleGraphError),
    Partition(PairedPartitionError),
    Sewing(NativeSewError),
}
type R<T> = Result<T, ImprintShellError>;

struct Proof {
    regions: [FreeTrimRegion; 2],
    paired: PairedPcurveLoop,
    lower_side: usize,
    volume: [f64; 2],
    tolerance_mm: f64,
    footprint: super::ImprintFootprint,
}
fn pi() -> Positive {
    Positive {
        lo: std::f64::consts::PI.next_down(),
        hi: std::f64::consts::PI.next_up(),
    }
}
fn interval(p: Positive) -> R<[f64; 2]> {
    if !p.lo.is_finite() || !p.hi.is_finite() || p.lo <= 0. || p.lo > p.hi {
        return Err(ImprintShellError::NumericRange);
    }
    Ok([p.lo, p.hi])
}
fn circle_volume(spec: super::GraphTwoCircleSpec, index: usize) -> R<[f64; 2]> {
    // Integral over selected disk: the odd cross term of the other
    // circle's squared-distance factor vanishes by central symmetry.
    // |k| π [r^6/6 + (D²-R_other²)r^4/2].
    let c = spec.circles[index];
    let other = spec.circles[1 - index];
    let distance_squared = (0..2).fold(Positive::exact(0.), |acc, i| {
        let d = Positive::difference(c.center[i], other.center[i]);
        acc.add(d.mul(d))
    });
    let r = Positive::exact(other.radius_mm);
    let other_squared = r.mul(r);
    let factor = Positive::rounded(
        distance_squared.lo - other_squared.hi,
        distance_squared.hi - other_squared.lo,
    );
    if factor.lo <= 0. {
        return Err(ImprintShellError::NumericRange);
    }
    let radius = Positive::exact(c.radius_mm);
    let r2 = radius.mul(radius);
    let r4 = r2.mul(r2);
    let r6 = r4.mul(r2);
    interval(
        Positive::exact(spec.height_factor_per_mm3.abs())
            .mul(pi())
            .mul(r6.div_exact(6.).add(factor.mul(r4).div_exact(2.))),
    )
}
fn proof(document: &ClosedImprintDocument, index: usize) -> R<Proof> {
    use ImprintShellError::*;
    let [a, b] = document.original_surfaces();
    match document.current().recipe {
        ClosedImprintRecipe::Clear => Err(OpenBoundary),
        ClosedImprintRecipe::MulticellEllipse { spec, tolerance_mm } => {
            if index != 0 {
                return Err(InvalidTopology);
            }
            let exact =
                intersect_multicell_graph_ellipse(a, b, spec, tolerance_mm).map_err(Multicell)?;
            let partition = partition_surface_pair_by_pcurves(a, b, &exact.paired, tolerance_mm)
                .map_err(Partition)?;
            // Exact original coefficient identity: A-B =
            // scale * (ellipse equation). Inside sign is opposite scale.
            let volume = interval(
                Positive::exact(spec.height_scale_mm.abs())
                    .mul(pi())
                    .mul(Positive::exact(spec.radii[0]))
                    .mul(Positive::exact(spec.radii[1]))
                    .div_exact(2.),
            )?;
            Ok(Proof {
                regions: [partition.a.inside, partition.b.inside],
                paired: exact.paired,
                lower_side: usize::from(spec.height_scale_mm < 0.),
                volume,
                tolerance_mm,
                footprint: super::ImprintFootprint {
                    center: spec.center,
                    radii: spec.radii,
                },
            })
        }
        ClosedImprintRecipe::TwoCircles { spec, tolerance_mm } => {
            if index >= 2 {
                return Err(InvalidTopology);
            }
            let exact = partition_two_circle_graphs(a, b, spec, tolerance_mm).map_err(Circles)?;
            let volume = circle_volume(spec, index)?;
            // In either disjoint disk, its factor is negative and the
            // other circle factor strictly positive everywhere.
            Ok(Proof {
                regions: [exact.a.disks[index].clone(), exact.b.disks[index].clone()],
                paired: exact.paired_loops[index].clone(),
                lower_side: usize::from(spec.height_factor_per_mm3 < 0.),
                volume,
                tolerance_mm,
                footprint: super::ImprintFootprint {
                    center: spec.circles[index].center,
                    radii: [spec.circles[index].radius_mm; 2],
                },
            })
        }
    }
}

/// Sew one single connected positive graph-enclosed component selected by
/// two actual current imprint inside-region IDs. The externally supplied
/// persistent correspondence must match the published revision exactly.
/// Reprove the original exact branch and selected region geometry, then
/// sew opposite oriented paired arcs using their original stable IDs.
/// Exterior regions, incomplete pairs, multiple components, stale
/// selections and altered native correspondences are refused.
pub fn sew_closed_imprint_component(
    document: &ClosedImprintDocument,
    selection: ClosedImprintRef,
    correspondence: &ClosedImprintGraph,
    selected_regions: &[u64],
) -> R<EmbeddedImprintShell> {
    use ImprintShellError::*;
    if selection != document.selected() {
        return Err(StaleSelection);
    }
    let g = document.current();
    if g != correspondence {
        return Err(ReplayMismatch);
    }
    let distinct = selected_regions.iter().copied().collect::<BTreeSet<_>>();
    if distinct.len() != selected_regions.len() {
        return Err(DuplicateRegion);
    }
    let regions = selected_regions
        .iter()
        .map(|id| g.regions.get(id).ok_or(UnknownRegion(*id)))
        .collect::<R<Vec<_>>>()?;
    if regions.len() < 2 {
        return Err(OpenBoundary);
    }
    if regions.len() > 2 {
        return Err(NonSingleComponent);
    }
    let [a, b] = [regions[0], regions[1]];
    if a.source_side == b.source_side {
        return Err(OpenBoundary);
    }
    let (ImprintRegionRole::Inside(i), ImprintRegionRole::Inside(j)) = (a.role, b.role) else {
        return Err(OpenBoundary);
    };
    if i != j {
        return Err(NonSingleComponent);
    }
    let regions = if a.source_side == 0 { [a, b] } else { [b, a] };
    if regions[0].source_side != 0 || regions[1].source_side != 1 {
        return Err(InvalidTopology);
    }
    let proof = proof(document, i)?;
    let n = proof.paired.segments.len();
    if n < 3
        || regions
            .iter()
            .any(|r| r.geometry.loops().len() != 1 || r.geometry.loops()[0].len() != n)
    {
        return Err(InvalidTopology);
    }
    if regions.iter().enumerate().any(|(side, r)| {
        r.geometry != proof.regions[side] || r.original_face_id != g.original_face_ids[side]
    }) {
        return Err(ReplayMismatch);
    }
    let mut arcs = Vec::with_capacity(n);
    for (segment, p) in proof.paired.segments.iter().enumerate() {
        let matches = g
            .edges
            .values()
            .filter(|e| {
                e.role
                    == ImprintEdgeRole::PairedLoop {
                        loop_index: i,
                        segment,
                    }
            })
            .collect::<Vec<_>>();
        let [e] = matches.as_slice() else {
            return Err(InvalidTopology);
        };
        if e.pcurves != [Some(p.a.clone()), Some(p.b.clone())] {
            return Err(ReplayMismatch);
        }
        let selected_uses = e
            .uses
            .iter()
            .filter(|u| distinct.contains(&u.region_id))
            .collect::<Vec<_>>();
        if selected_uses.len() != 2
            || selected_uses
                .iter()
                .any(|u| u.ring != 0 || u.arc != segment || u.hole_sense)
            || !regions
                .iter()
                .all(|r| selected_uses.iter().any(|u| u.region_id == r.id))
        {
            return Err(InvalidTopology);
        }
        arcs.push(NativeSewArc {
            edge_id: e.id,
            vertices: e.vertices,
        });
    }
    // Both admitted graph profiles prove positive affine native XY
    // projection and exact CCW world pcurves. Reversing lower traversal
    // points its normal outward (-Z); upper traversal is +Z.
    let faces: [NativeSewFace; 2] = std::array::from_fn(|side| NativeSewFace {
        id: regions[side].id,
        region: regions[side].geometry.clone(),
        reversed: side == proof.lower_side,
        arcs: arcs.clone(),
    });
    let shell = sew_closed_native_trim_shell(&faces, proof.tolerance_mm).map_err(Sewing)?;
    if (
        shell.faces().len(),
        shell.edges().len(),
        shell.vertex_count(),
        shell.euler_characteristic(),
        shell.genus(),
    ) != (2, n, n, 2, 0)
    {
        return Err(InvalidTopology);
    }
    let sources = std::array::from_fn(|side| ImprintShellFaceSource {
        shell_face_id: regions[side].id,
        original_face_id: regions[side].original_face_id,
        source_side: side,
    });
    Ok(EmbeddedImprintShell {
        shell,
        sources,
        revision: selection,
        loop_index: i,
        volume: proof.volume,
        footprint: proof.footprint,
    })
}
