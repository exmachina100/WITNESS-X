//! Native cylindrical split, paired side imprint and source-identified
//! topological repair. All original geometry is retained and checked;
//! none is a generic mesh or arbitrary sewing repair.
use super::*;

#[derive(Clone, Debug, PartialEq)]
pub enum CylinderTopologyError {
    InvalidSelection,
    InexactCut,
    UnsupportedIntersection,
    AmbiguousSource,
    SourceGeometryMismatch,
    Native(CylinderBooleanError),
    Intersection(CylinderIntersectionError),
}
type TR<T> = Result<T, CylinderTopologyError>;
#[derive(Clone, Debug, PartialEq)]
pub struct NativeCylinderSplitBody {
    shell: NativeTrimShell,
    height_fraction: [f64; 2],
    volume: [f64; 2],
}
impl NativeCylinderSplitBody {
    pub fn shell(&self) -> &NativeTrimShell {
        &self.shell
    }
    pub fn original_height_fraction(&self) -> [f64; 2] {
        self.height_fraction
    }
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume
    }
    pub fn enclosure_verified(&self) -> bool {
        true
    }
    pub fn original_face_id(&self, id: u64) -> Option<u64> {
        if id == 7 {
            None
        } else if self.shell.faces().iter().any(|f| f.id == id) {
            Some(id)
        } else {
            None
        }
    }
    pub fn is_new_section_edge(&self, id: u64) -> bool {
        (50..54).contains(&id)
    }
}
#[derive(Clone, Debug, PartialEq)]
pub struct NativeCylinderSplit {
    pub section_z_mm: f64,
    pub native_cut_parameter: f64,
    pub lower: NativeCylinderSplitBody,
    pub upper: NativeCylinderSplitBody,
}
fn band_region(s: Surface, u: [f64; 2], v: [f64; 2]) -> R<FreeTrimRegion> {
    let p = [[u[0], v[0]], [u[1], v[0]], [u[1], v[1]], [u[0], v[1]]];
    let ring = (0..4)
        .map(|i| line(p[i], p[(i + 1) % 4]))
        .collect::<R<Vec<_>>>()?;
    FreeTrimRegion::new(s, ring, vec![]).map_err(CylinderBooleanError::Geometry)
}
fn split_body(
    source: &EmbeddedNativeCylinder,
    z: f64,
    q: f64,
    upper: bool,
    tol: f64,
) -> TR<NativeCylinderSplitBody> {
    use CylinderTopologyError::*;
    let band = if upper { [q, 1.] } else { [0., q] };
    let mut faces = vec![];
    let (edge, vertex) = if upper { (10, 100) } else { (20, 200) };
    for id in 1..=4 {
        let orig = original_face(source, id).map_err(Native)?;
        let mut f = orig.clone();
        f.region = band_region(orig.region.surface().clone(), [0., 1.], band).map_err(Native)?;
        // Shared cut IDs are new, not falsely original perimeter IDs.
        for a in &mut f.arcs {
            if (edge..edge + 4).contains(&a.edge_id) {
                a.edge_id = 50 + (a.edge_id - edge);
            }
            for v in &mut a.vertices {
                if (vertex..vertex + 4).contains(v) {
                    *v = 500 + (*v - vertex);
                }
            }
        }
        faces.push(f);
    }
    faces.push(
        original_face(source, if upper { 6 } else { 5 })
            .map_err(Native)?
            .clone(),
    );
    let cap = original_face(source, 5).map_err(Native)?;
    let ring = cap.region.loops()[0].clone();
    let region = FreeTrimRegion::new(plane(source.spec, z).map_err(Native)?, ring, vec![])
        .map_err(|e| Native(CylinderBooleanError::Geometry(e)))?;
    faces.push(NativeSewFace {
        id: 7,
        region,
        reversed: upper,
        arcs: (0..4)
            .map(|i| arc(50 + i, 500 + i, 500 + (i + 1) % 4))
            .collect(),
    });
    let shell = sew_closed_native_trim_shell(&faces, tol)
        .map_err(|e| Native(CylinderBooleanError::Sewing(e)))?;
    if (
        shell.faces().len(),
        shell.edges().len(),
        shell.vertex_count(),
        shell.euler_characteristic(),
        shell.genus(),
    ) != (6, 12, 8, 2, 0)
    {
        return Err(Native(CylinderBooleanError::Topology));
    }
    let height = if upper {
        P::exact(source.spec.z_mm[1]).sub(P::exact(z))
    } else {
        P::exact(z).sub(P::exact(source.spec.z_mm[0]))
    };
    let r = P::exact(source.spec.radius_mm);
    let volume = pi().mul(r.mul(r)).mul(height).finish().map_err(Native)?;
    Ok(NativeCylinderSplitBody {
        shell,
        height_fraction: band,
        volume,
    })
}
/// Actual single native cylinder horizontal cut into two independent
/// closed solids. Original cylindrical supports are retained with
/// complementary exact native height trim bands; new section caps
/// share original rational circle shape and explicit new section IDs.
pub fn split_native_cylinder_at_z(
    source: &EmbeddedNativeCylinder,
    z: f64,
    tolerance_mm: f64,
) -> TR<NativeCylinderSplit> {
    use CylinderTopologyError::*;
    validate(source.spec, tolerance_mm).map_err(Native)?;
    let [a, b] = source.spec.z_mm;
    if !z.is_finite()
        || (z - a).next_down() <= 8. * tolerance_mm
        || (b - z).next_down() <= 8. * tolerance_mm
    {
        return Err(InvalidSelection);
    }
    let delta = add(z, -a).map_err(|_| InexactCut)?;
    let height = add(b, -a).map_err(|_| InexactCut)?;
    let q = delta / height;
    if !(0. < q && q < 1.) || q.mul_add(height, -delta) != 0. {
        return Err(InexactCut);
    }
    let lower = split_body(source, z, q, false, tolerance_mm)?;
    let upper = split_body(source, z, q, true, tolerance_mm)?;
    Ok(NativeCylinderSplit {
        section_z_mm: z,
        native_cut_parameter: q,
        lower,
        upper,
    })
}

#[derive(Clone, Debug, PartialEq)]
pub struct CylinderImprintedSide {
    pub original_face_id: u64,
    pub low_u: FreeTrimRegion,
    pub high_u: FreeTrimRegion,
    pub original_pcurve: UvCurve,
    pub low_arc: usize,
    pub high_arc: usize,
    pub high_use_reversed: bool,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NativeCylinderPairedImprint {
    pub branch_index: usize,
    pub shared_edge_id: u64,
    pub shared_vertex_ids: [u64; 2],
    pub original_branch: NativeCylinderIntersectionBranch,
    pub a: CylinderImprintedSide,
    pub b: CylinderImprintedSide,
}
fn imprint_side(
    s: &EmbeddedNativeCylinder,
    u: &CylinderNativeLineUse,
) -> TR<CylinderImprintedSide> {
    use CylinderTopologyError::*;
    let f = original_face(s, u.original_face_id).map_err(Native)?;
    let poles = u.pcurve.poles();
    if poles.len() != 2
        || poles[0][0] != poles[1][0]
        || poles[0][1] != 0.
        || poles[1][1] != 1.
        || !(0. < poles[0][0] && poles[0][0] < 1.)
    {
        return Err(UnsupportedIntersection);
    }
    let x = poles[0][0];
    let lo = band_region(f.region.surface().clone(), [0., x], [0., 1.]).map_err(Native)?;
    let hi = band_region(f.region.surface().clone(), [x, 1.], [0., 1.]).map_err(Native)?;
    if lo.loops()[0][1] != u.pcurve
        || hi.loops()[0][3]
            != u.pcurve
                .reversed_bezier()
                .map_err(|e| Native(CylinderBooleanError::Geometry(e)))?
    {
        return Err(SourceGeometryMismatch);
    }
    Ok(CylinderImprintedSide {
        original_face_id: u.original_face_id,
        low_u: lo,
        high_u: hi,
        original_pcurve: u.pcurve.clone(),
        low_arc: 1,
        high_arc: 3,
        high_use_reversed: true,
    })
}
/// Actual paired sheet imprint of one re-proved transverse vertical
/// branch on both original rational cylinder sides, full source height
/// only. Native low/high complementary rectangles retain original
/// support UV and the exact paired pcurve use. Four sheet-region uses
/// are explicit; this is not a closed solid Boolean.
pub fn imprint_native_cylinder_side_pair(
    a: &EmbeddedNativeCylinder,
    b: &EmbeddedNativeCylinder,
    branch_index: usize,
    tolerance_mm: f64,
) -> TR<NativeCylinderPairedImprint> {
    use CylinderTopologyError::*;
    let proof =
        intersect_parallel_native_cylinder_sides(a, b, tolerance_mm).map_err(Intersection)?;
    if proof.kind != CylinderIntersectionKind::TwoTransverseBranches
        || proof.common_height_mm != Some(a.spec.z_mm)
        || proof.common_height_mm != Some(b.spec.z_mm)
    {
        return Err(UnsupportedIntersection);
    }
    let branch = proof.branches.get(branch_index).ok_or(InvalidSelection)?;
    let ([au], [bu]) = (branch.a_uses.as_slice(), branch.b_uses.as_slice()) else {
        return Err(AmbiguousSource);
    };
    let x = imprint_side(a, au)?;
    let y = imprint_side(b, bu)?;
    Ok(NativeCylinderPairedImprint {
        branch_index,
        shared_edge_id: 5000 + branch_index as u64,
        shared_vertex_ids: [
            6000 + 2 * branch_index as u64,
            6001 + 2 * branch_index as u64,
        ],
        original_branch: branch.clone(),
        a: x,
        b: y,
    })
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CylinderArcIdentityRepair {
    pub original_face_id: u64,
    pub supplied_face_id: u64,
    pub arc_index: usize,
    pub supplied: NativeSewArc,
    pub corrected: NativeSewArc,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NativeCylinderTopologyRepair {
    pub result: EmbeddedNativeCylinder,
    pub changed_face_ids: Vec<(u64, u64)>,
    pub changed_arc_ids: Vec<CylinderArcIdentityRepair>,
}
/// Source-identified topological repair. An actual certified original
/// cylinder is required. Match every supplied native trimmed face by
/// exact original support+region and orientation, never by approximate
/// shape or coordinate snapping. Reconnect incorrect arc/vertex/face
/// IDs to the unique original certified source identity, report every
/// change, and run the native paired seam/manifold gate. Any altered
/// geometry or ambiguous identity refuses.
pub fn repair_native_cylinder_identity(
    source: &EmbeddedNativeCylinder,
    supplied: &[NativeSewFace],
    tolerance_mm: f64,
) -> TR<NativeCylinderTopologyRepair> {
    use CylinderTopologyError::*;
    validate(source.spec, tolerance_mm).map_err(Native)?;
    if supplied.len() != source.shell.faces().len() {
        return Err(InvalidSelection);
    }
    let mut seen = std::collections::BTreeSet::new();
    let mut fixed = vec![];
    let mut changed_face_ids = vec![];
    let mut changed_arc_ids = vec![];
    for f in supplied {
        let matches = source
            .shell
            .faces()
            .iter()
            .filter(|p| p.region == f.region && p.reversed == f.reversed)
            .collect::<Vec<_>>();
        let [orig] = matches.as_slice() else {
            return Err(SourceGeometryMismatch);
        };
        if !seen.insert(orig.id) {
            return Err(AmbiguousSource);
        }
        if f.arcs.len() != orig.arcs.len() {
            return Err(SourceGeometryMismatch);
        }
        if f.id != orig.id {
            changed_face_ids.push((f.id, orig.id));
        }
        for (i, (a, b)) in f.arcs.iter().zip(&orig.arcs).enumerate() {
            if a != b {
                changed_arc_ids.push(CylinderArcIdentityRepair {
                    original_face_id: orig.id,
                    supplied_face_id: f.id,
                    arc_index: i,
                    supplied: *a,
                    corrected: *b,
                });
            }
        }
        fixed.push((*orig).clone());
    }
    let shell = sew_closed_native_trim_shell(&fixed, tolerance_mm)
        .map_err(|e| Native(CylinderBooleanError::Sewing(e)))?;
    if shell.faces() != source.shell.faces() {
        return Err(SourceGeometryMismatch);
    }
    Ok(NativeCylinderTopologyRepair {
        result: EmbeddedNativeCylinder {
            spec: source.spec,
            shell,
            volume: source.volume,
        },
        changed_face_ids,
        changed_arc_ids,
    })
}
