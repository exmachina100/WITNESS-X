//! Actual coaxial unequal-radius, nonshared-height cylinder union and
//! intersection. The new shoulder/section comes from original source
//! plane/cylinder intersections. Original rational supports are retained.
use super::*;
use crate::sewing::{NativeHoledTrimShell, NativeSewEdge};

#[derive(Clone, Debug, PartialEq)]
pub enum SteppedCylinderShell {
    Union(NativeHoledTrimShell),
    Intersection(NativeTrimShell),
}
impl SteppedCylinderShell {
    pub fn faces(&self) -> &[NativeSewFace] {
        match self {
            Self::Union(s) => s.faces(),
            Self::Intersection(s) => s.faces(),
        }
    }
    pub fn edges(&self) -> &[NativeSewEdge] {
        match self {
            Self::Union(s) => s.edges(),
            Self::Intersection(s) => s.edges(),
        }
    }
    pub fn vertex_count(&self) -> usize {
        match self {
            Self::Union(s) => s.vertex_count(),
            Self::Intersection(s) => s.vertex_count(),
        }
    }
    pub fn euler_characteristic(&self) -> isize {
        match self {
            Self::Union(s) => s.euler_characteristic(),
            Self::Intersection(s) => s.euler_characteristic(),
        }
    }
    pub fn genus(&self) -> usize {
        match self {
            Self::Union(s) => s.genus(),
            Self::Intersection(s) => s.genus(),
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SteppedCylinderEdgeSource {
    pub original: CylinderSourceIdentity,
    /// Exact normalized original height coordinate for an original
    /// vertical source seam; absent for an unchanged circular edge.
    pub retained_height_fraction: Option<[f64; 2]>,
}
#[derive(Clone, Debug, PartialEq)]
pub struct EmbeddedSteppedCylinderBoolean {
    shell: SteppedCylinderShell,
    operation: CylinderBooleanOp,
    volume: [f64; 2],
    source_faces: BTreeMap<u64, CylinderSourceFace>,
    source_edges: BTreeMap<u64, SteppedCylinderEdgeSource>,
    source_vertices: BTreeMap<u64, CylinderSourceIdentity>,
    section_z_mm: f64,
    smaller_native_cut: f64,
}
impl EmbeddedSteppedCylinderBoolean {
    pub fn shell(&self) -> &SteppedCylinderShell {
        &self.shell
    }
    pub fn operation(&self) -> CylinderBooleanOp {
        self.operation
    }
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume
    }
    pub fn enclosure_verified(&self) -> bool {
        true
    }
    pub fn section_z_mm(&self) -> f64 {
        self.section_z_mm
    }
    pub fn smaller_native_cut(&self) -> f64 {
        self.smaller_native_cut
    }
    pub fn original_face(&self, id: u64) -> Option<CylinderSourceFace> {
        self.source_faces.get(&id).copied()
    }
    pub fn original_edge(&self, id: u64) -> Option<SteppedCylinderEdgeSource> {
        self.source_edges.get(&id).copied()
    }
    pub fn original_vertex(&self, id: u64) -> Option<CylinderSourceIdentity> {
        self.source_vertices.get(&id).copied()
    }
}
fn trimmed_side(s: &EmbeddedNativeCylinder, id: u64, band: [f64; 2]) -> R<NativeSewFace> {
    let orig = original_face(s, id)?;
    let p = [[0., band[0]], [1., band[0]], [1., band[1]], [0., band[1]]];
    let ring = (0..4)
        .map(|i| line(p[i], p[(i + 1) % 4]))
        .collect::<R<Vec<_>>>()?;
    let region = FreeTrimRegion::new(orig.region.surface().clone(), ring, vec![])
        .map_err(CylinderBooleanError::Geometry)?;
    let mut f = NativeSewFace {
        id: id + 1000,
        region,
        reversed: orig.reversed,
        arcs: orig.arcs.clone(),
    };
    for a in &mut f.arcs {
        a.edge_id += 1000;
        a.vertices = a.vertices.map(|v| v + 1000);
    }
    Ok(f)
}
fn shifted_face(s: &EmbeddedNativeCylinder, id: u64) -> R<NativeSewFace> {
    let mut f = original_face(s, id)?.clone();
    f.id += 1000;
    for a in &mut f.arcs {
        a.edge_id += 1000;
        a.vertices = a.vertices.map(|v| v + 1000);
    }
    Ok(f)
}
fn upper_shoulder(
    large: &EmbeddedNativeCylinder,
    small: &EmbeddedNativeCylinder,
) -> R<NativeSewFace> {
    let mut f = annular_cap(large, small, true)?;
    // Inner circle is the new original-small-side section, not the
    // smaller cylinder's original top edge.
    for a in &mut f.arcs[4..] {
        a.edge_id -= 10;
        a.vertices = a.vertices.map(|v| v - 100);
    }
    Ok(f)
}
fn section_disk(
    large: &EmbeddedNativeCylinder,
    small: &EmbeddedNativeCylinder,
) -> R<NativeSewFace> {
    let face = original_face(large, 6)?;
    let ring = original_face(small, 6)?.region.loops()[0].clone();
    let region = FreeTrimRegion::new(face.region.surface().clone(), ring, vec![])
        .map_err(CylinderBooleanError::Geometry)?;
    Ok(NativeSewFace {
        id: 6,
        region,
        reversed: false,
        arcs: (0..4)
            .map(|i| arc(1020 + i, 1200 + i, 1200 + (i + 1) % 4))
            .collect(),
    })
}
fn provenance(op: CylinderOperand, id: u64, trim: bool) -> CylinderSourceFace {
    CylinderSourceFace {
        operand: op,
        original_face_id: id,
        retrimmed: trim,
        reversed_from_source: false,
    }
}
fn edge_prov(op: CylinderOperand, id: u64, band: Option<[f64; 2]>) -> SteppedCylinderEdgeSource {
    SteppedCylinderEdgeSource {
        original: CylinderSourceIdentity {
            operand: op,
            original_id: id,
        },
        retained_height_fraction: band,
    }
}
/// Admit exactly one Z-overlap order: the larger-radius cylinder starts
/// lower, the smaller-radius cylinder starts strictly inside the larger
/// height and ends strictly above it. Both distinct source operands are
/// independently certified. Their axes must coincide exactly. The
/// native section parameter is required to be exactly representable.
/// The union adds a genuine annular shoulder; intersection clips the
/// smaller cylindrical support and uses a disk on the original larger
/// upper cap plane. No shared lower-support graph-slab assumption.
pub fn stepped_cylinder_boolean(
    a: &EmbeddedNativeCylinder,
    b: &EmbeddedNativeCylinder,
    operation: CylinderBooleanOp,
    tolerance_mm: f64,
) -> R<EmbeddedSteppedCylinderBoolean> {
    use CylinderBooleanError::*;
    if !matches!(
        operation,
        CylinderBooleanOp::Union | CylinderBooleanOp::Intersection
    ) {
        return Err(UnsupportedOperation);
    }
    validate(a.spec, tolerance_mm)?;
    validate(b.spec, tolerance_mm)?;
    if a.spec.center_mm != b.spec.center_mm {
        return Err(AxisMismatch);
    }
    let (large, small, large_op, small_op) = if a.spec.radius_mm > b.spec.radius_mm {
        (a, b, CylinderOperand::Target, CylinderOperand::Tool)
    } else {
        (b, a, CylinderOperand::Tool, CylinderOperand::Target)
    };
    if (large.spec.radius_mm - small.spec.radius_mm).next_down() <= 8. * tolerance_mm {
        return Err(NotStrictlyContained);
    }
    let [l0, l1] = large.spec.z_mm;
    let [s0, s1] = small.spec.z_mm;
    if (s0 - l0).next_down() <= 8. * tolerance_mm
        || (l1 - s0).next_down() <= 8. * tolerance_mm
        || (s1 - l1).next_down() <= 8. * tolerance_mm
    {
        return Err(HeightMismatch);
    }
    let delta = add(l1, -s0)?;
    let denom = add(s1, -s0)?;
    let q = delta / denom;
    if !(0. < q && q < 1.) || q.mul_add(denom, -delta) != 0. {
        return Err(InexactCoordinates);
    }
    let union = operation == CylinderBooleanOp::Union;
    let band = if union { [q, 1.] } else { [0., q] };
    let mut faces = vec![];
    let mut source_faces = BTreeMap::new();
    let mut source_edges = BTreeMap::new();
    let mut source_vertices = BTreeMap::new();
    for id in 1..=4 {
        let f = trimmed_side(small, id, band)?;
        source_faces.insert(f.id, provenance(small_op, id, true));
        faces.push(f);
    }
    for i in 0..4 {
        source_edges.insert(1030 + i, edge_prov(small_op, 30 + i, Some(band)));
        let cap = if union { 20 } else { 10 };
        let vertex = if union { 200 } else { 100 };
        source_edges.insert(1000 + cap + i, edge_prov(small_op, cap + i, None));
        source_vertices.insert(
            1000 + vertex + i,
            CylinderSourceIdentity {
                operand: small_op,
                original_id: vertex + i,
            },
        );
    }
    let shell = if union {
        for id in 1..=5 {
            faces.push(original_face(large, id)?.clone());
            source_faces.insert(id, provenance(large_op, id, false));
        }
        let f = shifted_face(small, 6)?;
        source_faces.insert(f.id, provenance(small_op, 6, false));
        faces.push(f);
        let f = upper_shoulder(large, small)?;
        source_faces.insert(f.id, provenance(large_op, 6, true));
        faces.push(f);
        for i in 0..4 {
            for edge in [10 + i, 20 + i, 30 + i] {
                source_edges.insert(edge, edge_prov(large_op, edge, None));
            }
            for v in [100 + i, 200 + i] {
                source_vertices.insert(
                    v,
                    CylinderSourceIdentity {
                        operand: large_op,
                        original_id: v,
                    },
                );
            }
        }
        let s = sew_closed_native_circular_annulus_shell(&faces, tolerance_mm).map_err(Sewing)?;
        if (
            s.faces().len(),
            s.edges().len(),
            s.vertex_count(),
            s.euler_characteristic(),
            s.genus(),
        ) != (11, 24, 16, 2, 0)
        {
            return Err(Topology);
        }
        SteppedCylinderShell::Union(s)
    } else {
        let f = shifted_face(small, 5)?;
        source_faces.insert(f.id, provenance(small_op, 5, false));
        faces.push(f);
        let f = section_disk(large, small)?;
        source_faces.insert(f.id, provenance(large_op, 6, true));
        faces.push(f);
        let s = sew_closed_native_trim_shell(&faces, tolerance_mm).map_err(Sewing)?;
        if (
            s.faces().len(),
            s.edges().len(),
            s.vertex_count(),
            s.euler_characteristic(),
            s.genus(),
        ) != (6, 12, 8, 2, 0)
        {
            return Err(Topology);
        }
        SteppedCylinderShell::Intersection(s)
    };
    let r = P::exact(small.spec.radius_mm);
    let big = P::exact(large.spec.radius_mm);
    let volume = if union {
        pi().mul(
            big.mul(big)
                .mul(h(large.spec))
                .add(r.mul(r).mul(P::exact(s1).sub(P::exact(l1)))),
        )
    } else {
        pi().mul(r.mul(r)).mul(P::exact(l1).sub(P::exact(s0)))
    }
    .finish()?;
    Ok(EmbeddedSteppedCylinderBoolean {
        shell,
        operation,
        volume,
        source_faces,
        source_edges,
        source_vertices,
        section_z_mm: l1,
        smaller_native_cut: q,
    })
}
