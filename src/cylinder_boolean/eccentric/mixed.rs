//! Native mixed offset through-hole and blind-cavity cut, using the
//! independently certified single-through and single-blind native
//! profiles with an exact joint lateral separation proof.
use super::*;
use crate::sewing::sew_closed_native_mixed_offset_holes_shell;

#[derive(Clone, Debug, PartialEq)]
pub struct EmbeddedMixedCylinderDifference {
    target: NativeCylinderSpec,
    through: NativeCylinderSpec,
    blind: NativeCylinderSpec,
    shell: NativeHoledTrimShell,
    volume: [f64; 2],
    cut: f64,
    faces: BTreeMap<u64, MultiCylinderFaceSource>,
    edges: BTreeMap<u64, BlindCylinderEdgeSource>,
    vertices: BTreeMap<u64, BlindCylinderVertexSource>,
}
impl EmbeddedMixedCylinderDifference {
    pub fn target_spec(&self) -> NativeCylinderSpec {
        self.target
    }
    pub fn through_spec(&self) -> NativeCylinderSpec {
        self.through
    }
    pub fn blind_spec(&self) -> NativeCylinderSpec {
        self.blind
    }
    pub fn shell(&self) -> &NativeHoledTrimShell {
        &self.shell
    }
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume
    }
    /// Both original circular cuts are strictly contained and
    /// laterally disjoint; the through cut spans exactly the native
    /// target and the blind cut has strict certified depth. The
    /// mixed native sewing additionally verifies closed incidence.
    pub fn enclosure_verified(&self) -> bool {
        true
    }
    pub fn native_blind_cut_parameter(&self) -> f64 {
        self.cut
    }
    /// 0 = target, 1 = through tool, 2 = blind tool.
    pub fn original_face(&self, id: u64) -> Option<MultiCylinderFaceSource> {
        self.faces.get(&id).copied()
    }
    pub fn edge_source(&self, id: u64) -> Option<BlindCylinderEdgeSource> {
        self.edges.get(&id).copied()
    }
    pub fn vertex_source(&self, id: u64) -> Option<BlindCylinderVertexSource> {
        self.vertices.get(&id).copied()
    }
}

/// Cut one exact full-height offset cylinder and one independently
/// offset blind cylinder from a genuine original native cylinder.
/// Unlike the existing two-through and two-blind profiles the result
/// has unequal cap ring counts (lower: 2, upper: 3) and genus one.
/// This preserves both original tool sides, the blind floor, all
/// target supports and exact native pcurve/identity references.
/// The old Boolean and sewing entry points remain unchanged.
pub fn offset_cylinder_mixed_difference(
    target: &EmbeddedNativeCylinder,
    through: &EmbeddedNativeCylinder,
    blind: &EmbeddedNativeCylinder,
    tolerance_mm: f64,
) -> MR<EmbeddedMixedCylinderDifference> {
    use MultiCylinderDifferenceError::*;
    // Validate the mutual lateral disjointness that neither of the
    // individual cut certificates alone can establish.
    validate(target.spec, tolerance_mm).map_err(Native)?;
    let tools = [through.clone(), blind.clone()];
    validate_xy_placement(target, &tools, tolerance_mm, false)?;
    let t =
        offset_cylinder_through_difference(target, std::slice::from_ref(through), tolerance_mm)?;
    let b = offset_cylinder_blind_difference(target, std::slice::from_ref(blind), tolerance_mm)?;
    let cut = b.native_cut_parameters()[0];

    let mut faces = Vec::new();
    let mut sources = BTreeMap::new();
    let mut edges = BTreeMap::new();
    let mut vertices = BTreeMap::new();
    let topology = || Native(CylinderBooleanError::Topology);
    // The through result already supplies the actual lower holed cap,
    // full original through sides and all unchanged outer side faces.
    // Replace only its upper cap by the exact two-hole top cap.
    for f in t.shell().faces() {
        if f.id != 6 {
            faces.push(f.clone());
        }
        let identity = t.original_face(f.id).ok_or_else(topology)?;
        sources.insert(f.id, identity);
    }
    faces.push(offset_cap(target, &tools, true).map_err(Native)?);
    for e in t.shell().edges() {
        edges.insert(
            e.id,
            BlindCylinderEdgeSource::Original {
                original: t.original_edge(e.id).ok_or_else(topology)?,
                retained_height_fraction: None,
            },
        );
        for v in e.uses[0].vertices {
            vertices.insert(
                v,
                BlindCylinderVertexSource::Original(t.original_vertex(v).ok_or_else(topology)?),
            );
        }
    }
    // Single-blind source identities use operand 1; remap that operand
    // to 2 without changing any of the original source supports/pcurves
    // or the already reversed cavity orientation.
    let remap = |s: MultiCylinderSourceIdentity| MultiCylinderSourceIdentity {
        operand_index: 2,
        original_id: s.original_id,
    };
    for f in b.shell().faces().iter().filter(|f| f.id > 1000) {
        let mut face = f.clone();
        face.id += 1000;
        for arc in &mut face.arcs {
            arc.edge_id += 1000;
            arc.vertices = arc.vertices.map(|v| v + 1000);
        }
        let mut identity = b.original_face(f.id).ok_or_else(topology)?;
        identity.original = remap(identity.original);
        sources.insert(face.id, identity);
        faces.push(face);
    }
    for e in b.shell().edges().iter().filter(|e| e.id > 1000) {
        let s = b.edge_source(e.id).ok_or_else(topology)?;
        let src = match s {
            BlindCylinderEdgeSource::Original {
                original,
                retained_height_fraction,
            } => BlindCylinderEdgeSource::Original {
                original: remap(original),
                retained_height_fraction,
            },
            BlindCylinderEdgeSource::Section {
                original_side,
                native_v,
            } => BlindCylinderEdgeSource::Section {
                original_side: remap(original_side),
                native_v,
            },
        };
        edges.insert(e.id + 1000, src);
        for v in e.uses[0].vertices {
            let src = match b.vertex_source(v).ok_or_else(topology)? {
                BlindCylinderVertexSource::Original(s) => {
                    BlindCylinderVertexSource::Original(remap(s))
                }
                BlindCylinderVertexSource::Section {
                    original_vertical_edge,
                    native_v,
                } => BlindCylinderVertexSource::Section {
                    original_vertical_edge: remap(original_vertical_edge),
                    native_v,
                },
            };
            vertices.insert(v + 1000, src);
        }
    }
    let shell = sew_closed_native_mixed_offset_holes_shell(&faces, tolerance_mm)
        .map_err(|e| Native(CylinderBooleanError::Sewing(e)))?;
    if (
        shell.faces().len(),
        shell.edges().len(),
        shell.vertex_count(),
        shell.euler_characteristic(),
        shell.genus(),
    ) != (15, 36, 24, 0, 1)
        || sources.len() != 15
        || edges.len() != 36
        || vertices.len() != 24
        || shell.faces().iter().any(|f| !sources.contains_key(&f.id))
        || shell.edges().iter().any(|e| {
            !edges.contains_key(&e.id)
                || e.uses[0].vertices.iter().any(|v| !vertices.contains_key(v))
        })
    {
        return Err(topology());
    }
    // Exact disjoint lateral containment and the individual cut-height
    // proofs imply the two removed volumes are additive. Keep algebraic
    // outward intervals, not meshed or sampled volume estimates.
    let r = P::exact(target.spec.radius_mm);
    let s = P::exact(through.spec.radius_mm);
    let q = P::exact(blind.spec.radius_mm);
    let height = h(target.spec);
    let blind_depth = P::exact(target.spec.z_mm[1]).sub(P::exact(blind.spec.z_mm[0]));
    let remaining = r
        .mul(r)
        .mul(height)
        .sub(s.mul(s).mul(height))
        .sub(q.mul(q).mul(blind_depth));
    let volume = pi().mul(remaining).finish().map_err(Native)?;
    Ok(EmbeddedMixedCylinderDifference {
        target: target.spec,
        through: through.spec,
        blind: blind.spec,
        shell,
        volume,
        cut,
        faces: sources,
        edges,
        vertices,
    })
}
