//! Actual three/four-tool mixed offset cylindrical native cuts.
//! Reuses the existing one/two-through and one/two-blind exact
//! certificates under a joint strict lateral separation proof.
use super::*;
use crate::sewing::sew_closed_native_multi_mixed_offset_holes_shell;

#[derive(Clone, Debug, PartialEq)]
pub struct EmbeddedMultiMixedCylinderDifference {
    target: NativeCylinderSpec,
    through: Vec<NativeCylinderSpec>,
    blind: Vec<NativeCylinderSpec>,
    shell: NativeHoledTrimShell,
    volume: [f64; 2],
    cuts: Vec<f64>,
    faces: BTreeMap<u64, MultiCylinderFaceSource>,
    edges: BTreeMap<u64, BlindCylinderEdgeSource>,
    vertices: BTreeMap<u64, BlindCylinderVertexSource>,
}
impl EmbeddedMultiMixedCylinderDifference {
    pub fn target_spec(&self) -> NativeCylinderSpec {
        self.target
    }
    pub fn through_specs(&self) -> &[NativeCylinderSpec] {
        &self.through
    }
    pub fn blind_specs(&self) -> &[NativeCylinderSpec] {
        &self.blind
    }
    pub fn shell(&self) -> &NativeHoledTrimShell {
        &self.shell
    }
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume
    }
    /// Exact separate through/blind certificates plus joint strict lateral
    /// containment and pairwise separation. Removed volumes are additive.
    pub fn enclosure_verified(&self) -> bool {
        true
    }
    pub fn native_blind_cut_parameters(&self) -> &[f64] {
        &self.cuts
    }
    /// Operand 0 = target; 1..=through.len() = original through order;
    /// subsequent positive operand indices = original blind order.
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

/// Actual native multi-mixed offset cylindrical cut of three or four
/// tools. Admit one or two strict full-height through tools and one
/// or two strict positive-depth blind tools, preserving original
/// individual radii, height parameters, source sides and floors.
/// The existing one-through/one-blind and equal-hole profiles remain
/// independent. The new upper cap has 4–5 rings and the lower cap
/// 2–3 rings. No proximity stitching, sampled Boolean, implicit
/// topology repair or relaxation of the established exact predicates.
pub fn offset_cylinder_multi_mixed_difference(
    target: &EmbeddedNativeCylinder,
    through: &[EmbeddedNativeCylinder],
    blind: &[EmbeddedNativeCylinder],
    tolerance_mm: f64,
) -> MR<EmbeddedMultiMixedCylinderDifference> {
    use MultiCylinderDifferenceError::*;
    let (nt, nb) = (through.len(), blind.len());
    if !(1..=2).contains(&nt) || !(1..=2).contains(&nb) || !(3..=4).contains(&(nt + nb)) {
        return Err(UnsupportedToolCount);
    }
    validate(target.spec, tolerance_mm).map_err(Native)?;
    let tools: Vec<_> = through.iter().chain(blind).cloned().collect();
    // The individual certifiers prove within-family geometry; this
    // joint proof additionally excludes every cross-family overlap.
    validate_xy_placement(target, &tools, tolerance_mm, false)?;
    let t = offset_cylinder_through_difference(target, through, tolerance_mm)?;
    let b = offset_cylinder_blind_difference(target, blind, tolerance_mm)?;
    let cuts = b.native_cut_parameters().to_vec();

    let mut faces = Vec::new();
    let mut sources = BTreeMap::new();
    let mut edges = BTreeMap::new();
    let mut vertices = BTreeMap::new();
    let topology = || Native(CylinderBooleanError::Topology);
    // Keep the certified original lower holed cap, through walls and
    // outer walls. Only replace the upper cap with the exact all-tool
    // pcurve rings on the original target plane.
    for f in t.shell().faces() {
        if f.id != 6 {
            faces.push(f.clone());
        }
        let identity = t.original_face(f.id).ok_or_else(topology)?;
        if identity.original.operand_index > nt {
            return Err(topology());
        }
        sources.insert(f.id, identity);
    }
    faces.push(offset_cap(target, &tools, true).map_err(Native)?);
    for e in t.shell().edges() {
        let original = t.original_edge(e.id).ok_or_else(topology)?;
        if original.operand_index > nt {
            return Err(topology());
        }
        edges.insert(
            e.id,
            BlindCylinderEdgeSource::Original {
                original,
                retained_height_fraction: None,
            },
        );
        for v in e.uses[0].vertices {
            let original = t.original_vertex(v).ok_or_else(topology)?;
            if original.operand_index > nt {
                return Err(topology());
            }
            vertices.insert(v, BlindCylinderVertexSource::Original(original));
        }
    }
    // Shift only positive blind operand indices and their native new
    // identities by the through group count; retain original IDs and
    // already-certified source UV/profile and orientation verbatim.
    let shift = 1000 * nt as u64;
    let remap = |s: MultiCylinderSourceIdentity| {
        if !(1..=nb).contains(&s.operand_index) {
            return Err(topology());
        }
        Ok(MultiCylinderSourceIdentity {
            operand_index: nt + s.operand_index,
            original_id: s.original_id,
        })
    };
    for f in b.shell().faces().iter().filter(|f| f.id > 1000) {
        let mut face = f.clone();
        face.id += shift;
        for arc in &mut face.arcs {
            arc.edge_id += shift;
            arc.vertices = arc.vertices.map(|v| v + shift);
        }
        let mut identity = b.original_face(f.id).ok_or_else(topology)?;
        identity.original = remap(identity.original)?;
        sources.insert(face.id, identity);
        faces.push(face);
    }
    for e in b.shell().edges().iter().filter(|e| e.id > 1000) {
        let src = match b.edge_source(e.id).ok_or_else(topology)? {
            BlindCylinderEdgeSource::Original {
                original,
                retained_height_fraction,
            } => BlindCylinderEdgeSource::Original {
                original: remap(original)?,
                retained_height_fraction,
            },
            BlindCylinderEdgeSource::Section {
                original_side,
                native_v,
            } => BlindCylinderEdgeSource::Section {
                original_side: remap(original_side)?,
                native_v,
            },
        };
        edges.insert(e.id + shift, src);
        for v in e.uses[0].vertices {
            let src = match b.vertex_source(v).ok_or_else(topology)? {
                BlindCylinderVertexSource::Original(s) => {
                    BlindCylinderVertexSource::Original(remap(s)?)
                }
                BlindCylinderVertexSource::Section {
                    original_vertical_edge,
                    native_v,
                } => BlindCylinderVertexSource::Section {
                    original_vertical_edge: remap(original_vertical_edge)?,
                    native_v,
                },
            };
            vertices.insert(v + shift, src);
        }
    }

    let shell = sew_closed_native_multi_mixed_offset_holes_shell(&faces, tolerance_mm)
        .map_err(|e| Native(CylinderBooleanError::Sewing(e)))?;
    let (nf, ne, nv) = (6 + 4 * nt + 5 * nb, 12 * (1 + nt + nb), 8 * (1 + nt + nb));
    if (
        shell.faces().len(),
        shell.edges().len(),
        shell.vertex_count(),
        shell.euler_characteristic(),
        shell.genus(),
    ) != (nf, ne, nv, 2 - 2 * nt as isize, nt)
        || sources.len() != nf
        || edges.len() != ne
        || vertices.len() != nv
        || shell.faces().iter().any(|f| !sources.contains_key(&f.id))
        || shell.edges().iter().any(|e| {
            !edges.contains_key(&e.id)
                || e.uses[0].vertices.iter().any(|v| !vertices.contains_key(v))
        })
    {
        return Err(topology());
    }
    // Exact positive target area-height integral minus disjoint
    // individual area-height integrals, rounded outward by existing
    // native interval arithmetic, not derived from a mesh.
    let r = P::exact(target.spec.radius_mm);
    let height = h(target.spec);
    let mut remaining = r.mul(r).mul(height);
    for tool in through {
        let q = P::exact(tool.spec.radius_mm);
        remaining = remaining.sub(q.mul(q).mul(height));
    }
    for tool in blind {
        let q = P::exact(tool.spec.radius_mm);
        let depth = P::exact(target.spec.z_mm[1]).sub(P::exact(tool.spec.z_mm[0]));
        remaining = remaining.sub(q.mul(q).mul(depth));
    }
    let volume = pi().mul(remaining).finish().map_err(Native)?;
    Ok(EmbeddedMultiMixedCylinderDifference {
        target: target.spec,
        through: through.iter().map(|t| t.spec).collect(),
        blind: blind.iter().map(|t| t.spec).collect(),
        shell,
        volume,
        cuts,
        faces: sources,
        edges,
        vertices,
    })
}
