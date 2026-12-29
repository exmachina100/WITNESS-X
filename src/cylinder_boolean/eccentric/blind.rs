//! Native offset blind cylindrical cuts with original floor and trimmed
//! original side supports. New intersection edges are expressly distinct
//! from the tool's omitted top cap boundary.
use super::*;
use crate::sewing::sew_closed_native_offset_blind_holes_shell;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum BlindCylinderEdgeSource {
    Original {
        original: MultiCylinderSourceIdentity,
        retained_height_fraction: Option<[f64; 2]>,
    },
    Section {
        original_side: MultiCylinderSourceIdentity,
        native_v: f64,
    },
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum BlindCylinderVertexSource {
    Original(MultiCylinderSourceIdentity),
    Section {
        original_vertical_edge: MultiCylinderSourceIdentity,
        native_v: f64,
    },
}
#[derive(Clone, Debug, PartialEq)]
pub struct EmbeddedBlindCylinderDifference {
    target: NativeCylinderSpec,
    tools: Vec<NativeCylinderSpec>,
    shell: NativeHoledTrimShell,
    volume: [f64; 2],
    cuts: Vec<f64>,
    faces: BTreeMap<u64, MultiCylinderFaceSource>,
    edges: BTreeMap<u64, BlindCylinderEdgeSource>,
    vertices: BTreeMap<u64, BlindCylinderVertexSource>,
}
impl EmbeddedBlindCylinderDifference {
    pub fn target_spec(&self) -> NativeCylinderSpec {
        self.target
    }
    pub fn tool_specs(&self) -> &[NativeCylinderSpec] {
        &self.tools
    }
    pub fn shell(&self) -> &NativeHoledTrimShell {
        &self.shell
    }
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume
    }
    pub fn enclosure_verified(&self) -> bool {
        true
    }
    pub fn native_cut_parameters(&self) -> &[f64] {
        &self.cuts
    }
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
fn translated_face(mut face: NativeSewFace, i: usize) -> NativeSewFace {
    let off = 1000 * i as u64;
    face.id += off;
    face.reversed = !face.reversed;
    for arc in &mut face.arcs {
        arc.edge_id += off;
        arc.vertices = arc.vertices.map(|v| v + off);
    }
    face
}
/// Subtract one or two offset cylindrical tools whose original lower cap
/// is strictly inside the target height and upper cap strictly above it.
/// Original tool side parameter is retained, and exact section arcs on
/// those sides become reversed hole loops on the original target top.
/// All lateral containment/separation and height signs are certified
/// conservatively; the exact binary native cut parameter is required.
/// This is a bounded actual genus-zero Boolean, not arbitrary cylinder
/// intersections nor a blind feature with rounded floor or healing.
pub fn offset_cylinder_blind_difference(
    target: &EmbeddedNativeCylinder,
    tools: &[EmbeddedNativeCylinder],
    tolerance_mm: f64,
) -> MR<EmbeddedBlindCylinderDifference> {
    use MultiCylinderDifferenceError::*;
    if !(1..=2).contains(&tools.len()) {
        return Err(UnsupportedToolCount);
    }
    validate(target.spec, tolerance_mm).map_err(Native)?;
    validate_xy_placement(target, tools, tolerance_mm, false)?;
    let [z0, z1] = target.spec.z_mm;
    let mut cuts = vec![];
    for tool in tools {
        let [a, b] = tool.spec.z_mm;
        if (a - z0).next_down() <= 8. * tolerance_mm
            || (z1 - a).next_down() <= 8. * tolerance_mm
            || (b - z1).next_down() <= 8. * tolerance_mm
        {
            return Err(HeightMismatch);
        }
        let delta = add(z1, -a).map_err(Native)?;
        let denom = add(b, -a).map_err(Native)?;
        let q = delta / denom;
        if !(0. < q && q < 1.) || q.mul_add(denom, -delta) != 0. {
            return Err(Native(CylinderBooleanError::InexactCoordinates));
        }
        cuts.push(q);
    }
    let mut faces = Vec::new();
    let mut sources = BTreeMap::new();
    let mut edges = BTreeMap::new();
    let mut vertices = BTreeMap::new();
    for id in 1..=5 {
        faces.push(original_face(target, id).map_err(Native)?.clone());
        sources.insert(
            id,
            MultiCylinderFaceSource {
                original: source(0, id),
                retrimmed: false,
                reversed_from_source: false,
            },
        );
    }
    faces.push(offset_cap(target, tools, true).map_err(Native)?);
    sources.insert(
        6,
        MultiCylinderFaceSource {
            original: source(0, 6),
            retrimmed: true,
            reversed_from_source: false,
        },
    );
    for j in 0..4 {
        for id in [10 + j, 20 + j, 30 + j] {
            edges.insert(
                id,
                BlindCylinderEdgeSource::Original {
                    original: source(0, id),
                    retained_height_fraction: None,
                },
            );
        }
        for id in [100 + j, 200 + j] {
            vertices.insert(id, BlindCylinderVertexSource::Original(source(0, id)));
        }
    }
    for (i, (tool, &q)) in tools.iter().zip(&cuts).enumerate() {
        let i = i + 1;
        let off = 1000 * i as u64;
        // The source side's original UV support remains unchanged.
        let p = [[0., 0.], [1., 0.], [1., q], [0., q]];
        let ring = (0..4)
            .map(|j| line(p[j], p[(j + 1) % 4]))
            .collect::<R<Vec<_>>>()
            .map_err(Native)?;
        for id in 1..=4 {
            let mut f = original_face(tool, id).map_err(Native)?.clone();
            f.region = FreeTrimRegion::new(f.region.surface().clone(), ring.clone(), vec![])
                .map_err(|e| Native(CylinderBooleanError::Geometry(e)))?;
            faces.push(translated_face(f, i));
            sources.insert(
                off + id,
                MultiCylinderFaceSource {
                    original: source(i, id),
                    retrimmed: true,
                    reversed_from_source: true,
                },
            );
        }
        // The original tool lower disk becomes cavity floor, with its
        // original UV trim and exact world support, reversed to +Z.
        faces.push(translated_face(
            original_face(tool, 5).map_err(Native)?.clone(),
            i,
        ));
        sources.insert(
            off + 5,
            MultiCylinderFaceSource {
                original: source(i, 5),
                retrimmed: false,
                reversed_from_source: true,
            },
        );
        for j in 0..4 {
            edges.insert(
                off + 10 + j,
                BlindCylinderEdgeSource::Original {
                    original: source(i, 10 + j),
                    retained_height_fraction: None,
                },
            );
            edges.insert(
                off + 30 + j,
                BlindCylinderEdgeSource::Original {
                    original: source(i, 30 + j),
                    retained_height_fraction: Some([0., q]),
                },
            );
            edges.insert(
                off + 20 + j,
                BlindCylinderEdgeSource::Section {
                    original_side: source(i, 1 + j),
                    native_v: q,
                },
            );
            vertices.insert(
                off + 100 + j,
                BlindCylinderVertexSource::Original(source(i, 100 + j)),
            );
            vertices.insert(
                off + 200 + j,
                BlindCylinderVertexSource::Section {
                    original_vertical_edge: source(i, 30 + j),
                    native_v: q,
                },
            );
        }
    }
    let shell = sew_closed_native_offset_blind_holes_shell(&faces, tolerance_mm)
        .map_err(|e| Native(CylinderBooleanError::Sewing(e)))?;
    let n = tools.len();
    if (
        shell.faces().len(),
        shell.edges().len(),
        shell.vertex_count(),
        shell.euler_characteristic(),
        shell.genus(),
    ) != (6 + 5 * n, 12 * (n + 1), 8 * (n + 1), 2, 0)
    {
        return Err(Native(CylinderBooleanError::Topology));
    }
    let r = P::exact(target.spec.radius_mm);
    let remaining = tools.iter().fold(r.mul(r).mul(h(target.spec)), |sum, t| {
        let r = P::exact(t.spec.radius_mm);
        sum.sub(r.mul(r).mul(P::exact(z1).sub(P::exact(t.spec.z_mm[0]))))
    });
    let volume = pi().mul(remaining).finish().map_err(Native)?;
    Ok(EmbeddedBlindCylinderDifference {
        target: target.spec,
        tools: tools.iter().map(|t| t.spec).collect(),
        shell,
        volume,
        cuts,
        faces: sources,
        edges,
        vertices,
    })
}
