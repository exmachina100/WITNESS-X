//! Actual one/two eccentric cylindrical through-holes in a genuine
//! native rational target cylinder. Strict exact containment and
//! pairwise separation, original source supports, and separately
//! certified multi-hole native cap topology. No approximate clipping.
use super::*;
use crate::sewing::sew_closed_native_offset_circular_holes_shell;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MultiCylinderSourceIdentity {
    /// 0 = target; positive indices = original tool input index + 1.
    pub operand_index: usize,
    pub original_id: u64,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MultiCylinderFaceSource {
    pub original: MultiCylinderSourceIdentity,
    pub retrimmed: bool,
    pub reversed_from_source: bool,
}
#[derive(Clone, Debug, PartialEq)]
pub enum MultiCylinderDifferenceError {
    UnsupportedToolCount,
    HeightMismatch,
    ContainmentUnproved { tool: usize },
    SeparationUnproved { first: usize, second: usize },
    Native(CylinderBooleanError),
}
type MR<T> = Result<T, MultiCylinderDifferenceError>;
#[derive(Clone, Debug, PartialEq)]
pub struct EmbeddedOffsetCylinderDifference {
    target: NativeCylinderSpec,
    tools: Vec<NativeCylinderSpec>,
    shell: NativeHoledTrimShell,
    volume: [f64; 2],
    faces: BTreeMap<u64, MultiCylinderFaceSource>,
    edges: BTreeMap<u64, MultiCylinderSourceIdentity>,
    vertices: BTreeMap<u64, MultiCylinderSourceIdentity>,
}
impl EmbeddedOffsetCylinderDifference {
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
    pub fn original_face(&self, id: u64) -> Option<MultiCylinderFaceSource> {
        self.faces.get(&id).copied()
    }
    pub fn original_edge(&self, id: u64) -> Option<MultiCylinderSourceIdentity> {
        self.edges.get(&id).copied()
    }
    pub fn original_vertex(&self, id: u64) -> Option<MultiCylinderSourceIdentity> {
        self.vertices.get(&id).copied()
    }
}
fn offset_cap(
    target: &EmbeddedNativeCylinder,
    tools: &[EmbeddedNativeCylinder],
    top: bool,
) -> R<NativeSewFace> {
    let id = if top { 6 } else { 5 };
    let outer = original_face(target, id)?;
    let curves = outer.region.loops()[0].clone();
    let mut arcs = outer.arcs.clone();
    let mut holes = vec![];
    for (i, tool) in tools.iter().enumerate() {
        let inner = original_face(tool, id)?;
        let offset = 1000 * (i as u64 + 1);
        let mut hole = vec![];
        for (c, a) in inner.region.loops()[0].iter().zip(&inner.arcs).rev() {
            hole.push(
                c.reversed_bezier()
                    .map_err(CylinderBooleanError::Geometry)?,
            );
            arcs.push(arc(
                a.edge_id + offset,
                a.vertices[1] + offset,
                a.vertices[0] + offset,
            ));
        }
        holes.push(hole);
    }
    Ok(NativeSewFace {
        id,
        region: FreeTrimRegion::new(outer.region.surface().clone(), curves, holes)
            .map_err(CylinderBooleanError::Geometry)?,
        reversed: outer.reversed,
        arcs,
    })
}
fn source(i: usize, id: u64) -> MultiCylinderSourceIdentity {
    MultiCylinderSourceIdentity {
        operand_index: i,
        original_id: id,
    }
}
/// Native true full-height through-cut of one or two original rational
/// cylinder tools whose axes may be displaced from the target. Strict
/// exact L1 containment and axis separation are conservative sufficient
/// conditions, not necessary conditions for arbitrary circle overlap.
/// All original cap/cylinder supports and original edge/vertex
/// identities are retained. Native topology is genus equal to tool count.
pub fn offset_cylinder_through_difference(
    target: &EmbeddedNativeCylinder,
    tools: &[EmbeddedNativeCylinder],
    tolerance_mm: f64,
) -> MR<EmbeddedOffsetCylinderDifference> {
    use MultiCylinderDifferenceError::*;
    if !(1..=2).contains(&tools.len()) {
        return Err(UnsupportedToolCount);
    }
    validate(target.spec, tolerance_mm).map_err(Native)?;
    validate_xy_placement(target, tools, tolerance_mm, true)?;
    let mut faces = vec![];
    let mut sources = BTreeMap::new();
    let mut edges = BTreeMap::new();
    let mut vertices = BTreeMap::new();
    for (i, s) in std::iter::once(target).chain(tools).enumerate() {
        let offset = 1000 * i as u64;
        for id in 1..=4 {
            let mut f = original_face(s, id).map_err(Native)?.clone();
            f.id += offset;
            if i != 0 {
                f.reversed = !f.reversed;
            }
            for a in &mut f.arcs {
                a.edge_id += offset;
                a.vertices = a.vertices.map(|v| v + offset);
            }
            sources.insert(
                f.id,
                MultiCylinderFaceSource {
                    original: source(i, id),
                    retrimmed: false,
                    reversed_from_source: i != 0,
                },
            );
            faces.push(f);
        }
        for base in [10, 20, 30] {
            for j in 0..4 {
                edges.insert(offset + base + j, source(i, base + j));
            }
        }
        for base in [100, 200] {
            for j in 0..4 {
                vertices.insert(offset + base + j, source(i, base + j));
            }
        }
    }
    for top in [false, true] {
        let f = offset_cap(target, tools, top).map_err(Native)?;
        sources.insert(
            f.id,
            MultiCylinderFaceSource {
                original: source(0, f.id),
                retrimmed: true,
                reversed_from_source: false,
            },
        );
        faces.push(f);
    }
    let shell = sew_closed_native_offset_circular_holes_shell(&faces, tolerance_mm)
        .map_err(|e| Native(CylinderBooleanError::Sewing(e)))?;
    let n = tools.len();
    let sides = n + 1;
    if (
        shell.faces().len(),
        shell.edges().len(),
        shell.vertex_count(),
        shell.euler_characteristic(),
        shell.genus(),
    ) != (4 * sides + 2, 12 * sides, 8 * sides, 2 - 2 * n as isize, n)
    {
        return Err(Native(CylinderBooleanError::Topology));
    }
    let r = P::exact(target.spec.radius_mm);
    let remaining = tools.iter().fold(r.mul(r), |sum, t| {
        let r = P::exact(t.spec.radius_mm);
        sum.sub(r.mul(r))
    });
    if remaining.lo <= 0. {
        return Err(Native(CylinderBooleanError::NumericRange));
    }
    let volume = pi()
        .mul(remaining)
        .mul(h(target.spec))
        .finish()
        .map_err(Native)?;
    Ok(EmbeddedOffsetCylinderDifference {
        target: target.spec,
        tools: tools.iter().map(|t| t.spec).collect(),
        shell,
        volume,
        faces: sources,
        edges,
        vertices,
    })
}

fn validate_xy_placement(
    target: &EmbeddedNativeCylinder,
    tools: &[EmbeddedNativeCylinder],
    tolerance_mm: f64,
    require_full_height: bool,
) -> MR<()> {
    use MultiCylinderDifferenceError::*;
    for (i, s) in tools.iter().enumerate() {
        validate(s.spec, tolerance_mm).map_err(Native)?;
        if require_full_height && s.spec.z_mm != target.spec.z_mm {
            return Err(HeightMismatch);
        }
        let dx = add(s.spec.center_mm[0], -target.spec.center_mm[0])
            .map_err(Native)?
            .abs();
        let dy = add(s.spec.center_mm[1], -target.spec.center_mm[1])
            .map_err(Native)?
            .abs();
        let extent = add(add(dx, dy).map_err(Native)?, s.spec.radius_mm).map_err(Native)?;
        if (target.spec.radius_mm - extent).next_down() <= 8. * tolerance_mm {
            return Err(ContainmentUnproved { tool: i });
        }
    }
    for i in 0..tools.len() {
        for j in 0..i {
            let [a, b] = [tools[i].spec, tools[j].spec];
            let dx = add(a.center_mm[0], -b.center_mm[0]).map_err(Native)?.abs();
            let dy = add(a.center_mm[1], -b.center_mm[1]).map_err(Native)?.abs();
            let sum = add(a.radius_mm, b.radius_mm).map_err(Native)?;
            if (dx.max(dy) - sum).next_down() <= 8. * tolerance_mm {
                return Err(SeparationUnproved {
                    first: j,
                    second: i,
                });
            }
        }
    }
    Ok(())
}

mod blind;
pub use blind::{
    offset_cylinder_blind_difference, BlindCylinderEdgeSource, BlindCylinderVertexSource,
    EmbeddedBlindCylinderDifference,
};

mod mixed;
pub use mixed::{offset_cylinder_mixed_difference, EmbeddedMixedCylinderDifference};

mod multi_mixed;
pub use multi_mixed::{
    offset_cylinder_multi_mixed_difference, EmbeddedMultiMixedCylinderDifference,
};
