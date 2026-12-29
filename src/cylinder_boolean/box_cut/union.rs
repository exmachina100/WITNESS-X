//! Genuine native Union of the verified planar box and original
//! rational cylinder in the admitted bisect configuration. The internal
//! half-cylinder interface is removed; the original box wall gains the
//! exact matching rectangular hole. No overlapping shell shortcut.
use super::*;
use crate::sewing::{sew_closed_native_rectangular_hole_shell, NativeHoledTrimShell};
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CylinderBoxBoundarySource {
    pub operand: CylinderBoxOperand,
    pub original_id: u64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct EmbeddedCylinderBoxUnion {
    shell: NativeHoledTrimShell,
    volume: [f64; 2],
    faces: BTreeMap<u64, CylinderBoxFaceSource>,
    edges: BTreeMap<u64, CylinderBoxBoundarySource>,
    vertices: BTreeMap<u64, CylinderBoxBoundarySource>,
}
impl EmbeddedCylinderBoxUnion {
    pub fn shell(&self) -> &NativeHoledTrimShell {
        &self.shell
    }
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume
    }
    pub fn enclosure_verified(&self) -> bool {
        true
    }
    pub fn original_face(&self, id: u64) -> Option<CylinderBoxFaceSource> {
        self.faces.get(&id).copied()
    }
    pub fn original_edge(&self, id: u64) -> Option<CylinderBoxBoundarySource> {
        self.edges.get(&id).copied()
    }
    pub fn original_vertex(&self, id: u64) -> Option<CylinderBoxBoundarySource> {
        self.vertices.get(&id).copied()
    }
    pub fn is_new_diameter_edge(&self, id: u64) -> bool {
        [50, 60].contains(&id)
    }
}
/// Exact actual native union: the same verified original planar box
/// placement as native bisect Intersection/Difference. The positive-X
/// cylinder half is already inside the box. Preserve the external
/// negative-X half's original cylindrical supports and original cap
/// half disks; remove the internal cut face and re-trim only the
/// original box x-min wall with its exact matching rectangular hole.
/// Strict other-wall margins and exact original native parameters
/// are inherited from the actual half-cylinder construction.
pub fn union_cylinder_box_bisect(
    c: &EmbeddedNativeCylinder,
    b: &EmbeddedGraphSlab,
    tolerance_mm: f64,
) -> BR<EmbeddedCylinderBoxUnion> {
    use CylinderBoxError::*;
    let half = cylinder_box_bisect_boolean(c, b, CylinderBooleanOp::Difference, tolerance_mm)?;
    let cut = half
        .shell()
        .faces()
        .iter()
        .find(|f| f.id == 1006)
        .ok_or(UnsupportedPlacement)?;
    let mut faces = vec![];
    let mut names = BTreeMap::new();
    let mut edges = BTreeMap::new();
    let mut vertices = BTreeMap::new();
    for f in half.shell().faces().iter().filter(|f| f.id != 1006) {
        faces.push(f.clone());
        names.insert(f.id, half.original_face(f.id).ok_or(UnsupportedPlacement)?);
        for a in &f.arcs {
            if !half.is_new_diameter_edge(a.edge_id) {
                edges.insert(
                    a.edge_id,
                    CylinderBoxBoundarySource {
                        operand: CylinderBoxOperand::Cylinder,
                        original_id: a.edge_id,
                    },
                );
            }
            for v in a.vertices {
                vertices.insert(
                    v,
                    CylinderBoxBoundarySource {
                        operand: CylinderBoxOperand::Cylinder,
                        original_id: v,
                    },
                );
            }
        }
    }
    for f in b.shell().faces() {
        let mut out = f.clone();
        out.id += 1000;
        for a in &mut out.arcs {
            edges.insert(
                a.edge_id + 1000,
                CylinderBoxBoundarySource {
                    operand: CylinderBoxOperand::Box,
                    original_id: a.edge_id,
                },
            );
            for v in a.vertices {
                vertices.insert(
                    v + 1000,
                    CylinderBoxBoundarySource {
                        operand: CylinderBoxOperand::Box,
                        original_id: v,
                    },
                );
            }
            a.edge_id += 1000;
            a.vertices = a.vertices.map(|v| v + 1000);
        }
        let retrim = f.id == 6;
        if retrim {
            if cut.region.surface() != f.region.surface() || cut.reversed == f.reversed {
                return Err(UnsupportedPlacement);
            }
            // The removed original cut-face's reversed sense becomes
            // the clockwise hole ring on the unchanged box wall.
            let mut hole = vec![];
            for (q, a) in cut.region.loops()[0].iter().zip(&cut.arcs).rev() {
                hole.push(
                    q.reversed_bezier()
                        .map_err(|e| Native(CylinderBooleanError::Geometry(e)))?,
                );
                out.arcs.push(arc(a.edge_id, a.vertices[1], a.vertices[0]));
            }
            out.region = FreeTrimRegion::new(
                f.region.surface().clone(),
                f.region.loops()[0].clone(),
                vec![hole],
            )
            .map_err(|e| Native(CylinderBooleanError::Geometry(e)))?;
        }
        names.insert(
            out.id,
            CylinderBoxFaceSource {
                operand: CylinderBoxOperand::Box,
                original_face_id: f.id,
                retrimmed: retrim,
                reversed_from_source: false,
            },
        );
        faces.push(out);
    }
    let shell = sew_closed_native_rectangular_hole_shell(&faces, tolerance_mm)
        .map_err(|e| Native(CylinderBooleanError::Sewing(e)))?;
    if (
        shell.faces().len(),
        shell.edges().len(),
        shell.vertex_count(),
        shell.euler_characteristic(),
        shell.genus(),
    ) != (10, 21, 14, 2, 0)
    {
        return Err(Native(CylinderBooleanError::Topology));
    }
    let a = half.volume_bounds_mm3();
    let b = b.volume_bounds_mm3();
    let volume = P::outward(a[0] + b[0], a[1] + b[1])
        .finish()
        .map_err(Native)?;
    Ok(EmbeddedCylinderBoxUnion {
        shell,
        volume,
        faces: names,
        edges,
        vertices,
    })
}
