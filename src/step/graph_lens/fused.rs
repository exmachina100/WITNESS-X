//! Native AP242 interchange of a bounded conformal fused graph slab.
//! The original STEP shell is matched against an independent cell
//! reconstruction; a repaired substitute shell is never accepted.
use super::super::{invalid, list, name, reference, Schema, TopologicalStepShell};
use super::{
    edge_poles, full_rectangle, native_ring_ccw, write_graph_shell, GraphLensStepExport, StepError,
    StepFile, StepShellFace,
};
use crate::{
    graph_lens::{build_graph_slab, fuse_graph_slabs, FusedGraphSlab, GraphSlabFootprint},
    nurbs::Surface,
    sewing::NativeTrimShell,
    Error,
};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SlabSourceStepId {
    pub cell_index: usize,
    pub source_id: u64,
    pub step_id: u64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct FusedGraphSlabStepExport {
    pub exchange: GraphLensStepExport,
    /// Original caller cell identities -> STEP entity IDs. The maps
    /// are explicit exchange metadata, not proprietary STEP entities.
    pub source_faces: Vec<SlabSourceStepId>,
    pub source_edges: Vec<SlabSourceStepId>,
    pub source_vertices: Vec<SlabSourceStepId>,
}
#[derive(Clone, Debug, PartialEq)]
pub struct FusedGraphSlabStepImport {
    /// Independently reconstructed and certified from the STEP shell.
    pub solid: FusedGraphSlab,
    pub faces: BTreeMap<u64, u64>,
    pub edges: BTreeMap<u64, u64>,
    pub vertices: BTreeMap<u64, u64>,
    pub pcurves: BTreeMap<(u64, u64), u64>,
}

fn footprint(s: &Surface, axes: [usize; 3]) -> GraphSlabFootprint {
    let [x, y, _] = axes;
    let p = s.poles();
    let nu = s.axes().0.pole_count();
    let nv = s.axes().1.pole_count();
    [[p[0][x], p[nu - 1][x]], [p[0][y], p[(nv - 1) * nu][y]]].map(|[a, b]| [a.min(b), a.max(b)])
}
fn insert(map: &mut BTreeMap<u64, u64>, a: u64, b: u64) -> Result<(), StepError> {
    if map.insert(a, b).is_some_and(|v| v != b) {
        return Err(invalid(b));
    }
    Ok(())
}
fn bijective(map: &BTreeMap<u64, u64>, count: usize) -> bool {
    map.len() == count && map.values().collect::<BTreeSet<_>>().len() == count
}
fn native_profile(s: &Surface) -> bool {
    [s.axes().0, s.axes().1]
        .iter()
        .all(|a| a.degree() <= 6 && a.pole_count() == a.degree() + 1)
        && s.weights().iter().all(|w| *w == 1.)
}

impl StepFile {
    /// AP242 full-domain, unit-weight polynomial slab-cell fusion.
    /// Infer each source cell independently from two exact parsed graph
    /// rectangles with the same footprint, rebuild its certified positive
    /// slab, and fuse via exact conformal full-wall removal. Then match
    /// every original exterior face, oriented UV use, exact edge spline,
    /// vertex and edge topology bijectively against the resulting shell.
    /// Volume follows from certified disjoint reconstructed cells.
    pub fn fused_graph_slab_solid(
        &self,
        id: u64,
        axes: [usize; 3],
    ) -> Result<FusedGraphSlabStepImport, StepError> {
        if self.schema() != Schema::Ap242
            || self.length_scale_mm()? != 1.
            || axes.iter().any(|&i| i >= 3)
            || axes[0] == axes[1]
            || axes[0] == axes[2]
            || axes[1] == axes[2]
        {
            return Err(invalid(id));
        }
        self.validate_dependencies(id)?;
        let args = self.entity(id)?.simple("MANIFOLD_SOLID_BREP", 2)?;
        name(&args[0], id)?;
        let shell = self.topological_shell(reference(&args[1], id)?)?;
        if !shell.is_closed()
            || shell.genus() != 0
            || shell.euler_characteristic() != 2
            || !(10..=192).contains(&shell.faces().len())
        {
            return Err(invalid(id));
        }
        let fs = shell
            .faces()
            .iter()
            .map(|f| match f {
                StepShellFace::Nurbs(n) if full_rectangle(n) && native_profile(n.surface()) => {
                    Ok(n)
                }
                _ => Err(invalid(f.id())),
            })
            .collect::<Result<Vec<_>, _>>()?;
        let mut groups: Vec<(GraphSlabFootprint, Vec<&Surface>)> = Vec::new();
        for f in &fs {
            let s = f.surface();
            if s.axes().0.degree() < 2 || s.axes().1.degree() < 2 {
                continue;
            }
            let r = footprint(s, axes);
            if r.iter().any(|p| p[0] >= p[1]) {
                return Err(invalid(f.id()));
            }
            if let Some((_, g)) = groups.iter_mut().find(|(x, _)| *x == r) {
                g.push(s);
            } else {
                groups.push((r, vec![s]));
            }
        }
        if !(2..=32).contains(&groups.len()) {
            return Err(invalid(id));
        }
        let mut cells = Vec::with_capacity(groups.len());
        for (_, g) in groups {
            let [a, b] = g.as_slice() else {
                return Err(invalid(id));
            };
            cells.push(
                build_graph_slab(a, b, axes, 1e-8)
                    .or_else(|_| build_graph_slab(b, a, axes, 1e-8))
                    .map_err(|_| invalid(id))?,
            );
        }
        let solid = fuse_graph_slabs(&cells, 1e-8).map_err(|_| invalid(id))?;
        let maps = match_native_shell(self, id, &shell, solid.shell())?;
        Ok(FusedGraphSlabStepImport {
            solid,
            faces: maps.faces,
            edges: maps.edges,
            vertices: maps.vertices,
            pcurves: maps.pcurves,
        })
    }
}

pub(super) struct NativeShellMaps {
    pub(super) faces: BTreeMap<u64, u64>,
    pub(super) edges: BTreeMap<u64, u64>,
    pub(super) vertices: BTreeMap<u64, u64>,
    pub(super) pcurves: BTreeMap<(u64, u64), u64>,
}
/// Match every original imported support, oriented native trim arc,
/// exact 3D edge coefficient and vertex against an independently proved
/// native shell. The existing fused-rectangle importer and new trimmed
/// wedge importer share this exact identity check.
pub(super) fn match_native_shell(
    file: &StepFile,
    id: u64,
    shell: &TopologicalStepShell,
    native: &NativeTrimShell,
) -> Result<NativeShellMaps, StepError> {
    match_native_shell_profile(file, id, shell, native, edge_poles, native_ring_ccw)
}
pub(super) fn match_native_shell_profile(
    file: &StepFile,
    id: u64,
    shell: &TopologicalStepShell,
    native: &NativeTrimShell,
    edge_fn: super::EdgePoles,
    sense_fn: super::RingSense,
) -> Result<NativeShellMaps, StepError> {
    let fs = shell
        .faces()
        .iter()
        .map(|f| match f {
            StepShellFace::Nurbs(n) if native_profile(n.surface()) => Ok(n),
            _ => Err(invalid(f.id())),
        })
        .collect::<Result<Vec<_>, _>>()?;

    if (
        native.faces().len(),
        native.edges().len(),
        native.vertex_count(),
    ) != (
        shell.faces().len(),
        shell.edges().len(),
        shell.vertices().len(),
    ) {
        return Err(invalid(id));
    }
    let mut faces = BTreeMap::new();
    let mut edges = BTreeMap::new();
    let mut vertices = BTreeMap::new();
    for f in native.faces() {
        let matched = fs
            .iter()
            .filter(|n| n.surface() == f.region.surface())
            .collect::<Vec<_>>();
        let [target] = matched.as_slice() else {
            return Err(invalid(id));
        };
        if target.same_sense() != (sense_fn(f)? != f.reversed) {
            return Err(invalid(target.id()));
        }
        insert(&mut faces, f.id, target.id())?;
        for (arc, c) in f.arcs.iter().zip(&f.region.loops()[0]) {
            let expected = if f.reversed {
                c.reversed_bezier()?
            } else {
                c.clone()
            };
            let candidates = target
                .domain()
                .outer()
                .curves()
                .iter()
                .enumerate()
                .filter(|(_, c)| **c == expected)
                .map(|(i, _)| i)
                .collect::<Vec<_>>();
            let [i] = candidates.as_slice() else {
                return Err(invalid(target.id()));
            };
            let step_edge = target.trim_arc_edge(0, *i)?;
            insert(&mut edges, arc.edge_id, step_edge)?;
            let use_ = shell
                .edge(step_edge)
                .and_then(|e| e.uses().iter().find(|u| u.face_id() == target.id()))
                .ok_or(invalid(step_edge))?;
            let step_v = if f.reversed {
                [use_.vertices()[1], use_.vertices()[0]]
            } else {
                use_.vertices()
            };
            let pts = edge_fn(f.region.surface(), c)?;
            for ((original, step), p) in arc
                .vertices
                .into_iter()
                .zip(step_v)
                .zip([pts[0], *pts.last().ok_or(invalid(step_edge))?])
            {
                if shell.vertex(step).map(|v| v.point()) != Some(p) {
                    return Err(invalid(step));
                }
                insert(&mut vertices, original, step)?;
            }
        }
    }
    if !bijective(&faces, shell.faces().len())
        || !bijective(&edges, shell.edges().len())
        || !bijective(&vertices, shell.vertices().len())
    {
        return Err(invalid(id));
    }
    let mut pcurves = BTreeMap::new();
    for e in native.edges() {
        let step_edge = edges[&e.id];
        let edge = file.edge(step_edge)?;
        let wrapper = file.entity(edge.curve_id())?.simple("SURFACE_CURVE", 4)?;
        let curve = file.curve(reference(&wrapper[1], edge.curve_id())?)?;
        let ids = list(&wrapper[2], edge.curve_id())?;
        if ids.len() != 2
            || curve.axis().domain() != [0., 1.]
            || curve.weights().iter().any(|w| *w != 1.)
        {
            return Err(invalid(step_edge));
        }
        let mut xyz = None;
        for u in e.uses {
            let f = native
                .faces()
                .iter()
                .find(|f| f.id == u.face_id)
                .ok_or(invalid(step_edge))?;
            let arc = f.arcs[u.arc_index];
            let c = &f.region.loops()[0][u.arc_index];
            let p = edge_fn(f.region.surface(), c)?;
            let v = arc.vertices.map(|v| vertices[&v]);
            let reverse = if v == edge.vertices() {
                false
            } else if [v[1], v[0]] == edge.vertices() {
                true
            } else {
                return Err(invalid(step_edge));
            };
            let expected = if reverse {
                c.reversed_bezier()?
            } else {
                c.clone()
            };
            let step_face = faces[&f.id];
            let target = fs
                .iter()
                .find(|n| n.id() == step_face)
                .ok_or(invalid(step_face))?;
            let mut matched = None;
            for pc in ids {
                let pc = reference(pc, edge.curve_id())?;
                let parsed = file.nurbs_pcurve(pc, step_edge)?;
                if parsed.surface_id() == target.surface_id()
                    && (parsed.curve() != &expected || matched.replace(pc).is_some())
                {
                    return Err(invalid(pc));
                }
            }
            pcurves.insert((f.id, e.id), matched.ok_or(invalid(step_edge))?);
            let p = if reverse {
                p.into_iter().rev().collect::<Vec<_>>()
            } else {
                p
            };
            if xyz.as_ref().is_some_and(|q| q != &p) {
                return Err(invalid(step_edge));
            }
            xyz = Some(p);
        }
        let p = xyz.ok_or(invalid(step_edge))?;
        let params = edge.parameters();
        let same = if params == [0., 1.] {
            curve.poles() == p
        } else if params == [1., 0.] {
            curve.poles().iter().eq(p.iter().rev())
        } else {
            false
        };
        if !same || curve.axis().degree() + 1 != p.len() {
            return Err(invalid(step_edge));
        }
    }
    Ok(NativeShellMaps {
        faces,
        edges,
        vertices,
        pcurves,
    })
}

/// Generate a standard AP242 closed manifold shell with native surface,
/// exact edge and paired pcurve records. Include explicit source-to-STEP
/// maps and independently reimport/re-certify before returning.
pub fn export_fused_graph_slab(
    solid: &FusedGraphSlab,
) -> Result<FusedGraphSlabStepExport, StepError> {
    if solid
        .shell()
        .faces()
        .iter()
        .any(|f| !native_profile(f.region.surface()))
    {
        return Err(Error::InvalidInput.into());
    }
    let exchange = write_graph_shell(solid.shell(), "fused-slab")?;
    let parsed = StepFile::parse(&exchange.text)?;
    let round = parsed.fused_graph_slab_solid(exchange.solid_id, solid.projection_axes())?;
    let a = solid.volume_bounds_mm3();
    let b = round.solid.volume_bounds_mm3();
    if a[0] > b[1] || b[0] > a[1] {
        return Err(Error::ConstraintViolation.into());
    }
    for f in solid.shell().faces() {
        let target = round
            .solid
            .shell()
            .faces()
            .iter()
            .find(|q| round.faces[&q.id] == exchange.faces[&f.id])
            .ok_or(Error::ConstraintViolation)?;
        if target.region != f.region || target.reversed != f.reversed {
            return Err(Error::ConstraintViolation.into());
        }
    }
    let source_faces = solid
        .face_sources()
        .iter()
        .map(|m| SlabSourceStepId {
            cell_index: m.cell_index,
            source_id: m.source_face_id,
            step_id: exchange.faces[&m.output_face_id],
        })
        .collect();
    let source_edges = solid
        .edge_sources()
        .iter()
        .map(|m| SlabSourceStepId {
            cell_index: m.cell_index,
            source_id: m.source_edge_id,
            step_id: exchange.edges[&m.output_edge_id],
        })
        .collect();
    let source_vertices = solid
        .vertex_sources()
        .iter()
        .map(|m| SlabSourceStepId {
            cell_index: m.cell_index,
            source_id: m.source_vertex_id,
            step_id: exchange.vertices[&m.output_vertex_id],
        })
        .collect();
    Ok(FusedGraphSlabStepExport {
        exchange,
        source_faces,
        source_edges,
        source_vertices,
    })
}
