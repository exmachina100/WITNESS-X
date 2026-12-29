//! Actual native annular graph slab STEP exchange. Independently reconstruct
//! the original exact common-lower slab pair and all original trimmed faces.
use super::super::{list, Schema, TopologicalStepShell};
use super::fused::NativeShellMaps;
use super::*;
use crate::{
    graph_lens::{
        graph_slab_ellipse_boolean, EmbeddedEllipseSlabBoolean, GraphEllipseSpec,
        GraphLensBooleanOp, GraphLensSourceFace,
    },
    sewing::NativeHoledTrimShell,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct AnnularSourceStepFace {
    pub native_id: u64,
    pub source: GraphLensSourceFace,
    pub step_id: u64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct AnnularGraphStepExport {
    pub exchange: GraphLensStepExport,
    pub source_faces: Vec<AnnularSourceStepFace>,
    pub operation: GraphLensBooleanOp,
    pub spec: GraphEllipseSpec,
}
#[derive(Clone, Debug, PartialEq)]
pub struct AnnularGraphStepImport {
    pub solid: EmbeddedEllipseSlabBoolean,
    pub faces: BTreeMap<u64, u64>,
    pub edges: BTreeMap<u64, u64>,
    pub vertices: BTreeMap<u64, u64>,
    pub pcurves: BTreeMap<(u64, u64), u64>,
}
fn insert(map: &mut BTreeMap<u64, u64>, a: u64, b: u64) -> Result<(), StepError> {
    if map.insert(a, b).is_some_and(|x| x != b) {
        return Err(invalid(b));
    }
    Ok(())
}
fn bijective(map: &BTreeMap<u64, u64>, n: usize) -> bool {
    map.len() == n && map.values().collect::<BTreeSet<_>>().len() == n
}
fn ring_matches(
    target: &super::super::NurbsStepFace,
    ring: usize,
    c: &UvCurve,
) -> Result<usize, StepError> {
    let loops = target.domain();
    let curves = if ring == 0 {
        loops.outer().curves()
    } else {
        loops
            .holes()
            .get(ring - 1)
            .ok_or(invalid(target.id()))?
            .curves()
    };
    let matches = curves
        .iter()
        .enumerate()
        .filter(|(_, q)| *q == c)
        .map(|(i, _)| i)
        .collect::<Vec<_>>();
    let [i] = matches.as_slice() else {
        return Err(invalid(target.id()));
    };
    Ok(*i)
}
fn match_annular(
    file: &StepFile,
    id: u64,
    shell: &TopologicalStepShell,
    native: &NativeHoledTrimShell,
) -> Result<NativeShellMaps, StepError> {
    let mut faces = BTreeMap::new();
    let mut edges = BTreeMap::new();
    let mut vertices = BTreeMap::new();
    let mut pcurves = BTreeMap::new();
    for f in native.faces() {
        let matched = shell
            .faces()
            .iter()
            .filter_map(|q| match q {
                StepShellFace::Nurbs(n) if n.surface() == f.region.surface() => Some(n),
                _ => None,
            })
            .collect::<Vec<_>>();
        let [target] = matched.as_slice() else {
            return Err(invalid(id));
        };
        let ccw = if f.id == 7 {
            ellipse::ring_ccw(f)?
        } else {
            native_ring_ccw(f)?
        };
        if target.same_sense() != (ccw != f.reversed)
            || target.domain().holes().len() + 1 != f.region.loops().len()
            || target.domain().outer().curves().len() != 4
            || target
                .domain()
                .holes()
                .iter()
                .any(|h| h.curves().len() != 4)
        {
            return Err(invalid(target.id()));
        }
        insert(&mut faces, f.id, target.id())?;
        for (j, arc) in f.arcs.iter().enumerate() {
            let (ring, i) = native.ring_arc(f.id, j).ok_or(invalid(f.id))?;
            let c = &f.region.loops()[ring][i];
            let expected = if f.reversed {
                c.reversed_bezier()?
            } else {
                c.clone()
            };
            let i = ring_matches(target, ring, &expected)?;
            let step_edge = target.trim_arc_edge(ring, i)?;
            insert(&mut edges, arc.edge_id, step_edge)?;
            let use_ = shell
                .edge(step_edge)
                .and_then(|e| e.uses().iter().find(|u| u.face_id() == target.id()))
                .ok_or(invalid(step_edge))?;
            if use_.bound_id() != target.bound_ids()[ring] {
                return Err(invalid(step_edge));
            }
            let v = if f.reversed {
                [use_.vertices()[1], use_.vertices()[0]]
            } else {
                use_.vertices()
            };
            for (a, b) in arc.vertices.into_iter().zip(v) {
                insert(&mut vertices, a, b)?;
            }
        }
    }
    if !bijective(&faces, 7) || !bijective(&edges, 16) || !bijective(&vertices, 12) {
        return Err(invalid(id));
    }
    for e in native.edges() {
        let step_edge = edges[&e.id];
        let edge = file.edge(step_edge)?;
        let wrapper = file.entity(edge.curve_id())?.simple("SURFACE_CURVE", 4)?;
        let curve = file.curve(reference(&wrapper[1], edge.curve_id())?)?;
        let ids = list(&wrapper[2], edge.curve_id())?;
        let rational = (30..=33).contains(&e.id);
        if ids.len() != 2 || edge.parameters() != [0., 1.] || curve.axis().domain() != [0., 1.] {
            return Err(invalid(step_edge));
        }
        if !rational && curve.weights().iter().any(|w| *w != 1.) {
            return Err(invalid(step_edge));
        }
        for u in e.uses {
            let f = native
                .faces()
                .iter()
                .find(|f| f.id == u.face_id)
                .ok_or(invalid(step_edge))?;
            let arc = f.arcs[u.arc_index];
            let c = flat_curve(f, u.arc_index)?;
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
            let target = shell.face(faces[&f.id]).ok_or(invalid(step_edge))?;
            let mut found = None;
            for pc in ids {
                let pc = reference(pc, edge.curve_id())?;
                let parsed = file.nurbs_pcurve(pc, step_edge)?;
                if parsed.surface_id() == target.surface_id()
                    && (parsed.curve() != &expected
                        || parsed.position_bound_mm() > 1e-8
                        || found.replace(pc).is_some())
                {
                    return Err(invalid(pc));
                }
            }
            pcurves.insert((f.id, e.id), found.ok_or(invalid(step_edge))?);
            if rational {
                // Canonical exact-composition edge is stored in inside disk
                // traversal. Both paired pcurves already have whole-span
                // independently guarded support/edge agreement.
                if f.id == 7 {
                    if reverse || curve != ellipse::edge_curve(f.region.surface(), c)? {
                        return Err(invalid(step_edge));
                    }
                    for (id, p) in v.into_iter().zip([curve.poles()[0], curve.poles()[8]]) {
                        if shell.vertex(id).map(|q| q.point()) != Some(p) {
                            return Err(invalid(id));
                        }
                    }
                }
            } else {
                let poles = edge_poles(f.region.surface(), c)?;
                if curve.axis().degree() + 1 != poles.len() {
                    return Err(invalid(step_edge));
                }
                let p = if reverse {
                    poles.iter().rev().copied().collect::<Vec<_>>()
                } else {
                    poles.clone()
                };
                if curve.poles() != p {
                    return Err(invalid(step_edge));
                }
                for (id, p) in v
                    .into_iter()
                    .zip([poles[0], *poles.last().ok_or(invalid(step_edge))?])
                {
                    if shell.vertex(id).map(|q| q.point()) != Some(p) {
                        return Err(invalid(id));
                    }
                }
            }
        }
    }
    if pcurves.len() != 32 || pcurves.values().collect::<BTreeSet<_>>().len() != 32 {
        return Err(invalid(id));
    }
    Ok(NativeShellMaps {
        faces,
        edges,
        vertices,
        pcurves,
    })
}
impl StepFile {
    /// Bounded import of the very specific graph annulus and disk top
    /// profile. Reconstruct complete source lower and both original tops
    /// from the actual STEP entities, independently re-certify the exact
    /// graph Boolean enclosure and match every original trim use.
    /// The signed conic and requested operation are explicit caller data,
    /// never assumed correct without the full original coefficient proof.
    pub fn graph_ellipse_slab_boolean_solid(
        &self,
        id: u64,
        axes: [usize; 3],
        op: GraphLensBooleanOp,
        spec: GraphEllipseSpec,
    ) -> Result<AnnularGraphStepImport, StepError> {
        if self.schema() != Schema::Ap242
            || self.length_scale_mm()? != 1.
            || !matches!(
                op,
                GraphLensBooleanOp::Union | GraphLensBooleanOp::Intersection
            )
        {
            return Err(invalid(id));
        }
        self.validate_dependencies(id)?;
        let args = self.entity(id)?.simple("MANIFOLD_SOLID_BREP", 2)?;
        name(&args[0], id)?;
        let shell = self.topological_shell(reference(&args[1], id)?)?;
        if !shell.is_closed()
            || (
                shell.faces().len(),
                shell.edges().len(),
                shell.vertices().len(),
                shell.euler_characteristic(),
                shell.genus(),
            ) != (7, 16, 12, 2, 0)
        {
            return Err(invalid(id));
        }
        let mut lower = None;
        let mut outside = None;
        let mut inside = None;
        let mut walls = 0;
        for f in shell.faces() {
            let StepShellFace::Nurbs(n) = f else {
                return Err(invalid(f.id()));
            };
            let s = n.surface();
            let d = [s.axes().0.degree(), s.axes().1.degree()];
            if d == [2, 1] && full_rectangle(n) {
                walls += 1;
                continue;
            }
            if d != [2, 2] || s.poles().len() != 9 || s.weights().iter().any(|w| *w != 1.) {
                return Err(invalid(n.id()));
            }
            let slot = if n.domain().holes().len() == 1 {
                &mut outside
            } else if full_rectangle(n) {
                &mut lower
            } else if n.domain().holes().is_empty()
                && n.domain().outer().curves().len() == 4
                && n.domain()
                    .outer()
                    .curves()
                    .iter()
                    .all(|c| c.axis().degree() == 2)
            {
                &mut inside
            } else {
                return Err(invalid(n.id()));
            };
            if slot.replace(s).is_some() {
                return Err(invalid(n.id()));
            }
        }
        if walls != 4 {
            return Err(invalid(id));
        }
        let l = lower.ok_or(invalid(id))?;
        let o = outside.ok_or(invalid(id))?;
        let i = inside.ok_or(invalid(id))?;
        let a = build_graph_slab(l, o, axes, 1e-8).map_err(|_| invalid(id))?;
        let b = build_graph_slab(l, i, axes, 1e-8).map_err(|_| invalid(id))?;
        let (a, b) = if (op == GraphLensBooleanOp::Union) == (spec.height_scale_mm > 0.) {
            (&a, &b)
        } else {
            (&b, &a)
        };
        let solid = graph_slab_ellipse_boolean(a, b, op, spec, 1e-6).map_err(|_| invalid(id))?;
        let maps = match_annular(self, id, &shell, solid.shell())?;
        Ok(AnnularGraphStepImport {
            solid,
            faces: maps.faces,
            edges: maps.edges,
            vertices: maps.vertices,
            pcurves: maps.pcurves,
        })
    }
}
/// Actual annular 7-face native Boolean STEP writer, with separate FACE_BOUND
/// for the rational closed trim. The exact original polynomial outer
/// boundaries and rational inner UV trim curves are retained; rational XYZ
/// curves follow deterministic native homogeneous composition.
pub fn export_graph_ellipse_slab_boolean(
    solid: &EmbeddedEllipseSlabBoolean,
    spec: GraphEllipseSpec,
) -> Result<AnnularGraphStepExport, StepError> {
    let exchange = write_graph_parts(
        solid.shell().faces(),
        solid.shell().edges(),
        "annular-ellipse",
        edge_poles,
        native_ring_ccw,
    )?;
    let f = StepFile::parse(&exchange.text)?;
    let r = f.graph_ellipse_slab_boolean_solid(
        exchange.solid_id,
        solid.projection_axes(),
        solid.operation(),
        spec,
    )?;
    if &r.solid != solid {
        return Err(Error::ConstraintViolation.into());
    }
    let source_faces = solid
        .shell()
        .faces()
        .iter()
        .map(|f| {
            Ok(AnnularSourceStepFace {
                native_id: f.id,
                source: solid.source_face(f.id).ok_or(Error::InvalidInput)?,
                step_id: exchange.faces[&f.id],
            })
        })
        .collect::<Result<Vec<_>, StepError>>()?;
    Ok(AnnularGraphStepExport {
        exchange,
        source_faces,
        operation: solid.operation(),
        spec,
    })
}
