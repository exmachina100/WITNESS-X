//! Native curved ellipse graph lens AP242: rational homogeneous edge
//! composition, original pcurves and independently reconstructed enclosure.
use super::super::{list, Schema};
use super::fused::NativeShellMaps;
use super::*;
use crate::{
    bernstein_pullback::compose_bezier_homogeneous,
    graph_lens::{
        build_ellipse_graph_lens, EmbeddedEllipseGraphLens, GraphEllipseSpec, GraphLensSourceFace,
    },
    nurbs::{Axis, IsoCurve},
};

#[derive(Clone, Debug, PartialEq)]
pub struct GraphEllipseLensStepExport {
    pub exchange: GraphLensStepExport,
    pub source_faces: [GraphLensSourceFace; 2],
    pub step_faces: [u64; 2],
    pub spec: GraphEllipseSpec,
}
#[derive(Clone, Debug, PartialEq)]
pub struct GraphEllipseLensStepImport {
    pub solid: EmbeddedEllipseGraphLens,
    pub faces: BTreeMap<u64, u64>,
    pub edges: BTreeMap<u64, u64>,
    pub vertices: BTreeMap<u64, u64>,
    pub pcurves: BTreeMap<(u64, u64), u64>,
}

/// Exact in real arithmetic: substitute the original rational quadratic
/// UV arc into the exact biquadratic support, clearing the denominator.
/// Serialized binary64 poles/weights are the deterministic homogeneous
/// composition, not an interpolated curve. Independent parser checks the
/// full-span residual to both original native supports.
pub(super) fn edge_curve(s: &Surface, uv: &UvCurve) -> Result<IsoCurve, StepError> {
    let (u, v) = s.axes();
    if u.degree() != 2
        || v.degree() != 2
        || s.poles().len() != 9
        || s.weights().iter().any(|w| *w != 1.)
        || uv.axis().degree() != 2
        || uv.poles().len() != 3
    {
        return Err(Error::InvalidInput.into());
    }
    let bounds = [u.domain(), v.domain()];
    let normalized = uv
        .poles()
        .iter()
        .map(|p| std::array::from_fn(|k| (p[k] - bounds[k][0]) / (bounds[k][1] - bounds[k][0])))
        .collect::<Vec<_>>();
    let h = compose_bezier_homogeneous(s, &normalized, uv.weights(), [0.; 2], [0.; 3])?;
    if h.len() != 9 {
        return Err(Error::ConstraintViolation.into());
    }
    let poles = h
        .iter()
        .map(|p| [p[0] / p[3], p[1] / p[3], p[2] / p[3]])
        .collect();
    let weights = h.iter().map(|p| p[3]).collect();
    Ok(IsoCurve::new(
        Axis::new(8, [vec![0.; 9], vec![1.; 9]].concat())?,
        poles,
        weights,
    )?)
}

/// For the admitted ellipse the three consecutive extrema determine
/// winding exactly; no tangent-based orientation near singular endpoints.
pub(super) fn ring_ccw(face: &NativeSewFace) -> Result<bool, StepError> {
    let c = &face.region.loops()[0];
    if c.len() != 4 {
        return Err(Error::InvalidInput.into());
    }
    let [a, b, d] = std::array::from_fn(|i| c[i].poles()[0]);
    let k = (b[0] - a[0]) * (d[1] - a[1]) - (b[1] - a[1]) * (d[0] - a[0]);
    if !k.is_finite() || k == 0. {
        return Err(Error::ConstraintViolation.into());
    }
    Ok(k > 0.)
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
fn match_shell(
    file: &StepFile,
    id: u64,
    shell: &super::super::TopologicalStepShell,
    native: &NativeTrimShell,
) -> Result<NativeShellMaps, StepError> {
    let mut faces = BTreeMap::new();
    let mut edges = BTreeMap::new();
    let mut vertices = BTreeMap::new();
    let mut pcurves = BTreeMap::new();
    for f in native.faces() {
        let targets = shell
            .faces()
            .iter()
            .filter_map(|q| match q {
                StepShellFace::Nurbs(n) if n.surface() == f.region.surface() => Some(n),
                _ => None,
            })
            .collect::<Vec<_>>();
        let [target] = targets.as_slice() else {
            return Err(invalid(id));
        };
        if target.same_sense() != (ring_ccw(f)? != f.reversed)
            || !target.domain().holes().is_empty()
            || target.domain().outer().curves().len() != 4
        {
            return Err(invalid(target.id()));
        }
        insert(&mut faces, f.id, target.id())?;
        for (arc, c) in f.arcs.iter().zip(&f.region.loops()[0]) {
            let expected = if f.reversed {
                c.reversed_bezier()?
            } else {
                c.clone()
            };
            let matches = target
                .domain()
                .outer()
                .curves()
                .iter()
                .enumerate()
                .filter(|(_, q)| **q == expected)
                .map(|(i, _)| i)
                .collect::<Vec<_>>();
            let [i] = matches.as_slice() else {
                return Err(invalid(target.id()));
            };
            let edge_id = target.trim_arc_edge(0, *i)?;
            insert(&mut edges, arc.edge_id, edge_id)?;
            let e = shell.edge(edge_id).ok_or(invalid(edge_id))?;
            let u = e
                .uses()
                .iter()
                .find(|u| u.face_id() == target.id())
                .ok_or(invalid(edge_id))?;
            let vv = if f.reversed {
                [u.vertices()[1], u.vertices()[0]]
            } else {
                u.vertices()
            };
            for (a, b) in arc.vertices.into_iter().zip(vv) {
                insert(&mut vertices, a, b)?;
            }
            let e = file.edge(edge_id)?;
            // This explicit profile stores canonical lower-edge traversal.
            if e.vertices() != vv || e.parameters() != [0., 1.] {
                return Err(invalid(edge_id));
            }
            let args = file.entity(e.curve_id())?.simple("SURFACE_CURVE", 4)?;
            let ids = list(&args[2], e.curve_id())?;
            if ids.len() != 2 {
                return Err(invalid(edge_id));
            }
            let mut pc_id = None;
            for pc in ids {
                let pc = reference(pc, e.curve_id())?;
                let p = file.nurbs_pcurve(pc, edge_id)?;
                if p.surface_id() == target.surface_id()
                    && (p.curve() != c
                        || p.position_bound_mm() > 1e-8
                        || pc_id.replace(pc).is_some())
                {
                    return Err(invalid(pc));
                }
            }
            pcurves.insert((f.id, arc.edge_id), pc_id.ok_or(invalid(edge_id))?);
            if f.id == 1 {
                let expected = edge_curve(f.region.surface(), c)?;
                let actual = file.curve(reference(&args[1], e.curve_id())?)?;
                if actual != expected {
                    return Err(invalid(edge_id));
                }
                for (v, p) in vv
                    .into_iter()
                    .zip([expected.poles()[0], expected.poles()[8]])
                {
                    if shell.vertex(v).map(|q| q.point()) != Some(p) {
                        return Err(invalid(v));
                    }
                }
            }
        }
    }
    if !bijective(&faces, 2)
        || !bijective(&edges, 4)
        || !bijective(&vertices, 4)
        || pcurves.len() != 8
        || pcurves.values().collect::<BTreeSet<_>>().len() != 8
    {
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
    /// Independently reconstruct the actual two-face ellipse lens using
    /// caller-supplied conic parameters, validating the entire exact
    /// height-difference polynomial of the original STEP supports. A
    /// schema label, supplied spec or approximate edge alone is no proof.
    pub fn graph_ellipse_lens_solid(
        &self,
        id: u64,
        axes: [usize; 3],
        spec: GraphEllipseSpec,
    ) -> Result<GraphEllipseLensStepImport, StepError> {
        if self.schema() != Schema::Ap242 || self.length_scale_mm()? != 1. {
            return Err(invalid(id));
        }
        self.validate_dependencies(id)?;
        let a = self.entity(id)?.simple("MANIFOLD_SOLID_BREP", 2)?;
        name(&a[0], id)?;
        let shell = self.topological_shell(reference(&a[1], id)?)?;
        if !shell.is_closed()
            || (
                shell.faces().len(),
                shell.edges().len(),
                shell.vertices().len(),
                shell.euler_characteristic(),
                shell.genus(),
            ) != (2, 4, 4, 2, 0)
        {
            return Err(invalid(id));
        }
        let [StepShellFace::Nurbs(a), StepShellFace::Nurbs(b)] = shell.faces() else {
            return Err(invalid(id));
        };
        let positive = GraphEllipseSpec {
            height_scale_mm: spec.height_scale_mm.abs(),
            ..spec
        };
        let solid = build_ellipse_graph_lens(
            a.surface(),
            b.surface(),
            [a.id(), b.id()],
            axes,
            positive,
            1e-6,
        )
        .or_else(|_| {
            build_ellipse_graph_lens(
                b.surface(),
                a.surface(),
                [b.id(), a.id()],
                axes,
                positive,
                1e-6,
            )
        })
        .map_err(|_| invalid(id))?;
        let maps = match_shell(self, id, &shell, solid.shell())?;
        Ok(GraphEllipseLensStepImport {
            solid,
            faces: maps.faces,
            edges: maps.edges,
            vertices: maps.vertices,
            pcurves: maps.pcurves,
        })
    }
}

/// Produce the original two supports and four exact rational UV arcs per
/// face, paired to true degree-eight composed rational XYZ edge geometry.
/// Reimport and independently re-certify the native enclosed manifold.
pub fn export_graph_ellipse_lens(
    solid: &EmbeddedEllipseGraphLens,
    spec: GraphEllipseSpec,
) -> Result<GraphEllipseLensStepExport, StepError> {
    let exchange = write_graph_shell(solid.shell(), "ellipse-lens")?;
    let f = StepFile::parse(&exchange.text)?;
    let r = f.graph_ellipse_lens_solid(exchange.solid_id, solid.projection_axes(), spec)?;
    if r.solid.volume_bounds_mm3() != solid.volume_bounds_mm3() {
        return Err(Error::ConstraintViolation.into());
    }
    for native in solid.shell().faces() {
        let imported = r
            .solid
            .shell()
            .faces()
            .iter()
            .find(|f| r.faces[&f.id] == exchange.faces[&native.id])
            .ok_or(Error::ConstraintViolation)?;
        if imported.region != native.region || imported.reversed != native.reversed {
            return Err(Error::ConstraintViolation.into());
        }
    }
    let step_faces = [
        exchange.faces[&solid.lower_face_id()],
        exchange.faces[&solid.upper_face_id()],
    ];
    Ok(GraphEllipseLensStepExport {
        exchange,
        source_faces: [solid.lower_source(), solid.upper_source()],
        step_faces,
        spec,
    })
}
