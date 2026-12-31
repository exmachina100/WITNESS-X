//! Cross-perimeter rectangular cap contact on immutable original supports.
//! Exact coordinate intervals classify overlap. Grid cells are only trim
//! remainders of the two original supports, not reconstructed solid faces.
use super::*;

type Node = [usize; 2];
type Rectangle = [[usize; 2]; 2];

struct Grid {
    axes: [usize; 2],
    plane: usize,
    level: f64,
    coords: [Vec<f64>; 2],
    rects: [Rectangle; 2],
}

impl Grid {
    fn build(faces: [&NativeSewFace; 2], charts: [Chart; 2], tolerance: f64) -> Option<Self> {
        if !charts[0].same_plane(charts[1])
            || !whole_rectangle(faces[0], charts[0])
            || !whole_rectangle(faces[1], charts[1])
        {
            return None;
        }
        let plane = charts[0].plane;
        let level = charts[0].origin[plane];
        let mut axes = charts[0].coordinates;
        axes.sort_unstable();
        let bounds: [[[f64; 2]; 2]; 2] = faces.map(|f| {
            axes.map(|k| {
                f.region
                    .surface()
                    .poles()
                    .iter()
                    .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], p| {
                        [lo.min(p[k]), hi.max(p[k])]
                    })
            })
        });
        let coords = [0, 1].map(|k| {
            let mut c = vec![
                bounds[0][k][0],
                bounds[0][k][1],
                bounds[1][k][0],
                bounds[1][k][1],
            ];
            c.sort_by(f64::total_cmp);
            c.dedup_by(|a, b| *a == *b);
            c
        });
        // Distinct almost-coincident levels are not silently snapped. This
        // also avoids creating tiny cells below the existing sewing budget.
        let scale = coords
            .iter()
            .flatten()
            .copied()
            .chain([level])
            .fold(1.0_f64, |a, x| a.max(x.abs()));
        let margin = tolerance + 128. * f64::EPSILON * scale;
        if coords
            .iter()
            .any(|c| c.windows(2).any(|w| w[1] - w[0] <= margin))
        {
            return None;
        }
        let find = |k: usize, value: f64| coords[k].iter().position(|&x| x == value);
        let mut rects = [[[0; 2]; 2]; 2];
        for (operand, rect) in rects.iter_mut().enumerate() {
            for (k, span) in rect.iter_mut().enumerate() {
                *span = [
                    find(k, bounds[operand][k][0])?,
                    find(k, bounds[operand][k][1])?,
                ];
            }
        }
        if (0..2).any(|k| rects[0][k][1].min(rects[1][k][1]) <= rects[0][k][0].max(rects[1][k][0]))
        {
            return None;
        }
        Some(Self {
            axes,
            plane,
            level,
            coords,
            rects,
        })
    }

    fn node(&self, p: Point) -> Option<Node> {
        if p[self.plane] != self.level {
            return None;
        }
        Some([
            self.coords[0].iter().position(|&x| x == p[self.axes[0]])?,
            self.coords[1].iter().position(|&x| x == p[self.axes[1]])?,
        ])
    }

    fn world(&self, node: Node) -> Point {
        let mut p = [self.level; 3];
        for (k, i) in node.into_iter().enumerate() {
            p[self.axes[k]] = self.coords[k][i];
        }
        p
    }

    fn cells(&self, operand: usize) -> Vec<[Node; 4]> {
        let own = self.rects[operand];
        let other = self.rects[1 - operand];
        let mut cells = Vec::new();
        for i in own[0][0]..own[0][1] {
            for j in own[1][0]..own[1][1] {
                if (other[0][0]..other[0][1]).contains(&i)
                    && (other[1][0]..other[1][1]).contains(&j)
                {
                    continue; // the actual shared interface is interior
                }
                cells.push([[i, j], [i + 1, j], [i + 1, j + 1], [i, j + 1]]);
            }
        }
        cells
    }

    fn edge_nodes(&self, a: Node, b: Node) -> Option<(usize, Vec<Node>)> {
        let k = (0..2).find(|&k| a[k] != b[k])?;
        if a[1 - k] != b[1 - k] {
            return None;
        }
        let mut nodes: Vec<Node> = (a[k].min(b[k])..=a[k].max(b[k]))
            .map(|i| {
                let mut n = a;
                n[k] = i;
                n
            })
            .collect();
        if a[k] > b[k] {
            nodes.reverse();
        }
        Some((k, nodes))
    }
}

#[derive(Clone, Copy, Eq, PartialEq, Ord, PartialOrd)]
enum Vertex {
    Plane(Node),
    Original(usize, u64),
}

#[derive(Clone, Copy, Eq, PartialEq, Ord, PartialOrd)]
enum Edge {
    Plane([Node; 2]),
    Original(usize, u64),
}

#[derive(Default)]
struct Names {
    vertices: BTreeMap<Vertex, u64>,
    edges: BTreeMap<Edge, u64>,
}

impl Names {
    fn arc(&mut self, key: Edge, vertices: [Vertex; 2]) -> NativeSewArc {
        let id = self.edges.len() as u64 + 1;
        let edge_id = *self.edges.entry(key).or_insert(id);
        NativeSewArc {
            edge_id,
            vertices: vertices.map(|v| {
                let id = self.vertices.len() as u64 + 1;
                *self.vertices.entry(v).or_insert(id)
            }),
        }
    }

    fn plane_arc(&mut self, a: Node, b: Node) -> NativeSewArc {
        let mut key = [a, b];
        key.sort_unstable();
        self.arc(Edge::Plane(key), [Vertex::Plane(a), Vertex::Plane(b)])
    }
}

struct CapNames {
    vertices: BTreeMap<u64, Node>,
    edges: BTreeSet<u64>,
}

fn corner(surface: &crate::nurbs::Surface, uv: [f64; 2]) -> Option<usize> {
    let domain = [surface.axes().0.domain(), surface.axes().1.domain()];
    let counts = [surface.axes().0.pole_count(), surface.axes().1.pole_count()];
    let index = |k: usize| {
        if uv[k] == domain[k][0] {
            Some(0)
        } else if uv[k] == domain[k][1] {
            Some(counts[k] - 1)
        } else {
            None
        }
    };
    Some(index(0)? + counts[0] * index(1)?)
}

impl CapNames {
    fn from_face(face: &NativeSewFace, grid: &Grid) -> Option<Self> {
        let mut vertices = BTreeMap::new();
        let mut edges = BTreeSet::new();
        let surface = face.region.surface();
        for (arc, curve) in face.arcs.iter().zip(face.region.loops()[0].iter()) {
            if !edges.insert(arc.edge_id) || curve.weights() != [1., 1.] {
                return None;
            }
            for (uv, id) in curve.poles().iter().zip(arc.vertices) {
                let node = grid.node(surface.poles()[corner(surface, *uv)?])?;
                if vertices.insert(id, node).is_some_and(|old| old != node) {
                    return None;
                }
            }
        }
        Some(Self { vertices, edges })
    }

    fn vertex(&self, operand: usize, id: u64) -> Vertex {
        self.vertices
            .get(&id)
            .map_or(Vertex::Original(operand, id), |&g| Vertex::Plane(g))
    }
}

/// Verify that the old side pcurve reaches exactly the cap's original
/// world corners, and the surface's corresponding domain edge is
/// affine in its varying native coordinate (degree 1, two equal-weight
/// boundary poles). No root search, proximity snap, or refitted surface.
fn split_cap_arc(
    surface: &crate::nurbs::Surface,
    curve: &UvCurve,
    ends: [Node; 2],
    grid: &Grid,
) -> R<Option<(Vec<UvCurve>, Vec<Node>)>> {
    if curve.axis().degree() != 1 || curve.poles().len() != 2 || curve.weights() != [1., 1.] {
        return Ok(None);
    }
    let endpoints = [curve.poles()[0], curve.poles()[1]];
    let Some(k) = (0..2).find(|&k| endpoints[0][k] != endpoints[1][k]) else {
        return Ok(None);
    };
    let axis = [surface.axes().0, surface.axes().1][k];
    if axis.degree() != 1 || axis.pole_count() != 2 || endpoints[0][1 - k] != endpoints[1][1 - k] {
        return Ok(None);
    }
    let [Some(i), Some(j)] = endpoints.map(|p| corner(surface, p)) else {
        return Ok(None);
    };
    if surface.weights()[i] != surface.weights()[j]
        || surface.poles()[i] != grid.world(ends[0])
        || surface.poles()[j] != grid.world(ends[1])
    {
        return Ok(None);
    }
    let Some((world_axis, nodes)) = grid.edge_nodes(ends[0], ends[1]) else {
        return Ok(None);
    };
    let physical = &grid.coords[world_axis];
    let start = physical[ends[0][world_axis]];
    let finish = physical[ends[1][world_axis]];
    let mut uv = Vec::new();
    for &node in &nodes {
        let p = if node == ends[0] {
            endpoints[0]
        } else if node == ends[1] {
            endpoints[1]
        } else {
            let t = (physical[node[world_axis]] - start) / (finish - start);
            if !t.is_finite() || !(0. < t && t < 1.) {
                return Ok(None);
            }
            let mut p = endpoints[0];
            p[k] += t * (endpoints[1][k] - endpoints[0][k]);
            if !(endpoints[0][k].min(endpoints[1][k]) < p[k]
                && p[k] < endpoints[0][k].max(endpoints[1][k]))
            {
                return Ok(None);
            }
            p
        };
        uv.push(p);
    }
    let segments = uv
        .windows(2)
        .map(|pair| UvCurve::new(curve.axis().clone(), pair.to_vec(), vec![1.; 2]))
        .collect::<Result<_, _>>()?;
    Ok(Some((segments, nodes)))
}

fn side_face(
    face: &NativeSewFace,
    operand: usize,
    cap: &CapNames,
    grid: &Grid,
    names: &mut Names,
) -> R<Option<NativeSewFace>> {
    let mut rings = Vec::new();
    let mut arcs = Vec::new();
    let mut offset = 0;
    let mut changed = false;
    for ring in face.region.loops() {
        let mut curves = Vec::new();
        for (i, c) in ring.iter().enumerate() {
            let arc = face.arcs[offset + i];
            if cap.edges.contains(&arc.edge_id) {
                let [Some(a), Some(b)] = arc.vertices.map(|v| cap.vertices.get(&v).copied()) else {
                    return Ok(None);
                };
                let Some((split, nodes)) = split_cap_arc(face.region.surface(), c, [a, b], grid)?
                else {
                    return Ok(None);
                };
                changed |= split.len() > 1;
                curves.extend(split);
                for pair in nodes.windows(2) {
                    arcs.push(names.plane_arc(pair[0], pair[1]));
                }
            } else {
                curves.push(c.clone());
                arcs.push(names.arc(
                    Edge::Original(operand, arc.edge_id),
                    arc.vertices.map(|v| cap.vertex(operand, v)),
                ));
            }
        }
        rings.push(curves);
        offset += ring.len();
    }
    let mut result = face.clone();
    if changed {
        let outer = rings.remove(0);
        result.region = FreeTrimRegion::new(face.region.surface().clone(), outer, rings)?;
    }
    result.arcs = arcs;
    Ok(Some(result))
}

fn cap_parameter(surface: &crate::nurbs::Surface, chart: Chart, world: Point) -> Option<[f64; 2]> {
    let p = surface.poles();
    let mut uv = chart.parameter(world);
    for k in 0..2 {
        let a = chart.coordinates[k];
        let [lo, hi] = chart.domain[k];
        // Preserve exact original parameter endpoint if that physical
        // level is a domain edge, despite affine arithmetic roundoff.
        if world[a] == p[0][a] {
            uv[k] = lo;
        } else if world[a] == p[if k == 0 { 1 } else { 2 }][a] {
            uv[k] = hi;
        } else if !(lo < uv[k] && uv[k] < hi) {
            return None;
        }
    }
    Some(uv)
}

fn cap_cell(
    face: &NativeSewFace,
    chart: Chart,
    mut nodes: [Node; 4],
    grid: &Grid,
    names: &mut Names,
) -> R<Option<NativeSewFace>> {
    let ccw = face.region.ring_areas()?[0] > 0.;
    if ccw != chart.positive {
        nodes.reverse();
    }
    let mut uv = Vec::new();
    for n in nodes {
        let Some(p) = cap_parameter(face.region.surface(), chart, grid.world(n)) else {
            return Ok(None);
        };
        uv.push(p);
    }
    let axis = crate::nurbs::Axis::new(1, vec![0., 0., 1., 1.])?;
    let mut ring = Vec::new();
    let mut arcs = Vec::new();
    for i in 0..4 {
        let j = (i + 1) % 4;
        ring.push(UvCurve::new(axis.clone(), vec![uv[i], uv[j]], vec![1.; 2])?);
        arcs.push(names.plane_arc(nodes[i], nodes[j]));
    }
    Ok(Some(NativeSewFace {
        id: face.id,
        region: FreeTrimRegion::new(face.region.surface().clone(), ring, vec![])?,
        reversed: face.reversed,
        arcs,
    }))
}

fn build(
    bodies: [&NativeHoledTrimShell; 2],
    caps: [usize; 2],
    charts: [Chart; 2],
    grid: Grid,
    tolerance: f64,
) -> R<Option<NativeSolid>> {
    let cap_faces = [0, 1].map(|k| &bodies[k].faces()[caps[k]]);
    let [Some(a), Some(b)] = cap_faces.map(|f| CapNames::from_face(f, &grid)) else {
        return Ok(None);
    };
    let cap_names = [a, b];
    let mut names = Names::default();
    let mut faces = Vec::new();
    let mut sources = BTreeMap::new();
    let mut append = |mut f: NativeSewFace, operand, source_id| {
        f.id = faces.len() as u64 + 1;
        sources.insert(
            f.id,
            NativeBooleanSourceFace {
                operand,
                face_id: source_id,
            },
        );
        faces.push(f);
    };
    for operand in 0..2 {
        for (i, f) in bodies[operand].faces().iter().enumerate() {
            if i == caps[operand] {
                for cell in grid.cells(operand) {
                    let Some(g) = cap_cell(f, charts[operand], cell, &grid, &mut names)? else {
                        return Ok(None);
                    };
                    append(g, operand, f.id);
                }
            } else {
                let Some(g) = side_face(f, operand, &cap_names[operand], &grid, &mut names)? else {
                    return Ok(None);
                };
                append(g, operand, f.id);
            }
        }
    }
    let shell = sew_closed_native_boolean_region_shell(&faces, tolerance)
        .map_err(ShellBooleanError::Sewing)?;
    NativeSolid::new(vec![(shell, sources)]).map(Some)
}

pub(super) fn union(
    a: &NativeHoledTrimShell,
    b: &NativeHoledTrimShell,
    tolerance: f64,
) -> R<Option<NativeSolid>> {
    for (i, fa) in a.faces().iter().enumerate() {
        let Some(ca) = Chart::from_face(fa) else {
            continue;
        };
        for (j, fb) in b.faces().iter().enumerate() {
            let Some(cb) = Chart::from_face(fb) else {
                continue;
            };
            let Some(grid) = Grid::build([fa, fb], [ca, cb], tolerance) else {
                continue;
            };
            let k = grid.plane;
            let h = grid.level;
            let normal = |f: &NativeSewFace, c: Chart| -> R<bool> {
                Ok((c.positive == (f.region.ring_areas()?[0] > 0.)) != f.reversed)
            };
            if normal(fa, ca)? == normal(fb, cb)?
                || !((one_side(a, i, k, h, false) && one_side(b, j, k, h, true))
                    || (one_side(a, i, k, h, true) && one_side(b, j, k, h, false)))
            {
                continue;
            }
            let va = positive(a, 0, tolerance)?.volume_mm3;
            let vb = positive(b, 1, tolerance)?.volume_mm3;
            if let Some(solid) = build([a, b], [i, j], [ca, cb], grid, tolerance)? {
                let v = solid.measure().volume_mm3;
                if !v.is_finite() || (v - va - vb).abs() > 1e-6 * va.max(vb) {
                    return Err(ShellBooleanError::InconsistentVolume { volume_mm3: v });
                }
                return Ok(Some(solid));
            }
        }
    }
    Ok(None)
}
