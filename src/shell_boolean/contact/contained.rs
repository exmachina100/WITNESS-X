//! Strictly contained planar contact with a genuine native trimmed remainder.
//! Positive-weight original side supports are certified by the same exact
//! halfspace/zero-row proof as the full-cap contact lane.
use super::*;
use crate::trim::{FreeTrimRegion, UvCurve};

mod crossed;
mod polygon;

/// A regular coordinate-aligned affine chart; different native parameter
/// intervals, translations, extents and axis permutations are supported.
#[derive(Clone, Copy)]
struct Chart {
    origin: Point,
    coordinates: [usize; 2],
    world_span: [f64; 2],
    domain: [[f64; 2]; 2],
    plane: usize,
    positive: bool,
}

impl Chart {
    fn from_face(face: &NativeSewFace) -> Option<Self> {
        let s = face.region.surface();
        if s.axes().0.degree() != 1 || s.axes().1.degree() != 1 || s.weights() != [1.; 4] {
            return None;
        }
        let [p, u, v, uv] = *<&[Point; 4]>::try_from(s.poles()).ok()?;
        let direction = |q: Point| {
            let coords = (0..3).filter(|&k| p[k] != q[k]).collect::<Vec<_>>();
            if let [k] = coords.as_slice() {
                Some(*k)
            } else {
                None
            }
        };
        let coordinates = [direction(u)?, direction(v)?];
        if coordinates[0] == coordinates[1] {
            return None;
        }
        let plane = (0..3).find(|k| !coordinates.contains(k))?;
        // Exact equality of fourth corner, not an affine fit.
        if uv[plane] != p[plane]
            || uv[coordinates[0]] != u[coordinates[0]]
            || uv[coordinates[1]] != v[coordinates[1]]
        {
            return None;
        }
        let world_span = [
            u[coordinates[0]] - p[coordinates[0]],
            v[coordinates[1]] - p[coordinates[1]],
        ];
        if world_span.iter().any(|x| !x.is_finite() || *x == 0.) {
            return None;
        }
        let positive = (coordinates[0] < coordinates[1])
            == (world_span[0].is_sign_positive() == world_span[1].is_sign_positive());
        Some(Self {
            origin: p,
            coordinates,
            world_span,
            domain: [s.axes().0.domain(), s.axes().1.domain()],
            plane,
            positive,
        })
    }

    fn world(self, uv: [f64; 2]) -> Point {
        let mut p = self.origin;
        for (i, [lo, hi]) in self.domain.into_iter().enumerate() {
            let k = self.coordinates[i];
            p[k] += self.world_span[i] * ((uv[i] - lo) / (hi - lo));
        }
        p
    }

    fn parameter(self, p: Point) -> [f64; 2] {
        std::array::from_fn(|i| {
            let [lo, hi] = self.domain[i];
            lo + ((p[self.coordinates[i]] - self.origin[self.coordinates[i]]) / self.world_span[i])
                * (hi - lo)
        })
    }

    fn same_plane(self, b: Self) -> bool {
        self.plane == b.plane && self.origin[self.plane] == b.origin[b.plane]
    }

    /// Conservative strict world interior guard. The minimum margin
    /// includes the requested model-space seam budget and a scale-based
    /// floating-point allowance for the affine chart transforms.
    fn strictly_contains(self, p: Point, other: Self, tolerance: f64) -> bool {
        let scale = self
            .origin
            .into_iter()
            .chain(other.origin)
            .chain(self.world_span)
            .chain(other.world_span)
            .chain(p)
            .fold(1.0_f64, |a, v| a.max(v.abs()));
        let margin = tolerance + 128. * f64::EPSILON * scale;
        self.coordinates.iter().enumerate().all(|(i, &k)| {
            let a = self.origin[k];
            let b = a + self.world_span[i];
            p[k] - a.min(b) > margin && a.max(b) - p[k] > margin
        })
    }
}

/// The containing cap is the whole original rectangular domain, with
/// exactly one complete straight boundary arc per side; no unproved
/// overlap or holes in this cap are admitted.
fn whole_rectangle(face: &NativeSewFace, chart: Chart) -> bool {
    let [ring] = face.region.loops() else {
        return false;
    };
    if ring.len() != 4 {
        return false;
    }
    let mut sides = BTreeSet::new();
    for c in ring {
        if c.axis().degree() != 1 || c.poles().len() != 2 {
            return false;
        }
        let p = c.poles()[0];
        let q = c.poles()[1];
        let Some(key) = (0..2).find_map(|axis| {
            let other = 1 - axis;
            (0..2).find_map(|side| {
                let k = chart.domain[axis][side];
                (p[axis] == k
                    && q[axis] == k
                    && ((p[other] == chart.domain[other][0] && q[other] == chart.domain[other][1])
                        || (q[other] == chart.domain[other][0]
                            && p[other] == chart.domain[other][1])))
                    .then_some((axis, side))
            })
        }) else {
            return false;
        };
        if !sides.insert(key) {
            return false;
        }
    }
    sides.len() == 4
}

struct Partition {
    region: FreeTrimRegion,
    hole_arcs: Vec<NativeSewArc>,
}

/// Map complete original rational trim arcs to the larger original
/// support. The strict hull margin certifies containment of the full
/// rational boundary, not only sampled points; the free-region
/// constructor independently verifies ring arrangement and nesting.
/// Sewing subsequently certifies the whole paired world-space lift.
fn partition(
    outer: &NativeSewFace,
    inner: &NativeSewFace,
    big: Chart,
    small: Chart,
    tolerance: f64,
) -> R<Option<Partition>> {
    if !big.same_plane(small) || !whole_rectangle(outer, big) {
        return Ok(None);
    }
    let [outline] = inner.region.loops() else {
        return Ok(None);
    };
    // Chart parity is relative to increasing world-coordinate order.
    let big_ccw = outer.region.ring_areas()?[0] > 0.;
    let small_ccw = inner.region.ring_areas()?[0] > 0.;
    let big_outward = (big.positive == big_ccw) != outer.reversed;
    let small_outward = (small.positive == small_ccw) != inner.reversed;
    if big_outward == small_outward {
        return Ok(None);
    }
    let mut hole = Vec::new();
    for c in outline {
        let world: Vec<_> = c.poles().iter().map(|&p| small.world(p)).collect();
        if world
            .iter()
            .any(|&p| !big.strictly_contains(p, small, tolerance))
        {
            return Ok(None);
        }
        let uv = world.into_iter().map(|p| big.parameter(p)).collect();
        hole.push(UvCurve::new(c.axis().clone(), uv, c.weights().to_vec())?);
    }
    let mapped_ccw = (small.positive == big.positive) == small_ccw;
    let mut hole_arcs = inner.arcs.clone();
    if mapped_ccw == big_ccw {
        hole = hole
            .iter()
            .rev()
            .map(UvCurve::reversed_bezier)
            .collect::<Result<_, _>>()?;
        hole_arcs.reverse();
        for arc in &mut hole_arcs {
            arc.vertices.swap(0, 1);
        }
    }
    let region = FreeTrimRegion::new(
        outer.region.surface().clone(),
        outer.region.loops()[0].clone(),
        vec![hole],
    )?;
    Ok(Some(Partition { region, hole_arcs }))
}

fn remap(
    arc: &mut NativeSewArc,
    operand: usize,
    edges: &mut BTreeMap<(usize, u64), u64>,
    vertices: &mut BTreeMap<(usize, u64), u64>,
) {
    arc.edge_id = allocate(edges, (operand, arc.edge_id));
    arc.vertices = arc.vertices.map(|v| allocate(vertices, (operand, v)));
}

fn sew_partition(
    bodies: [&NativeHoledTrimShell; 2],
    caps: [usize; 2],
    outer: usize,
    p: Partition,
    tolerance: f64,
) -> R<NativeSolid> {
    let inner = 1 - outer;
    let mut edges = BTreeMap::new();
    let mut vertices = BTreeMap::new();
    let mut faces = Vec::new();
    let mut sources = BTreeMap::new();
    for (operand, shell) in bodies.into_iter().enumerate() {
        for (i, f) in shell.faces().iter().enumerate() {
            if operand == inner && i == caps[inner] {
                continue;
            }
            let mut generated = f.clone();
            generated.id = faces.len() as u64 + 1;
            for arc in &mut generated.arcs {
                remap(arc, operand, &mut edges, &mut vertices);
            }
            if operand == outer && i == caps[outer] {
                generated.region = p.region.clone();
                generated.arcs.extend(p.hole_arcs.iter().map(|a| {
                    let mut arc = *a;
                    remap(&mut arc, inner, &mut edges, &mut vertices);
                    arc
                }));
            }
            sources.insert(
                generated.id,
                NativeBooleanSourceFace {
                    operand,
                    face_id: f.id,
                },
            );
            faces.push(generated);
        }
    }
    let shell = sew_closed_native_boolean_region_shell(&faces, tolerance)
        .map_err(ShellBooleanError::Sewing)?;
    NativeSolid::new(vec![(shell, sources)])
}

/// Bounded partial-cap union: prefer a single containing-cap hole, then
/// use the certified cross-perimeter rectangular or convex polygon partition.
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
            if !ca.same_plane(cb) {
                continue;
            }
            let k = ca.plane;
            let h = ca.origin[k];
            if !((one_side(a, i, k, h, false) && one_side(b, j, k, h, true))
                || (one_side(a, i, k, h, true) && one_side(b, j, k, h, false)))
            {
                continue;
            }
            let caps = [i, j];
            let bodies = [a, b];
            let cap_faces = [fa, fb];
            let charts = [ca, cb];
            for outer in 0..2 {
                let inner = 1 - outer;
                let Some(p) = partition(
                    cap_faces[outer],
                    cap_faces[inner],
                    charts[outer],
                    charts[inner],
                    tolerance,
                )?
                else {
                    continue;
                };
                let va = positive(a, 0, tolerance)?.volume_mm3;
                let vb = positive(b, 1, tolerance)?.volume_mm3;
                let out = sew_partition(bodies, caps, outer, p, tolerance)?;
                let v = out.measure().volume_mm3;
                if !v.is_finite() || (v - va - vb).abs() > 1e-6 * va.max(vb) {
                    return Err(ShellBooleanError::InconsistentVolume { volume_mm3: v });
                }
                return Ok(Some(out));
            }
        }
    }
    if let Some(solid) = crossed::union(a, b, tolerance)? {
        return Ok(Some(solid));
    }
    polygon::union(a, b, tolerance)
}
