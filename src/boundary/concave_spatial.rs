//! Conservative non-star-shaped spatial closure by disjoint curved
//! triangle regions. Exact boundary arcs use a disjoint convex-hull
//! partition proof, including admitted outward-bowed curved boundaries.
//! No refit or overlap guessing.
use super::{fill_spatial_boundary_curves, PlaneFrame, SpatialClosure, SpatialFillError};
use crate::{
    nurbs::{Axis, IsoCurve, Surface},
    refine::{split_surface, Direction},
    Error, Point,
};
use std::collections::BTreeMap;

mod hulls;
use hulls::{HullPoint, HullRegion};

const MAX_ARCS: usize = 32;
const MAX_PATCHES: usize = 256;
// Express orientation tests in a translated, uniformly scaled UV frame.
const EPS: f64 = 1e-10;
const GAP_MM: f64 = 1e-8;
type Uv = [f64; 2];

#[derive(Clone, Debug, PartialEq)]
pub enum ConcaveSpatialFillError {
    InvalidInput,
    OpenLoop {
        source_curve: usize,
        gap_mm: f64,
    },
    ProjectionNotSimple {
        edge_a: usize,
        edge_b: usize,
    },
    EarUnresolved {
        remaining_vertices: usize,
    },
    /// Signed side determinant in the normalized projected frame;
    /// sufficiently positive is interior. Near-line uncertainty refuses.
    ArcOutsideTriangle {
        source_curve: usize,
        source_range: [f64; 2],
        triangle: [usize; 3],
        normalized_side: f64,
    },
    /// Pairwise convex hull separation could not be proved. This is
    /// not a claim that actual curved surfaces necessarily intersect.
    RegionHullUnresolved {
        first_region: usize,
        second_region: usize,
        shared_vertices: usize,
        best_normalized_margin: Option<f64>,
    },
    Geometry(Error),
    RegionUnresolved {
        vertices: [usize; 3],
        cause: SpatialFillError,
    },
    PatchBudget {
        patches: usize,
    },
    BoundaryResidual {
        source_curve: usize,
        source_range: [f64; 2],
        gap_mm: f64,
    },
    DiagonalResidual {
        vertices: [usize; 2],
        gap_mm: f64,
    },
}
impl From<Error> for ConcaveSpatialFillError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl std::fmt::Display for ConcaveSpatialFillError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "concave spatial boundary closure: {self:?}")
    }
}
impl std::error::Error for ConcaveSpatialFillError {}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SpatialRegionEdge {
    /// Local closure ring source index maps to this original curve and
    /// native arc interval. Ring subdivisions retain that native domain.
    Boundary {
        source_curve: usize,
        source_range: [f64; 2],
    },
    /// Directed original endpoint indices of a straight, shared 3D seam.
    /// Its native parameter [0,1] travels from the first vertex to the second.
    Diagonal { vertices: [usize; 2] },
}

#[derive(Clone, Debug, PartialEq)]
pub struct ConcaveSpatialRegion {
    pub vertices: [usize; 3],
    pub edges: [SpatialRegionEdge; 3],
    pub closure: SpatialClosure,
}

#[derive(Clone, Debug, PartialEq)]
pub struct SpatialDiagonalReport {
    /// Canonical sorted endpoint indices.
    pub vertices: [usize; 2],
    /// Two [region index, local source-edge index] references.
    pub sides: [[usize; 2]; 2],
    pub max_gap_mm: f64,
    pub stations: usize,
}

#[derive(Clone, Debug, PartialEq)]
pub struct ConcaveSpatialClosure {
    pub arc_vertices_mm: Vec<Point>,
    pub regions: Vec<ConcaveSpatialRegion>,
    pub diagonals: Vec<SpatialDiagonalReport>,
    pub max_boundary_gap_mm: f64,
    pub max_diagonal_gap_mm: f64,
    /// Strict normalized projected margin when extended control-hull
    /// separation was needed. None for the original inside-ear proof or
    /// a single region, which has no other region to separate.
    pub minimum_hull_margin_normalized: Option<f64>,
}

fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
fn project(p: Point, frame: PlaneFrame) -> Uv {
    let d = std::array::from_fn(|k| p[k] - frame.origin_mm[k]);
    [dot(d, frame.u_direction), dot(d, frame.v_direction)]
}
fn cross(a: Uv, b: Uv, c: Uv) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}
fn separated(a: Uv, b: Uv, c: Uv, d: Uv) -> bool {
    if (0..2)
        .any(|k| a[k].max(b[k]) + EPS < c[k].min(d[k]) || c[k].max(d[k]) + EPS < a[k].min(b[k]))
    {
        return true;
    }
    let one_side = |x: f64, y: f64| (x > EPS && y > EPS) || (x < -EPS && y < -EPS);
    one_side(cross(a, b, c), cross(a, b, d)) || one_side(cross(c, d, a), cross(c, d, b))
}
struct Arc {
    source: usize,
    curve: IsoCurve,
}
fn exact_arcs(c: &IsoCurve) -> Result<Vec<IsoCurve>, Error> {
    let mut strip = Surface::new(
        c.axis().clone(),
        Axis::new(1, vec![0., 0., 1., 1.])?,
        c.poles().iter().chain(c.poles()).copied().collect(),
        c.weights().iter().chain(c.weights()).copied().collect(),
    )?;
    let row = |s: &Surface| {
        let a = s.axes().0;
        IsoCurve::new(
            a.clone(),
            s.poles()[..a.pole_count()].to_vec(),
            s.weights()[..a.pole_count()].to_vec(),
        )
    };
    let [a, b] = c.axis().domain();
    let mut knots = c
        .axis()
        .knots()
        .iter()
        .copied()
        .filter(|k| *k > a && *k < b)
        .collect::<Vec<_>>();
    knots.dedup();
    let mut out = Vec::new();
    for t in knots {
        let (left, right) = split_surface(&strip, Direction::U, t)?;
        out.push(row(&left)?);
        strip = right;
    }
    out.push(row(&strip)?);
    Ok(out)
}
fn ears(v: &[Uv]) -> Result<(Vec<[usize; 3]>, f64), ConcaveSpatialFillError> {
    let n = v.len();
    let mut sum = 0.;
    for i in 0..n {
        let j = (i + 1) % n;
        if (v[i][0] - v[j][0]).hypot(v[i][1] - v[j][1]) <= EPS {
            return Err(ConcaveSpatialFillError::ProjectionNotSimple {
                edge_a: i,
                edge_b: i,
            });
        }
        sum += cross([0., 0.], v[i], v[j]);
        for k in i + 1..n {
            let l = (k + 1) % n;
            if j == k || l == i {
                continue;
            }
            if !separated(v[i], v[j], v[k], v[l]) {
                return Err(ConcaveSpatialFillError::ProjectionNotSimple {
                    edge_a: i,
                    edge_b: k,
                });
            }
        }
    }
    if !sum.is_finite() || sum.abs() <= EPS {
        return Err(ConcaveSpatialFillError::EarUnresolved {
            remaining_vertices: n,
        });
    }
    let sign = sum.signum();
    let side = |a: usize, b: usize, c: usize| sign * cross(v[a], v[b], v[c]);
    let mut active: Vec<_> = (0..n).collect();
    let mut out = Vec::new();
    while active.len() > 3 {
        let m = active.len();
        let e = (0..m)
            .find(|&i| {
                let a = active[(i + m - 1) % m];
                let b = active[i];
                let c = active[(i + 1) % m];
                if side(a, b, c) <= EPS {
                    return false;
                }
                // All other active vertices must be provably outside.
                if active
                    .iter()
                    .copied()
                    .filter(|p| ![a, b, c].contains(p))
                    .any(|p| {
                        [side(a, b, p), side(b, c, p), side(c, a, p)]
                            .into_iter()
                            .all(|x| x >= -EPS)
                    })
                {
                    return false;
                }
                // The new diagonal must not contact any nonincident boundary.
                for j in 0..m {
                    let x = active[j];
                    let y = active[(j + 1) % m];
                    if [x, y].contains(&a) || [x, y].contains(&c) {
                        continue;
                    }
                    if !separated(v[a], v[c], v[x], v[y]) {
                        return false;
                    }
                }
                true
            })
            .ok_or(ConcaveSpatialFillError::EarUnresolved {
                remaining_vertices: m,
            })?;
        out.push([active[(e + m - 1) % m], active[e], active[(e + 1) % m]]);
        active.remove(e);
    }
    let end = [active[0], active[1], active[2]];
    if side(end[0], end[1], end[2]) <= EPS {
        return Err(ConcaveSpatialFillError::EarUnresolved {
            remaining_vertices: 3,
        });
    }
    out.push(end);
    Ok((out, sign))
}
fn evaluate(closure: &SpatialClosure, edge: usize, t: f64) -> Result<Point, Error> {
    let r = closure
        .ring
        .iter()
        .find(|r| {
            r.source_curve_index == edge && (r.source_range[0]..=r.source_range[1]).contains(&t)
        })
        .ok_or(Error::ConstraintViolation)?;
    Ok(r.patch.surface.jet_ordered(t, 0., 0)?[0][0])
}

/// Close one exactly closed native curve via its Bezier spans. The
/// endpoint polygon must admit disjoint ear triangulation; no inferred
/// arbitrary periodic loop decomposition beyond that contract.
pub fn fill_concave_spatial_closed_curve(
    curve: &IsoCurve,
    frame: PlaneFrame,
    inner_scale: f64,
) -> Result<ConcaveSpatialClosure, ConcaveSpatialFillError> {
    fill_concave_spatial_boundary_curves(std::slice::from_ref(curve), frame, inner_scale)
}

/// Ordered convex or concave spatial loop, whose curved projected
/// regions admit strict separation of their convex control hulls.
/// Every accepted curved arc retains exact native coefficients/parameters.
/// Each native region is individually radially admitted, and the
/// separate hulls prohibit projected overlap in real arithmetic.
/// Internal straight 3D diagonals are G0 joins; higher continuity across
/// regions is not guaranteed. Unproved overlapping/overhanging loops
/// refuse rather than silently fitting or filling a different boundary.
pub fn fill_concave_spatial_boundary_curves(
    curves: &[IsoCurve],
    frame: PlaneFrame,
    inner_scale: f64,
) -> Result<ConcaveSpatialClosure, ConcaveSpatialFillError> {
    if curves.is_empty()
        || curves.len() > MAX_ARCS
        || !(0. < inner_scale && inner_scale < 1.)
        || !frame
            .origin_mm
            .iter()
            .chain(&frame.u_direction)
            .chain(&frame.v_direction)
            .all(|x| x.is_finite())
        || (crate::norm(frame.u_direction) - 1.).abs() > 1e-12
        || (crate::norm(frame.v_direction) - 1.).abs() > 1e-12
        || dot(frame.u_direction, frame.v_direction).abs() > 1e-12
        || curves.iter().any(|c| c.axis().degree() > 6)
    {
        return Err(ConcaveSpatialFillError::InvalidInput);
    }
    let mut arcs = Vec::new();
    for (i, c) in curves.iter().enumerate() {
        let a = *c
            .poles()
            .last()
            .ok_or(ConcaveSpatialFillError::InvalidInput)?;
        let b = curves[(i + 1) % curves.len()].poles()[0];
        if a != b {
            return Err(ConcaveSpatialFillError::OpenLoop {
                source_curve: i,
                gap_mm: crate::distance(a, b),
            });
        }
        for curve in exact_arcs(c)? {
            arcs.push(Arc { source: i, curve });
            if arcs.len() > MAX_ARCS {
                return Err(ConcaveSpatialFillError::InvalidInput);
            }
        }
    }
    let n = arcs.len();
    if n < 3 {
        return Err(ConcaveSpatialFillError::InvalidInput);
    }
    // Exact native subdivision preserves endpoints, validated explicitly.
    for i in 0..n {
        if arcs[i].curve.poles().last() != arcs[(i + 1) % n].curve.poles().first() {
            return Err(ConcaveSpatialFillError::InvalidInput);
        }
    }
    let vertices: Vec<_> = arcs.iter().map(|a| a.curve.poles()[0]).collect();
    let uv: Vec<_> = vertices.iter().map(|&p| project(p, frame)).collect();
    let mut lo = [f64::INFINITY; 2];
    let mut hi = [f64::NEG_INFINITY; 2];
    for p in &uv {
        for k in 0..2 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let extent = (hi[0] - lo[0]).max(hi[1] - lo[1]);
    if !extent.is_finite() || extent <= GAP_MM {
        return Err(ConcaveSpatialFillError::InvalidInput);
    }
    let normalize = |p: Uv| std::array::from_fn(|k| (p[k] - lo[k]) / extent);
    let projected: Vec<_> = uv.iter().copied().map(normalize).collect();
    if projected.iter().flatten().any(|x| !x.is_finite()) {
        return Err(ConcaveSpatialFillError::InvalidInput);
    }
    let (triangles, sign) = ears(&projected)?;
    // Preserve the original inside-ear profile as a fast path. If
    // any projected arc bows outside its ear, prove separation of the
    // extended convex control hulls instead. The local radial map and
    // trimmed cap stay in the hull of those arc poles and the triangle
    // centroid (itself a convex combination of its vertices).
    let mut uses = vec![0; n];
    let mut contained = true;
    let mut hull_regions = Vec::new();
    for &t in &triangles {
        let mut points: Vec<_> = t
            .iter()
            .map(|&i| HullPoint {
                p: projected[i],
                vertex: Some(i),
            })
            .collect();
        for e in 0..3 {
            let a = t[e];
            let b = t[(e + 1) % 3];
            if b != (a + 1) % n {
                continue;
            }
            uses[a] += 1;
            let arc = &arcs[a];
            for &p in &arc.curve.poles()[1..arc.curve.poles().len() - 1] {
                let q = normalize(project(p, frame));
                if !q.iter().all(|x| x.is_finite()) {
                    return Err(ConcaveSpatialFillError::InvalidInput);
                }
                points.push(HullPoint { p: q, vertex: None });
                for side in 0..3 {
                    let d = sign * cross(projected[t[side]], projected[t[(side + 1) % 3]], q);
                    if !d.is_finite() || !(d > EPS || (side == e && d == 0.)) {
                        contained = false;
                    }
                }
            }
        }
        hull_regions.push(HullRegion {
            vertices: t,
            points,
        });
    }
    if uses.iter().any(|&count| count != 1) {
        return Err(ConcaveSpatialFillError::InvalidInput);
    }
    let minimum_hull_margin_normalized = if contained {
        None
    } else {
        hulls::certify(&hull_regions).map_err(|e| {
            ConcaveSpatialFillError::RegionHullUnresolved {
                first_region: e.first,
                second_region: e.second,
                shared_vertices: e.shared_vertices,
                best_normalized_margin: e.best_margin,
            }
        })?
    };
    let mut regions = Vec::new();
    let mut links: BTreeMap<[usize; 2], Vec<[usize; 2]>> = BTreeMap::new();
    let mut patches = 0;
    let mut max_boundary_gap_mm = 0.0_f64;
    for (r, t) in triangles.into_iter().enumerate() {
        let mut edges = Vec::new();
        let mut local = Vec::new();
        for e in 0..3 {
            let a = t[e];
            let b = t[(e + 1) % 3];
            if b == (a + 1) % n {
                local.push(arcs[a].curve.clone());
                edges.push(SpatialRegionEdge::Boundary {
                    source_curve: arcs[a].source,
                    source_range: arcs[a].curve.axis().domain(),
                });
            } else {
                local.push(IsoCurve::new(
                    Axis::new(1, vec![0., 0., 1., 1.])?,
                    vec![vertices[a], vertices[b]],
                    vec![1.; 2],
                )?);
                edges.push(SpatialRegionEdge::Diagonal { vertices: [a, b] });
                links.entry([a.min(b), a.max(b)]).or_default().push([r, e]);
            }
        }
        let center_uv = std::array::from_fn(|k| t.iter().map(|&i| uv[i][k] / 3.).sum());
        let closure = fill_spatial_boundary_curves(&local, frame, center_uv, inner_scale)
            .map_err(|cause| ConcaveSpatialFillError::RegionUnresolved { vertices: t, cause })?;
        patches += closure.ring.len() + 1;
        if patches > MAX_PATCHES {
            return Err(ConcaveSpatialFillError::PatchBudget { patches });
        }
        let edges: [SpatialRegionEdge; 3] = edges
            .try_into()
            .map_err(|_| ConcaveSpatialFillError::InvalidInput)?;
        // Independent native source eval, not the refined arc copy.
        for (e, edge) in edges.iter().enumerate() {
            let SpatialRegionEdge::Boundary {
                source_curve,
                source_range,
            } = *edge
            else {
                continue;
            };
            let [a, b] = source_range;
            for k in 0..=32 {
                let t = if k == 32 {
                    b
                } else {
                    a + (b - a) * k as f64 / 32.
                };
                let p = evaluate(&closure, e, t)?;
                let q = curves[source_curve].jet_ordered(t, 0)?[0];
                let gap = crate::distance(p, q);
                if !gap.is_finite() || gap > GAP_MM {
                    return Err(ConcaveSpatialFillError::BoundaryResidual {
                        source_curve,
                        source_range,
                        gap_mm: gap,
                    });
                }
                max_boundary_gap_mm = max_boundary_gap_mm.max(gap);
            }
        }
        regions.push(ConcaveSpatialRegion {
            vertices: t,
            edges,
            closure,
        });
    }
    let mut diagonals = Vec::new();
    let mut max_diagonal_gap_mm = 0.0_f64;
    for (vertices, sides) in links {
        let sides: [[usize; 2]; 2] = sides
            .try_into()
            .map_err(|_| ConcaveSpatialFillError::InvalidInput)?;
        let dirs = sides.map(|[r, e]| match regions[r].edges[e] {
            SpatialRegionEdge::Diagonal { vertices: a } => Ok(a),
            _ => Err(ConcaveSpatialFillError::InvalidInput),
        });
        let a = dirs[0].clone()?;
        let b = dirs[1].clone()?;
        if a != [b[1], b[0]] {
            return Err(ConcaveSpatialFillError::InvalidInput);
        }
        let mut max_gap_mm = 0.0_f64;
        for k in 0..=32 {
            let t = k as f64 / 32.;
            let [r, e] = sides[0];
            let x = evaluate(&regions[r].closure, e, t)?;
            let [r, e] = sides[1];
            let y = evaluate(&regions[r].closure, e, 1. - t)?;
            let gap = crate::distance(x, y);
            if !gap.is_finite() || gap > GAP_MM {
                return Err(ConcaveSpatialFillError::DiagonalResidual {
                    vertices,
                    gap_mm: gap,
                });
            }
            max_gap_mm = max_gap_mm.max(gap);
        }
        max_diagonal_gap_mm = max_diagonal_gap_mm.max(max_gap_mm);
        diagonals.push(SpatialDiagonalReport {
            vertices,
            sides,
            max_gap_mm,
            stations: 33,
        });
    }
    if diagonals.len() != n - 3 {
        return Err(ConcaveSpatialFillError::InvalidInput);
    }
    Ok(ConcaveSpatialClosure {
        arc_vertices_mm: vertices,
        regions,
        diagonals,
        max_boundary_gap_mm,
        max_diagonal_gap_mm,
        minimum_hull_margin_normalized,
    })
}
