//! Native hole closure first, then optional quad topology alternatives.
use super::*;
use crate::refine::{elevate_degree, insert_knot, Direction};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum QuadLayoutKind {
    CornerFan,
    EarCornerFan,
    DiagonalQuads,
}

/// A region of the input polygon, CCW vertex indices, and the range of
/// actual native patches built from that region. CornerFans have one
/// patch per region corner in the same order.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct QuadRegion {
    pub vertices: Vec<usize>,
    pub first_patch: usize,
    pub patch_count: usize,
}

#[derive(Clone, Debug, PartialEq)]
pub struct QuadLayout {
    pub kind: QuadLayoutKind,
    pub regions: Vec<QuadRegion>,
    pub patches: Vec<BoundaryPatch>,
    pub min_projected_normal: f64,
    /// A coarse layout indicator: longest/shortest patch corner chord,
    /// not a surface distortion, fairness or continuity certificate.
    pub max_corner_chord_ratio: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct HoleClosure {
    pub base: QuadLayout,
    pub alternatives: Vec<QuadLayout>,
    /// 0 is base; other indices refer to alternatives[index-1].
    pub recommended_index: usize,
}

fn side(a: Point, b: Point, c: Point, n: Point) -> f64 {
    let chord = projected(sub(b, a), n);
    let len = crate::norm(chord);
    if len <= PROJECTED_EDGE_TOL_MM || !len.is_finite() {
        return f64::NAN;
    }
    dot(crate::cross(chord.map(|x| x / len), sub(c, a)), n)
}

fn crossing(a: Point, b: Point, c: Point, d: Point, n: Point) -> bool {
    let x = [side(a, b, c, n), side(a, b, d, n)];
    let y = [side(c, d, a, n), side(c, d, b, n)];
    if x.iter().chain(&y).any(|q| !q.is_finite()) {
        return true;
    }
    let same = |q: [f64; 2]| {
        q.iter().all(|v| *v > PROJECTED_EDGE_TOL_MM)
            || q.iter().all(|v| *v < -PROJECTED_EDGE_TOL_MM)
    };
    if same(x) || same(y) {
        return false;
    }
    // Conservative handling of collinear nonincident edges: overlapping
    // projected intervals or contacts are rejected; disjoint are allowed.
    if x.iter().chain(&y).all(|q| q.abs() <= PROJECTED_EDGE_TOL_MM) {
        let chord = projected(sub(b, a), n);
        let len = crate::norm(chord);
        let u = chord.map(|q| q / len);
        let c = dot(sub(c, a), u);
        let d = dot(sub(d, a), u);
        return c.min(d) <= len + PROJECTED_EDGE_TOL_MM && c.max(d) >= -PROJECTED_EDGE_TOL_MM;
    }
    true
}

/// Common simple projected-loop admission independent of convexity.
/// This restricted release accepts projected-straight rational sides,
/// not general projected curved boundaries or holes within holes.
fn admit(edges: &[IsoCurve], normal: Point) -> Result<(Vec<Point>, Point), Error> {
    let count = edges.len();
    let len = crate::norm(normal);
    if !(3..=MAX_FILL_EDGES).contains(&count) || len <= 0. || !len.is_finite() {
        return Err(Error::InvalidInput);
    }
    let n = normal.map(|x| x / len);
    let v: Vec<_> = edges.iter().map(|e| e.poles()[0]).collect();
    let mut area = 0.;
    for i in 0..count {
        let e = &edges[i];
        let a = v[i];
        let b = v[(i + 1) % count];
        if e.poles().last() != Some(&b) || e.weights().first() != e.weights().last() {
            return Err(Error::ConstraintViolation);
        }
        let chord = projected(sub(b, a), n);
        let l = crate::norm(chord);
        if !l.is_finite() || l <= PROJECTED_EDGE_TOL_MM {
            return Err(Error::ConstraintViolation);
        }
        let d = chord.map(|x| x / l);
        let mut last = 0.;
        for p in e.poles() {
            let q = sub(*p, a);
            let t = dot(q, d);
            let s = dot(crate::cross(d, q), n);
            if !t.is_finite()
                || !s.is_finite()
                || s.abs() > PROJECTED_EDGE_TOL_MM
                || t + PROJECTED_EDGE_TOL_MM < last
                || t < -PROJECTED_EDGE_TOL_MM
                || t > l + PROJECTED_EDGE_TOL_MM
            {
                return Err(Error::ConstraintViolation);
            }
            last = t;
        }
        area += dot(crate::cross(sub(a, v[0]), sub(b, v[0])), n);
        for j in i + 1..count {
            if j == (i + 1) % count || i == (j + 1) % count {
                continue;
            }
            if crossing(a, b, v[j], v[(j + 1) % count], n) {
                return Err(Error::ConstraintViolation);
            }
        }
    }
    if !area.is_finite() || area <= PROJECTED_EDGE_TOL_MM * PROJECTED_EDGE_TOL_MM {
        return Err(Error::ConstraintViolation);
    }
    Ok((v, n))
}

fn ears(v: &[Point], n: Point) -> Result<Vec<[usize; 3]>, Error> {
    let mut active: Vec<_> = (0..v.len()).collect();
    let mut triangles = Vec::with_capacity(v.len() - 2);
    while active.len() > 3 {
        let count = active.len();
        let ear = (0..count)
            .find(|&i| {
                let a = active[(i + count - 1) % count];
                let b = active[i];
                let c = active[(i + 1) % count];
                let turn = side(v[a], v[b], v[c], n);
                if !turn.is_finite() || turn <= PROJECTED_EDGE_TOL_MM {
                    return false;
                }
                !active
                    .iter()
                    .copied()
                    .filter(|&p| p != a && p != b && p != c)
                    .any(|p| {
                        let s = [
                            side(v[a], v[b], v[p], n),
                            side(v[b], v[c], v[p], n),
                            side(v[c], v[a], v[p], n),
                        ];
                        s.iter().any(|x| !x.is_finite())
                            || s.iter().all(|x| *x >= -PROJECTED_EDGE_TOL_MM)
                    })
            })
            .ok_or(Error::ConstraintViolation)?;
        triangles.push([
            active[(ear + count - 1) % count],
            active[ear],
            active[(ear + 1) % count],
        ]);
        active.remove(ear);
    }
    let t = [active[0], active[1], active[2]];
    let turn = side(v[t[0]], v[t[1]], v[t[2]], n);
    if !turn.is_finite() || turn <= PROJECTED_EDGE_TOL_MM {
        return Err(Error::ConstraintViolation);
    }
    triangles.push(t);
    Ok(triangles)
}

fn region_edges(
    indices: &[usize],
    edges: &[IsoCurve],
    v: &[Point],
) -> Result<Vec<IsoCurve>, Error> {
    let n = edges.len();
    (0..indices.len())
        .map(|i| {
            let a = indices[i];
            let b = indices[(i + 1) % indices.len()];
            if b == (a + 1) % n {
                Ok(edges[a].clone())
            } else {
                IsoCurve::new(
                    Axis::new(1, vec![0., 0., 1., 1.])?,
                    vec![v[a], v[b]],
                    vec![1.; 2],
                )
            }
        })
        .collect()
}

fn finish(
    kind: QuadLayoutKind,
    regions: Vec<QuadRegion>,
    patches: Vec<BoundaryPatch>,
) -> Result<QuadLayout, Error> {
    let mut ratio = 1.0_f64;
    let mut minimum = f64::INFINITY;
    for p in &patches {
        let s = &p.surface;
        let [a, b] = s.axes().0.domain();
        let [c, d] = s.axes().1.domain();
        let mut corners = [[0.; 3]; 4];
        for (i, [u, v]) in [[a, c], [b, c], [b, d], [a, d]].into_iter().enumerate() {
            corners[i] = s.jet_ordered(u, v, 0)?[0][0];
        }
        let lengths: Vec<_> = (0..4)
            .map(|i| crate::norm(sub(corners[i], corners[(i + 1) % 4])))
            .collect();
        let lo = lengths.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = lengths.iter().copied().fold(0.0_f64, f64::max);
        if lo <= 0. || !hi.is_finite() || !(hi / lo).is_finite() {
            return Err(Error::ConstraintViolation);
        }
        ratio = ratio.max(hi / lo);
        minimum = minimum.min(p.projected_normal_lower_bound);
    }
    if !minimum.is_finite() || minimum <= 0. {
        return Err(Error::ConstraintViolation);
    }
    Ok(QuadLayout {
        kind,
        regions,
        patches,
        min_projected_normal: minimum,
        max_corner_chord_ratio: ratio,
    })
}

fn base_layout(edges: &[IsoCurve], v: &[Point], n: Point) -> Result<QuadLayout, Error> {
    if let Ok(fill) = fill_n_sided(edges, n) {
        return finish(
            QuadLayoutKind::CornerFan,
            vec![QuadRegion {
                vertices: (0..edges.len()).collect(),
                first_patch: 0,
                patch_count: fill.patches.len(),
            }],
            fill.patches,
        );
    }
    let triangles = ears(v, n)?;
    let mut patches = Vec::new();
    let mut regions = Vec::new();
    for t in triangles {
        let boundary = region_edges(&t, edges, v)?;
        let fill = fill_n_sided(&boundary, n)?;
        regions.push(QuadRegion {
            vertices: t.to_vec(),
            first_patch: patches.len(),
            patch_count: fill.patches.len(),
        });
        patches.extend(fill.patches);
    }
    finish(QuadLayoutKind::EarCornerFan, regions, patches)
}

/// Normalized curve orientation and exact knot basis alignment for
/// optional direct quads. Lift curves into constant strips so existing
/// native homogeneous refinement is the only geometry algorithm used.
fn strip(c: &IsoCurve, reverse: bool) -> Result<Surface, Error> {
    let [a, b] = c.axis().domain();
    let mut knots: Vec<_> = c
        .axis()
        .knots()
        .iter()
        .map(|x| {
            if reverse {
                (b - x) / (b - a)
            } else {
                (x - a) / (b - a)
            }
        })
        .collect();
    let mut p = c.poles().to_vec();
    let mut w = c.weights().to_vec();
    if reverse {
        knots.reverse();
        p.reverse();
        w.reverse();
    }
    let u = Axis::new(c.axis().degree(), knots)?;
    Surface::new(
        u,
        Axis::new(1, vec![0., 0., 1., 1.])?,
        p.iter().chain(&p).copied().collect(),
        w.iter().chain(&w).copied().collect(),
    )
}
pub(super) fn align(
    a: &IsoCurve,
    ar: bool,
    b: &IsoCurve,
    br: bool,
) -> Result<(IsoCurve, IsoCurve), Error> {
    let mut a = strip(a, ar)?;
    let mut b = strip(b, br)?;
    let degree = a.axes().0.degree().max(b.axes().0.degree());
    while a.axes().0.degree() < degree {
        a = elevate_degree(&a, Direction::U)?;
    }
    while b.axes().0.degree() < degree {
        b = elevate_degree(&b, Direction::U)?;
    }
    let mut union: Vec<_> = a
        .axes()
        .0
        .knots()
        .iter()
        .chain(b.axes().0.knots())
        .copied()
        .filter(|x| *x > 0. && *x < 1.)
        .collect();
    union.sort_by(f64::total_cmp);
    union.dedup();
    for k in union {
        let na = a.axes().0.knots().iter().filter(|&&x| x == k).count();
        let nb = b.axes().0.knots().iter().filter(|&&x| x == k).count();
        for _ in na..nb {
            a = insert_knot(&a, Direction::U, k)?;
        }
        for _ in nb..na {
            b = insert_knot(&b, Direction::U, k)?;
        }
    }
    let row = |s: &Surface| {
        let a = s.axes().0;
        let n = a.pole_count();
        IsoCurve::new(
            a.clone(),
            s.poles()[..n].to_vec(),
            s.weights()[..n].to_vec(),
        )
    };
    if a.axes().0 != b.axes().0 {
        return Err(Error::ConstraintViolation);
    }
    Ok((row(&a)?, row(&b)?))
}
/// Explicit four-sided untrimmed rational support using exact degree
/// elevation and native normalized knot union for opposite original
/// source edges. Output parameterization is normalized; callers keep
/// original native source intervals and orientation for independent audit.
/// No sampling/refit and the unchanged Coons normal guard is mandatory.
pub fn coons_aligned_boundary_loop(
    edges: &[IsoCurve],
    normal: Point,
) -> Result<BoundaryPatch, Error> {
    if edges.len() != 4 {
        return Err(Error::InvalidInput);
    }
    let (bottom, top) = align(&edges[0], false, &edges[2], true)?;
    let (left, right) = align(&edges[3], true, &edges[1], false)?;
    coons_patch(&bottom, &top, &left, &right, normal)
}

fn direct(edges: &[IsoCurve], n: Point) -> Result<BoundaryPatch, Error> {
    let (b, t) = align(&edges[0], false, &edges[2], true)?;
    let (l, r) = align(&edges[3], true, &edges[1], false)?;
    let b_h = start_unit(&b)?;
    let t_h = start_unit(&t)?;
    let l_h = start_unit(&l)?;
    let r_h = start_unit(&r)?;
    coons_h(b.axis(), l.axis(), [&b_h, &t_h, &l_h, &r_h], n)
}
fn diagonal_layout(
    root: usize,
    edges: &[IsoCurve],
    v: &[Point],
    n: Point,
) -> Result<QuadLayout, Error> {
    let count = v.len();
    let mut regions = Vec::new();
    let mut patches = Vec::new();
    for i in (1..count - 2).step_by(2) {
        let ix = [
            root,
            (root + i) % count,
            (root + i + 1) % count,
            (root + i + 2) % count,
        ];
        let b = region_edges(&ix, edges, v)?;
        let patch = direct(&b, n)?;
        regions.push(QuadRegion {
            vertices: ix.to_vec(),
            first_patch: patches.len(),
            patch_count: 1,
        });
        patches.push(patch);
    }
    finish(QuadLayoutKind::DiagonalQuads, regions, patches)
}

/// Always attempt a base closure independently of optional layout
/// suggestions. For the bounded simple projected-loop scope, concave
/// inputs fall back to a noncrossing ear decomposition and regular
/// three-quad subregions. For even convex inputs, try up to eight
/// diagonal decompositions and return the best admitted native lower-
/// count candidate. General curved projected loops are still unsupported.
pub fn close_boundary_loop(
    edges: &[IsoCurve],
    normal_direction: Point,
) -> Result<HoleClosure, Error> {
    let (vertices, n) = admit(edges, normal_direction)?;
    let base = base_layout(edges, &vertices, n)?;
    let mut alternatives = Vec::new();
    if base.kind == QuadLayoutKind::CornerFan && edges.len() % 2 == 0 {
        let mut candidates: Vec<_> = (0..edges.len().min(8))
            .filter_map(|i| diagonal_layout(i, edges, &vertices, n).ok())
            .collect();
        candidates.sort_by(|a, b| {
            a.max_corner_chord_ratio
                .total_cmp(&b.max_corner_chord_ratio)
        });
        if let Some(best) = candidates.into_iter().next() {
            alternatives.push(best);
        }
    }
    // A transparent heuristic, not a certified quality optimum. Keep the
    // safer base if the cheaper candidate's worst chord ratio is too high.
    let recommended_index = usize::from(alternatives.first().is_some_and(|a| {
        a.patches.len() < base.patches.len()
            && a.max_corner_chord_ratio <= 1.5 * base.max_corner_chord_ratio
    }));
    Ok(HoleClosure {
        base,
        alternatives,
        recommended_index,
    })
}

mod alternatives;
pub use alternatives::{
    rank_quad_layouts, QuadAlternativeError, QuadAlternativeOptions, QuadDiagonalLink,
    QuadEdgeSegment, QuadSourceLink, QuadSpokeLink, RankedQuadAlternatives,
    VerifiedQuadAlternative,
};
