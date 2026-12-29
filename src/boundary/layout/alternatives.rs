//! Bounded constraint-aware G0 quad decompositions of a simple projected
//! polygon with spatial boundary curves. Each candidate is actual geometry.
use super::*;
use crate::network::Edge;
use std::collections::{BTreeMap, BTreeSet};

const MAX_ROOTS: usize = 8;
const MAX_REGIONS: usize = 16;
const MAX_SOURCE_POLES: usize = 256;
const STATIONS: usize = 65;
const QUALITY_GRID: usize = 9;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct QuadAlternativeOptions {
    pub distance_tolerance_mm: f64,
    pub max_patches: usize,
    /// Requested original and shared seam continuity. This profile is G0 only.
    pub continuity_order: usize,
    /// Minimum independently sampled normalized projected Jacobian, using
    /// each patch's native domain and maximum world corner chord squared.
    pub min_sampled_normalized_jacobian: f64,
}
impl Default for QuadAlternativeOptions {
    fn default() -> Self {
        Self {
            distance_tolerance_mm: 1e-8,
            max_patches: 48,
            continuity_order: 0,
            min_sampled_normalized_jacobian: 0.,
        }
    }
}
#[derive(Clone, Debug, PartialEq)]
pub enum QuadAlternativeError {
    InvalidOptions,
    UnsupportedContinuity { requested_order: usize },
    SourceComplexity { total_poles: usize },
    Geometry(Error),
    NoFeasibleLayout { attempted: usize },
}
impl std::fmt::Display for QuadAlternativeError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "constraint-aware quad alternatives: {self:?}")
    }
}
impl std::error::Error for QuadAlternativeError {}
impl From<Error> for QuadAlternativeError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct QuadEdgeSegment {
    /// Increasing interval in original directed source or diagonal domain.
    pub source_span: [f64; 2],
    pub patch: usize,
    pub side: Edge,
    /// Actual native parameter interval, may be decreasing.
    pub patch_span: [f64; 2],
}
#[derive(Clone, Debug, PartialEq)]
pub struct QuadSourceLink {
    pub original_curve: usize,
    pub segments: Vec<QuadEdgeSegment>,
    pub max_sampled_gap_mm: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct QuadDiagonalLink {
    /// Canonical increasing vertex IDs; both sides use this direction.
    pub vertices: [usize; 2],
    pub sides: [Vec<QuadEdgeSegment>; 2],
    pub max_sampled_gap_mm: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct QuadSpokeLink {
    pub patches: [usize; 2],
    pub sides: [Edge; 2],
    pub max_sampled_gap_mm: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct VerifiedQuadAlternative {
    pub regions: Vec<QuadRegion>,
    pub patches: Vec<BoundaryPatch>,
    pub sources: Vec<QuadSourceLink>,
    pub diagonals: Vec<QuadDiagonalLink>,
    pub spokes: Vec<QuadSpokeLink>,
    pub max_sampled_gap_mm: f64,
    pub min_sampled_normalized_jacobian: f64,
    /// Each actual patch also has a positive native regularity certificate.
    pub min_native_projected_normal_bound: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct RankedQuadAlternatives {
    /// Ordered by actual patch count, then measured worst normalized
    /// Jacobian (descending), then measured gap. Not a global optimum.
    pub ranked: Vec<VerifiedQuadAlternative>,
    /// Unique constructed layouts submitted to independent verification.
    pub attempted_layouts: usize,
    pub refused_layouts: usize,
    /// Native construction attempts that failed before verification.
    pub construction_failures: usize,
}
fn lerp(s: [f64; 2], f: f64) -> f64 {
    if f == 0. {
        s[0]
    } else if f == 1. {
        s[1]
    } else {
        s[0] + (s[1] - s[0]) * f
    }
}
fn along(s: &Surface, edge: Edge) -> [f64; 2] {
    match edge {
        Edge::UMin | Edge::UMax => s.axes().1.domain(),
        _ => s.axes().0.domain(),
    }
}
fn point(s: &Surface, edge: Edge, t: f64) -> Result<Point, Error> {
    let [a, b] = s.axes().0.domain();
    let [c, d] = s.axes().1.domain();
    let [u, v] = match edge {
        Edge::UMin => [a, t],
        Edge::UMax => [b, t],
        Edge::VMin => [t, c],
        Edge::VMax => [t, d],
    };
    Ok(s.jet_ordered(u, v, 0)?[0][0])
}
fn segment(
    patches: &[BoundaryPatch],
    patch: usize,
    side: Edge,
    span: [f64; 2],
    reverse: bool,
) -> QuadEdgeSegment {
    let mut native = along(&patches[patch].surface, side);
    if reverse {
        native.reverse();
    }
    QuadEdgeSegment {
        source_span: span,
        patch,
        side,
        patch_span: native,
    }
}
fn mapped_point(
    patches: &[BoundaryPatch],
    links: &[QuadEdgeSegment],
    t: f64,
) -> Result<Point, Error> {
    let m = links
        .iter()
        .find(|x| t >= x.source_span[0] && t <= x.source_span[1])
        .ok_or(Error::ConstraintViolation)?;
    let f = if t == m.source_span[0] {
        0.
    } else if t == m.source_span[1] {
        1.
    } else {
        (t - m.source_span[0]) / (m.source_span[1] - m.source_span[0])
    };
    point(&patches[m.patch].surface, m.side, lerp(m.patch_span, f))
}
fn validate_cover(links: &[QuadEdgeSegment], domain: [f64; 2]) -> Result<(), Error> {
    let mut end = domain[0];
    for l in links {
        if l.source_span[0] != end || l.source_span[1] <= end {
            return Err(Error::ConstraintViolation);
        }
        end = l.source_span[1];
    }
    if end != domain[1] {
        return Err(Error::ConstraintViolation);
    }
    Ok(())
}
fn stations(
    patches: &[BoundaryPatch],
    domain: [f64; 2],
    links: &[QuadEdgeSegment],
    knots: &[f64],
) -> Vec<f64> {
    let mut t = (0..STATIONS)
        .map(|i| lerp(domain, i as f64 / (STATIONS - 1) as f64))
        .collect::<Vec<_>>();
    t.extend(
        knots
            .iter()
            .copied()
            .filter(|x| *x >= domain[0] && *x <= domain[1]),
    );
    t.extend(links.iter().flat_map(|l| l.source_span));
    for l in links {
        let s = &patches[l.patch].surface;
        let axis = match l.side {
            Edge::UMin | Edge::UMax => s.axes().1,
            _ => s.axes().0,
        };
        t.extend(
            axis.knots()
                .iter()
                .copied()
                .filter(|k| {
                    *k > l.patch_span[0].min(l.patch_span[1])
                        && *k < l.patch_span[0].max(l.patch_span[1])
                })
                .map(|k| {
                    lerp(
                        l.source_span,
                        (k - l.patch_span[0]) / (l.patch_span[1] - l.patch_span[0]),
                    )
                }),
        );
    }
    t.sort_by(f64::total_cmp);
    t.dedup();
    t
}
fn distance(a: Point, b: Point) -> f64 {
    crate::norm(sub(a, b))
}
fn source_gap(
    patches: &[BoundaryPatch],
    c: &IsoCurve,
    links: &[QuadEdgeSegment],
) -> Result<f64, Error> {
    validate_cover(links, c.axis().domain())?;
    let mut gap = 0.0_f64;
    for t in stations(patches, c.axis().domain(), links, c.axis().knots()) {
        gap = gap.max(distance(
            c.jet_ordered(t, 0)?[0],
            mapped_point(patches, links, t)?,
        ));
    }
    // Check both pieces at each split, rather than only the first match.
    for l in links {
        for t in l.source_span {
            gap = gap.max(distance(
                c.jet_ordered(t, 0)?[0],
                mapped_point(patches, std::slice::from_ref(l), t)?,
            ));
        }
    }
    if gap.is_finite() {
        Ok(gap)
    } else {
        Err(Error::ConstraintViolation)
    }
}
fn local_links(
    region: &QuadRegion,
    j: usize,
    patches: &[BoundaryPatch],
    span: [f64; 2],
    direct_quad: bool,
) -> Vec<QuadEdgeSegment> {
    if direct_quad {
        let side = [Edge::VMin, Edge::UMax, Edge::VMax, Edge::UMin][j];
        vec![segment(patches, region.first_patch, side, span, j >= 2)]
    } else {
        let mid = lerp(span, 0.5);
        vec![
            segment(
                patches,
                region.first_patch + j,
                Edge::VMin,
                [span[0], mid],
                false,
            ),
            segment(
                patches,
                region.first_patch + (j + 1) % region.vertices.len(),
                Edge::UMin,
                [mid, span[1]],
                true,
            ),
        ]
    }
}
fn canonical_diagonal(mut links: Vec<QuadEdgeSegment>, a: usize, b: usize) -> Vec<QuadEdgeSegment> {
    if a > b {
        links.reverse();
        for l in &mut links {
            l.source_span = [1. - l.source_span[1], 1. - l.source_span[0]];
            l.patch_span.reverse();
        }
    }
    links
}
fn triangle_pair(a: [usize; 3], b: [usize; 3], v: &[Point], n: Point) -> Option<Vec<usize>> {
    let mut e = a
        .into_iter()
        .zip(a.into_iter().cycle().skip(1))
        .take(3)
        .collect::<Vec<_>>();
    for (x, y) in b.into_iter().zip(b.into_iter().cycle().skip(1)).take(3) {
        if let Some(i) = e.iter().position(|p| *p == (y, x)) {
            e.remove(i);
        } else {
            e.push((x, y));
        }
    }
    if e.len() != 4 {
        return None;
    }
    let mut q = vec![e[0].0];
    let mut next = e[0].1;
    while q.len() < 4 {
        q.push(next);
        next = e.iter().find(|p| p.0 == next)?.1;
    }
    if next != q[0] || q.iter().copied().collect::<BTreeSet<_>>().len() != 4 {
        return None;
    }
    if (0..4)
        .any(|i| side(v[q[i]], v[q[(i + 1) % 4]], v[q[(i + 2) % 4]], n) <= PROJECTED_EDGE_TOL_MM)
    {
        return None;
    }
    Some(q)
}
fn normalized_quality(p: &BoundaryPatch, n: Point) -> Result<f64, Error> {
    let s = &p.surface;
    let u = s.axes().0.domain();
    let v = s.axes().1.domain();
    let corners = [[u[0], v[0]], [u[1], v[0]], [u[1], v[1]], [u[0], v[1]]]
        .map(|uv| s.jet_ordered(uv[0], uv[1], 0).map(|j| j[0][0]));
    let corners = corners.into_iter().collect::<Result<Vec<_>, _>>()?;
    let scale = (0..4)
        .map(|i| distance(corners[i], corners[(i + 1) % 4]))
        .fold(0.0_f64, f64::max);
    if scale <= 0. || !scale.is_finite() {
        return Err(Error::ConstraintViolation);
    }
    let mut min = f64::INFINITY;
    for i in 0..QUALITY_GRID {
        for j in 0..QUALITY_GRID {
            let a = s.jet_ordered(
                lerp(u, i as f64 / (QUALITY_GRID - 1) as f64),
                lerp(v, j as f64 / (QUALITY_GRID - 1) as f64),
                1,
            )?;
            let du = a[1][0].map(|x| x * (u[1] - u[0]) / scale);
            let dv = a[0][1].map(|x| x * (v[1] - v[0]) / scale);
            let j = dot(crate::cross(du, dv), n);
            if !j.is_finite() || j <= 0. {
                return Err(Error::ConstraintViolation);
            }
            min = min.min(j);
        }
    }
    Ok(min)
}
fn verify_layout(
    regions: Vec<QuadRegion>,
    patches: Vec<BoundaryPatch>,
    edges: &[IsoCurve],
    v: &[Point],
    n: Point,
    o: QuadAlternativeOptions,
) -> Result<VerifiedQuadAlternative, Error> {
    if patches.is_empty() || patches.len() > o.max_patches {
        return Err(Error::ConstraintViolation);
    }
    let mut sources = BTreeMap::new();
    let mut diag: BTreeMap<[usize; 2], Vec<Vec<QuadEdgeSegment>>> = BTreeMap::new();
    let mut spokes = vec![];
    let mut max_gap = 0.0_f64;
    for region in &regions {
        let count = region.vertices.len();
        let direct_quad = count == 4 && region.patch_count == 1;
        if !direct_quad && region.patch_count != count {
            return Err(Error::ConstraintViolation);
        }
        for j in 0..count {
            let a = region.vertices[j];
            let b = region.vertices[(j + 1) % count];
            if b == (a + 1) % edges.len() {
                let links = local_links(region, j, &patches, edges[a].axis().domain(), direct_quad);
                let gap = source_gap(&patches, &edges[a], &links)?;
                max_gap = max_gap.max(gap);
                if sources
                    .insert(
                        a,
                        QuadSourceLink {
                            original_curve: a,
                            segments: links,
                            max_sampled_gap_mm: gap,
                        },
                    )
                    .is_some()
                {
                    return Err(Error::ConstraintViolation);
                }
            } else {
                let links = canonical_diagonal(
                    local_links(region, j, &patches, [0., 1.], direct_quad),
                    a,
                    b,
                );
                let key = [a.min(b), a.max(b)];
                diag.entry(key).or_default().push(links);
            }
        }
        if !direct_quad {
            for j in 0..count {
                let p = region.first_patch + j;
                let q = region.first_patch + (j + 1) % count;
                let a = segment(&patches, p, Edge::UMax, [0., 1.], false);
                let b = segment(&patches, q, Edge::VMax, [0., 1.], false);
                let mut gap = 0.0_f64;
                for f in stations(&patches, [0., 1.], &[a, b], &[]) {
                    gap = gap.max(distance(
                        mapped_point(&patches, &[a], f)?,
                        mapped_point(&patches, &[b], f)?,
                    ));
                }
                max_gap = max_gap.max(gap);
                spokes.push(QuadSpokeLink {
                    patches: [p, q],
                    sides: [Edge::UMax, Edge::VMax],
                    max_sampled_gap_mm: gap,
                });
            }
        }
    }
    if sources.len() != edges.len() {
        return Err(Error::ConstraintViolation);
    }
    let mut diagonals = vec![];
    for (key, mut sides) in diag {
        if sides.len() != 2 {
            return Err(Error::ConstraintViolation);
        }
        let c = IsoCurve::new(
            Axis::new(1, vec![0., 0., 1., 1.])?,
            vec![v[key[0]], v[key[1]]],
            vec![1.; 2],
        )?;
        let a = sides.remove(0);
        let b = sides.remove(0);
        let mut gap = source_gap(&patches, &c, &a)?.max(source_gap(&patches, &c, &b)?);
        for t in stations(&patches, [0., 1.], &[a.clone(), b.clone()].concat(), &[]) {
            gap = gap.max(distance(
                mapped_point(&patches, &a, t)?,
                mapped_point(&patches, &b, t)?,
            ));
        }
        max_gap = max_gap.max(gap);
        diagonals.push(QuadDiagonalLink {
            vertices: key,
            sides: [a, b],
            max_sampled_gap_mm: gap,
        });
    }
    if max_gap > o.distance_tolerance_mm || !max_gap.is_finite() {
        return Err(Error::ConstraintViolation);
    }
    let mut min = f64::INFINITY;
    let mut cert = f64::INFINITY;
    for p in &patches {
        min = min.min(normalized_quality(p, n)?);
        cert = cert.min(p.projected_normal_lower_bound);
    }
    if min < o.min_sampled_normalized_jacobian || cert <= 0. || !cert.is_finite() {
        return Err(Error::ConstraintViolation);
    }
    Ok(VerifiedQuadAlternative {
        regions,
        patches,
        sources: sources.into_values().collect(),
        diagonals,
        spokes,
        max_sampled_gap_mm: max_gap,
        min_sampled_normalized_jacobian: min,
        min_native_projected_normal_bound: cert,
    })
}

fn merged_layout(
    triangles: &[[usize; 3]],
    edges: &[IsoCurve],
    v: &[Point],
    n: Point,
    preference: bool,
) -> Result<(Vec<QuadRegion>, Vec<BoundaryPatch>), Error> {
    let mut used = vec![false; triangles.len()];
    let mut regions = vec![];
    let mut patches = vec![];
    for i in 0..triangles.len() {
        if used[i] {
            continue;
        }
        used[i] = true;
        let mut choices = (i + 1..triangles.len())
            .filter(|j| !used[*j])
            .collect::<Vec<_>>();
        if preference {
            choices.reverse();
        }
        let mut merged = None;
        for j in choices {
            if let Some(q) = triangle_pair(triangles[i], triangles[j], v, n) {
                let b = region_edges(&q, edges, v)?;
                if let Ok(p) = direct(&b, n) {
                    merged = Some((j, q, p));
                    break;
                }
            }
        }
        if let Some((j, q, p)) = merged {
            used[j] = true;
            regions.push(QuadRegion {
                vertices: q,
                first_patch: patches.len(),
                patch_count: 1,
            });
            patches.push(p);
        } else {
            let q = triangles[i].to_vec();
            let b = region_edges(&q, edges, v)?;
            let fill = fill_n_sided(&b, n)?;
            regions.push(QuadRegion {
                vertices: q,
                first_patch: patches.len(),
                patch_count: fill.patches.len(),
            });
            patches.extend(fill.patches);
        }
    }
    Ok((regions, patches))
}
fn signature(regions: &[QuadRegion]) -> Vec<(Vec<usize>, usize)> {
    let mut s = regions
        .iter()
        .map(|r| {
            let mut v = r.vertices.clone();
            v.sort_unstable();
            (v, r.patch_count)
        })
        .collect::<Vec<_>>();
    s.sort();
    s
}

/// Enumerate multiple actual quad decompositions (including a verified
/// base closure). Scope: 3–16 simple projected-straight-sided loops, with
/// rational nonplanar edge curves admitted by native hole closure. Only
/// G0 requested continuity; no G1/G2 or general curved projection claim.
pub fn rank_quad_layouts(
    edges: &[IsoCurve],
    normal: Point,
    o: QuadAlternativeOptions,
) -> Result<RankedQuadAlternatives, QuadAlternativeError> {
    if o.continuity_order != 0 {
        return Err(QuadAlternativeError::UnsupportedContinuity {
            requested_order: o.continuity_order,
        });
    }
    if !(3..=MAX_REGIONS).contains(&edges.len())
        || o.max_patches == 0
        || o.max_patches > 48
        || !o.distance_tolerance_mm.is_finite()
        || o.distance_tolerance_mm <= 0.
        || o.distance_tolerance_mm > 1e-8
        || !o.min_sampled_normalized_jacobian.is_finite()
        || o.min_sampled_normalized_jacobian < 0.
    {
        return Err(QuadAlternativeError::InvalidOptions);
    }
    let total_poles = edges.iter().map(|c| c.poles().len()).sum::<usize>();
    if total_poles > MAX_SOURCE_POLES || edges.iter().any(|c| c.axis().degree() > 6) {
        return Err(QuadAlternativeError::SourceComplexity { total_poles });
    }
    let (v, n) = admit(edges, normal)?;
    let mut ranked = vec![];
    let mut seen = BTreeSet::new();
    let mut attempted = 0;
    let mut refused = 0;
    let mut construction_failures = 0;
    let mut add = |r: Vec<QuadRegion>, p: Vec<BoundaryPatch>| {
        if !seen.insert(signature(&r)) {
            return;
        }
        attempted += 1;
        match verify_layout(r, p, edges, &v, n, o) {
            Ok(c) => ranked.push(c),
            Err(_) => refused += 1,
        }
    };
    match base_layout(edges, &v, n) {
        Ok(base) => add(base.regions, base.patches),
        Err(_) => construction_failures += 1,
    }
    for root in 0..v.len().min(MAX_ROOTS) {
        let rotated = (0..v.len())
            .map(|i| v[(root + i) % v.len()])
            .collect::<Vec<_>>();
        let Ok(tri) = ears(&rotated, n) else {
            construction_failures += 1;
            continue;
        };
        let tri = tri
            .into_iter()
            .map(|t| t.map(|i| (i + root) % v.len()))
            .collect::<Vec<_>>();
        for reverse in [false, true] {
            match merged_layout(&tri, edges, &v, n, reverse) {
                Ok((r, p)) => add(r, p),
                Err(_) => construction_failures += 1,
            }
        }
    }
    if ranked.is_empty() {
        return Err(QuadAlternativeError::NoFeasibleLayout { attempted });
    }
    ranked.sort_by(|a, b| {
        a.patches
            .len()
            .cmp(&b.patches.len())
            .then_with(|| {
                b.min_sampled_normalized_jacobian
                    .total_cmp(&a.min_sampled_normalized_jacobian)
            })
            .then_with(|| a.max_sampled_gap_mm.total_cmp(&b.max_sampled_gap_mm))
    });
    Ok(RankedQuadAlternatives {
        ranked,
        attempted_layouts: attempted,
        refused_layouts: refused,
        construction_failures,
    })
}
