//! Exact regular tensor Catmull-Clark limit conversion on admitted quad grids.
//! The original interior-only conversion remains; explicit boundary conversion uses fixed-corner open rules.
use crate::{
    cross, distance, norm,
    nurbs::{Axis, Surface},
    Point,
};
use std::collections::BTreeSet;
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SubdVertex {
    pub id: u64,
    pub point: Point,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SubdQuad {
    pub id: u64,
    pub vertex_ids: [u64; 4],
}
#[derive(Clone, Debug, PartialEq)]
pub struct RegularSubdGrid {
    cols: usize,
    rows: usize,
    vertices: Vec<SubdVertex>,
    quads: Vec<SubdQuad>,
    origin: [f64; 2],
    steps: [f64; 2],
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SubdError {
    InvalidGrid,
    UnsupportedTopology,
    UnprovedRegularity,
    NumericRange,
    Geometry,
    Residual { position_mm: f64, jet: f64 },
    IdExhausted,
}
type R<T> = Result<T, SubdError>;
impl RegularSubdGrid {
    /// Explicit consistently oriented row-major regular quad lattice.
    /// Face IDs and vertex IDs are original, not inferred from geometry.
    pub fn new(
        cols: usize,
        rows: usize,
        vertices: Vec<SubdVertex>,
        quads: Vec<SubdQuad>,
        origin: [f64; 2],
        steps: [f64; 2],
    ) -> R<Self> {
        if !(4..=65).contains(&cols)
            || !(4..=65).contains(&rows)
            || vertices.len() != cols * rows
            || quads.len() != (cols - 1) * (rows - 1)
            || origin.iter().any(|x| !x.is_finite())
            || steps.iter().any(|x| !x.is_finite() || *x <= 0.)
            || vertices
                .iter()
                .any(|v| v.id == 0 || v.point.iter().any(|x| !x.is_finite()))
            || quads.iter().any(|q| q.id == 0)
            || vertices.iter().map(|v| v.id).collect::<BTreeSet<_>>().len() != vertices.len()
            || quads.iter().map(|q| q.id).collect::<BTreeSet<_>>().len() != quads.len()
        {
            return Err(SubdError::InvalidGrid);
        }
        for j in 0..rows - 1 {
            for i in 0..cols - 1 {
                let a = j * cols + i;
                if quads[j * (cols - 1) + i].vertex_ids
                    != [a, a + 1, a + 1 + cols, a + cols].map(|k| vertices[k].id)
                {
                    return Err(SubdError::UnsupportedTopology);
                }
            }
        }
        for (start, step, count) in [(origin[0], steps[0], cols), (origin[1], steps[1], rows)] {
            if (0..count - 1).any(|i| {
                let a = start + i as f64 * step;
                let b = start + (i + 1) as f64 * step;
                !a.is_finite() || !b.is_finite() || b <= a
            }) {
                return Err(SubdError::NumericRange);
            }
        }
        Ok(Self {
            cols,
            rows,
            vertices,
            quads,
            origin,
            steps,
        })
    }
    pub fn columns(&self) -> usize {
        self.cols
    }
    pub fn rows(&self) -> usize {
        self.rows
    }
    pub fn vertices(&self) -> &[SubdVertex] {
        &self.vertices
    }
    pub fn quads(&self) -> &[SubdQuad] {
        &self.quads
    }
    fn at(&self, i: usize, j: usize) -> SubdVertex {
        self.vertices[j * self.cols + i]
    }
    fn face(&self, i: usize, j: usize) -> SubdQuad {
        self.quads[j * (self.cols - 1) + i]
    }
}
#[derive(Clone, Debug, PartialEq)]
pub struct NativeSubdPatch {
    pub original_face_id: u64,
    pub face_grid: [usize; 2],
    pub original_control_vertex_ids: [u64; 16],
    pub surface: Surface,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativeSubdSeam {
    pub original_face_ids: [u64; 2],
    pub original_edge_vertex_ids: [u64; 2],
    pub max_position_gap_mm: f64,
    pub max_first_second_jet_gap: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NativeSubdConversion {
    pub patches: Vec<NativeSubdPatch>,
    pub seams: Vec<NativeSubdSeam>,
    pub excluded_boundary_face_ids: Vec<u64>,
    pub max_source_position_gap_mm: f64,
    pub max_source_first_second_jet_gap: f64,
}
const MASK: [[f64; 4]; 4] = [
    [1. / 6., 4. / 6., 1. / 6., 0.],
    [0., 4. / 6., 2. / 6., 0.],
    [0., 2. / 6., 4. / 6., 0.],
    [0., 1. / 6., 4. / 6., 1. / 6.],
];
fn bounds(g: &RegularSubdGrid, i: usize, j: usize) -> [[f64; 2]; 2] {
    [
        [
            g.origin[0] + i as f64 * g.steps[0],
            g.origin[0] + (i + 1) as f64 * g.steps[0],
        ],
        [
            g.origin[1] + j as f64 * g.steps[1],
            g.origin[1] + (j + 1) as f64 * g.steps[1],
        ],
    ]
}
fn patch(g: &RegularSubdGrid, i: usize, j: usize) -> R<NativeSubdPatch> {
    let source = std::array::from_fn::<_, 16, _>(|k| g.at(i - 1 + k % 4, j - 1 + k / 4));
    let poles = (0..16)
        .map(|k| {
            let (u, v) = (k % 4, k / 4);
            std::array::from_fn(|d| {
                (0..16)
                    .map(|s| MASK[u][s % 4] * MASK[v][s / 4] * source[s].point[d])
                    .sum()
            })
        })
        .collect();
    let b = bounds(g, i, j);
    let axis = |[lo, hi]: [f64; 2]| {
        Axis::new(3, [vec![lo; 4], vec![hi; 4]].concat()).map_err(|_| SubdError::Geometry)
    };
    let surface = Surface::new(axis(b[0])?, axis(b[1])?, poles, vec![1.; 16])
        .map_err(|_| SubdError::Geometry)?;
    Ok(NativeSubdPatch {
        original_face_id: g.face(i, j).id,
        face_grid: [i, j],
        original_control_vertex_ids: source.map(|v| v.id),
        surface,
    })
}
fn basis(t: f64) -> [[f64; 4]; 3] {
    let s = 1. - t;
    let t2 = t * t;
    let t3 = t2 * t;
    [
        [
            s * s * s / 6.,
            (3. * t3 - 6. * t2 + 4.) / 6.,
            (-3. * t3 + 3. * t2 + 3. * t + 1.) / 6.,
            t3 / 6.,
        ],
        [
            -s * s / 2.,
            (9. * t2 - 12. * t) / 6.,
            (-9. * t2 + 6. * t + 3.) / 6.,
            t2 / 2.,
        ],
        [s, 3. * t - 2., 1. - 3. * t, t],
    ]
}
const JETS: [[usize; 2]; 6] = [[0, 0], [1, 0], [0, 1], [2, 0], [1, 1], [0, 2]];
/// Independent native-domain evaluation of the regular uniform cardinal
/// bicubic limit on an original face, not evaluation of converted poles.
pub fn regular_subd_limit_jet(
    g: &RegularSubdGrid,
    face_grid: [usize; 2],
    uv: [f64; 2],
) -> R<[Point; 6]> {
    let [i, j] = face_grid;
    if !(1..g.cols - 2).contains(&i)
        || !(1..g.rows - 2).contains(&j)
        || uv.iter().any(|x| !x.is_finite())
    {
        return Err(SubdError::InvalidGrid);
    }
    let b = bounds(g, i, j);
    if (0..2).any(|k| uv[k] < b[k][0] || uv[k] > b[k][1]) {
        return Err(SubdError::InvalidGrid);
    }
    let u = basis((uv[0] - b[0][0]) / (b[0][1] - b[0][0]));
    let v = basis((uv[1] - b[1][0]) / (b[1][1] - b[1][0]));
    Ok(JETS.map(|[a, b]| {
        let scale = g.steps[0].powi(a as i32) * g.steps[1].powi(b as i32);
        std::array::from_fn(|d| {
            (0..16)
                .map(|k| u[a][k % 4] * v[b][k / 4] * g.at(i - 1 + k % 4, j - 1 + k / 4).point[d])
                .sum::<f64>()
                / scale
        })
    }))
}
fn sample(s: &Surface, uv: [f64; 2]) -> R<[Point; 6]> {
    let j = s
        .jet_ordered(uv[0], uv[1], 2)
        .map_err(|_| SubdError::Geometry)?;
    let area = norm(cross(j[1][0], j[0][1]));
    let scale = norm(j[1][0]) * norm(j[0][1]);
    if !area.is_finite() || !scale.is_finite() || area <= 0. || area <= 1e-10 * scale {
        return Err(SubdError::Geometry);
    }
    Ok(JETS.map(|[a, b]| j[a][b]))
}
fn gaps(a: [Point; 6], b: [Point; 6]) -> [f64; 2] {
    [
        distance(a[0], b[0]),
        (1..6).map(|k| distance(a[k], b[k])).fold(0., f64::max),
    ]
}
fn check(g: [f64; 2]) -> R<()> {
    if !g[0].is_finite() || !g[1].is_finite() || g[0] > 1e-8 || g[1] > 1e-7 {
        Err(SubdError::Residual {
            position_mm: g[0],
            jet: g[1],
        })
    } else {
        Ok(())
    }
}
/// Convert every regular interior quad into a native bicubic, weight-one
/// clamped NURBS patch using the exact uniform basis transform. Source IDs
/// and global parameter domains persist; boundary faces explicitly excluded.
pub fn convert_regular_subd(g: &RegularSubdGrid) -> R<NativeSubdConversion> {
    let mut out = NativeSubdConversion {
        patches: vec![],
        seams: vec![],
        excluded_boundary_face_ids: vec![],
        max_source_position_gap_mm: 0.,
        max_source_first_second_jet_gap: 0.,
    };
    for j in 0..g.rows - 1 {
        for i in 0..g.cols - 1 {
            if !(1..g.cols - 2).contains(&i) || !(1..g.rows - 2).contains(&j) {
                out.excluded_boundary_face_ids.push(g.face(i, j).id);
                continue;
            }
            let p = patch(g, i, j)?;
            let b = bounds(g, i, j);
            for a in 0..=8 {
                for c in 0..=8 {
                    let uv = [
                        b[0][0] + (b[0][1] - b[0][0]) * a as f64 / 8.,
                        b[1][0] + (b[1][1] - b[1][0]) * c as f64 / 8.,
                    ];
                    let gap = gaps(
                        sample(&p.surface, uv)?,
                        regular_subd_limit_jet(g, [i, j], uv)?,
                    );
                    check(gap)?;
                    out.max_source_position_gap_mm = out.max_source_position_gap_mm.max(gap[0]);
                    out.max_source_first_second_jet_gap =
                        out.max_source_first_second_jet_gap.max(gap[1]);
                }
            }
            out.patches.push(p);
        }
    }
    for p in &out.patches {
        let [i, j] = p.face_grid;
        for (offset, axis, edge) in [
            ([1, 0], 0, [g.at(i + 1, j).id, g.at(i + 1, j + 1).id]),
            ([0, 1], 1, [g.at(i, j + 1).id, g.at(i + 1, j + 1).id]),
        ] {
            let id = [i + offset[0], j + offset[1]];
            let Some(q) = out.patches.iter().find(|q| q.face_grid == id) else {
                continue;
            };
            let b = bounds(g, i, j);
            let mut s = NativeSubdSeam {
                original_face_ids: [p.original_face_id, q.original_face_id],
                original_edge_vertex_ids: edge,
                max_position_gap_mm: 0.,
                max_first_second_jet_gap: 0.,
            };
            for k in 0..=16 {
                let mut uv = [0.; 2];
                uv[axis] = b[axis][1];
                uv[1 - axis] = b[1 - axis][0] + (b[1 - axis][1] - b[1 - axis][0]) * k as f64 / 16.;
                let gap = gaps(sample(&p.surface, uv)?, sample(&q.surface, uv)?);
                check(gap)?;
                s.max_position_gap_mm = s.max_position_gap_mm.max(gap[0]);
                s.max_first_second_jet_gap = s.max_first_second_jet_gap.max(gap[1]);
            }
            out.seams.push(s);
        }
    }
    Ok(out)
}
fn average(points: impl IntoIterator<Item = Point>, count: f64) -> Point {
    let s = points
        .into_iter()
        .fold([0.; 3], |a, b| std::array::from_fn(|k| a[k] + b[k]));
    s.map(|x| x / count)
}
fn face_point(g: &RegularSubdGrid, i: usize, j: usize) -> Point {
    average(
        [
            g.at(i, j).point,
            g.at(i + 1, j).point,
            g.at(i + 1, j + 1).point,
            g.at(i, j + 1).point,
        ],
        4.,
    )
}
#[derive(Clone, Debug, PartialEq)]
pub struct RegularSubdRefinement {
    pub grid: RegularSubdGrid,
    pub parent_face_ids: Vec<u64>,
}
/// Actual Catmull-Clark one-level rule on a regular lattice. Old vertex IDs
/// persist, new IDs allocated above all originals. Standard open-edge rules
/// only supply control data; boundary limit patches remain excluded.
pub fn subdivide_regular_grid(g: &RegularSubdGrid) -> R<RegularSubdRefinement> {
    let (cols, rows) = (2 * g.cols - 1, 2 * g.rows - 1);
    if cols > 65 || rows > 65 {
        return Err(SubdError::InvalidGrid);
    }
    let mut next = g.vertices.iter().map(|v| v.id).max().unwrap();
    let mut vertices = Vec::with_capacity(cols * rows);
    for y in 0..rows {
        for x in 0..cols {
            let (i, j) = (x / 2, y / 2);
            let point = match (x % 2, y % 2) {
                (1, 1) => face_point(g, i, j),
                (1, 0) => {
                    let a = g.at(i, j).point;
                    let b = g.at(i + 1, j).point;
                    if j == 0 || j + 1 == g.rows {
                        average([a, b], 2.)
                    } else {
                        average([a, b, face_point(g, i, j - 1), face_point(g, i, j)], 4.)
                    }
                }
                (0, 1) => {
                    let a = g.at(i, j).point;
                    let b = g.at(i, j + 1).point;
                    if i == 0 || i + 1 == g.cols {
                        average([a, b], 2.)
                    } else {
                        average([a, b, face_point(g, i - 1, j), face_point(g, i, j)], 4.)
                    }
                }
                _ => {
                    let p = g.at(i, j).point;
                    let bx = i == 0 || i + 1 == g.cols;
                    let by = j == 0 || j + 1 == g.rows;
                    if bx && by {
                        p
                    } else if bx || by {
                        let [a, b] = if bx {
                            [g.at(i, j - 1).point, g.at(i, j + 1).point]
                        } else {
                            [g.at(i - 1, j).point, g.at(i + 1, j).point]
                        };
                        std::array::from_fn(|k| (6. * p[k] + a[k] + b[k]) / 8.)
                    } else {
                        let f = average(
                            [
                                face_point(g, i - 1, j - 1),
                                face_point(g, i, j - 1),
                                face_point(g, i, j),
                                face_point(g, i - 1, j),
                            ],
                            4.,
                        );
                        let r = average(
                            [
                                g.at(i - 1, j).point,
                                g.at(i + 1, j).point,
                                g.at(i, j - 1).point,
                                g.at(i, j + 1).point,
                                p,
                                p,
                                p,
                                p,
                            ],
                            8.,
                        );
                        std::array::from_fn(|k| (f[k] + 2. * r[k] + p[k]) / 4.)
                    }
                }
            };
            let id = if x % 2 == 0 && y % 2 == 0 {
                g.at(i, j).id
            } else {
                next = next.checked_add(1).ok_or(SubdError::IdExhausted)?;
                next
            };
            vertices.push(SubdVertex { id, point });
        }
    }
    let mut id = g.quads.iter().map(|q| q.id).max().unwrap();
    let mut quads = vec![];
    let mut parents = vec![];
    for j in 0..rows - 1 {
        for i in 0..cols - 1 {
            let a = j * cols + i;
            id = id.checked_add(1).ok_or(SubdError::IdExhausted)?;
            quads.push(SubdQuad {
                id,
                vertex_ids: [a, a + 1, a + 1 + cols, a + cols].map(|k| vertices[k].id),
            });
            parents.push(g.face(i / 2, j / 2).id);
        }
    }
    Ok(RegularSubdRefinement {
        grid: RegularSubdGrid::new(
            cols,
            rows,
            vertices,
            quads,
            g.origin,
            g.steps.map(|s| s * 0.5),
        )?,
        parent_face_ids: parents,
    })
}

/// A virtual reflected stencil term refers to an actual original ID; no
/// fabricated source vertices are emitted. The affine weights sum to one.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BoundaryStencilTerm {
    pub original_vertex_id: u64,
    pub weight: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NativeBoundarySubdPatch {
    pub original_face_id: u64,
    pub face_grid: [usize; 2],
    /// Original four face vertices in oriented source order.
    pub original_face_vertex_ids: [u64; 4],
    /// Sixteen source stencils in row-major order. Reflected boundary/corner
    /// stencils retain their complete original affine dependency.
    pub original_stencils: [Vec<BoundaryStencilTerm>; 16],
    pub surface: Surface,
    /// Outward interval lower bound of projected derivative-control cross
    /// products before multiplying positive native parameter scales.
    pub projected_cross_lower: f64,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BoundarySubdSeam {
    pub original_face_ids: [u64; 2],
    pub original_edge_vertex_ids: [u64; 2],
    /// Maximum difference among all cubic position coefficients along seam.
    pub position_coefficient_gap_mm: f64,
    /// First and second cross-boundary derivative cubic coefficient gaps.
    /// Tangential and mixed continuity follow by differentiating those curves.
    pub cross_first_coefficient_gap: f64,
    pub cross_second_coefficient_gap: f64,
    pub sampled_first_second_jet_gap: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NativeOpenBoundarySubdConversion {
    pub patches: Vec<NativeBoundarySubdPatch>,
    pub seams: Vec<BoundarySubdSeam>,
    pub original_boundary_edge_vertex_ids: Vec<[u64; 2]>,
    pub max_source_position_gap_mm: f64,
    pub max_source_first_second_jet_gap: f64,
}
fn axis_reflect(i: isize, count: usize) -> Vec<(usize, f64)> {
    if i < 0 {
        vec![(0, 2.), (1, -1.)]
    } else if i >= count as isize {
        vec![(count - 1, 2.), (count - 2, -1.)]
    } else {
        vec![(i as usize, 1.)]
    }
}
fn reflected(g: &RegularSubdGrid, i: isize, j: isize) -> (Point, Vec<BoundaryStencilTerm>) {
    let mut point = [0.; 3];
    let mut terms = Vec::new();
    for (x, a) in axis_reflect(i, g.cols) {
        for (y, b) in axis_reflect(j, g.rows) {
            let v = g.at(x, y);
            let w = a * b;
            for (k, p) in point.iter_mut().enumerate() {
                *p += w * v.point[k];
            }
            terms.push(BoundaryStencilTerm {
                original_vertex_id: v.id,
                weight: w,
            });
        }
    }
    (point, terms)
}
fn boundary_source(
    g: &RegularSubdGrid,
    i: usize,
    j: usize,
) -> [(Point, Vec<BoundaryStencilTerm>); 16] {
    std::array::from_fn(|k| {
        reflected(
            g,
            i as isize - 1 + (k % 4) as isize,
            j as isize - 1 + (k / 4) as isize,
        )
    })
}
/// Cardinal bicubic source limit on a rectangular open Catmull-Clark grid
/// with standard boundary midpoint/1-6-1 vertex rules and fixed corners.
/// Affine boundary reflection commutes with the one-dimensional cubic
/// refinement mask; tensor products therefore commute at both boundaries
/// and corners, proving the extended patch is the same source limit.
pub fn open_boundary_subd_limit_jet(
    g: &RegularSubdGrid,
    face_grid: [usize; 2],
    uv: [f64; 2],
) -> R<[Point; 6]> {
    let [i, j] = face_grid;
    if i >= g.cols - 1 || j >= g.rows - 1 || uv.iter().any(|x| !x.is_finite()) {
        return Err(SubdError::InvalidGrid);
    }
    let b = bounds(g, i, j);
    if (0..2).any(|k| uv[k] < b[k][0] || uv[k] > b[k][1]) {
        return Err(SubdError::InvalidGrid);
    }
    let source = boundary_source(g, i, j);
    let u = basis((uv[0] - b[0][0]) / (b[0][1] - b[0][0]));
    let v = basis((uv[1] - b[1][0]) / (b[1][1] - b[1][0]));
    let result = JETS.map(|[a, b]| {
        let scale = g.steps[0].powi(a as i32) * g.steps[1].powi(b as i32);
        std::array::from_fn(|d| {
            (0..16)
                .map(|k| u[a][k % 4] * v[b][k / 4] * source[k].0[d])
                .sum::<f64>()
                / scale
        })
    });
    if result.iter().flatten().any(|p| !p.is_finite()) {
        return Err(SubdError::NumericRange);
    }
    Ok(result)
}
#[derive(Clone, Copy)]
struct SubdInterval {
    lo: f64,
    hi: f64,
}
impl SubdInterval {
    fn exact(x: f64) -> Self {
        Self { lo: x, hi: x }
    }
    fn add(self, b: Self) -> Self {
        Self {
            lo: (self.lo + b.lo).next_down(),
            hi: (self.hi + b.hi).next_up(),
        }
    }
    fn neg(self) -> Self {
        Self {
            lo: -self.hi,
            hi: -self.lo,
        }
    }
    fn sub(self, b: Self) -> Self {
        self.add(b.neg())
    }
    fn mul(self, b: Self) -> Self {
        let a = [
            self.lo * b.lo,
            self.lo * b.hi,
            self.hi * b.lo,
            self.hi * b.hi,
        ];
        if a.iter().any(|x| !x.is_finite()) {
            return Self {
                lo: f64::NEG_INFINITY,
                hi: f64::INFINITY,
            };
        }
        Self {
            lo: a.into_iter().fold(f64::INFINITY, f64::min).next_down(),
            hi: a.into_iter().fold(f64::NEG_INFINITY, f64::max).next_up(),
        }
    }
}
/// Bernstein derivative-control differences: all 144 pairwise projected
/// crosses are bounded outward. Both derivatives are convex combinations
/// of their controls times positive domain scalars, so the same positive
/// projection holds at every parameter, including corners.
fn regularity_bound(s: &Surface) -> R<f64> {
    let p = s.poles();
    let u = s.axes().0.domain();
    let v = s.axes().1.domain();
    let j = s
        .jet_ordered(u[0] + (u[1] - u[0]) * 0.5, v[0] + (v[1] - v[0]) * 0.5, 1)
        .map_err(|_| SubdError::Geometry)?;
    let reference = cross(j[1][0], j[0][1]);
    let n = norm(reference);
    if !n.is_finite() || n <= 0. {
        return Err(SubdError::Geometry);
    }
    let reference = reference.map(|x| SubdInterval::exact(x / n));
    let d = |a: usize, b: usize| -> [SubdInterval; 3] {
        std::array::from_fn(|k| SubdInterval::exact(p[a][k]).sub(SubdInterval::exact(p[b][k])))
    };
    let du = (0..12)
        .map(|k| {
            let i = 4 * (k / 3) + k % 3;
            d(i + 1, i)
        })
        .collect::<Vec<_>>();
    let dv = (0..12).map(|i| d(i + 4, i)).collect::<Vec<_>>();
    let mut lower = f64::INFINITY;
    for a in &du {
        for b in &dv {
            let c: [SubdInterval; 3] = std::array::from_fn(|k| {
                a[(k + 1) % 3]
                    .mul(b[(k + 2) % 3])
                    .sub(a[(k + 2) % 3].mul(b[(k + 1) % 3]))
            });
            let q = (0..3).fold(SubdInterval::exact(0.), |acc, k| {
                acc.add(c[k].mul(reference[k]))
            });
            if !q.lo.is_finite() || !q.hi.is_finite() || q.lo <= 0. {
                return Err(SubdError::UnprovedRegularity);
            }
            lower = lower.min(q.lo);
        }
    }
    Ok(lower)
}
fn boundary_patch(g: &RegularSubdGrid, i: usize, j: usize) -> R<NativeBoundarySubdPatch> {
    let source = boundary_source(g, i, j);
    let poles = (0..16)
        .map(|k| {
            let (u, v) = (k % 4, k / 4);
            std::array::from_fn(|d| {
                (0..16)
                    .map(|s| MASK[u][s % 4] * MASK[v][s / 4] * source[s].0[d])
                    .sum()
            })
        })
        .collect();
    let b = bounds(g, i, j);
    let axis = |[lo, hi]: [f64; 2]| {
        Axis::new(3, [vec![lo; 4], vec![hi; 4]].concat()).map_err(|_| SubdError::Geometry)
    };
    let surface = Surface::new(axis(b[0])?, axis(b[1])?, poles, vec![1.; 16])
        .map_err(|_| SubdError::Geometry)?;
    let projected_cross_lower = regularity_bound(&surface)?;
    let face = g.face(i, j);
    Ok(NativeBoundarySubdPatch {
        original_face_id: face.id,
        face_grid: [i, j],
        original_face_vertex_ids: face.vertex_ids,
        original_stencils: source.map(|x| x.1),
        surface,
        projected_cross_lower,
    })
}
fn seam_coefficients(p: &Surface, axis: usize, high: bool) -> [[Point; 4]; 3] {
    let [lo, hi] = if axis == 0 {
        p.axes().0.domain()
    } else {
        p.axes().1.domain()
    };
    let h = hi - lo;
    let get = |s: usize, t: usize| p.poles()[if axis == 0 { 4 * t + s } else { 4 * s + t }];
    std::array::from_fn(|order| {
        std::array::from_fn(|t| {
            let [a, b, c] = if high {
                [get(3, t), get(2, t), get(1, t)]
            } else {
                [get(0, t), get(1, t), get(2, t)]
            };
            let sign = if high { 1. } else { -1. };
            match order {
                0 => a,
                1 => std::array::from_fn(|k| 3. * sign * (a[k] - b[k]) / h),
                _ => std::array::from_fn(|k| 6. * (a[k] - 2. * b[k] + c[k]) / (h * h)),
            }
        })
    })
}
/// Emit exact regular open boundary/corner limit native patches in addition
/// to the existing interior-only API, for the stated fixed-corner rules.
/// All original patch and edge identities persist and whole-seam polynomial
/// coefficient verification is performed, with independent dense sampling.
pub fn convert_open_boundary_subd(g: &RegularSubdGrid) -> R<NativeOpenBoundarySubdConversion> {
    let mut out = NativeOpenBoundarySubdConversion {
        patches: vec![],
        seams: vec![],
        original_boundary_edge_vertex_ids: vec![],
        max_source_position_gap_mm: 0.,
        max_source_first_second_jet_gap: 0.,
    };
    for j in 0..g.rows - 1 {
        for i in 0..g.cols - 1 {
            let p = boundary_patch(g, i, j)?;
            let b = bounds(g, i, j);
            for a in 0..=8 {
                for c in 0..=8 {
                    let uv = [
                        b[0][0] + (b[0][1] - b[0][0]) * a as f64 / 8.,
                        b[1][0] + (b[1][1] - b[1][0]) * c as f64 / 8.,
                    ];
                    let gap = gaps(
                        sample(&p.surface, uv)?,
                        open_boundary_subd_limit_jet(g, [i, j], uv)?,
                    );
                    check(gap)?;
                    out.max_source_position_gap_mm = out.max_source_position_gap_mm.max(gap[0]);
                    out.max_source_first_second_jet_gap =
                        out.max_source_first_second_jet_gap.max(gap[1]);
                }
            }
            out.patches.push(p);
            if j == 0 {
                out.original_boundary_edge_vertex_ids
                    .push([g.at(i, j).id, g.at(i + 1, j).id]);
            }
            if j + 2 == g.rows {
                out.original_boundary_edge_vertex_ids
                    .push([g.at(i + 1, j + 1).id, g.at(i, j + 1).id]);
            }
            if i == 0 {
                out.original_boundary_edge_vertex_ids
                    .push([g.at(i, j + 1).id, g.at(i, j).id]);
            }
            if i + 2 == g.cols {
                out.original_boundary_edge_vertex_ids
                    .push([g.at(i + 1, j).id, g.at(i + 1, j + 1).id]);
            }
        }
    }
    let cols = g.cols - 1;
    for p in &out.patches {
        let [i, j] = p.face_grid;
        for (neighbor, axis, edge) in [
            ([i + 1, j], 0, [g.at(i + 1, j).id, g.at(i + 1, j + 1).id]),
            ([i, j + 1], 1, [g.at(i, j + 1).id, g.at(i + 1, j + 1).id]),
        ] {
            if neighbor[0] >= cols || neighbor[1] >= g.rows - 1 {
                continue;
            }
            let q = &out.patches[neighbor[1] * cols + neighbor[0]];
            let a = seam_coefficients(&p.surface, axis, true);
            let b = seam_coefficients(&q.surface, axis, false);
            let residual: [f64; 3] = std::array::from_fn(|k| {
                (0..4)
                    .map(|t| distance(a[k][t], b[k][t]))
                    .fold(0., f64::max)
            });
            check([residual[0], residual[1].max(residual[2])])?;
            let mut sampled = 0.0_f64;
            let b = bounds(g, i, j);
            for k in 0..=16 {
                let mut uv = [0.; 2];
                uv[axis] = b[axis][1];
                uv[1 - axis] = b[1 - axis][0] + (b[1 - axis][1] - b[1 - axis][0]) * k as f64 / 16.;
                let gap = gaps(sample(&p.surface, uv)?, sample(&q.surface, uv)?);
                check(gap)?;
                sampled = sampled.max(gap[1]);
            }
            out.seams.push(BoundarySubdSeam {
                original_face_ids: [p.original_face_id, q.original_face_id],
                original_edge_vertex_ids: edge,
                position_coefficient_gap_mm: residual[0],
                cross_first_coefficient_gap: residual[1],
                cross_second_coefficient_gap: residual[2],
                sampled_first_second_jet_gap: sampled,
            });
        }
    }
    Ok(out)
}
/// Closed-form original Catmull-Clark limit at any actual regular-grid
/// control vertex, independent of converted surfaces or reflected stencils.
/// Can be applied to a truly subdivided source grid to check dense dyadic
/// stations on all original faces, including its exact physical boundary.
pub fn open_subd_control_vertex_limit(g: &RegularSubdGrid, vertex_grid: [usize; 2]) -> R<Point> {
    let [i, j] = vertex_grid;
    if i >= g.cols || j >= g.rows {
        return Err(SubdError::InvalidGrid);
    }
    let bx = i == 0 || i + 1 == g.cols;
    let by = j == 0 || j + 1 == g.rows;
    let p = g.at(i, j).point;
    if bx && by {
        return Ok(p);
    }
    let out = if bx || by {
        let [a, b] = if bx {
            [g.at(i, j - 1).point, g.at(i, j + 1).point]
        } else {
            [g.at(i - 1, j).point, g.at(i + 1, j).point]
        };
        std::array::from_fn(|k| (a[k] + 4. * p[k] + b[k]) / 6.)
    } else {
        let adjacent = [
            g.at(i - 1, j).point,
            g.at(i + 1, j).point,
            g.at(i, j - 1).point,
            g.at(i, j + 1).point,
        ];
        let diagonal = [
            g.at(i - 1, j - 1).point,
            g.at(i + 1, j - 1).point,
            g.at(i - 1, j + 1).point,
            g.at(i + 1, j + 1).point,
        ];
        std::array::from_fn(|k| {
            (16. * p[k]
                + 4. * adjacent.iter().map(|q| q[k]).sum::<f64>()
                + diagonal.iter().map(|q| q[k]).sum::<f64>())
                / 36.
        })
    };
    if out.iter().any(|x| !x.is_finite()) {
        return Err(SubdError::NumericRange);
    }
    Ok(out)
}
