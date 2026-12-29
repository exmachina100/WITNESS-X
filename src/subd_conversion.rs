//! Exact regular tensor Catmull-Clark limit conversion on admitted quad grids.
//! Open boundary and extraordinary-vertex limit patches are not emitted.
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
