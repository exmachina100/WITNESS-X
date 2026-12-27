//! Regularized orthogonal solid Booleans on a bounded exact-coordinate grid.
//! Native analytic planar faces; not a general curved B-rep or STEP kernel.
use crate::nurbs::{Axis, Surface};
use crate::{Error, Point};
use std::collections::{BTreeMap, BTreeSet};

const MAX_CUTS: usize = 33;
const MAX_BOXES: usize = 128;
type GridPoint = [usize; 3];

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Box3 {
    min: Point,
    max: Point,
}

impl Box3 {
    pub fn new(min: Point, max: Point) -> Result<Self, Error> {
        let canonical = |x: f64| if x == 0.0 { 0.0 } else { x };
        let min = min.map(canonical);
        let max = max.map(canonical);
        if !min.iter().chain(&max).all(|x| x.is_finite()) {
            return Err(Error::InvalidInput);
        }
        let d: Point = std::array::from_fn(|k| max[k] - min[k]);
        if !d.iter().all(|&x| x.is_finite() && x > 0.0)
            || !measure(d[0] * d[1] * d[2])
            || !measure(d[0] * d[1])
            || !measure(d[0] * d[2])
            || !measure(d[1] * d[2])
        {
            return Err(Error::InvalidInput);
        }
        Ok(Self { min, max })
    }

    pub fn min(&self) -> Point {
        self.min
    }

    pub fn max(&self) -> Point {
        self.max
    }
}

fn measure(x: f64) -> bool {
    x.is_finite() && x > 0.0
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BooleanOp {
    Union,
    Intersection,
    Difference,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PointLocation {
    Inside,
    Boundary,
    Outside,
}

/// An outward-oriented exact planar boundary quadrilateral.
#[derive(Clone, Debug, PartialEq)]
pub struct BoundaryFace {
    vertices: [Point; 4],
}

impl BoundaryFace {
    pub fn vertices(&self) -> &[Point; 4] {
        &self.vertices
    }

    /// Unit-domain bilinear NURBS, with outward UV orientation.
    pub fn surface(&self) -> Result<Surface, Error> {
        let axis = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0])?;
        let [a, b, c, d] = self.vertices;
        Surface::new(axis.clone(), axis, vec![a, b, d, c], vec![1.0; 4])
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct OrthogonalSolid {
    cuts: [Vec<f64>; 3],
    occupied: Vec<bool>,
    faces: Vec<BoundaryFace>,
    volume: f64,
    area: f64,
    bodies: usize,
    shells: usize,
}

fn dimensions(cuts: &[Vec<f64>; 3]) -> GridPoint {
    std::array::from_fn(|k| cuts[k].len().saturating_sub(1))
}

fn index(p: GridPoint, d: GridPoint) -> usize {
    (p[2] * d[1] + p[1]) * d[0] + p[0]
}

fn point(i: usize, d: GridPoint) -> GridPoint {
    [i % d[0], (i / d[0]) % d[1], i / (d[0] * d[1])]
}

fn neighbor(p: GridPoint, d: GridPoint, k: usize, upper: bool) -> Option<GridPoint> {
    let mut q = p;
    q[k] = if upper {
        p[k].checked_add(1)?
    } else {
        p[k].checked_sub(1)?
    };
    (q[k] < d[k]).then_some(q)
}

fn coordinates(p: GridPoint, cuts: &[Vec<f64>; 3]) -> Point {
    std::array::from_fn(|k| cuts[k][p[k]])
}

fn sort_cuts(cuts: &mut [Vec<f64>; 3]) -> Result<(), Error> {
    for axis in cuts {
        axis.sort_by(f64::total_cmp);
        axis.dedup();
        if axis.len() > MAX_CUTS || !axis.windows(2).all(|w| measure(w[1] - w[0])) {
            return Err(Error::InvalidInput);
        }
    }
    Ok(())
}

fn quad(p: GridPoint, k: usize, upper: bool) -> [GridPoint; 4] {
    let mut a = p;
    if upper {
        a[k] += 1;
    }
    let mut b = a;
    let mut c = a;
    let mut d = a;
    b[(k + 1) % 3] += 1;
    c[(k + 1) % 3] += 1;
    c[(k + 2) % 3] += 1;
    d[(k + 2) % 3] += 1;
    if upper {
        [a, b, c, d]
    } else {
        [a, d, c, b]
    }
}

fn count_bodies(occupied: &[bool], d: GridPoint) -> usize {
    let mut seen = vec![false; occupied.len()];
    let mut count = 0;
    for (i, &active) in occupied.iter().enumerate() {
        if !active || seen[i] {
            continue;
        }
        count += 1;
        seen[i] = true;
        let mut stack = vec![i];
        while let Some(j) = stack.pop() {
            for k in 0..3 {
                for upper in [false, true] {
                    if let Some(q) = neighbor(point(j, d), d, k, upper) {
                        let q = index(q, d);
                        if occupied[q] && !seen[q] {
                            seen[q] = true;
                            stack.push(q);
                        }
                    }
                }
            }
        }
    }
    count
}

/// Edge incidences must be opposite and paired. Every boundary vertex
/// must have a single cyclic link; disconnected links detect point-only
/// contacts even when all edge incidences look manifold.
fn validate_shells(quads: &[[GridPoint; 4]]) -> Result<usize, Error> {
    type Edge = (GridPoint, GridPoint);
    let mut edges: BTreeMap<Edge, Vec<(usize, bool)>> = BTreeMap::new();
    for (i, q) in quads.iter().enumerate() {
        for k in 0..4 {
            let (a, b) = (q[k], q[(k + 1) % 4]);
            let forward = a < b;
            let edge = if forward { (a, b) } else { (b, a) };
            let uses = edges.entry(edge).or_default();
            uses.push((i, forward));
            if uses.len() > 2 {
                return Err(Error::ConstraintViolation);
            }
        }
    }
    let mut graph = vec![Vec::new(); quads.len()];
    let mut links: BTreeMap<GridPoint, Vec<(usize, usize)>> = BTreeMap::new();
    for ((a, b), uses) in edges {
        if uses.len() != 2 || uses[0].1 == uses[1].1 {
            return Err(Error::ConstraintViolation);
        }
        let (i, j) = (uses[0].0, uses[1].0);
        graph[i].push(j);
        graph[j].push(i);
        links.entry(a).or_default().push((i, j));
        links.entry(b).or_default().push((i, j));
    }
    for pairs in links.values() {
        let mut local: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for &(i, j) in pairs {
            local.entry(i).or_default().push(j);
            local.entry(j).or_default().push(i);
        }
        if local.values().any(|v| v.len() != 2) {
            return Err(Error::ConstraintViolation);
        }
        let start = *local.keys().next().ok_or(Error::ConstraintViolation)?;
        let mut seen = BTreeSet::new();
        let mut stack = vec![start];
        while let Some(i) = stack.pop() {
            if seen.insert(i) {
                stack.extend(local[&i].iter().copied());
            }
        }
        if seen.len() != local.len() {
            return Err(Error::ConstraintViolation);
        }
    }
    let mut seen = vec![false; graph.len()];
    let mut shells = 0;
    for i in 0..graph.len() {
        if seen[i] {
            continue;
        }
        shells += 1;
        seen[i] = true;
        let mut stack = vec![i];
        while let Some(j) = stack.pop() {
            for &q in &graph[j] {
                if !seen[q] {
                    seen[q] = true;
                    stack.push(q);
                }
            }
        }
    }
    Ok(shells)
}

impl OrthogonalSolid {
    /// Construct a regularized union of boxes. No rounding or snapping of
    /// input coordinates. Limits: 128 boxes, 33 cuts per dimension.
    pub fn from_boxes(boxes: &[Box3]) -> Result<Self, Error> {
        if boxes.len() > MAX_BOXES {
            return Err(Error::InvalidInput);
        }
        let mut cuts =
            std::array::from_fn(|k| boxes.iter().flat_map(|b| [b.min[k], b.max[k]]).collect());
        sort_cuts(&mut cuts)?;
        let d = dimensions(&cuts);
        let occupied = (0..d.iter().product())
            .map(|i| {
                let lo = coordinates(point(i, d), &cuts);
                boxes
                    .iter()
                    .any(|b| (0..3).all(|k| lo[k] >= b.min[k] && lo[k] < b.max[k]))
            })
            .collect();
        Self::build(cuts, occupied)
    }

    fn build(cuts: [Vec<f64>; 3], occupied: Vec<bool>) -> Result<Self, Error> {
        let d = dimensions(&cuts);
        let mut volume = 0.0;
        let mut area = 0.0;
        let mut quads = Vec::new();
        for (i, &active) in occupied.iter().enumerate() {
            if !active {
                continue;
            }
            let p = point(i, d);
            let delta: Point = std::array::from_fn(|k| cuts[k][p[k] + 1] - cuts[k][p[k]]);
            let cell_volume = delta.iter().product::<f64>();
            if !measure(cell_volume) {
                return Err(Error::ConstraintViolation);
            }
            volume += cell_volume;
            for k in 0..3 {
                for upper in [false, true] {
                    if neighbor(p, d, k, upper).is_some_and(|q| occupied[index(q, d)]) {
                        continue;
                    }
                    let face_area = delta[(k + 1) % 3] * delta[(k + 2) % 3];
                    if !measure(face_area) {
                        return Err(Error::ConstraintViolation);
                    }
                    area += face_area;
                    quads.push(quad(p, k, upper));
                }
            }
        }
        if !volume.is_finite() || !area.is_finite() {
            return Err(Error::ConstraintViolation);
        }
        let shells = validate_shells(&quads)?;
        let bodies = count_bodies(&occupied, d);
        let faces = quads
            .into_iter()
            .map(|q| BoundaryFace {
                vertices: q.map(|p| coordinates(p, &cuts)),
            })
            .collect();
        Ok(Self {
            cuts,
            occupied,
            faces,
            volume,
            area,
            bodies,
            shells,
        })
    }

    fn contains_cell(&self, lo: Point) -> bool {
        let d = dimensions(&self.cuts);
        let mut p = [0; 3];
        for k in 0..3 {
            let n = self.cuts[k].partition_point(|&x| x <= lo[k]);
            if n == 0 || n > d[k] {
                return false;
            }
            p[k] = n - 1;
        }
        self.occupied[index(p, d)]
    }

    /// Regularized set operation. Grid boundaries alone carry no volume.
    /// Reject results with nonmanifold boundary edges or vertex links.
    pub fn boolean(&self, other: &Self, op: BooleanOp) -> Result<Self, Error> {
        let mut cuts =
            std::array::from_fn(|k| self.cuts[k].iter().chain(&other.cuts[k]).copied().collect());
        sort_cuts(&mut cuts)?;
        let d = dimensions(&cuts);
        let occupied = (0..d.iter().product())
            .map(|i| {
                let lo = coordinates(point(i, d), &cuts);
                let a = self.contains_cell(lo);
                let b = other.contains_cell(lo);
                match op {
                    BooleanOp::Union => a || b,
                    BooleanOp::Intersection => a && b,
                    BooleanOp::Difference => a && !b,
                }
            })
            .collect();
        Self::build(cuts, occupied)
    }

    /// Exact-coordinate classification of the closure of occupied cells.
    /// At a grid plane inspect both adjacent cells, including outside.
    pub fn classify(&self, p: Point) -> Result<PointLocation, Error> {
        if !p.iter().all(|x| x.is_finite()) {
            return Err(Error::InvalidInput);
        }
        let p = p.map(|x| if x == 0.0 { 0.0 } else { x });
        let d = dimensions(&self.cuts);
        let mut choices: [Vec<Option<usize>>; 3] = std::array::from_fn(|_| Vec::new());
        for (k, values) in choices.iter_mut().enumerate() {
            match self.cuts[k].binary_search_by(|x| x.total_cmp(&p[k])) {
                Ok(i) => {
                    values.push(i.checked_sub(1));
                    values.push((i < d[k]).then_some(i));
                }
                Err(i) if i > 0 && i <= d[k] => values.push(Some(i - 1)),
                Err(_) => return Ok(PointLocation::Outside),
            }
        }
        let mut any = false;
        let mut all = true;
        for &x in &choices[0] {
            for &y in &choices[1] {
                for &z in &choices[2] {
                    let active = match (x, y, z) {
                        (Some(i), Some(j), Some(k)) => self.occupied[index([i, j, k], d)],
                        _ => false,
                    };
                    any |= active;
                    all &= active;
                }
            }
        }
        Ok(if all && any {
            PointLocation::Inside
        } else if any {
            PointLocation::Boundary
        } else {
            PointLocation::Outside
        })
    }

    pub fn volume_mm3(&self) -> f64 {
        self.volume
    }
    pub fn area_mm2(&self) -> f64 {
        self.area
    }
    pub fn faces(&self) -> &[BoundaryFace] {
        &self.faces
    }
    pub fn body_count(&self) -> usize {
        self.bodies
    }
    pub fn shell_count(&self) -> usize {
        self.shells
    }
    pub fn is_empty(&self) -> bool {
        self.bodies == 0
    }
}
