//! Regularized orthogonal solid Booleans on a bounded exact-coordinate grid.
//! Native analytic planar faces; not a general curved B-rep or STEP kernel.
use crate::nurbs::{Axis, Surface};
use crate::{Error, Point};
use std::collections::{BTreeMap, BTreeSet};

pub(crate) const MAX_CUTS: usize = 33;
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
        // Each admitted box has one bit. A grid cell belongs to a box
        // exactly when all three interval memberships contain that bit.
        // The maximum 128 boxes fit in u128, including bit 127.
        let masks: [Vec<u128>; 3] = std::array::from_fn(|k| {
            cuts[k][..d[k]]
                .iter()
                .map(|&lo| {
                    boxes.iter().enumerate().fold(0u128, |mask, (i, b)| {
                        if lo >= b.min[k] && lo < b.max[k] {
                            mask | (1u128 << i)
                        } else {
                            mask
                        }
                    })
                })
                .collect()
        });
        let occupied = (0..d.iter().product())
            .map(|i| {
                let [x, y, z] = point(i, d);
                masks[0][x] & masks[1][y] & masks[2][z] != 0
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
        // In this combined cut grid a coordinate maps to the same source
        // interval for every cell on that axis. Compute each mapping once.
        let maps = |source: &Self| -> [Vec<Option<usize>>; 3] {
            let sd = dimensions(&source.cuts);
            std::array::from_fn(|k| {
                cuts[k][..d[k]]
                    .iter()
                    .map(|&lo| {
                        let n = source.cuts[k].partition_point(|&x| x <= lo);
                        if n == 0 || n > sd[k] {
                            None
                        } else {
                            Some(n - 1)
                        }
                    })
                    .collect()
            })
        };
        let a_maps = maps(self);
        let b_maps = maps(other);
        let a_d = dimensions(&self.cuts);
        let b_d = dimensions(&other.cuts);
        let contains = |p: GridPoint,
                        source: &Self,
                        map: &[Vec<Option<usize>>; 3],
                        sd: GridPoint| {
            match (map[0][p[0]], map[1][p[1]], map[2][p[2]]) {
                (Some(x), Some(y), Some(z)) => source.occupied[index([x, y, z], sd)],
                _ => false,
            }
        };
        let occupied = (0..d.iter().product())
            .map(|i| {
                let p = point(i, d);
                let a = contains(p, self, &a_maps, a_d);
                let b = contains(p, other, &b_maps, b_d);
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

/// Indexed, oriented boundary of an admitted orthogonal solid.
/// Indices are deterministic within this snapshot, not persistent across edits.
#[derive(Clone, Debug, PartialEq)]
pub struct BoundaryTopology {
    pub vertices: Vec<Point>,
    pub faces: Vec<[usize; 4]>,
    pub edges: Vec<BoundaryEdge>,
    pub shells: Vec<BoundaryShell>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BoundaryEdge {
    pub vertices: [usize; 2],
    pub faces: [usize; 2],
    pub forward: [bool; 2],
}

#[derive(Clone, Debug, PartialEq)]
pub struct BoundaryShell {
    pub faces: Vec<usize>,
    pub vertex_count: usize,
    pub edge_count: usize,
    pub euler_characteristic: isize,
    pub genus: usize,
    /// Outward material orientation: cavities have negative signed volume.
    pub signed_volume_mm3: f64,
}

impl OrthogonalSolid {
    /// Retain only coordinate planes that separate different occupancies.
    /// Empty results have no cuts. No tolerance or geometric refitting.
    pub fn compact(&self) -> Result<Self, Error> {
        if self.is_empty() {
            return Self::from_boxes(&[]);
        }
        let d = dimensions(&self.cuts);
        let mut cuts: [Vec<f64>; 3] = std::array::from_fn(|_| Vec::new());
        for (i, &active) in self.occupied.iter().enumerate() {
            if !active {
                continue;
            }
            let p = point(i, d);
            for k in 0..3 {
                for upper in [false, true] {
                    if !neighbor(p, d, k, upper).is_some_and(|q| self.occupied[index(q, d)]) {
                        cuts[k].push(self.cuts[k][p[k] + usize::from(upper)]);
                    }
                }
            }
        }
        sort_cuts(&mut cuts)?;
        let d = dimensions(&cuts);
        let occupied = (0..d.iter().product())
            .map(|i| self.contains_cell(coordinates(point(i, d), &cuts)))
            .collect();
        Self::build(cuts, occupied)
    }

    /// Occupied extent, excluding unused cutter coordinates. None if
    /// empty or if the enclosing Box3 measures cannot be represented.
    pub fn bounds(&self) -> Option<Box3> {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for face in &self.faces {
            for p in &face.vertices {
                for k in 0..3 {
                    lo[k] = lo[k].min(p[k]);
                    hi[k] = hi[k].max(p[k]);
                }
            }
        }
        Box3::new(lo, hi).ok()
    }

    /// Volume centroid. Sum normalized cell contributions relative to
    /// an occupied local origin, avoiding absolute-coordinate moments.
    pub fn centroid_mm(&self) -> Result<Option<Point>, Error> {
        if self.is_empty() {
            return Ok(None);
        }
        let d = dimensions(&self.cuts);
        let first = self
            .occupied
            .iter()
            .position(|&v| v)
            .ok_or(Error::ConstraintViolation)?;
        let origin = coordinates(point(first, d), &self.cuts);
        let mut sum = [0.0; 3];
        let mut correction = [0.0; 3];
        for (i, &active) in self.occupied.iter().enumerate() {
            if !active {
                continue;
            }
            let p = point(i, d);
            let delta: Point = std::array::from_fn(|k| self.cuts[k][p[k] + 1] - self.cuts[k][p[k]]);
            let weight = delta.iter().product::<f64>() / self.volume;
            for k in 0..3 {
                let offset = self.cuts[k][p[k]] - origin[k] + delta[k] * 0.5;
                let value = weight * offset - correction[k];
                let next = sum[k] + value;
                correction[k] = (next - sum[k]) - value;
                sum[k] = next;
            }
        }
        let result: Point = std::array::from_fn(|k| origin[k] + sum[k]);
        if !result.iter().all(|x| x.is_finite()) {
            return Err(Error::ConstraintViolation);
        }
        Ok(Some(result))
    }

    /// Extract conforming indexed quads, oriented edges and closed shell
    /// invariants. Independently cross-check signed boundary and cell volume.
    pub fn topology(&self) -> Result<BoundaryTopology, Error> {
        let mut ids = BTreeMap::new();
        let mut vertices = Vec::new();
        let mut faces = Vec::with_capacity(self.faces.len());
        for face in &self.faces {
            let q = face.vertices.map(|p| {
                *ids.entry(p.map(f64::to_bits)).or_insert_with(|| {
                    let i = vertices.len();
                    vertices.push(p);
                    i
                })
            });
            faces.push(q);
        }
        let mut incidence: BTreeMap<(usize, usize), Vec<(usize, bool)>> = BTreeMap::new();
        for (i, q) in faces.iter().enumerate() {
            for k in 0..4 {
                let (a, b) = (q[k], q[(k + 1) % 4]);
                incidence
                    .entry((a.min(b), a.max(b)))
                    .or_default()
                    .push((i, a < b));
            }
        }
        let mut edges = Vec::with_capacity(incidence.len());
        let mut graph = vec![Vec::new(); faces.len()];
        for ((a, b), uses) in incidence {
            if a == b || uses.len() != 2 || uses[0].1 == uses[1].1 || uses[0].0 == uses[1].0 {
                return Err(Error::ConstraintViolation);
            }
            let i = uses[0].0;
            let j = uses[1].0;
            let e = edges.len();
            edges.push(BoundaryEdge {
                vertices: [a, b],
                faces: [i, j],
                forward: [uses[0].1, uses[1].1],
            });
            graph[i].push((j, e));
            graph[j].push((i, e));
        }
        let mut seen = vec![false; faces.len()];
        let mut shells = Vec::new();
        let mut total = 0.0;
        let mut absolute_flux = 0.0;
        for start in 0..faces.len() {
            if seen[start] {
                continue;
            }
            let mut stack = vec![start];
            seen[start] = true;
            let mut fs = Vec::new();
            let mut vs = BTreeSet::new();
            let mut es = BTreeSet::new();
            let origin = vertices[faces[start][0]][0];
            let mut signed = 0.0;
            let mut correction = 0.0;
            while let Some(i) = stack.pop() {
                fs.push(i);
                vs.extend(faces[i]);
                let [a, b, _, d] = faces[i].map(|v| vertices[v]);
                // Flux of (x-origin,0,0) through the outward face.
                let normal_x = (b[1] - a[1]) * (d[2] - a[2]) - (b[2] - a[2]) * (d[1] - a[1]);
                let flux = (a[0] - origin) * normal_x;
                absolute_flux += flux.abs();
                let value = flux - correction;
                let next = signed + value;
                correction = (next - signed) - value;
                signed = next;
                for &(j, e) in &graph[i] {
                    es.insert(e);
                    if !seen[j] {
                        seen[j] = true;
                        stack.push(j);
                    }
                }
            }
            fs.sort_unstable();
            let chi = vs.len() as isize - es.len() as isize + fs.len() as isize;
            let twice_genus = 2 - chi;
            if twice_genus < 0 || twice_genus % 2 != 0 || !signed.is_finite() || signed == 0.0 {
                return Err(Error::ConstraintViolation);
            }
            total += signed;
            shells.push(BoundaryShell {
                faces: fs,
                vertex_count: vs.len(),
                edge_count: es.len(),
                euler_characteristic: chi,
                genus: (twice_genus / 2) as usize,
                signed_volume_mm3: signed,
            });
        }
        // Floating-point accumulation bound, not a geometric tolerance.
        let tolerance =
            128.0 * f64::EPSILON * (faces.len().max(1) as f64) * (absolute_flux + self.volume);
        if shells.len() != self.shells
            || !total.is_finite()
            || !tolerance.is_finite()
            || (total - self.volume).abs() > tolerance
        {
            return Err(Error::ConstraintViolation);
        }
        Ok(BoundaryTopology {
            vertices,
            faces,
            edges,
            shells,
        })
    }

    /// WXOS v1: mm, right-handed XYZ, exact little-endian cuts and
    /// x-fastest occupancy bytes. Native research format, not STEP.
    pub fn encode_wxos(&self) -> Vec<u8> {
        let mut out = Vec::with_capacity(
            12 + 8 * self.cuts.iter().map(Vec::len).sum::<usize>() + self.occupied.len(),
        );
        out.extend_from_slice(b"WXOS");
        out.extend_from_slice(&[1, 1, 1, 0]);
        out.extend(self.cuts.iter().map(|c| c.len() as u8));
        out.push(0);
        for &x in self.cuts.iter().flatten() {
            out.extend_from_slice(&x.to_le_bytes());
        }
        out.extend(self.occupied.iter().map(|&v| u8::from(v)));
        out
    }

    /// Strict bounded decoder. Reconstruct and revalidate the closed
    /// manifold rather than trusting serialized measures or face data.
    pub fn decode_wxos(bytes: &[u8]) -> Result<Self, Error> {
        if bytes.len() < 12
            || &bytes[..4] != b"WXOS"
            || bytes[4..8] != [1, 1, 1, 0]
            || bytes[11] != 0
        {
            return Err(Error::InvalidInput);
        }
        let n: [usize; 3] = std::array::from_fn(|k| bytes[8 + k] as usize);
        if n != [0; 3] && !n.iter().all(|&x| (2..=MAX_CUTS).contains(&x)) {
            return Err(Error::InvalidInput);
        }
        let count = n.iter().map(|x| x.saturating_sub(1)).product::<usize>();
        let end = 12 + 8 * n.iter().sum::<usize>();
        if bytes.len() != end + count {
            return Err(Error::InvalidInput);
        }
        let mut offset = 12;
        let mut cuts: [Vec<f64>; 3] = std::array::from_fn(|_| Vec::new());
        for k in 0..3 {
            for _ in 0..n[k] {
                let value = f64::from_le_bytes(
                    bytes[offset..offset + 8]
                        .try_into()
                        .map_err(|_| Error::InvalidInput)?,
                );
                offset += 8;
                if !value.is_finite() || value.to_bits() == (-0.0_f64).to_bits() {
                    return Err(Error::InvalidInput);
                }
                cuts[k].push(value);
            }
            if !cuts[k].windows(2).all(|w| measure(w[1] - w[0])) {
                return Err(Error::InvalidInput);
            }
        }
        let occupied = bytes[end..]
            .iter()
            .map(|&v| match v {
                0 => Ok(false),
                1 => Ok(true),
                _ => Err(Error::InvalidInput),
            })
            .collect::<Result<Vec<_>, _>>()?;
        Self::build(cuts, occupied)
    }
}

impl OrthogonalSolid {
    fn common_cuts(&self, other: &Self) -> Result<[Vec<f64>; 3], Error> {
        let mut cuts =
            std::array::from_fn(|k| self.cuts[k].iter().chain(&other.cuts[k]).copied().collect());
        sort_cuts(&mut cuts)?;
        Ok(cuts)
    }

    /// Exact regularized volume containment without constructing an
    /// intermediate potentially nonmanifold Boolean result.
    pub fn contains_solid(&self, other: &Self) -> Result<bool, Error> {
        if other.is_empty() {
            return Ok(true);
        }
        if self.is_empty() {
            return Ok(false);
        }
        let cuts = self.common_cuts(other)?;
        let d = dimensions(&cuts);
        Ok((0..d.iter().product()).all(|i| {
            let p = coordinates(point(i, d), &cuts);
            !other.contains_cell(p) || self.contains_cell(p)
        }))
    }

    /// Positive-volume intersection predicate. Boundary-only contact
    /// does not consume protected clearance volume.
    pub fn overlaps_volume(&self, other: &Self) -> Result<bool, Error> {
        if self.is_empty() || other.is_empty() {
            return Ok(false);
        }
        let cuts = self.common_cuts(other)?;
        let d = dimensions(&cuts);
        Ok((0..d.iter().product()).any(|i| {
            let p = coordinates(point(i, d), &cuts);
            self.contains_cell(p) && other.contains_cell(p)
        }))
    }
}

const MAX_GUARDS: usize = 16;
const MAX_EDITS: usize = 16;
const MAX_HISTORY: usize = 32;
static NEXT_SOLID_DOCUMENT: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(1);

/// Immutable exact-volume policy. Material must remain contained;
/// clearance must have no positive-volume overlap with the candidate.
#[derive(Clone, Debug, Default)]
pub struct SolidGuards {
    material: Vec<OrthogonalSolid>,
    clearance: Vec<OrthogonalSolid>,
}

impl SolidGuards {
    pub fn new(
        material: Vec<OrthogonalSolid>,
        clearance: Vec<OrthogonalSolid>,
    ) -> Result<Self, Error> {
        if material.len() > MAX_GUARDS || clearance.len() > MAX_GUARDS {
            return Err(Error::InvalidInput);
        }
        for m in &material {
            for c in &clearance {
                if m.overlaps_volume(c)? {
                    return Err(Error::ConstraintViolation);
                }
            }
        }
        Ok(Self {
            material,
            clearance,
        })
    }

    pub fn validate(&self, solid: &OrthogonalSolid) -> Result<(), Error> {
        for m in &self.material {
            if !solid.contains_solid(m)? {
                return Err(Error::ConstraintViolation);
            }
        }
        for c in &self.clearance {
            if solid.overlaps_volume(c)? {
                return Err(Error::ConstraintViolation);
            }
        }
        Ok(())
    }
}

#[derive(Clone, Debug)]
pub struct SolidEdit {
    op: BooleanOp,
    tool: OrthogonalSolid,
}

impl SolidEdit {
    pub fn new(op: BooleanOp, tool: OrthogonalSolid) -> Self {
        Self { op, tool }
    }
}

/// Snapshot-qualified reference, not a persistent cross-edit identifier.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SolidFaceRef {
    document_id: u64,
    revision: u64,
    index: usize,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolidEditReport {
    pub before_volume_mm3: f64,
    pub after_volume_mm3: f64,
    pub body_count: usize,
    pub shell_count: usize,
}

/// Private candidate and replay recipe prevent unvalidated mutation.
#[derive(Debug)]
pub struct SolidProposal {
    document_id: u64,
    base_revision: u64,
    edits: Vec<SolidEdit>,
    candidate: OrthogonalSolid,
    report: SolidEditReport,
}

impl SolidProposal {
    pub fn base_revision(&self) -> u64 {
        self.base_revision
    }

    pub fn candidate(&self) -> &OrthogonalSolid {
        &self.candidate
    }

    pub fn report(&self) -> &SolidEditReport {
        &self.report
    }
}

/// Revision-safe editing for bounded orthogonal solids. No production
/// document adapter, general curved B-rep, or persistent face naming.
#[derive(Debug)]
pub struct SolidDocument {
    id: u64,
    revision: u64,
    solid: OrthogonalSolid,
    guards: SolidGuards,
    undo: Vec<OrthogonalSolid>,
    redo: Vec<OrthogonalSolid>,
}

fn push_history(history: &mut Vec<OrthogonalSolid>, solid: OrthogonalSolid) {
    if history.len() == MAX_HISTORY {
        history.remove(0);
    }
    history.push(solid);
}

impl SolidDocument {
    pub fn new(solid: OrthogonalSolid, guards: SolidGuards) -> Result<Self, Error> {
        guards.validate(&solid)?;
        solid.topology()?;
        let id = NEXT_SOLID_DOCUMENT
            .try_update(
                std::sync::atomic::Ordering::Relaxed,
                std::sync::atomic::Ordering::Relaxed,
                |x| x.checked_add(1),
            )
            .map_err(|_| Error::RevisionExhausted)?;
        Ok(Self {
            id,
            revision: 0,
            solid,
            guards,
            undo: Vec::new(),
            redo: Vec::new(),
        })
    }

    pub fn revision(&self) -> u64 {
        self.revision
    }

    pub fn solid(&self) -> &OrthogonalSolid {
        &self.solid
    }

    pub fn face_ref(&self, index: usize) -> Result<SolidFaceRef, Error> {
        if index >= self.solid.faces().len() {
            return Err(Error::InvalidInput);
        }
        Ok(SolidFaceRef {
            document_id: self.id,
            revision: self.revision,
            index,
        })
    }

    pub fn resolve_face(&self, reference: SolidFaceRef) -> Result<&BoundaryFace, Error> {
        if reference.document_id != self.id || reference.revision != self.revision {
            return Err(Error::StaleProposal);
        }
        self.solid
            .faces()
            .get(reference.index)
            .ok_or(Error::InvalidInput)
    }

    fn evaluate(&self, edits: &[SolidEdit]) -> Result<(OrthogonalSolid, SolidEditReport), Error> {
        if edits.is_empty() || edits.len() > MAX_EDITS {
            return Err(Error::InvalidInput);
        }
        let mut candidate = self.solid.clone();
        for edit in edits {
            candidate = candidate.boolean(&edit.tool, edit.op)?.compact()?;
            self.guards.validate(&candidate)?;
            candidate.topology()?;
        }
        let report = SolidEditReport {
            before_volume_mm3: self.solid.volume_mm3(),
            after_volume_mm3: candidate.volume_mm3(),
            body_count: candidate.body_count(),
            shell_count: candidate.shell_count(),
        };
        Ok((candidate, report))
    }

    pub fn preview(&self, edits: &[SolidEdit]) -> Result<SolidProposal, Error> {
        let (candidate, report) = self.evaluate(edits)?;
        Ok(SolidProposal {
            document_id: self.id,
            base_revision: self.revision,
            edits: edits.to_vec(),
            candidate,
            report,
        })
    }

    pub fn commit(&mut self, proposal: SolidProposal) -> Result<(), Error> {
        if proposal.document_id != self.id || proposal.base_revision != self.revision {
            return Err(Error::StaleProposal);
        }
        let revision = self
            .revision
            .checked_add(1)
            .ok_or(Error::RevisionExhausted)?;
        let (candidate, report) = self.evaluate(&proposal.edits)?;
        if candidate != proposal.candidate || report != proposal.report {
            return Err(Error::ConstraintViolation);
        }
        push_history(
            &mut self.undo,
            std::mem::replace(&mut self.solid, candidate),
        );
        self.redo.clear();
        self.revision = revision;
        Ok(())
    }

    pub fn undo(&mut self) -> Result<(), Error> {
        let revision = self
            .revision
            .checked_add(1)
            .ok_or(Error::RevisionExhausted)?;
        let prior = self.undo.last().ok_or(Error::InvalidInput)?;
        self.guards.validate(prior)?;
        prior.topology()?;
        let prior = self.undo.pop().ok_or(Error::InvalidInput)?;
        push_history(&mut self.redo, std::mem::replace(&mut self.solid, prior));
        self.revision = revision;
        Ok(())
    }

    pub fn redo(&mut self) -> Result<(), Error> {
        let revision = self
            .revision
            .checked_add(1)
            .ok_or(Error::RevisionExhausted)?;
        let next = self.redo.last().ok_or(Error::InvalidInput)?;
        self.guards.validate(next)?;
        next.topology()?;
        let next = self.redo.pop().ok_or(Error::InvalidInput)?;
        push_history(&mut self.undo, std::mem::replace(&mut self.solid, next));
        self.revision = revision;
        Ok(())
    }
}

impl OrthogonalSolid {
    /// Reconstruct a finite regularized orthogonal volume from outward
    /// oriented, axis-aligned rectangular boundary patches. Every input
    /// patch must be covered exactly once by the reconstructed boundary.
    /// No snapping, proximity welding, or arbitrary curved geometry.
    pub fn from_oriented_rectangles(rectangles: &[[Point; 4]]) -> Result<Self, Error> {
        if rectangles.is_empty() || rectangles.len() > 4096 {
            return Err(Error::InvalidInput);
        }
        let mut cuts: [Vec<f64>; 3] = std::array::from_fn(|_| Vec::new());
        for q in rectangles {
            for p in q {
                for k in 0..3 {
                    if !p[k].is_finite() {
                        return Err(Error::InvalidInput);
                    }
                    cuts[k].push(if p[k] == 0.0 { 0.0 } else { p[k] });
                }
            }
        }
        sort_cuts(&mut cuts)?;
        let d = dimensions(&cuts);
        if d.contains(&0) {
            return Err(Error::InvalidInput);
        }
        let mut tiles = BTreeMap::<[usize; 4], bool>::new();
        for q in rectangles {
            let mut v = [[0_usize; 3]; 4];
            for (i, p) in q.iter().enumerate() {
                for k in 0..3 {
                    let x = if p[k] == 0.0 { 0.0 } else { p[k] };
                    v[i][k] = cuts[k]
                        .binary_search_by(|a| a.total_cmp(&x))
                        .map_err(|_| Error::InvalidInput)?;
                }
            }
            let lo: GridPoint = std::array::from_fn(|k| v.iter().map(|p| p[k]).min().unwrap_or(0));
            let hi: GridPoint = std::array::from_fn(|k| v.iter().map(|p| p[k]).max().unwrap_or(0));
            let fixed: Vec<_> = (0..3).filter(|&k| lo[k] == hi[k]).collect();
            if fixed.len() != 1 {
                return Err(Error::InvalidInput);
            }
            let k = fixed[0];
            let a = (k + 1) % 3;
            let b = (k + 2) % 3;
            let mut corners = BTreeSet::new();
            for i in 0..4 {
                let p = v[i];
                if !corners.insert(p)
                    || (0..3).any(|j| p[j] != lo[j] && p[j] != hi[j])
                    || (0..3).filter(|&j| p[j] != v[(i + 1) % 4][j]).count() != 1
                {
                    return Err(Error::InvalidInput);
                }
            }
            let ab = |i: usize, j: usize| v[i][j] as i32 - v[0][j] as i32;
            let sign = ab(1, a) * ab(3, b) - ab(1, b) * ab(3, a);
            if sign == 0 {
                return Err(Error::InvalidInput);
            }
            let upper = sign > 0;
            for i in lo[a]..hi[a] {
                for j in lo[b]..hi[b] {
                    if tiles.insert([k, lo[k], i, j], upper).is_some() {
                        return Err(Error::ConstraintViolation);
                    }
                }
            }
        }
        // Sweep each open YZ cell column. A negative-X face enters
        // material, a positive-X face exits. Check oriented crossings.
        let mut occupied = vec![false; d.iter().product()];
        for z in 0..d[2] {
            for y in 0..d[1] {
                let mut inside = false;
                for x in 0..=d[0] {
                    if let Some(&upper) = tiles.get(&[0, x, y, z]) {
                        if upper != inside {
                            return Err(Error::ConstraintViolation);
                        }
                        inside = !inside;
                    }
                    if x < d[0] {
                        occupied[index([x, y, z], d)] = inside;
                    }
                }
                if inside {
                    return Err(Error::ConstraintViolation);
                }
            }
        }
        if !occupied.iter().any(|&v| v) {
            return Err(Error::ConstraintViolation);
        }
        // Independent complete boundary inventory in all three axes.
        // Reject internal, missing, reversed and extraneous input tiles.
        for (i, &active) in occupied.iter().enumerate() {
            if !active {
                continue;
            }
            let p = point(i, d);
            for k in 0..3 {
                for upper in [false, true] {
                    if neighbor(p, d, k, upper).is_some_and(|q| occupied[index(q, d)]) {
                        continue;
                    }
                    let key = [k, p[k] + usize::from(upper), p[(k + 1) % 3], p[(k + 2) % 3]];
                    if tiles.remove(&key) != Some(upper) {
                        return Err(Error::ConstraintViolation);
                    }
                }
            }
        }
        if !tiles.is_empty() {
            return Err(Error::ConstraintViolation);
        }
        // The native builder additionally checks exact edge incidence
        // and cyclic vertex links, including point/edge-only contacts.
        Self::build(cuts, occupied)
    }
}
