//! Exact bounded convex polygon cap contact, including oblique intersections.
//! Original cap chart arithmetic and all halfspace classifications use
//! reduced checked rationals; world/native conversion happens only after
//! canonical topology has been determined.
use super::*;
use std::cmp::Ordering;

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct Rat {
    n: i128,
    d: i128,
}

fn gcd(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

impl Rat {
    const ZERO: Self = Self { n: 0, d: 1 };
    const ONE: Self = Self { n: 1, d: 1 };

    fn new(mut n: i128, mut d: i128) -> Option<Self> {
        if d == 0 || n == i128::MIN || d == i128::MIN {
            return None;
        }
        if d < 0 {
            n = -n;
            d = -d;
        }
        let g = i128::try_from(gcd(n.unsigned_abs(), d as u128)).ok()?;
        Some(Self { n: n / g, d: d / g })
    }

    /// Exact input-lattice admission, never round to a grid. Coordinates
    /// are finite binary fractions with at most 20 fractional bits and
    /// absolute extent <= 2^24. Computed intersections need not be dyadic.
    fn input(x: f64) -> Option<Self> {
        const SCALE: f64 = 1_048_576.;
        let s = x * SCALE;
        if !s.is_finite() || s.abs() > (1_u64 << 44) as f64 || s.fract() != 0. || s / SCALE != x {
            return None;
        }
        Self::new(s as i128, 1_048_576)
    }

    fn real(self) -> f64 {
        self.n as f64 / self.d as f64
    }

    fn add(self, b: Self) -> Option<Self> {
        let g = i128::try_from(gcd(self.d as u128, b.d as u128)).ok()?;
        let x = self.d / g;
        let y = b.d / g;
        Self::new(
            self.n.checked_mul(y)?.checked_add(b.n.checked_mul(x)?)?,
            x.checked_mul(b.d)?,
        )
    }

    fn sub(self, b: Self) -> Option<Self> {
        self.add(Self {
            n: b.n.checked_neg()?,
            d: b.d,
        })
    }

    fn mul(self, b: Self) -> Option<Self> {
        let g = i128::try_from(gcd(self.n.unsigned_abs(), b.d as u128)).ok()?;
        let h = i128::try_from(gcd(b.n.unsigned_abs(), self.d as u128)).ok()?;
        Self::new(
            (self.n / g).checked_mul(b.n / h)?,
            (self.d / h).checked_mul(b.d / g)?,
        )
    }

    fn div(self, b: Self) -> Option<Self> {
        self.mul(Self::new(b.d, b.n)?)
    }

    fn compare(self, b: Self) -> Option<Ordering> {
        Some(self.sub(b)?.n.cmp(&0))
    }
}

type Node = [Rat; 2];
type Ring = Vec<Node>;
type Pieces = Vec<Ring>;

fn input2(p: [f64; 2]) -> Option<Node> {
    Some([Rat::input(p[0])?, Rat::input(p[1])?])
}

fn delta(a: Node, b: Node) -> Option<Node> {
    Some([b[0].sub(a[0])?, b[1].sub(a[1])?])
}

fn determinant(a: Node, b: Node) -> Option<Rat> {
    a[0].mul(b[1])?.sub(a[1].mul(b[0])?)
}

fn side(a: Node, b: Node, p: Node) -> Option<Rat> {
    determinant(delta(a, b)?, delta(a, p)?)
}

fn double_area(r: &[Node]) -> Option<Rat> {
    let mut sum = Rat::ZERO;
    for pair in r.get(1..).unwrap_or_default().windows(2) {
        sum = sum.add(side(r[0], pair[0], pair[1])?)?;
    }
    Some(sum)
}

fn push(r: &mut Ring, p: Node) {
    if r.last() != Some(&p) {
        r.push(p);
    }
}

fn trim_end(r: &mut Ring) {
    if r.len() > 1 && r.first() == r.last() {
        r.pop();
    }
}

/// Split a convex ring by the directed line a->b. Distances and new
/// vertices are exact rationals including genuinely non-dyadic ratios.
fn clip(r: &[Node], a: Node, b: Node) -> Option<(Ring, Ring)> {
    let mut inside = Vec::new();
    let mut outside = Vec::new();
    for i in 0..r.len() {
        let p = r[i];
        let q = r[(i + 1) % r.len()];
        let sp = side(a, b, p)?;
        let sq = side(a, b, q)?;
        if sp.n >= 0 {
            push(&mut inside, p);
        }
        if sp.n <= 0 {
            push(&mut outside, p);
        }
        if sp.n.signum() * sq.n.signum() < 0 {
            let t = sp.div(sp.sub(sq)?)?;
            let d = delta(p, q)?;
            let hit = [p[0].add(t.mul(d[0])?)?, p[1].add(t.mul(d[1])?)?];
            if side(a, b, hit)? != Rat::ZERO || side(p, q, hit)? != Rat::ZERO {
                return None;
            }
            push(&mut inside, hit);
            push(&mut outside, hit);
        }
    }
    trim_end(&mut inside);
    trim_end(&mut outside);
    Some((inside, outside))
}

fn difference(a: &[Node], b: &[Node]) -> Option<(Pieces, Rat)> {
    let mut live = a.to_vec();
    let mut pieces = Vec::new();
    let mut area = Rat::ZERO;
    for i in 0..b.len() {
        let (inside, outside) = clip(&live, b[i], b[(i + 1) % b.len()])?;
        let outside_area = double_area(&outside)?;
        if outside_area.n < 0 {
            return None;
        }
        if outside_area.n > 0 {
            area = area.add(outside_area)?;
            pieces.push(outside);
        }
        live = inside;
        if double_area(&live)?.n == 0 {
            live.clear();
            break;
        }
    }
    let overlap = double_area(&live)?;
    // Exact coverage check proves no missing area from clipping.
    if overlap.n < 0 || area.add(overlap)? != double_area(a)? {
        return None;
    }
    Some((pieces, overlap))
}

fn parameter(a: Node, b: Node, p: Node) -> Option<Rat> {
    let k = (0..2).find(|&k| a[k] != b[k])?;
    p[k].sub(a[k])?.div(b[k].sub(a[k])?)
}

/// Canonical subdivision of an edge by every exact collinear point in
/// the arrangement. Numeric ordering is fallible checked rational
/// comparison; structural Ord is used only for identity maps.
fn subdivide(a: Node, b: Node, nodes: &BTreeSet<Node>) -> Option<Vec<(Node, Rat)>> {
    if a == b {
        return None;
    }
    let mut ordered: Vec<(Node, Rat)> = Vec::new();
    for &p in nodes {
        if side(a, b, p)? != Rat::ZERO {
            continue;
        }
        let t = parameter(a, b, p)?;
        if t.n < 0 || t.compare(Rat::ONE)? == Ordering::Greater {
            continue;
        }
        let mut i = ordered.len();
        while i > 0 && ordered[i - 1].1.compare(t)? == Ordering::Greater {
            i -= 1;
        }
        ordered.insert(i, (p, t));
    }
    if ordered.first()? != &(a, Rat::ZERO) || ordered.last()? != &(b, Rat::ONE) {
        return None;
    }
    Some(ordered)
}

#[derive(Clone, Copy)]
struct ExactChart {
    chart: Chart,
    sorted_axes: [usize; 2],
    origin: Node,
    extent: Node,
    domain: [[Rat; 2]; 2],
    plane: Rat,
}

impl ExactChart {
    fn new(face: &NativeSewFace, chart: Chart) -> Option<Self> {
        let p = face.region.surface().poles();
        let mut sorted_axes = chart.coordinates;
        sorted_axes.sort_unstable();
        let origin = input2(chart.coordinates.map(|k| p[0][k]))?;
        let end = input2([p[1][chart.coordinates[0]], p[2][chart.coordinates[1]]])?;
        Some(Self {
            chart,
            sorted_axes,
            origin,
            extent: delta(origin, end)?,
            domain: [input2(chart.domain[0])?, input2(chart.domain[1])?],
            plane: Rat::input(p[0][chart.plane])?,
        })
    }

    fn map(self, uv: [f64; 2]) -> Option<Node> {
        let uv = input2(uv)?;
        let mut p = [Rat::ZERO; 2];
        for i in 0..2 {
            let [lo, hi] = self.domain[i];
            let fraction = uv[i].sub(lo)?.div(hi.sub(lo)?)?;
            let k = self
                .sorted_axes
                .iter()
                .position(|&k| k == self.chart.coordinates[i])?;
            p[k] = self.origin[i].add(fraction.mul(self.extent[i])?)?;
        }
        Some(p)
    }

    fn world_node(self, p: Point) -> Option<Node> {
        if Rat::input(p[self.chart.plane])? != self.plane {
            return None;
        }
        input2(self.sorted_axes.map(|k| p[k]))
    }

    fn uv(self, p: Node) -> Option<[f64; 2]> {
        let mut uv = [0.; 2];
        for (i, u) in uv.iter_mut().enumerate() {
            let k = self
                .sorted_axes
                .iter()
                .position(|&k| k == self.chart.coordinates[i])?;
            let [lo, hi] = self.domain[i];
            let q = lo.add(
                p[k].sub(self.origin[i])?
                    .div(self.extent[i])?
                    .mul(hi.sub(lo)?)?,
            )?;
            let domain = self.chart.domain[i];
            *u = if q == lo {
                domain[0]
            } else if q == hi {
                domain[1]
            } else {
                let v = q.real();
                if q.compare(lo)? != Ordering::Greater
                    || q.compare(hi)? != Ordering::Less
                    || !(domain[0] < v && v < domain[1])
                {
                    return None;
                }
                v
            };
        }
        Some(uv)
    }
}

struct Cap {
    chart: ExactChart,
    ring: Ring,
    vertices: BTreeMap<u64, Node>,
    edges: BTreeSet<u64>,
}

impl Cap {
    fn new(face: &NativeSewFace, chart: Chart) -> Option<Self> {
        let chart = ExactChart::new(face, chart)?;
        let [outline] = face.region.loops() else {
            return None;
        };
        if !(3..=12).contains(&outline.len()) {
            return None;
        }
        let mut ring = Vec::new();
        let mut vertices = BTreeMap::new();
        let mut edges = BTreeSet::new();
        for (i, c) in outline.iter().enumerate() {
            let arc = face.arcs[i];
            if c.axis().degree() != 1
                || c.poles().len() != 2
                || c.weights() != [1., 1.]
                || !edges.insert(arc.edge_id)
            {
                return None;
            }
            let p = chart.map(c.poles()[0])?;
            let q = chart.map(c.poles()[1])?;
            if p == q || q != chart.map(outline[(i + 1) % outline.len()].poles()[0])? {
                return None;
            }
            for (id, n) in arc.vertices.into_iter().zip([p, q]) {
                if vertices.insert(id, n).is_some_and(|old| old != n) {
                    return None;
                }
            }
            ring.push(p);
        }
        if double_area(&ring)?.n < 0 {
            ring.reverse();
        }
        for i in 0..ring.len() {
            if side(
                ring[i],
                ring[(i + 1) % ring.len()],
                ring[(i + 2) % ring.len()],
            )?
            .n <= 0
            {
                return None; // strict convexity only
            }
        }
        Some(Self {
            chart,
            ring,
            vertices,
            edges,
        })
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
    fn arc(&mut self, key: Edge, v: [Vertex; 2]) -> NativeSewArc {
        let id = self.edges.len() as u64 + 1;
        NativeSewArc {
            edge_id: *self.edges.entry(key).or_insert(id),
            vertices: v.map(|p| {
                let id = self.vertices.len() as u64 + 1;
                *self.vertices.entry(p).or_insert(id)
            }),
        }
    }
    fn plane(&mut self, a: Node, b: Node) -> NativeSewArc {
        let mut key = [a, b];
        key.sort_unstable();
        self.arc(Edge::Plane(key), [Vertex::Plane(a), Vertex::Plane(b)])
    }
}

fn corner(s: &crate::nurbs::Surface, uv: [f64; 2]) -> Option<usize> {
    let domain = [s.axes().0.domain(), s.axes().1.domain()];
    let counts = [s.axes().0.pole_count(), s.axes().1.pole_count()];
    let i = |k: usize| {
        if uv[k] == domain[k][0] {
            Some(0)
        } else if uv[k] == domain[k][1] {
            Some(counts[k] - 1)
        } else {
            None
        }
    };
    Some(i(0)? + counts[0] * i(1)?)
}

fn split_arc(
    s: &crate::nurbs::Surface,
    curve: &UvCurve,
    cap: &Cap,
    a: Node,
    b: Node,
    nodes: &BTreeSet<Node>,
) -> R<Option<(Vec<UvCurve>, Vec<Node>)>> {
    if curve.axis().degree() != 1 || curve.poles().len() != 2 || curve.weights() != [1., 1.] {
        return Ok(None);
    }
    let p = curve.poles()[0];
    let q = curve.poles()[1];
    let Some(k) = (0..2).find(|&k| p[k] != q[k]) else {
        return Ok(None);
    };
    let axis = [s.axes().0, s.axes().1][k];
    if axis.degree() != 1 || axis.pole_count() != 2 || p[1 - k] != q[1 - k] {
        return Ok(None);
    }
    let [Some(i), Some(j)] = [p, q].map(|v| corner(s, v)) else {
        return Ok(None);
    };
    if s.weights()[i] != s.weights()[j]
        || cap.chart.world_node(s.poles()[i]) != Some(a)
        || cap.chart.world_node(s.poles()[j]) != Some(b)
    {
        return Ok(None);
    }
    let Some(points) = subdivide(a, b, nodes) else {
        return Ok(None);
    };
    let mut uv = Vec::new();
    for &(node, t) in &points {
        let v = if node == a {
            p
        } else if node == b {
            q
        } else {
            let mut v = p;
            v[k] += t.real() * (q[k] - p[k]);
            if !(p[k].min(q[k]) < v[k] && v[k] < p[k].max(q[k])) {
                return Ok(None);
            }
            v
        };
        uv.push(v);
    }
    let curves = uv
        .windows(2)
        .map(|w| UvCurve::new(curve.axis().clone(), w.to_vec(), vec![1.; 2]))
        .collect::<Result<_, _>>()?;
    Ok(Some((curves, points.into_iter().map(|(n, _)| n).collect())))
}

fn side_face(
    f: &NativeSewFace,
    operand: usize,
    cap: &Cap,
    nodes: &BTreeSet<Node>,
    names: &mut Names,
) -> R<Option<NativeSewFace>> {
    let mut out = f.clone();
    let mut rings = Vec::new();
    let mut arcs = Vec::new();
    let mut offset = 0;
    let mut changed = false;
    let vertex = |v| {
        cap.vertices
            .get(&v)
            .map_or(Vertex::Original(operand, v), |&n| Vertex::Plane(n))
    };
    for ring in f.region.loops() {
        let mut curves = Vec::new();
        for (i, c) in ring.iter().enumerate() {
            let arc = f.arcs[offset + i];
            if cap.edges.contains(&arc.edge_id) {
                let [Some(a), Some(b)] = arc.vertices.map(|v| cap.vertices.get(&v).copied()) else {
                    return Ok(None);
                };
                let Some((split, points)) = split_arc(f.region.surface(), c, cap, a, b, nodes)?
                else {
                    return Ok(None);
                };
                changed |= split.len() > 1;
                curves.extend(split);
                for pair in points.windows(2) {
                    arcs.push(names.plane(pair[0], pair[1]));
                }
            } else {
                curves.push(c.clone());
                arcs.push(names.arc(
                    Edge::Original(operand, arc.edge_id),
                    arc.vertices.map(vertex),
                ));
            }
        }
        rings.push(curves);
        offset += ring.len();
    }
    if changed {
        let outer = rings.remove(0);
        out.region = FreeTrimRegion::new(f.region.surface().clone(), outer, rings)?;
    }
    out.arcs = arcs;
    Ok(Some(out))
}

fn cap_piece(
    f: &NativeSewFace,
    cap: &Cap,
    ring: &[Node],
    nodes: &BTreeSet<Node>,
    names: &mut Names,
    tolerance: f64,
) -> R<Option<NativeSewFace>> {
    let mut r = Vec::new();
    for i in 0..ring.len() {
        let Some(split) = subdivide(ring[i], ring[(i + 1) % ring.len()], nodes) else {
            return Ok(None);
        };
        // Append starts only, because the next segment already starts at
        // the last node of this subdivision.
        r.extend(split.iter().take(split.len() - 1).map(|(p, _)| *p));
    }
    let ccw = f.region.ring_areas()?[0] > 0.;
    if ccw != cap.chart.chart.positive {
        r.reverse();
    }
    let axis = crate::nurbs::Axis::new(1, vec![0., 0., 1., 1.])?;
    let mut curves = Vec::new();
    let mut arcs = Vec::new();
    let scale = r
        .iter()
        .flatten()
        .map(|x| x.real().abs())
        .fold(1.0_f64, f64::max);
    let margin = tolerance + 128. * f64::EPSILON * scale;
    for i in 0..r.len() {
        let a = r[i];
        let b = r[(i + 1) % r.len()];
        if (a[0].real() - b[0].real()).hypot(a[1].real() - b[1].real()) <= margin {
            return Ok(None);
        }
        let [Some(p), Some(q)] = [a, b].map(|x| cap.chart.uv(x)) else {
            return Ok(None);
        };
        curves.push(UvCurve::new(axis.clone(), vec![p, q], vec![1.; 2])?);
        arcs.push(names.plane(a, b));
    }
    Ok(Some(NativeSewFace {
        id: f.id,
        region: FreeTrimRegion::new(f.region.surface().clone(), curves, vec![])?,
        reversed: f.reversed,
        arcs,
    }))
}

fn build(
    bodies: [&NativeHoledTrimShell; 2],
    indices: [usize; 2],
    caps: [Cap; 2],
    tolerance: f64,
) -> R<Option<NativeSolid>> {
    let (Some((a, overlap_a)), Some((b, overlap_b))) = (
        difference(&caps[0].ring, &caps[1].ring),
        difference(&caps[1].ring, &caps[0].ring),
    ) else {
        return Ok(None);
    };
    if overlap_a.n <= 0 || overlap_a != overlap_b {
        return Ok(None);
    }
    let pieces = [a, b];
    // One exact canonical arrangement: all perimeter and internal cut
    // vertices subdivide every coincident straight segment.
    let nodes: BTreeSet<_> = caps
        .iter()
        .flat_map(|c| c.ring.iter().copied())
        .chain(pieces.iter().flatten().flatten().copied())
        .collect();
    if nodes.len() > 256 {
        return Ok(None);
    }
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
            if i == indices[operand] {
                for piece in &pieces[operand] {
                    let Some(out) =
                        cap_piece(f, &caps[operand], piece, &nodes, &mut names, tolerance)?
                    else {
                        return Ok(None);
                    };
                    append(out, operand, f.id);
                }
            } else {
                let Some(out) = side_face(f, operand, &caps[operand], &nodes, &mut names)? else {
                    return Ok(None);
                };
                append(out, operand, f.id);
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
        let Some(pa) = Cap::new(fa, ca) else {
            continue;
        };
        for (j, fb) in b.faces().iter().enumerate() {
            let Some(cb) = Chart::from_face(fb) else {
                continue;
            };
            if !ca.same_plane(cb) {
                continue;
            }
            let Some(pb) = Cap::new(fb, cb) else {
                continue;
            };
            let k = ca.plane;
            let h = ca.origin[k];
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
            // Recreate first cap for each pair; no shared mutation.
            let Some(first) = Cap::new(fa, pa.chart.chart) else {
                continue;
            };
            if let Some(out) = build([a, b], [i, j], [first, pb], tolerance)? {
                let v = out.measure().volume_mm3;
                if !v.is_finite() || (v - va - vb).abs() > 1e-6 * va.max(vb) {
                    return Err(ShellBooleanError::InconsistentVolume { volume_mm3: v });
                }
                return Ok(Some(out));
            }
        }
    }
    Ok(None)
}
