//! Opt-in read-only rectangular planar ADVANCED_FACE with one direct
//! CIRCLE hole, or opt-in bounded multiple holes. No polygon substitution or pcurve/shell promotion.
use super::*;
use crate::{
    nurbs::Surface,
    trim::{FreeTrimRegion, TrimLocation, UvCurve},
};

type Uv = [f64; 2];
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CircularPlanarArcSource {
    edge: u64,
    oriented_edge: u64,
    bound: u64,
    face_forward: bool,
    region_span: [f64; 2],
}
impl CircularPlanarArcSource {
    pub fn edge_id(&self) -> u64 {
        self.edge
    }
    pub fn oriented_edge_id(&self) -> u64 {
        self.oriented_edge
    }
    pub fn bound_id(&self) -> u64 {
        self.bound
    }
    /// Direction of the original material face traversal after FACE_BOUND orientation.
    pub fn face_forward(&self) -> bool {
        self.face_forward
    }
    /// Directed interval in the original edge's native rational fraction,
    /// not the equal-angle analytic jet parameter for circular edges.
    pub fn region_span(&self) -> [f64; 2] {
        self.region_span
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct CircularPlanarStepFace {
    id: u64,
    surface: u64,
    bounds: [u64; 2],
    normal: Point,
    area: f64,
    region: FreeTrimRegion,
    sources: [Vec<CircularPlanarArcSource>; 2],
}
impl CircularPlanarStepFace {
    pub fn id(&self) -> u64 {
        self.id
    }
    pub fn surface_id(&self) -> u64 {
        self.surface
    }
    pub fn bound_ids(&self) -> [u64; 2] {
        self.bounds
    }
    pub fn normal(&self) -> Point {
        self.normal
    }
    /// Analytic original source rectangle minus circular hole, in mm².
    pub fn area_mm2(&self) -> f64 {
        self.area
    }
    pub fn region(&self) -> &FreeTrimRegion {
        &self.region
    }
    pub fn arc_sources(&self, ring: usize) -> Option<&[CircularPlanarArcSource]> {
        self.sources.get(ring).map(Vec::as_slice)
    }
    pub fn classify(&self, uv: Uv) -> Result<TrimLocation, StepError> {
        Ok(self.region.classify(uv)?)
    }
}

/// Separate variable-hole read-only face. The original two-bound result
/// and single-hole API keep their exact public shape and admission limit.
#[derive(Clone, Debug, PartialEq)]
pub struct MultiCircularPlanarStepFace {
    id: u64,
    surface: u64,
    bounds: Vec<u64>,
    normal: Point,
    area: f64,
    region: FreeTrimRegion,
    sources: Vec<Vec<CircularPlanarArcSource>>,
}
impl MultiCircularPlanarStepFace {
    pub fn id(&self) -> u64 {
        self.id
    }
    pub fn surface_id(&self) -> u64 {
        self.surface
    }
    /// Outer first, followed by holes in their original face bound order.
    pub fn bound_ids(&self) -> &[u64] {
        &self.bounds
    }
    pub fn normal(&self) -> Point {
        self.normal
    }
    pub fn area_mm2(&self) -> f64 {
        self.area
    }
    pub fn region(&self) -> &FreeTrimRegion {
        &self.region
    }
    pub fn arc_sources(&self, ring: usize) -> Option<&[CircularPlanarArcSource]> {
        self.sources.get(ring).map(Vec::as_slice)
    }
    pub fn classify(&self, uv: Uv) -> Result<TrimLocation, StepError> {
        Ok(self.region.classify(uv)?)
    }
}

// Exact binary addition using the error-free TwoSum residual; no snapping.
fn exact_add(a: f64, b: f64) -> Result<f64, StepError> {
    let s = a + b;
    let z = s - a;
    let e = (a - (s - z)) + (b - z);
    if !s.is_finite() || !e.is_finite() || e != 0. {
        return Err(Error::ConstraintViolation.into());
    }
    Ok(s)
}
fn signed_axis(a: Point) -> Option<(usize, f64)> {
    let i = a.iter().position(|x| x.abs() == 1.)?;
    a.iter()
        .enumerate()
        .all(|(k, x)| k == i || *x == 0.)
        .then_some((i, a[i]))
}
struct Chart {
    origin: Point,
    axes: [(usize, f64); 3],
}
impl Chart {
    fn new(p: &Placement) -> Result<Self, StepError> {
        let axes = [signed_axis(p.x), signed_axis(p.y), signed_axis(p.z)];
        let [Some(u), Some(v), Some(n)] = axes else {
            return Err(Error::ConstraintViolation.into());
        };
        if u.0 == v.0 || u.0 == n.0 || v.0 == n.0 {
            return Err(Error::ConstraintViolation.into());
        }
        Ok(Self {
            origin: p.origin,
            axes: [u, v, n],
        })
    }
    fn uv(&self, p: Point) -> Result<Uv, StepError> {
        let [(u, s), (v, t), (n, _)] = self.axes;
        if p[n] != self.origin[n] {
            return Err(Error::ConstraintViolation.into());
        }
        let q = [
            s * exact_add(p[u], -self.origin[u])?,
            t * exact_add(p[v], -self.origin[v])?,
        ];
        if self.lift(q)? != p {
            return Err(Error::ConstraintViolation.into());
        }
        Ok(q)
    }
    fn lift(&self, q: Uv) -> Result<Point, StepError> {
        let mut p = self.origin;
        for (k, (i, sign)) in self.axes[..2].iter().copied().enumerate() {
            p[i] = exact_add(p[i], q[k] * sign)?;
        }
        Ok(p)
    }
    fn same_plane_normal(&self, n: Point) -> Option<f64> {
        let (i, s) = signed_axis(n)?;
        let (j, t) = self.axes[2];
        (i == j).then_some(s * t)
    }
}

struct Bound {
    id: u64,
    explicit_outer: bool,
    edges: Vec<OrientedStepEdge>,
}
fn reverse(edges: &mut [OrientedStepEdge]) {
    edges.reverse();
    for e in edges {
        e.forward = !e.forward;
    }
}
fn line_points(e: &OrientedStepEdge) -> Result<[Point; 2], StepError> {
    let q = [e.jet(0., 0)?[0], e.jet(1., 0)?[0]];
    let mut expected = e.edge.vertices.map(|v| v.point);
    if !e.forward {
        expected.reverse();
    }
    if q != expected {
        return Err(Error::ConstraintViolation.into());
    }
    Ok(q)
}
fn rectangle(chart: &Chart, b: &Bound) -> Result<([[f64; 2]; 2], Vec<Uv>), StepError> {
    if b.edges.len() != 4
        || b.edges
            .iter()
            .any(|e| !matches!(e.edge.curve, EdgeGeometry::Line(_)))
    {
        return Err(invalid(b.id));
    }
    let mut ps = vec![];
    for e in &b.edges {
        let [a, z] = line_points(e)?;
        let u = chart.uv(a)?;
        let v = chart.uv(z)?;
        if (u[0] == v[0]) == (u[1] == v[1]) {
            return Err(invalid(b.id));
        }
        ps.push(u);
    }
    let ranges = std::array::from_fn(|i| {
        ps.iter().fold([f64::INFINITY, f64::NEG_INFINITY], |r, p| {
            [r[0].min(p[i]), r[1].max(p[i])]
        })
    });
    let [[u0, u1], [v0, v1]] = ranges;
    if !(u1 > u0 && v1 > v0) {
        return Err(invalid(b.id));
    }
    let corners = [[u0, v0], [u1, v0], [u1, v1], [u0, v1]];
    let start = corners
        .iter()
        .position(|p| *p == ps[0])
        .ok_or(invalid(b.id))?;
    if !(0..4).all(|i| ps[i] == corners[(start + i) % 4]) {
        return Err(invalid(b.id));
    }
    Ok((ranges, ps))
}
fn source_map(
    e: &OrientedStepEdge,
    bound: u64,
    same_sense: bool,
    region_span: [f64; 2],
) -> CircularPlanarArcSource {
    CircularPlanarArcSource {
        edge: e.edge_id(),
        oriented_edge: e.id(),
        bound,
        face_forward: e.forward == same_sense,
        region_span,
    }
}
#[derive(Clone, Copy)]
struct HoleProof {
    analytic: AnalyticCurve,
    center: Uv,
    radius: f64,
    sense: f64,
}
fn prove_hole(chart: &Chart, hole: &Bound, ranges: [[f64; 2]; 2]) -> Result<HoleProof, StepError> {
    if !(1..=2).contains(&hole.edges.len()) {
        return Err(invalid(hole.id));
    }
    let EdgeGeometry::Circle { analytic, .. } = &hole.edges[0].edge.curve else {
        return Err(invalid(hole.id));
    };
    let CurveKind::Ellipse {
        placement,
        major,
        minor,
    } = analytic.kind
    else {
        return Err(invalid(hole.id));
    };
    if major != minor {
        return Err(invalid(hole.id));
    }
    let sense = chart
        .same_plane_normal(placement.z)
        .ok_or(invalid(hole.id))?;
    let center = chart.uv(placement.origin)?;
    for (i, h) in ranges.iter().enumerate() {
        // Outward circle bounds plus existing physical separation gate.
        if ((center[i] - major).next_down() - ENDPOINT_MM).next_down() <= h[0]
            || ((center[i] + major).next_up() + ENDPOINT_MM).next_up() >= h[1]
        {
            return Err(Error::ConstraintViolation.into());
        }
    }
    Ok(HoleProof {
        analytic: *analytic,
        center,
        radius: major,
        sense,
    })
}

/// Strict disjointness of the two actual analytic circle loci, including
/// the unchanged individual edge-locus uncertainty. All operations in the
/// comparison enclose the exact stored binary64 values outward. Do not
/// use bbox overlap as a contact test or sample the circular perimeter.
fn pair_disjoint(a: HoleProof, b: HoleProof) -> Result<(), StepError> {
    let dx = exact_add(a.center[0], -b.center[0])?;
    let dy = exact_add(a.center[1], -b.center[1])?;
    let lower = ((dx * dx).next_down().max(0.) + (dy * dy).next_down().max(0.)).next_down();
    let reach = ((a.radius + b.radius).next_up() + 2. * ENDPOINT_MM).next_up();
    let upper = (reach * reach).next_up();
    if !lower.is_finite() || !upper.is_finite() || lower <= upper {
        return Err(Error::ConstraintViolation.into());
    }
    Ok(())
}

fn build_hole(
    chart: &Chart,
    hole: &Bound,
    proof: HoleProof,
    same: bool,
) -> Result<(Vec<UvCurve>, Vec<CircularPlanarArcSource>), StepError> {
    let mut circular = vec![];
    let mut circular_src = vec![];
    for e in &hole.edges {
        let EdgeGeometry::Circle {
            analytic: own,
            rational: q,
        } = &e.edge.curve
        else {
            return Err(invalid(hole.id));
        };
        let delta = e.edge.params[1] - e.edge.params[0];
        let signed = delta * proof.sense * if e.forward { 1. } else { -1. };
        if own != &proof.analytic || signed >= 0. || !signed.is_finite() {
            return Err(invalid(hole.id));
        }
        let points = q.poles();
        let weights = q.weights();
        if points[0] != e.edge.vertices[0].point
            || *points.last().ok_or(invalid(hole.id))? != e.edge.vertices[1].point
        {
            return Err(Error::ConstraintViolation.into());
        }
        let spans = q
            .axis()
            .knots()
            .windows(2)
            .filter_map(|w| (w[0] < w[1]).then_some([w[0], w[1]]))
            .collect::<Vec<_>>();
        if q.axis().degree() != 2 || points.len() != 2 * spans.len() + 1 {
            return Err(invalid(hole.id));
        }
        for j in 0..spans.len() {
            let k = if e.forward { j } else { spans.len() - 1 - j };
            let [a, b] = spans[k];
            let mut p = points[2 * k..2 * k + 3]
                .iter()
                .map(|&p| chart.uv(p))
                .collect::<Result<Vec<_>, _>>()?;
            let mut w = weights[2 * k..2 * k + 3].to_vec();
            if !e.forward {
                p.reverse();
                w.reverse();
            }
            let arc = UvCurve::new(Axis::new(2, vec![a, a, a, b, b, b])?, p, w.clone())?;
            if arc.weights() != w {
                return Err(invalid(hole.id));
            }
            circular.push(arc);
            circular_src.push(source_map(
                e,
                hole.id,
                same,
                if e.forward { [a, b] } else { [b, a] },
            ));
        }
    }
    Ok((circular, circular_src))
}

impl StepFile {
    /// Independently admitted direct circular planar face; existing
    /// advanced_face, planar shells and pcurve profiles are unchanged.
    pub fn direct_circular_planar_face(
        &self,
        id: u64,
    ) -> Result<CircularPlanarStepFace, StepError> {
        let d = self.read_direct_circular_face(id, false)?;
        Ok(CircularPlanarStepFace {
            id: d.id,
            surface: d.surface,
            bounds: d.bounds.try_into().map_err(|_| invalid(id))?,
            normal: d.normal,
            area: d.area,
            region: d.region,
            sources: d.sources.try_into().map_err(|_| invalid(id))?,
        })
    }
    /// Opt-in strictly separated 2..15 direct circular holes in one
    /// original rectangular planar face. No change to the single-hole API.
    pub fn direct_multi_circular_planar_face(
        &self,
        id: u64,
    ) -> Result<MultiCircularPlanarStepFace, StepError> {
        self.read_direct_circular_face(id, true)
    }
    fn read_direct_circular_face(
        &self,
        id: u64,
        multi: bool,
    ) -> Result<MultiCircularPlanarStepFace, StepError> {
        let a = self.entity(id)?.simple("ADVANCED_FACE", 4)?;
        name(&a[0], id)?;
        let sid = reference(&a[2], id)?;
        let support = self.analytic_surface(sid)?;
        if support.kind != SurfaceKind::Plane {
            return Err(StepError::UnsupportedEntity(sid));
        }
        let chart = Chart::new(&support.placement)?;
        let same = boolean(&a[3], id)?;
        let refs = list(&a[1], id)?;
        if (!multi && refs.len() != 2) || (multi && !(3..=16).contains(&refs.len())) {
            return Err(invalid(id));
        }
        let mut bounds = vec![];
        let mut used = BTreeSet::new();
        let mut edge_ids = BTreeSet::new();
        let mut vertices = BTreeSet::new();
        for r in refs {
            let bid = reference(r, id)?;
            if !used.insert(bid) {
                return Err(invalid(bid));
            }
            let e = self.entity(bid)?;
            let outer = e.component("FACE_OUTER_BOUND").is_some();
            let b = e.simple(
                if outer {
                    "FACE_OUTER_BOUND"
                } else {
                    "FACE_BOUND"
                },
                3,
            )?;
            name(&b[0], bid)?;
            let mut edges = self.edge_loop(reference(&b[1], bid)?)?.edges;
            if !boolean(&b[2], bid)? {
                reverse(&mut edges)
            }
            if !same {
                reverse(&mut edges)
            }
            for e in &edges {
                if !edge_ids.insert(e.edge_id()) || !vertices.insert(e.vertices()[0]) {
                    return Err(invalid(bid));
                }
                let entity = self.entity(e.edge.curve_id)?;
                if !((entity.component("LINE").is_some()
                    && matches!(e.edge.curve, EdgeGeometry::Line(_)))
                    || (entity.component("CIRCLE").is_some()
                        && matches!(e.edge.curve, EdgeGeometry::Circle { .. })))
                {
                    return Err(StepError::UnsupportedEntity(e.edge.curve_id));
                }
            }
            bounds.push(Bound {
                id: bid,
                explicit_outer: outer,
                edges,
            });
        }
        let outer_index = bounds
            .iter()
            .position(|b| {
                b.edges
                    .iter()
                    .all(|e| matches!(e.edge.curve, EdgeGeometry::Line(_)))
            })
            .ok_or(invalid(id))?;
        let outer = bounds.remove(outer_index);
        bounds.insert(0, outer);
        if let Some(b) = bounds[1..].iter().find(|b| b.explicit_outer) {
            return Err(invalid(b.id));
        }
        let outer = &bounds[0];
        let (ranges, ps) = rectangle(&chart, outer)?;
        let holes = &bounds[1..];
        let proofs = holes
            .iter()
            .map(|h| prove_hole(&chart, h, ranges))
            .collect::<Result<Vec<_>, _>>()?;
        for (i, &a) in proofs.iter().enumerate() {
            for &b in &proofs[..i] {
                pair_disjoint(a, b)?;
            }
        }
        let [[u0, u1], [v0, v1]] = ranges;
        let poles = [[u0, v0], [u1, v0], [u0, v1], [u1, v1]]
            .into_iter()
            .map(|q| chart.lift(q))
            .collect::<Result<Vec<_>, _>>()?;
        // Match the direct-circle coordinate conditioning policy on the
        // complete planar support as well as its chart, including origin.
        let world = poles
            .iter()
            .flatten()
            .chain(chart.origin.iter())
            .chain(ranges.iter().flatten())
            .map(|x| x.abs())
            .fold(proofs.iter().map(|p| p.radius).fold(0., f64::max), f64::max);
        if !world.is_finite() || (world * 64. * f64::EPSILON).next_up() > ENDPOINT_MM {
            return Err(Error::ConstraintViolation.into());
        }
        let surface = Surface::new(
            Axis::new(1, vec![u0, u0, u1, u1])?,
            Axis::new(1, vec![v0, v0, v1, v1])?,
            poles,
            vec![1.; 4],
        )?;
        let mut line_arcs = vec![];
        let mut line_src = vec![];
        for (i, e) in outer.edges.iter().enumerate() {
            line_arcs.push(UvCurve::new(
                Axis::new(1, vec![0., 0., 1., 1.])?,
                vec![ps[i], ps[(i + 1) % 4]],
                vec![1.; 2],
            )?);
            line_src.push(source_map(
                e,
                outer.id,
                same,
                if e.forward { [0., 1.] } else { [1., 0.] },
            ));
        }
        let mut circular = vec![];
        let mut sources = vec![line_src];
        for (hole, proof) in holes.iter().zip(&proofs) {
            let (arcs, map) = build_hole(&chart, hole, *proof, same)?;
            circular.push(arcs);
            sources.push(map);
        }
        // Original FreeTrimRegion validates exact cyclic endpoint identity,
        // positive native Bezier spans, noncontact, strict hole ownership.
        let region = FreeTrimRegion::new(surface, line_arcs, circular)?;
        let removed = proofs
            .iter()
            .map(|p| std::f64::consts::PI * p.radius * p.radius)
            .sum::<f64>();
        let area = (u1 - u0) * (v1 - v0) - removed;
        if !area.is_finite() || area <= 0. {
            return Err(invalid(id));
        }
        let normal = support.placement.z.map(|x| if same { x } else { -x });
        Ok(MultiCircularPlanarStepFace {
            id,
            surface: sid,
            bounds: bounds.iter().map(|b| b.id).collect(),
            normal,
            area,
            region,
            sources,
        })
    }
}

#[cfg(test)]
mod pair_proof_tests {
    use super::*;
    fn h(x: f64, y: f64, r: f64) -> HoleProof {
        HoleProof {
            analytic: AnalyticCurve {
                kind: CurveKind::Ellipse {
                    placement: Placement {
                        origin: [x, y, 0.],
                        x: [1., 0., 0.],
                        y: [0., 1., 0.],
                        z: [0., 0., 1.],
                    },
                    major: r,
                    minor: r,
                },
            },
            center: [x, y],
            radius: r,
            sense: 1.,
        }
    }
    #[test]
    fn exact_pair_margin_separates_only_provably_disjoint_loci() {
        let a = h(18., 18., 6.);
        for x in [18., 31.5, 32., 32. + 2_f64.powi(-27)] {
            assert!(pair_disjoint(a, h(x, 18., 8.)).is_err());
        }
        assert!(pair_disjoint(a, h(32. + 2_f64.powi(-24), 18., 8.)).is_ok());
        assert!(pair_disjoint(a, h(29., 29., 8.)).is_ok());
        assert!(pair_disjoint(h(-1e308, 0., 1.), h(1e308, 0., 1.)).is_err());
        // A mathematically positive gap whose center subtraction cannot be
        // represented exactly does not bypass the strict proof.
        assert!(pair_disjoint(h(1e-300, 0., 1.), h(10., 0., 1.)).is_err());
    }
}
