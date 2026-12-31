//! Opt-in bounded whole-triangle display certificate for rectangular one-span faces.
//! This proves paired source/linear interpolation distance, not shell embedding,
//! collision clearance, or a general manufacturing mesh. Original geometry is untouched.
use super::{mesh_native_shell, DisplayMeshError, DisplayMeshOptions, NativeDisplayMesh};
use crate::{
    nurbs::Surface,
    sewing::{NativeSewFace, NativeTrimShell},
    Point,
};
use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CertifiedMeshOptions {
    pub max_deviation_mm: f64,
    pub seam_gap_mm: f64,
    /// One of 2, 4, 8, 16 or 32 stations per edge/radial span.
    pub max_divisions: usize,
}
#[derive(Clone, Debug, PartialEq)]
pub struct CertifiedDisplayMesh {
    pub mesh: NativeDisplayMesh,
    pub divisions: usize,
    /// Whole-triangle world-space deviation upper bound, including emitted vertex lift.
    pub max_deviation_bound_mm: f64,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum CertifiedMeshError {
    InvalidOptions,
    UnsupportedFace { face_id: u64 },
    UncertifiedFace { face_id: u64 },
    UncertifiedParameterCoverage { face_id: u64 },
    Tolerance { bound_mm: f64, limit_mm: f64 },
    Mesh(DisplayMeshError),
}

#[derive(Clone, Copy)]
struct I {
    lo: f64,
    hi: f64,
}
impl I {
    const ZERO: Self = Self { lo: 0., hi: 0. };
    const BAD: Self = Self {
        lo: f64::NAN,
        hi: f64::NAN,
    };
    fn point(x: f64) -> Self {
        Self { lo: x, hi: x }
    }
    fn valid(self) -> bool {
        self.lo.is_finite() && self.hi.is_finite() && self.lo <= self.hi
    }
    fn is_zero(self) -> bool {
        self.lo == 0. && self.hi == 0.
    }
    fn range(lo: f64, hi: f64) -> Self {
        let x = Self { lo, hi };
        if x.valid() {
            x
        } else {
            Self::BAD
        }
    }
    fn outward(lo: f64, hi: f64) -> Self {
        Self::range(lo.next_down(), hi.next_up())
    }
    fn add(self, b: Self) -> Self {
        if !self.valid() || !b.valid() {
            return Self::BAD;
        }
        if self.is_zero() {
            return b;
        }
        if b.is_zero() {
            return self;
        }
        Self::outward(self.lo + b.lo, self.hi + b.hi)
    }
    fn neg(self) -> Self {
        Self {
            lo: -self.hi,
            hi: -self.lo,
        }
    }
    fn sub(self, b: Self) -> Self {
        if self.valid() && b.valid() && self.lo == self.hi && b.lo == b.hi && self.lo == b.lo {
            return Self::ZERO;
        }
        self.add(b.neg())
    }
    fn mul(self, b: Self) -> Self {
        if !self.valid() || !b.valid() {
            return Self::BAD;
        }
        if self.is_zero() || b.is_zero() {
            return Self::ZERO;
        }
        let p = [
            self.lo * b.lo,
            self.lo * b.hi,
            self.hi * b.lo,
            self.hi * b.hi,
        ];
        if p.iter().any(|x| !x.is_finite()) {
            return Self::BAD;
        }
        Self::outward(
            p.into_iter().fold(f64::INFINITY, f64::min),
            p.into_iter().fold(f64::NEG_INFINITY, f64::max),
        )
    }
    fn div(self, b: Self) -> Self {
        if !b.valid() || b.lo <= 0. {
            return Self::BAD;
        }
        self.mul(Self::outward(1. / b.hi, 1. / b.lo))
    }
    fn abs_max(self) -> Self {
        if !self.valid() {
            return Self::BAD;
        }
        Self::point(self.lo.abs().max(self.hi.abs()))
    }
    fn hull(self, b: Self) -> Self {
        if !self.valid() || !b.valid() {
            return Self::BAD;
        }
        Self::range(self.lo.min(b.lo), self.hi.max(b.hi))
    }
    fn unit(self) -> Self {
        if !self.valid() {
            return Self::BAD;
        }
        Self::range(self.lo.max(0.), self.hi.min(1.))
    }
    fn strict_sign(self) -> i32 {
        if !self.valid() {
            0
        } else if self.lo > 0. {
            1
        } else if self.hi < 0. {
            -1
        } else {
            0
        }
    }
}
type H = [I; 4];
type V = [I; 3];
type UV = [f64; 2];

#[derive(Clone)]
struct Net {
    u: usize,
    v: usize,
    coeff: Vec<H>,
}
impl Net {
    fn derivative(&self, d: usize) -> Self {
        let deg = if d == 0 { self.u - 1 } else { self.v - 1 };
        if deg == 0 {
            return Self {
                u: self.u,
                v: self.v,
                coeff: vec![[I::ZERO; 4]; self.u * self.v],
            };
        }
        let (u, v) = if d == 0 {
            (self.u - 1, self.v)
        } else {
            (self.u, self.v - 1)
        };
        let mut coeff = Vec::with_capacity(u * v);
        for j in 0..v {
            for i in 0..u {
                let a = j * self.u + i;
                let b = a + if d == 0 { 1 } else { self.u };
                coeff.push(std::array::from_fn(|k| {
                    self.coeff[b][k]
                        .sub(self.coeff[a][k])
                        .mul(I::point(deg as f64))
                }));
            }
        }
        Self { u, v, coeff }
    }
    fn hull(&self) -> H {
        self.coeff
            .iter()
            .copied()
            .reduce(|a, b| std::array::from_fn(|k| a[k].hull(b[k])))
            .unwrap_or([I::BAD; 4])
    }
    fn evaluate(&self, [s, t]: [I; 2]) -> H {
        fn casteljau(mut row: Vec<H>, x: I) -> H {
            let y = I::point(1.).sub(x);
            while row.len() > 1 {
                for i in 0..row.len() - 1 {
                    row[i] = std::array::from_fn(|k| row[i][k].mul(y).add(row[i + 1][k].mul(x)));
                }
                row.pop();
            }
            row[0]
        }
        casteljau(
            self.coeff
                .chunks_exact(self.u)
                .map(|r| casteljau(r.to_vec(), s))
                .collect(),
            t,
        )
    }
}

struct FaceProof {
    net: Net,
    origin: Point,
    domain: [[f64; 2]; 2],
    w: I,
    second: [V; 3],
}
impl FaceProof {
    fn new(s: &Surface) -> Option<Self> {
        let (u, v) = s.axes();
        if u.pole_count() != u.degree() + 1 || v.pole_count() != v.degree() + 1 {
            return None;
        }
        let origin = s.poles()[0];
        let shifted: Vec<V> = s
            .poles()
            .iter()
            .map(|p| std::array::from_fn(|k| I::point(p[k]).sub(I::point(origin[k]))))
            .collect();
        let net = Net {
            u: u.pole_count(),
            v: v.pole_count(),
            coeff: shifted
                .iter()
                .zip(s.weights())
                .map(|(p, &w)| {
                    [
                        p[0].mul(I::point(w)),
                        p[1].mul(I::point(w)),
                        p[2].mul(I::point(w)),
                        I::point(w),
                    ]
                })
                .collect(),
        };
        let w = net.hull()[3];
        if !w.valid() || w.lo <= 0. {
            return None;
        }
        // Positive rational convexity bounds translated F itself, independent
        // of numerator/denominator correlation. Derivative coefficient nets
        // bound normalized-parameter homogeneous partials over the full span.
        let f = shifted
            .into_iter()
            .reduce(|a, b| std::array::from_fn(|k| a[k].hull(b[k])))?;
        let du = net.derivative(0);
        let dv = net.derivative(1);
        let h_u = du.hull();
        let h_v = dv.hull();
        let fu: V = std::array::from_fn(|k| h_u[k].sub(f[k].mul(h_u[3])).div(w));
        let fv: V = std::array::from_fn(|k| h_v[k].sub(f[k].mul(h_v[3])).div(w));
        // At least one fixed nonzero projected differential component:
        // entire support is regular. Uncertain/degenerate faces refuse.
        let cross: V = std::array::from_fn(|k| {
            fu[(k + 1) % 3]
                .mul(fv[(k + 2) % 3])
                .sub(fu[(k + 2) % 3].mul(fv[(k + 1) % 3]))
        });
        if !cross.iter().any(|c| c.strict_sign() != 0) {
            return None;
        }
        let second = [
            (du.derivative(0).hull(), h_u[3], h_u[3], fu, fu),
            (du.derivative(1).hull(), h_u[3], h_v[3], fv, fu),
            (dv.derivative(1).hull(), h_v[3], h_v[3], fv, fv),
        ]
        .map(|(h, wa, wb, fa, fb)| {
            std::array::from_fn(|k| {
                h[k].sub(f[k].mul(h[3]))
                    .sub(fa[k].mul(wa))
                    .sub(fb[k].mul(wb))
                    .div(w)
            })
        });
        if !second.iter().flatten().all(|i| i.valid()) {
            return None;
        }
        Some(Self {
            net,
            origin,
            domain: [u.domain(), v.domain()],
            w,
            second,
        })
    }
    fn normalized(&self, p: UV) -> Option<[I; 2]> {
        let r = std::array::from_fn(|k| {
            let [a, b] = self.domain[k];
            if !(a..=b).contains(&p[k]) {
                I::BAD
            } else if p[k] == a {
                I::ZERO
            } else if p[k] == b {
                I::point(1.)
            } else {
                I::point(p[k])
                    .sub(I::point(a))
                    .div(I::point(b).sub(I::point(a)))
                    .unit()
            }
        });
        r.iter().all(|x| x.valid()).then_some(r)
    }
    fn vertex_residual(&self, uv: [I; 2], point: Point) -> I {
        let h = self.net.evaluate(uv);
        // The positive homogeneous denominator is also known to lie in the
        // original coefficient hull. Intersect interval enclosures, never snap.
        let w = if h[3].valid() {
            I::range(h[3].lo.max(self.w.lo), h[3].hi.min(self.w.hi))
        } else {
            I::BAD
        };
        (0..3).fold(I::ZERO, |a, k| {
            a.add(
                h[k].div(w)
                    .sub(I::point(point[k]).sub(I::point(self.origin[k])))
                    .abs_max(),
            )
        })
    }
    fn triangle_bound_mm(&self, uv: [UV; 3], points: [Point; 3]) -> Option<f64> {
        let uv = [
            self.normalized(uv[0])?,
            self.normalized(uv[1])?,
            self.normalized(uv[2])?,
        ];
        let width: [I; 2] = std::array::from_fn(|k| {
            let r = uv[0][k].hull(uv[1][k]).hull(uv[2][k]);
            I::point(r.hi).sub(I::point(r.lo))
        });
        let delta = [
            width[0].mul(width[0]),
            width[0].mul(width[1]).mul(I::point(2.)),
            width[1].mul(width[1]),
        ];
        // In a convex UV triangle, each barycentric vertex displacement is
        // coordinate-wise <= its coordinate span. Taylor remainder about any
        // actual UV point gives this bound after linear terms cancel. L1 norm
        // upper bounds Euclidean world distance. Use whole-span derivative hulls.
        let mut sum = I::ZERO;
        for (derivatives, d) in self.second.iter().zip(delta) {
            for m in derivatives {
                sum = sum.add(m.abs_max().mul(d));
            }
        }
        let residuals: [I; 3] = std::array::from_fn(|k| self.vertex_residual(uv[k], points[k]));
        if residuals.iter().any(|r| !r.valid()) {
            return None;
        }
        let errors = residuals.iter().map(|r| r.hi).fold(0., f64::max);
        let bound = sum.mul(I::point(0.5)).add(I::point(errors));
        bound.valid().then_some(bound.hi)
    }
}

fn rectangular_face(f: &NativeSewFace) -> Option<FaceProof> {
    let proof = FaceProof::new(f.region.surface())?;
    let rings = f.region.loops();
    if rings.len() != 1 || rings[0].len() != 4 || f.arcs.len() != 4 {
        return None;
    }
    let [[a, b], [c, d]] = proof.domain;
    let corners = [[a, c], [b, c], [b, d], [a, d]];
    let mut seen = [false; 4];
    for (k, arc) in rings[0].iter().enumerate() {
        if arc.axis().degree() != 1 || arc.poles().len() != 2 || arc.weights() != [1., 1.] {
            return None;
        }
        let x = corners.iter().position(|p| *p == arc.poles()[0])?;
        let y = corners.iter().position(|p| *p == arc.poles()[1])?;
        if seen[x]
            || !((x + 1) % 4 == y || (y + 1) % 4 == x)
            || arc.poles()[1] != rings[0][(k + 1) % 4].poles()[0]
        {
            return None;
        }
        seen[x] = true;
    }
    Some(proof)
}

fn prove_coverage(face: &NativeSewFace, mesh: &NativeDisplayMesh, p: &FaceProof) -> Option<()> {
    // A triangulated disk with all positive oriented UV triangles, interior
    // incidence +/- canceling, and its boundary mapped exactly and once around
    // the convex rectangle has topological degree one on its interior.
    // Hence its UV triangles cover that rectangle without overlap.
    let mut vertices = BTreeMap::<usize, UV>::new();
    let mut edges = BTreeMap::<[usize; 2], (usize, i32)>::new();
    let mut sign = 0;
    for t in mesh.triangles.iter().filter(|t| t.face_id == face.id) {
        let [a, b, c] = t.corners.map(|x| x.uv);
        let [a, b, c] = [p.normalized(a)?, p.normalized(b)?, p.normalized(c)?];
        let s = b[0]
            .sub(a[0])
            .mul(c[1].sub(a[1]))
            .sub(b[1].sub(a[1]).mul(c[0].sub(a[0])))
            .strict_sign();
        if s == 0 || (sign != 0 && s != sign) {
            return None;
        }
        sign = s;
        for k in 0..3 {
            let a = t.corners[k];
            let b = t.corners[(k + 1) % 3];
            if vertices.insert(a.vertex, a.uv).is_some_and(|x| x != a.uv) {
                return None;
            }
            let e = edges
                .entry([a.vertex.min(b.vertex), a.vertex.max(b.vertex)])
                .or_default();
            e.0 += 1;
            e.1 += if a.vertex < b.vertex { 1 } else { -1 };
        }
    }
    let mut boundary = BTreeMap::<[usize; 2], i32>::new();
    let mut boundary_dir = 0;
    for (k, arc) in face.arcs.iter().enumerate() {
        let edge = mesh.edges.iter().find(|e| e.edge_id == arc.edge_id)?;
        let curve = &face.region.loops()[0][k];
        let a = curve.poles()[0];
        let b = curve.poles()[1];
        let d = if a[0] == b[0] { 1 } else { 0 };
        let fixed = 1 - d;
        let reverse = edge.endpoint_ids[0] != arc.vertices[0];
        let row: Vec<_> = if reverse {
            edge.samples.iter().rev().copied().collect()
        } else {
            edge.samples.clone()
        };
        if *vertices.get(row.first()?)? != a || *vertices.get(row.last()?)? != b {
            return None;
        }
        for pair in row.windows(2) {
            let x = *vertices.get(&pair[0])?;
            let y = *vertices.get(&pair[1])?;
            if x[fixed] != a[fixed]
                || y[fixed] != a[fixed]
                || (b[d] > a[d] && x[d] >= y[d])
                || (b[d] < a[d] && x[d] <= y[d])
            {
                return None;
            }
            let order = if pair[0] < pair[1] { 1 } else { -1 };
            let key = [pair[0].min(pair[1]), pair[0].max(pair[1])];
            let &(count, s) = edges.get(&key)?;
            if count != 1 {
                return None;
            }
            let dir = order * s;
            if boundary_dir != 0 && dir != boundary_dir {
                return None;
            }
            boundary_dir = dir;
            if boundary.insert(key, s).is_some() {
                return None;
            }
        }
    }
    // Face traversal matches the stored orientation, including face reversal.
    if boundary_dir != if face.reversed { -1 } else { 1 } {
        return None;
    }
    if edges.iter().any(|(key, &(count, s))| {
        if boundary.contains_key(key) {
            count != 1
        } else {
            count != 2 || s != 0
        }
    }) {
        return None;
    }
    (sign != 0).then_some(())
}

/// Opt-in adaptive mesh: try shared dyadic resolutions until every actual
/// triangle has a certified world-space deviation bound. Only complete
/// one-span, straight rectangular iso-pcurve disk faces are admitted.
pub fn mesh_certified_shell(
    shell: &NativeTrimShell,
    options: CertifiedMeshOptions,
) -> Result<CertifiedDisplayMesh, CertifiedMeshError> {
    if !options.max_deviation_mm.is_finite()
        || options.max_deviation_mm <= 0.
        || !options.seam_gap_mm.is_finite()
        || options.seam_gap_mm <= 0.
        || options.seam_gap_mm > 0.01
        || ![2, 4, 8, 16, 32].contains(&options.max_divisions)
    {
        return Err(CertifiedMeshError::InvalidOptions);
    }
    let proofs = shell
        .faces()
        .iter()
        .map(|f| {
            rectangular_face(f)
                .map(|p| (f.id, p))
                .ok_or(CertifiedMeshError::UnsupportedFace { face_id: f.id })
        })
        .collect::<Result<BTreeMap<_, _>, _>>()?;
    let mut last_bound = f64::INFINITY;
    for divisions in [2, 4, 8, 16, 32]
        .into_iter()
        .filter(|&d| d <= options.max_divisions)
    {
        // The old mesh is a topology/station producer only. The sampled
        // deviation is not used for admission in this separate opt-in API.
        let mesh = mesh_native_shell(
            shell,
            DisplayMeshOptions {
                edge_divisions: divisions,
                radial_divisions: divisions,
                sampled_deviation_mm: f64::MAX,
                seam_gap_mm: options.seam_gap_mm,
            },
        )
        .map_err(CertifiedMeshError::Mesh)?;
        for f in shell.faces() {
            prove_coverage(f, &mesh, &proofs[&f.id])
                .ok_or(CertifiedMeshError::UncertifiedParameterCoverage { face_id: f.id })?;
        }
        last_bound = 0.;
        for t in &mesh.triangles {
            let proof = proofs
                .get(&t.face_id)
                .ok_or(CertifiedMeshError::UncertifiedFace { face_id: t.face_id })?;
            let bound = proof
                .triangle_bound_mm(
                    t.corners.map(|c| c.uv),
                    t.corners.map(|c| mesh.vertices[c.vertex].position_mm),
                )
                .ok_or(CertifiedMeshError::UncertifiedFace { face_id: t.face_id })?;
            last_bound = last_bound.max(bound);
        }
        if last_bound <= options.max_deviation_mm {
            return Ok(CertifiedDisplayMesh {
                mesh,
                divisions,
                max_deviation_bound_mm: last_bound,
            });
        }
    }
    Err(CertifiedMeshError::Tolerance {
        bound_mm: last_bound,
        limit_mm: options.max_deviation_mm,
    })
}
#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        graph_lens::build_graph_slab,
        nurbs::{Axis, Surface},
    };

    fn axis(degree: usize) -> Axis {
        Axis::new(
            degree,
            [vec![0.; degree + 1], vec![1.; degree + 1]].concat(),
        )
        .unwrap()
    }
    fn curved(z: f64, curved: bool) -> Surface {
        let poles = (0..3)
            .flat_map(|j| {
                (0..3).map(move |i| {
                    [
                        i as f64 / 2.,
                        j as f64 / 2.,
                        z + if curved && i == 1 { 0.08 } else { 0. },
                    ]
                })
            })
            .collect();
        Surface::new(axis(2), axis(2), poles, vec![1.; 9]).unwrap()
    }

    #[test]
    fn closed_shell_adapts_with_whole_domain_bounds_and_shared_stations() {
        let lower = curved(0., false);
        let upper = curved(1., true);
        let slab = build_graph_slab(&lower, &upper, [0, 1, 2], 1e-7).unwrap();
        let shell = slab.shell();
        let opt = CertifiedMeshOptions {
            max_deviation_mm: 0.008,
            seam_gap_mm: 1e-8,
            max_divisions: 32,
        };
        let result = mesh_certified_shell(shell, opt).unwrap();
        assert!(result.max_deviation_bound_mm <= opt.max_deviation_mm);
        assert!(result.max_deviation_bound_mm > 0.);
        assert!(result.divisions >= 4);
        assert_eq!(result.mesh.evidence.mesh_euler, 2);
        let mut uses = BTreeMap::<[usize; 2], (usize, i32)>::new();
        for t in &result.mesh.triangles {
            for i in 0..3 {
                let a = t.corners[i].vertex;
                let b = t.corners[(i + 1) % 3].vertex;
                let x = uses.entry([a.min(b), a.max(b)]).or_default();
                x.0 += 1;
                x.1 += if a < b { 1 } else { -1 };
            }
        }
        assert!(uses.values().all(|&(n, s)| n == 2 && s == 0));
        assert!(result
            .mesh
            .edges
            .iter()
            .all(|e| e.samples.len() == result.divisions + 1));
        assert_eq!(result, mesh_certified_shell(shell, opt).unwrap());
        eprintln!(
            "CERTIFIED_DISPLAY divisions={} triangles={} deviation_bound_mm={:.17e}",
            result.divisions,
            result.mesh.triangles.len(),
            result.max_deviation_bound_mm
        );
        let f = &shell.faces()[0];
        let proof = rectangular_face(f).unwrap();
        let mut corrupt = result.mesh.clone();
        let i = corrupt
            .triangles
            .iter()
            .position(|t| t.face_id == f.id)
            .unwrap();
        corrupt.triangles.remove(i);
        assert!(prove_coverage(f, &corrupt, &proof).is_none());
        for tri in &result.mesh.triangles {
            let face = shell.faces().iter().find(|f| f.id == tri.face_id).unwrap();
            for i in 0..=6 {
                for j in 0..=(6 - i) {
                    let w = [i as f64 / 6., j as f64 / 6., (6 - i - j) as f64 / 6.];
                    let uv: [f64; 2] =
                        std::array::from_fn(|k| (0..3).map(|c| w[c] * tri.corners[c].uv[k]).sum());
                    let uv: [f64; 2] = std::array::from_fn(|k| uv[k].clamp(0., 1.));
                    let actual = face.region.surface().jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
                    let approx: [f64; 3] = std::array::from_fn(|k| {
                        (0..3)
                            .map(|c| {
                                w[c] * result.mesh.vertices[tri.corners[c].vertex].position_mm[k]
                            })
                            .sum()
                    });
                    assert!(
                        crate::distance(actual, approx) <= result.max_deviation_bound_mm + 1e-12
                    );
                }
            }
        }
        assert!(matches!(
            mesh_certified_shell(
                shell,
                CertifiedMeshOptions {
                    max_divisions: 2,
                    ..opt
                }
            ),
            Err(CertifiedMeshError::Tolerance { .. })
        ));
    }

    #[test]
    fn rational_original_face_and_fail_closed_profiles() {
        use crate::{sewing::sew_closed_native_trim_shell, trim::FreeTrimRegion};
        let slab =
            build_graph_slab(&curved(0., false), &curved(1., true), [0, 1, 2], 1e-7).unwrap();
        let mut faces = slab.shell().faces().to_vec();
        let upper = &mut faces[1];
        let s = upper.region.surface();
        let mut weights = vec![1.; 9];
        weights[4] = 0.95;
        let rational = Surface::new(
            s.axes().0.clone(),
            s.axes().1.clone(),
            s.poles().to_vec(),
            weights,
        )
        .unwrap();
        upper.region =
            FreeTrimRegion::new(rational, upper.region.loops()[0].clone(), vec![]).unwrap();
        let shell = sew_closed_native_trim_shell(&faces, 1e-7).unwrap();
        let options = CertifiedMeshOptions {
            max_deviation_mm: 0.015,
            seam_gap_mm: 1e-8,
            max_divisions: 32,
        };
        let result = mesh_certified_shell(&shell, options).unwrap();
        assert!(result.max_deviation_bound_mm <= options.max_deviation_mm);
        assert_eq!(shell.faces(), faces);
        assert!(shell.faces()[1].region.surface().weights().contains(&0.95));
        eprintln!(
            "CERTIFIED_RATIONAL divisions={} triangles={} bound_mm={:.17e}",
            result.divisions,
            result.mesh.triangles.len(),
            result.max_deviation_bound_mm
        );
        let mut invalid = faces[1].clone();
        // Explicit multi-span refusal: use a valid new support with interior knot.
        let u = Axis::new(1, vec![0., 0., 0.5, 1., 1.]).unwrap();
        let s = Surface::new(
            u,
            axis(1),
            vec![
                [0., 0., 1.],
                [0.5, 0., 1.],
                [1., 0., 1.],
                [0., 1., 1.],
                [0.5, 1., 1.],
                [1., 1., 1.],
            ],
            vec![1.; 6],
        )
        .unwrap();
        invalid.region = FreeTrimRegion::untrimmed(s).unwrap();
        assert!(rectangular_face(&invalid).is_none());
        assert!(matches!(
            mesh_certified_shell(
                &shell,
                CertifiedMeshOptions {
                    max_deviation_mm: f64::NAN,
                    ..options
                }
            ),
            Err(CertifiedMeshError::InvalidOptions)
        ));
    }

    #[test]
    fn hidden_quartic_and_positive_rational_are_bounded() {
        // z = u(u-1/2)(u-1)(u-1/3), all old triangle samples
        // are zero to rounding, but it bulges between them.
        let z = [0., -1. / 24., 1. / 12., -1. / 12., 0.];
        let s = Surface::new(
            axis(4),
            axis(1),
            (0..2)
                .flat_map(|j| (0..5).map(move |i| [i as f64 / 4., j as f64, z[i]]))
                .collect(),
            vec![1.; 10],
        )
        .unwrap();
        let uv = [[0., 0.], [1., 0.], [0., 1.]];
        let points = uv.map(|p| s.jet_ordered(p[0], p[1], 0).unwrap()[0][0]);
        let proof = FaceProof::new(&s).unwrap();
        let bound = proof.triangle_bound_mm(uv, points).unwrap();
        for [u, v] in [[1. / 3., 1. / 3.], [0.5, 0.], [0.5, 0.5], [0., 0.5]] {
            assert!(s.jet_ordered(u, v, 0).unwrap()[0][0][2].abs() < 1e-15);
        }
        let actual = s.jet_ordered(0.2, 0.2, 0).unwrap()[0][0][2].abs();
        assert!(actual > 0.001 && bound >= actual);
        eprintln!(
            "CERTIFIED_HIDDEN_QUARTIC actual_mm={:.17e} bound_mm={:.17e}",
            actual, bound
        );
        let rational = Surface::new(
            axis(2),
            axis(1),
            vec![
                [0., 0., 0.],
                [0.5, 0., 0.1],
                [1., 0., 0.],
                [0., 1., 0.],
                [0.5, 1., 0.1],
                [1., 1., 0.],
            ],
            vec![1., 0.9, 1., 1., 0.9, 1.],
        )
        .unwrap();
        let proof = FaceProof::new(&rational).unwrap();
        let points = uv.map(|p| rational.jet_ordered(p[0], p[1], 0).unwrap()[0][0]);
        let bound = proof.triangle_bound_mm(uv, points).unwrap();
        assert!(bound > 0.);
        for i in 0..=20 {
            for j in 0..=(20 - i) {
                let (u, v) = (i as f64 / 20., j as f64 / 20.);
                let actual = rational.jet_ordered(u, v, 0).unwrap()[0][0];
                assert!(crate::distance(actual, [u, v, 0.]) <= bound + 1e-12);
            }
        }
    }
}
