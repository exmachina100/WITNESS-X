//! Bounded genuine extraordinary Catmull-Clark central fan conversion.
//! Only tiny central source subdomains are approximated; outer source faces
//! and general crease/topology policies are not converted.
use crate::{
    nurbs::{Axis, Surface},
    subd_conversion::SubdVertex,
    Point,
};
use std::collections::{BTreeMap, BTreeSet};
#[derive(Clone, Debug, PartialEq)]
pub struct ExtraordinarySubdFan {
    sectors: Vec<[SubdVertex; 16]>,
    face_ids: Vec<[u64; 9]>,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ExtraordinaryOptions {
    pub max_deviation_mm: f64,
    pub max_seam_normal_angle_deg: f64,
    pub max_refinement_depth: usize,
}
impl Default for ExtraordinaryOptions {
    fn default() -> Self {
        Self {
            max_deviation_mm: 0.1,
            max_seam_normal_angle_deg: 5.,
            max_refinement_depth: 14,
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ExtraordinaryError {
    InvalidSource,
    UnsupportedValence,
    InvalidOptions,
    NumericRange,
    Geometry,
    PositionTolerance { bound_mm: f64, target_mm: f64 },
    SeamTolerance { bound_deg: f64, target_deg: f64 },
    UnprovedRegularity,
}
type R<T> = Result<T, ExtraordinaryError>;
fn canonical(n: usize, s: usize, i: usize, j: usize) -> (usize, usize, usize) {
    if i == 0 && j == 0 {
        (0, 0, 0)
    } else if i == 0 {
        ((s + 1) % n, j, 0)
    } else {
        (s, i, j)
    }
}
impl ExtraordinarySubdFan {
    /// Each sector is a 4×4 original vertex grid, oriented from ray s to
    /// ray s+1; their 3×3 original faces have explicit IDs. Adjacent rays
    /// must share identical original IDs/coordinates; no position weld.
    pub fn new(sectors: Vec<[SubdVertex; 16]>, face_ids: Vec<[u64; 9]>) -> R<Self> {
        let n = sectors.len();
        if !(3..=12).contains(&n) || n == 4 {
            return Err(ExtraordinaryError::UnsupportedValence);
        }
        if face_ids.len() != n
            || face_ids.iter().flatten().any(|&x| x == 0)
            || face_ids
                .iter()
                .flatten()
                .copied()
                .collect::<BTreeSet<_>>()
                .len()
                != n * 9
        {
            return Err(ExtraordinaryError::InvalidSource);
        }
        let mut ids = BTreeMap::new();
        let mut cells = BTreeMap::new();
        for (s, sector) in sectors.iter().enumerate() {
            for (k, &v) in sector.iter().enumerate() {
                if v.id == 0 || v.point.iter().any(|x| !x.is_finite()) {
                    return Err(ExtraordinaryError::InvalidSource);
                }
                let c = canonical(n, s, k % 4, k / 4);
                if let Some(old) = ids.insert(v.id, c) {
                    if old != c {
                        return Err(ExtraordinaryError::InvalidSource);
                    }
                }
                if let Some(old) = cells.insert(c, v) {
                    if old != v {
                        return Err(ExtraordinaryError::InvalidSource);
                    }
                }
            }
        }
        Ok(Self { sectors, face_ids })
    }
    pub fn valence(&self) -> usize {
        self.sectors.len()
    }
    pub fn source_sectors(&self) -> &[[SubdVertex; 16]] {
        &self.sectors
    }
    pub fn original_face_ids(&self) -> &[[u64; 9]] {
        &self.face_ids
    }
}
#[derive(Clone, Copy, Debug, PartialEq)]
struct I {
    lo: f64,
    hi: f64,
}
impl I {
    fn exact(x: f64) -> Self {
        Self { lo: x, hi: x }
    }
    fn finite(self) -> bool {
        self.lo.is_finite() && self.hi.is_finite() && self.lo <= self.hi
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
        let q = [
            self.lo * b.lo,
            self.lo * b.hi,
            self.hi * b.lo,
            self.hi * b.hi,
        ];
        if q.iter().any(|x| !x.is_finite()) {
            return Self {
                lo: f64::NEG_INFINITY,
                hi: f64::INFINITY,
            };
        }
        Self {
            lo: q.into_iter().fold(f64::INFINITY, f64::min).next_down(),
            hi: q.into_iter().fold(f64::NEG_INFINITY, f64::max).next_up(),
        }
    }
    fn scale(self, k: f64) -> Self {
        self.mul(Self::exact(k))
    }
    fn div(self, b: Self) -> Self {
        if !b.finite() || b.lo <= 0. {
            return Self {
                lo: f64::NEG_INFINITY,
                hi: f64::INFINITY,
            };
        }
        self.mul(Self {
            lo: (1. / b.hi).next_down(),
            hi: (1. / b.lo).next_up(),
        })
    }
    fn square(self) -> Self {
        let hi = self.lo.abs().max(self.hi.abs());
        let lo = if self.lo <= 0. && self.hi >= 0. {
            0.
        } else {
            self.lo.abs().min(self.hi.abs())
        };
        Self {
            lo: (lo * lo).next_down().max(0.),
            hi: (hi * hi).next_up(),
        }
    }
    fn sqrt(self) -> Self {
        Self {
            lo: self.lo.max(0.).sqrt().next_down().max(0.),
            hi: self.hi.sqrt().next_up(),
        }
    }
    fn mid(self) -> f64 {
        self.lo * 0.5 + self.hi * 0.5
    }
}
type P = [I; 3];
fn point(p: Point) -> P {
    p.map(I::exact)
}
fn add(a: P, b: P) -> P {
    std::array::from_fn(|k| a[k].add(b[k]))
}
fn scale(a: P, w: I) -> P {
    a.map(|p| p.mul(w))
}
fn sum(p: impl IntoIterator<Item = P>) -> P {
    p.into_iter().fold(point([0.; 3]), add)
}
fn sub(a: P, b: P) -> P {
    std::array::from_fn(|k| a[k].sub(b[k]))
}
fn cross(a: P, b: P) -> P {
    std::array::from_fn(|k| {
        a[(k + 1) % 3]
            .mul(b[(k + 2) % 3])
            .sub(a[(k + 2) % 3].mul(b[(k + 1) % 3]))
    })
}
fn dot(a: P, b: P) -> I {
    (0..3).fold(I::exact(0.), |r, k| r.add(a[k].mul(b[k])))
}
fn norm(a: P) -> I {
    a.into_iter()
        .map(I::square)
        .fold(I::exact(0.), I::add)
        .sqrt()
}
fn checked(p: P) -> R<P> {
    if p.iter().any(|x| !x.finite()) {
        Err(ExtraordinaryError::NumericRange)
    } else {
        Ok(p)
    }
}
#[derive(Clone)]
struct Fan {
    m: usize,
    p: Vec<Vec<P>>,
}
impl Fan {
    fn new(source: &ExtraordinarySubdFan) -> Self {
        Self {
            m: 3,
            p: source
                .sectors
                .iter()
                .map(|s| s.iter().map(|v| point(v.point)).collect())
                .collect(),
        }
    }
    fn at(&self, s: usize, i: isize, j: isize) -> P {
        let n = self.p.len();
        let (s, i, j) = if i < 0 {
            ((s + 1) % n, j, -i)
        } else if j < 0 {
            ((s + n - 1) % n, -j, i)
        } else {
            (s, i, j)
        };
        let (s, i, j) = canonical(n, s, i as usize, j as usize);
        self.p[s][j * (self.m + 1) + i]
    }
    fn center(&self, limit: bool) -> R<P> {
        let n = self.p.len();
        let f = n as f64;
        let p = self.at(0, 0, 0);
        let edges = sum((0..n).map(|s| self.at(s, 1, 0)));
        let diag = sum((0..n).map(|s| self.at(s, 1, 1)));
        // Actual extraordinary one-step vertex mask derived from (F+2R+(n−3)P)/n.
        // Limit eigen-mask independent of conversion: [n²P+4ΣE+ΣD]/[n(n+5)].
        let (a, b, c, d) = if limit {
            (f * f, 4., 1., f * (f + 5.))
        } else {
            (4. * f * f - 7. * f, 6., 1., 4. * f * f)
        };
        checked(scale(
            sum([
                scale(p, I::exact(a)),
                scale(edges, I::exact(b)),
                scale(diag, I::exact(c)),
            ]),
            I::exact(1.).div(I::exact(d)),
        ))
    }
    fn refined_point(&self, s: usize, i: usize, j: usize) -> R<P> {
        let (s, i, j) = canonical(self.p.len(), s, i, j);
        if i == 0 && j == 0 {
            return self.center(false);
        }
        let mask = |k: usize| -> Vec<(isize, f64)> {
            let a = (k / 2) as isize;
            if k % 2 == 0 {
                vec![(a - 1, 0.125), (a, 0.75), (a + 1, 0.125)]
            } else {
                vec![(a, 0.5), (a + 1, 0.5)]
            }
        };
        let mut p = point([0.; 3]);
        for (x, a) in mask(i) {
            for (y, b) in mask(j) {
                p = add(p, scale(self.at(s, x, y), I::exact(a * b)));
            }
        }
        checked(p)
    }
    fn refine(&self, m: usize) -> R<Self> {
        if m > 2 * self.m - 1 || m < 3 {
            return Err(ExtraordinaryError::InvalidSource);
        }
        let mut p = Vec::new();
        for s in 0..self.p.len() {
            let mut q = Vec::new();
            for j in 0..=m {
                for i in 0..=m {
                    q.push(self.refined_point(s, i, j)?);
                }
            }
            p.push(q);
        }
        Ok(Self { m, p })
    }
    fn limit(&self, s: usize, i: usize, j: usize) -> R<P> {
        let (s, i, j) = canonical(self.p.len(), s, i, j);
        if i == 0 && j == 0 {
            return self.center(true);
        }
        let weights = [1., 4., 1.];
        let mut p = point([0.; 3]);
        for (a, &x) in weights.iter().enumerate() {
            for (b, &y) in weights.iter().enumerate() {
                p = add(
                    p,
                    scale(
                        self.at(s, i as isize + a as isize - 1, j as isize + b as isize - 1),
                        I::exact(x * y),
                    ),
                );
            }
        }
        checked(scale(p, I::exact(1.).div(I::exact(36.))))
    }
}
#[derive(Clone, Debug, PartialEq)]
pub struct ExtraordinaryCapPatch {
    pub original_face_id: u64,
    pub original_corner_vertex_ids: [u64; 4],
    pub sector: usize,
    pub original_uv_domain: [f64; 2],
    pub surface: Surface,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ExtraordinaryCapSeam {
    pub source_ray_vertex_ids: [u64; 2],
    pub original_face_ids: [u64; 2],
    pub exact_shared_linear_poles: bool,
    pub normal_angle_upper_deg: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct ExtraordinaryCapConversion {
    pub valence: usize,
    pub depth: usize,
    pub patches: Vec<ExtraordinaryCapPatch>,
    pub seams: Vec<ExtraordinaryCapSeam>,
    pub source_cage_deviation_upper_mm: f64,
    pub independent_dense_stations: usize,
    pub independent_dense_deviation_upper_mm: f64,
    pub excluded_outer_face_ids: Vec<u64>,
    pub outside_original_central_face_domain_unconverted: bool,
}
fn diameter(f: &Fan, patches: &[ExtraordinaryCapPatch]) -> R<f64> {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for s in 0..f.p.len() {
        for j in 0..=2 {
            for i in 0..=2 {
                let p = f.at(s, i, j);
                for k in 0..3 {
                    lo[k] = lo[k].min(p[k].lo);
                    hi[k] = hi[k].max(p[k].hi);
                }
            }
        }
    }
    for patch in patches {
        for p in patch.surface.poles() {
            for k in 0..3 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
    }
    let d = norm(std::array::from_fn(|k| {
        I::exact(hi[k]).sub(I::exact(lo[k]))
    }));
    if !d.finite() {
        return Err(ExtraordinaryError::NumericRange);
    }
    Ok(d.hi)
}
fn normal_corners(s: &Surface) -> [P; 4] {
    let p = s.poles();
    let u0 = sub(point(p[1]), point(p[0]));
    let u1 = sub(point(p[3]), point(p[2]));
    let v0 = sub(point(p[2]), point(p[0]));
    let v1 = sub(point(p[3]), point(p[1]));
    [cross(u0, v0), cross(u0, v1), cross(u1, v0), cross(u1, v1)]
}
fn angle_cone(normals: &[P]) -> R<f64> {
    let reference = normals[0].map(|x| I::exact(x.mid()));
    let mut max = 0.0_f64;
    for &a in normals {
        let d = dot(a, reference);
        if !d.finite() || d.lo <= 0. {
            return Err(ExtraordinaryError::UnprovedRegularity);
        }
        let t = norm(cross(a, reference)).div(d);
        if !t.finite() {
            return Err(ExtraordinaryError::NumericRange);
        }
        max = max.max(t.hi);
    }
    // Each normal belongs to a convex cone about reference, angle ≤ tan(angle).
    // Pairwise angle ≤2 max_tan radians, converted conservatively with pi lower.
    let a = I::exact(max)
        .scale(360.)
        .div(I::exact(std::f64::consts::PI.next_down()));
    if !a.finite() {
        return Err(ExtraordinaryError::NumericRange);
    }
    Ok(a.hi)
}
fn patches(source: &ExtraordinarySubdFan, f: &Fan, depth: usize) -> R<Vec<ExtraordinaryCapPatch>> {
    let h = 2f64.powi(-(depth as i32));
    let axis = || Axis::new(1, vec![0., 0., h, h]).map_err(|_| ExtraordinaryError::Geometry);
    let mut out = Vec::new();
    for s in 0..source.valence() {
        let mut poles = Vec::new();
        for (i, j) in [(0, 0), (1, 0), (0, 1), (1, 1)] {
            poles.push(f.limit(s, i, j)?.map(I::mid));
        }
        let surface = Surface::new(axis()?, axis()?, poles, vec![1.; 4])
            .map_err(|_| ExtraordinaryError::Geometry)?;
        angle_cone(&normal_corners(&surface))?;
        let v = &source.sectors[s];
        out.push(ExtraordinaryCapPatch {
            original_face_id: source.face_ids[s][0],
            original_corner_vertex_ids: [v[0].id, v[1].id, v[5].id, v[4].id],
            sector: s,
            original_uv_domain: [0., h],
            surface,
        });
    }
    Ok(out)
}
/// Each central child face at depth d corresponds to [0,2^-d]^2 in its
/// original sector face. A finite support proof bounds all descendant
/// control points and vertex limits by the current 0..2 support cage:
/// at fine coordinate ≤2^k+1, every parent index is ≤2^(k−1)+1,
/// including ray mapping; induction gives index ≤2 at the current level.
/// All admitted subdivision and limit weights are nonnegative and sum to
/// one. This also proves the 0..3 crop used during successive central
/// refinement cannot affect later central source geometry. Interval masks
/// carry original-source roundoff. The cage diameter bounds distance
/// between any true source and any approximation point, not just samples.
pub fn approximate_extraordinary_central_fan(
    source: &ExtraordinarySubdFan,
    o: ExtraordinaryOptions,
) -> R<ExtraordinaryCapConversion> {
    if !o.max_deviation_mm.is_finite()
        || o.max_deviation_mm <= 0.
        || !o.max_seam_normal_angle_deg.is_finite()
        || o.max_seam_normal_angle_deg <= 0.
        || o.max_seam_normal_angle_deg > 45.
        || !(1..=18).contains(&o.max_refinement_depth)
    {
        return Err(ExtraordinaryError::InvalidOptions);
    }
    let mut f = Fan::new(source);
    let mut last_position = f64::INFINITY;
    let mut last_angle = f64::INFINITY;
    let mut admitted_regularity = false;
    for depth in 1..=o.max_refinement_depth {
        f = f.refine(3)?;
        let p = match patches(source, &f, depth) {
            Ok(p) => p,
            Err(ExtraordinaryError::UnprovedRegularity) => continue,
            Err(e) => return Err(e),
        };
        admitted_regularity = true;
        last_position = diameter(&f, &p)?;
        if last_position > o.max_deviation_mm {
            continue;
        }
        let mut seams = Vec::new();
        last_angle = 0.;
        for s in 0..source.valence() {
            let prev = (s + source.valence() - 1) % source.valence();
            let a = &p[s];
            let b = &p[prev];
            // Ray s: U of sector s, V of predecessor. Canonical topological
            // ray mapping makes entire linear boundary poles exactly shared.
            let exact = a.surface.poles()[0] == b.surface.poles()[0]
                && a.surface.poles()[1] == b.surface.poles()[2];
            if !exact {
                return Err(ExtraordinaryError::Geometry);
            }
            let x = normal_corners(&a.surface);
            let y = normal_corners(&b.surface);
            let angle = match angle_cone(&[x[0], x[1], y[0], y[2]]) {
                Ok(a) => a,
                Err(ExtraordinaryError::UnprovedRegularity) => f64::INFINITY,
                Err(e) => return Err(e),
            };
            last_angle = last_angle.max(angle);
            seams.push(ExtraordinaryCapSeam {
                source_ray_vertex_ids: [source.sectors[s][0].id, source.sectors[s][1].id],
                original_face_ids: [a.original_face_id, b.original_face_id],
                exact_shared_linear_poles: exact,
                normal_angle_upper_deg: angle,
            });
        }
        if last_angle > o.max_seam_normal_angle_deg {
            continue;
        }
        // Independent dense source vertices from three actual local refinements
        // with expanding support; no converted surface feeds source masks.
        let dense = f.refine(5)?.refine(9)?.refine(17)?;
        let mut stations = 0;
        let mut gap = 0.0_f64;
        let h = 2f64.powi(-(depth as i32));
        for q in &p {
            for j in 0..=8 {
                for i in 0..=8 {
                    let expected = dense.limit(q.sector, i, j)?;
                    let actual = q
                        .surface
                        .jet_ordered(h * i as f64 / 8., h * j as f64 / 8., 0)
                        .map_err(|_| ExtraordinaryError::Geometry)?[0][0];
                    let d = norm(sub(point(actual), expected));
                    if !d.finite() {
                        return Err(ExtraordinaryError::NumericRange);
                    }
                    gap = gap.max(d.hi);
                    stations += 1;
                }
            }
        }
        if gap > last_position {
            return Err(ExtraordinaryError::Geometry);
        }
        return Ok(ExtraordinaryCapConversion {
            valence: source.valence(),
            depth,
            patches: p,
            seams,
            source_cage_deviation_upper_mm: last_position,
            independent_dense_stations: stations,
            independent_dense_deviation_upper_mm: gap,
            excluded_outer_face_ids: source
                .face_ids
                .iter()
                .flat_map(|a| a[1..].iter().copied())
                .collect(),
            outside_original_central_face_domain_unconverted: true,
        });
    }
    if !admitted_regularity {
        return Err(ExtraordinaryError::UnprovedRegularity);
    }
    if last_position > o.max_deviation_mm {
        Err(ExtraordinaryError::PositionTolerance {
            bound_mm: last_position,
            target_mm: o.max_deviation_mm,
        })
    } else {
        Err(ExtraordinaryError::SeamTolerance {
            bound_deg: last_angle,
            target_deg: o.max_seam_normal_angle_deg,
        })
    }
}

#[cfg(test)]
mod masks_test {
    use super::*;
    #[test]
    fn extraordinary_center_mask_agrees_with_original_face_edge_rule_and_limit_invariance() {
        let n = 5;
        let p = (0..n)
            .map(|s| {
                (0..16)
                    .map(|k| {
                        let (s, i, j) = canonical(n, s, k % 4, k / 4);
                        point([
                            s as f64 + 2. * i as f64,
                            j as f64 - 0.25 * i as f64,
                            0.125 * (s + i + j) as f64,
                        ])
                    })
                    .collect()
            })
            .collect();
        let f = Fan { m: 3, p };
        let center = f.at(0, 0, 0);
        let face_mean = scale(
            sum((0..n).map(|s| {
                scale(
                    sum([center, f.at(s, 1, 0), f.at(s, 1, 1), f.at(s, 0, 1)]),
                    I::exact(0.25),
                )
            })),
            I::exact(1.).div(I::exact(n as f64)),
        );
        let edge_mean = scale(
            sum((0..n).map(|s| scale(add(center, f.at(s, 1, 0)), I::exact(0.5)))),
            I::exact(1.).div(I::exact(n as f64)),
        );
        let explicit = scale(
            sum([
                face_mean,
                scale(edge_mean, I::exact(2.)),
                scale(center, I::exact(n as f64 - 3.)),
            ]),
            I::exact(1.).div(I::exact(n as f64)),
        );
        let actual = f.center(false).unwrap();
        let overlap = |a: P, b: P| a.iter().zip(b).all(|(a, b)| a.lo <= b.hi && b.lo <= a.hi);
        assert!(overlap(actual, explicit));
        let refined = f.refine(3).unwrap();
        assert!(overlap(
            f.center(true).unwrap(),
            refined.center(true).unwrap()
        ));
    }
}
