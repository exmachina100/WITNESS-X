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
        // For explicitly chosen fixed-outer-corner boundary policy, reflect
        // the one ghost control beyond the physical outer edge. Ray chart
        // mapping happens first. Central cropped masks never use this branch.
        let m = self.m as isize;
        if i > m {
            return sub(scale(self.at(s, m, j), I::exact(2.)), self.at(s, m - 1, j));
        }
        if j > m {
            return sub(scale(self.at(s, i, m), I::exact(2.)), self.at(s, i, m - 1));
        }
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
    /// Actual complete physical boundary subdivision, independent of the
    /// reflected native limit construction. Standard open boundary masks.
    fn refine_complete_source(&self) -> R<Self> {
        let m = 2 * self.m;
        let mut p = Vec::new();
        for s in 0..self.p.len() {
            let mut row = Vec::new();
            for j in 0..=m {
                for i in 0..=m {
                    let (s, i, j) = canonical(self.p.len(), s, i, j);
                    let q = if i == m && j == m {
                        self.at(s, self.m as isize, self.m as isize)
                    } else if i == m || j == m {
                        let fixed = self.m as isize;
                        let side = i == m;
                        let t = if side { j } else { i };
                        let k = (t / 2) as isize;
                        let at = |t: isize| {
                            if side {
                                self.at(s, fixed, t)
                            } else {
                                self.at(s, t, fixed)
                            }
                        };
                        if t % 2 == 0 {
                            sum([
                                scale(at(k - 1), I::exact(0.125)),
                                scale(at(k), I::exact(0.75)),
                                scale(at(k + 1), I::exact(0.125)),
                            ])
                        } else {
                            scale(add(at(k), at(k + 1)), I::exact(0.5))
                        }
                    } else {
                        self.refined_point(s, i, j)?
                    };
                    row.push(checked(q)?);
                }
            }
            p.push(row);
        }
        Ok(Self { m, p })
    }
    fn limit_complete_vertex(&self, s: usize, i: usize, j: usize) -> R<P> {
        let (s, i, j) = canonical(self.p.len(), s, i, j);
        let m = self.m;
        if i == m && j == m {
            return checked(self.at(s, m as isize, m as isize));
        }
        if i == m || j == m {
            let side = i == m;
            let t = if side { j } else { i } as isize;
            let at = |t: isize| {
                if side {
                    self.at(s, m as isize, t)
                } else {
                    self.at(s, t, m as isize)
                }
            };
            return checked(scale(
                sum([at(t - 1), scale(at(t), I::exact(4.)), at(t + 1)]),
                I::exact(1.).div(I::exact(6.)),
            ));
        }
        self.limit(s, i, j)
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

/// Actual original source chart and a mathematically regular tensor limit
/// patch. The native stored binary64 poles carry a proven roundoff bound.
#[derive(Clone, Debug, PartialEq)]
pub struct ExtraordinaryRegularRegion {
    pub sector: usize,
    pub original_face_id: u64,
    pub original_uv_domain: [[f64; 2]; 2],
    pub subdivision_depth: usize,
    pub surface: Surface,
    pub source_to_native_position_upper_mm: f64,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ExtraordinaryCoordinateBounds {
    pub lower: Point,
    pub upper: Point,
}
#[derive(Clone, Debug, PartialEq)]
pub enum ExtraordinarySourceEvaluation {
    Regular {
        region: Box<ExtraordinaryRegularRegion>,
        original_uv: [f64; 2],
        source_jets: Box<[ExtraordinaryCoordinateBounds; 6]>,
        native_jets: Box<[Point; 6]>,
        max_position_residual_upper_mm: f64,
        max_first_second_jet_residual_upper: f64,
    },
    ExtraordinaryVertex {
        original_vertex_id: u64,
        position: ExtraordinaryCoordinateBounds,
    },
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ExtraordinaryEvaluationError {
    InvalidChart,
    RefinementBudget,
    Native(ExtraordinaryError),
}
impl From<ExtraordinaryError> for ExtraordinaryEvaluationError {
    fn from(e: ExtraordinaryError) -> Self {
        Self::Native(e)
    }
}
fn bounds_p(p: P) -> ExtraordinaryCoordinateBounds {
    ExtraordinaryCoordinateBounds {
        lower: p.map(|x| x.lo),
        upper: p.map(|x| x.hi),
    }
}
fn exact_region(
    source: &ExtraordinarySubdFan,
    f: &Fan,
    s: usize,
    i: usize,
    j: usize,
    depth: usize,
) -> R<ExtraordinaryRegularRegion> {
    let h = 2f64.powi(-(depth as i32));
    let domain = [
        [i as f64 * h, (i + 1) as f64 * h],
        [j as f64 * h, (j + 1) as f64 * h],
    ];
    // Tensor cardinal cubic → clamped Bezier; all rational coefficients
    // enclosed outward, with no fit and no sampled geometry inputs.
    let m = [
        [1., 4., 1., 0.],
        [0., 4., 2., 0.],
        [0., 2., 4., 0.],
        [0., 1., 4., 1.],
    ];
    let mut poles = Vec::new();
    let mut error = 0.0_f64;
    for v in 0..4 {
        for u in 0..4 {
            let mut q = point([0.; 3]);
            for b in 0..4 {
                for a in 0..4 {
                    if m[u][a] == 0. || m[v][b] == 0. {
                        continue;
                    }
                    let w = I::exact(m[u][a] * m[v][b]).div(I::exact(36.));
                    q = add(
                        q,
                        scale(
                            f.at(s, i as isize + a as isize - 1, j as isize + b as isize - 1),
                            w,
                        ),
                    );
                }
            }
            let q = checked(q)?;
            let p = q.map(I::mid);
            let d = norm(sub(point(p), q));
            if !d.finite() {
                return Err(ExtraordinaryError::NumericRange);
            }
            error = error.max(d.hi);
            poles.push(p);
        }
    }
    let axis = |d: [f64; 2]| {
        Axis::new(3, [vec![d[0]; 4], vec![d[1]; 4]].concat())
            .map_err(|_| ExtraordinaryError::Geometry)
    };
    let surface = Surface::new(axis(domain[0])?, axis(domain[1])?, poles, vec![1.; 16])
        .map_err(|_| ExtraordinaryError::Geometry)?;
    let root = if depth == 0 { 3 * j + i } else { 0 };
    Ok(ExtraordinaryRegularRegion {
        sector: s,
        original_face_id: source.face_ids[s][root],
        original_uv_domain: domain,
        subdivision_depth: depth,
        surface,
        source_to_native_position_upper_mm: error,
    })
}
fn cardinal(t: I) -> [[I; 4]; 3] {
    let one = I::exact(1.);
    let s = one.sub(t);
    let t2 = t.square();
    let t3 = t2.mul(t);
    let by = |x: I, k: f64| x.div(I::exact(k));
    [
        [
            by(s.square().mul(s), 6.),
            by(t3.scale(3.).sub(t2.scale(6.)).add(I::exact(4.)), 6.),
            by(
                t3.scale(-3.).add(t2.scale(3.)).add(t.scale(3.)).add(one),
                6.,
            ),
            by(t3, 6.),
        ],
        [
            s.square().scale(-0.5),
            by(t2.scale(9.).sub(t.scale(12.)), 6.),
            by(t2.scale(-9.).add(t.scale(6.)).add(I::exact(3.)), 6.),
            t2.scale(0.5),
        ],
        [s, t.scale(3.).sub(I::exact(2.)), one.sub(t.scale(3.)), t],
    ]
}
const SOURCE_JETS: [[usize; 2]; 6] = [[0, 0], [1, 0], [0, 1], [2, 0], [1, 1], [0, 2]];
/// Evaluate an admissible original source chart (0..2 in each sector).
/// At a central extraordinary face station, refine the actual source until
/// the station enters a regular child chart; no approximation or finite
/// difference is used to derive source jets. The extraordinary vertex has
/// a certified position only: its parameter jet is explicitly not claimed.
/// Stations requiring deeper than caller's budget refuse, likewise outer
/// support faces whose boundary policy is unspecified.
pub fn evaluate_extraordinary_source(
    source: &ExtraordinarySubdFan,
    sector: usize,
    uv: [f64; 2],
    max_depth: usize,
) -> Result<ExtraordinarySourceEvaluation, ExtraordinaryEvaluationError> {
    evaluate_with_extent(source, sector, uv, max_depth, 2)
}
/// Explicit physical open boundary policy: midpoint edge points, 1-6-1/8
/// boundary vertex points, fixed outer sector corners. Every source chart
/// [0,3]^2 is admitted under this policy, including physical outer edges.
pub fn evaluate_extraordinary_source_fixed_boundary(
    source: &ExtraordinarySubdFan,
    sector: usize,
    uv: [f64; 2],
    max_depth: usize,
) -> Result<ExtraordinarySourceEvaluation, ExtraordinaryEvaluationError> {
    evaluate_with_extent(source, sector, uv, max_depth, 3)
}
fn evaluate_with_extent(
    source: &ExtraordinarySubdFan,
    sector: usize,
    uv: [f64; 2],
    max_depth: usize,
    extent: usize,
) -> Result<ExtraordinarySourceEvaluation, ExtraordinaryEvaluationError> {
    use ExtraordinaryEvaluationError::*;
    if sector >= source.valence()
        || !(1..=24).contains(&max_depth)
        || uv
            .iter()
            .any(|t| !t.is_finite() || *t < 0. || *t > extent as f64)
    {
        return Err(InvalidChart);
    }
    let mut f = Fan::new(source);
    if uv == [0., 0.] {
        return Ok(ExtraordinarySourceEvaluation::ExtraordinaryVertex {
            original_vertex_id: source.sectors[sector][0].id,
            position: bounds_p(f.center(true)?),
        });
    }
    let mut depth = 0;
    let (i, j) = if uv[0] >= 1. || uv[1] >= 1. {
        (
            (uv[0].floor() as usize).min(extent - 1),
            (uv[1].floor() as usize).min(extent - 1),
        )
    } else {
        loop {
            depth += 1;
            if depth > max_depth {
                return Err(RefinementBudget);
            }
            f = f.refine(3)?;
            let h = 2f64.powi(-(depth as i32));
            let i = usize::from(uv[0] >= h);
            let j = usize::from(uv[1] >= h);
            if i != 0 || j != 0 {
                break (i, j);
            }
        }
    };
    let region = exact_region(source, &f, sector, i, j, depth)?;
    let [u, v] = region.original_uv_domain;
    let hu = I::exact(u[1]).sub(I::exact(u[0]));
    let hv = I::exact(v[1]).sub(I::exact(v[0]));
    let a = cardinal(I::exact(uv[0]).sub(I::exact(u[0])).div(hu));
    let b = cardinal(I::exact(uv[1]).sub(I::exact(v[0])).div(hv));
    let jets = SOURCE_JETS.map(|[du, dv]| {
        let mut p = point([0.; 3]);
        for (y, &by) in b[dv].iter().enumerate() {
            for (x, &ax) in a[du].iter().enumerate() {
                p = add(
                    p,
                    scale(
                        f.at(
                            sector,
                            i as isize + x as isize - 1,
                            j as isize + y as isize - 1,
                        ),
                        ax.mul(by),
                    ),
                );
            }
        }
        let h = (0..du)
            .fold(I::exact(1.), |r, _| r.mul(hu))
            .mul((0..dv).fold(I::exact(1.), |r, _| r.mul(hv)));
        scale(p, I::exact(1.).div(h))
    });
    for p in jets {
        checked(p)?;
    }
    let native = region
        .surface
        .jet_ordered(uv[0], uv[1], 2)
        .map_err(|_| Native(ExtraordinaryError::Geometry))?;
    let native = SOURCE_JETS.map(|[a, b]| native[a][b]);
    let errors: [I; 6] = std::array::from_fn(|k| norm(sub(point(native[k]), jets[k])));
    if errors.iter().any(|x| !x.finite()) {
        return Err(Native(ExtraordinaryError::NumericRange));
    }
    Ok(ExtraordinarySourceEvaluation::Regular {
        region: Box::new(region),
        original_uv: uv,
        source_jets: Box::new(jets.map(bounds_p)),
        native_jets: Box::new(native),
        max_position_residual_upper_mm: errors[0].hi,
        max_first_second_jet_residual_upper: errors[1..].iter().map(|x| x.hi).fold(0., f64::max),
    })
}

/// A complete original central-face sector network: exact regular ring
/// polynomial regions plus one bounded approximate cubic center cap.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ExtraordinaryNetworkPatchKind {
    ExactRegular,
    ApproximateCenter,
}
#[derive(Clone, Debug, PartialEq)]
pub struct ExtraordinaryNetworkPatch {
    pub sector: usize,
    pub original_face_id: u64,
    pub original_uv_domain: [[f64; 2]; 2],
    pub kind: ExtraordinaryNetworkPatchKind,
    pub surface: Surface,
    pub source_deviation_upper_mm: f64,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum ExtraordinaryNetworkEdgeKey {
    Sector {
        sector: usize,
        axis: usize,
        fixed_dyadic_index: u32,
    },
    OriginalRay {
        ray: usize,
    },
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ExtraordinaryNetworkEdge {
    pub key: ExtraordinaryNetworkEdgeKey,
    pub dyadic_interval: [u32; 2],
    pub patch_indices: [usize; 2],
    pub source_ray_vertex_ids: Option<[u64; 2]>,
    pub source_original_edge_vertex_ids: Option<[u64; 2]>,
    pub source_position_coefficient_bound_mm: f64,
    pub normal_angle_upper_deg: f64,
    pub touches_approximate_center: bool,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ExtraordinaryNetworkBoundary {
    pub key: ExtraordinaryNetworkEdgeKey,
    pub dyadic_interval: [u32; 2],
    pub patch_index: usize,
    pub original_face_id: u64,
    pub original_source_edge_vertex_ids: [u64; 2],
}
#[derive(Clone, Debug, PartialEq)]
pub struct ExtraordinaryCentralNetwork {
    pub valence: usize,
    pub depth: usize,
    pub dyadic_denominator: u32,
    pub patches: Vec<ExtraordinaryNetworkPatch>,
    pub seams: Vec<ExtraordinaryNetworkEdge>,
    pub outer_boundary: Vec<ExtraordinaryNetworkBoundary>,
    pub maximum_source_deviation_upper_mm: f64,
    pub maximum_seam_position_upper_mm: f64,
    pub maximum_seam_angle_upper_deg: f64,
    pub original_central_chart_coverage: [f64; 2],
    pub original_admissible_chart_coverage: [f64; 2],
    pub independent_full_source_stations: usize,
    pub independent_full_source_max_deviation_upper_mm: f64,
    pub excluded_support_face_ids: Vec<u64>,
}
#[derive(Clone, Copy)]
struct EdgeUse {
    patch: usize,
    axis: usize,
    high: bool,
    range: [u32; 2],
}
fn line_cubic(a: Point, b: Point) -> [Point; 4] {
    [
        a,
        std::array::from_fn(|k| (2. * a[k] + b[k]) / 3.),
        std::array::from_fn(|k| (a[k] + 2. * b[k]) / 3.),
        b,
    ]
}
fn coons_cap(
    source: &ExtraordinarySubdFan,
    f: &Fan,
    depth: usize,
    s: usize,
    right: &Surface,
    top: &Surface,
) -> R<ExtraordinaryNetworkPatch> {
    let h = 2f64.powi(-(depth as i32));
    let p00 = f.limit(s, 0, 0)?.map(I::mid);
    let p10 = f.limit(s, 1, 0)?.map(I::mid);
    let p01 = f.limit(s, 0, 1)?.map(I::mid);
    let p11 = f.limit(s, 1, 1)?.map(I::mid);
    let bottom = line_cubic(p00, p10);
    let left = line_cubic(p00, p01);
    let mut r: [Point; 4] = std::array::from_fn(|k| right.poles()[4 * k]);
    r[0] = p10;
    r[3] = p11;
    let mut t: [Point; 4] = std::array::from_fn(|k| top.poles()[k]);
    t[0] = p01;
    t[3] = p11;
    let mut poles = Vec::new();
    for j in 0..4 {
        for i in 0..4 {
            let p = if j == 0 {
                bottom[i]
            } else if j == 3 {
                t[i]
            } else if i == 0 {
                left[j]
            } else if i == 3 {
                r[j]
            } else {
                let u = i as f64 / 3.;
                let v = j as f64 / 3.;
                std::array::from_fn(|k| {
                    (1. - v) * bottom[i][k] + v * t[i][k] + (1. - u) * left[j][k] + u * r[j][k]
                        - ((1. - u) * (1. - v) * p00[k]
                            + u * (1. - v) * p10[k]
                            + (1. - u) * v * p01[k]
                            + u * v * p11[k])
                })
            };
            poles.push(p);
        }
    }
    let axis = || {
        Axis::new(3, [vec![0.; 4], vec![h; 4]].concat()).map_err(|_| ExtraordinaryError::Geometry)
    };
    let surface = Surface::new(axis()?, axis()?, poles, vec![1.; 16])
        .map_err(|_| ExtraordinaryError::Geometry)?;
    // Whole bicubic normal regularity: products of all derivative controls
    // are convex-combined, so positive projection proves nondegeneracy.
    let (du, dv) = full_derivative_controls(&surface);
    angle_cone(&all_crosses(&du, &dv))?;
    // Cage includes all actual approximation poles, with original source
    // control enclosures from the central source support proof.
    let tmp = ExtraordinaryCapPatch {
        original_face_id: source.face_ids[s][0],
        original_corner_vertex_ids: [0; 4],
        sector: s,
        original_uv_domain: [0., h],
        surface: surface.clone(),
    };
    let bound = diameter(f, &[tmp])?;
    Ok(ExtraordinaryNetworkPatch {
        sector: s,
        original_face_id: source.face_ids[s][0],
        original_uv_domain: [[0., h], [0., h]],
        kind: ExtraordinaryNetworkPatchKind::ApproximateCenter,
        surface,
        source_deviation_upper_mm: bound,
    })
}
fn all_crosses(a: &[P], b: &[P]) -> Vec<P> {
    a.iter()
        .flat_map(|&x| b.iter().map(move |&y| cross(x, y)))
        .collect()
}
fn full_derivative_controls(s: &Surface) -> (Vec<P>, Vec<P>) {
    let p = s.poles();
    let du = (0..12)
        .map(|k| {
            let i = k / 3 * 4 + k % 3;
            sub(point(p[i + 1]), point(p[i]))
        })
        .collect();
    let dv = (0..12).map(|i| sub(point(p[i + 4]), point(p[i]))).collect();
    (du, dv)
}
fn curve_split(p: &[P], t: I) -> (Vec<P>, Vec<P>) {
    let mut layer = p.to_vec();
    let mut a = vec![layer[0]];
    let mut b = vec![layer[layer.len() - 1]];
    let u = I::exact(1.).sub(t);
    while layer.len() > 1 {
        layer = layer
            .windows(2)
            .map(|q| add(scale(q[0], u), scale(q[1], t)))
            .collect();
        a.push(layer[0]);
        b.push(layer[layer.len() - 1]);
    }
    b.reverse();
    (a, b)
}
fn restrict_curve(p: &[P], a: f64, b: f64) -> Vec<P> {
    let left = if b == 1. {
        p.to_vec()
    } else {
        curve_split(p, I::exact(b)).0
    };
    if a == 0. {
        left
    } else {
        curve_split(&left, I::exact(a).div(I::exact(b))).1
    }
}
fn edge_curves(s: &Surface, e: EdgeUse) -> (Vec<P>, Vec<P>, Vec<P>) {
    let get =
        |i: usize, j: usize| point(s.poles()[if e.axis == 0 { j * 4 + i } else { i * 4 + j }]);
    let k = if e.high { 3 } else { 0 };
    let neighbor = if e.high { 2 } else { 1 };
    let pos = (0..4).map(|j| get(k, j)).collect::<Vec<_>>();
    let tangential = pos.windows(2).map(|p| sub(p[1], p[0])).collect::<Vec<_>>();
    let transverse = (0..4)
        .map(|j| {
            if e.high {
                sub(get(k, j), get(neighbor, j))
            } else {
                sub(get(neighbor, j), get(k, j))
            }
        })
        .collect::<Vec<_>>();
    // For normals use native U×V, positive derivative scaling factors can
    // be omitted (they multiply each cross by the same positive scalar).
    if e.axis == 0 {
        (pos, transverse, tangential)
    } else {
        (pos, tangential, transverse)
    }
}
fn compare_edges(
    p: &[ExtraordinaryNetworkPatch],
    a: EdgeUse,
    b: EdgeUse,
    range: [u32; 2],
    angle_target: f64,
) -> R<(f64, f64)> {
    let map = |e: EdgeUse| {
        let span = (e.range[1] - e.range[0]) as f64;
        [
            (range[0] - e.range[0]) as f64 / span,
            (range[1] - e.range[0]) as f64 / span,
        ]
    };
    let a_map = map(a);
    let b_map = map(b);
    let (ap, au, av) = edge_curves(&p[a.patch].surface, a);
    let (bp, bu, bv) = edge_curves(&p[b.patch].surface, b);
    let ap = restrict_curve(&ap, a_map[0], a_map[1]);
    let bp = restrict_curve(&bp, b_map[0], b_map[1]);
    let position = ap
        .iter()
        .zip(&bp)
        .map(|(&a, &b)| norm(sub(a, b)).hi)
        .fold(0., f64::max);
    if !position.is_finite() {
        return Err(ExtraordinaryError::NumericRange);
    }
    let a_u = restrict_curve(&au, a_map[0], a_map[1]);
    let a_v = restrict_curve(&av, a_map[0], a_map[1]);
    let b_u = restrict_curve(&bu, b_map[0], b_map[1]);
    let b_v = restrict_curve(&bv, b_map[0], b_map[1]);
    // A common normal cone over a long curved seam can overestimate angle
    // between coincident surfaces. Restrict to dyadic subintervals and bound
    // every derivative Bernstein cross pair on both sides; no point-only gate.
    let mut last = f64::INFINITY;
    for segments in [1, 4, 16, 64] {
        let mut angle = 0.0_f64;
        for i in 0..segments {
            let lo = i as f64 / segments as f64;
            let hi = (i + 1) as f64 / segments as f64;
            let mut n = all_crosses(&restrict_curve(&a_u, lo, hi), &restrict_curve(&a_v, lo, hi));
            n.extend(all_crosses(
                &restrict_curve(&b_u, lo, hi),
                &restrict_curve(&b_v, lo, hi),
            ));
            let q = match angle_cone(&n) {
                Ok(x) => x,
                Err(ExtraordinaryError::UnprovedRegularity) => f64::INFINITY,
                Err(e) => return Err(e),
            };
            angle = angle.max(q);
        }
        last = angle;
        if angle <= angle_target {
            return Ok((position, angle));
        }
    }
    Ok((position, last))
}
fn original_edge(
    source: &ExtraordinarySubdFan,
    key: ExtraordinaryNetworkEdgeKey,
    range: [u32; 2],
    den: u32,
) -> Option<[u64; 2]> {
    use ExtraordinaryNetworkEdgeKey::*;
    let a = (range[0] / den) as usize;
    if range[1] > (a as u32 + 1) * den || a >= 3 {
        return None;
    }
    match key {
        OriginalRay { ray } => Some([source.sectors[ray][a].id, source.sectors[ray][a + 1].id]),
        Sector {
            sector,
            axis,
            fixed_dyadic_index,
        } if fixed_dyadic_index % den == 0 => {
            let f = (fixed_dyadic_index / den) as usize;
            if f > 3 {
                return None;
            }
            let idx = |t: usize| if axis == 0 { 4 * t + f } else { 4 * f + t };
            Some([
                source.sectors[sector][idx(a)].id,
                source.sectors[sector][idx(a + 1)].id,
            ])
        }
        _ => None,
    }
}
fn build_topology(
    source: &ExtraordinarySubdFan,
    p: &[ExtraordinaryNetworkPatch],
    depth: usize,
    extent: u32,
    o: ExtraordinaryOptions,
) -> R<(
    Vec<ExtraordinaryNetworkEdge>,
    Vec<ExtraordinaryNetworkBoundary>,
    f64,
    f64,
)> {
    use ExtraordinaryNetworkEdgeKey::*;
    let denominator = 1u32 << depth;
    let n = source.valence();
    let outer_index = denominator * extent;
    // Prove integer dyadic rectangle tiling of every admitted source chart.
    for sector in 0..n {
        let rects = p
            .iter()
            .filter(|q| q.sector == sector)
            .map(|q| {
                q.original_uv_domain
                    .map(|v| v.map(|x| (x * denominator as f64) as u32))
            })
            .collect::<Vec<_>>();
        let mut area = 0u64;
        for (i, &[u, v]) in rects.iter().enumerate() {
            if u[0] >= u[1] || v[0] >= v[1] || u[1] > outer_index || v[1] > outer_index {
                return Err(ExtraordinaryError::Geometry);
            }
            area += u64::from(u[1] - u[0]) * u64::from(v[1] - v[0]);
            for &[a, b] in rects.iter().skip(i + 1) {
                if u[0].max(a[0]) < u[1].min(a[1]) && v[0].max(b[0]) < v[1].min(b[1]) {
                    return Err(ExtraordinaryError::Geometry);
                }
            }
        }
        if area != u64::from(outer_index) * u64::from(outer_index) {
            return Err(ExtraordinaryError::Geometry);
        }
    }
    let mut groups: BTreeMap<ExtraordinaryNetworkEdgeKey, Vec<EdgeUse>> = BTreeMap::new();
    for (patch, q) in p.iter().enumerate() {
        let d = q
            .original_uv_domain
            .map(|v| v.map(|x| (x * denominator as f64) as u32));
        for axis in 0..2 {
            for high in [false, true] {
                let fixed = d[axis][usize::from(high)];
                let range = d[1 - axis];
                let key = if fixed == 0 {
                    OriginalRay {
                        ray: if axis == 1 {
                            q.sector
                        } else {
                            (q.sector + 1) % n
                        },
                    }
                } else {
                    Sector {
                        sector: q.sector,
                        axis,
                        fixed_dyadic_index: fixed,
                    }
                };
                groups.entry(key).or_default().push(EdgeUse {
                    patch,
                    axis,
                    high,
                    range,
                });
            }
        }
    }
    let mut seams = vec![];
    let mut outer = vec![];
    let mut max_pos = 0.0_f64;
    let mut max_angle = 0.0_f64;
    for (key, uses) in groups {
        let endpoints = uses
            .iter()
            .flat_map(|e| e.range)
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect::<Vec<_>>();
        for x in endpoints.windows(2) {
            let range = [x[0], x[1]];
            if range[0] == range[1] {
                continue;
            }
            let matches = uses
                .iter()
                .copied()
                .filter(|e| e.range[0] <= range[0] && e.range[1] >= range[1])
                .collect::<Vec<_>>();
            if matches.is_empty() {
                continue;
            }
            if let [a] = matches.as_slice() {
                if !matches!(key,Sector{fixed_dyadic_index,..} if fixed_dyadic_index==outer_index) {
                    return Err(ExtraordinaryError::Geometry);
                }
                outer.push(ExtraordinaryNetworkBoundary {
                    key,
                    dyadic_interval: range,
                    patch_index: a.patch,
                    original_face_id: p[a.patch].original_face_id,
                    original_source_edge_vertex_ids: original_edge(source, key, range, denominator)
                        .ok_or(ExtraordinaryError::Geometry)?,
                });
                continue;
            }
            let [a, b] = matches.as_slice() else {
                return Err(ExtraordinaryError::Geometry);
            };
            if a.patch == b.patch
                || match key {
                    OriginalRay { .. } => a.high || b.high || a.axis == b.axis,
                    Sector { .. } => a.high == b.high || a.axis != b.axis,
                }
            {
                return Err(ExtraordinaryError::Geometry);
            }
            let (pos, angle) = compare_edges(p, *a, *b, range, o.max_seam_normal_angle_deg)?;
            max_pos = max_pos.max(pos);
            max_angle = max_angle.max(angle);
            if pos > 1e-8 {
                return Err(ExtraordinaryError::PositionTolerance {
                    bound_mm: pos,
                    target_mm: 1e-8,
                });
            }
            let source_original_edge_vertex_ids = original_edge(source, key, range, denominator);
            let source_ray_vertex_ids = if matches!(key, OriginalRay { .. }) {
                source_original_edge_vertex_ids
            } else {
                None
            };
            seams.push(ExtraordinaryNetworkEdge {
                key,
                dyadic_interval: range,
                patch_indices: [a.patch, b.patch],
                source_ray_vertex_ids,
                source_original_edge_vertex_ids,
                source_position_coefficient_bound_mm: pos,
                normal_angle_upper_deg: angle,
                touches_approximate_center: p[a.patch].kind
                    == ExtraordinaryNetworkPatchKind::ApproximateCenter
                    || p[b.patch].kind == ExtraordinaryNetworkPatchKind::ApproximateCenter,
            });
        }
    }
    Ok((seams, outer, max_pos, max_angle))
}
/// Complete each central original source face [0,1]^2 using 3 genuine exact
/// regular children per actual Catmull–Clark subdivision level and one
/// approximate cubic center cap. The Coons cap uses the adjacent exact ring
/// outer curves; all internal/T-junction edges are topologically paired and
/// full polynomial position and normal cone bounds verified. The remaining
/// eight outer support faces per sector are not emitted (unspecified physical
/// boundary policy). No claim of exact tangent/curvature at the cap joins.
pub fn convert_extraordinary_central_network(
    source: &ExtraordinarySubdFan,
    o: ExtraordinaryOptions,
) -> R<ExtraordinaryCentralNetwork> {
    build_network(source, o, 1)
}
/// Convert the entire admissible inner chart [0,2]^2 of every original sector;
/// three adjacent original regular faces plus the fully tiled central face.
/// The five outer source cage faces are not admitted without physical
/// boundary interpolation rules. This is an open native network.
pub fn convert_extraordinary_admissible_fan(
    source: &ExtraordinarySubdFan,
    o: ExtraordinaryOptions,
) -> R<ExtraordinaryCentralNetwork> {
    build_network(source, o, 2)
}
/// Convert all nine original faces per sector under an explicitly chosen
/// physical fixed-corner open boundary rule. No outer support faces are
/// omitted; native output remains an open sheet, not a closed solid.
pub fn convert_extraordinary_complete_fixed_boundary_fan(
    source: &ExtraordinarySubdFan,
    o: ExtraordinaryOptions,
) -> R<ExtraordinaryCentralNetwork> {
    build_network(source, o, 3)
}
fn complete_source_evidence(
    source: &ExtraordinarySubdFan,
    patches: &[ExtraordinaryNetworkPatch],
) -> R<(usize, f64)> {
    let full = Fan::new(source)
        .refine_complete_source()?
        .refine_complete_source()?
        .refine_complete_source()?;
    let mut max = 0.0_f64;
    let mut stations = 0;
    for s in 0..source.valence() {
        for j in 0..=full.m {
            for i in 0..=full.m {
                let uv = [i as f64 / 8., j as f64 / 8.];
                let p = patches
                    .iter()
                    .find(|p| {
                        p.sector == s
                            && (0..2).all(|k| {
                                uv[k] >= p.original_uv_domain[k][0]
                                    && uv[k] <= p.original_uv_domain[k][1]
                            })
                    })
                    .ok_or(ExtraordinaryError::Geometry)?;
                let actual = p
                    .surface
                    .jet_ordered(uv[0], uv[1], 0)
                    .map_err(|_| ExtraordinaryError::Geometry)?[0][0];
                let expected = full.limit_complete_vertex(s, i, j)?;
                let bound = norm(sub(point(actual), expected));
                if !bound.finite() {
                    return Err(ExtraordinaryError::NumericRange);
                }
                if bound.hi > p.source_deviation_upper_mm + 1e-8 {
                    return Err(ExtraordinaryError::Geometry);
                }
                max = max.max(bound.hi);
                stations += 1;
            }
        }
    }
    Ok((stations, max))
}
fn build_network(
    source: &ExtraordinarySubdFan,
    o: ExtraordinaryOptions,
    extent: u32,
) -> R<ExtraordinaryCentralNetwork> {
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
    let mut rings = vec![];
    if extent >= 2 {
        for s in 0..source.valence() {
            for (i, j) in (0..extent as usize)
                .flat_map(|j| (0..extent as usize).map(move |i| (i, j)))
                .filter(|&(i, j)| i != 0 || j != 0)
            {
                let q = exact_region(source, &f, s, i, j, 0)?;
                let (du, dv) = full_derivative_controls(&q.surface);
                angle_cone(&all_crosses(&du, &dv))?;
                rings.push(ExtraordinaryNetworkPatch {
                    sector: s,
                    original_face_id: q.original_face_id,
                    original_uv_domain: q.original_uv_domain,
                    kind: ExtraordinaryNetworkPatchKind::ExactRegular,
                    surface: q.surface,
                    source_deviation_upper_mm: q.source_to_native_position_upper_mm,
                });
            }
        }
    }
    let mut last_pos = f64::INFINITY;
    let mut last_angle = f64::INFINITY;
    let n = source.valence();
    let mut regular = false;
    for depth in 1..=o.max_refinement_depth {
        f = f.refine(3)?;
        let start = rings.len();
        for s in 0..n {
            for (i, j) in [(1, 0), (0, 1), (1, 1)] {
                let q = exact_region(source, &f, s, i, j, depth)?;
                let (du, dv) = full_derivative_controls(&q.surface);
                angle_cone(&all_crosses(&du, &dv))?;
                rings.push(ExtraordinaryNetworkPatch {
                    sector: s,
                    original_face_id: q.original_face_id,
                    original_uv_domain: q.original_uv_domain,
                    kind: ExtraordinaryNetworkPatchKind::ExactRegular,
                    surface: q.surface,
                    source_deviation_upper_mm: q.source_to_native_position_upper_mm,
                });
            }
        }
        let caps = (0..n)
            .map(|s| {
                coons_cap(
                    source,
                    &f,
                    depth,
                    s,
                    &rings[start + s * 3].surface,
                    &rings[start + s * 3 + 1].surface,
                )
            })
            .collect::<R<Vec<_>>>();
        let caps = match caps {
            Ok(x) => x,
            Err(ExtraordinaryError::UnprovedRegularity) => continue,
            Err(e) => return Err(e),
        };
        regular = true;
        last_pos = rings
            .iter()
            .chain(&caps)
            .map(|q| q.source_deviation_upper_mm)
            .fold(0., f64::max);
        if last_pos > o.max_deviation_mm {
            continue;
        }
        let mut patches = rings.clone();
        patches.extend(caps);
        let (seams, outer, max_pos, max_angle) =
            build_topology(source, &patches, depth, extent, o)?;
        last_angle = max_angle;
        if last_angle > o.max_seam_normal_angle_deg {
            continue;
        }
        let (independent_full_source_stations, independent_full_source_max_deviation_upper_mm) =
            if extent == 3 {
                complete_source_evidence(source, &patches)?
            } else {
                (0, 0.)
            };
        return Ok(ExtraordinaryCentralNetwork {
            valence: n,
            depth,
            dyadic_denominator: 1u32 << depth,
            patches,
            seams,
            outer_boundary: outer,
            maximum_source_deviation_upper_mm: last_pos,
            maximum_seam_position_upper_mm: max_pos,
            maximum_seam_angle_upper_deg: last_angle,
            original_central_chart_coverage: [0., 1.],
            original_admissible_chart_coverage: [0., extent as f64],
            independent_full_source_stations,
            independent_full_source_max_deviation_upper_mm,
            excluded_support_face_ids: source
                .face_ids
                .iter()
                .flat_map(|a| {
                    a.iter()
                        .enumerate()
                        .filter(move |(k, _)| {
                            if extent == 1 {
                                *k > 0
                            } else if extent == 2 {
                                k % 3 >= 2 || k / 3 >= 2
                            } else {
                                false
                            }
                        })
                        .map(|(_, id)| *id)
                })
                .collect(),
        });
    }
    if !regular {
        return Err(ExtraordinaryError::UnprovedRegularity);
    }
    if last_pos > o.max_deviation_mm {
        Err(ExtraordinaryError::PositionTolerance {
            bound_mm: last_pos,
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
