//! Outward binary64 interval mass properties of admitted native polynomial
//! graph slabs and regularized orthogonal solids. Unit density in mm units.
use crate::{graph_lens::EmbeddedGraphSlab, nurbs::Surface, orthogonal::OrthogonalSolid, Point};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MassBounds {
    pub lower: f64,
    pub upper: f64,
}
impl MassBounds {
    fn exact(x: f64) -> Self {
        Self { lower: x, upper: x }
    }
    fn invalid() -> Self {
        Self {
            lower: f64::NEG_INFINITY,
            upper: f64::INFINITY,
        }
    }
    fn add(self, b: Self) -> Self {
        if !self.finite() || !b.finite() {
            return Self::invalid();
        }

        Self {
            lower: (self.lower + b.lower).next_down(),
            upper: (self.upper + b.upper).next_up(),
        }
    }
    fn neg(self) -> Self {
        Self {
            lower: -self.upper,
            upper: -self.lower,
        }
    }
    fn sub(self, b: Self) -> Self {
        self.add(b.neg())
    }
    fn mul(self, b: Self) -> Self {
        if !self.finite() || !b.finite() {
            return Self::invalid();
        }

        let values = [
            self.lower * b.lower,
            self.lower * b.upper,
            self.upper * b.lower,
            self.upper * b.upper,
        ];
        Self {
            lower: values.into_iter().fold(f64::INFINITY, f64::min).next_down(),
            upper: values
                .into_iter()
                .fold(f64::NEG_INFINITY, f64::max)
                .next_up(),
        }
    }
    fn div(self, b: Self) -> Self {
        if !self.finite() || !b.finite() || b.lower <= 0. {
            return Self::invalid();
        }

        self.mul(Self {
            lower: (1. / b.upper).next_down(),
            upper: (1. / b.lower).next_up(),
        })
    }
    fn scale(self, x: f64) -> Self {
        self.mul(Self::exact(x))
    }
    fn square(self) -> Self {
        if !self.finite() {
            return Self::invalid();
        }

        let lo = if self.lower <= 0. && self.upper >= 0. {
            0.
        } else {
            self.lower.abs().min(self.upper.abs())
        };
        let hi = self.lower.abs().max(self.upper.abs());
        Self {
            lower: (lo * lo).next_down().max(0.),
            upper: (hi * hi).next_up(),
        }
    }
    fn sqrt(self) -> Self {
        if !self.finite() || self.upper < 0. {
            return Self::invalid();
        }

        Self {
            lower: self.lower.max(0.).sqrt().next_down().max(0.),
            upper: self.upper.max(0.).sqrt().next_up(),
        }
    }
    fn finite(self) -> bool {
        self.lower.is_finite() && self.upper.is_finite() && self.lower <= self.upper
    }
    pub fn width(self) -> f64 {
        self.upper - self.lower
    }
    pub fn contains(self, x: f64) -> bool {
        self.lower <= x && x <= self.upper
    }
}
type I = MassBounds;
const Z: I = I {
    lower: 0.,
    upper: 0.,
};
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MassPropertiesOptions {
    /// Absolute allowable proven area enclosure width in square millimetres.
    pub area_width_mm2: f64,
    pub max_area_subdivision_depth: usize,
}
impl Default for MassPropertiesOptions {
    fn default() -> Self {
        Self {
            area_width_mm2: 0.05,
            max_area_subdivision_depth: 5,
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativeMassProperties {
    pub volume_mm3: MassBounds,
    pub area_mm2: MassBounds,
    pub centroid_mm: [MassBounds; 3],
    /// Unit density inertia about centroid in world axes; units mm^5.
    pub central_inertia_mm5: [[MassBounds; 3]; 3],
    pub area_subdivision_depth: usize,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum MassPropertiesError {
    InvalidInput,
    UnsupportedSupport,
    NumericRange,
    AreaTolerance { width_mm2: f64, limit_mm2: f64 },
    NativeVolumeMismatch,
}
type R<T> = Result<T, MassPropertiesError>;
fn valid_options(o: MassPropertiesOptions) -> bool {
    o.area_width_mm2.is_finite() && o.area_width_mm2 > 0. && o.max_area_subdivision_depth <= 6
}
fn sum(values: impl IntoIterator<Item = I>) -> I {
    values.into_iter().fold(Z, I::add)
}
fn norm_i(v: [I; 3]) -> I {
    sum(v.map(I::square)).sqrt()
}
fn dot_i(a: [I; 3], b: [I; 3]) -> I {
    sum((0..3).map(|k| a[k].mul(b[k])))
}
fn cross_i(a: [I; 3], b: [I; 3]) -> [I; 3] {
    std::array::from_fn(|k| {
        a[(k + 1) % 3]
            .mul(b[(k + 2) % 3])
            .sub(a[(k + 2) % 3].mul(b[(k + 1) % 3]))
    })
}
fn finish(
    origin: Point,
    v: I,
    first: [I; 3],
    second: [[I; 3]; 3],
    area: I,
    depth: usize,
) -> R<NativeMassProperties> {
    if !v.finite() || v.lower <= 0. || !area.finite() || area.lower <= 0. {
        return Err(MassPropertiesError::NumericRange);
    }
    let c = first.map(|x| x.div(v));
    let centroid = std::array::from_fn(|k| I::exact(origin[k]).add(c[k]));
    let centered: [[I; 3]; 3] =
        std::array::from_fn(|i| std::array::from_fn(|j| second[i][j].sub(v.mul(c[i]).mul(c[j]))));
    let inertia = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            if i == j {
                centered[(i + 1) % 3][(i + 1) % 3].add(centered[(i + 2) % 3][(i + 2) % 3])
            } else {
                centered[i][j].neg()
            }
        })
    });
    if centroid.iter().any(|x| !x.finite())
        || inertia.iter().flatten().any(|x| !x.finite())
        || (0..3).any(|k| inertia[k][k].lower <= 0.)
    {
        return Err(MassPropertiesError::NumericRange);
    }
    Ok(NativeMassProperties {
        volume_mm3: v,
        area_mm2: area,
        centroid_mm: centroid,
        central_inertia_mm5: inertia,
        area_subdivision_depth: depth,
    })
}
fn overlapping(a: I, b: [f64; 2]) -> bool {
    a.lower <= b[1] && b[0] <= a.upper
}
fn center_bounds(points: impl IntoIterator<Item = Point>) -> R<Point> {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in points {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let origin = std::array::from_fn(|k| lo[k] * 0.5 + hi[k] * 0.5);
    if origin.iter().any(|x| !x.is_finite()) {
        Err(MassPropertiesError::NumericRange)
    } else {
        Ok(origin)
    }
}
/// Oriented polygon-boundary tetrahedral integration with outward interval
/// arithmetic, including cavities and multiple regularized orthogonal bodies.
pub fn orthogonal_mass_properties(
    solid: &OrthogonalSolid,
    o: MassPropertiesOptions,
) -> R<NativeMassProperties> {
    if !valid_options(o) || solid.is_empty() {
        return Err(MassPropertiesError::InvalidInput);
    }
    let origin = center_bounds(
        solid
            .faces()
            .iter()
            .flat_map(|f| f.vertices().iter().copied()),
    )?;
    let mut v = Z;
    let mut first = [Z; 3];
    let mut second = [[Z; 3]; 3];
    let mut surface_area = Z;
    for face in solid.faces() {
        let p = face
            .vertices()
            .map(|p| std::array::from_fn(|k| I::exact(p[k]).sub(I::exact(origin[k]))));
        for ids in [[0, 1, 2], [0, 2, 3]] {
            let [a, b, c] = ids.map(|i| p[i]);
            let term = dot_i(a, cross_i(b, c)).div(I::exact(6.));
            let ab = std::array::from_fn(|k| b[k].sub(a[k]));
            let ac = std::array::from_fn(|k| c[k].sub(a[k]));
            surface_area = surface_area.add(norm_i(cross_i(ab, ac)).scale(0.5));
            let s: [I; 3] = std::array::from_fn(|k| a[k].add(b[k]).add(c[k]));
            v = v.add(term);
            for i in 0..3 {
                first[i] = first[i].add(term.mul(s[i]).scale(0.25));
                for j in 0..3 {
                    let q = a[i].mul(a[j]).add(b[i].mul(b[j])).add(c[i].mul(c[j]));
                    second[i][j] =
                        second[i][j].add(term.mul(s[i].mul(s[j]).add(q)).div(I::exact(20.)));
                }
            }
        }
    }
    // Existing independent analytic grid volume/area must fall inside the enclosures.
    if !v.contains(solid.volume_mm3()) || !surface_area.contains(solid.area_mm2()) {
        return Err(MassPropertiesError::NativeVolumeMismatch);
    }
    if surface_area.width() > o.area_width_mm2 {
        return Err(MassPropertiesError::AreaTolerance {
            width_mm2: surface_area.width(),
            limit_mm2: o.area_width_mm2,
        });
    }
    finish(origin, v, first, second, surface_area, 0)
}

#[derive(Clone)]
struct Poly {
    u: usize,
    v: usize,
    c: Vec<I>,
}
fn choose(n: usize, k: usize) -> f64 {
    let k = k.min(n - k);
    let mut x = 1u64;
    for i in 0..k {
        x = x * (n - i) as u64 / (i + 1) as u64;
    }
    x as f64
}
impl Poly {
    fn source(s: &Surface, xyz: usize, origin: f64) -> R<Self> {
        let (u, v) = s.axes();
        let (p, q) = (u.degree(), v.degree());
        if p > 6
            || q > 6
            || p < 1
            || q < 1
            || u.pole_count() != p + 1
            || v.pole_count() != q + 1
            || s.weights().iter().any(|w| *w != s.weights()[0])
        {
            return Err(MassPropertiesError::UnsupportedSupport);
        }
        Ok(Self {
            u: p,
            v: q,
            c: s.poles()
                .iter()
                .map(|p| I::exact(p[xyz]).sub(I::exact(origin)))
                .collect(),
        })
    }
    fn at(&self, i: usize, j: usize) -> I {
        self.c[j * (self.u + 1) + i]
    }
    fn add(&self, b: &Self) -> Self {
        assert_eq!((self.u, self.v), (b.u, b.v));
        Self {
            u: self.u,
            v: self.v,
            c: self.c.iter().zip(&b.c).map(|(a, b)| a.add(*b)).collect(),
        }
    }
    fn sub(&self, b: &Self) -> Self {
        self.add(&b.scale(-1.))
    }
    fn scale(&self, x: f64) -> Self {
        Self {
            u: self.u,
            v: self.v,
            c: self.c.iter().map(|a| a.scale(x)).collect(),
        }
    }
    fn div(&self, x: f64) -> Self {
        Self {
            u: self.u,
            v: self.v,
            c: self.c.iter().map(|a| a.div(I::exact(x))).collect(),
        }
    }
    fn mul(&self, b: &Self) -> Self {
        let (u, v) = (self.u + b.u, self.v + b.v);
        let mut c = vec![Z; (u + 1) * (v + 1)];
        for j in 0..=self.v {
            for i in 0..=self.u {
                for l in 0..=b.v {
                    for k in 0..=b.u {
                        let a = I::exact(choose(self.u, i) * choose(b.u, k))
                            .div(I::exact(choose(u, i + k)));
                        let z = I::exact(choose(self.v, j) * choose(b.v, l))
                            .div(I::exact(choose(v, j + l)));
                        let index = (j + l) * (u + 1) + i + k;
                        c[index] = c[index].add(self.at(i, j).mul(b.at(k, l)).mul(a).mul(z));
                    }
                }
            }
        }
        Self { u, v, c }
    }
    fn derivative(&self, axis: usize) -> Self {
        let (u, v) = if axis == 0 {
            (self.u - 1, self.v)
        } else {
            (self.u, self.v - 1)
        };
        let c = (0..=v)
            .flat_map(|j| {
                (0..=u).map(move |i| {
                    if axis == 0 {
                        self.at(i + 1, j).sub(self.at(i, j)).scale(self.u as f64)
                    } else {
                        self.at(i, j + 1).sub(self.at(i, j)).scale(self.v as f64)
                    }
                })
            })
            .collect();
        Self { u, v, c }
    }
    fn integral(&self) -> I {
        sum(self.c.iter().copied()).div(I::exact(self.c.len() as f64))
    }
    fn split(&self, axis: usize) -> [Self; 2] {
        let mut left = self.clone();
        let mut right = self.clone();
        let (d, fixed) = if axis == 0 {
            (self.u, self.v)
        } else {
            (self.v, self.u)
        };
        let index = |a: usize, b: usize| {
            if axis == 0 {
                b * (self.u + 1) + a
            } else {
                a * (self.u + 1) + b
            }
        };
        for b in 0..=fixed {
            let mut row: Vec<_> = (0..=d).map(|a| self.c[index(a, b)]).collect();
            left.c[index(0, b)] = row[0];
            right.c[index(d, b)] = row[d];
            for level in 1..=d {
                for a in 0..=d - level {
                    row[a] = row[a].add(row[a + 1]).scale(0.5);
                }
                left.c[index(level, b)] = row[0];
                right.c[index(d - level, b)] = row[d - level];
            }
        }
        [left, right]
    }
}
fn area_coefficients(s: &Surface) -> R<[Poly; 3]> {
    let p = [
        Poly::source(s, 0, 0.)?,
        Poly::source(s, 1, 0.)?,
        Poly::source(s, 2, 0.)?,
    ];
    let du = p.each_ref().map(|d| d.derivative(0));
    let dv = p.each_ref().map(|d| d.derivative(1));
    Ok(std::array::from_fn(|k| {
        du[(k + 1) % 3]
            .mul(&dv[(k + 2) % 3])
            .sub(&du[(k + 2) % 3].mul(&dv[(k + 1) % 3]))
    }))
}
fn area_cell(p: &[Poly; 3], depth: usize) -> I {
    if depth == 0 {
        // Jensen lower bound and convex-combination upper bound, each using
        // outward interval arithmetic on the actual Bernstein coefficients.
        let average = p.each_ref().map(Poly::integral);
        let lower = norm_i(average).lower;
        let upper = sum((0..p[0].c.len()).map(|i| norm_i([p[0].c[i], p[1].c[i], p[2].c[i]])))
            .div(I::exact(p[0].c.len() as f64))
            .upper;
        return I { lower, upper };
    }
    let u = p.each_ref().map(|c| c.split(0));
    let mut value = Z;
    for i in 0..2 {
        let v = u.each_ref().map(|c| c[i].split(1));
        for j in 0..2 {
            let c = std::array::from_fn(|k| v[k][j].clone());
            value = value.add(area_cell(&c, depth - 1).scale(0.25));
        }
    }
    value
}
/// Actual polynomial graph slab volume and moments by Bernstein products.
/// Area is independently enclosed with subdivided native derivative cross
/// polynomials, not a display mesh or a numerical sampling assumption.
pub fn graph_slab_mass_properties(
    slab: &EmbeddedGraphSlab,
    o: MassPropertiesOptions,
) -> R<NativeMassProperties> {
    if !valid_options(o) {
        return Err(MassPropertiesError::InvalidInput);
    }
    let surface = |id| {
        slab.shell()
            .faces()
            .iter()
            .find(|f| f.id == id)
            .map(|f| f.region.surface())
            .ok_or(MassPropertiesError::InvalidInput)
    };
    let lower = surface(slab.lower_face_id())?;
    let upper = surface(slab.upper_face_id())?;
    let origin = center_bounds(lower.poles().iter().chain(upper.poles()).copied())?;
    let [x, y, z] = slab.projection_axes();
    let px = Poly::source(lower, x, origin[x])?;
    let py = Poly::source(lower, y, origin[y])?;
    let l = Poly::source(lower, z, origin[z])?;
    let u = Poly::source(upper, z, origin[z])?;
    let mut dx = px.derivative(0);
    let mut dy = py.derivative(1);
    if lower.poles()[1][x] < lower.poles()[0][x] {
        dx = dx.scale(-1.);
    }
    let nu = lower.axes().0.pole_count();
    if lower.poles()[nu][y] < lower.poles()[0][y] {
        dy = dy.scale(-1.);
    }
    let jac = dx.mul(&dy);
    let h = u.sub(&l);
    let vpoly = jac.mul(&h);
    let z1 = vpoly.mul(&u.add(&l)).scale(0.5);
    let z2 = vpoly
        .mul(&u.mul(&u).add(&u.mul(&l)).add(&l.mul(&l)))
        .div(3.);
    let v = vpoly.integral();
    if !v.finite() || !overlapping(v, slab.volume_bounds_mm3()) {
        return Err(MassPropertiesError::NativeVolumeMismatch);
    }
    let mut first = [Z; 3];
    first[x] = vpoly.mul(&px).integral();
    first[y] = vpoly.mul(&py).integral();
    first[z] = z1.integral();
    let mut second = [[Z; 3]; 3];
    second[x][x] = vpoly.mul(&px).mul(&px).integral();
    second[y][y] = vpoly.mul(&py).mul(&py).integral();
    second[z][z] = z2.integral();
    second[x][y] = vpoly.mul(&px).mul(&py).integral();
    second[y][x] = second[x][y];
    second[x][z] = z1.mul(&px).integral();
    second[z][x] = second[x][z];
    second[y][z] = z1.mul(&py).integral();
    second[z][y] = second[y][z];
    let polys = slab
        .shell()
        .faces()
        .iter()
        .map(|f| area_coefficients(f.region.surface()))
        .collect::<R<Vec<_>>>()?;
    for depth in 0..=o.max_area_subdivision_depth {
        let area = sum(polys.iter().map(|p| area_cell(p, depth)));
        if !area.finite() {
            return Err(MassPropertiesError::NumericRange);
        }
        if area.width() <= o.area_width_mm2 {
            return finish(origin, v, first, second, area, depth);
        }
        if depth == o.max_area_subdivision_depth {
            return Err(MassPropertiesError::AreaTolerance {
                width_mm2: area.width(),
                limit_mm2: o.area_width_mm2,
            });
        }
    }
    unreachable!()
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn interval_overflow_cannot_be_masked_by_zero_or_square() {
        let overflow = I::exact(f64::MAX).mul(I::exact(2.));
        assert!(!overflow.finite());
        assert!(!overflow.mul(Z).finite());
        assert!(!overflow.square().sqrt().finite());
    }
}
