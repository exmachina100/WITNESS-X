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
    AreaTolerance {
        width_mm2: f64,
        limit_mm2: f64,
    },
    NativeVolumeMismatch,
    MomentTolerance {
        relative_width: f64,
        limit: f64,
        depth: usize,
    },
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
        // Native product factors are independent by axis. Precompute the
        // very same outward-rounded intervals once per coefficient pair;
        // retain each contribution and accumulation in its original order.
        let factors = |a: usize, b: usize| {
            (0..=a)
                .flat_map(|i| {
                    (0..=b).map(move |k| {
                        I::exact(choose(a, i) * choose(b, k)).div(I::exact(choose(a + b, i + k)))
                    })
                })
                .collect::<Vec<_>>()
        };
        let uf = factors(self.u, b.u);
        let vf = factors(self.v, b.v);
        for j in 0..=self.v {
            for i in 0..=self.u {
                for l in 0..=b.v {
                    for k in 0..=b.u {
                        let a = uf[i * (b.u + 1) + k];
                        let z = vf[j * (b.v + 1) + l];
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
        let mut row = vec![Z; d + 1];
        for b in 0..=fixed {
            for (a, value) in row.iter_mut().enumerate() {
                *value = self.c[index(a, b)];
            }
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
        let [[a0, a1], [b0, b1], [c0, c1]] = u.each_ref().map(|c| c[i].split(1));
        for c in [[a0, b0, c0], [a1, b1, c1]] {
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
    let mx = vpoly.mul(&px);
    let my = vpoly.mul(&py);
    first[x] = mx.integral();
    first[y] = my.integral();
    first[z] = z1.integral();
    let mut second = [[Z; 3]; 3];
    second[x][x] = mx.mul(&px).integral();
    second[y][y] = my.mul(&py).integral();
    second[z][z] = z2.integral();
    second[x][y] = mx.mul(&py).integral();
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

/// Enclose the exact mathematical constant pi, not just its nearest binary64.
fn pi_i() -> I {
    let p = std::f64::consts::PI;
    I {
        lower: p.next_down(),
        upper: p.next_up(),
    }
}
fn centered_analytic(
    origin: [I; 3],
    volume: I,
    area: I,
    diagonal: [I; 3],
    native_volume: Option<[f64; 2]>,
    o: MassPropertiesOptions,
) -> R<NativeMassProperties> {
    if !valid_options(o) {
        return Err(MassPropertiesError::InvalidInput);
    }
    if !volume.finite()
        || volume.lower <= 0.
        || !area.finite()
        || area.lower <= 0.
        || origin.iter().any(|x| !x.finite())
        || diagonal.iter().any(|x| !x.finite() || x.lower <= 0.)
    {
        return Err(MassPropertiesError::NumericRange);
    }
    if let Some(b) = native_volume {
        if !overlapping(volume, b) {
            return Err(MassPropertiesError::NativeVolumeMismatch);
        }
    }
    let width = area.width().next_up();
    if width > o.area_width_mm2 {
        return Err(MassPropertiesError::AreaTolerance {
            width_mm2: width,
            limit_mm2: o.area_width_mm2,
        });
    }
    Ok(NativeMassProperties {
        volume_mm3: volume,
        area_mm2: area,
        centroid_mm: origin,
        central_inertia_mm5: std::array::from_fn(|i| {
            std::array::from_fn(|j| if i == j { diagonal[i] } else { Z })
        }),
        area_subdivision_depth: 0,
    })
}
/// Closed-form unit-density moments of a certified native periodic ring
/// torus, independently re-admitting the original circular rational meridian
/// and comparing the entire result because its public fields are mutable.
pub fn native_torus_mass_properties(
    source: &crate::graph_lens::NativeRationalRevolve,
    spec: crate::graph_lens::NativeRationalRevolveSpec,
    o: MassPropertiesOptions,
) -> R<NativeMassProperties> {
    let original =
        crate::graph_lens::revolve_native_closed_rational_meridian(&source.original_meridian, spec)
            .map_err(|_| MassPropertiesError::UnsupportedSupport)?;
    if !source.certificate.embedded_periodic_surface || original != *source {
        return Err(MassPropertiesError::UnsupportedSupport);
    }
    let r = I::exact(spec.minor_radius_mm);
    let major = I::exact(spec.major_radius_mm);
    let pi2 = pi_i().square();
    let volume = pi2.mul(major).mul(r.square()).scale(2.);
    let area = pi2.mul(major).mul(r).scale(4.);
    let radial = volume.mul(major.square().scale(0.5).add(r.square().scale(0.625)));
    let axial = volume.mul(major.square().add(r.square().scale(0.75)));
    let mut center = [Z; 3];
    center[spec.axes[0]] = I::exact(spec.axis_center_mm[0]);
    center[spec.axes[1]] = I::exact(spec.axis_center_mm[1]);
    center[spec.axes[2]] = I::exact(spec.axial_center_mm);
    let mut diagonal = [radial; 3];
    diagonal[spec.axes[2]] = axial;
    centered_analytic(center, volume, area, diagonal, None, o)
}
fn cylinder_mass(
    outer: crate::cylinder_boolean::NativeCylinderSpec,
    inner_radius: f64,
    v: [f64; 2],
    o: MassPropertiesOptions,
) -> R<NativeMassProperties> {
    let a = I::exact(outer.radius_mm);
    let b = I::exact(inner_radius);
    let z0 = I::exact(outer.z_mm[0]);
    let z1 = I::exact(outer.z_mm[1]);
    let h = z1.sub(z0);
    let cross_area = pi_i().mul(a.sub(b)).mul(a.add(b));
    let volume = cross_area.mul(h);
    let area = cross_area
        .scale(2.)
        .add(pi_i().scale(2.).mul(a.add(b)).mul(h));
    let radial_sum = a.square().add(b.square());
    let radial = volume.mul(radial_sum.scale(0.25).add(h.square().div(I::exact(12.))));
    let axial = volume.mul(radial_sum.scale(0.5));
    centered_analytic(
        [
            I::exact(outer.center_mm[0]),
            I::exact(outer.center_mm[1]),
            z0.scale(0.5).add(z1.scale(0.5)),
        ],
        volume,
        area,
        [radial, radial, axial],
        Some(v),
        o,
    )
}
/// Certified native solid cylinder (no mesh or fitted primitive input).
pub fn native_cylinder_mass_properties(
    source: &crate::cylinder_boolean::EmbeddedNativeCylinder,
    o: MassPropertiesOptions,
) -> R<NativeMassProperties> {
    cylinder_mass(source.spec(), 0., source.volume_bounds_mm3(), o)
}
/// Certified native coaxial through-cylinder Boolean difference. Includes
/// the inward cavity wall area and two annular cap areas.
pub fn native_annular_cylinder_mass_properties(
    source: &crate::cylinder_boolean::EmbeddedCylinderDifference,
    o: MassPropertiesOptions,
) -> R<NativeMassProperties> {
    let a = source.target_spec();
    let b = source.tool_spec();
    if a.center_mm != b.center_mm
        || a.z_mm != b.z_mm
        || b.radius_mm <= 0.
        || b.radius_mm >= a.radius_mm
    {
        return Err(MassPropertiesError::UnsupportedSupport);
    }
    cylinder_mass(a, b.radius_mm, source.volume_bounds_mm3(), o)
}

/// Adaptive source-curve integral precision for genuine native rational
/// planar extrusion. Absolute area width and relative second/first moment
/// interval widths measured relative to per-profile dimensional scales.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RationalExtrusionMassOptions {
    pub area_width_mm2: f64,
    pub relative_moment_width: f64,
    pub max_subdivision_depth: usize,
}
impl Default for RationalExtrusionMassOptions {
    fn default() -> Self {
        Self {
            area_width_mm2: 0.05,
            relative_moment_width: 0.005,
            max_subdivision_depth: 14,
        }
    }
}
fn hull(values: impl IntoIterator<Item = I>) -> I {
    values.into_iter().fold(
        I {
            lower: f64::INFINITY,
            upper: f64::NEG_INFINITY,
        },
        |a, b| I {
            lower: a.lower.min(b.lower),
            upper: a.upper.max(b.upper),
        },
    )
}
// The caller has already admitted only degree 1–3 Bezier spans.
// Four stack controls replace the recursive Vec layers and child allocations.
fn split_homogeneous(p: &[[I; 3]]) -> ([[I; 3]; 4], [[I; 3]; 4]) {
    let n = p.len();
    let mut layer = [[Z; 3]; 4];
    layer[..n].copy_from_slice(p);
    let mut a = [[Z; 3]; 4];
    let mut b = [[Z; 3]; 4];
    a[0] = layer[0];
    b[n - 1] = layer[n - 1];
    for level in 1..n {
        for i in 0..n - level {
            layer[i] = std::array::from_fn(|k| layer[i][k].add(layer[i + 1][k]).scale(0.5));
        }
        a[level] = layer[0];
        b[n - 1 - level] = layer[n - 1 - level];
    }
    (a, b)
}
/// Integrals over one subdivided original rational Bezier span in local
/// parameter [0,1]. The derivative already carries subspan scale. Hull
/// bounds of homogeneous controls and derivative controls are valid on the
/// entire span, including interior between all sampled stations.
fn green_piece(p: &[[I; 3]]) -> [I; 7] {
    let h: [I; 3] = std::array::from_fn(|k| hull(p.iter().map(|q| q[k])));
    let d: [I; 3] = std::array::from_fn(|k| {
        hull(
            p.windows(2)
                .map(|q| q[1][k].sub(q[0][k]).scale((p.len() - 1) as f64)),
        )
    });
    let x = h[0].div(h[2]);
    let y = h[1].div(h[2]);
    let dx = d[0].sub(x.mul(d[2])).div(h[2]);
    let dy = d[1].sub(y.mul(d[2])).div(h[2]);
    // Green's theorem: signed area, first x/y moments, xx/xy/yy second moments.
    [
        x.mul(dy),
        x.square().mul(dy).scale(0.5),
        y.square().mul(dx).scale(-0.5),
        x.square().mul(x).mul(dy).div(I::exact(3.)),
        x.square().mul(y).mul(dy).scale(0.5),
        y.square().mul(y).mul(dx).div(I::exact(3.)).neg(),
        dx.square().add(dy.square()).sqrt(),
    ]
}
fn green_at_depth(p: &[[I; 3]], depth: usize) -> [I; 7] {
    if depth == 0 {
        return green_piece(p);
    }
    let (a, b) = split_homogeneous(p);
    let a = green_at_depth(&a[..p.len()], depth - 1);
    let b = green_at_depth(&b[..p.len()], depth - 1);
    std::array::from_fn(|k| a[k].add(b[k]))
}
fn intersect(a: I, b: I) -> R<I> {
    let c = I {
        lower: a.lower.max(b.lower),
        upper: a.upper.min(b.upper),
    };
    if !c.finite() {
        return Err(MassPropertiesError::NativeVolumeMismatch);
    }
    Ok(c)
}
/// Exact original G20 signed-axis extrusion, with certified rational Green
/// integrals over the actual source trim (one native admitted star ring),
/// and native boundary arc-length bounds. No polygonal integration.
pub fn native_rational_extrusion_mass_properties(
    source: &crate::graph_lens::EmbeddedNativePlanarExtrusion,
    o: RationalExtrusionMassOptions,
) -> R<NativeMassProperties> {
    if !o.area_width_mm2.is_finite()
        || o.area_width_mm2 <= 0.
        || !o.relative_moment_width.is_finite()
        || o.relative_moment_width <= 0.
        || o.relative_moment_width > 0.1
        || !(2..=16).contains(&o.max_subdivision_depth)
    {
        return Err(MassPropertiesError::InvalidInput);
    }
    let spec = source.spec();
    let region = source.source();
    let [ring] = region.loops() else {
        return Err(MassPropertiesError::UnsupportedSupport);
    };
    let witness = spec.interior_witness_uv;
    let mut radius = 0.0_f64;
    let mut spans = Vec::new();
    for c in ring {
        if !(1..=3).contains(&c.axis().degree()) || c.poles().len() != c.axis().degree() + 1 {
            return Err(MassPropertiesError::UnsupportedSupport);
        }
        let mut span = Vec::new();
        for (p, &w) in c.poles().iter().zip(c.weights()) {
            let x = I::exact(p[0]).sub(I::exact(witness[0]));
            let y = I::exact(p[1]).sub(I::exact(witness[1]));
            let h = I::exact(w);
            if w <= 0. || !w.is_finite() {
                return Err(MassPropertiesError::UnsupportedSupport);
            }
            radius = radius
                .max(x.lower.abs())
                .max(x.upper.abs())
                .max(y.lower.abs())
                .max(y.upper.abs());
            span.push([x.mul(h), y.mul(h), h]);
        }
        spans.push(span);
    }
    let profile = source.profile_area_bounds_mm2();
    let profile = I {
        lower: profile[0],
        upper: profile[1],
    };
    let h = I::exact(spec.signed_distance_mm.abs());
    let signs = spec.uv_signs.map(f64::from);
    let axes = spec.axes;
    let s = region.surface();
    let domains = [s.axes().0.domain(), s.axes().1.domain()];
    let pole = s.poles()[0];
    // Origin is first cap pole, plus exact affine source-chart offset.
    // Carry that shift as an interval explicitly below to avoid translation loss.
    let shift: [I; 2] = std::array::from_fn(|k| {
        I::exact(witness[k])
            .sub(I::exact(domains[k][0]))
            .scale(signs[k])
    });
    let mut last_area = f64::INFINITY;
    let mut last_moment = f64::INFINITY;
    let radius2 = I::exact(radius).square();
    if !profile.finite() || profile.lower <= 0. || !radius2.finite() || radius <= 0. {
        return Err(MassPropertiesError::NumericRange);
    }
    let scales = [
        I::exact(1.),
        I::exact(radius),
        I::exact(radius),
        radius2,
        radius2,
        radius2,
    ];
    for depth in 2..=o.max_subdivision_depth {
        let mut q = [Z; 7];
        for p in &spans {
            let a = green_at_depth(p, depth);
            for k in 0..7 {
                q[k] = q[k].add(a[k]);
            }
        }
        let area2 = intersect(q[0], profile)?;
        let area = area2.scale(2.).add(q[6].mul(h));
        last_area = area.width().next_up();
        if q.iter().any(|x| !x.finite()) || !area.finite() {
            return Err(MassPropertiesError::NumericRange);
        }
        last_moment = (1..6)
            .map(|k| {
                I::exact(q[k].width().next_up())
                    .div(I::exact(profile.lower).mul(scales[k]))
                    .upper
            })
            .fold(0., f64::max);
        if last_area > o.area_width_mm2 || last_moment > o.relative_moment_width {
            continue;
        }
        let volume = area2.mul(h);
        let native = source.volume_bounds_mm3();
        if !overlapping(volume, native) {
            return Err(MassPropertiesError::NativeVolumeMismatch);
        }
        let mut first = [Z; 3];
        first[axes[0]] = q[1].mul(h).scale(signs[0]);
        first[axes[1]] = q[2].mul(h).scale(signs[1]);
        // Axial integration centered exactly at half height, independent of sign.
        let mut second = [[Z; 3]; 3];
        second[axes[0]][axes[0]] = q[3].mul(h);
        second[axes[1]][axes[1]] = q[5].mul(h);
        let xy = q[4].mul(h).scale(signs[0] * signs[1]);
        second[axes[0]][axes[1]] = xy;
        second[axes[1]][axes[0]] = xy;
        second[axes[2]][axes[2]] = volume.mul(h.square()).div(I::exact(12.));
        // Finish in witness-centered source coordinates, then translate
        // centroid by outward interval sums; inertia is translation invariant.
        let mut result = finish([0.; 3], volume, first, second, area, depth)?;
        for k in 0..2 {
            result.centroid_mm[axes[k]] = result.centroid_mm[axes[k]]
                .add(I::exact(pole[axes[k]]))
                .add(shift[k]);
        }
        result.centroid_mm[axes[2]] =
            I::exact(pole[axes[2]]).add(I::exact(spec.signed_distance_mm).scale(0.5));
        if result.centroid_mm.iter().any(|x| !x.finite()) {
            return Err(MassPropertiesError::NumericRange);
        }
        return Ok(result);
    }
    if last_area > o.area_width_mm2 {
        Err(MassPropertiesError::AreaTolerance {
            width_mm2: last_area,
            limit_mm2: o.area_width_mm2,
        })
    } else {
        Err(MassPropertiesError::MomentTolerance {
            relative_width: last_moment,
            limit: o.relative_moment_width,
            depth: o.max_subdivision_depth,
        })
    }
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
    fn bits(a: I) -> [u64; 2] {
        [a.lower.to_bits(), a.upper.to_bits()]
    }

    #[test]
    fn cached_product_factors_match_original_dense_interval_products() {
        // Reference is the original coefficient loop, including original
        // interval rounding and accumulation even for zero or invalid inputs.
        for (p, q, r, t) in [(1, 2, 3, 1), (6, 4, 5, 6), (12, 11, 6, 5)] {
            let make = |u: usize, v: usize| Poly {
                u,
                v,
                c: (0..(u + 1) * (v + 1))
                    .map(|i| I::exact((i as f64 - 3.) / 7.).scale(0.1))
                    .collect(),
            };
            let a = make(p, q);
            let mut b = make(r, t);
            b.c[0] = I::invalid();
            for rhs in [&make(r, t), &b] {
                let (u, v) = (p + r, q + t);
                let mut expected = vec![Z; (u + 1) * (v + 1)];
                for j in 0..=q {
                    for i in 0..=p {
                        for l in 0..=t {
                            for k in 0..=r {
                                let x = I::exact(choose(p, i) * choose(r, k))
                                    .div(I::exact(choose(u, i + k)));
                                let y = I::exact(choose(q, j) * choose(t, l))
                                    .div(I::exact(choose(v, j + l)));
                                let index = (j + l) * (u + 1) + i + k;
                                expected[index] =
                                    expected[index].add(a.at(i, j).mul(rhs.at(k, l)).mul(x).mul(y));
                            }
                        }
                    }
                }
                let got = a.mul(rhs);
                assert_eq!((got.u, got.v), (u, v));
                for (&x, &y) in got.c.iter().zip(&expected) {
                    assert_eq!(bits(x), bits(y));
                }
            }
        }
    }

    #[test]
    fn fixed_subdivision_matches_original_heap_layers_and_green_sums() {
        fn old_split(p: &[[I; 3]]) -> (Vec<[I; 3]>, Vec<[I; 3]>) {
            let mut layer = p.to_vec();
            let mut a = vec![layer[0]];
            let mut b = vec![layer[layer.len() - 1]];
            while layer.len() > 1 {
                layer = layer
                    .windows(2)
                    .map(|q| std::array::from_fn(|k| q[0][k].add(q[1][k]).scale(0.5)))
                    .collect();
                a.push(layer[0]);
                b.push(layer[layer.len() - 1]);
            }
            b.reverse();
            (a, b)
        }
        fn old_green(p: &[[I; 3]], depth: usize) -> [I; 7] {
            if depth == 0 {
                return green_piece(p);
            }
            let (a, b) = old_split(p);
            let a = old_green(&a, depth - 1);
            let b = old_green(&b, depth - 1);
            std::array::from_fn(|k| a[k].add(b[k]))
        }
        for n in 2..=4 {
            let mut controls = (0..n)
                .map(|i| {
                    let w = I::exact(0.5 + i as f64 / 7.);
                    [
                        I::exact(i as f64 - 1.).mul(w),
                        I::exact((i * i) as f64 / 3.).mul(w),
                        w,
                    ]
                })
                .collect::<Vec<_>>();
            for _ in 0..2 {
                let (a, b) = old_split(&controls);
                let (got_a, got_b) = split_homogeneous(&controls);
                for (got, expected) in [(&got_a[..n], a), (&got_b[..n], b)] {
                    for (&x, &y) in got.iter().flatten().zip(expected.iter().flatten()) {
                        assert_eq!(bits(x), bits(y));
                    }
                }
                for depth in [0, 1, 4, 8] {
                    assert_eq!(
                        green_at_depth(&controls, depth).map(bits),
                        old_green(&controls, depth).map(bits)
                    );
                }
                controls[0][0] = I::invalid();
            }
        }
    }
}
