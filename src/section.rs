//! Continuous implicit plane sections of admitted rational NURBS supports.
//! No tessellation: evaluate the unique root at any native fixed parameter.
use crate::differential::certify_rational_surface_normal;
use crate::nurbs::{Axis, Surface};
use crate::refine::Direction;
use crate::{Error, Point};

/// Native UV and world-space derivatives with respect to the fixed axis.
/// Derivatives through third order are one-sided at interior knots,
/// consistent with the underlying NURBS evaluator.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SectionJet {
    pub uv: [[f64; 2]; 4],
    pub xyz: [Point; 4],
    pub plane_residual_mm: f64,
}

/// A continuous single-valued section over the complete fixed-axis domain.
/// Admission requires strict opposite edge signs, strictly monotone
/// homogeneous plane numerator, C1 support knots and an independent
/// projected-normal certificate. Sufficient floating-point tests only,
/// not an interval-arithmetic proof or arbitrary plane-section solver.
#[derive(Debug)]
pub struct PlaneSection<'a> {
    surface: &'a Surface,
    varying: Direction,
    origin: Point,
    normal: Point,
    coefficients: Vec<f64>,
}

fn dot(a: Point, b: Point) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn c1_knots(axis: &Axis) -> bool {
    let interior = &axis.knots()[axis.degree() + 1..axis.pole_count()];
    let mut i = 0;
    while i < interior.len() {
        let count = interior[i..].partition_point(|x| *x == interior[i]);
        if count >= axis.degree() {
            return false;
        }
        i += count;
    }
    true
}

impl<'a> PlaneSection<'a> {
    pub fn new(
        surface: &'a Surface,
        varying: Direction,
        origin: Point,
        normal: Point,
        projected_normal: Point,
    ) -> Result<Self, Error> {
        if !origin.iter().chain(&normal).all(|x| x.is_finite()) {
            return Err(Error::InvalidInput);
        }
        let norm = crate::norm(normal);
        if !norm.is_finite() || norm <= 0.0 {
            return Err(Error::InvalidInput);
        }
        let normal = normal.map(|x| x / norm);
        let (u, v) = surface.axes();
        if !c1_knots(u) || !c1_knots(v) || surface.poles().len() > 4096 {
            return Err(Error::InvalidInput);
        }
        certify_rational_surface_normal(surface, projected_normal)?;
        let scale = surface
            .poles()
            .iter()
            .map(|&p| crate::distance(p, origin))
            .fold(0.0, f64::max);
        let margin = 128.0 * f64::EPSILON * scale;
        let mut coefficients: Vec<_> = surface
            .poles()
            .iter()
            .zip(surface.weights())
            .map(|(p, &w)| w * dot(std::array::from_fn(|k| p[k] - origin[k]), normal))
            .collect();
        if !margin.is_finite() || !coefficients.iter().all(|x| x.is_finite()) {
            return Err(Error::InvalidInput);
        }
        // Normalize the sign to an increasing plane numerator.
        if coefficients[0] > 0.0 {
            coefficients.iter_mut().for_each(|x| *x = -*x);
        }
        let (n, m) = match varying {
            Direction::U => (u.pole_count(), v.pole_count()),
            Direction::V => (v.pole_count(), u.pole_count()),
        };
        let index = |i, j| match varying {
            Direction::U => j * n + i,
            Direction::V => i * m + j,
        };
        for j in 0..m {
            if coefficients[index(0, j)] >= -margin
                || coefficients[index(n - 1, j)] <= margin
                || (1..n)
                    .any(|i| coefficients[index(i, j)] - coefficients[index(i - 1, j)] <= margin)
            {
                return Err(Error::ConstraintViolation);
            }
        }
        Ok(Self {
            surface,
            varying,
            origin,
            normal,
            coefficients,
        })
    }

    fn axes(&self) -> (&Axis, &Axis) {
        let (u, v) = self.surface.axes();
        match self.varying {
            Direction::U => (u, v),
            Direction::V => (v, u),
        }
    }

    pub fn fixed_domain(&self) -> [f64; 2] {
        self.axes().1.domain()
    }

    /// Solve the monotone homogeneous scalar equation without tracing
    /// from a sampled seed. Then differentiate the implicit equation.
    pub fn jet(&self, fixed: f64) -> Result<SectionJet, Error> {
        let (varying, fixed_axis) = self.axes();
        let basis = fixed_axis.basis_jet(fixed)?;
        let n = varying.pole_count();
        let m = fixed_axis.pole_count();
        let mut contracted = vec![0.0; n];
        for (i, value) in contracted.iter_mut().enumerate() {
            for (j, b) in basis.iter().enumerate() {
                let k = match self.varying {
                    Direction::U => j * n + i,
                    Direction::V => i * m + j,
                };
                *value += b[0] * self.coefficients[k];
            }
        }
        let [mut lo, mut hi] = varying.domain();
        let mut root = lo + (hi - lo) * 0.5;
        for _ in 0..64 {
            root = lo + (hi - lo) * 0.5;
            if root == lo || root == hi {
                break;
            }
            let b = varying.basis_jet(root)?;
            let value: f64 = b.iter().zip(&contracted).map(|(a, c)| a[0] * c).sum();
            if !value.is_finite() {
                return Err(Error::Singular);
            }
            if value == 0.0 {
                break;
            }
            if value < 0.0 {
                lo = root;
            } else {
                hi = root;
            }
        }
        let uv = |x, y| match self.varying {
            Direction::U => [x, y],
            Direction::V => [y, x],
        };
        let [u, v] = uv(root, fixed);
        let j = self.surface.jet(u, v)?;
        let p = |a: usize, b: usize| -> Point {
            match self.varying {
                Direction::U => j[a][b],
                Direction::V => j[b][a],
            }
        };
        let f = |a, b| dot(p(a, b), self.normal);
        let residual = dot(
            std::array::from_fn(|k| j[0][0][k] - self.origin[k]),
            self.normal,
        )
        .abs();
        let dx = f(1, 0);
        if !residual.is_finite()
            || residual > 1e-8
            || dx.abs() <= 64.0 * f64::EPSILON * crate::norm(p(1, 0))
        {
            return Err(Error::ConstraintViolation);
        }
        let a = -f(0, 1) / dx;
        let b = -(f(0, 2) + 2.0 * f(1, 1) * a + f(2, 0) * a * a) / dx;
        let c = -(f(0, 3)
            + 3.0 * f(1, 2) * a
            + 3.0 * f(2, 1) * a * a
            + f(3, 0) * a.powi(3)
            + 3.0 * (f(1, 1) + f(2, 0) * a) * b)
            / dx;
        let xyz = [
            p(0, 0),
            std::array::from_fn(|k| p(0, 1)[k] + p(1, 0)[k] * a),
            std::array::from_fn(|k| {
                p(0, 2)[k] + 2.0 * p(1, 1)[k] * a + p(2, 0)[k] * a * a + p(1, 0)[k] * b
            }),
            std::array::from_fn(|k| {
                p(0, 3)[k]
                    + 3.0 * p(1, 2)[k] * a
                    + 3.0 * p(2, 1)[k] * a * a
                    + p(3, 0)[k] * a.powi(3)
                    + 3.0 * (p(1, 1)[k] + p(2, 0)[k] * a) * b
                    + p(1, 0)[k] * c
            }),
        ];
        let uv = [uv(root, fixed), uv(a, 1.0), uv(b, 0.0), uv(c, 0.0)];
        if !uv
            .iter()
            .flatten()
            .chain(xyz.iter().flatten())
            .all(|x| x.is_finite())
            || crate::norm(xyz[1]) <= 0.0
        {
            return Err(Error::Singular);
        }
        Ok(SectionJet {
            uv,
            xyz,
            plane_residual_mm: residual,
        })
    }
}

/// Side of an admitted section in A's common varying parameter.
/// B uses the same orientation, even when its native axis is reversed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SectionSide {
    LowerParameter,
    Boundary,
    UpperParameter,
}

/// A continuous intersection of two surfaces along their matched UV graph.
/// The UV derivatives use the shared native fixed parameter.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SurfacePairJet {
    pub uv: [[f64; 2]; 4],
    pub xyz: [Point; 4],
    pub max_position_gap_mm: f64,
    pub max_jet_gap: f64,
}

/// Restricted surface-pair intersection: explicitly matched knot vectors, weights
/// and XY control coordinates. The Z difference is a rational support with
/// the same denominator. Its admitted plane section gives the common-UV
/// intersection. Not a general surface-pair solver: other UV pairings and
/// projection injectivity are not established by this operation.
#[derive(Debug)]
pub struct MatchedSurfaceSection<'a> {
    a: &'a Surface,
    b: &'a Surface,
    difference: Surface,
    varying: Direction,
    coefficients: Vec<f64>,
    swap: bool,
    reverse: [bool; 2],
}

impl<'a> MatchedSurfaceSection<'a> {
    pub fn new(a: &'a Surface, b: &'a Surface, varying: Direction) -> Result<Self, Error> {
        if a.axes() != b.axes() {
            return Err(Error::InvalidInput);
        }
        Self::new_affine(a, b, varying, false, [false; 2])
    }

    /// Explicit affine UV correspondence. Swap selects B's U from A's V,
    /// and vice versa; reverse flags refer to B's axes. The mapped knot
    /// vectors, XY control coordinates and normalized weights must agree
    /// exactly. No inferred correspondence or tolerance-based snapping.
    pub fn new_affine(
        a: &'a Surface,
        b: &'a Surface,
        varying: Direction,
        swap: bool,
        reverse: [bool; 2],
    ) -> Result<Self, Error> {
        let aa = [a.axes().0, a.axes().1];
        let bb = [b.axes().0, b.axes().1];
        for k in 0..2 {
            let j = if swap { 1 - k } else { k };
            let (x, y) = (aa[j], bb[k]);
            let [lo, hi] = x.domain();
            let [bl, bh] = y.domain();
            let ratio = (bh - bl) / (hi - lo);
            if x.degree() != y.degree()
                || x.knots().len() != y.knots().len()
                || !ratio.is_finite()
                || !(1e-3..=1e3).contains(&ratio)
            {
                return Err(Error::InvalidInput);
            }
            for (i, &t) in x.knots().iter().enumerate() {
                let q = (t - lo) / (hi - lo);
                let expected = if !reverse[k] && [lo, hi] == [bl, bh] {
                    t
                } else if reverse[k] {
                    bh - (bh - bl) * q
                } else {
                    bl + (bh - bl) * q
                };
                let index = if reverse[k] {
                    y.knots().len() - 1 - i
                } else {
                    i
                };
                if expected != y.knots()[index] {
                    return Err(Error::InvalidInput);
                }
            }
        }
        let nu = aa[0].pole_count();
        let nb = bb[0].pole_count();
        let mut poles = Vec::with_capacity(a.poles().len());
        for (i, p) in a.poles().iter().enumerate() {
            let uv = [i % nu, i / nu];
            let index: [usize; 2] = std::array::from_fn(|k| {
                let j = if swap { 1 - k } else { k };
                if reverse[k] {
                    bb[k].pole_count() - 1 - uv[j]
                } else {
                    uv[j]
                }
            });
            let j = index[1] * nb + index[0];
            let q = b.poles()[j];
            if p[..2] != q[..2] || a.weights()[i] != b.weights()[j] {
                return Err(Error::InvalidInput);
            }
            poles.push([p[0], p[1], p[2] - q[2]]);
        }
        let difference = Surface::new(aa[0].clone(), aa[1].clone(), poles, a.weights().to_vec())?;
        let section = PlaneSection::new(
            &difference,
            varying,
            [0.0; 3],
            [0.0, 0.0, 1.0],
            [0.0, 0.0, 1.0],
        )?;
        let coefficients = section.coefficients;
        Ok(Self {
            a,
            b,
            difference,
            varying,
            coefficients,
            swap,
            reverse,
        })
    }

    /// Map a native UV jet on A to B, preserving the derivative parameter.
    pub fn other_uv_jet(&self, uv: &[[f64; 2]; 4]) -> Result<[[f64; 2]; 4], Error> {
        let aa = [self.a.axes().0, self.a.axes().1];
        let bb = [self.b.axes().0, self.b.axes().1];
        let mut out = [[0.0; 2]; 4];
        for k in 0..2 {
            let j = if self.swap { 1 - k } else { k };
            let [lo, hi] = aa[j].domain();
            let [bl, bh] = bb[k].domain();
            if !(lo..=hi).contains(&uv[0][j]) {
                return Err(Error::InvalidInput);
            }
            let q = (uv[0][j] - lo) / (hi - lo);
            out[0][k] = if !self.reverse[k] && [lo, hi] == [bl, bh] {
                uv[0][j]
            } else if self.reverse[k] {
                bh - (bh - bl) * q
            } else {
                bl + (bh - bl) * q
            };
            let scale = (bh - bl) / (hi - lo) * if self.reverse[k] { -1.0 } else { 1.0 };
            for order in 1..4 {
                out[order][k] = uv[order][j] * scale;
            }
        }
        if !out.iter().flatten().all(|x| x.is_finite()) {
            return Err(Error::InvalidInput);
        }
        Ok(out)
    }

    pub fn fixed_domain(&self) -> [f64; 2] {
        match self.varying {
            Direction::U => self.a.axes().1.domain(),
            Direction::V => self.a.axes().0.domain(),
        }
    }

    pub fn jet(&self, fixed: f64) -> Result<SurfacePairJet, Error> {
        let section = PlaneSection {
            surface: &self.difference,
            varying: self.varying,
            origin: [0.0; 3],
            normal: [0.0, 0.0, 1.0],
            coefficients: self.coefficients.clone(),
        };
        let uv = section.jet(fixed)?.uv;
        let xyz = crate::trim::lift_jet(self.a, &uv)?;
        let other = crate::trim::lift_jet(self.b, &self.other_uv_jet(&uv)?)?;
        let max_position_gap_mm = crate::distance(xyz[0], other[0]);
        let max_jet_gap = xyz
            .iter()
            .zip(other)
            .map(|(&p, q)| crate::distance(p, q))
            .fold(0.0, f64::max);
        if !max_position_gap_mm.is_finite()
            || !max_jet_gap.is_finite()
            || max_position_gap_mm > 1e-8
            || max_jet_gap > 1e-8
            || crate::norm(xyz[1]) <= 0.0
        {
            return Err(Error::ConstraintViolation);
        }
        Ok(SurfacePairJet {
            uv,
            xyz,
            max_position_gap_mm,
            max_jet_gap,
        })
    }
}

impl MatchedSurfaceSection<'_> {
    fn classify_common(
        &self,
        uv: [f64; 2],
        original: &Surface,
        original_uv: [f64; 2],
    ) -> Result<SectionSide, Error> {
        let axes = [self.a.axes().0, self.a.axes().1];
        for k in 0..2 {
            let [lo, hi] = axes[k].domain();
            if !(lo..=hi).contains(&uv[k]) {
                return Err(Error::InvalidInput);
            }
        }
        let varying = match self.varying {
            Direction::U => 0,
            Direction::V => 1,
        };
        let section = self.jet(uv[1 - varying])?;
        let [lo, hi] = axes[varying].domain();
        let delta = (uv[varying] - section.uv[0][varying]) / (hi - lo);
        // Numerical boundary band, not a snapped geometric point.
        // Independently require the original world position to agree.
        if delta.abs() <= 1e-12 {
            let p = original.jet(original_uv[0], original_uv[1])?[0][0];
            if crate::distance(p, section.xyz[0]) > 1e-8 {
                return Err(Error::ConstraintViolation);
            }
            return Ok(SectionSide::Boundary);
        }
        Ok(if delta < 0.0 {
            SectionSide::LowerParameter
        } else {
            SectionSide::UpperParameter
        })
    }

    /// Classify a point in A's original native parameter rectangle.
    pub fn classify_a(&self, uv: [f64; 2]) -> Result<SectionSide, Error> {
        self.classify_common(uv, self.a, uv)
    }

    /// Classify a point in B's native rectangle, with sides oriented
    /// consistently with A. Does not change either original support.
    pub fn classify_b(&self, uv: [f64; 2]) -> Result<SectionSide, Error> {
        let aa = [self.a.axes().0, self.a.axes().1];
        let bb = [self.b.axes().0, self.b.axes().1];
        let mut mapped = [0.0; 2];
        for k in 0..2 {
            let j = if self.swap { 1 - k } else { k };
            let [lo, hi] = aa[j].domain();
            let [bl, bh] = bb[k].domain();
            if !(bl..=bh).contains(&uv[k]) {
                return Err(Error::InvalidInput);
            }
            mapped[j] = if !self.reverse[k] && [lo, hi] == [bl, bh] {
                uv[k]
            } else {
                let q = if self.reverse[k] {
                    (bh - uv[k]) / (bh - bl)
                } else {
                    (uv[k] - bl) / (bh - bl)
                };
                lo + (hi - lo) * q
            };
        }
        self.classify_common(mapped, self.b, uv)
    }

    /// Evaluate the original NURBS support, restricted to one section
    /// side and the shared boundary. This is a logical face partition,
    /// not an exported trim curve or a closed solid Boolean.
    pub fn face_a_jet(&self, side: SectionSide, u: f64, v: f64) -> Result<crate::Jet, Error> {
        let actual = self.classify_a([u, v])?;
        if actual != side && actual != SectionSide::Boundary {
            return Err(Error::ConstraintViolation);
        }
        self.a.jet(u, v)
    }

    /// Same face restriction on B, in B's native UV coordinates.
    pub fn face_b_jet(&self, side: SectionSide, u: f64, v: f64) -> Result<crate::Jet, Error> {
        let actual = self.classify_b([u, v])?;
        if actual != side && actual != SectionSide::Boundary {
            return Err(Error::ConstraintViolation);
        }
        self.b.jet(u, v)
    }
}
